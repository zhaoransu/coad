#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""第二步：自动识别「全部组织区域」，替代原 S4 的人工鼠标勾画。

与原方案的区别
--------------
原 S4：人工在缩略图上框矩形，只框感兴趣的少数区域。
本脚本：自动做组织/玻璃分割，把切片上所有组织都纳入分析，
        交给下游 MIL 的注意力机制自行聚焦判别性 patch。

设计要点
--------
1. 不用"细胞密度分位数"预筛 —— 那会替模型做选择，引入偏差。
2. 输出用「网格窗口」而非连通域外接框：窗口边长固定且是 patch 的整数倍，
   既保证内存可控（S5 会一次 read_region 整个 ROI），又不会漏掉任何组织。
3. 窗口之间留 1 个 patch 的重叠，跨窗口边界的 patch 由 S5 已有的
   "文件已存在则跳过" 逻辑自动去重，不会产生重复数据。
4. 输出 JSON 格式与原 S4 完全一致，S5-S10 无需任何改动。

性能说明
--------
- 用 slide.get_thumbnail() 读图，OpenSlide 内部按金字塔层级合成，
  比 read_region() 直接读大层级快一个量级，且内存可控。
- 工作图像素数有上限（--max-work-px），超出则进一步降采样。
  组织/玻璃分割只需要粗分辨率，2000x2000 足够。
- 所有区域统计用积分图 O(1) 完成，不再逐连通块做布尔索引。

用法:
    python step2_tissue_roi.py --root /data/coad
    python step2_tissue_roi.py --root /data/coad --window 4096 --min-frac 0.15
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw

try:
    import openslide
except ImportError:
    openslide = None

try:
    import cv2
except ImportError:
    sys.exit("需要 opencv-python:  pip install opencv-python")


# ============================ 读缩略图 ============================

def read_thumbnail(slide, max_px: int):
    """读一张像素数不超过 max_px 的缩略图，返回 (RGB uint8, 实际下采样倍数)。

    用 get_thumbnail 而不是 read_region：前者由 OpenSlide 按金字塔层级
    合成，读的数据量小得多。Aperio 切片 4 倍 level 直接读是 5 亿像素，
    get_thumbnail 只需几十万像素。
    """
    w, h = slide.dimensions
    scale = min(1.0, math.sqrt(max_px / float(w * h)))
    tw, th = max(1, int(w * scale)), max(1, int(h * scale))
    thumb = slide.get_thumbnail((tw, th)).convert("RGB")
    arr = np.asarray(thumb)
    ds = w / float(arr.shape[1])
    return arr, ds


# ============================ 组织分割 ============================

def segment_tissue(rgb: np.ndarray, blur: int = 5, close_iter: int = 4,
                   min_area_px: int = 64) -> np.ndarray:
    """组织 vs 玻璃背景分割，返回 HxW 的 bool 掩膜。

    思路：背景 = 亮 且 低饱和。分别对灰度、饱和度做 Otsu，
    二者取并集作为组织判据 —— 这样"染色深但偏亮"和"偏暗但低饱和"
    的组织都不会漏。
    """
    g = cv2.cvtColor(rgb, cv2.COLOR_RGB2GRAY)
    hsv = cv2.cvtColor(rgb, cv2.COLOR_RGB2HSV)
    s = hsv[..., 1]

    g = cv2.GaussianBlur(g, (blur, blur), 0)
    s = cv2.GaussianBlur(s, (blur, blur), 0)

    try:
        _, g_bin = cv2.threshold(g, 0, 255, cv2.THRESH_BINARY + cv2.THRESH_OTSU)
    except cv2.error:
        g_bin = np.where(g < 240, 255, 0).astype(np.uint8)
    try:
        _, s_bin = cv2.threshold(s, 0, 255, cv2.THRESH_BINARY + cv2.THRESH_OTSU)
    except cv2.error:
        s_bin = np.where(s > 20, 255, 0).astype(np.uint8)

    tissue = ((g_bin == 0) | (s_bin > 0)).astype(np.uint8) * 255

    k = np.ones((3, 3), np.uint8)
    # 闭运算连断裂组织、补内部空隙；比"逐连通块填洞"快得多
    tissue = cv2.morphologyEx(tissue, cv2.MORPH_CLOSE, k, iterations=close_iter)

    # 去掉面积过小的连通块（扫描噪点、笔迹点）。向量化一次完成，
    # 原来这里是 for 循环 + lab==i，复杂度 O(块数 x 面积)。
    n, lab, stats, _ = cv2.connectedComponentsWithStats(tissue, 8)
    if n > 1:
        big = np.zeros(n, bool)
        big[1:] = stats[1:, cv2.CC_STAT_AREA] >= min_area_px
        tissue = np.where(big[lab], 255, 0).astype(np.uint8)

    return tissue > 0


def drop_flat_white(rgb: np.ndarray, mask: np.ndarray,
                    bright: float = 238.0, flat: float = 6.0,
                    min_area_px: int = 64) -> np.ndarray:
    """去掉「几乎纯白且几乎没有纹理」的连通块 —— 通常是没擦干净的玻璃。

    用积分图算每个连通块 bbox 内的均值/方差，O(1) per block。
    原来是 lab==i 布尔索引，O(面积) per block，几千个块能跑几分钟。
    """
    m8 = mask.astype(np.uint8)
    n, lab, stats, _ = cv2.connectedComponentsWithStats(m8, 8)
    if n <= 1:
        return mask

    gray = rgb.astype(np.float32).mean(axis=2)
    # cv2.integral 返回 (h+1, w+1)，[y, x] 是从原点到 (y,x) 的矩形和
    ii = cv2.integral(gray)
    ii2 = cv2.integral(gray * gray)

    keep = np.zeros(n, bool)
    thr2 = flat * flat
    for i in range(1, n):
        x, y, w, h, area = stats[i]
        if area < min_area_px or w == 0 or h == 0:
            continue
        s = float(ii[y + h, x + w] - ii[y, x + w] - ii[y + h, x] + ii[y, x])
        s2 = float(ii2[y + h, x + w] - ii2[y, x + w] - ii2[y + h, x] + ii2[y, x])
        cnt = float(w * h)
        mean = s / cnt
        var = max(s2 / cnt - mean * mean, 0.0)
        if mean >= bright and var < thr2:
            continue                      # 纯白平板，丢掉
        keep[i] = True
    return keep[lab]


# ============================ 网格窗口 ============================

def window_mask(mask: np.ndarray) -> np.ndarray:
    """掩膜的积分图，用于 O(1) 查询任意矩形的组织像素数。"""
    return cv2.integral(mask.astype(np.float32))


def window_frac(ii, ds: float, x0: int, y0: int, x1: int, y1: int) -> float:
    cx0, cy0 = int(x0 / ds), int(y0 / ds)
    cx1 = min(ii.shape[1] - 1, int(math.ceil(x1 / ds)))
    cy1 = min(ii.shape[0] - 1, int(math.ceil(y1 / ds)))
    if cx1 <= cx0 or cy1 <= cy0:
        return 0.0
    s = float(ii[cy1, cx1] - ii[cy0, cx1] - ii[cy1, cx0] + ii[cy0, cx0])
    return s / float((cx1 - cx0) * (cy1 - cy0))


def build_rois(w0: int, h0: int, mask: np.ndarray, ii, ds: float,
               args) -> list[dict]:
    """全片扫网格窗口，保留组织占比达标的窗口，转成 level0 ROI。"""
    stride = args.window - args.overlap
    if stride <= 0:
        sys.exit(f"--overlap ({args.overlap}) 必须小于 --window ({args.window})")
    if args.overlap % args.patch_size:
        sys.exit(f"--overlap 必须是 patch_size({args.patch_size}) 的整数倍，"
                 f"否则跨窗口 patch 无法去重")

    rois = []
    for y0 in range(0, h0, stride):
        for x0 in range(0, w0, stride):
            x1, y1 = min(x0 + args.window, w0), min(y0 + args.window, h0)
            if window_frac(ii, ds, x0, y0, x1, y1) < args.min_frac:
                continue
            area = (x1 - x0) * (y1 - y0)
            if area < args.min_area_px:
                continue
            rois.append({"x_start": x0, "y_start": y0,
                         "width": x1 - x0, "height": y1 - y0,
                         "tissue_frac": round(
                             window_frac(ii, ds, x0, y0, x1, y1), 4),
                         "_area": area})
    rois.sort(key=lambda r: -r["_area"])
    if args.max_rois:
        rois = rois[: args.max_rois]
    return rois


# ============================ 单样本处理 ============================

def save_preview(rgb: np.ndarray, rois: list[dict], ds: float, path: Path) -> None:
    img = Image.fromarray(rgb)
    d = ImageDraw.Draw(img)
    for i, r in enumerate(rois, 1):
        a = (int(r["x_start"] / ds), int(r["y_start"] / ds))
        b = (int((r["x_start"] + r["width"]) / ds),
             int((r["y_start"] + r["height"]) / ds))
        d.rectangle([a, b], outline=(0, 255, 0), width=2)
        d.text((a[0] + 3, max(0, a[1] - 11)), str(i), fill=(255, 0, 0))
    img.save(path)


def process_slide(svs: Path, group: str, out_dir: Path, args) -> dict:
    rec = {"slide": svs.stem, "group": group, "n_roi": 0,
           "tissue_frac": 0.0, "roi_area_frac": 0.0, "status": "ok"}
    try:
        slide = openslide.OpenSlide(str(svs))
    except Exception as e:
        rec["status"] = f"open_error:{type(e).__name__}"
        return rec

    try:
        w0, h0 = slide.dimensions
        rgb, ds = read_thumbnail(slide, args.max_work_px)
        rec["ds"] = round(ds, 1)

        mask = segment_tissue(rgb, blur=args.blur, close_iter=args.close_iter,
                              min_area_px=args.min_hole)
        if args.drop_flat_white:
            mask = drop_flat_white(rgb, mask, min_area_px=args.min_hole)

        overall = float(mask.mean())
        rec["tissue_frac"] = round(overall, 4)

        # 全片几乎没有组织 → 单独标记，不要静默产出 0 个 ROI
        if overall < args.min_tissue_frac:
            rec["status"] = "no_tissue"
            return rec

        ii = window_mask(mask)
        rois = build_rois(w0, h0, mask, ii, ds, args)
        if not rois:
            rec["status"] = "no_window_passed"
            return rec

        cov = sum(r["_area"] for r in rois) / float(w0 * h0)
        rec["roi_area_frac"] = round(cov, 4)

        out_dir.mkdir(parents=True, exist_ok=True)
        rows = [{
            "roi_id": i,
            "x_start": int(r["x_start"]),
            "y_start": int(r["y_start"]),
            "width": int(r["width"]),
            "height": int(r["height"]),
            "group": group,
            "source_svs": svs.stem,
            "tissue_frac": r["tissue_frac"],
            "detector": "otsu-tissue-grid",
        } for i, r in enumerate(rois, 1)]

        # --- 输出格式与原 S4 完全一致 ---
        (out_dir / f"{svs.stem}_coords.json").write_text(
            json.dumps(rows, indent=2, ensure_ascii=False), encoding="utf-8")
        save_preview(rgb, rois, ds, out_dir / "preview_annotated.png")
        (out_dir / "_DONE.txt").write_text(f"rois={len(rows)}\n", encoding="utf-8")
        rec["n_roi"] = len(rows)
        return rec

    finally:
        slide.close()


# ============================ 主流程 ============================

def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description="自动识别 WSI 全部组织区域（替代人工 ROI 勾画）",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument("--root", required=True,
                   help="第一步输出根目录（内含 High/ Low/ 等标签子目录）")
    p.add_argument("--out", default=None, help="输出目录，默认 <root>/roi_json")
    p.add_argument("--labels", default=None,
                   help="逗号分隔的标签子目录名，默认自动探测")
    # 窗口
    p.add_argument("--window", type=int, default=4096,
                   help="ROI 边长(level0 px)，必须是 patch-size 的整数倍")
    p.add_argument("--overlap", type=int, default=512,
                   help="相邻窗口重叠(level0 px)，须为 patch-size 整数倍；"
                        "跨窗口 patch 由 S5 自动去重")
    p.add_argument("--patch-size", type=int, default=512, help="必须与 S5 一致")
    p.add_argument("--min-frac", type=float, default=0.10,
                   help="窗口内组织占比低于此值则丢弃")
    p.add_argument("--min-area-px", type=int, default=512 * 512,
                   help="ROI 最小面积(level0 px)")
    p.add_argument("--max-rois", type=int, default=0,
                   help="每张切片最多保留几个 ROI，0=不限制")
    # 分割
    p.add_argument("--max-work-px", type=int, default=4_000_000,
                   help="工作图像素上限。组织分割只需粗分辨率，"
                        "2000x2000 足够；调小更快")
    p.add_argument("--blur", type=int, default=5, help="高斯核边长(奇数)")
    p.add_argument("--close-iter", type=int, default=4, help="闭运算迭代次数")
    p.add_argument("--min-hole", type=int, default=64,
                   help="小于此面积的连通块视为噪声(工作层级 px)")
    p.add_argument("--min-tissue-frac", type=float, default=0.02,
                   help="全片组织占比低于此值判定为无组织")
    p.add_argument("--no-drop-flat-white", dest="drop_flat_white",
                   action="store_false", help="不剔除纯白平板区域")
    # 运行
    p.add_argument("--overwrite", action="store_true", help="忽略 _DONE.txt 重跑")
    p.add_argument("--limit", type=int, default=0,
                   help="只处理前 N 个样本，0=全部")
    p.add_argument("--time-only", action="store_true",
                   help="只测单张耗时并退出，不写任何输出")
    return p


def main() -> None:
    if openslide is None:
        sys.exit("需要 openslide-python:  pip install openslide-python")
    args = build_parser().parse_args()

    if args.window % args.patch_size:
        sys.exit(f"--window({args.window}) 必须是 --patch-size("
                 f"{args.patch_size}) 的整数倍，否则 ROI 边界切不出完整 patch")

    root = Path(args.root)
    out_root = Path(args.out) if args.out else root / "roi_json"

    labels = ([s.strip() for s in args.labels.split(",") if s.strip()]
              if args.labels else
              sorted(d.name for d in root.iterdir()
                     if d.is_dir() and not d.name.startswith((".", "_"))))

    jobs = []
    for lb in labels:
        d = root / lb
        if not d.is_dir():
            print(f"[跳过] 不存在: {d}")
            continue
        svs = sorted(p for p in d.glob("*.svs") if p.is_file())
        print(f"[{lb}] {len(svs)} 个 .svs")
        jobs += [(p, lb) for p in svs]
    if not jobs:
        sys.exit("没有找到任何 .svs，检查 --root / --labels")

    if args.limit:
        jobs = jobs[: args.limit]
        print(f"仅处理前 {len(jobs)} 个样本 (--limit)")

    out_root.mkdir(parents=True, exist_ok=True)
    summary, t0 = [], time.time()
    for i, (svs, lb) in enumerate(jobs, 1):
        out_dir = out_root / lb / svs.stem
        if (out_dir / "_DONE.txt").exists() and not args.overwrite:
            print(f"[{i}/{len(jobs)}] 跳过已完成: {lb}/{svs.name}")
            continue
        print(f"[{i}/{len(jobs)}] {lb} | {svs.name} ...", flush=True)
        _t = time.time()
        rec = process_slide(svs, lb, out_dir, args)
        rec["secs"] = round(time.time() - _t, 1)
        summary.append(rec)
        print(f"    组织占比 {rec['tissue_frac'] * 100:.1f}%  ->  "
              f"{rec['n_roi']} ROI  覆盖 {rec['roi_area_frac'] * 100:.1f}%  "
              f"[{rec['status']}]  {rec['secs']}s")
        if args.time_only:
            break

    if summary:
        cols = ["slide", "group", "n_roi", "tissue_frac", "roi_area_frac",
                "status", "ds", "secs"]
        with open(out_root / "roi_summary.csv", "w", newline="",
                  encoding="utf-8-sig") as f:
            wr = csv.DictWriter(f, fieldnames=cols, extrasaction="ignore")
            wr.writeheader()
            wr.writerows(summary)

    ok = sum(1 for r in summary if r["n_roi"] > 0)
    print("\n" + "=" * 62)
    print(f"完成 {len(summary)}/{len(jobs)}   有ROI: {ok}   "
          f"无ROI: {len(summary) - ok}")
    print(f"汇总: {out_root / 'roi_summary.csv'}   "
          f"耗时: {time.time() - t0:.1f}s")

    bad = [r for r in summary if r["n_roi"] == 0]
    if bad:
        print("\n以下样本没圈出 ROI，建议单独检查：")
        for r in bad:
            print(f"  - {r['group']}/{r['slide']}  [{r['status']}]")
    (out_root / "successful").write_text("successful", encoding="utf-8")


if __name__ == "__main__":
    main()
