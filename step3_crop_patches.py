#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""第三步：按 roi_json 的坐标把 WSI 切成 512×512 patch。

对应原 S5。差异：
  1. 自动遍历所有标签目录，High/Low 一次跑完，不用改路径。
  2. 按 ROI 分条读取（strip），内存有上限，不会因窗口过大 OOM。
  3. 重叠窗口的重复 patch 靠「文件名含全局坐标」天然去重。
  4. 保留 <样本> 子目录结构 —— 不再拍平（原 S7 的拍平会抹掉病人信息，
     且是 patch 级数据泄漏的根源）。
  5. 断点续传 + 磁盘满安全中止。

文件名格式与原 S5 完全一致：
    <样本>_ROI{id}_r{行}_c{列}_x{全局X}_y{全局Y}.png
后续步骤靠 _x.._y.. 解析坐标，请勿更改。

用法:
    python step3_crop_patches.py --root /data/coad
    python step3_crop_patches.py --root /data/coad --limit 5      # 先试 5 张
"""

from __future__ import annotations

import argparse
import csv
import json
import random
import sys
import time
from pathlib import Path

import openslide
from PIL import Image

try:
    import cv2
except ImportError:
    sys.exit("需要 opencv-python:  pip install opencv-python")


def sample_positions(n_rows: int, n_cols: int, max_patches: int, seed: int = 0):
    """在 ROI 的 patch 网格上均匀采样，返回 [(r, c), ...]。

    max_patches <= 0 或 >= 网格总数时返回全部位置（保持原有行为）。
    否则按固定 seed 随机采样，保证可复现。
    """
    total = n_rows * n_cols
    if max_patches <= 0 or max_patches >= total:
        return [(r, c) for r in range(n_rows) for c in range(n_cols)]
    rng = random.Random(seed)
    return [(i // n_cols, i % n_cols) for i in
            rng.sample(range(total), max_patches)]


def read_roi_rgb(slide, x: int, y: int, w: int, h: int,
                 max_bytes: int = 256 * 1024 * 1024) -> "object":
    """按条读取 ROI 并转 RGB。条高按 max_bytes 反推，防止大 ROI 爆内存。"""
    bytes_per_px = 4                      # read_region 返回 RGBA
    strip_h = max(1, int(max_bytes / max(1, w) / bytes_per_px))
    if h <= strip_h:
        return np_asarray(slide.read_region((x, y), 0, (w, h)).convert("RGB"))
    parts = []
    for off in range(0, h, strip_h):
        hh = min(strip_h, h - off)
        im = slide.read_region((x, y + off), 0, (w, hh)).convert("RGB")
        parts.append(np_asarray(im))
    return _vstack(parts)


def np_asarray(img):
    import numpy as np
    return np.asarray(img)


def _vstack(parts):
    import numpy as np
    return np.concatenate(parts, axis=0)


def save_patch(img_arr, path: Path, fmt: str, jpeg_quality: int) -> bool:
    """存图。用 imencode 绕开中文/UNC 路径下 cv2.imwrite 静默失败的问题。"""
    import numpy as np
    path.parent.mkdir(parents=True, exist_ok=True)
    bgr = cv2.cvtColor(img_arr, cv2.COLOR_RGB2BGR)
    if fmt == "jpg":
        ok, buf = cv2.imencode(".jpg", bgr,
                               [int(cv2.IMWRITE_JPEG_QUALITY), jpeg_quality])
    else:
        ok, buf = cv2.imencode(".png", bgr)
    if not ok:
        return False
    path.write_bytes(buf.tobytes())
    return True


def crop_one(svs: Path, rois: list[dict], out_dir: Path, args) -> dict:
    """切一张切片，返回统计。"""
    import numpy as np

    rec = {"slide": svs.stem, "n_roi": len(rois), "new": 0, "skipped": 0,
           "roi_patches": 0, "status": "ok", "note": ""}
    try:
        slide = openslide.OpenSlide(str(svs))
    except Exception as e:
        rec["status"] = f"open_error:{type(e).__name__}"
        return rec

    p = args.patch_size
    t0 = time.time()
    try:
        for roi in rois:
            rid = roi.get("roi_id", "?")
            rx, ry = int(roi["x_start"]), int(roi["y_start"])
            rw, rh = int(roi["width"]), int(roi["height"])
            if rw < p or rh < p:
                rec["note"] += f"ROI{rid}过小跳过;"
                continue

            img = read_roi_rgb(slide, rx, ry, rw, rh, args.max_region_bytes)
            n_rows, n_cols = rh // p, rw // p
            # 稀疏采样：MIL 每例 1000~5000 instance 已是上限，再多无收益
            positions = sample_positions(n_rows, n_cols, args.max_patches, seed=rid)
            rec["roi_patches"] += len(positions)
            for r, c in positions:
                gx, gy = rx + c * p, ry + r * p
                name = f"{svs.stem}_ROI{rid}_r{r}_c{c}_x{gx}_y{gy}"
                dst = out_dir / f"{name}.{args.format}"
                if dst.exists():
                    rec["skipped"] += 1
                    continue
                patch = img[r * p:(r + 1) * p, c * p:(c + 1) * p]
                try:
                    if save_patch(patch, dst, args.format, args.jpeg_quality):
                        rec["new"] += 1
                    else:
                        rec["note"] += f"{name}编码失败;"
                except OSError as e:
                    raise OSError(
                        f"磁盘可能已满: {e}。已存的部分保留，"
                        f"重跑会从断点继续。") from e
            # 释放大数组
            del img
        slide.close()
    except OSError:
        try:
            slide.close()
        except Exception:
            pass
        rec["status"] = "disk_full"
        return rec
    except Exception as e:
        rec["status"] = f"error:{type(e).__name__}:{e}"
        return rec

    rec["secs"] = round(time.time() - t0, 1)
    return rec


def load_rois(root: Path, labels, out_root: Path) -> list[tuple[Path, str, list, Path]]:
    jobs = []
    for lb in labels:
        d = root / "roi_json" / lb
        if not d.is_dir():
            continue
        for sample_dir in sorted(p for p in d.iterdir() if p.is_dir()):
            js = sample_dir / f"{sample_dir.name}_coords.json"
            if not js.exists():
                continue
            svs = root / lb / f"{sample_dir.name}.svs"
            if not svs.exists():
                print(f"[跳过] 找不到 svs: {svs}")
                continue
            rois = json.loads(js.read_text(encoding="utf-8"))
            if not rois:
                continue
            jobs.append((svs, lb, rois, out_root / lb / sample_dir.name))
    return jobs


def main() -> None:
    ap = argparse.ArgumentParser(
        description="按 roi_json 坐标切 patch",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument("--root", required=True, help="第一步输出根目录")
    ap.add_argument("--out", default=None, help="patch 输出目录，默认 <root>/patches")
    ap.add_argument("--labels", default=None, help="逗号分隔标签名，默认自动探测")
    ap.add_argument("--patch-size", type=int, default=512)
    ap.add_argument("--format", choices=["png", "jpg"], default="png")
    ap.add_argument("--jpeg-quality", type=int, default=92)
    ap.add_argument("--max-region-bytes", type=int, default=256 * 1024 * 1024,
                    help="单次读取 ROI 的内存上限(字节)，超过则分条读")
    ap.add_argument("--limit", type=int, default=0, help="只处理前 N 个样本，0=全部")
    ap.add_argument("--max-patches", type=int, default=0,
                    help="每个 ROI 最多切多少 patch，0=不限制。"
                         "MIL 每例 1000~5000 instance 已是上限，"
                         "按固定 seed 均匀采样保证可复现")
    ap.add_argument("--overwrite", action="store_true",
                    help="删除已存在 patch 重切（默认跳过已存在文件）")
    args = ap.parse_args()

    root = Path(args.root)
    out_root = Path(args.out) if args.out else root / "patches"
    out_root.mkdir(parents=True, exist_ok=True)

    labels = ([s.strip() for s in args.labels.split(",") if s.strip()]
              if args.labels else
              sorted(d.name for d in root.iterdir()
                     if d.is_dir() and not d.name.startswith((".", "_"))))

    jobs = load_rois(root, labels, out_root)
    if not jobs:
        sys.exit("没有找到可处理的任务。确认 roi_json/ 下已有 <组>/<样本>/<样本>_coords.json")

    if args.limit:
        jobs = jobs[: args.limit]

    total_est = 0
    print(f"待处理样本: {len(jobs)}")
    summary, t0 = [], time.time()
    for i, (svs, lb, rois, out_dir) in enumerate(jobs, 1):
        n_exist = sum(1 for _ in out_dir.glob(f"*.{args.format}")) if out_dir.is_dir() else 0
        if n_exist and not args.overwrite:
            print(f"[{i}/{len(jobs)}] {lb}/{svs.stem} 已有 {n_exist} 个 patch，"
                  f"补切缺失部分...", flush=True)
        print(f"[{i}/{len(jobs)}] {lb} | {svs.name} | {len(rois)} ROI ...",
              flush=True)
        rec = crop_one(svs, rois, out_dir, args)
        rec["group"] = lb
        summary.append(rec)
        total_est += rec["new"]
        print(f"    新增 {rec['new']} | 跳过 {rec['skipped']} | "
              f"{rec.get('secs', 0)}s  [{rec['status']}]"
              + (f"  {rec['note']}" if rec["note"] else ""))
        if rec["status"] == "disk_full":
            print("\n🚨 磁盘已满，安全中止。清理空间后重跑同一命令即可续传。")
            break

    if summary:
        cols = ["slide", "group", "n_roi", "new", "skipped", "roi_patches",
                "secs", "status", "note"]
        with open(out_root / "crop_summary.csv", "w", newline="",
                  encoding="utf-8-sig") as f:
            wr = csv.DictWriter(f, fieldnames=cols, extrasaction="ignore")
            wr.writeheader()
            wr.writerows(summary)

    ok = sum(1 for r in summary if r["status"] == "ok")
    print("\n" + "=" * 62)
    print(f"完成 {len(summary)}/{len(jobs)} 个样本   正常: {ok}   异常: {len(summary) - ok}")
    print(f"本次新增 patch: {total_est}")
    print(f"输出: {out_root}")
    print(f"汇总: {out_root / 'crop_summary.csv'}")
    print(f"耗时: {time.time() - t0:.1f}s")

    if args.format == "png":
        print("\n提示: PNG 每张约 300~500KB。若样本量大、磁盘紧张，"
              "可用 --format jpg --jpeg-quality 92 重切，体积约降到 1/4。")
    (out_root / "successful").write_text("successful", encoding="utf-8")


if __name__ == "__main__":
    main()
