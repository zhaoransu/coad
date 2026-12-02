#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""第四步：patch 质控（组织含量）+ Macenko 颜色标准化。

把原 S6(质控) 和 S8(颜色标准化) 合并成一步，一次读盘完成两件事。

为什么合并：
    质控和颜色标准化都要读全部 patch，分开做等于读两遍盘。
    合并后读盘次数减半，对几万张图规模差别明显。

质控判据（与原 S6 一致，默认参数相同）：
    灰度 < 230 的像素占比 >= 0.40 视为合格。

颜色标准化（Macenko，与原 S8 算法一致）：
    RGB -> 光密度 OD 空间 -> SVD 提取两个主染色向量(H/E) -> 浓度归一化 -> 重建 RGB。
    参考图从"组织含量最高且颜色标准差适中"的 patch 中自动挑选，
    替代原 S8 手工写死路径的做法。

输出:
    <root>/patches_qc/<组>/<样本>/<样本>_ROI.._x.._y...png
    <root>/color_norm_summary.csv    每张 patch 的组织占比/是否通过/是否标准化成功

用法:
    python step4_qc_color.py --root /data/coad
    python step4_qc_color.py --root /data/coad --skip-color    # 只做质控
"""

from __future__ import annotations

import argparse
import csv
import sys
import time
from pathlib import Path

import numpy as np
from PIL import Image

try:
    import cv2
except ImportError:
    sys.exit("需要 opencv-python:  pip install opencv-python")

try:
    from scipy import linalg
except ImportError:
    linalg = None


# ============================ 质控 ============================

def tissue_ratio(rgb: np.ndarray, gray_threshold: int) -> float:
    """灰度低于阈值的像素占比 = 组织含量代理。"""
    g = cv2.cvtColor(rgb, cv2.COLOR_RGB2GRAY)
    return float((g < gray_threshold).mean())


def read_rgb(path: Path) -> np.ndarray | None:
    """读图成 RGB。用 imdecode 绕开中文/UNC 路径下 cv2.imread 返回 None 的问题。"""
    try:
        buf = np.frombuffer(Path(path).read_bytes(), np.uint8)
    except OSError:
        return None
    img = cv2.imdecode(buf, cv2.IMREAD_COLOR)
    if img is None:
        return None
    return cv2.cvtColor(img, cv2.COLOR_BGR2RGB)


def write_rgb(path: Path, rgb: np.ndarray) -> bool:
    path.parent.mkdir(parents=True, exist_ok=True)
    bgr = cv2.cvtColor(rgb, cv2.COLOR_BGR2RGB)
    ok, buf = cv2.imencode(path.suffix or ".png", bgr)
    if not ok:
        return False
    path.write_bytes(buf.tobytes())
    return True


# ======================= Macenko 颜色标准化 =======================

class MacenkoNormalizer:
    """Macenko HE 染色归一化。与原 S8 的实现一致，修掉了两处静默失败。"""

    HERef = np.array([[0.5626, 0.2159, 0.4062],
                      [0.7201, 0.8012, 0.5581]])
    maxCRef = np.array([1.9705, 1.0308])

    def __init__(self, beta: float = 0.15, alpha: float = 1.0,
                 min_pixels: int = 100):
        self.beta, self.alpha, self.min_pixels = beta, alpha, min_pixels
        self.fitted = False

    # ---- 提取染色矩阵 ----
    def _stain_matrix(self, rgb: np.ndarray):
        if rgb.size == 0:
            return None, None
        OD = -np.log((rgb.astype(np.float64) + 1.0) / 255.0)
        OD = OD.reshape(-1, 3)
        ODhat = OD[(OD > self.beta).all(axis=1)]
        if ODhat.shape[0] < self.min_pixels:
            return None, None

        try:
            cov = np.cov(ODhat.T)
            eigvals, eigvecs = np.linalg.eigh(cov)
        except np.linalg.LinAlgError:
            return None, None
        if np.allclose(eigvecs, 0):
            return None, None
        eigvecs = eigvecs[:, [2, 1]]

        # 方向一致性：让第一个染色向量的 R 分量为正
        if eigvecs[0, 0] < 0:
            eigvecs[:, 0] *= -1
        if eigvecs[0, 1] < 0:
            eigvecs[:, 1] *= -1

        That = ODhat @ eigvecs
        phi = np.arctan2(That[:, 1], That[:, 0])
        minPhi = np.percentile(phi, self.alpha)
        maxPhi = np.percentile(phi, 100.0 - self.alpha)

        vMin = eigvecs @ np.array([np.cos(minPhi), np.sin(minPhi)])
        vMax = eigvecs @ np.array([np.cos(maxPhi), np.sin(maxPhi)])

        # HE 形状保持 (2,3)：行=染色剂，列=RGB 通道
        HE = np.array([vMin, vMax]) if vMin[0] > vMax[0] else np.array([vMax, vMin])

        try:
            C = OD @ np.linalg.pinv(HE)
        except np.linalg.LinAlgError:
            return None, None
        if C.shape[0] == 0:
            return None, None
        maxC = np.percentile(C, 99, axis=0)
        if not np.all(np.isfinite(maxC)) or np.any(maxC <= 0):
            return None, None
        return HE, maxC

    def fit(self, rgb: np.ndarray) -> bool:
        HE, maxC = self._stain_matrix(rgb)
        if HE is None:
            return False
        self.HERef, self.maxCRef = HE, maxC
        self.fitted = True
        return True

    def normalize(self, rgb: np.ndarray) -> np.ndarray | None:
        if not self.fitted:
            return None
        h, w, _ = rgb.shape
        HE, maxC = self._stain_matrix(rgb)
        if HE is None:
            return None
        OD = -np.log((rgb.astype(np.float64) + 1.0) / 255.0).reshape(-1, 3)
        try:
            C = OD @ np.linalg.pinv(HE)
        except np.linalg.LinAlgError:
            return None
        scale = self.maxCRef / np.maximum(maxC, 1e-8)
        C = C * scale
        resp = (C @ self.HERef).reshape(h, w, 3)
        out = np.exp(-resp) * 255.0
        # 与正向 (src+1) 对应，补回 +1 再裁剪
        out = np.clip(out, 0, 255)
        return out.astype(np.uint8)


def pick_reference(src_root: Path, n_cand: int = 200) -> tuple[Path | None, str]:
    """自动挑参考图：组织含量高 + 颜色统计适中（避开全白/全黑/过染的）。

    返回 (路径, 说明)。找不到返回 (None, 原因)。
    """
    cands = []
    for d in src_root.rglob("*"):
        if not d.is_file() or d.suffix.lower() not in (".png", ".jpg", ".jpeg"):
            continue
        rgb = read_rgb(d)
        if rgb is None:
            continue
        tr = tissue_ratio(rgb, 230)
        if tr < 0.35:
            continue
        std = float(rgb.astype(np.float32).std())
        mean = float(rgb.astype(np.float32).mean())
        if not (40 < mean < 235) or std < 25:
            continue
        cands.append((tr, -abs(std - 55.0), d))
        if len(cands) >= n_cand * 5:
            break
    if not cands:
        return None, "未找到组织含量 >= 0.35 且颜色统计正常的候选 patch"
    cands.sort(key=lambda t: (-t[0], t[1]))
    for tr, _, d in cands[:n_cand]:
        rgb = read_rgb(d)
        if rgb is None:
            continue
        norm = MacenkoNormalizer()
        if norm.fit(rgb):
            return d, f"组织占比 {tr:.2f}"
    return None, "候选 patch 均无法提取染色矩阵（背景过多或颜色过浅）"


# ============================ 主流程 ============================

def main() -> None:
    ap = argparse.ArgumentParser(
        description="patch 质控 + Macenko 颜色标准化",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument("--root", required=True, help="项目根目录（第一步输出所在）")
    ap.add_argument("--src", default=None, help="patch 源目录，默认 <root>/patches")
    ap.add_argument("--out", default=None,
                    help="输出目录，默认 <root>/patches_qc")
    ap.add_argument("--gray-threshold", type=int, default=230,
                    help="灰度低于此值算组织")
    ap.add_argument("--min-ratio", type=float, default=0.40,
                    help="组织占比合格线")
    ap.add_argument("--skip-color", action="store_true",
                    help="只做质控，不做颜色标准化")
    ap.add_argument("--ref", default=None,
                    help="手动指定参考图路径，默认自动挑选")
    ap.add_argument("--limit", type=int, default=0, help="每样本只处理前 N 张，0=全部")
    ap.add_argument("--overwrite", action="store_true")
    args = ap.parse_args()

    root = Path(args.root)
    src_root = Path(args.src) if args.src else root / "patches"
    out_root = Path(args.out) if args.out else root / "patches_qc"
    if not src_root.is_dir():
        sys.exit(f"patch 源目录不存在: {src_root}")

    labels = sorted(d.name for d in src_root.iterdir()
                    if d.is_dir() and not d.name.startswith((".", "_")))
    if not labels:
        sys.exit(f"{src_root} 下没有标签子目录")

    # ---- 参考图 ----
    norm = None
    if not args.skip_color:
        if args.ref:
            ref = Path(args.ref)
            if not ref.exists():
                sys.exit(f"参考图不存在: {ref}")
            rgb = read_rgb(ref)
            if rgb is None:
                sys.exit(f"参考图无法读取: {ref}")
            norm = MacenkoNormalizer()
            if not norm.fit(rgb):
                sys.exit("指定的参考图无法提取染色矩阵，请换一张组织更丰富的图")
            print(f"参考图(手动指定): {ref}")
        else:
            print("正在自动挑选参考图...")
            ref, why = pick_reference(src_root)
            if ref is None:
                sys.exit(f"自动挑选失败: {why}\n请用 --ref 手动指定一张参考图，"
                         f"或加 --skip-color 只做质控。")
            rgb = read_rgb(ref)
            norm = MacenkoNormalizer()
            if not norm.fit(rgb):
                sys.exit(f"参考图 {ref} 提取染色矩阵失败，请用 --ref 换一张")
            print(f"参考图(自动): {ref}  ({why})")

    # ---- 逐样本处理 ----
    rows = []
    t0 = time.time()
    n_pass = n_fail = n_normed = n_normfail = 0
    for lb in labels:
        for sample_dir in sorted(p for p in (src_root / lb).iterdir() if p.is_dir()):
            sid = sample_dir.name
            files = sorted([p for p in sample_dir.glob("*.png")]
                           + [p for p in sample_dir.glob("*.jpg")])
            if args.limit:
                files = files[: args.limit]
            out_dir = out_root / lb / sid
            good = 0
            for f in files:
                rgb = read_rgb(f)
                if rgb is None:
                    rows.append({"slide": sid, "group": lb, "file": f.name,
                                 "tissue_ratio": "", "pass_qc": 0,
                                 "normed": 0, "note": "unreadable"})
                    n_fail += 1
                    continue
                tr = tissue_ratio(rgb, args.gray_threshold)
                passed = tr >= args.min_ratio
                if not passed:
                    rows.append({"slide": sid, "group": lb, "file": f.name,
                                 "tissue_ratio": round(tr, 4), "pass_qc": 0,
                                 "normed": 0, "note": "low_tissue"})
                    n_fail += 1
                    continue

                dst = out_dir / f.name
                normed, note = 0, ""
                if norm is not None:
                    if dst.exists() and not args.overwrite:
                        normed = 1
                        note = "exists"
                    else:
                        out_rgb = norm.normalize(rgb)
                        if out_rgb is None:
                            # 提取失败：保留原图，不让样本丢数据
                            normed, note = 0, "norm_failed_keep_original"
                            n_normfail += 1
                            if not write_rgb(dst, rgb):
                                rows.append({"slide": sid, "group": lb,
                                             "file": f.name,
                                             "tissue_ratio": round(tr, 4),
                                             "pass_qc": 1, "normed": 0,
                                             "note": "write_failed"})
                                n_fail += 1
                                continue
                        else:
                            if not write_rgb(dst, out_rgb):
                                rows.append({"slide": sid, "group": lb,
                                             "file": f.name,
                                             "tissue_ratio": round(tr, 4),
                                             "pass_qc": 1, "normed": 0,
                                             "note": "write_failed"})
                                n_fail += 1
                                continue
                            normed = 1
                            n_normed += 1
                else:
                    if not write_rgb(dst, rgb):
                        rows.append({"slide": sid, "group": lb, "file": f.name,
                                     "tissue_ratio": round(tr, 4), "pass_qc": 1,
                                     "normed": 0, "note": "write_failed"})
                        n_fail += 1
                        continue

                rows.append({"slide": sid, "group": lb, "file": f.name,
                             "tissue_ratio": round(tr, 4), "pass_qc": 1,
                             "normed": normed, "note": note})
                good += 1
                n_pass += 1

            print(f"[{lb}] {sid}: 合格 {good} / {len(files)}")

    # ---- 汇总 ----
    if rows:
        with open(root / "color_norm_summary.csv", "w", newline="",
                  encoding="utf-8-sig") as f:
            wr = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            wr.writeheader()
            wr.writerows(rows)

    print("\n" + "=" * 62)
    print(f"合格: {n_pass}   淘汰(组织不足/损坏): {n_fail}")
    if norm is not None:
        print(f"颜色标准化成功: {n_normed}   失败(保留原图): {n_normfail}")
    print(f"输出: {out_root}")
    print(f"明细: {root / 'color_norm_summary.csv'}")
    print(f"耗时: {time.time() - t0:.1f}s")
    if n_normfail:
        print(f"\n提示: {n_normfail} 张标准化失败已保留原图。"
              f"若比例很高，说明参考图选得不合适，用 --ref 换一张再跑。")
    (out_root / "successful").write_text("successful", encoding="utf-8")


if __name__ == "__main__":
    main()
