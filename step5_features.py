#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""第五步：按患者划分 train/val + ViT 特征提取。

把原 S9(划分) 和 S10(提特征) 合并，并修掉原代码的三个问题。

修掉的问题
----------
1. 原 S10 cell 5 坐标解析 bug：
       xy = p.stem.split('_'); coords.append([int(xy[0]), int(xy[1])])
   文件名是 TCGA-A6-2678_ROI1_r0_c0_x18623_y3826，int("TCGA-A6-2678") 抛异常，
   被 except 吞掉 → 每张 patch 都跳过 → .pt 一个都存不下来。
   本脚本用 _x.._y.. 字段解析。

2. 原 S9 按 patch 随机划分 → 同一患者的 patch 同时进 train 和 val → 数据泄漏。
   本脚本按患者 ID 划分，保证同一患者的全部 patch 只出现在一侧。

3. 原流程先切 patch 再随机划分，导致"哪些 patch 属于哪个患者"只能靠文件名解析。
   本脚本保留 <样本> 子目录，直接从目录名取患者 ID。

输出
----
    <root>/split/<组>/train/<样本>/*.png       ← 复制(不移动，源数据保留)
    <root>/split/<组>/val/<样本>/*.png
    <root>/features.vit/<组>/train/<样本>.pt   ← {feats:[N,768], coords:[N,2], label}
    <root>/features.vit/<组>/val/<样本>.pt
    <root>/features.vit/feature_index.csv      ← 每个 .pt 的 patch 数、患者、组

用法:
    python step5_features.py --root /data/coad
    python step5_features.py --root /data/coad --val-ratio 0.3 --batch-size 64
"""

from __future__ import annotations

import argparse
import csv
import json
import random
import re
import shutil
import sys
import time
from pathlib import Path

import numpy as np

try:
    import torch
    import timm
    from torchvision import transforms
except ImportError as e:
    torch = timm = transforms = None
    _IMPORT_ERR = e


# ============================ 工具 ============================

_COORD_RE = re.compile(r"_x(\d+)_y(\d+)\.(?:png|jpg|jpeg)$", re.IGNORECASE)


def parse_coords(name: str) -> tuple[int, int] | None:
    """从 patch 文件名解析全局坐标。原代码这里是坏的。"""
    m = _COORD_RE.search(name)
    if not m:
        return None
    return int(m.group(1)), int(m.group(2))


def infer_label(group: str) -> int:
    """从目录名推断二分类标签。支持 High/Low、1/0、high/low。

    不能确定时返回 -1，调用方必须检查 —— 原代码把不确定的情况静默判为 0。
    """
    g = str(group).strip().lower()
    if g in ("high", "h", "1", "1.0", "positive", "pos", "risk"):
        return 1
    if g in ("low", "l", "0", "0.0", "negative", "neg"):
        return 0
    return -1


def list_images(d: Path) -> list[Path]:
    return sorted([p for p in d.glob("*.png")] + [p for p in d.glob("*.jpg")]
                  + [p for p in d.glob("*.jpeg")])


def write_json(path: Path, obj) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, indent=2, ensure_ascii=False),
                    encoding="utf-8")


# ============================ 划分 ============================

def split_patients(samples: list[str], val_ratio: float,
                   seed: int) -> tuple[list[str], list[str]]:
    """按患者划分。同组内尽量让 train/val 的患者数接近 val_ratio。"""
    s = sorted(samples)
    rng = random.Random(seed)
    rng.shuffle(s)
    n_val = max(1, int(round(len(s) * val_ratio))) if len(s) > 1 else 0
    return s[n_val:], s[:n_val]


def do_split(root: Path, out_root: Path, val_ratio: float, seed: int,
             mode: str) -> dict:
    """把 patches_qc 按患者复制/链接到 split/<组>/<train|val>/<样本>/。"""
    src_root = root / "patches_qc"
    labels = sorted(d.name for d in src_root.iterdir()
                    if d.is_dir() and not d.name.startswith((".", "_")))
    stats = {}
    for lb in labels:
        patients = [d.name for d in (src_root / lb).iterdir() if d.is_dir()]
        if not patients:
            continue
        tr, va = split_patients(patients, val_ratio, seed)
        stats[lb] = {"train": tr, "val": va}
        print(f"[{lb}] 患者 {len(patients)} -> train {len(tr)} / val {len(va)}")
        for split_name, plist in (("train", tr), ("val", va)):
            for pid in plist:
                src = src_root / lb / pid
                dst = out_root / lb / split_name / pid
                if dst.exists():
                    continue
                if mode == "link":
                    dst.parent.mkdir(parents=True, exist_ok=True)
                    try:
                        dst.symlink_to(src.resolve(), target_is_directory=True)
                        continue
                    except OSError:
                        pass
                shutil.copytree(src, dst)
    write_json(out_root / "split_manifest.json", stats)
    print(f"划分清单: {out_root / 'split_manifest.json'}")
    return stats


# ============================ 特征提取 ============================

def build_extractor(model_name: str, device, weights: str = None):
    """Build feature extractor.

    weights=None uses timm defaults (needs internet for HF weights).
    Pass a local .pth/.safetensors path to load offline.
    """
    if weights:
        p = Path(weights)
        if not p.is_file():
            sys.exit(f"weights file not found: {p}")
        model = timm.create_model(model_name, pretrained=False, num_classes=0)
        sd = torch.load(p, map_location="cpu", weights_only=True)
        if isinstance(sd, dict) and "state_dict" in sd:
            sd = sd["state_dict"]
        elif isinstance(sd, dict) and "model" in sd:
            sd = sd["model"]
        sd = {(k[7:] if k.startswith("module.") else k): v
              for k, v in sd.items()}
        missing, unexpected = model.load_state_dict(sd, strict=False)
        missing = [k for k in missing if "head" not in k]
        if missing:
            print(f"WARN missing keys ({len(missing)}): {missing[:5]}")
        if unexpected:
            print(f"WARN unexpected keys ({len(unexpected)}): {unexpected[:5]}")
        print(f"loaded local weights: {p}")
    else:
        model = timm.create_model(model_name, pretrained=True, num_classes=0)
    model.to(device).eval()
    cfg = timm.data.resolve_model_data_config(model)
    return model, cfg


def extract_split(split_root: Path, feat_root: Path, labels, model, cfg,
                  device, batch_size: int, patch_size: int,
                  overwrite: bool, limit_samples: int = 0) -> list[dict]:
    rows = []
    for lb in labels:
        for split_name in ("train", "val"):
            base = split_root / lb / split_name
            if not base.is_dir():
                continue
            out_dir = feat_root / lb / split_name
            out_dir.mkdir(parents=True, exist_ok=True)
            patients = [d.name for d in base.iterdir() if d.is_dir()]
            if limit_samples > 0:
                patients = patients[:limit_samples]
            for pid in patients:
                dst = out_dir / f"{pid}.pt"
                if dst.exists() and not overwrite:
                    print(f"  [跳过] {lb}/{split_name}/{pid}.pt 已存在")
                    continue
                files = list_images(base / pid)
                if not files:
                    print(f"  [跳过] {lb}/{split_name}/{pid} 没有图片")
                    continue
                imgs, coords, bad = [], [], 0
                for p in files:
                    xy = parse_coords(p.name)
                    if xy is None:
                        bad += 1
                        continue
                    coords.append(list(xy))
                    imgs.append(p)
                if not imgs:
                    print(f"  [跳过] {lb}/{split_name}/{pid} 全部文件名无法解析坐标")
                    continue
                if bad:
                    print(f"  [警告] {lb}/{split_name}/{pid}: {bad}/{len(files)} "
                          f"个文件名不含 _x.._y..，已跳过")

                tf = transforms.Compose([
                    transforms.Resize((patch_size, patch_size)),
                    transforms.ToTensor(),
                    transforms.Normalize(cfg["mean"], cfg["std"]),
                ])

                from PIL import Image
                feats, kept = [], []
                with torch.no_grad():
                    for i in range(0, len(imgs), batch_size):
                        tensors, chunk_coords = [], []
                        for p in imgs[i:i + batch_size]:
                            try:
                                tensors.append(tf(Image.open(p).convert("RGB")))
                            except Exception:
                                continue
                            # 只有成功读取的图片才记录坐标，保证与 feats 严格对齐
                            chunk_coords.append(parse_coords(p.name))
                        if not tensors:
                            continue
                        x = torch.stack(tensors).to(device)
                        feats.append(model(x).cpu().numpy())
                        kept.extend(chunk_coords)
                if not feats:
                    print(f"  [跳过] {lb}/{split_name}/{pid} 特征提取失败")
                    continue
                F = np.concatenate(feats).astype(np.float32)
                if F.shape[0] != len(kept):
                    print(f"  [警告] {lb}/{split_name}/{pid} 特征/坐标数量不一致 "
                          f"({F.shape[0]} vs {len(kept)})，跳过该样本")
                    continue
                coords_arr = np.array(kept, np.int64)
                torch.save({"feats": F, "coords": coords_arr,
                            "label": lab_map[lb],
                            "slide": pid, "group": lb, "split": split_name},
                           dst)
                rows.append({"slide": pid, "group": lb, "split": split_name,
                             "n_patches": int(F.shape[0]), "feat_dim": int(F.shape[1])})
                print(f"  ✅ {lb}/{split_name}/{pid}.pt  {F.shape}")
    return rows


def main() -> None:
    if timm is None:
        sys.exit(f"需要 torch/timm/torchvision:  pip install torch timm torchvision "
                 f"({_IMPORT_ERR})")

    ap = argparse.ArgumentParser(
        description="按患者划分 train/val + ViT 特征提取",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument("--root", required=True)
    ap.add_argument("--split-out", default=None,
                    help="划分输出目录，默认 <root>/split")
    ap.add_argument("--feat-out", default=None,
                    help="特征输出目录，默认 <root>/features.vit")
    ap.add_argument("--val-ratio", type=float, default=0.3)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--mode", choices=["copy", "link"], default="copy",
                    help="copy 复制图片；link 用软链接(同盘省空间)")
    ap.add_argument("--model", default="vit_base_patch16_224",
                    help="timm 模型名。vit_base_patch16_224 -> 768 维")
    ap.add_argument("--weights", default=None,
                    help="本地权重文件(.pth/.safetensors)，离线服务器用；缺省则联网拉取")
    ap.add_argument("--batch-size", type=int, default=32)
    ap.add_argument("--patch-size", type=int, default=224,
                    help="ViT 输入边长")
    ap.add_argument("--skip-split", action="store_true",
                    help="划分已完成，只做特征提取")
    ap.add_argument("--skip-extract", action="store_true",
                    help="只做划分，不提特征")
    ap.add_argument("--limit-samples", type=int, default=0,
                    help="每个(组,划分)只提取前 N 个样本，0=全部；用于先验证权重和流程")
    ap.add_argument("--overwrite", action="store_true")
    args = ap.parse_args()

    root = Path(args.root)
    split_root = Path(args.split_out) if args.split_out else root / "split"
    feat_root = Path(args.feat_out) if args.feat_out else root / "features.vit"
    split_root.mkdir(parents=True, exist_ok=True)

    # ---- 1. 按患者划分 ----
    if not args.skip_split:
        print("=" * 30, "按患者划分 train/val", "=" * 30)
        do_split(root, split_root, args.val_ratio, args.seed, args.mode)
    if args.skip_extract:
        return

    labels = sorted(d.name for d in split_root.iterdir()
                    if d.is_dir() and not d.name.startswith((".", "_")))
    if not labels:
        sys.exit(f"{split_root} 下没有标签目录")
    if len(labels) != 2:
        sys.exit(f"期望 2 个标签目录，实际 {len(labels)} 个: {labels}")
    lab_map = {lb: infer_label(lb) for lb in labels}
    unknown = [lb for lb, v in lab_map.items() if v < 0]
    if unknown:
        sys.exit(f"无法从目录名判断标签: {unknown}\n"
                 f"请把目录改名为 High/Low（或 1/0），"
                 f"或用 --label-map '目录名=0或1' 显式指定。")
    if lab_map[labels[0]] == lab_map[labels[1]]:
        sys.exit(f"两个目录被判成同一标签: {lab_map}")
    print(f"标签映射: {lab_map}")

    # ---- 2. ViT 特征提取 ----
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    print(f"\n设备: {device}")
    print(f"加载模型 {args.model} ...")
    model, cfg = build_extractor(args.model, device, args.weights)
    dummy = torch.zeros(1, 3, args.patch_size, args.patch_size).to(device)
    with torch.no_grad():
        dim = model(dummy).shape[-1]
    print(f"特征维度: {dim}")
    if dim != 768:
        print(f"⚠️ 注意: 下游 MIL 写死 feature_dim=768。"
              f"当前模型输出 {dim} 维，需同步修改模型定义。")

    t0 = time.time()
    rows = extract_split(split_root, feat_root, labels, model, cfg, device,
                         args.batch_size, args.patch_size, args.overwrite,
                         args.limit_samples)
    if rows:
        with open(feat_root / "feature_index.csv", "w", newline="",
                  encoding="utf-8-sig") as f:
            wr = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            wr.writeheader()
            wr.writerows(rows)
    print("\n" + "=" * 62)
    print(f"样本数: {len(rows)}   特征目录: {feat_root}")
    print(f"索引: {feat_root / 'feature_index.csv'}")
    print(f"耗时: {time.time() - t0:.1f}s")
    (feat_root / "successful").write_text("successful", encoding="utf-8")


if __name__ == "__main__":
    main()
