# -*- coding: utf-8 -*-
"""第一步：把原始 .svs 按 label.csv 分成 High / Low 两组。

只改下面 4 行配置就能跑。需要: pandas
    python step1_split_high_low.py
"""

from pathlib import Path
import shutil

import pandas as pd

# ============ 只改这里 ============
SVS_DIR = Path(r"F:\WSI.RAW\TCGA.COAD")    # 原始 .svs 所在文件夹（可以有子目录）
LABEL_CSV = Path(r"F:\WSI.RAW\label.csv")  # 两列: ID,label  (label=1→High, 0→Low)
OUT_DIR = Path(r"F:\CRC.dataset")          # 输出根目录，脚本会建 High/ 和 Low/
MODE = "copy"                              # "copy"=保留原文件(安全)  "move"=移动(省空间)
# =================================


def main() -> None:
    df = pd.read_csv(LABEL_CSV, encoding="utf-8-sig")   # 处理 BOM
    df.columns = [c.strip() for c in df.columns]
    if not {"ID", "label"} <= set(df.columns):
        raise SystemExit(f"label.csv 需要 ID 和 label 两列，实际是: {list(df.columns)}")
    df["ID"] = df["ID"].astype(str).str.strip()
    df["label"] = df["label"].astype(int)

    bad = sorted(set(df["label"]) - {0, 1})
    if bad:
        raise SystemExit(f"label 只能是 0/1，发现: {bad}")

    # 建立 文件名(小写) -> 路径 索引，一次遍历
    index = {}
    for p in SVS_DIR.rglob("*"):
        if p.is_file() and p.suffix.lower() == ".svs":
            index[p.stem.lower()] = p
    print(f"原始目录扫描到 {len(index)} 个 .svs；label.csv 有 {len(df)} 个样本")

    high_dir, low_dir = OUT_DIR / "High", OUT_DIR / "Low"
    high_dir.mkdir(parents=True, exist_ok=True)
    low_dir.mkdir(parents=True, exist_ok=True)

    n = {"High": 0, "Low": 0}
    missing = []
    for sid, label in zip(df["ID"], df["label"]):
        src = index.get(sid.lower())
        if src is None:
            missing.append(sid)
            continue
        group = "High" if label == 1 else "Low"
        dst = (high_dir if label == 1 else low_dir) / f"{sid}.svs"
        if dst.exists():
            n[group] += 1
            continue
        if MODE == "move":
            shutil.move(str(src), str(dst))
        else:
            shutil.copy2(src, dst)
        n[group] += 1

    print("-" * 50)
    print(f"High: {n['High']} 个   Low: {n['Low']} 个   合计: {n['High'] + n['Low']}")
    print(f"缺失: {len(missing)} 个")
    if missing:
        OUT_DIR.mkdir(parents=True, exist_ok=True)
        (OUT_DIR / "missing_samples.txt").write_text("\n".join(missing) + "\n", encoding="utf-8")
        print("缺失清单 ->", OUT_DIR / "missing_samples.txt")
        for sid in missing[:20]:
            print("   -", sid)
    print("输出目录:", high_dir, "|", low_dir)


if __name__ == "__main__":
    main()
