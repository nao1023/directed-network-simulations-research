#!/usr/bin/env python3
"""既存のμ1=μ2=1 observer結果と新規のμ1=0.5,1.5結果を結合する。"""
from pathlib import Path
import argparse
import pandas as pd

parser = argparse.ArgumentParser()
parser.add_argument("--existing", type=Path, required=True)
parser.add_argument("--new", type=Path, required=True)
parser.add_argument("--output", type=Path, required=True)
args = parser.parse_args()

old = pd.read_csv(args.existing)
new = pd.read_csv(args.new)
if set(old.model) == {"SPIR"} or "SIR" not in old.model.unique():
    # 既存ファイルがSPIRのμ1=1だけの場合
    combined = pd.concat([old, new[new.model == "SPIR"]], ignore_index=True)
else:
    # 既存のSIRと既存SPIR（μ1=0.5,1,1.5）を保持し、新規SPIRだけ追加
    combined = pd.concat([old, new[new.model == "SPIR"]], ignore_index=True)
combined = combined.sort_values(["networkType", "phi", "model", "mu1", "P"])
args.output.parent.mkdir(parents=True, exist_ok=True)
combined.to_csv(args.output, index=False)
print(f"wrote {len(combined)} rows to {args.output}")
