#!/bin/bash
# Reads the open-loop results (MuSA writes pickled, blosc-compressed DataFrames per cell).
cd "$HOME/forkairos-check/run_yeso"
"$HOME/forkairos-check/env/bin/python" - << 'EOF'
import glob, pickle, blosc
import numpy as np
for f in sorted(glob.glob("DATA/RESULTS/*.blp"))[:9]:
    with open(f, "rb") as h:
        d = pickle.loads(blosc.decompress(h.read()))
    ol = d
    if f.endswith("20_20.pkl.blp"):
        print("columns:", list(ol.columns), "rows:", len(ol))
        print(ol.iloc[[0, 24, 72, len(ol) - 1]].to_string()[:1800])
    num = ol.select_dtypes("number")
    print(f.split("/")[-1], "rows", len(ol), "NaN", int(num.isna().sum().sum()),
          {c: round(float(num[c].max()), 3) for c in num.columns[:6]})
EOF
