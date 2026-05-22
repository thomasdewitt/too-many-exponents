"""Helper to load the empirical_relationships .bin + .json tables as DataFrames.

Usage:
    from load_tables import load_table
    df = load_table("exponents_canonical")
"""
from __future__ import annotations
import json
from pathlib import Path
import numpy as np
import pandas as pd

DEFAULT_DIR = Path(__file__).resolve().parent.parent / "too-many-exponents-assets" / "empirical_relationships"

DTYPE_MAP = {"float32": np.float32, "uint8": np.uint8, "uint32": np.uint32}


def load_table(stem: str, root: Path = DEFAULT_DIR) -> pd.DataFrame:
    root = Path(root)
    bin_path = root / f"{stem}.bin"
    json_path = root / f"{stem}.json"
    with json_path.open() as f:
        manifest = json.load(f)
    raw = bin_path.read_bytes()

    cols = {}
    for name, c in manifest["columns"].items():
        dtype = DTYPE_MAP[c["dtype"]]
        off = c["byte_offset"]
        n = c["length"]
        arr = np.frombuffer(
            raw, dtype=np.dtype(dtype).newbyteorder("<"),
            count=n, offset=off,
        ).copy()
        if c["type"] == "categorical":
            cats = c["categories"]
            cols[name] = pd.Categorical.from_codes(arr.astype(int), categories=cats)
        else:
            cols[name] = arr
    return pd.DataFrame(cols)


if __name__ == "__main__":
    for stem in [
        "exponents_canonical",
        "exponents_pooled",
        "exponents_fbm_8192_canonical",
        "exponents_canonical_qpooled",
        "exponents_fbm_8192_canonical_qpooled",
        "exponents_pooled_qpooled",
    ]:
        df = load_table(stem)
        print(f"=== {stem}  shape={df.shape} ===")
        print(df.head(2).to_string())
        print("...")
        print(f"cases: {df['case'].unique()[:6].tolist()}{' ...' if df['case'].nunique() > 6 else ''}")
        print()
