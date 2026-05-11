"""Write pandas DataFrames as .bin + .json for browser consumption.

Layout per table:
  <stem>.bin  - column data concatenated, padded to 4-byte alignment.
                  numeric    -> Float32 little-endian
                  bool       -> Uint8 (padded after column to 4-byte multiple)
                  non-numeric-> dictionary-encoded Uint32 indices
  <stem>.json - manifest:
      {
        "n_rows": int,
        "columns": {
          name: {
            "type": "numeric" | "bool" | "categorical",
            "dtype": "float32" | "uint8" | "uint32",
            "byte_offset": int,
            "length": int,           # number of elements (== n_rows)
            "categories": [str, ...] # only for categorical
          }
        }
      }

JavaScript:
  const view = (col) => {
    const c = manifest.columns[col];
    const buf = arrayBuffer.slice(c.byte_offset, c.byte_offset + c.length * BYTES[c.dtype]);
    return new TYPED[c.dtype](buf);
  };
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd


def _json_safe(v):
    if isinstance(v, np.generic):
        v = v.item()
    if isinstance(v, float) and not np.isfinite(v):
        return None
    if isinstance(v, (int, float, str, bool)) or v is None:
        return v
    return str(v)


def write_arrays_binary(arrays: dict, attrs: dict, stem: str,
                        out_dir: Path | str) -> dict:
    """Write named 1D arrays as concatenated Float32 .bin + JSON manifest.

    Matches the per-case layout written by ``export_nc_to_binary.py``:
        <stem>.bin  -> Float32 LE, all arrays back-to-back
        <stem>.json -> {"attrs": {...},
                         "variables": {name: {offset, length, shape}}}
    Offsets are in Float32 elements, not bytes.
    """
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    manifest = {"attrs": {k: _json_safe(v) for k, v in attrs.items()},
                "variables": {}}
    chunks: list[bytes] = []
    offset = 0
    for name, arr in arrays.items():
        a = np.ascontiguousarray(np.asarray(arr), dtype="<f4").ravel()
        manifest["variables"][name] = {
            "offset": offset, "length": int(a.size), "shape": [int(a.size)],
        }
        chunks.append(a.tobytes())
        offset += a.size

    bin_path = out_dir / f"{stem}.bin"
    json_path = out_dir / f"{stem}.json"
    with bin_path.open("wb") as f:
        for c in chunks:
            f.write(c)
    with json_path.open("w") as f:
        json.dump(manifest, f, separators=(",", ":"))
    return manifest


def _pad_to(n_bytes: int, alignment: int = 4) -> int:
    rem = n_bytes % alignment
    return 0 if rem == 0 else alignment - rem


def write_table_binary(
    df: pd.DataFrame,
    stem: str,
    out_dir: Path | str,
) -> dict:
    """Write df to <out_dir>/<stem>.bin + <stem>.json. Returns the manifest."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    manifest = {"n_rows": int(len(df)), "columns": {}}
    chunks: list[bytes] = []
    byte_offset = 0

    for col in df.columns:
        s = df[col]
        if pd.api.types.is_bool_dtype(s):
            arr = s.to_numpy(dtype=np.uint8)
            data = arr.tobytes()
            manifest["columns"][col] = {
                "type": "bool",
                "dtype": "uint8",
                "byte_offset": byte_offset,
                "length": int(arr.size),
            }
            chunks.append(data)
            byte_offset += len(data)
            pad = _pad_to(byte_offset)
            if pad:
                chunks.append(b"\x00" * pad)
                byte_offset += pad
        elif pd.api.types.is_numeric_dtype(s):
            arr = s.to_numpy(dtype="<f4")  # Float32 LE; preserves NaN
            data = arr.tobytes()
            manifest["columns"][col] = {
                "type": "numeric",
                "dtype": "float32",
                "byte_offset": byte_offset,
                "length": int(arr.size),
            }
            chunks.append(data)
            byte_offset += len(data)
        else:
            # categorical / strings
            vals = s.astype(object).where(s.notna(), "").astype(str).to_numpy()
            cats, codes = np.unique(vals, return_inverse=True)
            idx = codes.astype("<u4")
            data = idx.tobytes()
            manifest["columns"][col] = {
                "type": "categorical",
                "dtype": "uint32",
                "byte_offset": byte_offset,
                "length": int(idx.size),
                "categories": cats.tolist(),
            }
            chunks.append(data)
            byte_offset += len(data)

    bin_path = out_dir / f"{stem}.bin"
    json_path = out_dir / f"{stem}.json"
    with bin_path.open("wb") as f:
        for c in chunks:
            f.write(c)
    with json_path.open("w") as f:
        json.dump(manifest, f, separators=(",", ":"))
    return manifest
