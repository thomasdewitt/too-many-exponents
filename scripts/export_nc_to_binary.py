"""Convert analysis-results/4096/*.nc to per-case .bin + .json for web use.

Each .nc file becomes:
  <case>.bin   - all variables concatenated as Float32 (little-endian)
  <case>.json  - manifest: {dims, attrs, variables: {name: {offset, length, dims}}}

A top-level index.json lists all cases with their input attrs (H, C1, alpha,
threshold, etc.) so a website can build a case selector without fetching every
manifest.

JavaScript usage:
  const idx = await fetch('index.json').then(r => r.json());
  const m   = await fetch(`${case}.json`).then(r => r.json());
  const buf = await fetch(`${case}.bin`).then(r => r.arrayBuffer());
  const v   = m.variables['sandbox_renyi_q2_y'];
  const arr = new Float32Array(buf, v.offset * 4, v.length);
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import xarray as xr


DEFAULT_SRC = Path("analysis-results/4096")
SITE_ASSETS = Path("site/too-many-exponents-assets")


def _json_safe(value):
    if isinstance(value, np.generic):
        value = value.item()
    if isinstance(value, float) and not np.isfinite(value):
        return None
    if isinstance(value, (int, float, str, bool)) or value is None:
        return value
    return str(value)


def _safe_attrs(attrs) -> dict:
    return {k: _json_safe(v) for k, v in attrs.items()}


def export_case(nc_path: Path, out_dir: Path) -> dict:
    """Write <case>.bin and <case>.json, return index entry."""
    ds = xr.open_dataset(nc_path)
    stem = nc_path.stem
    bin_path = out_dir / f"{stem}.bin"
    json_path = out_dir / f"{stem}.json"

    manifest = {
        "dims": {k: int(v) for k, v in ds.sizes.items()},
        "attrs": _safe_attrs(ds.attrs),
        "variables": {},
    }
    chunks: list[bytes] = []
    offset_floats = 0  # in units of float32 elements

    for vname in ds.data_vars:
        da = ds[vname]
        arr = np.ascontiguousarray(da.values, dtype="<f4").ravel()
        manifest["variables"][vname] = {
            "offset": offset_floats,
            "length": int(arr.size),
            "dims": list(da.dims),
            "shape": [int(s) for s in da.shape],
            "attrs": _safe_attrs(da.attrs),
        }
        chunks.append(arr.tobytes())
        offset_floats += arr.size

    with bin_path.open("wb") as f:
        for c in chunks:
            f.write(c)
    with json_path.open("w") as f:
        json.dump(manifest, f, separators=(",", ":"))

    ds.close()
    return {
        "case": stem,
        "bin": bin_path.name,
        "manifest": json_path.name,
        "attrs": manifest["attrs"],
        "bin_bytes": bin_path.stat().st_size,
        "n_variables": len(manifest["variables"]),
    }


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--src", type=Path, default=DEFAULT_SRC,
                    help=f"directory of .nc files (default: {DEFAULT_SRC})")
    ap.add_argument("--dst", type=Path, default=None,
                    help=f"output directory (default: {SITE_ASSETS}/<src.name>)")
    args = ap.parse_args()

    src_dir = args.src
    dst_dir = args.dst if args.dst is not None else SITE_ASSETS / src_dir.name
    dst_dir.mkdir(parents=True, exist_ok=True)

    nc_files = sorted(src_dir.glob("*.nc"))
    if not nc_files:
        raise SystemExit(f"no .nc files under {src_dir}")

    index = []
    total_bin = 0
    for p in nc_files:
        entry = export_case(p, dst_dir)
        index.append(entry)
        total_bin += entry["bin_bytes"]
        print(f"  {p.name} -> {entry['bin_bytes']/1024:.1f} KB, {entry['n_variables']} vars")

    with (dst_dir / "index.json").open("w") as f:
        json.dump({"cases": index}, f, indent=2)

    print(f"\nwrote {len(nc_files)} cases to {dst_dir}")
    print(f"total .bin size: {total_bin/1024/1024:.2f} MB")


if __name__ == "__main__":
    main()
