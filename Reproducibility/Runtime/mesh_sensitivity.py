"""Compare Vz, Vzz and Vzzz on the same observation grid using RT2 all20 output."""
import argparse
import csv
from pathlib import Path
import struct
import numpy as np


def read_fields(path):
    with path.open("rb") as stream:
        n, = struct.unpack("<i", stream.read(4))
    # Three coordinates, 20 fields and optionally the two RT2 status bytes per site.
    if n < 2 or path.stat().st_size not in (4 + 184*n, 4 + 186*n):
        raise ValueError(f"{path}: expected an all20 field file")
    data = np.memmap(path, mode="r", dtype="<f8", offset=4, shape=(23, n))
    if not np.isfinite(data).all():
        raise ValueError(f"{path}: nonfinite coordinates or fields")
    return data


def compare(rows, folder, cosine_weighted=False):
    """Report percentages relative to each finest-grid field's spatial standard deviation."""
    rows = sorted(rows, key=lambda row: float(row["spacing_deg"]), reverse=True)
    spacings = np.array([float(r["spacing_deg"]) for r in rows])
    if len(rows) < 2 or not (np.isfinite(spacings).all() and (spacings > 0).all()
                            and (np.diff(spacings) < 0).all()):
        raise ValueError("Provide at least two distinct positive source spacings")
    for key in ("method", "kernel_length_unit", "observations", "density"):
        if any(not r.get(key) for r in rows) or len({r[key] for r in rows}) != 1:
            raise ValueError(f"Different {key} across input files")
    ref = read_fields(folder / rows[-1]["result_file"])
    indices = [6, 12, 22]  # 3 coordinates followed by components in file order
    values = ref[indices]
    if ref.shape[1] != int(rows[-1]["observations"]):
        raise ValueError("Site count in header differs from the summary")
    weights = None
    if cosine_weighted:
        if np.any(np.abs(ref[1]) > 90):
            raise ValueError("Expected latitude in degrees in the second coordinate array")
        weights = np.cos(np.deg2rad(ref[1]))
    means = np.average(values, axis=1, weights=weights)
    scale = np.sqrt(np.average((values - means[:, None])**2, axis=1, weights=weights))
    if np.any(scale == 0):
        raise ValueError("A finest-grid field has no spatial variation")
    for row in rows[:-1]:
        fields = read_fields(folder / row["result_file"])
        if not np.array_equal(fields[:3], ref[:3]):
            raise ValueError("Observation order, coordinates or radius differ")
        delta = fields[indices] - values
        yield float(row["spacing_deg"]), 100*np.sqrt(np.average(delta**2, axis=1, weights=weights))/scale


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, help="RT2 folder with RuntimeSummary.csv and all20 files")
    parser.add_argument("--cosine-weighted", action="store_true",
                        help="Weight both the variance and the mean-square change by cos(latitude)")
    args = parser.parse_args()
    with (args.folder / "RuntimeSummary.csv").open(newline="", encoding="utf-8-sig") as file:
        rows = [r for r in csv.DictReader(file) if r["mode"] == "all20"]
    print("spacing_deg,Vz_percent,Vzz_percent,Vzzz_percent")
    for spacing, metrics in compare(rows, args.folder, args.cosine_weighted):
        print(f"{spacing:g}," + ",".join(f"{v:.10g}" for v in metrics))


if __name__ == "__main__":
    main()
