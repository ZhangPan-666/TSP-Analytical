"""Compute empirical runtime ratios from the single-prism and regional benchmark tables."""
import argparse
import csv
import math
from pathlib import Path
from statistics import fmean


def read(path):
    with path.open(newline="", encoding="utf-8-sig") as file:
        yield from csv.DictReader(file)


def slope(x, y):
    x, y = list(map(math.log, x)), list(map(math.log, y))
    mx, my = fmean(x), fmean(y)
    return math.fsum((a-mx)*(b-my) for a,b in zip(x,y)) / math.fsum((a-mx)**2 for a in x)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("prism_csv", type=Path)
    parser.add_argument("terrain_csv", type=Path)
    parser.add_argument("magnetic_csv", type=Path)
    args = parser.parse_args()
    times = ("joint_all20_mean_s", "Vz_mean_s", "all_components_mean_s")
    total = [0.0]*len(times)
    n = 0
    for row in read(args.prism_csv):
        for i,key in enumerate(times):
            value = float(row[key])
            if not math.isfinite(value) or value <= 0:
                raise ValueError(f"Invalid calibration time in {key}")
            total[i] += value
        n += 1
    if n == 0:
        raise ValueError("Empty prism calibration")
    joint, vz, separate = (t/n for t in total)
    print(f"Prism sites {n}, joint {joint*1e3:.6f} ms, Vz {vz*1e3:.6f} ms, "
          f"separate {separate*1e3:.6f} ms, separate/joint {separate/joint:.6f}")
    terrain = list(read(args.terrain_csv))
    magnetic = list(read(args.magnetic_csv))
    rows = terrain + magnetic
    for key in ("observations", "mpi_ranks", "stride", "method", "abs_tolerance", "rel_tolerance"):
        if len({r[key] for r in rows}) != 1:
            raise ValueError(f"Missing runs or mixed values of {key}")
    for r in rows:
        for key in ("total_seconds", "mean_point_seconds", "triangles", "mpi_ranks", "observations"):
            if not math.isfinite(float(r[key])) or float(r[key]) <= 0:
                raise ValueError(f"Invalid {key}")
    sites, ranks = int(rows[0]["observations"]), int(rows[0]["mpi_ranks"])
    print(f"Sites {sites}, ranks {ranks}, method {rows[0]['method']}, "
          f"statuses {sorted({r['status'] for r in rows})}")
    if {r["mode"] for r in terrain} != {"all20","vz"}:
        raise ValueError("Expected both gravity modes")
    grid = None
    for mode,cost in (("all20",joint), ("vz",vz)):
        group = sorted((r for r in terrain if r["mode"] == mode), key=lambda r:int(r["triangles"]))
        cells = [int(r["triangles"]) for r in group]
        if len(set(cells)) != len(cells) or len(cells) < 2 or (grid and grid != cells):
            raise ValueError("Unpaired or repeated gravity meshes")
        grid = cells
        wall = [float(r["total_seconds"]) for r in group]
        per_site = [float(r["mean_point_seconds"]) for r in group]
        estimate = cost * cells[-1] * math.ceil(sites/ranks)
        print(f"{mode}: wall {wall[0]:.6f} to {wall[-1]:.6f} s, ratio {wall[-1]/wall[0]:.6f}, "
              f"last step {wall[-1]/wall[-2]:.6f}, per-site slope {slope(cells,per_site):.6f}, "
              f"direct estimate {estimate/(365.25*86400):.6f} yr, estimate/wall {estimate/wall[-1]:.6g}")
    if sorted(r["mode"] for r in magnetic) != ["all10","vector"]:
        raise ValueError("Expected one pair of magnetic runs")
    if len({r["triangles"] for r in magnetic}) != 1:
        raise ValueError("Mismatched magnetic meshes")
    for row in magnetic:
        print(f"{row['mode']}: {float(row['total_seconds'])/60:.6f} min, "
              f"peak {float(row['max_rank_peak_mib']):.3f} MiB/rank")


if __name__ == "__main__":
    main()
