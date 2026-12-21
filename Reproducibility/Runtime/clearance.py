"""Relate changes between the two finest terrain meshes to radial clearance."""
import argparse
import csv
from pathlib import Path
import struct
import numpy as np
from mesh_sensitivity import read_fields


def heights(path, spacing):
    """Read the cell-centred height grid stored by the RT2 parameter writer."""
    with path.open("rb") as stream:
        magic, count = struct.unpack("<8si", stream.read(12))
        if not magic.startswith(b"TSPRT2T") or not 1 <= count <= 32:
            raise ValueError(f"{path}: invalid RT2 header")
        stream.seek(16*8, 1)
        for _ in range(count):
            step, n = struct.unpack("<dQ", stream.read(16))
            if step == spacing:
                shape = (round(180/step), round(360/step))
                if n != shape[0]*shape[1]:
                    raise ValueError("Inconsistent terrain grid")
                return np.memmap(path, mode="r", dtype="<f8", offset=stream.tell(), shape=shape)
            stream.seek(8*n, 1)
    raise ValueError(f"No {spacing} degree grid in {path}")


def direction(lon, lat):
    return np.stack((np.cos(lat)*np.cos(lon), np.cos(lat)*np.sin(lon), np.sin(lat)), axis=-1)


def radius(lat, height):
    f = 1/298.257223563
    e2 = f*(2-f)
    n = 6378137/np.sqrt(1-e2*np.sin(lat)**2)
    return np.hypot((n+height)*np.cos(lat), (n*(1-e2)+height)*np.sin(lat)) / 1000


def clearance(grid, coordinates):
    """Distance in km along each radial ray to the interpolated top of a nonpolar RT2 cell."""
    lon, lat = np.deg2rad(coordinates[:2])
    step = np.pi/grid.shape[0]
    j = np.floor((lon+np.pi)/step-.5).astype(int)
    offset = lon+np.pi-(j+.5)*step
    # Each east-west edge is a great-circle arc. Identify the band at this longitude.
    flat = np.arctan(np.tan(lat)*np.cos(step/2)/np.cos(offset-step/2))
    i = np.floor((flat+np.pi/2)/step-.5).astype(int)
    if np.any((i < 0) | (i+1 >= grid.shape[0])):
        raise ValueError("Polar fans are outside the RT2 window")
    u = direction(lon, lat)

    def vertex(row, column):
        p = -np.pi/2+(row+.5)*step
        l = -np.pi+(column+.5)*step
        return direction(l, p), radius(p, grid[row, column % grid.shape[1]])

    a, ha = vertex(i, j)
    d, hd = vertex(i+1, j+1)
    # The SW-NE diagonal joins a and d. Pick the third vertex by its side of this plane.
    upper = np.einsum("ij,ij->i", np.cross(a, d-a), u-a) >= 0
    b, hb = vertex(i+upper, j+(~upper))
    matrix = np.stack((a, b-a, d-a), axis=2)
    weights = np.linalg.solve(matrix, u[..., None])[..., 0]
    wb, wd = (weights[:, 1:]/weights[:, :1]).T
    wa = 1-wb-wd
    if not np.all(np.isfinite(weights)) or min(wa.min(), wb.min(), wd.min()) < -1e-8:
        raise ValueError("Site falls outside the selected spherical triangle")
    return coordinates[2] - (wa*ha + wb*hb + wd*hd)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, help="RT2 directory with RuntimeSummary.csv and field files")
    parser.add_argument("terrain", type=Path, help="Terrain.dat from the same run")
    args = parser.parse_args()
    with (args.folder / "RuntimeSummary.csv").open(newline="", encoding="utf-8-sig") as file:
        rows = [r for r in csv.DictReader(file) if r["mode"] == "all20"]
    if len(rows) < 2:
        raise ValueError("Expected at least two terrain spacings")
    fine, coarse = sorted(rows, key=lambda r: float(r["spacing_deg"]))[:2]
    if float(coarse["spacing_deg"]) <= float(fine["spacing_deg"]) or fine["density"] != coarse["density"]:
        raise ValueError("Expected distinct spacings and matching densities")
    if any(r["kernel_length_unit"] != "km" or r["method"] != "p1" for r in (coarse, fine)):
        raise ValueError("Expected continuous RT2 layers in km")
    fields = [read_fields(args.folder / r["result_file"]) for r in (coarse, fine)]
    if not np.array_equal(fields[0][:3], fields[1][:3]):
        raise ValueError("Different sites on the two meshes")
    delta2 = (fields[0][[6, 12, 22]]-fields[1][[6, 12, 22]])**2
    total = delta2.sum(axis=1)
    if np.any(total == 0):
        raise ValueError("At least one component is unchanged")
    print("spacing_deg,sites,maximum_gap_km,Vz_share_percent,Vzz_share_percent,Vzzz_share_percent")
    for row in (fine, coarse):
        step = float(row["spacing_deg"])
        gap = clearance(heights(args.terrain, step), fields[0][:3])
        if not np.isfinite(gap).all() or gap.min() <= 0:
            raise ValueError("Expected exterior observations")
        k = len(gap)//4
        if k == 0:
            raise ValueError("Fewer than four sites")
        selected = np.argsort(gap, kind="stable")[:k]
        values = 100*delta2[:, selected].sum(axis=1)/total
        print(f"{step:g},{k},{gap[selected[-1]]:.9f}," + ",".join(f"{v:.9f}" for v in values))


if __name__ == "__main__":
    main()
