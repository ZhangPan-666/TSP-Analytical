"""Independent shell formulas in file order. All field files stay in a temporary directory."""
import argparse
import os
import struct
import subprocess
import tempfile
from decimal import Decimal as D, localcontext
from pathlib import Path

from VerifyWorkflow import ROOT, executable

PI = D("3.141592653589793238462643383279502884197169399375105820974944592307816406286209")
A, B = 6341000, 6371000
TARGET = D("1e-16")
VERTICES = [(1, 0, 0), (0, 1, 0), (-1, 0, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]
FACES = [(4, i, (i+1) % 4) for i in range(4)] + [(5, (i+1) % 4, i) for i in range(4)]


def gravity(radius, density):
    """Fixed local Cartesian derivatives at the site, G = 1."""
    r, a, b = map(D, (radius, A, B))
    c = 4 * PI * density / 3
    edge = min(max(r, a), b)
    enclosed = c * (edge - a) * (edge**2 + a*edge + a**2)
    v = [D(0)] * 20
    v[0] = enclosed/r + 2*PI*density*(b-edge)*(b+edge)
    v[3] = -enclosed/r**2
    v[4] = v[6] = v[3]/r
    v[9] = -2*v[4] - (3*c if a < r < b else 0)
    v[12] = v[16] = (v[9]-v[4])/r
    v[19] = -2*v[12]
    return v


def expected(radius, magnetic):
    if not magnetic:
        return gravity(radius, 2670)
    # The chosen equatorial site puts the Cartesian magnetization along local up.
    v = gravity(radius, 1)
    return [v[i] for i in (3, 7, 8, 9, 12, 13, 16, 17, 18, 19)]


def write_case(path, sites, magnetic):
    properties = [1, 0, 0] if magnetic else [2670]
    with path.open("wb") as stream:
        stream.write(struct.pack("<8sdd4i", b"TSPMSI1", float(TARGET), float(TARGET),
                                 len(VERTICES), len(FACES), len(properties), 0))
        for vertex in VERTICES:
            stream.write(struct.pack("<3d", *vertex))
        for value in [B, A] + properties:
            stream.write(struct.pack("<d", value) * len(VERTICES))
        for face in FACES:
            stream.write(struct.pack("<3i", *face))
        stream.write(struct.pack("<i", len(sites)))
        for column in zip(*sites):
            stream.write(struct.pack(f"<{len(sites)}d", *column))


def verify(raw, sites, magnetic):
    count = len(sites)
    fields = 10 if magnetic else 20
    n, *values = struct.unpack(f"<i{count*(3+fields)}d", raw)
    if n != count or values[:3*n] != [x for col in zip(*sites) for x in col]:
        raise ValueError("Observation order or coordinates changed")
    peak_rel = peak_zero = D(0)
    with localcontext() as ctx:
        ctx.prec = 70
        mass = 4*PI*(1 if magnetic else 2670)*(B**3-A**3)/3
        for i, (_, _, radius) in enumerate(sites):
            for k, ref in enumerate(expected(radius, magnetic)):
                value = D.from_float(values[(k+3)*n+i])
                if not value.is_finite():
                    raise ValueError(f"Nonfinite result at site {i}, component {k}")
                if ref:
                    peak_rel = max(peak_rel, abs((value-ref)/ref))
                else:
                    order = (k > 0) + (k > 3) + (k > 9) + int(magnetic)
                    peak_zero = max(peak_zero, abs(value)*B**(order+1)/mass)
    print(f"{fields*n} values: max relative {peak_rel:.4E}, max scaled zero {peak_zero:.4E}")
    if max(peak_rel, peak_zero) > TARGET:
        raise ValueError("Shell reference error exceeds target")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bin-dir", type=Path, default=ROOT / "build")
    args = parser.parse_args()
    env = dict(os.environ, TSP_MMSI_METHOD="classic", TSP_MMSI_NEAR_DEGREES="1")
    env.pop("TSP_MMSI_MAX_NODES", None)
    with tempfile.TemporaryDirectory(prefix="tsp-shell-") as tmp:
        folder = Path(tmp)
        for magnetic in [False, True]:
            sites = [(0, 0, B+1)] if magnetic else [(34, 17, B+1), (-164, -4, B-1), (85, 67, A-1)]
            tag = "M" if magnetic else "G"
            name = "Magnetization" if magnetic else "Mass"
            write_case(folder / f"MSI{tag}.ForPar", sites, magnetic)
            driver = executable(args.bin_dir, f"Work1_{name}ShellIntegration").resolve()
            job = subprocess.run([str(driver)], cwd=folder, env=env, capture_output=True,
                                 timeout=120, text=True)
            print(job.stdout, end="")
            if job.returncode or "QUAD_CONVERGED" not in job.stdout:
                raise RuntimeError(f"{driver.name} returned {job.returncode}: {job.stderr}")
            verify((folder / f"Result{tag}.dat").read_bytes(), sites, magnetic)


if __name__ == "__main__":
    main()
