# Reproduce the checks

Use the [root CMake project](../README.md#build-and-run-the-file-drivers). Examples below assume a single-configuration build in `build`. For Visual Studio use `build/Release` as the binary directory and add `-C Release` to the CTest command. Run from the repository root.

```sh
ctest --test-dir build --output-on-failure
python3 Reproducibility/Validation/VerifyMPI.py --bin-dir build --mpiexec mpiexec
```

The MPI test is optional and requires a launcher matching the MPI library. Use a host that can run four ranks. Python checks of driver files use the standard library. The mesh comparison additionally requires NumPy.

## What each check establishes

| Check | Calculation | Reference or invariant |
| --- | --- | --- |
| [VerifyTSP](Validation/VerifyTSP.cpp) | Prism potential, derivatives, local rotation and magnetic contraction | Independent volume and dipole quadratures, thin-shell limits and fixed values. Reports magnetic discrepancies separately for the scalar, vector and gradient |
| [VerifyRegular](Validation/VerifyRegular.cpp) and [VerifyScalar](Validation/VerifyScalar.cpp) | Regular and limiting geometries, scalar and joint evaluation | Agreement of evaluation paths and numerical controls |
| [VerifyDerivativeOrder](Validation/VerifyDerivativeOrder.cpp) | Derivatives requested to different orders | Equality of common components at a fixed integration rule |
| [VerifySelectedOutput](Validation/VerifySelectedOutput.cpp) | Selected components, symmetry of a linear source and a point 1 m inside a mass shell | Analytic shell derivatives, superposition and diagnostic flags |
| [VerifyWorkflow](Validation/VerifyWorkflow.py) | File-based prism drivers | File order and length, superposition, malformed inputs and serial versus OpenMP results |
| [VerifyShell](Validation/VerifyShell.py) | Gravity above, within and below a uniform layer, exterior magnetics | Elementary shell formulas evaluated in decimal arithmetic |
| [VerifyMPI](Validation/VerifyMPI.py) | Full and selected prism drivers on one, two and four ranks | Serial output, skipped fields, empty ranks and invalid inputs |

CTest runs the five C++ checks and, if it finds a Python interpreter, the two non-MPI workflow checks. The C++ regressions retain their own acceptance thresholds. The separate [Lean proof](../Lean/) concerns the real-valued exterior potential identity under explicit chart and boundary hypotheses.

## Inspect a shell calculation

```sh
python3 Reproducibility/Validation/VerifyShell.py --bin-dir build
```

The test uses the eight faces of an octahedron on the unit sphere, radii of 6,341 and 6,371 km, and gravity density 2,670 kg/m³. An exterior magnetic site has a radial magnetization of 1 A/m. It evaluates the raw, unscaled file quantities. For nonzero references the reported error is relative to the analytic value. For a gravity derivative of order $d$ whose reference is zero, the denominator is $M/R_2^{d+1}$ with $G=1$. The magnetic check uses the next derivative of the unit-density potential. Each test checks the status and the measured discrepancies separately.

## Analyze benchmark outputs

These scripts consume existing benchmark tables and field files. The full regional inputs, cluster logs and production field arrays are external to this code repository. The small regression tests above run without them.

```sh
python3 Reproducibility/Runtime/timings.py \
  "$RT1/RuntimeTest_LaplacePoisson_HeightPlus1km.csv" \
  "$RT2/RuntimeSummary.csv" "$RT3/RuntimeSummary.csv"
python3 Reproducibility/Runtime/mesh_sensitivity.py "$RT2"
python3 Reproducibility/Runtime/clearance.py "$RT2" "$RT2/../Terrain.dat"
```

Here `RT1` contains the single-prism timings. `RT2` and `RT3` point to the terrain and magnetic results directories. The [timing script](Runtime/timings.py) compares wall times at fixed sites and ranks and separately fits the slope of log mean time per site against log triangle count. A shared block's time is apportioned among its sites. The direct estimate multiplies the mean time per prism by the number of source cells and the maximum site count under ideal balance. The resulting ratio compares an extrapolation for homogeneous cells with measured runtime for an interpolated layer. It does not measure a speedup at equal accuracy.

The [mesh comparison](Runtime/mesh_sensitivity.py) reads `all20` terrain files, checks the observation grids and reports the root-mean-square change in $V_z$, $V_{zz}$ and $V_{zzz}$ as a percentage of each finest-grid field's spatial standard deviation. Every observation has equal weight by default. Add `--cosine-weighted` to weight the mean, variance and mean-square change by the cosine of latitude. The finest mesh supplies a common comparison field. These differences include the effects of terrain sampling, interpolation and numerical integration.

The [clearance script](Runtime/clearance.py) uses the source grid in `Terrain.dat`. It recovers the radius of the upper interface at each site by projecting onto the planar mesh triangle. For each of the two finest meshes it ranks sites by radial clearance. The output gives the percentage of each field's total squared change between these meshes contributed by the closest quarter of sites (rounded down). This statistic uses equal site weights. The two rows change the ranking and use the same field differences.

## Record the version

[Checksums](checksums.csv) identify the small input files and shared numerical headers in this tree. Text checksums use LF line endings. Record the commit, compiler and flags, hardware, rank count, input checksums, requested tolerances, solver status, elapsed time and peak memory together. The cluster-specific progress and timing wrappers are separate from the public file drivers.
