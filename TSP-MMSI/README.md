# Mass and Magnetization Shell Integration

Represent a layer between two continuous radial interfaces on a closed triangular mesh. At each vertex specify the two radii and either a density or a Cartesian magnetization vector. Within a triangle, the continuous model interpolates values using the barycentric coordinates of the radial ray on the planar face. Properties stay constant along the radial segment.

## Build

The [root CMake project](../README.md#build-and-run-the-file-drivers) builds the shell and prism targets together. To build just the shell programs with GNU Make, run the following commands in this directory.

```sh
make PROFILE=gnu serial
make PROFILE=gnu openmp
make PROFILE=gnu mpi
```

The latter two builds require OpenMP support and an MPI C++ wrapper, respectively. The [Makefile](Makefile) also accepts `PROFILE=intel` and `PROFILE=intel-llvm`. Keep the [shared TSP headers](../TSP/C++/) at their relative paths. For batch runs, adapt the resource request and launcher in [run.pbs](run.pbs) to your Slurm installation.

## Choose a model and method

| `TSP_MMSI_METHOD` | Evaluation |
| --- | --- |
| `classic` (default) | Site-by-site adaptive far integration and homogeneous near prisms. A varying source can incur a near-cell approximation. |
| `shared` | Neighboring exterior sites share far contributions. Near properties are approximated by a homogeneous prism per selected triangle. |
| `p1` | Interpolate the layer within each triangle. Add local corrections to the homogeneous solutions, integrate the remaining near triangles numerically and share distant contributions across sites. |

For a uniform shell the solver uses the site-by-site path. For a varying layer, use `p1` or `shared` only for observations above the upper interface at their projected locations. The near selection angle is set by `TSP_MMSI_NEAR_DEGREES` and defaults to one degree. All triangles that intersect the cap enter the near set. The analytic subset can be much smaller.

## Inputs and outputs

Start with the [independent shell test](../Reproducibility/Validation/VerifyShell.py). The [MATLAB scripts](MATLAB/) generate larger uniform meshes. Run each writer in the working directory for its calculation. The native examples use metres, kg/m³ and magnetization in A/m in global Cartesian axes.

| Parameter writer | Input | Serial program | Result |
| --- | --- | --- | --- |
| `Work1_SetMSIGParameters.m` | `MSIG.ForPar` | `Work1_MassShellIntegration` | `ResultG.dat` |
| `Work1_SetMSIMParameters.m` | `MSIM.ForPar` | `Work1_MagnetizationShellIntegration` | `ResultM.dat` |

Append `OpenMP` or `MPI` to a serial name for the corresponding parallel target. [MPI programs](MPI/) also support `Work2_MassShellIntegrationVzMPI` and `Work2_MagnetizationShellIntegrationVectorMPI`. These use the full layout with NaNs in skipped components. Use the readers in [this MATLAB folder](MATLAB/) and check the [units and component order](../SInfo/TSP_CPP_User_Guide.pdf). Gravity uses `G = 1`. The magnetic output omits the permeability factor.

## Read the status

| Log status | Meaning |
| --- | --- |
| `QUAD_CONVERGED` | The adaptive stopping test passed. Independent reference values are still needed to measure accuracy. |
| `QUAD_LIMIT_REACHED` | The adaptive integration reached a limit with unresolved estimates. Results are saved with exit code 2. |
| `QUAD_UNCERTIFIED` | The error estimate omits part of the calculation. Results are saved with exit code 2. |

Save stdout, stderr, requested tolerances, solver version, input checksums and runtime settings with the fields. Runtime comparisons require the same output selection and computational resources. Check separate models against a common reference before making an equal-accuracy speed comparison.
