# Homogeneous triangular spherical prisms

The [C++ interface](C++/_TSP.h) sums gravity or magnetic contributions from prisms with fixed inner and outer radii. Use the [root build instructions](../README.md#build-and-run-the-file-drivers) for all targets. Keep the two headers `_TSP_core.h` and `_TSP_runtime.h` alongside `_TSP.h`.

| Inputs in the working directory | Serial target | Output |
| --- | --- | --- |
| [TFG.ForPar](Examples/TFG.ForPar) | `Work1_GravityEstimate` | `Result_TFG.dat` |
| [TFM.ForPar](Examples/TFM.ForPar) | `Work1_MagneticEstimate` | `Result_TFM.dat` |

Append `OpenMP` or `MPI` to either serial target to select that run mode. The MPI targets `Work2_GravityEstimateVzMPI` and `Work2_MagneticEstimateVectorMPI` write only upward gravity and the magnetic vector, respectively, and mark other components with NaNs. Run one output configuration per working directory.

## Geometry and units

- Vertices form a nondegenerate convex spherical triangle in an open hemisphere. Use minor arcs and positive radii with the outer radius greater than the inner one.
- The [MATLAB writers](MATLAB/) take magnetization in north, east and up at the normalized mean of the three vertex directions. The solver converts these components to a fixed Cartesian vector per prism. The direct C++ interface `MagneticCartesian` takes this vector in global Cartesian axes.
- The observation frame stays fixed when differentiating. The file order differs from the direct Cartesian API order. Conversions for the gravitational constant, magnetic permeability and length scale appear on pages 3 and 4 of the [guide](../SInfo/TSP_CPP_User_Guide.pdf).
- Use sites away from physical interfaces for third derivatives. A site one metre above the radial boundary can project onto an edge or vertex without lying on the source.

Generate new files with `Work1_SetGravityParameters.m` or `Work1_SetMagneticParameters.m` and use the matching `Work2_Read*` script. The shell readers in `TSP-MMSI/MATLAB` have the same filenames. Keep only the relevant MATLAB folder on the path.
