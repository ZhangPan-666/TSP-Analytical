# TSP Analytical

Evaluate gravity and magnetic fields on a spherical Earth. A triangular spherical prism has two concentric spherical faces and three sides bounded by great circles. Its Newtonian potential gives 20 independent gravity quantities through third order. Contracting the derivatives with a uniform magnetization gives a magnetic scalar, three field components and six field gradients at exterior sites.

| Directory | Contents |
| --- | --- |
| [TSP](TSP/) | Individual prisms and collections of homogeneous prisms. [C++17](TSP/C++/), [MATLAB input and output](TSP/MATLAB/) and [two small examples](TSP/Examples/). |
| [TSP-MMSI](TSP-MMSI/) | Mass and Magnetization Shell Integration on a triangular mesh. [Serial and OpenMP](TSP-MMSI/C++/), [MPI](TSP-MMSI/MPI/) and [MATLAB](TSP-MMSI/MATLAB/). |
| [Lean](Lean/) | Formal proof of the exterior volume-to-endpoint identity, including its geometric hypotheses. |
| [SInfo](SInfo/) | [Illustrated user guide](SInfo/TSP_CPP_User_Guide.pdf) with file layouts, units, component order and run modes. |
| [Reproducibility](Reproducibility/) | Numerical checks, workflow tests, timing analysis and mesh sensitivity. |

## Evaluate one prism

Save the following as `example.cpp` in the repository root. Coordinates of vertices are geocentric latitudes followed by longitudes in degrees. The radii and observation coordinates must share a length unit. The last parameter to `MakePrism` is the density.

```cpp
#include "_TSP.h"
#include <cstdio>

int main() {
    const auto body = TSP::MakePrism(60., 60., 30., 0., 45., 20., 1., 2., 1.);
    const TSP::Vec site{0.29, -0.27, 3.1};
    const TSP::Vec magnetization{0.3, -0.2, 0.7};
    const auto gravity = TSP::GravityCartesian(body, site);
    const auto magnetic = TSP::MagneticCartesian(body, site, magnetization);
    std::printf("V = %.16g, S = %.16g\n", gravity[0], magnetic[0]);
}
```

```sh
c++ -O2 -std=c++17 -fno-fast-math -ffp-contract=off -I TSP/C++ example.cpp -o example
./example
```

The example gives `V = 0.1247165719905634` and `S = -0.03606728119170165` (last digits may vary). `V` includes density with `G = 1`. The stored scalar `S` is magnetization dotted with the gradient of the unit-density potential. For inputs in metres and A/m, the exterior magnetic scalar potential is $-S/(4\pi)$ in amperes. See the [guide](SInfo/TSP_CPP_User_Guide.pdf) before converting or rotating the results.

## Build and run the file drivers

Use CMake 3.20 or newer and a C++17 compiler. The default build detects OpenMP and MPI independently. Each MPI program uses a separate build target with one computational thread per rank. To request just the serial executables and tests, configure with `-DTSP_BUILD_OPENMP=OFF -DTSP_BUILD_MPI=OFF`.

**Linux**

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
ctest --test-dir build --output-on-failure
(cd TSP/Examples && ../../build/Work1_GravityEstimate)
(cd TSP/Examples && ../../build/Work1_MagneticEstimate)
```

**Windows PowerShell** with Visual Studio C++ tools and an AVX2-capable x64 CPU

```powershell
cmake -S . -B build -A x64
cmake --build build --config Release
ctest --test-dir build -C Release --output-on-failure
Push-Location TSP\Examples
..\..\build\Release\Work1_GravityEstimate.exe
..\..\build\Release\Work1_MagneticEstimate.exe
Pop-Location
```

[Run the shell check](Reproducibility/Validation/VerifyShell.py) before preparing a large model. The shell check needs Python 3 and the serial executables. It generates an octahedral mesh, computes the fields and compares them with independent formulas.

## Choose a calculation

- Use [TSP](TSP/) when each prism has fixed radii and constant material properties. The C++ API returns fixed Cartesian components. The file drivers report local north, east and radial up.
- Use [TSP-MMSI](TSP-MMSI/) for a continuous layer whose radii, density or magnetization are specified at mesh vertices. For a variable layer and exterior observations, select `TSP_MMSI_METHOD=p1`. The default is `classic`.
- Keep results and run status together. An integration target of $10^{-16}$ is a requested tolerance. Check the actual reference discrepancies and quadrature status before interpreting the precision of a result.

The shared [analytic kernel](TSP/C++/_TSP_core.h) contains the QD arithmetic used by both solvers. [Third-party notices](THIRD_PARTY.md) and the [QD license](licenses/QD-LICENSE.txt) apply to the embedded components.
