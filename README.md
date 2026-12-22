# tetramesh

[日本語](README.ja.md) | English

A cross-platform C++20 library that generates tetrahedral meshes from triangle surface meshes (MIT License). All meshing algorithms are implemented from scratch.

Main features:

- Tetrahedral meshes from closed triangle surfaces, or from PLCs with internal boundaries, faces inside a space and constraint segments
- Refinement by size field and quality targets, optimization, and a report of unmet targets with the reasons
- Refinement, coarsening and anisotropic adaptation of generated meshes
- Reading (OBJ / STL / PLY / OFF), writing (VTU / Gmsh MSH 4.1), and vertex, edge and face adjacency
- Parallel processing on the CPU, with results that do not depend on the number of threads

> **The latest version is 0.1.0.** The public API may change while the version is 0.x. See [CHANGELOG.md](CHANGELOG.md) for changes and [docs/en/usage.md](docs/en/usage.md#8-known-limitations) for known limitations.

## Usage

Integrate it with CMake's `FetchContent`. CMake 3.25 or later and a C++20 compiler are required. There are no other dependencies.

```cmake
include(FetchContent)
FetchContent_Declare(tetramesh
    GIT_REPOSITORY https://github.com/esu0108/tetramesh.git
    GIT_TAG        v0.1.0)
FetchContent_MakeAvailable(tetramesh)

target_link_libraries(my_app PRIVATE tetramesh::tetramesh)
```

This example meshes a cube:

```cpp
#include <tetramesh/generate.hpp>
#include <tetramesh/io.hpp>

#include <iostream>
#include <vector>

int main()
{
    // The triangles must have the same orientation; here, counterclockwise from outside.
    const std::vector<double> coordinates{ 0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0, 0, 0, 1, 1, 0, 1, 1, 1, 1, 0, 1, 1 };
    const std::vector<tetramesh::index_t> triangles{ 0, 2, 1, 0, 3, 2, 4, 5, 6, 4, 6, 7, 0, 1, 5, 0, 5, 4,
                                                     1, 2, 6, 1, 6, 5, 2, 3, 7, 2, 7, 6, 3, 0, 4, 3, 4, 7 };

    tetramesh::generate_options options;
    options.refinement.enabled = true;
    options.refinement.size.global_size = 0.2; // upper bound of the edge length
    options.optimization.enabled = true;

    const auto result = tetramesh::generate( { coordinates, triangles }, options );
    if ( !result )
    {
        std::cerr << result.error().message << '\n';
        return 1;
    }
    // result->mesh.coordinates: x y z per vertex; result->mesh.tetrahedra: 4 vertex indices each
    return tetramesh::io::write_vtu( result->mesh, "cube.vtu" ) ? 0 : 1;
}
```

See [docs/en/usage.md](docs/en/usage.md) for how to choose options, details of the CMake integration and known limitations. [examples/](examples) has sample programs:

| Example | Contents |
|---|---|
| `cube.cpp` | A cube (as above) |
| `mesh_file.cpp` | Reading a file, validating the input, reporting the quality, writing for Gmsh or ParaView |
| `regions.cpp` | Two regions that share a face, a size for each region, surface ids for boundary conditions |
| `adapt.cpp` | Repeated refinement by an error estimate, carrying over element data |

## Building tetramesh itself (for developers)

Requirements: CMake 3.25 or later (for Visual Studio 2026, CMake 4.2 or later or the CMake that comes with it) and a C++20 compiler (GCC 11+ / Clang 14+ / MSVC 2022 / MSVC 2026). Tests, benchmarks and examples are built only if this repository is built directly. GoogleTest is taken from the system if it is installed, and downloaded otherwise.

```sh
# Linux
cmake --preset linux-debug
cmake --build --preset linux-debug
ctest --preset linux-debug

# Windows: run this in an x64 MSVC environment. The default Developer PowerShell is x86, so run
# these three lines in a normal PowerShell to enter an x64 environment (latest installed Visual Studio).
$vs = & "${env:ProgramFiles(x86)}\Microsoft Visual Studio\Installer\vswhere.exe" -latest -property installationPath
Import-Module "$vs\Common7\Tools\Microsoft.VisualStudio.DevShell.dll"
Enter-VsDevShell -VsInstallPath $vs -SkipAutomaticLocation -DevCmdArguments "-arch=x64 -host_arch=x64"
cmake --preset windows-msvc
cmake --build --preset windows-msvc-debug
ctest --preset windows-msvc-debug
```

The Windows preset uses the Ninja Multi-Config generator and the MSVC compiler (cl) of the environment it runs in. Which Visual Studio is used depends on the Developer PowerShell you opened, or on the Visual Studio in which you opened the folder as a CMake project. Ninja comes with Visual Studio 2022 and 2026. Executables are placed under `Debug` or `Release` in each folder (for example `build/windows-msvc/bench/Release/`). If you change the generator, delete `build/windows-msvc` and configure again.

Benchmarks: `build/<preset>/bench/tetramesh_bench_predicates [calls]`, `tetramesh_bench_validation [max rings]`, `tetramesh_bench_delaunay [max points]`, `tetramesh_bench_boundary_stress kind first_seed end_seed` (stress test of the boundary recovery)

## Documentation

- [User guide](docs/en/usage.md): input requirements, choosing options, regions, changing a mesh, known limitations
- [API reference](docs/en/api/README.md): every type and function of the public API
- [Numerics](docs/en/numerics.md): the assumptions behind the geometric predicates and the derivation of the error bounds

## Notes on build settings

The geometric predicates are correct only if floating-point arithmetic strictly follows IEEE 754. CMake sets the necessary flags. If you build without CMake, disable `-ffast-math`, `/fp:fast` and contraction to FMA. See [docs/en/numerics.md](docs/en/numerics.md) §5 for the reasons.

## License

MIT License ([LICENSE](LICENSE)). Dependency: GoogleTest (BSD-3-Clause, tests only).
