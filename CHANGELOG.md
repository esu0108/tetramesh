# Changelog

[日本語](CHANGELOG.ja.md) | English

Version numbers have the form `major.minor.patch`. While the version is 0.x, a new minor version may change the public API. In that case, this file describes how to migrate.

## 0.1.0 (2026-12-22)

First release.

- **Generation** with `generate()`: tetrahedral meshes from closed triangle surfaces. `plc` adds support for internal boundaries, faces inside a space and open surfaces. Constraint segments and regions given by seeds are supported.
- **Refinement and optimization**: sizes given globally, by balls, boxes and regions, or by a function; targets for the radius-edge ratio and the dihedral angles. `report_unmet()` returns unmet targets with the reasons.
- **Changing a generated mesh**: refinement with `refine_mesh()`, coarsening with `coarsen_mesh()`, anisotropic adaptation with `adapt_anisotropic()`.
- **Validation and evaluation**: input validation with `validate_surface()`, output validation with `validate_mesh()`, quality evaluation with `analyze()`.
- **Input and output**: reads OBJ / STL / PLY / OFF, writes VTU / Gmsh MSH 4.1; vertex, edge and face adjacency with `build_adjacency()`.
- **Parallel processing**: uses multiple CPU threads. Results do not depend on the number of threads.
- **Integration**: CMake `FetchContent`, on Linux (GCC, Clang) and Windows (MSVC).

See [docs/en/usage.md](docs/en/usage.md#8-known-limitations) for known limitations.
