# User guide

[日本語](../ja/usage.md) | English

1. [Integration](#1-integration)
2. [Basic workflow](#2-basic-workflow)
3. [Input requirements](#3-input-requirements)
4. [Choosing options](#4-choosing-options)
5. [Regions, internal faces and segments](#5-regions-internal-faces-and-segments)
6. [Changing a generated mesh](#6-changing-a-generated-mesh)
7. [Threads and reproducibility](#7-threads-and-reproducibility)
8. [Known limitations](#8-known-limitations)

## 1. Integration

CMake 3.25 or later and a C++23 compiler with `std::expected` (GCC 12, Clang 19 or MSVC 2022 17.3, or later) are required. Targets that link to tetramesh are compiled as C++23 too.

```cmake
include(FetchContent)
FetchContent_Declare(tetramesh
    GIT_REPOSITORY https://github.com/esu0108/tetramesh.git
    GIT_TAG        v0.12.2)
FetchContent_MakeAvailable(tetramesh)
target_link_libraries(my_app PRIVATE tetramesh::tetramesh)
```

- **Using a local copy**: write `FetchContent_Declare(tetramesh SOURCE_DIR C:/path/to/tetramesh)`, or pass `-DFETCHCONTENT_SOURCE_DIR_TETRAMESH=C:/path/to/tetramesh` when configuring.
- **What is built**: only the static library `tetramesh`. It stays static even if `BUILD_SHARED_LIBS` is ON, and it can be linked into a shared library (DLL).
- **Compiler settings**: the tetramesh sources get the correct flags even if your project uses `-ffast-math` or `/fp:fast`. The headers also work with the `min` / `max` macros of `<windows.h>`.

## 2. Basic workflow

```cpp
#include <tetramesh/generate.hpp>
#include <tetramesh/io.hpp>
#include <tetramesh/report.hpp>

#include <iostream>

int main()
{
    // 1. Prepare the input. To use arrays, pass them in a surface_mesh_view.
    const auto surface = tetramesh::io::read_surface( "part.stl" );
    if ( !surface )
    {
        std::cerr << surface.error().message << '\n';
        return 1;
    }

    // 2. Generate the mesh.
    tetramesh::generate_options options;
    options.refinement.emplace().size.global_size = 0.1;
    options.optimization.emplace();
    const auto result = tetramesh::generate( surface->view(), options );

    // 3. Check for errors.
    if ( !result )
    {
        std::cerr << result.error().message << '\n';
        return 1;
    }

    // 4. Check for unmet targets (not an error).
    const auto unmet = tetramesh::report_unmet( result->mesh, options, result->statistics.refinement );
    std::cout << result->statistics.tetrahedra << " tetrahedra, " << unmet.size_violations << " too large\n";

    // 5. Write the mesh.
    return tetramesh::io::write_msh( result->mesh, "part.msh" ) ? 0 : 1;
}
```

Coordinates and tetrahedra are stored in one-dimensional arrays. The coordinates of vertex `i` of tetrahedron `t` are:

```cpp
const tetramesh::index_t v = mesh.tetrahedra[ 4 * t + i ];
const double x = mesh.coordinates[ 3 * v ], y = mesh.coordinates[ 3 * v + 1 ], z = mesh.coordinates[ 3 * v + 2 ];
```

See [api/mesh.md](api/mesh.md) for all arrays.

To evaluate values on the mesh at arbitrary points, find the tetrahedron and the barycentric coordinates of a point with [`build_point_locator()`](api/mesh.md#build_point_locator).

## 3. Input requirements

By default, the input is a triangle surface that meets the following conditions. Input that does not is never repaired; `invalid_input` is returned instead. `validate_surface()` lists the problems. [`repair_surface()`](api/repair.md) repairs most of them.

- It is closed (exactly two triangles share every edge).
- Neighboring triangles have the same orientation (all outward or all inward; either works).
- Triangles share their vertices (no two vertices have the same coordinates).
- There are no triangles of zero area and no duplicate triangles.
- Triangles do not intersect except at shared vertices and edges (touching is not allowed either).
- The absolute value of every coordinate is 0 or between 2⁻¹⁰⁰ (about 8 × 10⁻³¹) and 2¹⁴⁰ (about 1.4 × 10⁴²).

Coordinates outside this range give `numerical_failure`. With `plc = true`, open surfaces and edges shared by three or more triangles are accepted ([§5](#5-regions-internal-faces-and-segments)).

STL files store separate vertices for every triangle, so vertices with equal coordinates are merged when the file is read. Vertices that differ even slightly are not merged. To merge them, use `repair_surface()` with a `tolerance`.

If there are several closed surfaces, their nesting decides which part is meshed.

| Arrangement | Meshed part (without seeds) |
|---|---|
| One closed surface | Its inside |
| Several separate surfaces | The inside of each |
| A surface inside another | Between the outer and the inner surface (the inside of the inner one is a cavity) |
| Three or more levels of nesting | `unsupported_geometry`; use seeds |

## 4. Choosing options

| Goal | Setting |
|---|---|
| Just get tetrahedra | Defaults, without refinement and optimization (only the surface vertices and the points needed to recover the surface are used) |
| Control the element size | `refinement.emplace()`, `refinement->size.global_size` (upper bound of the edge length) |
| Refine only some parts | `balls`, `boxes`, `regions`, `patches` and `function` of `refinement->size` |
| A mesh for the finite element method | Both `refinement.emplace()` and `optimization.emplace()` |
| Also keep the input edges inside flat faces | `merge_coplanar_facets = false` |
| Reduce flat tetrahedra at thin triangles of curved surfaces | Improve the surface with [`improve_surface()`](api/surface_improvement.md) before generating the mesh |
| Distinguish faces for boundary conditions | `surface_ids` of the input, `boundary_triangle_surface_ids` of the output. For areas that do not match the triangles, make the ids with [`imprint()`](api/imprint.md) |
| Limit the number of points | `refinement->max_points` |

`refinement` and `optimization` are `std::optional`: a step is done if it has options. `emplace()` adds the default values and returns them. Do not use `->` on them while they are empty.

- **Refinement** inserts points to split tetrahedra that are too large, or whose edges are too short for their circumradius. Flat tetrahedra (slivers) can remain.
- **Optimization** improves tetrahedra with small dihedral angles by reconnecting them and moving points, and adds points where they are needed. This step reduces slivers. To remove a tetrahedron with a dihedral angle below 10°, it lets the ratio of circumradius to shortest edge around it grow up to twice `max_radius_edge_ratio`, or up to its value before if that was larger.
- **`merge_coplanar_facets`** (on by default) retriangulates neighboring triangles in the same plane. This avoids the effects of thin triangles, which are common in surfaces from CAD. The shape does not change, but the original edges inside flat faces are not kept. To keep some of them, give the triangles on their two sides different surface ids, or list them in `segments`. Rounding moves the vertices of tilted faces slightly off their plane, so distances up to `coplanar_tolerance` still count as the same plane. The default, 3 parts in 10 million of the size of the shape, also allows for coordinates that were rounded to float, as in binary STL files.

  The rounding to float grows with the distance from the origin. If a shape is more than about three times its size away, the default is too small: flat tetrahedra may remain, or the mesh may be made again (`statistics.exact_fallback`). It is best to move the shape close to the origin before its coordinates are rounded. If they are rounded already, set `coplanar_tolerance` to 6e-7 × (largest absolute coordinate) / (longest side of the bounding box), at most 0.001. Larger steps then count as flat, too. Coordinates that were never rounded to float need neither.

Where several sizes apply, the smallest is used.

```cpp
tetramesh::generate_options options;
auto& refinement = options.refinement.emplace();
refinement.size.global_size = 0.2;
refinement.size.balls = { { { 0, 0, 0 }, 0.3, 0.05 } }; // center, radius, size
refinement.size.function = []( const std::array<double, 3>& p, std::int32_t )
{
    return 0.05 + 0.1 * p[ 2 ];
};
```

To refine near faces or segments of the input, use `patches`. Make them with `surface_patch()` for faces told apart by `surface_ids`, and with `segment_patch()` for constraint segments.

```cpp
const auto electrode = tetramesh::surface_patch( surface, 1, 0.02 );      // tetrahedra that touch face 1
const auto near_wall = tetramesh::surface_patch( surface, 2, 0.05, 0.1 ); // within 0.1 of face 2
if ( !electrode || !near_wall ) return 1;
refinement.size.patches = { *electrode, *near_wall };
```

To let the elements grow slowly outside fine parts, set `gradation`. Smaller values make the change smoother and add tetrahedra; 0.2 to 0.5 is a good start. It does not apply to the size function, so avoid sudden changes of its value.

```cpp
refinement.size.gradation = 0.3;
```

The function is called from several threads at once. Exceptions it throws reach the caller.

Generation does not fail when targets are not met. `report_unmet()` returns the tetrahedra that miss a target, and the reasons.

| Reason `unmet_cause` | Meaning and remedy |
|---|---|
| `budget_exhausted` | The limit on the number of points was reached. Raise `max_points` or use a larger size |
| `acute_input_angle` | Near a sharp corner of the input, two faces that meet at a small angle, or a narrow triangle. Remains unless the input surface changes |
| `feature_floor` | Not split because of the lower bound given by the local feature size of the input. A smaller `feature_size_factor` allows more splits, but adds points |
| `boundary_only` | All four vertices are on the surface. Use a smaller size or enable optimization |
| `other` | None of the above |

## 5. Regions, internal faces and segments

**Separating materials**: pass a point inside each region (a seed) and an id. Only the spaces that contain a seed are meshed, and `tetrahedron_regions` holds the region id of each tetrahedron. Without seeds, all ids are 0.

```cpp
const std::vector<tetramesh::region_seed> seeds{ { { 0.5, 0.5, 0.5 }, 1 }, { { 1.5, 0.5, 0.5 }, 2 } };
tetramesh::generate_options options;
options.plc = true;
options.region_seeds = seeds; // must stay alive until generate() returns
```

**Sharing a face**: if two regions share a face, pass that face once and set `plc = true`. `plc` also allows open faces inside a space, such as thin sheets and cracks. Faces between regions and faces inside a space appear in `boundary_triangles` once from each side. The tetrahedra on both sides of a face inside a space stay neighbors; the mesh is not cut open there.

**Keeping internal lines**: vertex pairs in `surface_mesh_view::segments` are kept as edges of the mesh. Segments may touch triangles and other segments only at vertices. This also works with `plc` set to `false`.

Without seeds, every triangle and segment must border a space that is meshed.

**Combining bodies**: [`combine_bodies()`](api/combine.md) combines overlapping bodies, or parts made separately, to one surface. Where bodies overlap, the region is that of the last one. It also finds the seeds.

```cpp
const std::vector<tetramesh::body> bodies{ { outer.view(), 1 }, { inner.view(), 2 } };
const auto combined = tetramesh::combine_bodies( bodies );
if ( !combined || !combined->remaining.is_valid() ) return 1;
options.plc = true;
options.region_seeds = combined->region_seeds;
const auto result = tetramesh::generate( combined->surface.view(), options );
```

See [examples/regions.cpp](../../examples/regions.cpp) and [examples/combine.cpp](../../examples/combine.cpp) for complete examples.

## 6. Changing a generated mesh

| Function | Purpose |
|---|---|
| `refine_mesh()` | Refines only where the targets are not met |
| `coarsen_mesh()` | Coarsens by contracting short edges |
| `adapt_anisotropic()` | Fits sizes that differ by direction |

All of them take a mesh made by `generate()` or by one of these functions, and the input it was generated from. The boundary, the regions and the input vertices are kept.

Use `parent_tetrahedra` to carry over element data. It holds, for each new tetrahedron, the original one that contains its centroid.

```cpp
tetramesh::adapt_options adapt;
adapt.element_sizes = sizes; // target size per original tetrahedron
const auto refined = tetramesh::refine_mesh( mesh, surface, adapt );
if ( refined )
    for ( const tetramesh::index_t parent : refined->parent_tetrahedra ) new_values.push_back( values[ parent ] );
```

Anisotropic adaptation uses a metric, made from directions and the edge length along each of them. This example makes the tetrahedra near `z = 0` thin in the z direction.

```cpp
tetramesh::anisotropic_options options;
options.metric.function = []( const std::array<double, 3>& p )
{
    const double thin = 0.02 + 0.3 * p[ 2 ];
    return *tetramesh::metric_from_directions( { { { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 } } }, { 0.2, 0.2, thin } );
};
const auto adapted = tetramesh::adapt_anisotropic( mesh, surface, options );
```

## 7. Threads and reproducibility

- `threads` is the number of threads to use; 0 uses all of them. **The output does not depend on the number of threads.**
- Changing `regions` (the number of areas processed in parallel) gives a different mesh of similar quality. 0 chooses it automatically and 1 processes sequentially.
- `generate()` and the other functions can be called from several threads at once.

### Progress and stopping

`generate()`, `refine_mesh()`, `coarsen_mesh()` and `adapt_anisotropic()` call the function given as the option `on_progress`, and tell it the current stage and the part of the whole call that is done (0 to 1). If it returns `false`, they stop and return `error_code::cancelled`.

```cpp
std::atomic<bool> stop = false; // set to true by a stop button, for example
options.on_progress = [ & ]( const tetramesh::progress& p )
{
    std::cout << tetramesh::to_string( p.stage ) << ' ' << static_cast<int>( 100 * p.fraction ) << "%\n";
    return !stop;
};
const auto result = tetramesh::generate( surface, options );
if ( !result && result.error().code == tetramesh::error_code::cancelled ) return 0;
```

- The function is called at most about 20 times a second, by the thread that called `generate()`. To keep a user interface responsive, run `generate()` in another thread.
- The part that is done is an estimate, and never decreases. It does not grow evenly, and can be far off for shapes with many narrow triangles.
- Stopping usually takes about 0.1 seconds. For a large mesh, it can take a few seconds until the check of the input or output ends.

## 8. Known limitations

- **Self-intersecting input** is not accepted as it is. Repair it with `repair_surface()` first. This is not guaranteed to repair everything, so check `remaining` for the problems that are left. It is slow for surfaces with very noisy vertices, where many triangles intersect.
- **Small input angles**: near sharp corners, two faces that meet at a small angle, and narrow triangles, some tetrahedra miss the shape target. In thin layers, and in shapes with many edges of nearly 90 degrees close together, the limit on the number of points can be reached. A `max_radius_edge_ratio` slightly above 2 (2.05, for example) can help.
- **Merging tilted flat faces**: in rare cases, no valid mesh can be made while small deviations are allowed, and it is made again with only exactly flat faces merged. `statistics.exact_fallback` is then `true`, and many flat tetrahedra can remain. This is more likely with coordinates rounded to float far from the origin; see `merge_coplanar_facets` in [Choosing options](#4-choosing-options).
- **Very small steps**: shapes with long steps that are very small compared to the whole shape need more tetrahedra, and flat ones remain.
- **Thin triangles of curved surfaces**: the mesh keeps the input surface exactly, so tetrahedra at thin triangles are often flat. If the shape may change slightly, [`improve_surface()`](api/surface_improvement.md) reduces them.
- **Tetrahedra with all vertices on the surface** can stay flat even after optimization.
- **Rounding**: the coordinates of points added on the surface are rounded to double. Tetrahedra inverted by the rounding are repaired, but this is not guaranteed to succeed for all of them. `statistics.rounding.inverted_after` holds the number that remain.
- **Failure to recover the surface**: `boundary_recovery_failure` is possible if a face of the input cannot be recovered. It has not occurred with the inputs used in testing.
- **Coarsening and anisotropic adaptation are slow.** Neither removes input vertices, so parts where the input surface is fine do not become coarse.
- **Mesh size**: the whole mesh is kept in memory. As a guide, 16 million tetrahedra take about 4 GB. Vertex and tetrahedron indices are 32 bits wide.
- **Progress reports and stopping** are available only for `generate()` and the three functions that change a mesh.
