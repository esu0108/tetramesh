# Generation

[日本語](../../ja/api/generate.md) | English

`#include <tetramesh/generate.hpp>`

- [`generate`](#generate)
- [`generate_options`](#generate_options), [`region_seed`](#region_seed)
- [`refinement_options`](#refinement_options), [`size_field`](#size_field)
- [`optimization_options`](#optimization_options)
- [`generate_result`](#generate_result)
- [`generate_statistics`](#generate_statistics) and the statistics of each stage

## `generate`

```cpp
result<generate_result> generate( const surface_mesh_view& surface, const generate_options& options = {} );
```

Generates a tetrahedral mesh from a triangle surface. The returned mesh has passed `validate_mesh()`.

| Error | Condition |
|---|---|
| `invalid_input` | The input has errors (see [`validate_surface`](surface.md#validate_surface)). An option is out of range. A seed is outside every space or on a surface. One space has seeds with different ids. Without seeds, a triangle or segment does not border a meshed space |
| `numerical_failure` | Coordinates outside the supported range |
| `unsupported_geometry` | Without seeds, surfaces nested three or more levels deep. More elements than `index_t` can number |
| `boundary_recovery_failure` | An edge or face of the input could not be recovered |
| `out_of_memory` | Out of memory |
| `cancelled` | `on_progress` returned `false` |
| `internal_error` | A bug in tetramesh |

## `generate_options`

| Member | Type | Default | Meaning |
|---|---|---|---|
| `region_seeds` | `std::span<const region_seed>` | empty | If empty, the inside of the outermost surfaces is meshed, except the inside of surfaces nested in them. Otherwise, only the spaces that contain a seed are meshed |
| `refinement` | `std::optional<refinement_options>` | empty | Refinement; not done if empty |
| `optimization` | `std::optional<optimization_options>` | empty | Optimization; not done if empty |
| `merge_coplanar_facets` | `bool` | `true` | Retriangulates neighboring triangles in the same plane (within `coplanar_tolerance`) that have the same surface id, to avoid the effects of thin triangles in flat faces. The result is in [`tet_mesh::surface_triangles`](mesh.md#tet_mesh) |
| `repair_rounding` | `bool` | `true` | Repairs tetrahedra inverted by the rounding of coordinates |
| `plc` | `bool` | `false` | Allows open surfaces and edges shared by three or more triangles, with any orientation of the triangles |
| `threads` | `unsigned` | `0` | Number of threads; 0 uses all. Does not affect the output |
| `on_progress` | [`progress_callback`](basics.md#progress) | none | Receives the progress; returns `false` to stop |
| `coplanar_tolerance` | `double` | `3e-7` | For `merge_coplanar_facets`: how far vertices may be from a common plane, relative to the longest side of the bounding box, from 0 to 0.001. With the default, tilted flat faces are merged even if the coordinates were rounded to float, as in binary STL files. For a shape of 1 m, it is 0.3 µm. Use a smaller value to keep smaller steps or bends (about `1e-12` allows for the rounding of double only), and a larger one for float coordinates that are far from the origin ([Usage](../usage.md) gives a formula). With 0, or if no valid mesh can be made with the tolerance, only triangles in exactly the same plane are merged |

`options.refinement.emplace()` turns the refinement on with its default values and returns them, so that they can be changed. `optimization` works in the same way.

## `region_seed`

| Member | Type | Meaning |
|---|---|---|
| `point` | `std::array<double, 3>` | A point inside the space, not on a surface |
| `region_id` | `std::int32_t` | The id given to the tetrahedra of that space |

## `refinement_options`

Inserts points to bring the tetrahedra closer to the size and shape targets.

| Member | Type | Default | Meaning |
|---|---|---|---|
| `max_radius_edge_ratio` | `double` | `2.0` | Upper bound of (circumradius / shortest edge); 0 for no limit. Smaller values add more points and make it more likely to reach the limit on points. The optimization goes up to twice as far to remove flat tetrahedra |
| `size` | `size_field` | none | Upper bound of the edge length. The longest edge of a tetrahedron is compared with [the size that applies to it](quality.md#analyze_size) |
| `max_points` | `std::size_t` | `0` | Upper bound on the number of inserted points; 0 chooses it from the input and the size. `statistics.refinement.point_budget` holds the value used |
| `regions` | `std::size_t` | `0` | Number of areas processed in parallel; 0 for automatic (changes during the work), 1 for sequential. Affects the output |
| `feature_size_factor` | `double` | `0.125` | Lower bound of the length of edges made by splits that improve the shape, as a multiple of the local feature size of the input (the distance between nearby faces that do not touch each other; for points on the surface, faces across a gap that is not meshed do not count; for points just inside it, they can); 0 disables it |

## `size_field`

`#include <tetramesh/size_field.hpp>`

Target edge length. Where several sizes apply, the smallest is used. Where none applies, there is no limit.

| Member | Type | Meaning |
|---|---|---|
| `global_size` | `double` | Size everywhere; 0 for none (default) |
| `balls` | `std::vector<ball>` | Size inside balls. Applies to every tetrahedron that meets the ball. A `ball` has `center`, `radius` and `size` |
| `boxes` | `std::vector<box>` | Size inside axis-aligned boxes. Applies to every tetrahedron that meets the box. A `box` has `min`, `max` and `size` |
| `regions` | `std::vector<region>` | Size of regions. A `region` has `region_id` and `size` |
| `patches` | `std::vector<patch>` | Size near faces and segments. Applies to every tetrahedron that meets the part within `distance` of the triangles or segments. A `patch` has `triangles`, `segments`, `distance` and `size`. To make one from faces or segments of the input, use [`surface_patch()` and `segment_patch()`](quality.md#surface_patch-and-segment_patch) |
| `gradation` | `double` | How fast the size may grow outside balls, boxes, patches and regions. At distance `d` from one of them, the size is at most its size + `gradation` × `d`. 0 for no limit (default) |
| `function` | `std::function<double( const std::array<double, 3>&, std::int32_t )>` | Returns the size for a point and a region id. It is evaluated at the centroids of the tetrahedra, so changes within an area smaller than these can be missed. Where the mesh must be fine, give `balls`, `boxes` or `patches` too. There is no limit where it returns 0 or less, infinity or NaN. Called from several threads at once |

See [Quality and targets](quality.md#check_size_field-and-evaluate_size) for functions that use a size field.

## `optimization_options`

Improves tetrahedra with small dihedral angles by reconnecting them and moving points, while keeping the size and shape targets.

| Member | Type | Default | Meaning |
|---|---|---|---|
| `min_dihedral_deg` | `double` | `30.0` | Tetrahedra whose smallest dihedral angle (degrees) is below this are improved. From 0 to 90 |
| `max_passes` | `std::size_t` | `2` | Number of passes. More passes improve the quality slightly but take longer |
| `flips` | `bool` | `true` | Reconnects tetrahedra |
| `smoothing` | `bool` | `true` | Moves points. Input vertices do not move |
| `boundary_smoothing` | `bool` | `true` | Also moves points added on the surface, along the surface |
| `insertion` | `bool` | `true` | Adds interior points near tetrahedra with all four vertices on the surface. A few new tetrahedra can slightly exceed the size, where an edge that was there before is too long for them |
| `regions` | `std::size_t` | `0` | As `refinement_options::regions` |

## `generate_result`

| Member | Type | Meaning |
|---|---|---|
| `mesh` | [`tet_mesh`](mesh.md#tet_mesh) | The mesh |
| `statistics` | `generate_statistics` | Statistics |

## `generate_statistics`

| Member | Type | Meaning |
|---|---|---|
| `input_vertices` | `std::size_t` | Number of input vertices |
| `steiner_points` | `std::size_t` | Number of added points |
| `tetrahedra` | `std::size_t` | Number of tetrahedra |
| `regions` | `std::size_t` | Number of regions |
| `hole_spaces` | `std::size_t` | Number of spaces that were not meshed |
| `recovery` | `recovery_statistics` | Recovery of the boundary |
| `rounding` | `rounding_statistics` | Rounding of the coordinates |
| `refinement` | `refinement_statistics` | Refinement |
| `optimization` | `optimization_statistics` | Optimization |
| `timings` | `generate_timings` | Time of each stage |
| `exact_fallback` | `bool` | Merging within `coplanar_tolerance` gave no valid mesh, so the mesh was made again with only exactly coplanar triangles merged. Flat faces that rounding moved slightly may then have flat tetrahedra |

### `recovery_statistics`

| Member (`std::size_t`) | Meaning |
|---|---|
| `missing_segments` | Input edges that were not in the initial Delaunay tetrahedralization |
| `missing_facets` | Input faces still missing after the edges were recovered |
| `steiner_points` | Number of points added to recover edges and faces |

### `rounding_statistics`

| Member (`std::size_t`) | Meaning |
|---|---|
| `inverted_before_repair` | Tetrahedra inverted by the rounding of coordinates |
| `repair_points` | Points added by the repair |
| `inverted_after` | Tetrahedra still inverted after the repair; normally 0 |

### `refinement_statistics`

| Member | Type | Meaning |
|---|---|---|
| `segment_points`, `facet_points`, `interior_points` | `std::size_t` | Points inserted on input edges, on faces and in the interior |
| `rejected` | `std::size_t` | Insertions undone because a check found them invalid |
| `unsplittable` | `std::size_t` | Splits not made because the edges would be too short |
| `flips` | `std::size_t` | Number of reconnections |
| `budget_exhausted` | `bool` | The limit on points was reached |
| `point_budget` | `std::size_t` | The limit on points that was used |
| `feature_floor` | `double` | Lower bound of the length of edges made by splits. Where 1/32 of the size is smaller, that is used instead |
| `protected_skips` | `std::size_t` | Tetrahedra left near sharp input angles or narrow triangles that miss a target |
| `protected_insertions` | `std::size_t` | Points inserted near sharp input angles or narrow triangles |
| `parallel_rounds` | `std::size_t` | Number of parallel rounds |
| `round_insertions`, `round_boundary_points` | `std::size_t` | Points inserted in parallel rounds, and those of them on the surface |
| `round_deferred` | `std::size_t` | Candidates left to sequential processing |

### `optimization_statistics`

| Member | Type | Meaning |
|---|---|---|
| `passes` | `std::size_t` | Number of passes |
| `face_removals`, `edge_removals` | `std::size_t` | Reconnections that remove a face or an edge |
| `smoothed`, `boundary_smoothed` | `std::size_t` | Points moved, and those of them on the surface |
| `insertions` | `std::size_t` | Interior points added |
| `parallel_rounds`, `round_changes` | `std::size_t` | Number of parallel rounds, and of the operations made in them |
| `min_dihedral_before`, `min_dihedral_after` | `double` | Smallest dihedral angle (degrees) before and after |

### `coarsening_statistics`

Statistics of [`coarsen_mesh()`](adapt.md#coarsen_mesh) and [`adapt_anisotropic()`](adapt.md#adapt_anisotropic).

| Member (`std::size_t`) | Meaning |
|---|---|
| `passes` | Number of passes |
| `short_edges` | Short edges found (total over all passes) |
| `removed_interior`, `removed_facet`, `removed_segment` | Points removed (in the interior, on faces, on edges) |
| `rejected_boundary`, `rejected_quality`, `rejected_invalid` | Contractions not made (the boundary would change, a target would be missed, the mesh would be invalid) |
| `parallel_rounds` | Number of parallel rounds |

### `anisotropy_statistics`

Statistics of [`adapt_anisotropic()`](adapt.md#adapt_anisotropic).

| Member | Type | Meaning |
|---|---|---|
| `passes` | `std::size_t` | Number of passes |
| `long_edges` | `std::size_t` | Long edges found (total over all passes) |
| `split_interior`, `split_facet`, `split_segment` | `std::size_t` | Edges split (in the interior, on faces, on input edges) |
| `rejected_splits` | `std::size_t` | Splits not made |
| `point_limit` | `bool` | The limit on points was reached |

### `generate_timings`

Wall-clock time in seconds: `input_validation`, `delaunay`, `segment_recovery`, `facet_recovery`, `regions`, `refinement`, `optimization`, `rounding_repair`, `output`, `output_validation`, `total`.
