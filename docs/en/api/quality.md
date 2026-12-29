# Quality and targets

[日本語](../../ja/api/quality.md) | English

- Quality: [`evaluate_tetrahedron` and `evaluate_tetrahedra`](#evaluate_tetrahedron-and-evaluate_tetrahedra), [`analyze`](#analyze), [`compare`](#compare)
- Size: [`check_size_field` and `evaluate_size`](#check_size_field-and-evaluate_size), [`surface_patch` and `segment_patch`](#surface_patch-and-segment_patch), [`analyze_size`](#analyze_size)
- Unmet targets: [`report_unmet`](#report_unmet)

## `evaluate_tetrahedron` and `evaluate_tetrahedra`

`#include <tetramesh/quality.hpp>`

```cpp
tetrahedron_quality evaluate_tetrahedron( const std::array<double, 3>& a, const std::array<double, 3>& b,
                                          const std::array<double, 3>& c, const std::array<double, 3>& d );
std::vector<tetrahedron_quality> evaluate_tetrahedra( const tet_mesh& mesh, unsigned threads = 0 );
```

Evaluate the quality of one tetrahedron, or of all tetrahedra of a mesh.

### `tetrahedron_quality`

| Member (`double`) | Meaning | Regular tetrahedron | If not positively oriented |
|---|---|---|---|
| `volume` | Signed volume | | 0 or less |
| `min_dihedral_deg`, `max_dihedral_deg` | Smallest and largest dihedral angle (degrees) | 70.5 | 0, 180 |
| `radius_edge_ratio` | Circumradius / shortest edge. Can be small even for flat tetrahedra (slivers) | 0.612 | infinity |
| `radius_ratio` | 3 × inradius / circumradius, from 0 to 1 | 1 | 0 |
| `shortest_edge`, `longest_edge` | Shortest and longest edge | | |
| `aspect_ratio` | Longest edge / (2√6 × inradius), at least 1 | 1 | infinity |
| `jacobian` | 6 times the volume | | 0 or less |
| `scaled_jacobian` | Smallest over the vertices of √2 × det / (product of the lengths of the 3 edges), from −1 to 1 | 1 | 0 or less |

## `analyze`

```cpp
quality_report analyze( const tet_mesh& mesh, const quality_targets& targets = {}, unsigned threads = 0 );
```

Computes quality statistics of the whole mesh and counts the tetrahedra that miss the targets.

### `quality_targets`

| Member (`double`) | Default | Meaning |
|---|---|---|
| `max_radius_edge_ratio` | `0` | Upper bound of (circumradius / shortest edge); 0 for no target |
| `min_dihedral_deg` | `0` | Lower bound of the smallest dihedral angle (degrees); 0 for no target |
| `max_dihedral_deg` | `180` | Upper bound of the largest dihedral angle (degrees); 180 for no target |
| `min_radius_ratio` | `0` | Lower bound of `radius_ratio`; 0 for no target |
| `sliver_dihedral_deg` | `10` | A tetrahedron counts as a sliver if its smallest dihedral angle is below this and its (circumradius / shortest edge) is at most `sliver_radius_edge_ratio` |
| `sliver_radius_edge_ratio` | `2` | See `sliver_dihedral_deg` |

### `quality_report`

| Member | Type | Meaning |
|---|---|---|
| `tetrahedra` | `std::size_t` | Number of tetrahedra |
| `total_volume` | `double` | Total volume |
| `volume`, `min_dihedral_deg`, `max_dihedral_deg`, `radius_edge_ratio`, `radius_ratio`, `aspect_ratio`, `jacobian`, `scaled_jacobian` | `metric_summary` | Statistics of each measure |
| `non_positive_volume` | `std::size_t` | Number of tetrahedra with a volume of 0 or less (decided exactly from the output coordinates) |
| `negative_jacobian` | `std::size_t` | Number of those that are inverted |
| `degenerate` | `std::size_t` | Number of tetrahedra whose volume is 0 within the precision of double |
| `slivers`, `sliver_fraction` | `std::size_t`, `double` | Number and fraction of slivers |
| `dihedral_histogram` | `std::array<std::size_t, 18>` | Distribution of all dihedral angles, in steps of 10 degrees |
| `radius_ratio_histogram` | `std::array<std::size_t, 10>` | Distribution of `radius_ratio`, in steps of 0.1 |
| `targets` | `quality_targets` | The targets used |
| `radius_edge_violations`, `min_dihedral_violations`, `max_dihedral_violations`, `radius_ratio_violations` | `std::size_t` | Number of tetrahedra that miss each target |
| `violating_tetrahedra` | `std::size_t` | Number of tetrahedra that miss any target |
| `violating` | `std::vector<index_t>` | Indices of the tetrahedra that miss any target; the first 1000 |

`metric_summary` has the members `min`, `max` and `mean`, and `argmin` and `argmax`, the indices of the tetrahedra with the smallest and largest value.

## `compare`

```cpp
quality_comparison compare( const quality_report& before, const quality_report& after );
```

Compares two reports, for example before and after optimization.

| Member of `quality_comparison` | Type |
|---|---|
| `tetrahedra`, `slivers`, `violating_tetrahedra` | `metric_change` |
| `worst_min_dihedral_deg`, `worst_max_dihedral_deg`, `worst_radius_edge_ratio`, `worst_radius_ratio`, `worst_scaled_jacobian` | `metric_change` (value of the worst tetrahedron) |
| `mean_radius_ratio` | `metric_change` |
| `dihedral_histogram_change` | `std::array<std::int64_t, 18>` |
| `radius_ratio_histogram_change` | `std::array<std::int64_t, 10>` |

`metric_change` has the members `before`, `after` and `difference()` (after − before).

## `check_size_field` and `evaluate_size`

`#include <tetramesh/sizing.hpp>`

```cpp
result<void> check_size_field( const size_field& field );
double evaluate_size( const size_field& field, const std::array<double, 3>& p, std::int32_t region_id );
```

- `check_size_field`: checks the values of a [size field](generate.md#size_field) and returns `invalid_input` if they are invalid. It does not call `function`. `generate()` makes the same check.
- `evaluate_size`: returns the size at point `p`, or infinity if there is no limit.

`evaluate_size` prepares the search in `patches` in every call. With `patches` of many triangles, evaluating many points takes long. It leaves out the `gradation` around regions, because the position of the regions is known only from a mesh.

## `surface_patch` and `segment_patch`

```cpp
result<size_field::patch> surface_patch( const surface_mesh_view& input, std::int32_t surface_id, double size,
                                         double distance = 0 );
result<size_field::patch> segment_patch( const surface_mesh_view& input, std::span<const index_t> segments,
                                         double size, double distance = 0 );
```

Make a size that applies near faces or segments of the input. Add the result to `size_field::patches`.

| Parameter | Meaning |
|---|---|
| `surface_id` | Surface id. Applies to the triangles with this id in `input.surface_ids`. If `surface_ids` is empty, the id of every triangle is 0 |
| `segments` | Indices of segments in `input.segments`. At least one is required |
| `size` | The size |
| `distance` | The distance within which the size applies. If 0, it applies only to the tetrahedra that touch the faces or segments |

Errors: `invalid_input` (no triangle has the `surface_id`, `segments` is empty, or an index is out of range). `check_size_field()` and `generate()` check the values of `size` and `distance`.

## `analyze_size`

```cpp
size_report analyze_size( const tet_mesh& mesh, const size_field& field );
```

Compares the longest edge of each tetrahedron with the smallest of the following.

- The size at its centroid, including the `gradation` around regions
- The sizes of the `balls`, `boxes` and `patches` that the tetrahedron meets

| Member of `size_report` | Type | Meaning |
|---|---|---|
| `tetrahedra` | `std::size_t` | Number of tetrahedra |
| `oversized` | `std::size_t` | Number of tetrahedra that exceed the size |
| `max_ratio`, `mean_ratio` | `double` | Largest and mean (longest edge / size), without tetrahedra that have no limit |
| `violating` | `std::vector<index_t>` | Indices of the tetrahedra that exceed the size; the first 1000 |

## `report_unmet`

`#include <tetramesh/report.hpp>`

```cpp
unmet_report report_unmet( const tet_mesh& mesh, const generate_options& options,
                           const refinement_statistics& refinement );
```

Returns the tetrahedra that miss the targets of the refinement and the optimization in `options`, with the likely reasons. For `refinement`, pass the `statistics.refinement` from the generation of that mesh.

### `unmet_report`

| Member | Type | Meaning |
|---|---|---|
| `all_met` | `bool` | All targets are met |
| `radius_edge_violations`, `size_violations`, `dihedral_violations` | `std::size_t` | Number of tetrahedra that miss each target |
| `by_cause` | `std::array<std::size_t, unmet_cause_count>` | Number of tetrahedra for each reason, indexed by the value of `unmet_cause` |
| `tetrahedra` | `std::vector<unmet_tetrahedron>` | The tetrahedra that miss a target; the first 1000 |

### `unmet_tetrahedron`

| Member | Type | Meaning |
|---|---|---|
| `tetrahedron` | `index_t` | Index of the tetrahedron |
| `radius_edge`, `size`, `dihedral` | `bool` | `true` if it misses that target |
| `radius_edge_ratio`, `min_dihedral_deg` | `double` | Values of the tetrahedron |
| `size_ratio` | `double` | Longest edge / size; 0 if there is no size |
| `cause` | `unmet_cause` | The reason |

### `unmet_cause`

The reason, estimated from the generated mesh. If several apply, it is the one listed first.

| Value | Meaning |
|---|---|
| `budget_exhausted` | The limit on points was reached |
| `acute_input_angle` | Near a sharp input angle or a narrow input triangle, where no split is made to improve the shape |
| `feature_floor` | Too small to be split further |
| `boundary_only` | All four vertices are on the surface |
| `other` | None of the above |

See the [user guide](../usage.md#4-choosing-options) for remedies.
