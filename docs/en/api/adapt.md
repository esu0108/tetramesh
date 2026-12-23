# Changing a mesh

[日本語](../../ja/api/adapt.md) | English

- [Conventions](#conventions), [`adapt_result`](#adapt_result)
- [`refine_mesh`](#refine_mesh), [`coarsen_mesh`](#coarsen_mesh), [`adapt_anisotropic`](#adapt_anisotropic)
- [Metrics](#metrics): [`metric_tensor` and `metric_field`](#metric_tensor-and-metric_field), [making and checking metrics](#making-and-checking-metrics), [`analyze_metric`](#analyze_metric)

## Conventions

`#include <tetramesh/adapt.hpp>`

- `mesh` is a mesh made by `generate()` or by one of the functions on this page. `input` is the input it was generated from.
- The boundary, the regions and the input vertices are kept. The returned mesh has been validated.
- `threads` is the number of threads; 0 uses all. It does not affect the result.
- `on_progress` receives the progress, and returns `false` to stop. See [`progress`](basics.md#progress).
- `repair_rounding` is the same as in [`generate_options`](generate.md#generate_options). The default is `true`.

| Error | Condition |
|---|---|
| `invalid_input` | An option is out of range. An array of element values does not have one entry per tetrahedron. `mesh` does not match `input` |
| `unsupported_geometry` | More elements than `index_t` can number |
| `out_of_memory` | Out of memory |
| `cancelled` | `on_progress` returned `false` |
| `internal_error` | A bug in tetramesh |

## `adapt_result`

The result of the three functions. `refine_mesh_result`, `coarsen_mesh_result` and `adapt_anisotropic_result` differ only in the type of the statistics.

| Member | Type | Meaning |
|---|---|---|
| `mesh` | [`tet_mesh`](mesh.md#tet_mesh) | The new mesh |
| `parent_tetrahedra` | `std::vector<index_t>` | For each new tetrahedron, the original one that contains its centroid |
| `statistics` | See the table below | Statistics |

| Type of the statistics | Members besides `steiner_points`, `tetrahedra` and `regions` |
|---|---|
| `refine_mesh_statistics` | `refinement`, `optimization`, `rounding` |
| `coarsen_mesh_statistics` | `coarsening`, `optimization`, `rounding` |
| `adapt_anisotropic_statistics` | `anisotropy`, `coarsening`, `optimization`, `rounding` |

See [the statistics of generation](generate.md#generate_statistics) for the details of each member.

## `refine_mesh`

```cpp
result<refine_mesh_result> refine_mesh( const tet_mesh& mesh, const surface_mesh_view& input,
                                        const adapt_options& options );
```

Refines only around tetrahedra that miss a target. The original points are kept. If optimization is disabled, tetrahedra not affected by the refinement do not change.

### `adapt_options`

| Member | Type | Default | Meaning |
|---|---|---|---|
| `refinement` | [`refinement_options`](generate.md#refinement_options) | | Size and shape targets. `enabled` is ignored; refinement always runs |
| `element_sizes` | `std::span<const double>` | empty | Target size of each original tetrahedron. If `refinement.size` is also given, the smaller one is used. Entries that are 0 or less, infinite or NaN set no limit |
| `optimization` | [`optimization_options`](generate.md#optimization_options) | disabled | If enabled, parts not affected by the refinement change as well |
| `repair_rounding`, `threads`, `on_progress` | `bool`, `unsigned`, `progress_callback` | `true`, `0`, none | See [Conventions](#conventions) |

## `coarsen_mesh`

```cpp
result<coarsen_mesh_result> coarsen_mesh( const tet_mesh& mesh, const surface_mesh_view& input,
                                          const coarsen_options& options );
```

Contracts short edges to reduce the number of points. Only added points are removed; the input vertices stay.

### `coarsen_options`

| Member | Type | Default | Meaning |
|---|---|---|---|
| `size` | [`size_field`](generate.md#size_field) | none | Target size h. If `element_sizes` is not given either, nothing changes |
| `element_sizes` | `std::span<const double>` | empty | As in `adapt_options` |
| `min_edge_ratio` | `double` | `0.5` | Edges shorter than `min_edge_ratio` × h are contracted, unless that would make an edge longer than h. Greater than 0 and less than 1 |
| `max_radius_edge_ratio` | `double` | `2.0` | Upper bound of (circumradius / shortest edge) after a contraction; 0 for no limit |
| `min_dihedral_deg` | `double` | `5.0` | Lower bound of the smallest dihedral angle (degrees) after a contraction |
| `max_passes` | `std::size_t` | `8` | Upper bound on the number of passes. Each pass is followed by optimization |
| `optimization` | [`optimization_options`](generate.md#optimization_options) | enabled | Optimization |
| `repair_rounding`, `threads`, `on_progress` | `bool`, `unsigned`, `progress_callback` | `true`, `0`, none | See [Conventions](#conventions) |

If the tetrahedra before a contraction already miss `max_radius_edge_ratio` or `min_dihedral_deg`, those after it may miss them as well. `default_optimization()` is a static member function that returns the default value of `optimization` (also in `anisotropic_options`).

## `adapt_anisotropic`

```cpp
result<adapt_anisotropic_result> adapt_anisotropic( const tet_mesh& mesh, const surface_mesh_view& input,
                                                    const anisotropic_options& options );
```

Fits the mesh to target lengths that differ by direction, by splitting and contracting edges, reconnecting tetrahedra and moving points. The target is given as a [metric](#metrics).

### `anisotropic_options`

| Member | Type | Default | Meaning |
|---|---|---|---|
| `metric` | `metric_field` | none | The metric as a function. Give exactly one of `metric.function` and `element_metrics` |
| `element_metrics` | `std::span<const metric_tensor>` | empty | The metric of each original tetrahedron |
| `max_length` | `double` | √2 | Edges longer than this in the metric are split |
| `min_length` | `double` | 1/√2 | Edges shorter than this in the metric are contracted |
| `max_radius_edge_ratio` | `double` | `2.0` | As in `coarsen_options`, but measured in the metric |
| `min_dihedral_deg` | `double` | `5.0` | As in `coarsen_options`, but measured in the metric |
| `max_passes` | `std::size_t` | `10` | Upper bound on the number of passes. Stops once little changes |
| `max_points` | `std::size_t` | `0` | Upper bound on the number of vertices; 0 chooses it from the metric. If it is reached, `statistics.anisotropy.point_limit` is `true` |
| `optimization` | [`optimization_options`](generate.md#optimization_options) | enabled | Optimization, with the quality measured in the metric. `insertion` is ignored |
| `repair_rounding`, `threads`, `on_progress` | `bool`, `unsigned`, `progress_callback` | `true`, `0`, none | See [Conventions](#conventions) |

## Metrics

`#include <tetramesh/metric.hpp>`

A metric is a symmetric positive definite 3 × 3 matrix M that describes the target length in every direction. The length of a vector w is defined as √(wᵀ M w), and the goal is a mesh whose edges all have a length close to 1. Metrics are usually made with `metric_from_directions()`.

### `metric_tensor` and `metric_field`

```cpp
using metric_tensor = std::array<double, 6>; // xx, yy, zz, xy, yz, xz
```

`metric_field` has the member `function` (`std::function<metric_tensor( const std::array<double, 3>& )>`), which returns the metric at a point. The returned value must always satisfy `is_metric()`. It is called from several threads at once.

### Making and checking metrics

```cpp
result<metric_tensor> metric_from_directions( const std::array<std::array<double, 3>, 3>& directions,
                                              const std::array<double, 3>& sizes );
metric_tensor isotropic_metric( double h ) noexcept;
bool is_metric( const metric_tensor& m ) noexcept;
double metric_length( const metric_tensor& m, const std::array<double, 3>& a, const std::array<double, 3>& b ) noexcept;
```

| Function | Meaning |
|---|---|
| `metric_from_directions` | Returns the metric with edge length `sizes[ k ]` along `directions[ k ]`. The direction vectors may have any length. If they are not orthogonal, they are orthogonalized, starting from the first. Error: `invalid_input` (sizes not finite and positive, directions not linearly independent, or sizes too far apart) |
| `isotropic_metric` | Returns the metric with edge length `h` in every direction |
| `is_metric` | `true` if the metric is finite and positive definite |
| `metric_length` | The length from `a` to `b` in the metric |

### `analyze_metric`

```cpp
metric_report analyze_metric( const tet_mesh& mesh, const metric_field& field,
                              double min_length = 0.70710678118654752, double max_length = 1.4142135623730951 );
```

Evaluates how well a mesh fits a metric. Edges are measured with the metric at their midpoint, tetrahedra with that at their centroid.

| Member of `metric_report` | Type | Meaning |
|---|---|---|
| `edges` | `std::size_t` | Number of edges measured |
| `short_edges`, `long_edges` | `std::size_t` | Number of edges shorter than `min_length` and longer than `max_length` |
| `min_length`, `max_length`, `mean_length` | `double` | Smallest, largest and mean edge length |
| `efficiency` | `double` | How well the mesh fits: 1 for an ideal mesh, lower the further it is from the target |
| `tetrahedra` | `std::size_t` | Number of tetrahedra measured |
| `min_dihedral_deg` | `double` | Smallest dihedral angle (degrees) |
| `max_radius_edge_ratio`, `mean_radius_edge_ratio` | `double` | Largest and mean (circumradius / shortest edge) |
| `below_10_deg` | `std::size_t` | Number of tetrahedra whose smallest dihedral angle is below 10 degrees |
| `invalid_metrics` | `std::size_t` | Number of edges and tetrahedra not measured because the metric is invalid there |
