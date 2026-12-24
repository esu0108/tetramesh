# Input and validation

[日本語](../../ja/api/surface.md) | English

- [`surface_mesh_view`](#surface_mesh_view), [`surface_mesh`](#surface_mesh), [`surface_read_info`](#surface_read_info)
- [`validate_surface`](#validate_surface), [`validation_options`](#validation_options), [`validation_report`](#validation_report)
- [`to_error`](#to_error)

## `surface_mesh_view`

`#include <tetramesh/surface_mesh.hpp>`

The input surface. It refers to arrays and does not own them.

| Member | Type | Meaning |
|---|---|---|
| `coordinates` | `std::span<const double>` | x y z per vertex |
| `triangles` | `std::span<const index_t>` | 3 vertex indices per triangle |
| `surface_ids` | `std::span<const std::int32_t>` | An id per triangle, passed on to the boundary triangles of the output. If empty, all ids are 0 |
| `segments` | `std::span<const index_t>` | Segments to keep as edges of the mesh, 2 vertex indices each. They must not touch triangles or other segments except at vertices. Edges of triangles are allowed |

```cpp
const auto result = tetramesh::generate( { coordinates, triangles } );
```

## `surface_mesh`

A surface that owns its arrays, as returned by `io::read_surface()`.

| Member | Type | Meaning |
|---|---|---|
| `coordinates`, `triangles`, `surface_ids`, `segments` | `std::vector` | As in `surface_mesh_view` |
| `info` | `surface_read_info` | Conversions made while reading |
| `view()` | `surface_mesh_view` | A `surface_mesh_view` of this surface |

## `surface_read_info`

| Member (`std::size_t`) | Meaning |
|---|---|
| `merged_vertices` | Vertices merged because their coordinates are equal (STL) |
| `triangulated_polygons` | Faces with four or more corners that were split into triangles |
| `ignored_elements` | Elements that were skipped (points in OBJ files) |

## `validate_surface`

`#include <tetramesh/validation.hpp>`

```cpp
result<validation_report> validate_surface( const surface_mesh_view& mesh, const validation_options& options = {} );
```

Checks a surface and reports the problems found. The input is not modified. `generate()` runs the same checks, so call this only if you need the list of problems.

Problems of the surface are in the `validation_report`. The `result` holds an error only if the arrays have invalid sizes (`invalid_input`) or memory runs out (`out_of_memory`).

```cpp
const auto report = tetramesh::validate_surface( surface );
if ( report && !report->is_valid() )
    for ( const auto& issue : report->issues )
        std::cerr << to_string( issue.kind ) << ' ' << issue.elements[ 0 ] << '\n';
```

## `validation_options`

| Member | Type | Default | Meaning |
|---|---|---|---|
| `check_self_intersections` | `bool` | `true` | Checks for self-intersections, the slowest of the checks |
| `plc` | `bool` | `false` | Allows open surfaces, edges shared by three or more triangles, and any orientation |
| `max_stored_issues` | `std::size_t` | `1000` | Upper bound on the number of stored problems, for errors and warnings separately |
| `threads` | `unsigned` | `0` | Number of threads; 0 uses all hardware threads. The result does not depend on it |

## `validation_report`

| Member | Type | Meaning |
|---|---|---|
| `is_valid()` | `bool` | There are no errors and every check was completed |
| `issues` | `std::vector<validation_issue>` | The problems found |
| `error_count`, `warning_count` | `std::size_t` | Number of errors and warnings, including those not stored |
| `truncated` | `bool` | Some problems exceeded the limit and were not stored |
| `skipped_checks` | `std::vector<validation_check>` | Checks skipped because of other problems |
| `vertex_count`, `triangle_count` | `std::size_t` | Number of vertices and triangles |
| `component_count` | `std::size_t` | Number of parts connected by shared vertices (connected components) |
| `count( kind )` | `std::size_t` | Number of stored problems of that `kind` |

### `validation_issue`

| Member | Type | Meaning |
|---|---|---|
| `kind` | `issue_kind` | The kind of problem |
| `severity` | `issue_severity` | `error` or `warning` |
| `elements` | `std::array<index_t, 2>` | The elements concerned. Their meaning depends on the kind. Unused entries are `invalid_index` |

### `issue_kind`

"Elements" tells what the entries of `elements` are: V is a vertex, T a triangle and S a segment. Kinds marked with * are not reported if `plc` is `true`.

| Value | Elements | Meaning |
|---|---|---|
| `empty_mesh` | | There are no triangles |
| `non_finite_coordinate` | V | A coordinate is infinite or NaN |
| `coordinate_out_of_range` | V | A coordinate is outside the supported range |
| `index_out_of_range` | T | A vertex index is out of range |
| `repeated_vertex_in_triangle` | T | The triangle uses a vertex twice |
| `degenerate_triangle` | T | The three vertices are on a line |
| `duplicate_vertex` | V, V | The coordinates are equal |
| `duplicate_triangle` | T, T | The vertices are the same |
| `open_boundary_edge` * | V, V | An edge of only one triangle |
| `non_manifold_edge` * | V, V | An edge of three or more triangles |
| `inconsistent_orientation` * | T, T | Neighboring triangles have different orientations |
| `non_manifold_vertex` * | V | The triangles around the vertex form two or more groups not connected by edges |
| `self_intersection` | T, T | The triangles intersect other than at shared vertices and edges |
| `unreferenced_vertex` | V | No triangle or segment uses the vertex (warning). If it lies in a meshed space, it becomes a vertex of the mesh |
| `invalid_segment` | S | A vertex index is out of range, or both ends are the same |
| `duplicate_segment` | S, S | The ends are the same |
| `segment_intersection` | S, T | They intersect other than at shared vertices |
| `segments_intersect` | S, S | They intersect other than at a shared end |
| `vertex_on_segment` | V, S | A vertex lies inside the segment |
| `vertex_on_triangle` | V, T | A vertex that no triangle or segment uses lies on the triangle |

`std::string_view to_string( issue_kind kind )` returns the name of the value.

### `validation_check`

| Value | Checks |
|---|---|
| `geometry` | Degenerate triangles, duplicate vertices |
| `topology` | Connections at edges and vertices, orientation |
| `self_intersection` | Intersections |

## `to_error`

```cpp
error to_error( const validation_report& report );
```

Converts the first error of the report into an `error`. `report.is_valid()` must be `false`.
