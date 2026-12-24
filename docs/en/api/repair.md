# Repairing surfaces

[日本語](../../ja/api/repair.md) | English

`#include <tetramesh/repair.hpp>`

Repairs a surface for which `validate_surface()` reports problems, only where they are.

- [`repair_surface`](#repair_surface), [`repair_options`](#repair_options)
- [`repair_result`](#repair_result), [`repair_counts`](#repair_counts)

## `repair_surface`

```cpp
result<repair_result> repair_surface( const surface_mesh_view& input, const repair_options& options = {} );
```

```cpp
const auto surface = tetramesh::io::read_surface( "part.stl" );
if ( !surface ) return 1;
tetramesh::repair_options repair;
repair.tolerance = 1e-4; // the width of the gaps to close
const auto repaired = tetramesh::repair_surface( surface->view(), repair );
if ( !repaired ) return 1;
if ( !repaired->remaining.is_valid() )
    std::cerr << to_error( repaired->remaining ).message << '\n'; // a problem that is left
const auto result = tetramesh::generate( repaired->surface.view(), options );
```

The steps, in order:

1. Remove triangles with coordinates that are not finite, and merge vertices with equal coordinates.
2. Leave closed bodies without problems as they are, and repair the connections of the rest:
   - Close the gaps between open edges (edges of one triangle) up to the width `tolerance`. Where a vertex of another edge is on an edge, the edge is split there.
   - Remove triangles without area and duplicate triangles.
   - Remove extra faces that stick out of a closed surface (open parts at edges of three or more triangles).
   - Give neighboring triangles the same orientation, that of the larger area.
   - Close the holes that remain with triangles between the vertices on their rims.
3. Remove pieces smaller than `min_piece_size`.
4. Split triangles that intersect along the common lines, and keep only the outer boundary of the whole. Bodies that overlap or touch become one, and parts where the surface is folded over disappear.

- The vertices, triangles and surface ids of the parts without problems stay the same, in the same order.
- With `plc` set to `true`, extra faces, orientations and holes are left as they are. Triangles that intersect are only split, and the faces inside are kept.
- **A body inside another one without contact** counts as a cavity and is kept.
- **Bodies that touch only at edges or vertices** are not repaired but reported in `remaining` (`non_manifold_edge`, `non_manifold_vertex`). Such a surface can be passed to `generate()` with `generate_options::plc` set to `true`.
- The coordinates of the vertices on the common lines are rounded to double. In the parts that intersect, points within 10⁻¹¹ (relative to the size of the whole) or `tolerance` of each other become one.
- A hole is closed with a small area between the vertices on its rim. The original curved surface of a large hole is not restored.
- There is no guarantee that every problem is repaired. Always check `remaining`.

| Error | Condition |
|---|---|
| `invalid_input` | Invalid array sizes or vertex indices. `tolerance` or `min_piece_size` negative or not finite |
| `unsupported_geometry` | More elements than `index_t` can number |
| `out_of_memory` | Out of memory |

## `repair_options`

| Member | Type | Default | Meaning |
|---|---|---|---|
| `tolerance` | `double` | `0` | Gaps between open edges are closed up to this width. With 0, only edges that coincide exactly are joined. In the parts that intersect, points within this distance become one. Use a value smaller than the details of the surface |
| `plc` | `bool` | `false` | As in `generate_options::plc`. Keeps open surfaces, edges of three or more triangles, any orientation and faces inside bodies |
| `resolve_intersections` | `bool` | `true` | Splits triangles that intersect and keeps only the outer boundary |
| `fill_holes` | `bool` | `true` | Closes the holes that remain |
| `hole_surface_id` | `std::int32_t` | `0` | The surface id of the triangles that close holes |
| `min_piece_size` | `double` | `0` | Removes connected pieces with a bounding box diagonal below this. With 0, none |
| `threads` | `unsigned` | `0` | Number of threads; 0 uses all hardware threads. The result does not depend on it |

## `repair_result`

| Member | Type | Meaning |
|---|---|---|
| `surface` | [`surface_mesh`](surface.md#surface_mesh) | The repaired surface, without vertices that nothing uses |
| `vertex_sources` | `std::vector<index_t>` | For each vertex, the index of that of the input. `invalid_index` for the vertices made on intersections |
| `triangle_sources` | `std::vector<index_t>` | For each triangle, the index of that of the input. `invalid_index` for the triangles that close holes |
| `counts` | `repair_counts` | What was repaired |
| `remaining` | [`validation_report`](surface.md#validation_report) | The validation after the repair. If `is_valid()` is `true`, the surface can be passed to `generate()`. After a repair with `plc` set to `true`, set `generate_options::plc` to `true` as well |

## `repair_counts`

| Member (`std::size_t`) | Meaning |
|---|---|
| `merged_vertices` | Merged vertices |
| `removed_triangles` | Removed triangles: without area, duplicate or with invalid coordinates |
| `split_edges` | Splits of open edges |
| `removed_flaps` | Removed extra faces |
| `removed_pieces` | Removed small pieces |
| `flipped_triangles` | Triangles with a changed orientation |
| `resolved_intersections` | Resolved intersections (pairs of triangles) |
| `filled_holes` | Closed holes |
| `open_holes` | Holes that could not be closed, for example because the triangles would meet other parts of the surface and `resolve_intersections` is `false` |
