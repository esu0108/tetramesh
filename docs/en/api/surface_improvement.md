# Improving a surface

[日本語](../../ja/api/surface_improvement.md) | English

`#include <tetramesh/surface_improvement.hpp>`

Reduces the thin triangles of an input surface. Thin triangles stay on the surface of the mesh, and the tetrahedra at them become flat.

- [`improve_surface`](#improve_surface), [`improve_surface_options`](#improve_surface_options), [`improve_surface_result`](#improve_surface_result)

## `improve_surface`

```cpp
result<improve_surface_result> improve_surface( const surface_mesh_view& input, double tolerance,
                                                const improve_surface_options& options = {} );
```

Exchanges edges between neighboring triangles and removes vertices, so that fewer triangles have a small angle.

```cpp
const auto improved = tetramesh::improve_surface( surface->view(), 0.05 ); // the shape changes by up to 0.05
if ( !improved ) return 1;
const auto result = tetramesh::generate( improved->surface.view(), options );
```

- `tolerance` is the largest change of the shape, as a length (positive). Every point of the original surface is within this distance of the improved one, and the other way round.
- About 0.05 to 0.2 % of the size of the whole shape is a good start. Larger values leave fewer thin triangles.
- The remaining vertices do not move, and there are no new ones.
- The surface does not intersect itself. It also does not touch constraint segments or vertices that no triangle uses.
- These edges and their end vertices stay:
  - sharp edges, where the normals of the two triangles differ by more than `sharp_angle_deg`. Edges of triangles narrower than `tolerance` do not count as sharp
  - edges between different surface ids (`surface_ids`)
  - constraint segments (`segments`)
  - edges with only one triangle, with three or more, or with two of inconsistent orientation
- For thin triangles inside flat faces, [`merge_coplanar_facets`](generate.md#generate_options) (on by default) is enough. Use this function for curved surfaces with thin triangles.
- Thin triangles remain between edges that stay, and where improving them would exceed `tolerance`. `thin_triangles` is their number.

| Error | Condition |
|---|---|
| `invalid_input` | `tolerance` or an option is invalid, or `generate()` would reject the surface even with `plc = true` (intersections, duplicates, triangles without area and so on). Repair it with [`repair_surface()`](repair.md) first |
| `numerical_failure` | Coordinates out of range |
| `unsupported_geometry` | More elements than `index_t` can number |
| `out_of_memory` | Out of memory |

## `improve_surface_options`

| Member | Type | Default | Meaning |
|---|---|---|---|
| `min_angle_deg` | `double` | `25` | Triangles with a smaller angle are improved. More than 0, at most 60 |
| `sharp_angle_deg` | `double` | `40` | Edges where the normals of the two triangles differ by more are kept as sharp edges. More than 0, less than 90 |
| `threads` | `unsigned` | `0` | Number of threads; 0 uses all hardware threads. The result does not depend on it |

## `improve_surface_result`

| Member | Type | Meaning |
|---|---|---|
| `surface` | [`surface_mesh`](surface.md#surface_mesh) | The improved surface, with surface ids and constraint segments |
| `vertex_sources` | `std::vector<index_t>` | Per vertex: the number of the input vertex |
| `triangle_sources` | `std::vector<index_t>` | Per triangle: the number of an input triangle that was nearby, with the same surface id |
| `deviation` | `double` | A bound for the distance between the two surfaces. At most `tolerance` |
| `thin_triangles` | `std::size_t` | The number of triangles that still have an angle below `min_angle_deg` |
