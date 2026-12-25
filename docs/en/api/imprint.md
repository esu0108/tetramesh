# Marking parts of a surface

[日本語](../../ja/api/imprint.md) | English

`#include <tetramesh/imprint.hpp>` (includes `convex_volume.hpp`)

Cuts out parts of a surface and gives them surface ids (`surface_ids`). Use it to set boundary conditions on areas that do not match the triangles of the input, such as electrodes, loaded faces and inlets.

- [`imprint`](#imprint), [`imprint_area`](#imprint_area), [`imprint_options`](#imprint_options), [`imprint_result`](#imprint_result)
- [`convex_volume`](#convex_volume), [functions that make volumes](#functions-that-make-volumes)

## `imprint`

```cpp
result<imprint_result> imprint( const surface_mesh_view& input, std::span<const imprint_area> areas,
                                const imprint_options& options = {} );
```

Splits the surface along the outline of its part inside the volumes, and gives that part an id.

```cpp
// Give a round area on the top the id 1
const auto disc = tetramesh::cylinder_volume( { 0.5, 0.5, 1 }, { 0, 0, 1 }, 0.1, 0.05 );
if ( !disc ) return 1;
const std::vector<tetramesh::imprint_area> areas{ { { *disc }, 1 } };
const auto marked = tetramesh::imprint( surface, areas );
if ( !marked ) return 1;
const auto result = tetramesh::generate( marked->surface.view(), options );
```

- The id goes to the part of the input surface inside the volume, not to the surface of the volume. Choose the depth of the volume so that it does not reach the far side.
- Where areas overlap, the last one counts. The ids outside the areas do not change.
- With a `tolerance` close to the width of an area, narrow parts can be cut through. With a smaller one, this can still happen to areas that share a side, but very rarely.
- The shape of the surface and the coordinates of the input vertices stay the same.
- The parts of a triangle are in the same plane up to the rounding of double. While [`merge_coplanar_facets`](generate.md#generate_options) is on (the default), the splits inside flat faces have no effect. Parts with different ids are not merged, so the outline stays.
- Constraint segments (`segments`) are split where the edges along them are.
- Edges shared by three or more triangles and open surfaces are supported.

| Error | Condition |
|---|---|
| `invalid_input` | Invalid array sizes, vertex indices or coordinates. An invalid volume or `tolerance`. An area whose volumes contain no part of the surface |
| `unsupported_geometry` | More elements than `index_t` can number |
| `out_of_memory` | Out of memory |

## `imprint_area`

| Member | Type | Meaning |
|---|---|---|
| `volumes` | `std::vector<convex_volume>` | One or more convex volumes. The area is the part of the surface inside any of them. Combine several for areas that are not convex |
| `surface_id` | `std::int32_t` | The id to give |

## `imprint_options`

| Member | Type | Default | Meaning |
|---|---|---|---|
| `tolerance` | `double` | `0` | Where the outline passes close to a vertex or an edge of the surface (except edges inside flat faces), moves it onto them by up to this distance. Where volumes or areas share a side, both move in the same way, so there are no gaps between them. This avoids small angles between the outline and the edges, which leave tetrahedra of a poor shape. On curved surfaces, a good value is 1/4 of the shortest edge of the outline or of the triangles there. The edges of the outline of `cylinder_volume()` are about `2π × radius / corners` long. Values much smaller than that can give a worse shape than 0 |

## `imprint_result`

| Member | Type | Meaning |
|---|---|---|
| `surface` | [`surface_mesh`](surface.md#surface_mesh) | The surface after the splits. The vertices of the input come first, in their original order |
| `triangle_sources` | `std::vector<index_t>` | For each triangle, the index of the original one |

## `convex_volume`

A convex volume: the points `x` with `dot( normal, x ) <= offset` for all sides. It need not be closed; the space between two parallel planes is an example.

| Member | Type | Meaning |
|---|---|---|
| `sides` | `std::vector<side>` | The sides. A `side` has `normal` (pointing outward, of any length except 0) and `offset` |

## Functions that make volumes

```cpp
result<convex_volume> box_volume( const std::array<double, 3>& min, const std::array<double, 3>& max );
result<convex_volume> prism_volume( std::span<const std::array<double, 3>> polygon, double depth );
result<convex_volume> cylinder_volume( const std::array<double, 3>& center, const std::array<double, 3>& axis,
                                       double radius, double depth, std::size_t corners = 32 );
```

| Function | Volume |
|---|---|
| `box_volume` | An axis-aligned box |
| `prism_volume` | A prism: the flat convex polygon `polygon`, extended by `depth` on both sides. The corners may be in either orientation |
| `cylinder_volume` | A cylinder around `center`, extended by `depth` in both directions of `axis`. The circle is approximated by a regular polygon with `corners` corners on it. With 32 corners, its area is about 0.6 % smaller than that of the circle |

Errors: `invalid_input` (values not finite, `min` not below `max`, `radius` or `depth` not positive, fewer than 3 `corners`, or a polygon that is not convex, not flat or without area).
