# Combining bodies

[日本語](../../ja/api/combine.md) | English

`#include <tetramesh/combine.hpp>`

Combines bodies that overlap, touch or contain each other to one surface that separates their regions. Use it to mesh parts of different materials together. The tetrahedra on both sides of a boundary between regions share its nodes.

- [`combine_bodies`](#combine_bodies), [`body`](#body), [`combine_options`](#combine_options), [`combine_result`](#combine_result)

## `combine_bodies`

```cpp
result<combine_result> combine_bodies( std::span<const body> bodies, const combine_options& options = {} );
```

```cpp
// Where bodies overlap, the region is that of the last one.
const std::vector<tetramesh::body> bodies{ { outer.view(), 1 }, { b.view(), 3 }, { a.view(), 2 } };
const auto combined = tetramesh::combine_bodies( bodies );
if ( !combined || !combined->remaining.is_valid() ) return 1;

tetramesh::generate_options options;
options.plc = true; // always needed
options.region_seeds = combined->region_seeds;
const auto result = tetramesh::generate( combined->surface.view(), options );
```

- **Where bodies overlap**, the region is that of the last one. For nested bodies, list the outer ones first.
- **A body without a region id** (`std::nullopt`) is cut out of the bodies before it.
- **Bodies with the same id** become one region, without a surface between them.
- Parts of a body that stick out of the others stay, as part of its region.
- Triangles between regions with different ids appear in `boundary_triangles` of the output once from each side. To select only the outer surface, give each body its own `surface_ids`.
- Where the surface of a body passes close to a vertex of another one, there are short edges and thin triangles, which lead to flat tetrahedra. On curved surfaces, a `tolerance` often reduces them greatly.
- For surfaces that cross at a very small angle, or with very narrow gaps between them, `generate()` can take long for the combined surface, or fail. A `tolerance` can solve this.

| Error | Condition |
|---|---|
| `invalid_input` | There are no bodies, `generate()` would reject one of the surfaces (repair it with [`repair_surface()`](repair.md) first), or `gap` or `tolerance` is negative or not finite |
| `numerical_failure` | Coordinates out of range, or a space between the bodies is too thin to find a point in it |
| `unsupported_geometry` | There are constraint segments, or more elements than `index_t` can number |
| `out_of_memory` | Out of memory |

## `body`

| Member | Type | Meaning |
|---|---|---|
| `surface` | [`surface_mesh_view`](surface.md#surface_mesh_view) | A closed surface. Surfaces nested in it are cavities. The result keeps the `surface_ids` |
| `region_id` | `std::optional<std::int32_t>` | The region id. Without a value, the body is cut out |

## `combine_options`

| Member | Type | Default | Meaning |
|---|---|---|---|
| `gap` | `double` | `0` | Gaps and overlaps up to this size count as contact and are closed. Even with 0, the rounding of double is allowed for. For coordinates rounded to float, as in binary STL files, use a few times the rounding (about `1e-6` times the largest coordinate). Values that are too large can fail |
| `tolerance` | `double` | `0` | Moves points of the surface by up to this distance to remove short edges. On curved surfaces, 1/10 to 1/4 of the length of the edges of the surface is a good start. With 0, short edges remain, and points move only where bodies touch, by no more than rounding (up to about 1e-11 of the overall size if `gap` is 0) |
| `threads` | `unsigned` | `0` | Number of threads; 0 uses all hardware threads. The result does not depend on it |

## `combine_result`

| Member | Type | Meaning |
|---|---|---|
| `surface` | [`surface_mesh`](surface.md#surface_mesh) | The combined surface, for use with `generate_options::plc = true` |
| `region_seeds` | `std::vector<region_seed>` | Points inside the regions. A region can have several |
| `triangle_bodies` | `std::vector<index_t>` | Per triangle: the number of the body it comes from |
| `triangle_sources` | `std::vector<index_t>` | Per triangle: the number of the triangle in that body |
| `remaining` | [`validation_report`](surface.md#validation_report) | The validation of the combined surface. If `is_valid()` is `true`, `generate()` accepts it |
