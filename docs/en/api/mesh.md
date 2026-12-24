# Mesh

[日本語](../../ja/api/mesh.md) | English

- [`tet_mesh`](#tet_mesh), [`steiner_point`](#steiner_point), [`mesh_diagnostics`](#mesh_diagnostics)
- [`build_adjacency`](#build_adjacency), [`mesh_adjacency`](#mesh_adjacency)
- [`build_point_locator`](#build_point_locator), [`point_locator`](#point_locator), [`point_location`](#point_location)
- [`validate_mesh`](#validate_mesh), [`mesh_validation_report`](#mesh_validation_report)

## `tet_mesh`

`#include <tetramesh/generate.hpp>`

A tetrahedral mesh. In the tables below, `n` is the number of vertices, `m` of tetrahedra, `b` of boundary triangles and `e` of edges along segments.

**Vertices**

| Member | Type | Size | Meaning |
|---|---|---|---|
| `coordinates` | `std::vector<double>` | 3n | x y z. The input vertices in their original order, followed by the added points |
| `input_vertex_count` | `std::size_t` | | Number of input vertices |
| `steiner_points` | `std::vector<steiner_point>` | n − `input_vertex_count` | The added points. `steiner_points[ k ]` is vertex `input_vertex_count + k` |

**Tetrahedra**

| Member | Type | Size | Meaning |
|---|---|---|---|
| `tetrahedra` | `std::vector<index_t>` | 4m | Vertex indices a b c d, oriented so that `det[ b - a, c - a, d - a ] > 0` |
| `tetrahedron_regions` | `std::vector<std::int32_t>` | m | Region id; 0 without seeds |
| `neighbors` | `std::vector<index_t>` | 4m | Four per tetrahedron. Entry `i` is the tetrahedron that shares the face opposite vertex `i`, or `invalid_index` if there is none |

**Boundary**

The boundary triangles are the outer faces of the mesh, the faces between regions, and faces inside a space given with `plc`. Faces between regions and faces inside a space appear once from each side.

| Member | Type | Size | Meaning |
|---|---|---|---|
| `boundary_triangles` | `std::vector<index_t>` | 3b | Vertex indices. The normal points out of the tetrahedron the triangle belongs to |
| `boundary_triangle_sources` | `std::vector<index_t>` | b | The corresponding input triangle. If `merge_coplanar_facets` is on (the default), the first triangle of the same group in `surface_triangles` |
| `boundary_triangle_tetrahedra` | `std::vector<index_t>` | b | The tetrahedron it belongs to |
| `boundary_triangle_surface_ids` | `std::vector<std::int32_t>` | b | The `surface_ids` entry of the corresponding input triangle; 0 if none was given |

**Segments** (if the input has `segments`)

| Member | Type | Size | Meaning |
|---|---|---|---|
| `segment_edges` | `std::vector<index_t>` | 2e | Edges of the mesh along the segments, in order from one end of each segment to the other |
| `segment_edge_sources` | `std::vector<index_t>` | e | The corresponding input segment |

**Retriangulated surface** (empty if `merge_coplanar_facets` is `false`)

| Member | Type | Meaning |
|---|---|---|
| `surface_triangles` | `std::vector<index_t>` | The triangles after retriangulation, as many as in the input |
| `surface_triangle_groups` | `std::vector<index_t>` | The group of each triangle in `surface_triangles`. A group is a set of connected triangles in the same plane |
| `input_triangle_groups` | `std::vector<index_t>` | The group of each input triangle |
| `coplanar_tolerance` | `double` | Upper bound of the distance between the vertices of a group and its plane, in the unit of the coordinates. If 0, the groups lie in exactly the same plane |

**Other**

| Member | Type | Meaning |
|---|---|---|
| `diagnostics` | `mesh_diagnostics` | Additional information about the refinement |

## `steiner_point`

The exact position of an added point. For points on edges and faces, the exact position is given by the formula below, and `coordinates` holds the rounded value.

| `kind` | Position |
|---|---|
| `steiner_kind::segment` | `a + t (b - a)`, on an edge or segment of the input |
| `steiner_kind::facet` | `a + t (b - a) + s (c - a)`, in a triangle of the input |
| `steiner_kind::interior` | The value in `coordinates` |

| Member | Type | Meaning |
|---|---|---|
| `kind` | `steiner_kind` | The kind of point |
| `a`, `b`, `c` | `index_t` | Indices of input vertices; `invalid_index` if unused |
| `t`, `s` | `double` | Coefficients of the formula |

## `mesh_diagnostics`

Additional information about the refinement, for `report_unmet()` and visualization. Empty if refinement is disabled.

| Member | Type | Meaning |
|---|---|---|
| `protected_vertices` | `std::vector<index_t>` | Vertices at sharp corners of the input |
| `protected_radii` | `std::vector<double>` | Radius of the ball around each of them in which no split is made to improve the shape |
| `protected_segments` | `std::vector<index_t>` | Input edges where faces meet at a small angle, and the long edges of input triangles that are narrow compared to the size, in smooth parts of the surface. 2 vertex indices each |
| `protected_segment_radii` | `std::vector<double>` | Distance from each of them within which no split is made to improve the shape |
| `feature_size` | `std::vector<double>` | Local feature size of the input at each vertex. At points added inside the volume, an upper bound of it. Empty if `feature_size_factor` is 0 |

## `build_adjacency`

`#include <tetramesh/adjacency.hpp>`

```cpp
result<mesh_adjacency> build_adjacency( const tet_mesh& mesh );
```

Computes which tetrahedra meet at each vertex, edge and face. For the neighbors of a tetrahedron, use `tet_mesh::neighbors`.

Errors: `invalid_input` (a vertex index is out of range), `unsupported_geometry` (too many edges or faces), `out_of_memory`.

```cpp
// The tetrahedra that contain vertex v
for ( std::size_t k = a.vertex_tetrahedra_offsets[ v ]; k < a.vertex_tetrahedra_offsets[ v + 1 ]; ++k )
    use( a.vertex_tetrahedra[ k ] );
```

## `mesh_adjacency`

| Member | Type | Meaning |
|---|---|---|
| `vertex_tetrahedra_offsets` | `std::vector<std::size_t>` | Where the range of each vertex starts in `vertex_tetrahedra`. The last entry is the total number of elements |
| `vertex_tetrahedra` | `std::vector<index_t>` | The tetrahedra that contain the vertex |
| `edges` | `std::vector<index_t>` | Edges, 2 vertex indices each (smaller first) |
| `tetrahedron_edges` | `std::vector<index_t>` | 6 edges per tetrahedron: ab, ac, ad, bc, bd, cd |
| `edge_tetrahedra_offsets` | `std::vector<std::size_t>` | Where the range of each edge starts in `edge_tetrahedra`. The last entry is the total number of elements |
| `edge_tetrahedra` | `std::vector<index_t>` | The tetrahedra that contain the edge |
| `faces` | `std::vector<index_t>` | Faces, 3 vertex indices each (ascending) |
| `tetrahedron_faces` | `std::vector<index_t>` | 4 faces per tetrahedron. Entry `i` is the face opposite vertex `i` |
| `face_tetrahedra` | `std::vector<index_t>` | 2 tetrahedra per face. If there is only one, the second is `invalid_index` |

## `build_point_locator`

`#include <tetramesh/locate.hpp>`

```cpp
result<point_locator> build_point_locator( const tet_mesh& mesh );
```

Makes a [`point_locator`](#point_locator), which finds the tetrahedra that contain given points. Tetrahedra that are not positively oriented are left out.

Errors: `invalid_input` (a vertex index is out of range), `numerical_failure` (coordinates outside the supported range), `out_of_memory`.

```cpp
const auto locator = tetramesh::build_point_locator( mesh );
if ( !locator ) return 1;
const auto at = locator->locate( { 0.5, 0.5, 0.5 } );
if ( at.is_inside() )
{
    double value = 0; // interpolated from the values at the vertices
    for ( std::size_t i = 0; i < 4; ++i )
        value += at.weights[ i ] * vertex_values[ mesh.tetrahedra[ 4 * std::size_t{ at.tetrahedron } + i ] ];
}
```

## `point_locator`

```cpp
point_location locate( const std::array<double, 3>& p ) const;
std::vector<point_location> locate_all( std::span<const double> points, unsigned threads = 0 ) const;
```

| Member | Meaning |
|---|---|
| `locate` | Returns the tetrahedron that contains the point `p` |
| `locate_all` | Finds many points (x y z per point) in parallel and returns the results in the order of the points. `threads` does not affect the result |

- Whether a point is inside the mesh is decided exactly for the values in `coordinates`. No point is missed between neighboring tetrahedra. If triangles approximate a curved surface, points on the original surface can be outside the mesh.
- It holds a copy of the data it needs, so the mesh can be destroyed afterwards.
- It can be used from several threads at once.

## `point_location`

| Member | Type | Meaning |
|---|---|---|
| `tetrahedron` | `index_t` | The tetrahedron that contains the point. On a shared face, edge or vertex, the one with the lowest index. Outside the mesh, `invalid_index` |
| `weights` | `std::array<double, 4>` | Barycentric coordinates, in the order of the vertices of the tetrahedron; 0 or more, with sum 1. If the point is on a face, the value of the opposite vertex is exactly 0. Outside the mesh, all are 0 |
| `is_inside()` | `bool` | The point is inside the mesh or on its boundary |

## `validate_mesh`

`#include <tetramesh/mesh_validation.hpp>`

```cpp
mesh_validation_report validate_mesh( const tet_mesh& mesh, const surface_mesh_view& input, unsigned threads = 0 );
```

Checks exactly that a mesh is consistent and matches the input surface. Meshes returned by `generate()` and the other functions have been checked already, so this is meant for meshes read back from a file, for example.

Overlaps between parts that share no face are not detected.

## `mesh_validation_report`

| Member | Type | Meaning |
|---|---|---|
| `is_valid()` | `bool` | No problems were found |
| `issues` | `std::vector<mesh_issue>` | The problems found, at most 100 |
| `issue_count` | `std::size_t` | Number of problems |
| `uncovered_facets` | `std::size_t` | Number of input triangles without a boundary triangle. Occurs only with seeds |
| `uncovered_segments` | `std::size_t` | Number of input segments without an edge. Occurs only with seeds |

### `mesh_issue`

| Member | Type | Meaning |
|---|---|---|
| `kind` | `mesh_issue_kind` | The kind of problem |
| `element` | `index_t` | Index of the element concerned (a tetrahedron, boundary triangle or input triangle) |
| `detail` | `std::string` | Description |

### `mesh_issue_kind`

| Value | Meaning |
|---|---|
| `malformed_arrays` | Array sizes are invalid, or the input vertices were changed |
| `invalid_steiner_point` | The coordinates of an added point do not match its formula in `steiner_points` |
| `invalid_tetrahedron` | A vertex index is out of range or repeated |
| `non_positive_tetrahedron` | The orientation is not positive |
| `non_conforming_face` | Three or more tetrahedra, or two on the same side, share a face |
| `wrong_neighbor` | `neighbors` does not match the actual neighbors |
| `wrong_boundary_triangle` | The boundary triangles do not match the actual boundary |
| `facet_not_covered` | An input triangle and its boundary triangles do not cover the same area |
| `surface_retriangulation` | `surface_triangles` does not match the input surface |
| `segment_not_covered` | The edges of the mesh along an input segment have a gap |
