# Input and output

[日本語](../../ja/api/io.md) | English

`#include <tetramesh/io.hpp>`, namespace `tetramesh::io`

## Reading

```cpp
result<surface_mesh> read_surface( const std::filesystem::path& path );

result<surface_mesh> read_obj( std::istream& in );
result<surface_mesh> read_stl( std::istream& in );
result<surface_mesh> read_ply( std::istream& in );
result<surface_mesh> read_off( std::istream& in );
```

`read_surface` chooses the format by the file extension, ignoring case. To read binary STL or PLY from a stream, open it with `std::ios::binary`.

Whether the surface is closed, free of self-intersections and so on is not checked here. `generate()` and [`validate_surface()`](surface.md#validate_surface) do that.

Errors: `invalid_input` (the file cannot be opened, the extension is not supported, or the format has errors), `out_of_memory`. For format errors, the message contains the line number or byte position.

| Format | Supported contents | `surface_ids` |
|---|---|---|
| OBJ | `v`, `f` and `l` (stored in `segments`), including negative indices. Normals, textures and materials are ignored | From 0 in order of appearance, if there are `g` or `o` statements |
| STL | ASCII and binary. Vertices with equal coordinates are merged | From 0 in order of appearance, if an ASCII file has two or more `solid`s |
| PLY | ASCII and binary (both byte orders). `x` `y` `z` of `vertex` and `vertex_indices` (or `vertex_index`) of `face`. The rest is ignored | None |
| OFF | Vertices and faces. Colors are ignored | None |

Faces with four or more corners are split into a fan of triangles around their first vertex. Concave faces may not be split correctly. [`surface_mesh::info`](surface.md#surface_read_info) holds the number of conversions made while reading.

## Writing

```cpp
result<void> write_vtu( const tet_mesh& mesh, const std::filesystem::path& path );
result<void> write_msh( const tet_mesh& mesh, const std::filesystem::path& path );

void write_vtu( const tet_mesh& mesh, std::ostream& out );
void write_msh( const tet_mesh& mesh, std::ostream& out );
```

The functions that take a path return `invalid_input` if writing fails. With the functions that write to a stream, check the state of the stream. Coordinates are written with enough digits to restore the double values exactly.

| Format | Contents |
|---|---|
| VTU (VTK XML, ASCII) | Tetrahedra, with the cell data `region` (region id) and the point data `steiner` (1 for added points). For visualization in ParaView and similar programs |
| MSH (Gmsh 4.1, ASCII) | Tetrahedra, boundary triangles and edges along segments. For finite element solvers and similar programs |

The physical groups in MSH files are named `region <id>` for regions, `surface <id>` for the boundary and `segments` for segments. Node numbers are vertex indices + 1. Boundary triangles that appear from both sides are written once.
