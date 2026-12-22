#pragma once

#include <tetramesh/generate.hpp>
#include <tetramesh/result.hpp>
#include <tetramesh/surface_mesh.hpp>

#include <filesystem>
#include <istream>
#include <ostream>

namespace tetramesh::io
{
    /// VTK XML (.vtu, ASCII) with the cell data "region" and the point data "steiner" (1
    /// for added points).
    void write_vtu( const tet_mesh& mesh, std::ostream& out );
    [[nodiscard]] result<void> write_vtu( const tet_mesh& mesh, const std::filesystem::path& path );

    /// Gmsh MSH 4.1 (ASCII): tetrahedra, boundary triangles (each once) and segment
    /// edges, in physical groups named "region <id>", "surface <id>" and "segments". Node
    /// k + 1 is vertex k.
    void write_msh( const tet_mesh& mesh, std::ostream& out );
    [[nodiscard]] result<void> write_msh( const tet_mesh& mesh, const std::filesystem::path& path );

    /// Reads .obj, .stl, .ply or .off, by the file extension. The surface is not checked;
    /// see validate_surface().
    /// Errors: invalid_input.
    [[nodiscard]] result<surface_mesh> read_surface( const std::filesystem::path& path );
    [[nodiscard]] result<surface_mesh> read_obj( std::istream& in );
    [[nodiscard]] result<surface_mesh> read_stl( std::istream& in );
    [[nodiscard]] result<surface_mesh> read_ply( std::istream& in );
    [[nodiscard]] result<surface_mesh> read_off( std::istream& in );
} // namespace tetramesh::io
