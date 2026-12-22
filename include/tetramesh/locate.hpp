#pragma once

#include <tetramesh/generate.hpp>
#include <tetramesh/index.hpp>
#include <tetramesh/result.hpp>

#include <array>
#include <memory>
#include <span>
#include <vector>

namespace tetramesh
{
    namespace spatial
    {
        class tet_tree;
    }

    struct point_location
    {
        /// The tetrahedron containing the point: the one with the lowest index if the point
        /// is on a shared face, edge or vertex. invalid_index outside the mesh.
        index_t tetrahedron{ invalid_index };
        /// Barycentric coordinates in the order of its vertices: not negative, with sum 1.
        /// On a face, exactly 0 for the opposite vertex. All 0 outside.
        std::array<double, 4> weights{};

        [[nodiscard]] bool is_inside() const noexcept { return tetrahedron != invalid_index; }
    };

    /// Finds the tetrahedra containing given points. Holds a copy of what it needs of the
    /// mesh. Copies share it. Safe for concurrent use.
    class point_locator
    {
    public:
        /// Whether the point is inside is decided exactly, for the coordinates of the mesh.
        [[nodiscard]] point_location locate( const std::array<double, 3>& p ) const;

        /// For x y z per point. The result does not depend on `threads` (0: all).
        [[nodiscard]] std::vector<point_location> locate_all( std::span<const double> points,
                                                              unsigned threads = 0 ) const;

    private:
        friend result<point_locator> build_point_locator( const tet_mesh& mesh );

        explicit point_locator( std::shared_ptr<const spatial::tet_tree> tree );

        std::shared_ptr<const spatial::tet_tree> m_tree;
    };

    /// Tetrahedra that are not positively oriented are left out.
    /// Errors: invalid_input (a vertex id out of range), numerical_failure (a coordinate
    /// out of range), out_of_memory.
    [[nodiscard]] result<point_locator> build_point_locator( const tet_mesh& mesh );
} // namespace tetramesh
