#pragma once

#include "tetramesh/support/mesh_keys.hpp"
#include "tetramesh/surface/editable_surface.hpp"
#include "tetramesh/surface/kept_edges.hpp"
#include "tetramesh/surface/patch_displacement.hpp"

#include <tetramesh/index.hpp>
#include <tetramesh/surface_mesh.hpp>

#include <cstddef>
#include <optional>
#include <vector>

namespace tetramesh::surface
{
    struct removal_limits
    {
        double tolerance;
        double min_angle_deg;
        double sharp_angle_deg;
    };

    /// Improves the triangles of a surface with a small angle by exchanging edges and by
    /// removing vertices. A vertex is removed by moving it onto a neighbor. The points of the
    /// surface move by at most the tolerance in all steps together.
    class thin_triangle_remover
    {
    public:
        /// The surface must be valid with validation_options::plc.
        thin_triangle_remover( const surface_mesh_view& input, const removal_limits& limits );

        void run();

        [[nodiscard]] const editable_surface& surface() const noexcept { return m_surface; }
        [[nodiscard]] bool is_thin( index_t t ) const;
        /// A bound for the distance that the points of the surface have moved.
        [[nodiscard]] double deviation() const;

    private:
        // The quality of a triangle is the cotangent of its smallest angle: smaller is better.

        struct triangle_state
        {
            double deviation; ///< how far its points have moved, at most
            double worst;     ///< the largest cotangent that a triangle in its place may get
        };
        /// Replaces the triangles `old` by `now`.
        struct step
        {
            std::vector<index_t> old;
            std::vector<support::triple> now;
            double cotangent;     ///< the largest one of the new triangles
            triangle_state state; ///< of the new triangles
        };

        [[nodiscard]] bool improve( index_t t );
        /// Exchanges the edge of t opposite its corner i.
        [[nodiscard]] std::optional<step> exchange( index_t t, std::size_t i ) const;
        /// Moves vertex v onto its neighbor `target`.
        [[nodiscard]] std::optional<step> remove( index_t v, index_t target ) const;
        /// Nothing if the surface would move too far or get a fold, or if a triangle would become
        /// too thin.
        [[nodiscard]] std::optional<step> make_step( std::vector<index_t> old, std::vector<support::triple> now,
                                                     const displacement& moved ) const;
        [[nodiscard]] double cotangent( const support::triple& t ) const;
        [[nodiscard]] double largest_cotangent( const std::vector<index_t>& triangles ) const;

        double m_tolerance;
        double m_thin;         ///< the largest cotangent that is good enough
        double m_sharp_cosine; ///< of the angle between the normals
        editable_surface m_surface;
        kept_edges m_kept;
        std::vector<triangle_state> m_states;
    };
} // namespace tetramesh::surface
