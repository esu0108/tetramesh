#pragma once
// How far a small part of a surface moves when it gets other triangles with the same outline.
// Rounded arithmetic.

#include "tetramesh/geometry/point.hpp"

#include <cstddef>
#include <optional>
#include <span>

namespace tetramesh::surface
{
    struct displacement
    {
        double distance;          ///< of any point of one patch along the normal, at most
        geometry::point3d normal; ///< the mean one of the old triangles, of unit length
    };

    /// When edge ab of the triangles ( a, b, c ) and ( b, a, d ) is exchanged with cd. Nothing
    /// if the triangles overlap in the projection along the normal, before or after.
    [[nodiscard]] std::optional<displacement> exchange_displacement( const geometry::point3d& a,
                                                                     const geometry::point3d& b,
                                                                     const geometry::point3d& c,
                                                                     const geometry::point3d& d );

    /// When the triangles ( center, ring[ i ], ring[ i + 1 ] ) become ( ring[ 0 ], ring[ i ],
    /// ring[ i + 1 ] ). The ring is closed. Nothing as above.
    [[nodiscard]] std::optional<displacement> removal_displacement( const geometry::point3d& center,
                                                                    std::span<const geometry::point3d> ring );
} // namespace tetramesh::surface
