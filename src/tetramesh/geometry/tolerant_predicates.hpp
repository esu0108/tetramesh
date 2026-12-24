#pragma once
// For a point_store with common planes: signs that count as 0 or follow from the planes.
// An error of a point changes a determinant by at most its gradient times the error.

#include "tetramesh/geometry/point_store.hpp"

#include <optional>

namespace tetramesh::geometry
{
    /// Whether the four points lie in one of the common planes.
    [[nodiscard]] bool share_plane( const point_store& s, index_t a, index_t b, index_t c, index_t d );
} // namespace tetramesh::geometry

namespace tetramesh::geometry::detail
{
    /// In one common plane, or in one within the tolerance.
    [[nodiscard]] bool nearly_coplanar( const point_store& s, index_t a, index_t b, index_t c, index_t d );
    /// For a, b, c, p in one plane. u, v: the axes of the projection.
    [[nodiscard]] bool nearly_cocircular( const point_store& s, index_t a, index_t b, index_t c, index_t p,
                                          std::size_t u, std::size_t v );
    /// The axis to drop for the largest projected area.
    [[nodiscard]] int widest_projection( const point_store& s, index_t a, index_t b, index_t c );
    /// The sign of insphere(), if the planes or the tolerance decide it.
    [[nodiscard]] std::optional<sign> insphere_by_planes( const point_store& s, index_t a, index_t b, index_t c,
                                                          index_t d, index_t e );
} // namespace tetramesh::geometry::detail
