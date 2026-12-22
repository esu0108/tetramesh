#pragma once
// Simulation of Simplicity (Edelsbrunner & Muecke 1990, doi:10.1145/77635.77639; Devillers
// & Teillaud 2011, doi:10.1016/j.comgeo.2010.09.010): the lifted coordinate |p|^2 is
// perturbed by eps^rank( p ), where a larger vertex id dominates. In-sphere decisions are
// then never zero, and the triangulation does not depend on the order of insertion.

#include "tetramesh/geometry/point_store.hpp"

namespace tetramesh::delaunay
{
    using geometry::point_store;
    using geometry::sign;

    /// Zero only if a, b, c, d are coplanar. The ids must be distinct.
    [[nodiscard]] sign insphere_sos( const point_store& s, index_t a, index_t b, index_t c, index_t d, index_t e );

    /// Never zero for non-collinear a, b, c.
    [[nodiscard]] sign incircle_coplanar_sos( const point_store& s, index_t a, index_t b, index_t c, index_t p );
} // namespace tetramesh::delaunay
