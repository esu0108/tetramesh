#include "tetramesh/refine/quality_limits.hpp"

#include "tetramesh/geometry/predicates.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <limits>
#include <span>

namespace tetramesh::refine
{
    namespace
    {
        // sin = 6 V |e| / ( |n_k| |n_l| ), with the normals of the two faces at the edge
        // e. -1 if the volume is not positive.
        double min_dihedral_sine( const std::array<vec, 4>& p )
        {
            const double volume6 = dot( sub( p[ 1 ], p[ 0 ] ), cross( sub( p[ 2 ], p[ 0 ] ), sub( p[ 3 ], p[ 0 ] ) ) );
            if ( !( volume6 > 0 ) ) return -1;
            // Of the face opposite vertex k.
            constexpr std::array<std::array<std::size_t, 3>, 4> faces{
                { { 1, 2, 3 }, { 0, 2, 3 }, { 0, 1, 3 }, { 0, 1, 2 } } };
            std::array<double, 4> normal{};
            for ( std::size_t k = 0; k < 4; ++k )
            {
                const auto [ a, b, c ] = faces[ k ];
                normal[ k ] = length( cross( sub( p[ b ], p[ a ] ), sub( p[ c ], p[ a ] ) ) );
            }
            // The edge ij and the vertices k, l opposite its two faces.
            constexpr std::array<std::array<std::size_t, 4>, 6> edges{
                { { 0, 1, 2, 3 }, { 0, 2, 1, 3 }, { 0, 3, 1, 2 }, { 1, 2, 0, 3 }, { 1, 3, 0, 2 }, { 2, 3, 0, 1 } } };
            double smallest = std::numeric_limits<double>::infinity();
            for ( const auto& [ i, j, k, l ] : edges )
            {
                const double normals = normal[ k ] * normal[ l ];
                if ( !( normals > 0 ) ) return -1;
                smallest = std::min( smallest, volume6 * length( sub( p[ j ], p[ i ] ) ) / normals );
            }
            return std::min( smallest, 1.0 );
        }
    } // namespace

    double quality_measure::quality( const std::array<vec, 4>& corners ) const
    {
        // Exact, with the rounded coordinates.
        if ( geometry::orient3d( corners[ 0 ], corners[ 1 ], corners[ 2 ], corners[ 3 ] ) != geometry::sign::positive )
            return -1;
        return min_dihedral_sine( m_target.is_metric() ? m_target.shape_space( corners ) : corners );
    }

    double quality_measure::worst_quality( std::span<const tetrahedron_vertices> tets ) const
    {
        double worst = std::numeric_limits<double>::infinity();
        for ( const tetrahedron_vertices& v : tets ) worst = std::min( worst, quality( v ) );
        return worst;
    }

    double quality_measure::worst_quality( std::span<const index_t> tets ) const
    {
        double worst = std::numeric_limits<double>::infinity();
        for ( const index_t t : tets ) worst = std::min( worst, quality( m_mesh.tr.tet( t ).v ) );
        return worst;
    }

    limit_excess quality_measure::excess( const std::array<vec, 4>& corners, std::int32_t region ) const
    {
        if ( !has_limits() ) return {};
        const auto m = m_target.measure( corners, region );
        return { m_max_ratio > 0 ? m.shape.radius_edge_ratio / m_max_ratio : 0.0, m.size };
    }

    limit_budget quality_measure::budget_of( std::span<const index_t> tets ) const
    {
        limit_budget b;
        if ( !has_limits() ) return b;
        for ( const index_t t : tets ) b.add( excess( m_mesh.corners( m_mesh.tr.tet( t ).v ), m_mesh.region[ t ] ) );
        return b;
    }

    bool quality_measure::keeps_limits( std::span<const index_t> old, std::span<const tetrahedron_vertices> tets ) const
    {
        if ( !has_limits() ) return true;
        limit_budget after;
        for ( const tetrahedron_vertices& v : tets )
            after.add( excess( m_mesh.corners( v ), m_mesh.region[ old.front() ] ) );
        return after.within( budget_of( old ) );
    }
} // namespace tetramesh::refine
