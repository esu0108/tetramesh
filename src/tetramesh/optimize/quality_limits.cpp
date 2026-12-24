#include "tetramesh/optimize/quality_limits.hpp"

#include "tetramesh/geometry/predicates.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <span>

namespace tetramesh::optimize
{
    namespace
    {
        // Tetrahedra with a dihedral angle below 10 degrees are flat.
        constexpr double flat_quality = 0.17364817766693033;
        // The radius-edge ratio that a flat one may cost, relative to the limit.
        constexpr double max_ratio_for_flat = 2;

        struct dihedral_sine
        {
            double smallest = -1;
            bool certain = false; ///< the volume is positive in exact arithmetic too
        };

        // sin = 6 V |e| / ( |n_k| |n_l| ), with the normals of the two faces at the edge
        // e. -1 if the volume is not positive.
        dihedral_sine min_dihedral_sine( const std::array<vec, 4>& p )
        {
            const vec e01 = sub( p[ 1 ], p[ 0 ] ), e02 = sub( p[ 2 ], p[ 0 ] ), e03 = sub( p[ 3 ], p[ 0 ] );
            const vec n1 = cross( e02, e03 );
            const double volume6 = dot( e01, n1 );
            if ( !( volume6 > 0 ) ) return {};
            const vec e12 = sub( p[ 2 ], p[ 1 ] ), e13 = sub( p[ 3 ], p[ 1 ] ), e23 = sub( p[ 3 ], p[ 2 ] );
            const vec n0 = cross( e12, e13 ), n2 = cross( e01, e03 ), n3 = cross( e01, e02 );
            // Of the face opposite vertex k.
            std::array<double, 4> normal{ dot( n0, n0 ), dot( n1, n1 ), dot( n2, n2 ), dot( n3, n3 ) };
            for ( double& x : normal ) x = std::sqrt( x );
            // Of the edges 01, 02, 03, 12, 13, 23.
            std::array<double, 6> edge{ dot( e01, e01 ), dot( e02, e02 ), dot( e03, e03 ),
                                        dot( e12, e12 ), dot( e13, e13 ), dot( e23, e23 ) };
            for ( double& x : edge ) x = std::sqrt( x );
            const std::array<double, 6> normals{ normal[ 2 ] * normal[ 3 ], normal[ 1 ] * normal[ 3 ],
                                                 normal[ 1 ] * normal[ 2 ], normal[ 0 ] * normal[ 3 ],
                                                 normal[ 0 ] * normal[ 2 ], normal[ 0 ] * normal[ 1 ] };
            std::array<double, 6> sine{};
            for ( std::size_t e = 0; e < 6; ++e ) sine[ e ] = volume6 * edge[ e ] / normals[ e ];
            double smallest = 1.0;
            for ( std::size_t e = 0; e < 6; ++e )
            {
                if ( !( normals[ e ] > 0 ) ) return {};
                smallest = std::min( smallest, sine[ e ] );
            }
            // The rounding error of the volume is below 2e-15 times this product.
            return { smallest, volume6 > 1e-14 * ( edge[ 0 ] * edge[ 1 ] * edge[ 2 ] ) };
        }
    } // namespace

    double quality_measure::quality( const std::array<vec, 4>& corners, double cutoff ) const
    {
        const dihedral_sine sine =
            min_dihedral_sine( m_target.is_metric() ? m_target.shape_space( corners ) : corners );
        if ( sine.smallest <= cutoff ) return sine.smallest;
        if ( sine.certain && !m_target.is_metric() ) return sine.smallest;
        // Exact, with the rounded coordinates.
        if ( geometry::orient3d( corners[ 0 ], corners[ 1 ], corners[ 2 ], corners[ 3 ] ) != geometry::sign::positive )
            return -1;
        return sine.smallest;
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

    bool quality_measure::all_better( std::span<const tetrahedron_vertices> tets, double limit ) const
    {
        return std::all_of( tets.begin(), tets.end(),
                            [ & ]( const tetrahedron_vertices& v )
                            {
                                return quality( v, limit ) > limit;
                            } );
    }

    limit_excess quality_measure::excess( const std::array<vec, 4>& corners, std::int32_t region ) const
    {
        if ( !has_limits() ) return {};
        const auto m = m_target.measure( corners, region );
        return { m_max_ratio > 0 ? m.shape.radius_edge_ratio / m_max_ratio : 0.0, m.size };
    }

    limit_budget quality_measure::allowed_for( std::span<const index_t> tets ) const
    {
        limit_budget b;
        if ( !has_limits() ) return b;
        for ( const index_t t : tets ) b.add( excess( m_mesh.corners( m_mesh.tr.tet( t ).v ), m_mesh.region[ t ] ) );
        if ( worst_quality( tets ) < flat_quality )
        {
            b.max_ratio = std::max( b.max_ratio, max_ratio_for_flat );
            b.over_ratio = std::numeric_limits<std::size_t>::max();
        }
        return b;
    }

    bool quality_measure::keeps_limits( std::span<const index_t> old, std::span<const tetrahedron_vertices> tets ) const
    {
        if ( !has_limits() ) return true;
        limit_budget after;
        for ( const tetrahedron_vertices& v : tets )
            after.add( excess( m_mesh.corners( v ), m_mesh.region[ old.front() ] ) );
        return after.within( allowed_for( old ) );
    }
} // namespace tetramesh::optimize
