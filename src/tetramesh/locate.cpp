#include <tetramesh/locate.hpp>

#include "tetramesh/geometry/predicates.hpp"
#include "tetramesh/geometry/vec3.hpp"
#include "tetramesh/spatial/tet_tree.hpp"
#include "tetramesh/support/guard.hpp"
#include "tetramesh/support/parallel.hpp"

#include <cmath>
#include <memory>
#include <utility>

namespace tetramesh
{
    using geometry::point3d;

    namespace
    {
        double determinant( const point3d& a, const point3d& b, const point3d& c )
        {
            return geometry::dot( a, geometry::cross( b, c ) );
        }

        // For p in the tetrahedron.
        std::array<double, 4> barycentric( const point3d& p, const std::array<point3d, 4>& corners,
                                           const geometry::simplex_location& location )
        {
            std::array<point3d, 4> d{};
            for ( std::size_t i = 0; i < 4; ++i ) d[ i ] = geometry::sub( corners[ i ], p );
            std::array<double, 4> w{ determinant( d[ 1 ], d[ 2 ], d[ 3 ] ), -determinant( d[ 0 ], d[ 2 ], d[ 3 ] ),
                                     determinant( d[ 0 ], d[ 1 ], d[ 3 ] ), -determinant( d[ 0 ], d[ 1 ], d[ 2 ] ) };
            const auto on_support = [ & ]( std::size_t i )
            {
                return ( ( location.support >> i ) & 1u ) != 0;
            };
            double sum = 0;
            for ( std::size_t i = 0; i < 4; ++i )
            {
                if ( !on_support( i ) || w[ i ] < 0 ) w[ i ] = 0;
                sum += w[ i ];
            }
            if ( !( sum > 0 ) ) // nearly flat: rounded away
                for ( std::size_t i = 0; i < 4; ++i ) sum += w[ i ] = on_support( i ) ? 1.0 : 0.0;
            for ( double& x : w ) x /= sum;
            return w;
        }
    } // namespace

    point_locator::point_locator( std::shared_ptr<const spatial::tet_tree> tree ) : m_tree( std::move( tree ) ) {}

    point_location point_locator::locate( const std::array<double, 3>& p ) const
    {
        const auto hit = m_tree->find( p );
        if ( hit.tetrahedron == invalid_index ) return {};
        return { hit.tetrahedron, barycentric( p, m_tree->corners( hit.tetrahedron ), hit.location ) };
    }

    std::vector<point_location> point_locator::locate_all( std::span<const double> points, unsigned threads ) const
    {
        std::vector<point_location> out( points.size() / 3 );
        support::parallel_for( out.size(), 1024, threads,
                               [ & ]( std::size_t b, std::size_t e )
                               {
                                   for ( std::size_t i = b; i < e; ++i )
                                       out[ i ] =
                                           locate( { points[ 3 * i ], points[ 3 * i + 1 ], points[ 3 * i + 2 ] } );
                               } );
        return out;
    }

    result<point_locator> build_point_locator( const tet_mesh& mesh )
    {
        return support::guard(
            "build_point_locator",
            [ & ]() -> result<point_locator>
            {
                const std::size_t nv = mesh.coordinates.size() / 3;
                for ( const index_t v : mesh.tetrahedra )
                    if ( v >= nv )
                        return std::unexpected( error{ error_code::invalid_input,
                                                       "build_point_locator: tetrahedron vertex out of range" } );
                for ( const double c : mesh.coordinates )
                    if ( !( std::fabs( c ) <= geometry::max_abs_coordinate ) )
                        return std::unexpected(
                            error{ error_code::numerical_failure, "build_point_locator: coordinate out of range" } );
                return point_locator( std::make_shared<const spatial::tet_tree>( mesh.coordinates, mesh.tetrahedra ) );
            } );
    }
} // namespace tetramesh
