#include <tetramesh/metric.hpp>

#include "tetramesh/geometry/tetrahedron_shape.hpp"
#include "tetramesh/geometry/point.hpp"
#include "tetramesh/editing/metric.hpp"
#include "tetramesh/support/mesh_keys.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

namespace tetramesh
{
    result<metric_tensor> metric_from_directions( const std::array<std::array<double, 3>, 3>& directions,
                                                  const std::array<double, 3>& sizes )
    {
        using editing::vec;
        for ( const double h : sizes )
            if ( !( h > 0 ) || !std::isfinite( h ) )
                return std::unexpected(
                    error{ error_code::invalid_input, "metric_from_directions: sizes must be finite and positive" } );
        std::array<vec, 3> e{};
        for ( std::size_t k = 0; k < 3; ++k )
        {
            vec d = directions[ k ];
            const double n0 = std::sqrt( editing::dot( d, d ) );
            for ( std::size_t j = 0; j < k; ++j )
                d = editing::sub( d, editing::scale( e[ j ], editing::dot( d, e[ j ] ) ) );
            const double n = std::sqrt( editing::dot( d, d ) );
            if ( !( n > 1e-12 * n0 ) || !std::isfinite( n ) )
                return std::unexpected( error{ error_code::invalid_input,
                                               "metric_from_directions: directions must be linearly independent" } );
            e[ k ] = editing::scale( d, 1.0 / n );
        }
        metric_tensor m{ 0, 0, 0, 0, 0, 0 };
        for ( std::size_t k = 0; k < 3; ++k )
        {
            const double w = 1.0 / ( sizes[ k ] * sizes[ k ] );
            const vec& d = e[ k ];
            m[ 0 ] += w * d[ 0 ] * d[ 0 ];
            m[ 1 ] += w * d[ 1 ] * d[ 1 ];
            m[ 2 ] += w * d[ 2 ] * d[ 2 ];
            m[ 3 ] += w * d[ 0 ] * d[ 1 ];
            m[ 4 ] += w * d[ 1 ] * d[ 2 ];
            m[ 5 ] += w * d[ 0 ] * d[ 2 ];
        }
        if ( !is_metric( m ) )
            return std::unexpected(
                error{ error_code::invalid_input, "metric_from_directions: sizes too far apart for doubles" } );
        return m;
    }

    metric_tensor isotropic_metric( double h ) noexcept
    {
        const double w = 1.0 / ( h * h );
        return { w, w, w, 0, 0, 0 };
    }

    bool is_metric( const metric_tensor& m ) noexcept
    {
        editing::metric_factor r{};
        return editing::cholesky( m, r );
    }

    double metric_length( const metric_tensor& m, const std::array<double, 3>& a,
                          const std::array<double, 3>& b ) noexcept
    {
        const double x = b[ 0 ] - a[ 0 ], y = b[ 1 ] - a[ 1 ], z = b[ 2 ] - a[ 2 ];
        const double q = m[ 0 ] * x * x + m[ 1 ] * y * y + m[ 2 ] * z * z +
                         2.0 * ( m[ 3 ] * x * y + m[ 4 ] * y * z + m[ 5 ] * x * z );
        return std::sqrt( std::max( q, 0.0 ) );
    }

    metric_report analyze_metric( const tet_mesh& mesh, const metric_field& field, double min_length,
                                  double max_length )
    {
        using editing::vec;
        metric_report r;
        if ( !field.function ) return r;
        const editing::metric_ref metric( field );
        const std::size_t nt = mesh.tetrahedra.size() / 4;
        const auto point = [ & ]( index_t v )
        {
            return geometry::point_at( mesh.coordinates, v );
        };
        // Sorted: the order of the sums must not depend on a hash order.
        std::vector<std::uint64_t> edges;
        edges.reserve( nt * 6 );
        double sum_length = 0, sum_q = 0, sum_ratio = 0;
        r.min_length = std::numeric_limits<double>::infinity();
        r.min_dihedral_deg = 180;
        for ( std::size_t t = 0; t < nt; ++t )
        {
            const index_t* tv = &mesh.tetrahedra[ 4 * t ];
            for ( std::size_t i = 0; i < 4; ++i )
                for ( std::size_t j = i + 1; j < 4; ++j ) edges.push_back( support::edge_key( tv[ i ], tv[ j ] ) );
            std::array<vec, 4> c{ point( tv[ 0 ] ), point( tv[ 1 ] ), point( tv[ 2 ] ), point( tv[ 3 ] ) };
            if ( !metric.map( c ) )
            {
                ++r.invalid_metrics;
                continue;
            }
            ++r.tetrahedra;
            const double dihedral = geometry::min_dihedral_of( c[ 0 ], c[ 1 ], c[ 2 ], c[ 3 ] );
            const double ratio = geometry::size_shape_of( c[ 0 ], c[ 1 ], c[ 2 ], c[ 3 ] ).radius_edge_ratio;
            r.min_dihedral_deg = std::min( r.min_dihedral_deg, dihedral );
            r.max_radius_edge_ratio = std::max( r.max_radius_edge_ratio, ratio );
            sum_ratio += ratio;
            if ( dihedral < 10 ) ++r.below_10_deg;
        }
        std::sort( edges.begin(), edges.end() );
        edges.erase( std::unique( edges.begin(), edges.end() ), edges.end() );
        for ( const std::uint64_t key : edges )
        {
            const auto [ a, b ] = support::edge_vertices( key );
            const double l = metric.length( point( a ), point( b ) );
            if ( !std::isfinite( l ) )
            {
                ++r.invalid_metrics;
                continue;
            }
            ++r.edges;
            if ( l < min_length ) ++r.short_edges;
            if ( l > max_length ) ++r.long_edges;
            r.min_length = std::min( r.min_length, l );
            r.max_length = std::max( r.max_length, l );
            sum_length += l;
            sum_q += l < 1 ? l - 1 : 1 / l - 1;
        }
        if ( r.edges == 0 ) r.min_length = 0;
        if ( r.tetrahedra == 0 ) r.min_dihedral_deg = 0;
        if ( r.edges > 0 )
        {
            r.mean_length = sum_length / static_cast<double>( r.edges );
            r.efficiency = std::exp( sum_q / static_cast<double>( r.edges ) );
        }
        if ( r.tetrahedra > 0 ) r.mean_radius_edge_ratio = sum_ratio / static_cast<double>( r.tetrahedra );
        return r;
    }
} // namespace tetramesh
