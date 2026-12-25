#include "tetramesh/refine/feature_size.hpp"

#include "tetramesh/geometry/bounding_box.hpp"
#include "tetramesh/geometry/distance.hpp"
#include "tetramesh/support/parallel.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numeric>
#include <span>
#include <utility>
#include <vector>

namespace tetramesh::refine
{
    namespace
    {
        constexpr double infinity = std::numeric_limits<double>::infinity();
    } // namespace

    feature_field::feature_field( const geometry::point_store& store, std::span<const index_t> triangles,
                                  unsigned threads )
        : m_store( &store ), m_triangles( triangles )
    {
        std::vector<geometry::bounding_box> boxes( triangles.size() / 3 );
        for ( std::size_t i = 0; i < 3 * boxes.size(); ++i ) boxes[ i / 3 ].include( point( triangles[ i ] ) );
        std::vector<index_t> all( boxes.size() );
        std::iota( all.begin(), all.end(), index_t{ 0 } );
        m_tree = spatial::box_tree( std::move( all ), boxes, threads );
    }

    double feature_field::distance2( const vec& p, index_t triangle ) const
    {
        const auto t = m_triangles.subspan( 3 * std::size_t{ triangle }, 3 );
        return geometry::triangle_distance2( p, point( t[ 0 ] ), point( t[ 1 ] ), point( t[ 2 ] ) );
    }

    bool feature_field::counts( const vec& p, const meshed_directions& directions, index_t triangle ) const
    {
        const auto t = m_triangles.subspan( 3 * std::size_t{ triangle }, 3 );
        const vec &a = point( t[ 0 ] ), &b = point( t[ 1 ] ), &c = point( t[ 2 ] );
        const vec toward = sub( geometry::nearest_in_triangle( p, a, b, c ), p );
        // If p is on the triangle, the direction is only a rounding error of the coordinates.
        constexpr double coordinate_rounding = 1e-12;
        const bool touches = length( toward ) <= coordinate_rounding * ( length( p ) + length( a ) );
        return touches || directions.contain( toward );
    }

    bool feature_field::share_vertex( index_t s, index_t t ) const
    {
        const auto a = m_triangles.subspan( 3 * std::size_t{ s }, 3 ),
                   b = m_triangles.subspan( 3 * std::size_t{ t }, 3 );
        return std::find_first_of( a.begin(), a.end(), b.begin(), b.end() ) != a.end();
    }

    std::vector<double> feature_field::at_input_vertices( directions_at directions, unsigned threads ) const
    {
        const std::size_t n = m_store->input_count();
        std::vector<double> out( n, infinity );
        std::vector<char> used( n, 0 );
        for ( const index_t v : m_triangles )
            if ( v < n ) used[ v ] = 1;
        support::parallel_for( n, 256, threads,
                               [ & ]( std::size_t begin, std::size_t end )
                               {
                                   for ( auto v = static_cast<index_t>( begin ); v < end; ++v )
                                   {
                                       if ( !used[ v ] ) continue;
                                       const vec p = point( v );
                                       const meshed_directions meshed = directions( v );
                                       const auto accept = [ & ]( index_t t )
                                       {
                                           // The edge opposite v also belongs to another triangle.
                                           const auto tri = m_triangles.subspan( 3 * std::size_t{ t }, 3 );
                                           return std::ranges::find( tri, v ) == tri.end() && counts( p, meshed, t );
                                       };
                                       out[ v ] = std::sqrt( nearest( p, infinity, accept ).distance2 );
                                   }
                               } );
        return out;
    }

    index_t feature_field::nearest_triangle( const vec& p, support::function_ref<bool( index_t )> accept ) const
    {
        return nearest( p, infinity, accept ).item;
    }

    spatial::box_tree::nearest_item feature_field::nearest( const vec& p, double limit2,
                                                            support::function_ref<bool( index_t )> accept ) const
    {
        return m_tree.nearest(
            p, limit2,
            [ & ]( index_t t )
            {
                return distance2( p, t );
            },
            accept );
    }

    double feature_field::pair_with_nearest( const query& q ) const
    {
        const auto first = nearest( q.p, q.limit2,
                                    [ & ]( index_t t )
                                    {
                                        return counts( q.p, q.directions, t );
                                    } );
        if ( first.item == invalid_index ) return infinity;
        const auto second = nearest( q.p, q.limit2,
                                     [ & ]( index_t t )
                                     {
                                         return !share_vertex( first.item, t ) && counts( q.p, q.directions, t );
                                     } );
        return second.item == invalid_index ? infinity : second.distance2;
    }

    std::vector<index_t> feature_field::counted_triangles( const query& q ) const
    {
        std::vector<std::pair<double, index_t>> found;
        m_tree.traverse(
            [ & ]( const geometry::bounding_box& box )
            {
                return geometry::box_distance2( q.p, box ) < q.limit2;
            },
            [ & ]( index_t t )
            {
                const double d = distance2( q.p, t );
                if ( d < q.limit2 && counts( q.p, q.directions, t ) ) found.push_back( { d, t } );
                return true;
            } );
        std::sort( found.begin(), found.end() );
        std::vector<index_t> triangles;
        for ( const auto& [ d, t ] : found ) triangles.push_back( t );
        return triangles;
    }

    double feature_field::at( const vec& p, double limit, const meshed_directions& directions ) const
    {
        query q{ p, limit * limit, directions };
        const double bound = pair_with_nearest( q );
        // Another pair can be closer: a point on an edge has two nearest triangles, and a
        // third one may touch only one of them.
        q.limit2 = std::min( bound, q.limit2 );
        const std::vector<index_t> candidates = counted_triangles( q );
        for ( auto b = candidates.begin(); b != candidates.end(); ++b )
            for ( auto a = candidates.begin(); a != b; ++a )
                if ( !share_vertex( *a, *b ) ) return std::sqrt( distance2( p, *b ) );
        return std::sqrt( bound );
    }
} // namespace tetramesh::refine
