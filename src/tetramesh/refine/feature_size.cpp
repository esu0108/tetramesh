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

    bool feature_field::share_vertex( index_t s, index_t t ) const
    {
        const auto a = m_triangles.subspan( 3 * std::size_t{ s }, 3 ),
                   b = m_triangles.subspan( 3 * std::size_t{ t }, 3 );
        return std::find_first_of( a.begin(), a.end(), b.begin(), b.end() ) != a.end();
    }

    std::vector<double> feature_field::at_input_vertices( unsigned threads ) const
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
                                       const auto found =
                                           m_tree.nearest( p, infinity,
                                                           [ & ]( index_t t )
                                                           {
                                                               // The edge opposite v also belongs to
                                                               // another triangle.
                                                               const auto tri =
                                                                   m_triangles.subspan( 3 * std::size_t{ t }, 3 );
                                                               if ( tri[ 0 ] == v || tri[ 1 ] == v || tri[ 2 ] == v )
                                                                   return infinity;
                                                               return distance2( p, t );
                                                           } );
                                       out[ v ] = std::sqrt( found.distance2 );
                                   }
                               } );
        return out;
    }

    index_t feature_field::nearest_triangle( const vec& p, support::function_ref<bool( index_t )> accept ) const
    {
        return m_tree
            .nearest( p, infinity,
                      [ & ]( index_t t )
                      {
                          return accept( t ) ? distance2( p, t ) : infinity;
                      } )
            .item;
    }

    double feature_field::pair_with_nearest( const vec& p, double limit ) const
    {
        const index_t first = m_tree
                                  .nearest( p, limit * limit,
                                            [ & ]( index_t t )
                                            {
                                                return distance2( p, t );
                                            } )
                                  .item;
        if ( first == invalid_index ) return infinity;
        const auto second = m_tree.nearest( p, limit * limit,
                                            [ & ]( index_t t )
                                            {
                                                return share_vertex( first, t ) ? infinity : distance2( p, t );
                                            } );
        return second.item == invalid_index ? infinity : second.distance2;
    }

    std::vector<index_t> feature_field::triangles_within( const vec& p, double limit2 ) const
    {
        std::vector<std::pair<double, index_t>> found;
        m_tree.traverse(
            [ & ]( const geometry::bounding_box& box )
            {
                return geometry::box_distance2( p, box ) < limit2;
            },
            [ & ]( index_t t )
            {
                if ( const double d = distance2( p, t ); d < limit2 ) found.push_back( { d, t } );
                return true;
            } );
        std::sort( found.begin(), found.end() );
        std::vector<index_t> triangles;
        for ( const auto& [ d, t ] : found ) triangles.push_back( t );
        return triangles;
    }

    double feature_field::at( const vec& p, double limit ) const
    {
        const double bound = pair_with_nearest( p, limit );
        // Another pair can be closer: a point on an edge has two nearest triangles, and a
        // third one may touch only one of them.
        const std::vector<index_t> candidates = triangles_within( p, std::min( bound, limit * limit ) );
        for ( auto b = candidates.begin(); b != candidates.end(); ++b )
            for ( auto a = candidates.begin(); a != b; ++a )
                if ( !share_vertex( *a, *b ) ) return std::sqrt( distance2( p, *b ) );
        return std::sqrt( bound );
    }
} // namespace tetramesh::refine
