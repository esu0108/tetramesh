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

    feature_field::feature_field( const geometry::point_store& store, std::span<const index_t> triangles )
        : m_store( &store ), m_triangles( triangles )
    {
        std::vector<geometry::bounding_box> boxes( triangles.size() / 3 );
        for ( std::size_t i = 0; i < 3 * boxes.size(); ++i ) boxes[ i / 3 ].include( point( triangles[ i ] ) );
        std::vector<index_t> all( boxes.size() );
        std::iota( all.begin(), all.end(), index_t{ 0 } );
        m_tree = spatial::box_tree( std::move( all ), boxes );
    }

    double feature_field::distance2( const vec& p, index_t triangle ) const
    {
        const auto t = m_triangles.subspan( 3 * std::size_t{ triangle }, 3 );
        return geometry::triangle_distance2( p, point( t[ 0 ] ), point( t[ 1 ] ), point( t[ 2 ] ) );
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

    double feature_field::at( const vec& p, double limit ) const
    {
        const index_t first = m_tree
                                  .nearest( p, limit * limit,
                                            [ & ]( index_t t )
                                            {
                                                return distance2( p, t );
                                            } )
                                  .item;
        if ( first == invalid_index ) return infinity;
        const auto near = m_triangles.subspan( 3 * std::size_t{ first }, 3 );
        const auto second = m_tree.nearest(
            p, limit * limit,
            [ & ]( index_t t )
            {
                const auto tri = m_triangles.subspan( 3 * std::size_t{ t }, 3 );
                if ( std::find_first_of( tri.begin(), tri.end(), near.begin(), near.end() ) != tri.end() )
                    return infinity;
                return distance2( p, t );
            } );
        return second.item == invalid_index ? infinity : std::sqrt( second.distance2 );
    }
} // namespace tetramesh::refine
