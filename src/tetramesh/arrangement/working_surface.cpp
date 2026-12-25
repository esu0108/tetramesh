#include "tetramesh/arrangement/working_surface.hpp"

#include "tetramesh/geometry/vec3.hpp"

#include <algorithm>
#include <numeric>
#include <stdexcept>
#include <tuple>
#include <unordered_set>
#include <utility>

namespace tetramesh::arrangement
{
    void working_surface::add_triangle( const triple& t, std::int32_t surface_id )
    {
        if ( triangles.size() >= invalid_index ) throw std::length_error( "working_surface: too many triangles" );
        triangles.push_back( t );
        if ( !surface_ids.empty() ) surface_ids.push_back( surface_id );
        sources.push_back( invalid_index );
        bodies.push_back( invalid_index );
        if ( !sides.empty() ) sides.push_back( invalid_index );
    }

    void working_surface::add_part( std::size_t t, const triple& corners )
    {
        add_triangle( corners, surface_ids.empty() ? 0 : surface_ids[ t ] );
        sources.back() = sources[ t ];
        bodies.back() = bodies[ t ];
        if ( !sides.empty() ) sides.back() = sides[ t ];
    }

    namespace
    {
        template <class T>
        void take( std::vector<T>& values, const std::vector<std::size_t>& order )
        {
            if ( values.empty() ) return;
            std::vector<T> taken;
            taken.reserve( order.size() );
            for ( const std::size_t t : order ) taken.push_back( values[ t ] );
            values = std::move( taken );
        }

        // Keeps these triangles, in this order.
        void take_triangles( working_surface& s, const std::vector<std::size_t>& order )
        {
            take( s.triangles, order );
            take( s.surface_ids, order );
            take( s.sources, order );
            take( s.bodies, order );
            take( s.sides, order );
        }
    } // namespace

    std::size_t working_surface::remove_triangles( const std::vector<char>& removed )
    {
        std::vector<std::size_t> kept;
        for ( std::size_t t = 0; t < triangles.size(); ++t )
            if ( !removed[ t ] ) kept.push_back( t );
        const std::size_t count = triangles.size() - kept.size();
        if ( count > 0 ) take_triangles( *this, kept );
        return count;
    }

    void working_surface::append( const working_surface& other )
    {
        index_t first = 0;
        for ( const index_t b : bodies ) first = std::max( first, b + 1 );
        if ( !surface_ids.empty() || !other.surface_ids.empty() )
        {
            surface_ids.resize( triangles.size(), 0 );
            surface_ids.insert( surface_ids.end(), other.surface_ids.begin(), other.surface_ids.end() );
            surface_ids.resize( triangles.size() + other.triangles.size(), 0 );
        }
        triangles.insert( triangles.end(), other.triangles.begin(), other.triangles.end() );
        sources.insert( sources.end(), other.sources.begin(), other.sources.end() );
        for ( const index_t b : other.bodies ) bodies.push_back( first + b );
    }

    void working_surface::sort_by_source()
    {
        std::vector<std::size_t> order( triangles.size() );
        std::iota( order.begin(), order.end(), std::size_t{ 0 } );
        std::stable_sort( order.begin(), order.end(),
                          [ this ]( std::size_t a, std::size_t b )
                          {
                              return sources[ a ] < sources[ b ];
                          } );
        take_triangles( *this, order );
    }

    void working_surface::rename_vertices( const std::vector<index_t>& new_id )
    {
        for ( triple& t : triangles )
            for ( index_t& v : t ) v = new_id[ v ];
        std::vector<std::array<index_t, 2>> kept;
        std::unordered_set<std::uint64_t> seen;
        for ( const auto& [ a, b ] : segments )
        {
            const index_t u = new_id[ a ], v = new_id[ b ];
            if ( u != v && seen.insert( support::edge_key( u, v ) ).second ) kept.push_back( { u, v } );
        }
        segments = std::move( kept );
    }

    std::vector<index_t> working_surface::used_vertices() const
    {
        std::vector<index_t> out;
        for ( const triple& t : triangles ) out.insert( out.end(), t.begin(), t.end() );
        std::sort( out.begin(), out.end() );
        out.erase( std::unique( out.begin(), out.end() ), out.end() );
        return out;
    }

    geometry::bounding_box working_surface::box_of( const triple& t ) const
    {
        geometry::bounding_box box;
        for ( const index_t v : t ) box.include( points[ v ] );
        return box;
    }

    double working_surface::extent() const
    {
        geometry::bounding_box box;
        for ( const triple& t : triangles ) box.include( box_of( t ) );
        return triangles.empty() ? 0 : box.extent();
    }

    geometry::point3d working_surface::normal( const triple& t ) const
    {
        return geometry::triangle_normal( points[ t[ 0 ] ], points[ t[ 1 ] ], points[ t[ 2 ] ] );
    }

    edge_table::edge_table( const std::vector<triple>& triangles )
    {
        m_uses.reserve( 3 * triangles.size() );
        for ( std::size_t t = 0; t < triangles.size(); ++t )
            for ( std::uint32_t i = 0; i < 3; ++i )
            {
                const auto [ a, b ] = edge_of( triangles[ t ], i );
                m_uses.push_back( { support::edge_key( a, b ), static_cast<index_t>( t ), i } );
            }
        std::sort( m_uses.begin(), m_uses.end(),
                   []( const use& x, const use& y )
                   {
                       return std::tie( x.key, x.triangle, x.edge ) < std::tie( y.key, y.triangle, y.edge );
                   } );
    }

    std::span<const edge_table::use> edge_table::at( std::uint64_t key ) const
    {
        const auto [ first, last ] = std::ranges::equal_range( m_uses, key, {}, &use::key );
        return { first, last };
    }

    support::union_find connected_pieces( const working_surface& s )
    {
        support::union_find pieces( s.points.size() );
        for ( const triple& t : s.triangles )
        {
            pieces.unite( t[ 0 ], t[ 1 ] );
            pieces.unite( t[ 1 ], t[ 2 ] );
        }
        return pieces;
    }
} // namespace tetramesh::arrangement
