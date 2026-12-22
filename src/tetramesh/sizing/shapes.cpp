#include "tetramesh/sizing/shapes.hpp"

#include "tetramesh/geometry/vec3.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <numeric>
#include <utility>

namespace tetramesh::sizing
{
    using geometry::bounding_box;
    using geometry::point3d;
    using geometry::tetrahedron_corners;
    using geometry::triangle_corners;

    namespace
    {
        spatial::box_tree tree_of( const std::vector<triangle_corners>& triangles )
        {
            std::vector<bounding_box> boxes( triangles.size() );
            for ( std::size_t i = 0; i < boxes.size(); ++i )
                for ( const point3d& p : triangles[ i ] ) boxes[ i ].include( p );
            std::vector<index_t> items( boxes.size() );
            std::iota( items.begin(), items.end(), index_t{ 0 } );
            return { std::move( items ), boxes };
        }
    } // namespace

    double ball::distance( const point3d& p, double /*limit*/ ) const
    {
        return std::max( geometry::length( geometry::sub( p, m_center ) ) - m_radius, 0.0 );
    }

    bool ball::meets( const tetrahedron_corners& t, const bounding_box& around ) const
    {
        const double r2 = m_radius * m_radius;
        return geometry::box_distance2( m_center, around ) <= r2 &&
               geometry::tetrahedron_distance2( m_center, t ) <= r2;
    }

    double ball::volume_within( double margin ) const
    {
        return 4.0 / 3.0 * std::numbers::pi * std::pow( m_radius + margin, 3 );
    }

    double box::distance( const point3d& p, double /*limit*/ ) const
    {
        return std::sqrt( geometry::box_distance2( p, m_bounds ) );
    }

    bool box::meets( const tetrahedron_corners& t, const bounding_box& /*around*/ ) const
    {
        return geometry::tetrahedron_overlaps( t, m_bounds );
    }

    double box::volume_within( double margin ) const
    {
        double volume = 1;
        for ( std::size_t k = 0; k < 3; ++k ) volume *= m_bounds.hi[ k ] - m_bounds.lo[ k ] + 2 * margin;
        return volume;
    }

    triangle_layer::triangle_layer( std::vector<triangle_corners> triangles, double reach )
        : m_triangles( std::move( triangles ) ), m_reach( reach ), m_tree( tree_of( m_triangles ) )
    {
    }

    double triangle_layer::distance( const point3d& p, double limit ) const
    {
        const double farthest = limit + m_reach;
        const double nearest2 = m_tree.nearest( p, farthest * farthest,
                                                [ & ]( index_t i )
                                                {
                                                    const auto& [ a, b, c ] = m_triangles[ i ];
                                                    return geometry::triangle_distance2( p, a, b, c );
                                                } );
        return std::max( std::sqrt( nearest2 ) - m_reach, 0.0 );
    }

    bool triangle_layer::meets( const tetrahedron_corners& t, const bounding_box& around ) const
    {
        bounding_box reached = around;
        for ( std::size_t k = 0; k < 3; ++k )
        {
            reached.lo[ k ] -= m_reach;
            reached.hi[ k ] += m_reach;
        }
        bool found = false;
        m_tree.traverse(
            [ & ]( const bounding_box& box )
            {
                return box.overlaps( reached );
            },
            [ & ]( index_t i )
            {
                found = geometry::within_distance( t, m_triangles[ i ], m_reach );
                return !found;
            } );
        return found;
    }

    double triangle_layer::volume_within( double margin ) const
    {
        const double r = m_reach + margin;
        double volume = 0;
        for ( const auto& [ a, b, c ] : m_triangles )
        {
            const point3d ab = geometry::sub( b, a );
            volume += b == c ? std::numbers::pi * r * r * ( geometry::length( ab ) + r )
                             : geometry::length( geometry::cross( ab, geometry::sub( c, a ) ) ) * r;
        }
        return volume;
    }
} // namespace tetramesh::sizing
