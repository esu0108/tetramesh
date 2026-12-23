#include "tetramesh/sizing/size_evaluator.hpp"

#include "tetramesh/geometry/bounding_box.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <map>
#include <utility>

namespace tetramesh::sizing
{
    using geometry::bounding_box;
    using geometry::point3d;
    using geometry::triangle_corners;

    namespace
    {
        // Added to the reach of triangles, times the size: points on slanted ones are
        // rounded, and would miss a distance of 0.
        constexpr double reach_tolerance = 1e-6;

        template <class Shape>
        double distance( const Shape& shape, const point3d& p, double limit )
        {
            return std::visit(
                [ & ]( const auto& s )
                {
                    return s.distance( p, limit );
                },
                shape );
        }
    } // namespace

    size_evaluator::size_evaluator( const size_field& field, std::span<const region_border> borders ) : m_field( field )
    {
        m_parts.reserve( field.balls.size() + field.boxes.size() + field.patches.size() );
        for ( const auto& b : field.balls ) m_parts.push_back( { ball( b.center, b.radius ), b.size } );
        for ( const auto& b : field.boxes ) m_parts.push_back( { box( { b.min, b.max } ), b.size } );
        for ( const auto& p : field.patches )
        {
            std::vector<triangle_corners> triangles = p.triangles;
            for ( const auto& [ a, b ] : p.segments ) triangles.push_back( { a, b, b } );
            m_parts.push_back(
                { triangle_layer( std::move( triangles ), p.distance + reach_tolerance * p.size ), p.size } );
        }
        add_borders( borders );
    }

    void size_evaluator::add_borders( std::span<const region_border> borders )
    {
        if ( m_field.regions.empty() ) return;
        const auto size_of = [ this ]( std::int32_t id )
        {
            double h = std::numeric_limits<double>::infinity();
            for ( const auto& r : m_field.regions )
                if ( r.region_id == id ) h = std::min( h, r.size );
            return h;
        };
        std::map<double, std::vector<triangle_corners>> by_size;
        for ( const region_border& b : borders )
        {
            const double x = size_of( b.regions[ 0 ] ), y = size_of( b.regions[ 1 ] );
            if ( x != y ) by_size[ std::min( x, y ) ].push_back( b.triangle );
        }
        for ( auto& [ size, triangles ] : by_size )
            m_borders.push_back( { triangle_layer( std::move( triangles ), reach_tolerance * size ), size } );
    }

    double size_evaluator::without_parts( const point3d& p, std::int32_t region_id ) const
    {
        double h = std::numeric_limits<double>::infinity();
        if ( m_field.global_size > 0 ) h = m_field.global_size;
        for ( const auto& r : m_field.regions )
            if ( r.region_id == region_id ) h = std::min( h, r.size );
        if ( m_field.function )
        {
            const double v = m_field.function( p, region_id );
            if ( std::isfinite( v ) && v > 0 ) h = std::min( h, v );
        }
        return h;
    }

    double size_evaluator::growing( const point3d& p, double h, double slope ) const
    {
        for ( const auto* parts : { &m_parts, &m_borders } )
            for ( const part& x : *parts )
                if ( x.size < h ) h = std::min( h, x.size + slope * distance( x.shape, p, ( h - x.size ) / slope ) );
        return h;
    }

    double size_evaluator::at( const point3d& p, std::int32_t region_id ) const
    {
        double h = without_parts( p, region_id );
        if ( m_field.gradation > 0 ) return growing( p, h, m_field.gradation );
        for ( const part& x : m_parts )
            if ( x.size < h && distance( x.shape, p, x.size ) <= 0 ) h = x.size;
        return h;
    }

    double size_evaluator::of_tetrahedron( const geometry::tetrahedron_corners& corners, std::int32_t region_id ) const
    {
        if ( m_parts.empty() && m_borders.empty() && !m_field.function )
            return without_parts( corners[ 0 ], region_id );
        point3d centroid{ 0, 0, 0 };
        bounding_box around;
        for ( const point3d& p : corners )
        {
            around.include( p );
            for ( std::size_t k = 0; k < 3; ++k ) centroid[ k ] += 0.25 * p[ k ];
        }
        double h = without_parts( centroid, region_id );
        if ( m_field.gradation > 0 ) h = growing( centroid, h, m_field.gradation );
        for ( const part& x : m_parts )
        {
            if ( !( x.size < h ) ) continue;
            const bool meets = std::visit(
                [ & ]( const auto& shape )
                {
                    return shape.meets( corners, around );
                },
                x.shape );
            if ( meets ) h = x.size;
        }
        return h;
    }

    double size_evaluator::graded( const point3d& p, std::int32_t region_id ) const
    {
        const double slope = m_field.gradation > 0 ? std::min( m_field.gradation, 1.0 ) : 1.0;
        return growing( p, without_parts( p, region_id ), slope );
    }

    double size_evaluator::density_missed_by_samples( double sampled_volume ) const
    {
        double sum = 0;
        for ( const part& x : m_parts )
        {
            const double volume = std::visit(
                [ & ]( const auto& shape )
                {
                    // The tetrahedra that meet the part reach out by about its size.
                    const double inside = shape.volume_within( 0 );
                    return shape.volume_within( x.size ) - ( inside < sampled_volume ? 0.0 : inside );
                },
                x.shape );
            sum += volume / ( x.size * x.size * x.size );
        }
        return sum;
    }
} // namespace tetramesh::sizing
