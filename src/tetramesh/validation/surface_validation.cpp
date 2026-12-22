#include <tetramesh/validation.hpp>

#include "tetramesh/geometry/intersection.hpp"
#include "tetramesh/geometry/bounding_box.hpp"
#include "tetramesh/geometry/predicates.hpp"
#include "tetramesh/geometry/projection.hpp"
#include "tetramesh/support/guard.hpp"
#include "tetramesh/support/mesh_keys.hpp"
#include "tetramesh/support/union_find.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numeric>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace tetramesh
{
    using geometry::point3d;

    std::string_view to_string( issue_kind kind ) noexcept
    {
        switch ( kind )
        {
        case issue_kind::empty_mesh:
            return "empty_mesh";
        case issue_kind::non_finite_coordinate:
            return "non_finite_coordinate";
        case issue_kind::coordinate_out_of_range:
            return "coordinate_out_of_range";
        case issue_kind::index_out_of_range:
            return "index_out_of_range";
        case issue_kind::repeated_vertex_in_triangle:
            return "repeated_vertex_in_triangle";
        case issue_kind::degenerate_triangle:
            return "degenerate_triangle";
        case issue_kind::duplicate_vertex:
            return "duplicate_vertex";
        case issue_kind::duplicate_triangle:
            return "duplicate_triangle";
        case issue_kind::open_boundary_edge:
            return "open_boundary_edge";
        case issue_kind::non_manifold_edge:
            return "non_manifold_edge";
        case issue_kind::inconsistent_orientation:
            return "inconsistent_orientation";
        case issue_kind::non_manifold_vertex:
            return "non_manifold_vertex";
        case issue_kind::self_intersection:
            return "self_intersection";
        case issue_kind::unreferenced_vertex:
            return "unreferenced_vertex";
        case issue_kind::invalid_segment:
            return "invalid_segment";
        case issue_kind::duplicate_segment:
            return "duplicate_segment";
        case issue_kind::segment_intersection:
            return "segment_intersection";
        case issue_kind::segments_intersect:
            return "segments_intersect";
        case issue_kind::vertex_on_segment:
            return "vertex_on_segment";
        case issue_kind::vertex_on_triangle:
            return "vertex_on_triangle";
        }
        return "unknown";
    }

    std::size_t validation_report::count( issue_kind kind ) const noexcept
    {
        return static_cast<std::size_t>( std::count_if( issues.begin(), issues.end(),
                                                        [ kind ]( const validation_issue& i )
                                                        {
                                                            return i.kind == kind;
                                                        } ) );
    }

    error to_error( const validation_report& report )
    {
        for ( const validation_issue& issue : report.issues )
        {
            if ( issue.severity != issue_severity::error ) continue;
            const error_code code = issue.kind == issue_kind::coordinate_out_of_range ? error_code::numerical_failure
                                                                                      : error_code::invalid_input;
            std::string msg = "surface validation failed: ";
            msg += to_string( issue.kind );
            msg += " (elements " + std::to_string( issue.elements[ 0 ] );
            if ( issue.elements[ 1 ] != invalid_index ) msg += ", " + std::to_string( issue.elements[ 1 ] );
            msg += "); " + std::to_string( report.error_count ) + " error(s) in total";
            return error{ code, std::move( msg ) };
        }
        return error{ error_code::invalid_input, "surface validation failed" };
    }

    namespace
    {
        class reporter
        {
        public:
            reporter( validation_report& r, std::size_t max_stored ) : m_report( r ), m_max_stored( max_stored ) {}

            void add( issue_kind kind, index_t e0 = invalid_index, index_t e1 = invalid_index,
                      issue_severity sev = issue_severity::error )
            {
                // Separate limits, so that many warnings cannot hide the errors.
                const bool is_error = sev == issue_severity::error;
                std::size_t& stored = is_error ? m_stored_errors : m_stored_warnings;
                ( is_error ? m_report.error_count : m_report.warning_count ) += 1;
                if ( stored < m_max_stored )
                {
                    ++stored;
                    m_report.issues.push_back( { kind, sev, { e0, e1 } } );
                }
                else
                {
                    m_report.truncated = true;
                }
            }

        private:
            validation_report& m_report;
            std::size_t m_max_stored;
            std::size_t m_stored_errors = 0;
            std::size_t m_stored_warnings = 0;
        };

        using tri = support::triple;
        using segment = std::array<index_t, 2>;

        // For collinear v, a, b.
        bool same_side_of( const point3d& v, const point3d& a, const point3d& b )
        {
            for ( std::size_t k = 0; k < 3; ++k )
            {
                const int sa = ( a[ k ] > v[ k ] ) - ( a[ k ] < v[ k ] );
                const int sb = ( b[ k ] > v[ k ] ) - ( b[ k ] < v[ k ] );
                if ( sa != sb ) return false;
            }
            return true;
        }

        int shared_vertex_count( const tri& a, const tri& b )
        {
            int n = 0;
            for ( index_t x : a ) n += ( x == b[ 0 ] || x == b[ 1 ] || x == b[ 2 ] ) ? 1 : 0;
            return n;
        }

        // They meet beyond the vertices they share.
        bool triangles_conflict( const tri& t1, const tri& t2, const std::vector<point3d>& p )
        {
            using namespace geometry;
            const int shared = shared_vertex_count( t1, t2 );
            if ( shared == 0 )
            {
                return triangles_intersect( p[ t1[ 0 ] ], p[ t1[ 1 ] ], p[ t1[ 2 ] ], p[ t2[ 0 ] ], p[ t2[ 1 ] ],
                                            p[ t2[ 2 ] ] );
            }
            if ( shared == 1 )
            {
                // Rotate both so that the shared vertex comes first.
                tri a = t1, b = t2;
                while ( !( a[ 0 ] == b[ 0 ] || a[ 0 ] == b[ 1 ] || a[ 0 ] == b[ 2 ] ) )
                    std::rotate( a.begin(), a.begin() + 1, a.end() );
                while ( b[ 0 ] != a[ 0 ] ) std::rotate( b.begin(), b.begin() + 1, b.end() );
                return vertex_adjacent_triangles_intersect( p[ a[ 0 ] ], p[ a[ 1 ] ], p[ a[ 2 ] ], p[ b[ 1 ] ],
                                                            p[ b[ 2 ] ] );
            }
            if ( shared == 2 )
            {
                index_t u = invalid_index, w = invalid_index, x = invalid_index, y = invalid_index;
                for ( index_t v : t1 )
                {
                    if ( v == t2[ 0 ] || v == t2[ 1 ] || v == t2[ 2 ] )
                    {
                        ( u == invalid_index ? u : w ) = v;
                    }
                    else
                    {
                        x = v;
                    }
                }
                for ( index_t v : t2 )
                {
                    if ( v != u && v != w ) y = v;
                }
                return edge_adjacent_triangles_overlap( p[ u ], p[ w ], p[ x ], p[ y ] );
            }
            return false; // reported as duplicate_triangle
        }

        class surface_checker
        {
        public:
            surface_checker( const surface_mesh_view& mesh, const validation_options& options,
                             validation_report& report )
                : m_mesh( mesh ), m_options( options ), m_report( report ),
                  m_issues( report, options.max_stored_issues )
            {
            }

            void run()
            {
                m_report.vertex_count = m_mesh.coordinates.size() / 3;
                m_report.triangle_count = m_mesh.triangles.size() / 3;
                if ( m_report.triangle_count == 0 )
                {
                    m_issues.add( issue_kind::empty_mesh );
                    return;
                }
                check_coordinates();
                if ( !read_elements() ) return;
                check_references();
                check_duplicates_of( m_triangles, issue_kind::duplicate_triangle );
                check_duplicates_of( m_segments, issue_kind::duplicate_segment );
                check_geometry();
                check_topology();
                check_intersections();
            }

        private:
            void check_coordinates()
            {
                m_points = geometry::to_points( m_mesh.coordinates );
                for ( std::size_t i = 0; i < m_points.size(); ++i )
                {
                    const point3d& p = m_points[ i ];
                    const auto v = static_cast<index_t>( i );
                    if ( !geometry::is_finite( p ) )
                    {
                        m_issues.add( issue_kind::non_finite_coordinate, v );
                        m_coordinates_ok = false;
                    }
                    else if ( !geometry::in_guaranteed_range( p ) )
                    {
                        m_issues.add( issue_kind::coordinate_out_of_range, v );
                        m_coordinates_ok = false;
                    }
                }
            }

            // False if the later checks cannot run.
            bool read_elements()
            {
                bool ok = true;
                const auto exists = [ this ]( index_t v )
                {
                    return v < m_points.size();
                };
                m_triangles.resize( m_mesh.triangles.size() / 3 );
                for ( std::size_t t = 0; t < m_triangles.size(); ++t )
                {
                    std::copy_n( m_mesh.triangles.begin() + static_cast<std::ptrdiff_t>( 3 * t ), 3,
                                 m_triangles[ t ].begin() );
                    if ( std::ranges::all_of( m_triangles[ t ], exists ) ) continue;
                    m_issues.add( issue_kind::index_out_of_range, static_cast<index_t>( t ) );
                    ok = false;
                }
                m_segments.resize( m_mesh.segments.size() / 2 );
                for ( std::size_t s = 0; s < m_segments.size(); ++s )
                {
                    m_segments[ s ] = { m_mesh.segments[ 2 * s ], m_mesh.segments[ 2 * s + 1 ] };
                    if ( std::ranges::all_of( m_segments[ s ], exists ) &&
                         m_segments[ s ][ 0 ] != m_segments[ s ][ 1 ] )
                        continue;
                    m_issues.add( issue_kind::invalid_segment, static_cast<index_t>( s ) );
                    ok = false;
                }
                if ( !ok )
                    m_report.skipped_checks = { validation_check::geometry, validation_check::topology,
                                                validation_check::self_intersection };
                return ok;
            }

            static bool has_repeated_vertex( const tri& t )
            {
                return t[ 0 ] == t[ 1 ] || t[ 1 ] == t[ 2 ] || t[ 0 ] == t[ 2 ];
            }

            // Repeated vertices, and vertices of nothing.
            void check_references()
            {
                m_referenced.assign( m_points.size(), 0 );
                for ( std::size_t t = 0; t < m_triangles.size(); ++t )
                {
                    for ( index_t v : m_triangles[ t ] ) m_referenced[ v ] = 1;
                    if ( !has_repeated_vertex( m_triangles[ t ] ) ) continue;
                    m_issues.add( issue_kind::repeated_vertex_in_triangle, static_cast<index_t>( t ) );
                    m_repeated = true;
                }
                m_on_triangle = m_referenced;
                for ( const segment& s : m_segments ) m_referenced[ s[ 0 ] ] = m_referenced[ s[ 1 ] ] = 1;
                for ( std::size_t v = 0; v < m_points.size(); ++v )
                    if ( !m_referenced[ v ] )
                        m_issues.add( issue_kind::unreferenced_vertex, static_cast<index_t>( v ), invalid_index,
                                      issue_severity::warning );
            }

            // Reports the elements with the vertices of another one.
            template <std::size_t N>
            void check_duplicates_of( const std::vector<std::array<index_t, N>>& elements, issue_kind kind )
            {
                std::vector<std::pair<std::array<index_t, N>, index_t>> keys( elements.size() );
                for ( std::size_t i = 0; i < elements.size(); ++i )
                {
                    keys[ i ] = { elements[ i ], static_cast<index_t>( i ) };
                    std::ranges::sort( keys[ i ].first );
                }
                std::ranges::sort( keys );
                for ( std::size_t i = 1; i < keys.size(); ++i )
                    if ( keys[ i ].first == keys[ i - 1 ].first )
                        m_issues.add( kind, keys[ i - 1 ].second, keys[ i ].second );
            }

            void check_geometry()
            {
                if ( !m_coordinates_ok )
                {
                    m_report.skipped_checks.push_back( validation_check::geometry );
                    return;
                }
                m_geometry_ok = !m_repeated;
                for ( std::size_t t = 0; t < m_triangles.size(); ++t )
                {
                    const tri& tr = m_triangles[ t ];
                    if ( has_repeated_vertex( tr ) ) continue;
                    if ( !geometry::collinear( m_points[ tr[ 0 ] ], m_points[ tr[ 1 ] ], m_points[ tr[ 2 ] ] ) )
                        continue;
                    m_issues.add( issue_kind::degenerate_triangle, static_cast<index_t>( t ) );
                    m_geometry_ok = false;
                }
                std::vector<index_t> order( m_points.size() );
                std::iota( order.begin(), order.end(), index_t{ 0 } );
                std::sort( order.begin(), order.end(),
                           [ this ]( index_t a, index_t b )
                           {
                               return geometry::lex_less( m_points[ a ], m_points[ b ] );
                           } );
                for ( std::size_t i = 1; i < order.size(); ++i )
                {
                    if ( m_points[ order[ i ] ] != m_points[ order[ i - 1 ] ] ) continue;
                    m_issues.add( issue_kind::duplicate_vertex, std::min( order[ i - 1 ], order[ i ] ),
                                  std::max( order[ i - 1 ], order[ i ] ) );
                    m_geometry_ok = false;
                }
            }

            void check_edges()
            {
                struct edge_rec
                {
                    index_t lo, hi, triangle;
                    bool forward; // from lo to hi
                };
                std::vector<edge_rec> edges;
                edges.reserve( 3 * m_triangles.size() );
                for ( std::size_t t = 0; t < m_triangles.size(); ++t )
                {
                    for ( std::size_t k = 0; k < 3; ++k )
                    {
                        const index_t a = m_triangles[ t ][ k ];
                        const index_t b = m_triangles[ t ][ ( k + 1 ) % 3 ];
                        edges.push_back( { std::min( a, b ), std::max( a, b ), static_cast<index_t>( t ), a < b } );
                    }
                }
                std::sort( edges.begin(), edges.end(),
                           []( const edge_rec& x, const edge_rec& y )
                           {
                               return std::tie( x.lo, x.hi, x.triangle ) < std::tie( y.lo, y.hi, y.triangle );
                           } );
                for ( std::size_t i = 0; i < edges.size(); )
                {
                    std::size_t j = i;
                    while ( j < edges.size() && edges[ j ].lo == edges[ i ].lo && edges[ j ].hi == edges[ i ].hi ) ++j;
                    const std::size_t n = j - i;
                    if ( n == 1 )
                    {
                        m_issues.add( issue_kind::open_boundary_edge, edges[ i ].lo, edges[ i ].hi );
                    }
                    else if ( n > 2 )
                    {
                        m_issues.add( issue_kind::non_manifold_edge, edges[ i ].lo, edges[ i ].hi );
                    }
                    else if ( edges[ i ].forward == edges[ i + 1 ].forward )
                    {
                        m_issues.add( issue_kind::inconsistent_orientation, edges[ i ].triangle,
                                      edges[ i + 1 ].triangle );
                    }
                    i = j;
                }
            }

            // The edges opposite v in its triangles must be connected.
            void check_vertex_fans()
            {
                std::vector<std::size_t> start( m_points.size() + 1, 0 );
                for ( const tri& tr : m_triangles )
                    for ( index_t v : tr ) ++start[ v + 1 ];
                for ( std::size_t v = 0; v < m_points.size(); ++v ) start[ v + 1 ] += start[ v ];
                std::vector<index_t> incident( start[ m_points.size() ] );
                {
                    std::vector<std::size_t> fill( start.begin(), start.end() - 1 );
                    for ( std::size_t t = 0; t < m_triangles.size(); ++t )
                        for ( index_t v : m_triangles[ t ] ) incident[ fill[ v ]++ ] = static_cast<index_t>( t );
                }
                std::vector<index_t> link; // the vertices of these edges
                support::union_find fans;
                const auto link_index = [ & ]( index_t x )
                {
                    const auto it = std::ranges::find( link, x );
                    const auto k = static_cast<std::size_t>( it - link.begin() );
                    if ( it == link.end() )
                    {
                        link.push_back( x );
                        fans.add();
                    }
                    return k;
                };
                for ( std::size_t v = 0; v < m_points.size(); ++v )
                {
                    link.clear();
                    fans.clear();
                    for ( std::size_t s = start[ v ]; s < start[ v + 1 ]; ++s )
                    {
                        tri t = m_triangles[ incident[ s ] ];
                        while ( t[ 0 ] != v ) std::rotate( t.begin(), t.begin() + 1, t.end() );
                        const std::size_t a = link_index( t[ 1 ] );
                        fans.unite( a, link_index( t[ 2 ] ) );
                    }
                    std::size_t count = 0;
                    for ( std::size_t k = 0; k < fans.size(); ++k )
                        if ( fans.find( k ) == k ) ++count;
                    if ( count > 1 ) m_issues.add( issue_kind::non_manifold_vertex, static_cast<index_t>( v ) );
                }
            }

            void count_components()
            {
                support::union_find uf( m_points.size() );
                for ( const tri& tr : m_triangles )
                {
                    uf.unite( tr[ 0 ], tr[ 1 ] );
                    uf.unite( tr[ 1 ], tr[ 2 ] );
                }
                for ( std::size_t v = 0; v < m_points.size(); ++v )
                {
                    if ( m_referenced[ v ] && uf.find( v ) == v ) ++m_report.component_count;
                }
            }

            void check_topology()
            {
                if ( m_repeated )
                {
                    m_report.skipped_checks.push_back( validation_check::topology );
                    return;
                }
                // With plc, any number and orientation of triangles is allowed.
                if ( !m_options.plc )
                {
                    check_edges();
                    check_vertex_fans();
                }
                count_components();
            }

            template <std::size_t N>
            geometry::bounding_box box_of( const std::array<index_t, N>& vs ) const
            {
                geometry::bounding_box b;
                for ( index_t v : vs ) b.include( m_points[ v ] );
                return b;
            }

            // v: a vertex of no triangle.
            void check_lone_vertex( index_t v, std::size_t i )
            {
                using namespace geometry;
                const point3d& p = m_points[ v ];
                if ( i >= m_triangles.size() )
                {
                    const auto& s = m_segments[ i - m_triangles.size() ];
                    if ( v == s[ 0 ] || v == s[ 1 ] ) return;
                    if ( segments_intersect( p, p, m_points[ s[ 0 ] ], m_points[ s[ 1 ] ] ) )
                        m_issues.add( issue_kind::vertex_on_segment, v,
                                      static_cast<index_t>( i - m_triangles.size() ) );
                    return;
                }
                const tri& t = m_triangles[ i ];
                if ( segment_intersects_triangle( p, p, m_points[ t[ 0 ] ], m_points[ t[ 1 ] ], m_points[ t[ 2 ] ] ) )
                    m_issues.add( issue_kind::vertex_on_triangle, v, static_cast<index_t>( i ) );
            }

            void check_segment_pair( std::size_t ri, std::size_t si )
            {
                using namespace geometry;
                const auto& r = m_segments[ ri ];
                const auto& s = m_segments[ si ];
                bool meet = false;
                if ( r[ 0 ] != s[ 0 ] && r[ 0 ] != s[ 1 ] && r[ 1 ] != s[ 0 ] && r[ 1 ] != s[ 1 ] )
                {
                    meet = segments_intersect( m_points[ r[ 0 ] ], m_points[ r[ 1 ] ], m_points[ s[ 0 ] ],
                                               m_points[ s[ 1 ] ] );
                }
                else if ( std::min( r[ 0 ], r[ 1 ] ) != std::min( s[ 0 ], s[ 1 ] ) ||
                          std::max( r[ 0 ], r[ 1 ] ) != std::max( s[ 0 ], s[ 1 ] ) )
                {
                    // They overlap iff they leave the shared end in the same direction.
                    const index_t v = r[ 0 ] == s[ 0 ] || r[ 0 ] == s[ 1 ] ? r[ 0 ] : r[ 1 ];
                    const index_t a = r[ 0 ] == v ? r[ 1 ] : r[ 0 ], b = s[ 0 ] == v ? s[ 1 ] : s[ 0 ];
                    meet = collinear( m_points[ v ], m_points[ a ], m_points[ b ] ) &&
                           same_side_of( m_points[ v ], m_points[ a ], m_points[ b ] );
                }
                if ( meet )
                    m_issues.add( issue_kind::segments_intersect, static_cast<index_t>( ri ),
                                  static_cast<index_t>( si ) );
            }

            void check_segment_triangle( std::size_t si, std::size_t ti )
            {
                using namespace geometry;
                const auto& s = m_segments[ si ];
                const tri& t = m_triangles[ ti ];
                const auto in_t = [ & ]( index_t x )
                {
                    return x == t[ 0 ] || x == t[ 1 ] || x == t[ 2 ];
                };
                const int shared = ( in_t( s[ 0 ] ) ? 1 : 0 ) + ( in_t( s[ 1 ] ) ? 1 : 0 );
                bool meet = false;
                if ( shared == 0 )
                {
                    meet = segment_intersects_triangle( m_points[ s[ 0 ] ], m_points[ s[ 1 ] ], m_points[ t[ 0 ] ],
                                                        m_points[ t[ 1 ] ], m_points[ t[ 2 ] ] );
                }
                else if ( shared == 1 )
                {
                    const index_t v = in_t( s[ 0 ] ) ? s[ 0 ] : s[ 1 ], a = v == s[ 0 ] ? s[ 1 ] : s[ 0 ];
                    tri r = t;
                    while ( r[ 0 ] != v ) std::rotate( r.begin(), r.begin() + 1, r.end() );
                    meet = segment_from_vertex_enters_triangle( m_points[ v ], m_points[ a ], m_points[ r[ 1 ] ],
                                                                m_points[ r[ 2 ] ] );
                }
                // If two are shared, it is an edge of the triangle.
                if ( meet )
                    m_issues.add( issue_kind::segment_intersection, static_cast<index_t>( si ),
                                  static_cast<index_t>( ti ) );
            }

            // At least one of the elements is not a triangle.
            void check_mixed_pair( const std::vector<index_t>& lone, std::size_t i, std::size_t j )
            {
                if ( i > j ) std::swap( i, j ); // triangles < segments < vertices
                const std::size_t first_vertex = m_triangles.size() + m_segments.size();
                if ( j >= first_vertex )
                {
                    if ( i >= first_vertex ) return; // two vertices: duplicate_vertex
                    check_lone_vertex( lone[ j - first_vertex ], i );
                    return;
                }
                if ( i >= m_triangles.size() )
                    check_segment_pair( i - m_triangles.size(), j - m_triangles.size() );
                else
                    check_segment_triangle( j - m_triangles.size(), i );
            }

            void check_intersections()
            {
                if ( !m_options.check_self_intersections ) return;
                if ( !m_geometry_ok )
                {
                    m_report.skipped_checks.push_back( validation_check::self_intersection );
                    return;
                }
                // The triangles, the segments, and the vertices of no triangle.
                std::vector<index_t> lone;
                for ( std::size_t v = 0; v < m_points.size(); ++v )
                    if ( !m_on_triangle[ v ] ) lone.push_back( static_cast<index_t>( v ) );
                const std::size_t ne = m_triangles.size() + m_segments.size() + lone.size();
                std::vector<geometry::bounding_box> boxes( ne );
                for ( std::size_t t = 0; t < m_triangles.size(); ++t ) boxes[ t ] = box_of( m_triangles[ t ] );
                for ( std::size_t s = 0; s < m_segments.size(); ++s )
                    boxes[ m_triangles.size() + s ] = box_of( m_segments[ s ] );
                for ( std::size_t i = 0; i < lone.size(); ++i )
                    boxes[ m_triangles.size() + m_segments.size() + i ] = box_of( std::array{ lone[ i ] } );
                // Sweep along x.
                std::vector<index_t> order( ne );
                std::iota( order.begin(), order.end(), index_t{ 0 } );
                std::sort( order.begin(), order.end(),
                           [ & ]( index_t a, index_t b )
                           {
                               return boxes[ a ].lo[ 0 ] < boxes[ b ].lo[ 0 ];
                           } );
                for ( std::size_t i = 0; i < ne; ++i )
                {
                    const index_t ti = order[ i ];
                    const geometry::bounding_box& bi = boxes[ ti ];
                    for ( std::size_t j = i + 1; j < ne && boxes[ order[ j ] ].lo[ 0 ] <= bi.hi[ 0 ]; ++j )
                    {
                        const index_t tj = order[ j ];
                        if ( !bi.overlaps( boxes[ tj ] ) ) continue;
                        if ( ti >= m_triangles.size() || tj >= m_triangles.size() )
                        {
                            check_mixed_pair( lone, ti, tj );
                            continue;
                        }
                        if ( triangles_conflict( m_triangles[ ti ], m_triangles[ tj ], m_points ) )
                        {
                            m_issues.add( issue_kind::self_intersection, std::min( ti, tj ), std::max( ti, tj ) );
                        }
                    }
                }
            }

            const surface_mesh_view& m_mesh;
            const validation_options& m_options;
            validation_report& m_report;
            reporter m_issues;
            std::vector<point3d> m_points;
            std::vector<tri> m_triangles;
            std::vector<segment> m_segments;
            std::vector<char> m_referenced;  ///< by a triangle or a segment
            std::vector<char> m_on_triangle; ///< by a triangle
            bool m_coordinates_ok = true;
            bool m_repeated = false;    ///< a triangle has a repeated vertex
            bool m_geometry_ok = false; ///< the elements can be intersected
        };
    } // namespace

    result<validation_report> validate_surface( const surface_mesh_view& mesh, const validation_options& options )
    {
        if ( mesh.coordinates.size() % 3 != 0 || mesh.triangles.size() % 3 != 0 )
        {
            return error{ error_code::invalid_input, "coordinate and triangle array sizes must be multiples of 3" };
        }
        if ( mesh.segments.size() % 2 != 0 )
        {
            return error{ error_code::invalid_input, "the segment array size must be a multiple of 2" };
        }
        if ( !mesh.surface_ids.empty() && mesh.surface_ids.size() != mesh.triangles.size() / 3 )
        {
            return error{ error_code::invalid_input, "surface_ids must be empty or have one entry per triangle" };
        }
        if ( !checked_index( mesh.coordinates.size() / 3 ) || !checked_index( mesh.triangles.size() / 3 ) )
        {
            return error{ error_code::unsupported_geometry, "element count exceeds the 32-bit index range" };
        }
        return support::guard_memory( "validate_surface",
                                      [ & ]() -> result<validation_report>
                                      {
                                          validation_report report;
                                          surface_checker( mesh, options, report ).run();
                                          return report;
                                      } );
    }
} // namespace tetramesh
