#include <tetramesh/mesh_validation.hpp>

#include "tetramesh/support/equal_run.hpp"
#include "tetramesh/support/mesh_maps.hpp"
#include "tetramesh/support/parallel.hpp"
#include "tetramesh/geometry/point_store.hpp"
#include "tetramesh/geometry/predicates.hpp"
#include "tetramesh/surface/coplanar.hpp"
#include "tetramesh/surface/find_planes.hpp"
#include "tetramesh/validation/retriangulation_check.hpp"

#include <algorithm>
#include <compare>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <map>
#include <memory>
#include <numeric>
#include <optional>
#include <span>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace tetramesh
{
    namespace
    {
        using geometry::point3d;
        using geometry::point_store;
        using geometry::sign;
        using support::edge_key;
        using support::inward_face;
        using support::oriented_key;
        using support::reversed;
        using support::triple;

        class reporter
        {
        public:
            explicit reporter( mesh_validation_report& r ) : m_r( r ) {}
            void add( mesh_issue_kind k, index_t e, std::string d )
            {
                ++m_r.issue_count;
                if ( m_r.issues.size() < 100 ) m_r.issues.push_back( { k, e, std::move( d ) } );
            }

        private:
            mesh_validation_report& m_r;
        };

        using directed_edge = std::pair<index_t, index_t>;
        using interval = std::pair<double, double>;

        // What is left of a set of oriented triangles is its border.
        void cancel_or_count( std::map<directed_edge, int>& edges, index_t u, index_t w )
        {
            const auto rev = edges.find( { w, u } );
            if ( rev == edges.end() )
                ++edges[ { u, w } ];
            else if ( --rev->second == 0 )
                edges.erase( rev );
        }

        // Whether the intervals cover [ 0, 1 ] without a gap or an overlap (sorts them).
        bool is_chain( std::vector<interval>& parts )
        {
            std::sort( parts.begin(), parts.end() );
            double at = 0.0;
            for ( const auto& [ from, to ] : parts )
            {
                if ( from != at || !( to > from ) ) return false;
                at = to;
            }
            return at == 1.0;
        }

        // The checks of validate_mesh(), in the order they run. A check returns false if
        // the later ones cannot run.
        class mesh_checker
        {
        public:
            // facet_of: with merged coplanar groups, the first triangle of the group of
            // each input triangle; else empty.
            // planes: see geometry::point_store.
            mesh_checker( const tet_mesh& mesh, const surface_mesh_view& input, unsigned threads,
                          std::span<const index_t> facet_of, std::shared_ptr<const geometry::common_planes> planes )
                : m_mesh( mesh ), m_input( input ), m_threads( threads ), m_facet_of( facet_of ),
                  m_planes( std::move( planes ) ), m_n( input.coordinates.size() / 3 ),
                  m_nf( input.triangles.size() / 3 ), m_nv( m_n + mesh.steiner_points.size() ),
                  m_nt( mesh.tetrahedra.size() / 4 ), m_by_group( facet_of.size() == m_nf )
            {
            }

            mesh_validation_report run()
            {
                if ( check_arrays() && check_steiner_points() && check_tetrahedra() && index_faces() )
                {
                    index_members();
                    check_neighbors();
                    check_boundary_triangles();
                    check_coverage();
                    check_segments();
                }
                return std::move( m_report );
            }

        private:
            // Collected in parallel, reported in the order of the elements.
            struct pending_issue
            {
                mesh_issue_kind kind;
                index_t element;
                const char* detail;
            };
            struct face_entry
            {
                triple key;
                index_t face; // 4 * tet + i
            };
            static constexpr std::size_t grain = 4096;

            bool check_arrays();
            bool check_steiner_points();
            bool check_tetrahedra();
            bool index_faces();
            void index_members();
            void check_neighbors();
            void check_boundary_triangles();
            void check_coverage();
            void check_segments();

            index_t find_owner( const triple& k ) const;
            const char* match_boundary_face( std::size_t b, const triple& f );
            struct source_match
            {
                const char* issue = nullptr; ///< what is wrong, or nullptr
                int side = 0;                ///< of the source that the triangle is on
            };
            source_match match_source( std::size_t b ) const;
            triple boundary_triangle( std::size_t b ) const
            {
                return { m_mesh.boundary_triangles[ 3 * b ], m_mesh.boundary_triangles[ 3 * b + 1 ],
                         m_mesh.boundary_triangles[ 3 * b + 2 ] };
            }
            // A boundary triangle on its source.
            struct placed_triangle
            {
                index_t source;
                int side; ///< +1: oriented as the source
                index_t id;
                auto operator<=>( const placed_triangle& ) const = default;
            };
            // The source of an input triangle: itself, or the first one of its group.
            index_t source_of( index_t t ) const { return m_by_group ? m_facet_of[ t ] : t; }
            // The input triangles of a source.
            std::span<const index_t> members( index_t src ) const;
            // The correct boundary triangles, divided by source and side.
            std::vector<std::span<const placed_triangle>> placed_by_side() const;
            std::vector<directed_edge> outline( index_t src ) const;
            // The triangles have the same source and side.
            bool tiles( std::span<const placed_triangle> tris ) const;
            bool segment_arrays_consistent() const;
            std::unordered_map<std::uint64_t, bool> listed_edges() const;
            double parameter( index_t v, index_t p, index_t q ) const;

            const tet_mesh& m_mesh;
            const surface_mesh_view& m_input;
            unsigned m_threads;
            std::span<const index_t> m_facet_of;
            std::shared_ptr<const geometry::common_planes> m_planes;
            std::size_t m_n;  ///< input vertices
            std::size_t m_nf; ///< input triangles
            std::size_t m_nv; ///< vertices
            std::size_t m_nt; ///< tetrahedra
            bool m_by_group;
            mesh_validation_report m_report;
            reporter m_rep{ m_report };

            std::optional<point_store> m_store; ///< the exact points
            // All faces, oriented toward their tetrahedron, sorted by key.
            std::vector<face_entry> m_owner;
            std::vector<std::size_t> m_owner_start; ///< per vertex: of the faces that start with it
            // Faces that need a boundary triangle, oriented outward -> their tetrahedron.
            support::face_hash_map<index_t> m_expected_boundary;
            // Boundary triangles: all, those inside a region, and the correct ones, sorted.
            support::face_hash_set m_seen;
            std::vector<triple> m_inner_listed;
            std::vector<placed_triangle> m_placed;
            // The input triangles sorted by source, and where those of each start.
            std::vector<index_t> m_members;
            std::vector<std::size_t> m_members_start;
        };

        bool mesh_checker::check_arrays()
        {
            const std::size_t nb = m_mesh.boundary_triangles.size() / 3;
            if ( m_mesh.input_vertex_count != m_n || m_mesh.coordinates.size() != 3 * m_nv ||
                 m_mesh.tetrahedra.size() % 4 != 0 || m_mesh.tetrahedron_regions.size() != m_nt ||
                 m_mesh.neighbors.size() != 4 * m_nt || m_mesh.boundary_triangles.size() % 3 != 0 ||
                 m_mesh.boundary_triangle_sources.size() != nb || m_mesh.boundary_triangle_tetrahedra.size() != nb ||
                 m_mesh.boundary_triangle_surface_ids.size() != nb ||
                 ( !m_input.surface_ids.empty() && m_input.surface_ids.size() != m_nf ) )
            {
                m_rep.add( mesh_issue_kind::malformed_arrays, invalid_index, "array sizes are inconsistent" );
                return false;
            }
            for ( std::size_t i = 0; i < 3 * m_n; ++i )
            {
                // So that a NaN is a difference.
                if ( !( m_mesh.coordinates[ i ] == m_input.coordinates[ i ] ) )
                {
                    m_rep.add( mesh_issue_kind::malformed_arrays, static_cast<index_t>( i / 3 ),
                               "input vertex changed" );
                    return false;
                }
            }
            return true;
        }

        bool mesh_checker::check_steiner_points()
        {
            point_store& s = m_store.emplace( geometry::to_points( m_input.coordinates ), m_planes );
            for ( std::size_t k = 0; k < m_mesh.steiner_points.size(); ++k )
            {
                const auto& sp = m_mesh.steiner_points[ k ];
                const point3d c = geometry::point_at( m_mesh.coordinates, m_n + k );
                index_t id = invalid_index;
                switch ( sp.kind )
                {
                case steiner_kind::segment:
                    if ( sp.a < m_n && sp.b < m_n ) id = s.add_implicit( sp.a, sp.b, sp.t );
                    break;
                case steiner_kind::facet:
                    if ( sp.a < m_n && sp.b < m_n && sp.c < m_n )
                        id = s.add_facet_point( sp.a, sp.b, sp.c, sp.t, sp.s );
                    break;
                case steiner_kind::interior:
                    id = s.add_explicit( { c[ 0 ], c[ 1 ], c[ 2 ] } );
                    break;
                }
                if ( id == invalid_index )
                {
                    m_rep.add( mesh_issue_kind::invalid_steiner_point, static_cast<index_t>( m_n + k ),
                               "invalid (a, b, t) record" );
                    return false; // later ids would be shifted
                }
                if ( c != s.approx( id ) )
                    m_rep.add( mesh_issue_kind::invalid_steiner_point, id,
                               "coordinates are not the rounding of the record" );
            }
            return true;
        }

        bool mesh_checker::check_tetrahedra()
        {
            const point_store& s = *m_store;
            const auto parts = support::map_chunks<std::vector<pending_issue>>(
                m_nt, grain, m_threads,
                [ & ]( std::size_t b, std::size_t e )
                {
                    std::vector<pending_issue> issues;
                    for ( std::size_t t = b; t < e; ++t )
                    {
                        const index_t* v = &m_mesh.tetrahedra[ 4 * t ];
                        bool ok = true;
                        for ( std::size_t i = 0; i < 4; ++i )
                        {
                            if ( v[ i ] >= m_nv ) ok = false;
                            for ( std::size_t j = i + 1; j < 4; ++j )
                                if ( v[ i ] == v[ j ] ) ok = false;
                        }
                        if ( !ok )
                            issues.push_back( { mesh_issue_kind::invalid_tetrahedron, static_cast<index_t>( t ),
                                                "vertex out of range or repeated" } );
                        else if ( geometry::orient3d( s, v[ 0 ], v[ 1 ], v[ 2 ], v[ 3 ] ) != sign::positive )
                            issues.push_back( { mesh_issue_kind::non_positive_tetrahedron, static_cast<index_t>( t ),
                                                "not positively oriented" } );
                    }
                    return issues;
                } );
            for ( const auto& part : parts )
                for ( const auto& is : part ) m_rep.add( is.kind, is.element, is.detail );
            return m_report.is_valid();
        }

        // An oriented face may occur only once.
        bool mesh_checker::index_faces()
        {
            m_owner.resize( 4 * m_nt );
            support::parallel_for( m_nt, grain, m_threads,
                                   [ & ]( std::size_t b, std::size_t e )
                                   {
                                       for ( std::size_t t = b; t < e; ++t )
                                           for ( std::size_t i = 0; i < 4; ++i )
                                           {
                                               const std::size_t f = 4 * t + i;
                                               m_owner[ f ] = {
                                                   oriented_key( inward_face( &m_mesh.tetrahedra[ 4 * t ], i ) ),
                                                   static_cast<index_t>( f ) };
                                           }
                                   } );
            const auto by_key = []( const face_entry& a, const face_entry& b )
            {
                return a.key != b.key ? a.key < b.key : a.face < b.face;
            };
            m_owner_start = support::bucket_sort(
                m_owner, m_nv,
                []( const face_entry& f )
                {
                    return std::size_t{ f.key[ 0 ] };
                },
                by_key, m_threads );
            // Of several, the later ones are reported.
            std::vector<index_t> overlapping;
            for ( std::size_t j = 1; j < m_owner.size(); ++j )
                if ( m_owner[ j ].key == m_owner[ j - 1 ].key ) overlapping.push_back( m_owner[ j ].face );
            std::sort( overlapping.begin(), overlapping.end() );
            for ( index_t f : overlapping )
                m_rep.add( mesh_issue_kind::non_conforming_face, f >> 2,
                           "two tetrahedra on the same side of a face (overlap)" );
            return m_report.is_valid();
        }

        // 4 * tet + i, or invalid_index.
        index_t mesh_checker::find_owner( const triple& k ) const
        {
            for ( std::size_t j = m_owner_start[ k[ 0 ] ]; j < m_owner_start[ k[ 0 ] + 1 ]; ++j )
                if ( m_owner[ j ].key == k ) return m_owner[ j ].face;
            return invalid_index;
        }

        // Also collects the faces that need a boundary triangle.
        void mesh_checker::check_neighbors()
        {
            struct chunk_result
            {
                std::vector<pending_issue> issues;
                std::vector<std::pair<triple, index_t>> boundary;
            };
            const auto parts = support::map_chunks<chunk_result>(
                m_nt, grain, m_threads,
                [ & ]( std::size_t b, std::size_t e )
                {
                    chunk_result r;
                    for ( std::size_t t = b; t < e; ++t )
                    {
                        const auto id = static_cast<index_t>( t );
                        for ( std::size_t i = 0; i < 4; ++i )
                        {
                            const triple f = inward_face( &m_mesh.tetrahedra[ 4 * t ], i );
                            const triple back = oriented_key( reversed( f ) );
                            const index_t found = find_owner( back );
                            const index_t listed = m_mesh.neighbors[ 4 * t + i ];
                            if ( found == invalid_index )
                            {
                                if ( listed != invalid_index )
                                    r.issues.push_back(
                                        { mesh_issue_kind::wrong_neighbor, id, "neighbor across an unshared face" } );
                                r.boundary.push_back( { back, id } );
                                continue;
                            }
                            const index_t other = found >> 2;
                            if ( listed != other )
                                r.issues.push_back( { mesh_issue_kind::wrong_neighbor, id,
                                                      "neighbor entry disagrees with shared face" } );
                            if ( m_mesh.tetrahedron_regions[ t ] != m_mesh.tetrahedron_regions[ other ] )
                                r.boundary.push_back( { back, id } );
                        }
                    }
                    return r;
                } );
            for ( const auto& part : parts )
            {
                for ( const auto& is : part.issues ) m_rep.add( is.kind, is.element, is.detail );
                for ( const auto& [ k, t ] : part.boundary ) m_expected_boundary.emplace( k, t );
            }
        }

        // Also counts the input triangles without one.
        void mesh_checker::check_boundary_triangles()
        {
            std::vector<char> covered( m_nf, 0 ); // per source
            const std::size_t count = m_mesh.boundary_triangles.size() / 3;
            std::vector<source_match> matches( count );
            support::parallel_for( count, grain, m_threads,
                                   [ & ]( std::size_t begin, std::size_t end )
                                   {
                                       for ( std::size_t b = begin; b < end; ++b ) matches[ b ] = match_source( b );
                                   } );
            for ( std::size_t b = 0; b < count; ++b )
            {
                const triple f = boundary_triangle( b );
                const char* issue = match_boundary_face( b, f );
                if ( issue == nullptr ) issue = matches[ b ].issue;
                if ( issue != nullptr )
                {
                    m_rep.add( mesh_issue_kind::wrong_boundary_triangle, static_cast<index_t>( b ), issue );
                    continue;
                }
                const index_t src = m_mesh.boundary_triangle_sources[ b ];
                m_placed.push_back( { src, matches[ b ].side, static_cast<index_t>( b ) } );
                covered[ src ] = 1;
            }
            support::parallel_sort( m_placed, std::less<>(), m_threads );
            for ( const triple& k : m_inner_listed )
            {
                if ( !m_seen.contains( oriented_key( reversed( k ) ) ) )
                {
                    m_rep.add( mesh_issue_kind::wrong_boundary_triangle, invalid_index,
                               "a face inside a region is a boundary triangle from one side only" );
                    break;
                }
            }
            if ( m_seen.size() != m_expected_boundary.size() + m_inner_listed.size() )
                m_rep.add( mesh_issue_kind::wrong_boundary_triangle, invalid_index,
                           "a boundary face has no boundary triangle" );
            for ( index_t t = 0; t < m_nf; ++t )
                if ( covered[ source_of( t ) ] == 0 ) ++m_report.uncovered_facets;
        }

        // Returns what is wrong, or nullptr.
        const char* mesh_checker::match_boundary_face( std::size_t b, const triple& f )
        {
            if ( f[ 0 ] >= m_nv || f[ 1 ] >= m_nv || f[ 2 ] >= m_nv ) return "vertex out of range";
            const index_t tet = m_mesh.boundary_triangle_tetrahedra[ b ];
            const triple k = oriented_key( f );
            const auto it = m_expected_boundary.find( k );
            bool ok = it != m_expected_boundary.end() && it->second == tet;
            if ( it == m_expected_boundary.end() )
            {
                // A facet inside a region is listed from both sides.
                const index_t own = find_owner( oriented_key( reversed( f ) ) );
                ok = own != invalid_index && find_owner( k ) != invalid_index && ( own >> 2 ) == tet;
                if ( ok ) m_inner_listed.push_back( k );
            }
            if ( !ok || !m_seen.insert( k ) ) return "not an outward boundary face of its tetrahedron";
            return nullptr;
        }

        mesh_checker::source_match mesh_checker::match_source( std::size_t b ) const
        {
            const triple f = boundary_triangle( b );
            if ( f[ 0 ] >= m_nv || f[ 1 ] >= m_nv || f[ 2 ] >= m_nv ) return { "vertex out of range" };
            const point_store& s = *m_store;
            const index_t src = m_mesh.boundary_triangle_sources[ b ];
            if ( src >= m_nf || source_of( src ) != src ) return { "source triangle out of range" };
            const std::int32_t expected_id = m_input.surface_ids.empty() ? 0 : m_input.surface_ids[ src ];
            if ( m_mesh.boundary_triangle_surface_ids[ b ] != expected_id )
                return { "boundary id differs from the source's surface id" };
            const index_t* v = &m_input.triangles[ 3 * std::size_t{ src } ];
            for ( index_t x : f )
                if ( geometry::orient3d( s, v[ 0 ], v[ 1 ], v[ 2 ], x ) != sign::zero )
                    return { "not in the plane of its source triangle" };
            const int axis = geometry::projection_axis( s, v[ 0 ], v[ 1 ], v[ 2 ] );
            if ( axis < 0 ) return { "source triangle is degenerate" };
            const int so = static_cast<int>( geometry::orient2d_dropped( s, v[ 0 ], v[ 1 ], v[ 2 ], axis ) );
            const int sf = static_cast<int>( geometry::orient2d_dropped( s, f[ 0 ], f[ 1 ], f[ 2 ], axis ) );
            if ( sf == 0 ) return { "degenerate" };
            return { nullptr, sf * so };
        }

        std::vector<std::span<const mesh_checker::placed_triangle>> mesh_checker::placed_by_side() const
        {
            const auto source_and_side = []( const placed_triangle& p )
            {
                return std::pair( p.source, p.side );
            };
            std::vector<std::span<const placed_triangle>> out;
            for ( std::size_t i = 0; i < m_placed.size(); i += out.back().size() )
                out.push_back( support::equal_run( std::span( m_placed ), i, source_and_side ) );
            return out;
        }

        void mesh_checker::check_coverage()
        {
            const auto groups = placed_by_side();
            std::vector<char> covered( groups.size(), 0 );
            support::parallel_for( groups.size(), 256, m_threads,
                                   [ & ]( std::size_t begin, std::size_t end )
                                   {
                                       for ( std::size_t g = begin; g < end; ++g ) covered[ g ] = tiles( groups[ g ] );
                                   } );
            for ( std::size_t g = 0; g < groups.size(); ++g )
                if ( !covered[ g ] )
                    m_rep.add( mesh_issue_kind::facet_not_covered, groups[ g ].front().source,
                               "boundary triangles do not tile the input triangle" );
        }

        void mesh_checker::index_members()
        {
            m_members.resize( m_nf );
            std::iota( m_members.begin(), m_members.end(), index_t{ 0 } );
            m_members_start = support::bucket_sort(
                m_members, m_nf,
                [ & ]( index_t t )
                {
                    return source_of( t );
                },
                std::less<>(), m_threads );
        }

        std::span<const index_t> mesh_checker::members( index_t src ) const
        {
            const std::size_t start = m_members_start[ src ];
            return std::span( m_members ).subspan( start, m_members_start[ std::size_t{ src } + 1 ] - start );
        }

        // The outline of a triangle or of a group.
        std::vector<directed_edge> mesh_checker::outline( index_t src ) const
        {
            std::map<directed_edge, int> net;
            for ( const index_t t : members( src ) )
            {
                const index_t* v = &m_input.triangles[ 3 * std::size_t{ t } ];
                for ( std::size_t k = 0; k < 3; ++k ) cancel_or_count( net, v[ k ], v[ ( k + 1 ) % 3 ] );
            }
            std::vector<directed_edge> sides;
            for ( const auto& [ e, count ] : net ) sides.push_back( e );
            return sides;
        }

        // The edges of the triangles must cancel except for a chain along each side of
        // the source.
        bool mesh_checker::tiles( std::span<const placed_triangle> tris ) const
        {
            const index_t src = tris.front().source;
            const int side = tris.front().side;
            std::map<directed_edge, int> edges; // directed edge -> multiplicity
            for ( const placed_triangle& p : tris )
            {
                const triple f = boundary_triangle( p.id );
                for ( std::size_t e = 0; e < 3; ++e ) cancel_or_count( edges, f[ e ], f[ ( e + 1 ) % 3 ] );
            }
            const std::vector<directed_edge> sides = outline( src );
            std::vector<std::vector<interval>> on_side( sides.size() );
            for ( const auto& [ e, mult ] : edges )
            {
                if ( mult != 1 ) return false;
                bool placed = false;
                for ( std::size_t k = 0; k < sides.size() && !placed; ++k )
                {
                    const index_t p = side > 0 ? sides[ k ].first : sides[ k ].second;
                    const index_t q = side > 0 ? sides[ k ].second : sides[ k ].first;
                    const double from = parameter( e.first, p, q ), to = parameter( e.second, p, q );
                    placed = from >= 0 && to >= 0;
                    if ( placed ) on_side[ k ].push_back( { from, to } );
                }
                if ( !placed ) return false;
            }
            return std::all_of( on_side.begin(), on_side.end(), is_chain );
        }

        // 0 at p, 1 at q, between them for a point on pq, else -1.
        double mesh_checker::parameter( index_t v, index_t p, index_t q ) const
        {
            if ( v == p ) return 0.0;
            if ( v == q ) return 1.0;
            if ( v < m_n ) return -1.0;
            const steiner_point& sp = m_mesh.steiner_points[ v - m_n ];
            if ( sp.kind != steiner_kind::segment ) return -1.0;
            if ( sp.a == p && sp.b == q ) return sp.t;
            if ( sp.a == q && sp.b == p ) return 1.0 - sp.t; // exact: t is a multiple of 2^-30
            return -1.0;
        }

        bool mesh_checker::segment_arrays_consistent() const
        {
            const auto below = []( std::span<const index_t> ids, std::size_t bound )
            {
                return std::all_of( ids.begin(), ids.end(),
                                    [ bound ]( index_t x )
                                    {
                                        return x < bound;
                                    } );
            };
            return m_input.segments.size() % 2 == 0 &&
                   m_mesh.segment_edges.size() == 2 * m_mesh.segment_edge_sources.size() &&
                   below( m_input.segments, m_n ) && below( m_mesh.segment_edges, m_nv ) &&
                   below( m_mesh.segment_edge_sources, m_input.segments.size() / 2 );
        }

        // Whether each listed edge is one of a tetrahedron.
        std::unordered_map<std::uint64_t, bool> mesh_checker::listed_edges() const
        {
            std::unordered_map<std::uint64_t, bool> listed;
            const auto& se = m_mesh.segment_edges;
            for ( std::size_t e = 0; e < se.size(); e += 2 ) listed.emplace( edge_key( se[ e ], se[ e + 1 ] ), false );
            for ( std::size_t t = 0; t < m_nt && !listed.empty(); ++t )
            {
                const index_t* v = &m_mesh.tetrahedra[ 4 * t ];
                for ( std::size_t i = 0; i < 4; ++i )
                    for ( std::size_t j = i + 1; j < 4; ++j )
                        if ( const auto it = listed.find( edge_key( v[ i ], v[ j ] ) ); it != listed.end() )
                            it->second = true;
            }
            return listed;
        }

        // The edges of a segment must be a chain from one end to the other. Counts the
        // segments without edges.
        void mesh_checker::check_segments()
        {
            if ( !segment_arrays_consistent() )
            {
                m_rep.add( mesh_issue_kind::malformed_arrays, invalid_index, "segment arrays are inconsistent" );
                return;
            }
            const auto& segments = m_input.segments;
            const std::size_t ns = segments.size() / 2;
            std::unordered_map<std::uint64_t, index_t> first; // segment key -> first input segment
            for ( std::size_t sg = 0; sg < ns; ++sg )
                first.emplace( edge_key( segments[ 2 * sg ], segments[ 2 * sg + 1 ] ), static_cast<index_t>( sg ) );
            const auto is_first = [ & ]( std::size_t sg )
            {
                return first.at( edge_key( segments[ 2 * sg ], segments[ 2 * sg + 1 ] ) ) == sg;
            };
            const auto listed = listed_edges();
            std::vector<std::vector<interval>> spans( ns );
            for ( std::size_t e = 0; e < m_mesh.segment_edge_sources.size(); ++e )
            {
                const index_t sg = m_mesh.segment_edge_sources[ e ];
                const index_t u = m_mesh.segment_edges[ 2 * e ], v = m_mesh.segment_edges[ 2 * e + 1 ];
                const auto [ a, b ] = std::minmax( segments[ 2 * sg ], segments[ 2 * sg + 1 ] );
                const double pu = parameter( u, a, b ), pv = parameter( v, a, b );
                if ( !is_first( sg ) || !listed.at( edge_key( u, v ) ) || pu < 0 || pv < 0 || pu == pv )
                    m_rep.add( mesh_issue_kind::segment_not_covered, sg,
                               "a segment edge is not a mesh edge on its input segment" );
                else
                    spans[ sg ].push_back( { std::min( pu, pv ), std::max( pu, pv ) } );
            }
            for ( std::size_t sg = 0; sg < ns; ++sg )
            {
                if ( !is_first( sg ) ) continue;
                if ( spans[ sg ].empty() )
                    ++m_report.uncovered_segments;
                else if ( !is_chain( spans[ sg ] ) )
                    m_rep.add( mesh_issue_kind::segment_not_covered, static_cast<index_t>( sg ),
                               "the segment edges do not run from one end of the segment to the other" );
            }
        }
    } // namespace

    // First checks surface_triangles against the input, then the mesh against
    // surface_triangles.
    mesh_validation_report validate_mesh( const tet_mesh& mesh, const surface_mesh_view& input, unsigned threads )
    {
        if ( mesh.surface_triangles.empty() && mesh.surface_triangle_groups.empty() &&
             mesh.input_triangle_groups.empty() )
        {
            return mesh_checker( mesh, input, threads, {}, nullptr ).run();
        }
        mesh_validation_report bad;
        reporter rep( bad );
        const std::size_t n = input.coordinates.size() / 3;
        const std::size_t nf = input.triangles.size() / 3;
        if ( mesh.surface_triangles.size() != input.triangles.size() || mesh.surface_triangle_groups.size() != nf ||
             mesh.input_triangle_groups.size() != nf ||
             ( !input.surface_ids.empty() && input.surface_ids.size() != nf ) )
        {
            rep.add( mesh_issue_kind::malformed_arrays, invalid_index,
                     "surface retriangulation arrays are inconsistent" );
            return bad;
        }
        for ( index_t v : input.triangles )
        {
            if ( v >= n )
            {
                rep.add( mesh_issue_kind::malformed_arrays, invalid_index, "input triangle vertex out of range" );
                return bad;
            }
        }
        const point_store s = tetramesh::surface::points_with_planes( input, mesh.coplanar_tolerance );
        if ( const auto issue = validation::check_retriangulation( mesh, input, s, threads ) )
        {
            rep.add( mesh_issue_kind::surface_retriangulation, issue->element, issue->message );
            return bad;
        }
        const std::vector<std::int32_t> ids = tetramesh::surface::group_surface_ids(
            mesh.surface_triangle_groups, mesh.input_triangle_groups, input.surface_ids );
        const surface_mesh_view retriangulated{ input.coordinates, mesh.surface_triangles, ids, input.segments };
        const std::vector<index_t> facet_of = tetramesh::surface::first_triangles( mesh.surface_triangle_groups );
        return mesh_checker( mesh, retriangulated, threads, facet_of, s.shared_planes() ).run();
    }
} // namespace tetramesh
