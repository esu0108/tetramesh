#include "tetramesh/constrained/facet_recovery.hpp"

#include "tetramesh/delaunay/sos.hpp"
#include "tetramesh/geometry/point_store.hpp"
#include "tetramesh/support/mesh_maps.hpp"
#include "tetramesh/support/parallel.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <span>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace tetramesh::constrained
{
    using delaunay::infinite_vertex;
    using delaunay::triangulation;
    using geometry::point_store;
    using geometry::sign;

    namespace
    {
        using support::edge_key;
        using support::oriented_key;
        using support::reversed;
        using support::sorted;
        using support::triple;
        using support::triple_hash;
        using triple_set = std::unordered_set<triple, triple_hash>;

        // Position of vertices and edges relative to one facet.
        class facet_cavity
        {
        public:
            facet_cavity( const triangulation& tr, const triple& corners, const std::vector<index_t>& chain_vertices )
                : m_tr( tr ), m_store( tr.store() ), m_corners( corners ),
                  m_chain( chain_vertices.begin(), chain_vertices.end() )
            {
            }

            int side( index_t v )
            {
                auto it = m_side.find( v );
                if ( it != m_side.end() ) return it->second;
                const int s = static_cast<int>(
                    geometry::orient3d( m_store, m_corners[ 0 ], m_corners[ 1 ], m_corners[ 2 ], v ) );
                m_side.emplace( v, s );
                return s;
            }

            // p-q crosses the interior of the facet.
            bool pierces( index_t p, index_t q )
            {
                if ( p == infinite_vertex || q == infinite_vertex ) return false;
                if ( side( p ) * side( q ) >= 0 ) return false;
                const auto& c = m_corners;
                const sign s0 = geometry::orient3d( m_store, p, q, c[ 0 ], c[ 1 ] );
                const sign s1 = geometry::orient3d( m_store, p, q, c[ 1 ], c[ 2 ] );
                const sign s2 = geometry::orient3d( m_store, p, q, c[ 2 ], c[ 0 ] );
                return s0 != sign::zero && s0 == s1 && s1 == s2;
            }

            bool crosses( index_t t )
            {
                if ( m_tr.is_ghost( t ) ) return false;
                const auto& v = m_tr.tet( t ).v;
                for ( std::size_t i = 0; i < 4; ++i )
                    for ( std::size_t j = i + 1; j < 4; ++j )
                        if ( pierces( v[ i ], v[ j ] ) ) return true;
                return false;
            }

            bool is_chain_vertex( index_t v ) const { return m_chain.count( v ) != 0; }

            const triangulation& m_tr;
            const point_store& m_store;
            triple m_corners;
            std::unordered_set<index_t> m_chain;
            std::unordered_map<index_t, int> m_side;
        };

        // Tetrahedra that fill one half of a cavity.
        struct fill_result
        {
            bool ok = false;
            std::vector<std::array<index_t, 4>> tets;
            std::vector<triple> plane_faces; // created on the facet plane
        };

        // p-q crosses the interior of t. Degenerate contacts are left to the exact check
        // of replace_tetrahedra().
        bool segment_crosses_triangle( const point_store& s, index_t p, index_t q, const triple& t )
        {
            const sign sp = geometry::orient3d( s, t[ 0 ], t[ 1 ], t[ 2 ], p );
            const sign sq = geometry::orient3d( s, t[ 0 ], t[ 1 ], t[ 2 ], q );
            if ( sp == sign::zero || sq == sign::zero || sp == sq ) return false;
            const sign s0 = geometry::orient3d( s, p, q, t[ 0 ], t[ 1 ] );
            const sign s1 = geometry::orient3d( s, p, q, t[ 1 ], t[ 2 ] );
            const sign s2 = geometry::orient3d( s, p, q, t[ 2 ], t[ 0 ] );
            return s0 != sign::zero && s0 == s1 && s1 == s2;
        }

        // Tetrahedron ( f, w ) crosses none of the walls.
        bool clear_of_walls( const point_store& s, const triple& f, index_t w, const std::vector<triple>& walls )
        {
            const std::array<index_t, 4> v{ f[ 0 ], f[ 1 ], f[ 2 ], w };
            for ( const triple& wall : walls )
            {
                for ( std::size_t i = 0; i < 4; ++i )
                    for ( std::size_t j = i + 1; j < 4; ++j )
                        if ( segment_crosses_triangle( s, v[ i ], v[ j ], wall ) ) return false;
                for ( std::size_t i = 0; i < 4; ++i )
                {
                    const triple face = support::inward_face( v, i );
                    for ( std::size_t e = 0; e < 3; ++e )
                        if ( segment_crosses_triangle( s, wall[ e ], wall[ ( e + 1 ) % 3 ], face ) ) return false;
                }
            }
            return true;
        }

        // The vertex in front of f, visible past the walls, whose circumsphere with f
        // contains no other such vertex. Repeated until stable, because visibility
        // depends on the current choice, or until every candidate had its turn: signs within
        // a tolerance can prefer each of them to another.
        index_t delaunay_apex( const point_store& s, const triple& f, const std::vector<index_t>& candidates,
                               const std::vector<triple>& walls = {} )
        {
            index_t best = invalid_index;
            thread_local std::vector<char> in_front;
            in_front.assign( candidates.size(), 0 );
            for ( std::size_t k = 0; k < candidates.size(); ++k )
            {
                const index_t w = candidates[ k ];
                if ( w == f[ 0 ] || w == f[ 1 ] || w == f[ 2 ] ) continue;
                in_front[ k ] = geometry::orient3d( s, f[ 0 ], f[ 1 ], f[ 2 ], w ) == sign::positive;
            }
            bool changed = true;
            for ( std::size_t pass = 0; changed && pass <= candidates.size(); ++pass )
            {
                changed = false;
                for ( std::size_t k = 0; k < candidates.size(); ++k )
                {
                    const index_t w = candidates[ k ];
                    if ( !in_front[ k ] || w == best ) continue;
                    if ( best != invalid_index &&
                         delaunay::insphere_sos( s, f[ 0 ], f[ 1 ], f[ 2 ], best, w ) != sign::positive )
                        continue;
                    if ( !walls.empty() && !clear_of_walls( s, f, w, walls ) ) continue;
                    best = w;
                    changed = true;
                }
            }
            return best;
        }

        fill_result fill_half( facet_cavity& fc, const std::vector<triple>& front_init,
                               const std::vector<index_t>& candidates, bool first_half,
                               const std::vector<triple>& walls )
        {
            fill_result out;
            const point_store& s = fc.m_store;
            triple_set front; // oriented keys; the region to fill is on the positive side
            std::vector<triple> work;
            for ( const triple& f : front_init )
            {
                const triple k = oriented_key( f );
                if ( !front.insert( k ).second ) return out;
                work.push_back( k );
            }
            const std::size_t limit = 64 * candidates.size() * candidates.size() + 1024;
            while ( !work.empty() )
            {
                const triple f = work.back();
                work.pop_back();
                if ( front.erase( f ) == 0 ) continue;
                const index_t w = delaunay_apex( s, f, candidates, walls );
                if ( w == invalid_index ) return out;
                const std::array<index_t, 4> tet{ f[ 0 ], f[ 1 ], f[ 2 ], w };
                out.tets.push_back( tet );
                if ( out.tets.size() > limit ) return out;
                for ( std::size_t i = 0; i < 3; ++i )
                {
                    const triple g = support::inward_face( tet, i );
                    if ( front.erase( oriented_key( g ) ) != 0 ) continue; // closes a face in front
                    const triple back = oriented_key( reversed( g ) );
                    if ( front.count( back ) != 0 ) return out; // on a side that is filled already
                    const bool on_plane = fc.side( g[ 0 ] ) == 0 && fc.side( g[ 1 ] ) == 0 && fc.side( g[ 2 ] ) == 0;
                    if ( on_plane )
                    {
                        if ( !first_half ) return out;
                        out.plane_faces.push_back( reversed( g ) );
                        continue;
                    }
                    front.insert( back );
                    work.push_back( back );
                }
            }
            out.ok = true;
            return out;
        }

        // No vertex of the half is inside the sphere through the face and its apex.
        bool locally_delaunay( const point_store& s, const triple& f, const std::vector<index_t>& candidates,
                               const std::vector<triple>& walls )
        {
            const index_t w = delaunay_apex( s, f, candidates, walls );
            if ( w == invalid_index ) return false;
            for ( index_t v : candidates )
            {
                if ( v == f[ 0 ] || v == f[ 1 ] || v == f[ 2 ] || v == w ) continue;
                if ( geometry::orient3d( s, f[ 0 ], f[ 1 ], f[ 2 ], v ) != sign::negative ) continue;
                if ( delaunay::insphere_sos( s, f[ 0 ], f[ 1 ], f[ 2 ], w, v ) == sign::positive ) return false;
            }
            return true;
        }

        struct side_range
        {
            int lo = 1, hi = -1;
            [[nodiscard]] bool crosses() const { return lo < 0 && hi > 0; }
        };

        class facet_recovery
        {
        public:
            facet_recovery( triangulation& tr, std::span<const index_t> triangles,
                            const segment_recovery_result& segments, const facet_recovery_options& options );

            result<facet_recovery_result> run();

        private:
            // An input triangle and the vertices on its three sides.
            struct facet
            {
                index_t id = 0;
                triple corners{};
                std::vector<index_t> chain; // sorted

                // A triangulated facet with n vertices has n - 2 faces.
                [[nodiscard]] bool is_complete( const std::vector<triple>& faces ) const
                {
                    return faces.size() + 2 == chain.size();
                }
            };
            struct boundary_face
            {
                triple f;
                index_t outer;
            };
            struct half
            {
                std::vector<boundary_face> boundary;
                std::vector<index_t> vertices;
                std::vector<triple> walls; // faces of earlier facets inside the cavity, in both orientations
                [[nodiscard]] std::vector<triple> front() const
                {
                    std::vector<triple> f = walls;
                    for ( const auto& b : boundary ) f.push_back( b.f );
                    return f;
                }
            };
            struct cavity
            {
                facet_cavity plane;
                std::vector<index_t> tets;
                std::unordered_set<index_t> in;
            };

            // Fills m_present.
            void find_present_facets();
            [[nodiscard]] bool is_present( std::size_t fi ) const;
            result<void> recover( std::size_t fi );
            [[nodiscard]] result<facet> make_facet( std::size_t fi ) const;
            [[nodiscard]] std::vector<triple> present_faces( const facet& fc ) const;
            void record( index_t facet_id, const triple& f );
            void collect( const facet& fc, cavity& cav );
            std::string retriangulate( cavity& cav );
            std::string split( cavity& cav, std::array<half, 2>& halves ) const;
            std::size_t expand( cavity& cav, const half& h, bool above ) const;
            [[nodiscard]] std::string lost_constraint( const cavity& cav,
                                                       const std::vector<std::array<index_t, 4>>& new_tets ) const;
            [[nodiscard]] error failure_report();

            triangulation& m_tr;
            std::span<const index_t> m_triangles;
            const segment_recovery_result& m_segments;
            const facet_recovery_options& m_options;
            facet_recovery_result m_out;
            support::edge_hash_map<std::size_t> m_chain_of_edge;
            support::edge_hash_set m_constraint_edges;
            support::face_hash_set m_constraint_faces;
            std::vector<std::vector<triple>> m_present; ///< per facet: its faces if it was complete at first
            std::vector<char> m_changed;                ///< per vertex: a tetrahedron at it was replaced
            std::vector<std::string> m_failures;
            std::vector<index_t> m_failed_facets;
            std::vector<index_t> m_star;
        };

        facet_recovery::facet_recovery( triangulation& tr, std::span<const index_t> triangles,
                                        const segment_recovery_result& segments, const facet_recovery_options& options )
            : m_tr( tr ), m_triangles( triangles ), m_segments( segments ), m_options( options )
        {
            m_chain_of_edge.reserve( segments.chains.size() );
            for ( std::size_t i = 0; i < segments.chains.size(); ++i )
            {
                const auto& ch = segments.chains[ i ];
                m_chain_of_edge.emplace( edge_key( ch.seg.a, ch.seg.b ), i );
                for ( std::size_t k = 0; k + 1 < ch.vertices.size(); ++k )
                    m_constraint_edges.insert( edge_key( ch.vertices[ k ], ch.vertices[ k + 1 ] ) );
            }
            m_constraint_faces.reserve( triangles.size() / 3 );
        }

        result<facet_recovery_result> facet_recovery::run()
        {
            m_out.statistics.facets = m_triangles.size() / 3;
            m_options.progress.expect( m_out.statistics.facets );
            find_present_facets();
            for ( std::size_t fi = 0; fi < m_out.statistics.facets; ++fi )
            {
                m_options.progress.advance();
                if ( auto r = recover( fi ); !r ) return r.error();
            }
            if ( !m_failures.empty() ) return failure_report();
            return std::move( m_out );
        }

        void facet_recovery::find_present_facets()
        {
            m_present.resize( m_out.statistics.facets );
            m_changed.assign( m_tr.store().size(), 0 );
            support::parallel_for( m_present.size(), 256, m_options.threads,
                                   [ & ]( std::size_t begin, std::size_t end )
                                   {
                                       for ( std::size_t fi = begin; fi < end; ++fi )
                                       {
                                           const auto fc = make_facet( fi );
                                           if ( !fc ) continue; // reported by recover()
                                           std::vector<triple> faces = present_faces( *fc );
                                           if ( fc->is_complete( faces ) ) m_present[ fi ] = std::move( faces );
                                       }
                                   } );
        }

        // Only a change at the vertices of a face can remove it.
        bool facet_recovery::is_present( std::size_t fi ) const
        {
            const auto unchanged = [ this ]( const triple& f )
            {
                return !m_changed[ f[ 0 ] ] && !m_changed[ f[ 1 ] ] && !m_changed[ f[ 2 ] ];
            };
            return !m_present[ fi ].empty() && std::all_of( m_present[ fi ].begin(), m_present[ fi ].end(), unchanged );
        }

        // Makes the faces of the facet, if they are missing.
        result<void> facet_recovery::recover( std::size_t fi )
        {
            // Most facets are.
            if ( is_present( fi ) )
            {
                for ( const triple& f : m_present[ fi ] ) record( static_cast<index_t>( fi ), f );
                return {};
            }
            auto made = make_facet( fi );
            if ( !made ) return made.error();
            const facet& fc = *made;
            std::vector<triple> faces = present_faces( fc );
            if ( !fc.is_complete( faces ) )
            {
                ++m_out.statistics.initially_missing;
                cavity cav{ facet_cavity( m_tr, fc.corners, fc.chain ), {}, {} };
                collect( fc, cav );
                if ( cav.tets.empty() )
                    return error{ error_code::internal_error, "recover_facets: facet " + std::to_string( fi ) +
                                                                  " is missing but no edge pierces it" };
                if ( const std::string failure = retriangulate( cav ); !failure.empty() )
                {
                    m_failures.push_back( "facet " + std::to_string( fi ) + " (" + failure + ")" );
                    if ( m_failed_facets.size() < 1000 ) m_failed_facets.push_back( fc.id );
                    return {};
                }
                faces = present_faces( fc );
                if ( !fc.is_complete( faces ) )
                    return error{ error_code::internal_error, "recover_facets: facet " + std::to_string( fi ) +
                                                                  " still missing after retriangulation" };
            }
            for ( const triple& f : faces ) record( fc.id, f );
            return {};
        }

        result<facet_recovery::facet> facet_recovery::make_facet( std::size_t fi ) const
        {
            facet fc;
            fc.id = static_cast<index_t>( fi );
            fc.corners = { m_triangles[ 3 * fi ], m_triangles[ 3 * fi + 1 ], m_triangles[ 3 * fi + 2 ] };
            for ( std::size_t e = 0; e < 3; ++e )
            {
                const auto it = m_chain_of_edge.find( edge_key( fc.corners[ e ], fc.corners[ ( e + 1 ) % 3 ] ) );
                if ( it == m_chain_of_edge.end() )
                    return error{ error_code::invalid_input, "recover_facets: a triangle edge has no segment chain" };
                const auto& vs = m_segments.chains[ it->second ].vertices;
                fc.chain.insert( fc.chain.end(), vs.begin(), vs.end() );
            }
            std::sort( fc.chain.begin(), fc.chain.end() );
            fc.chain.erase( std::unique( fc.chain.begin(), fc.chain.end() ), fc.chain.end() );
            return fc;
        }

        // The faces among the vertices of the chain.
        std::vector<triple> facet_recovery::present_faces( const facet& fc ) const
        {
            const auto& chain = fc.chain;
            // Most facets are unsplit.
            if ( chain.size() == 3 )
            {
                if ( !m_tr.has_face( chain[ 0 ], chain[ 1 ], chain[ 2 ] ) ) return {};
                return { { chain[ 0 ], chain[ 1 ], chain[ 2 ] } };
            }
            const auto on_chain = [ & ]( index_t v )
            {
                return std::binary_search( chain.begin(), chain.end(), v );
            };
            std::vector<triple> faces;
            std::vector<index_t> star;
            for ( const index_t u : chain )
            {
                m_tr.star( u, star );
                for ( const index_t t : star )
                    for ( std::size_t i = 0; i < 4; ++i )
                    {
                        const triple f = sorted( support::inward_face( m_tr.tet( t ).v, i ) );
                        // Found at each of its vertices: taken at the first.
                        if ( f[ 0 ] == u && on_chain( f[ 1 ] ) && on_chain( f[ 2 ] ) ) faces.push_back( f );
                    }
            }
            std::sort( faces.begin(), faces.end() );
            faces.erase( std::unique( faces.begin(), faces.end() ), faces.end() );
            return faces;
        }

        void facet_recovery::record( index_t facet_id, const triple& f )
        {
            m_out.faces.push_back( f );
            m_out.face_facet.push_back( facet_id );
            m_constraint_faces.insert( f );
        }

        // The tetrahedra with an edge that pierces the facet.
        void facet_recovery::collect( const facet& fc, cavity& cav )
        {
            std::vector<index_t> stack;
            const auto visit = [ & ]( index_t t )
            {
                if ( cav.in.count( t ) || !cav.plane.crosses( t ) ) return;
                cav.in.insert( t );
                stack.push_back( t );
            };
            for ( index_t u : fc.chain )
            {
                m_tr.star( u, m_star );
                for ( index_t t : m_star ) visit( t );
            }
            while ( !stack.empty() )
            {
                const index_t t = stack.back();
                stack.pop_back();
                cav.tets.push_back( t );
                for ( index_t a : m_tr.tet( t ).adj ) visit( a >> 2 );
            }
        }

        // Refills the cavity with tetrahedra that have the facet between them. Returns
        // why that is not possible, or an empty string.
        std::string facet_recovery::retriangulate( cavity& cav )
        {
            auto& st = m_out.statistics;
            for ( std::size_t round = 0; round <= m_options.max_expansions_per_facet; ++round )
            {
                std::array<half, 2> halves; // above and below the plane
                if ( std::string failure = split( cav, halves ); !failure.empty() ) return failure;
                fill_result above =
                    fill_half( cav.plane, halves[ 0 ].front(), halves[ 0 ].vertices, true, halves[ 0 ].walls );
                fill_result below;
                if ( above.ok )
                {
                    std::vector<triple> front = halves[ 1 ].front();
                    front.insert( front.end(), above.plane_faces.begin(), above.plane_faces.end() );
                    below = fill_half( cav.plane, front, halves[ 1 ].vertices, false, halves[ 1 ].walls );
                }
                if ( !above.ok || !below.ok )
                {
                    const std::size_t added = expand( cav, halves[ above.ok ? 1 : 0 ], !above.ok );
                    st.expansions += added;
                    if ( added == 0 )
                        return "cavity cannot be expanded within its half (gift-wrapping fallback not implemented)";
                    continue;
                }
                std::vector<std::array<index_t, 4>> new_tets = std::move( above.tets );
                new_tets.insert( new_tets.end(), below.tets.begin(), below.tets.end() );
                if ( std::string failure = lost_constraint( cav, new_tets ); !failure.empty() ) return failure;
                if ( auto r = m_tr.replace_tetrahedra( cav.tets, new_tets ); !r )
                    return "retriangulation rejected (" + r.error().message + ")";
                for ( const auto& tet : new_tets )
                    for ( const index_t v : tet )
                        if ( v != infinite_vertex ) m_changed[ v ] = 1;
                st.max_cavity_tetrahedra = std::max( st.max_cavity_tetrahedra, cav.tets.size() );
                ++st.cavities;
                if ( !halves[ 0 ].walls.empty() || !halves[ 1 ].walls.empty() ) ++st.cavities_with_walls;
                return {};
            }
            return "expansion limit reached";
        }

        // Returns why it is not possible, or an empty string.
        std::string facet_recovery::split( cavity& cav, std::array<half, 2>& halves ) const
        {
            facet_cavity& plane = cav.plane;
            std::unordered_set<index_t> vertices;
            for ( index_t t : cav.tets )
            {
                const auto& tt = m_tr.tet( t );
                for ( std::size_t i = 0; i < 4; ++i )
                {
                    const index_t opposite = tt.v[ i ];
                    vertices.insert( opposite );
                    const index_t nb = tt.neighbor( i );
                    const triple f = support::inward_face( tt.v, i );
                    const bool inner = cav.in.count( nb ) != 0;
                    if ( inner && !m_constraint_faces.contains( sorted( f ) ) ) continue;
                    side_range r;
                    for ( index_t x : f )
                    {
                        r.lo = std::min( r.lo, plane.side( x ) );
                        r.hi = std::max( r.hi, plane.side( x ) );
                    }
                    if ( r.crosses() )
                        return inner ? "an earlier facet crosses the facet plane inside the cavity"
                                     : "cavity boundary crosses the facet plane";
                    if ( inner )
                    {
                        halves[ r.hi > 0 ? 0 : 1 ].walls.push_back( f );
                        continue;
                    }
                    // A face in the plane belongs to the half of its tetrahedron.
                    const bool above = r.hi > 0 || ( r.lo == 0 && plane.side( opposite ) > 0 );
                    halves[ above ? 0 : 1 ].boundary.push_back( { f, nb } );
                }
            }
            for ( index_t v : vertices )
            {
                if ( plane.side( v ) >= 0 ) halves[ 0 ].vertices.push_back( v );
                if ( plane.side( v ) <= 0 ) halves[ 1 ].vertices.push_back( v );
            }
            for ( half& h : halves ) std::sort( h.vertices.begin(), h.vertices.end() );
            return {};
        }

        // Adds the tetrahedra beyond boundary faces that are not locally Delaunay;
        // returns how many.
        std::size_t facet_recovery::expand( cavity& cav, const half& h, bool above ) const
        {
            facet_cavity& plane = cav.plane;
            const auto on_side = [ & ]( index_t x )
            {
                const int s = plane.side( x );
                return s == 0 ? plane.is_chain_vertex( x ) : ( s > 0 ) == above;
            };
            std::size_t added = 0;
            for ( const auto& b : h.boundary )
            {
                if ( locally_delaunay( plane.m_store, b.f, h.vertices, h.walls ) ) continue;
                if ( m_tr.is_ghost( b.outer ) || cav.in.count( b.outer ) ) continue;
                const auto& v = m_tr.tet( b.outer ).v;
                if ( !std::all_of( v.begin(), v.end(), on_side ) ) continue;
                cav.in.insert( b.outer );
                cav.tets.push_back( b.outer );
                ++added;
            }
            return added;
        }

        // Which kind of earlier constraint the new tetrahedra would lose, or an empty
        // string.
        std::string facet_recovery::lost_constraint( const cavity& cav,
                                                     const std::vector<std::array<index_t, 4>>& new_tets ) const
        {
            triple_set new_faces;
            std::unordered_set<std::uint64_t> new_edges;
            for ( const auto& t : new_tets )
            {
                for ( std::size_t i = 0; i < 4; ++i ) new_faces.insert( sorted( support::inward_face( t, i ) ) );
                for ( std::size_t i = 0; i < 4; ++i )
                    for ( std::size_t j = i + 1; j < 4; ++j ) new_edges.insert( edge_key( t[ i ], t[ j ] ) );
            }
            for ( index_t t : cav.tets )
            {
                const auto& v = m_tr.tet( t ).v;
                for ( std::size_t i = 0; i < 4; ++i )
                {
                    const triple f = sorted( support::inward_face( v, i ) );
                    if ( m_constraint_faces.contains( f ) && !new_faces.count( f ) )
                        return "would remove a face of an earlier facet";
                    for ( std::size_t j = i + 1; j < 4; ++j )
                    {
                        const auto k = edge_key( v[ i ], v[ j ] );
                        if ( m_constraint_edges.contains( k ) && !new_edges.count( k ) )
                            return "would remove a segment edge";
                    }
                }
            }
            return {};
        }

        error facet_recovery::failure_report()
        {
            std::string msg = std::to_string( m_failures.size() ) + " facet(s) not recovered: ";
            for ( std::size_t i = 0; i < m_failures.size() && i < 10; ++i ) msg += ( i ? ", " : "" ) + m_failures[ i ];
            if ( m_failures.size() > 10 ) msg += ", ...";
            return error{ error_code::boundary_recovery_failure, std::move( msg ), failure_stage::facet_recovery,
                          std::move( m_failed_facets ) };
        }
    } // namespace

    result<facet_recovery_result> recover_facets( triangulation& tr, std::span<const index_t> triangles,
                                                  const segment_recovery_result& segments,
                                                  const facet_recovery_options& options )
    {
        return facet_recovery( tr, triangles, segments, options ).run();
    }
} // namespace tetramesh::constrained
