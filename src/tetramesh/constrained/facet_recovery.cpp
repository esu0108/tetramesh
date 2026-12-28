#include "tetramesh/constrained/facet_recovery.hpp"

#include "tetramesh/constrained/constrained_triangulation.hpp"
#include "tetramesh/constrained/facet_table.hpp"
#include "tetramesh/constrained/point_on_constraint.hpp"
#include "tetramesh/constrained/recover_each.hpp"
#include "tetramesh/delaunay/point_editor.hpp"
#include "tetramesh/geometry/point_store.hpp"
#include "tetramesh/geometry/vec3.hpp"
#include "tetramesh/spatial/box_tree.hpp"
#include "tetramesh/support/mesh_maps.hpp"
#include "tetramesh/support/parallel.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace tetramesh::constrained
{
    using delaunay::triangulation;
    using geometry::point3d;
    using geometry::point_store;
    using geometry::sign;

    namespace
    {
        using support::directed_edge_key;
        using support::edge_key;
        using support::sorted;

        // A facet as part of the triangulation.
        struct facet_shape
        {
            std::size_t facet = 0;
            std::vector<index_t> vertices;     // on its border and inside, sorted
            std::vector<std::uint64_t> border; // directed edges with the facet on their left, sorted
            triple corners{};                  // of its largest triangle
            int axis = -1;                     // of a projection
            sign orientation = sign::zero;     // of the triangles in it

            [[nodiscard]] bool has_vertex( index_t v ) const
            {
                return std::binary_search( vertices.begin(), vertices.end(), v );
            }
            [[nodiscard]] bool is_on_border( index_t a, index_t b ) const
            {
                return std::binary_search( border.begin(), border.end(), directed_edge_key( a, b ) ) ||
                       std::binary_search( border.begin(), border.end(), directed_edge_key( b, a ) );
            }
        };

        class missing_facet final : public missing_constraint
        {
        public:
            missing_facet( const point_store& store, const facet_table& table, const facet_shape& shape );

            [[nodiscard]] std::span<const index_t> vertices() const override { return m_shape.vertices; }

            [[nodiscard]] bool crosses( const triple& f ) override
            {
                return pierced_triangle( f[ 0 ], f[ 1 ] ) != invalid_index ||
                       pierced_triangle( f[ 1 ], f[ 2 ] ) != invalid_index ||
                       pierced_triangle( f[ 2 ], f[ 0 ] ) != invalid_index;
            }

            // The triangle of the facet that the edge uv passes through; invalid_index if it does
            // not pass through the inside of the facet.
            [[nodiscard]] index_t pierced_triangle( index_t u, index_t v );

        private:
            sign side( index_t v );
            // above: the side of the facet that u is on. v is on the other one.
            [[nodiscard]] bool passes_through( index_t u, index_t v, sign above, index_t triangle ) const;

            const point_store& m_store;
            const facet_table& m_table;
            const facet_shape& m_shape;
            std::span<const index_t> m_triangles;
            spatial::box_tree m_tree; ///< of the places in m_triangles
            support::flat_hash_map<index_t, sign, support::mix_hash> m_sides;
            support::edge_hash_map<index_t> m_pierced;
        };

        missing_facet::missing_facet( const point_store& store, const facet_table& table, const facet_shape& shape )
            : m_store( store ), m_table( table ), m_shape( shape ), m_triangles( table.triangles_of( shape.facet ) )
        {
            std::vector<geometry::bounding_box> boxes( m_triangles.size() );
            std::vector<index_t> places( m_triangles.size() );
            for ( std::size_t i = 0; i < m_triangles.size(); ++i )
            {
                for ( const index_t v : table.corners( m_triangles[ i ] ) ) boxes[ i ].include( store.approx( v ) );
                places[ i ] = static_cast<index_t>( i );
            }
            m_tree = spatial::box_tree( std::move( places ), boxes );
        }

        sign missing_facet::side( index_t v )
        {
            const auto [ it, is_new ] = m_sides.emplace( v, sign::zero );
            const auto [ a, b, c ] = m_shape.corners;
            if ( is_new ) it->second = geometry::orient3d( m_store, a, b, c, v );
            return it->second;
        }

        index_t missing_facet::pierced_triangle( index_t u, index_t v )
        {
            const sign above = side( u ), below = side( v );
            if ( above == sign::zero || below == sign::zero || above == below ) return invalid_index;
            const auto [ it, is_new ] = m_pierced.emplace( edge_key( u, v ), invalid_index );
            if ( !is_new ) return it->second;
            geometry::bounding_box box;
            box.include( m_store.approx( u ) );
            box.include( m_store.approx( v ) );
            const double plane_error = m_store.has_planes() ? m_store.planes().largest_error() : 0.0;
            box = box.widened( plane_error + std::max( m_store.approx_error( u ), m_store.approx_error( v ) ) );
            index_t found = invalid_index;
            m_tree.traverse(
                [ & ]( const geometry::bounding_box& b )
                {
                    return b.overlaps( box );
                },
                [ & ]( index_t place )
                {
                    if ( passes_through( u, v, above, m_triangles[ place ] ) ) found = m_triangles[ place ];
                    return found == invalid_index;
                } );
            it->second = found;
            return found;
        }

        bool missing_facet::passes_through( index_t u, index_t v, sign above, index_t triangle ) const
        {
            const triple corners = m_table.corners( triangle );
            for ( std::size_t e = 0; e < 3; ++e )
            {
                const index_t a = corners[ e ], b = corners[ ( e + 1 ) % 3 ];
                const sign s = geometry::orient3d( m_store, u, v, a, b );
                if ( s == above || ( s == sign::zero && m_table.chain_at( a, b ) != nullptr ) ) return false;
            }
            return true;
        }

        class facet_recovery
        {
        public:
            facet_recovery( triangulation& tr, const facet_table& table, const segment_recovery_result& segments,
                            const facet_recovery_options& options )
                : m_tr( tr ), m_table( table ), m_segments( segments ), m_options( options ),
                  m_budget( options.max_steiner_points != 0 ? options.max_steiner_points : 8 * table.size() + 1024 ),
                  m_constrained( tr )
            {
            }

            [[nodiscard]] result<facet_recovery_result> run();

        private:
            // Records the facets that are complete, and returns the others.
            [[nodiscard]] std::vector<facet_shape> missing_facets();
            [[nodiscard]] facet_shape shape_of( std::size_t facet ) const;
            // Those of the triangulation that make up the facet; nothing if some are missing.
            [[nodiscard]] std::vector<triple> faces_of( const facet_shape& shape ) const;
            [[nodiscard]] std::vector<triple> faces_of_facet( std::size_t facet ) const;
            void record( std::size_t facet, const std::vector<triple>& faces );
            bool make_by_flips( const facet_shape& shape );
            // Puts a point on the facet.
            bool split( facet_shape& shape );

            triangulation& m_tr;
            const facet_table& m_table;
            const segment_recovery_result& m_segments;
            const facet_recovery_options& m_options;
            std::size_t m_budget;
            constrained_triangulation m_constrained;
            facet_recovery_result m_out;
        };

        result<facet_recovery_result> facet_recovery::run()
        {
            m_out.statistics.facets = m_table.size();
            std::vector<facet_shape> missing = missing_facets();
            m_out.statistics.initially_missing = missing.size();
            if ( missing.empty() ) return std::move( m_out );

            for ( const segment_chain& chain : m_segments.chains )
                for ( std::size_t k = 0; k + 1 < chain.vertices.size(); ++k )
                    m_constrained.keep_edge( chain.vertices[ k ], chain.vertices[ k + 1 ] );
            for ( const triple& f : m_out.faces ) m_constrained.keep_face( f );
            missing = recover_each(
                std::move( missing ),
                [ this ]( const facet_shape& shape )
                {
                    return make_by_flips( shape );
                },
                [ this ]( facet_shape& shape )
                {
                    return split( shape );
                },
                m_options.progress );
            if ( !missing.empty() )
            {
                std::vector<index_t> names;
                for ( const facet_shape& shape : missing ) names.push_back( m_table.name( shape.facet ) );
                return not_recovered( failure_stage::facet_recovery, "facet", std::move( names ), 1,
                                      m_out.statistics.steiner_points == m_budget );
            }
            return std::move( m_out );
        }

        std::vector<facet_shape> facet_recovery::missing_facets()
        {
            std::vector<std::vector<triple>> present( m_table.size() );
            support::parallel_for( present.size(), 256, m_options.threads,
                                   [ & ]( std::size_t begin, std::size_t end )
                                   {
                                       for ( std::size_t p = begin; p < end; ++p ) present[ p ] = faces_of_facet( p );
                                   } );
            std::vector<facet_shape> missing;
            for ( std::size_t p = 0; p < present.size(); ++p )
                if ( present[ p ].empty() )
                    missing.push_back( shape_of( p ) );
                else
                    record( p, present[ p ] );
            return missing;
        }

        std::vector<triple> facet_recovery::faces_of_facet( std::size_t facet ) const
        {
            const std::span<const index_t> triangles = m_table.triangles_of( facet );
            if ( triangles.size() == 1 )
            {
                const auto is_unsplit = [ this ]( index_t a, index_t b )
                {
                    return m_table.chain_at( a, b )->vertices.size() == 2;
                };
                // Most facets.
                const auto [ a, b, c ] = m_table.corners( triangles[ 0 ] );
                if ( is_unsplit( a, b ) && is_unsplit( b, c ) && is_unsplit( c, a ) )
                    return m_tr.has_face( a, b, c ) ? std::vector{ sorted( { a, b, c } ) } : std::vector<triple>{};
            }
            return faces_of( shape_of( facet ) );
        }

        facet_shape facet_recovery::shape_of( std::size_t facet ) const
        {
            facet_shape shape;
            shape.facet = facet;
            const point_store& store = m_tr.store();
            double largest = -1;
            for ( const index_t t : m_table.triangles_of( facet ) )
            {
                const triple corners = m_table.corners( t );
                shape.vertices.insert( shape.vertices.end(), corners.begin(), corners.end() );
                const auto [ a, b, c ] = corners;
                if ( const double area = geometry::length(
                         geometry::triangle_normal( store.approx( a ), store.approx( b ), store.approx( c ) ) );
                     area > largest )
                {
                    largest = area;
                    shape.corners = corners;
                }
                for ( std::size_t e = 0; e < 3; ++e )
                {
                    const segment_chain* chain = m_table.chain_at( corners[ e ], corners[ ( e + 1 ) % 3 ] );
                    if ( chain == nullptr ) continue;
                    const std::vector<index_t>& on_it = chain->vertices;
                    shape.vertices.insert( shape.vertices.end(), on_it.begin(), on_it.end() );
                    const bool forward = on_it.front() == corners[ e ];
                    for ( std::size_t k = 0; k + 1 < on_it.size(); ++k )
                        shape.border.push_back( forward ? directed_edge_key( on_it[ k ], on_it[ k + 1 ] )
                                                        : directed_edge_key( on_it[ k + 1 ], on_it[ k ] ) );
                }
            }
            std::sort( shape.vertices.begin(), shape.vertices.end() );
            shape.vertices.erase( std::unique( shape.vertices.begin(), shape.vertices.end() ), shape.vertices.end() );
            std::sort( shape.border.begin(), shape.border.end() );
            const auto [ a, b, c ] = shape.corners;
            shape.axis = geometry::projection_axis( store, a, b, c );
            shape.orientation = geometry::orient2d_dropped( store, a, b, c, shape.axis );
            return shape;
        }

        std::vector<triple> facet_recovery::faces_of( const facet_shape& shape ) const
        {
            // The faces between its vertices, by their directed edges: the third vertex.
            support::edge_hash_map<index_t> third;
            std::vector<index_t> star;
            for ( const index_t u : shape.vertices )
            {
                m_tr.star( u, star );
                for ( const index_t t : star )
                    for ( std::size_t i = 0; i < 4; ++i )
                    {
                        triple f = sorted( support::inward_face( m_tr.tet( t ).v, i ) );
                        // Found at each of its vertices: taken at the first.
                        if ( f[ 0 ] != u || !shape.has_vertex( f[ 1 ] ) || !shape.has_vertex( f[ 2 ] ) ) continue;
                        const sign s = geometry::orient2d_dropped( m_tr.store(), f[ 0 ], f[ 1 ], f[ 2 ], shape.axis );
                        if ( s == sign::zero ) continue;
                        if ( s != shape.orientation ) f = support::reversed( f );
                        for ( std::size_t e = 0; e < 3; ++e )
                            third.emplace( directed_edge_key( f[ e ], f[ ( e + 1 ) % 3 ] ), f[ ( e + 2 ) % 3 ] );
                    }
            }
            // From the border inward: the others are beside the facet.
            std::vector<triple> faces;
            std::vector<std::uint64_t> open = shape.border;
            while ( !open.empty() )
            {
                const auto [ u, v ] = support::edge_vertices( open.back() );
                const auto it = third.find( open.back() );
                open.pop_back();
                if ( it == third.end() ) return {};
                const index_t w = it->second;
                if ( w == invalid_index ) continue; // taken already
                faces.push_back( sorted( { u, v, w } ) );
                const triple f{ u, v, w };
                for ( std::size_t e = 0; e < 3; ++e )
                {
                    const index_t a = f[ e ], b = f[ ( e + 1 ) % 3 ];
                    third.at( directed_edge_key( a, b ) ) = invalid_index;
                    if ( !shape.is_on_border( a, b ) ) open.push_back( directed_edge_key( b, a ) );
                }
            }
            return faces;
        }

        void facet_recovery::record( std::size_t facet, const std::vector<triple>& faces )
        {
            m_out.faces.insert( m_out.faces.end(), faces.begin(), faces.end() );
            m_out.face_facet.insert( m_out.face_facet.end(), faces.size(), m_table.name( facet ) );
        }

        bool facet_recovery::make_by_flips( const facet_shape& shape )
        {
            missing_facet missing( m_tr.store(), m_table, shape );
            if ( !m_constrained.remove_crossed_faces( missing ) ) return false;
            const std::vector<triple> faces = faces_of( shape );
            record( shape.facet, faces );
            for ( const triple& f : faces ) m_constrained.keep_face( f );
            m_constrained.restore_delaunay();
            return !faces.empty();
        }

        bool facet_recovery::split( facet_shape& shape )
        {
            if ( m_out.statistics.steiner_points == m_budget ) return false;
            const point_store& store = m_tr.store();
            missing_facet missing( store, m_table, shape );
            std::vector<crossing<2>> crossings; // where the edges of the faces pierce it
            for ( const tetrahedron_face& face : m_constrained.crossed_faces( missing ) )
            {
                const triple f = support::inward_face( m_tr.tet( face.t ).v, face.i );
                for ( std::size_t e = 0; e < 3; ++e )
                {
                    const index_t p = f[ e ], q = f[ ( e + 1 ) % 3 ];
                    const index_t triangle = missing.pierced_triangle( p, q );
                    if ( triangle == invalid_index ) continue;
                    // a + x u + y v is on the line from p in the direction d.
                    const auto [ a, b, c ] = m_table.corners( triangle );
                    const point3d origin = store.approx( a );
                    const point3d u = geometry::sub( store.approx( b ), origin );
                    const point3d v = geometry::sub( store.approx( c ), origin );
                    const point3d d = geometry::sub( store.approx( q ), store.approx( p ) );
                    const point3d moment = geometry::cross( d, geometry::sub( store.approx( p ), origin ) );
                    const double scale = geometry::dot( d, geometry::cross( u, v ) );
                    crossing<2> at{
                        { geometry::dot( moment, v ) / scale, -geometry::dot( moment, u ) / scale }, face, triangle };
                    // Not on an edge between two triangles.
                    if ( geometry::quantize_facet_parameters( at.at[ 0 ], at.at[ 1 ] ) ) crossings.push_back( at );
                }
            }
            const auto depth = []( const std::array<double, 2>& at )
            {
                return std::min( { at[ 0 ], at[ 1 ], 1 - at[ 0 ] - at[ 1 ] } );
            };
            const auto add = [ & ]( const crossing<2>& c )
            {
                return delaunay::point_editor( m_tr ).add_on_facet( m_table.corners( c.triangle ), c.at[ 0 ],
                                                                    c.at[ 1 ] );
            };
            const index_t w = put_point_on<2>( m_constrained, crossings, geometry::lnc_parameter_step, depth, add );
            if ( w == invalid_index ) return false;
            shape.vertices.push_back( w ); // the largest index
            m_constrained.restore_delaunay();
            ++m_out.statistics.steiner_points;
            return true;
        }
    } // namespace

    result<facet_recovery_result> recover_facets( triangulation& tr, std::span<const index_t> triangles,
                                                  std::span<const index_t> facet_of_triangle,
                                                  const segment_recovery_result& segments,
                                                  const facet_recovery_options& options )
    {
        const facet_table table( triangles, facet_of_triangle, segments.chains );
        if ( !table.are_closed() )
            return std::unexpected(
                error{ error_code::invalid_input, "recover_facets: an edge on the border of a facet has no segment" } );
        return facet_recovery( tr, table, segments, options ).run();
    }
} // namespace tetramesh::constrained
