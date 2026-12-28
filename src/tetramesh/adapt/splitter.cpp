#include "tetramesh/adapt/splitter.hpp"
#include "tetramesh/delaunay/point_editor.hpp"

#include "tetramesh/editing/constraint_table.hpp"
#include "tetramesh/editing/triangle_chart.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <optional>
#include <unordered_map>
#include <vector>

namespace tetramesh::remesh
{
    namespace
    {
        using geometry::point_kind;

        struct long_edge
        {
            double length;
            index_t a, b; // a < b
        };

        class splitter
        {
        public:
            splitter( working_mesh& mesh, const split_options& options, anisotropy_statistics& stats )
                : m_mesh( mesh ), m_options( options ), m_stats( stats ), m_constraints( mesh ), m_points( mesh.tr )
            {
                for ( std::size_t t = 0; t < options.triangle_facets.size(); ++t )
                    m_facet_triangles[ options.triangle_facets[ t ] ].push_back( static_cast<index_t>( t ) );
            }

            // Returns the number of splits.
            std::size_t run();

        private:
            // Longest first; ties by vertices.
            std::vector<long_edge> long_edges() const;
            bool split( index_t u, index_t v );

            // On the segment or the facet of uv, else inside; invalid_index if there is
            // none.
            index_t new_point( index_t u, index_t v, const std::optional<input_segment>& segment );
            index_t add_segment_point( index_t u, index_t v, const input_segment& segment );
            // In the triangle of the facet that contains x.
            index_t add_facet_point( index_t facet, const vec& x );
            // By their third vertex, into m_subfacets.
            void find_subfacets( index_t u, index_t v );
            // Two tetrahedra for each one around the edge, into m_new; false if one is
            // inverted by rounding.
            bool split_ring( index_t u, index_t v, index_t p );
            void update_after( index_t u, index_t v, index_t p, const std::optional<input_segment>& segment );

            struct subfacet
            {
                index_t third;
                index_t facet;
            };

            working_mesh& m_mesh;
            const split_options& m_options;
            anisotropy_statistics& m_stats;
            constraint_table m_constraints;
            delaunay::point_editor m_points;
            std::unordered_map<index_t, std::vector<index_t>> m_facet_triangles;
            std::vector<index_t> m_ring, m_created;
            std::vector<subfacet> m_subfacets;
            std::vector<tetrahedron_vertices> m_new;
            std::vector<std::int32_t> m_regions; // of m_new
        };

        std::vector<long_edge> splitter::long_edges() const
        {
            std::vector<long_edge> out;
            for ( const auto& [ key, region ] : m_mesh.all_edges() )
            {
                const auto [ a, b ] = edge_vertices( key );
                const double l = m_options.target.edge_ratio( m_mesh.position( a ), m_mesh.position( b ), region );
                if ( l > m_options.max_length ) out.push_back( { l, a, b } );
            }
            std::sort( out.begin(), out.end(),
                       []( const long_edge& x, const long_edge& y )
                       {
                           if ( x.length != y.length ) return x.length > y.length;
                           return x.a != y.a ? x.a < y.a : x.b < y.b;
                       } );
            return out;
        }

        std::size_t splitter::run()
        {
            const std::vector<long_edge> edges = long_edges();
            m_stats.long_edges += edges.size();
            std::size_t splits = 0;
            m_options.progress.expect( edges.size() );
            for ( const long_edge& e : edges )
            {
                m_options.progress.advance();
                if ( m_options.max_points != 0 && m_mesh.tr.store().size() >= m_options.max_points )
                {
                    m_stats.point_limit = true;
                    break;
                }
                if ( !m_mesh.tr.has_edge( e.a, e.b ) ) continue;
                if ( split( e.a, e.b ) )
                    ++splits;
                else
                    ++m_stats.rejected_splits;
            }
            return splits;
        }

        bool splitter::split( index_t u, index_t v )
        {
            m_mesh.edge_star( u, v, m_ring );
            find_subfacets( u, v );
            std::optional<input_segment> segment; // a copy: the table changes
            if ( const input_segment* s = m_constraints.find_edge( edge_key( u, v ) ) ) segment = *s;
            const index_t p = new_point( u, v, segment );
            if ( p == invalid_index ) return false;
            if ( !split_ring( u, v, p ) || !m_mesh.tr.insert_by_replacement( p, m_ring, m_new, &m_created ) )
            {
                m_points.remove_last();
                return false;
            }
            update_after( u, v, p, segment );
            ++( segment ? m_stats.split_segment : m_subfacets.empty() ? m_stats.split_interior : m_stats.split_facet );
            return true;
        }

        void splitter::find_subfacets( index_t u, index_t v )
        {
            m_subfacets.clear();
            for ( const index_t t : m_ring )
                for ( const index_t w : opposite_edge( m_mesh.tr.tet( t ).v, u, v ) )
                {
                    const index_t* facet = m_constraints.find_face( support::sorted( { u, v, w } ) );
                    if ( facet != nullptr && std::none_of( m_subfacets.begin(), m_subfacets.end(),
                                                           [ & ]( const subfacet& f )
                                                           {
                                                               return f.third == w;
                                                           } ) )
                        m_subfacets.push_back( { w, *facet } );
                }
        }

        index_t splitter::new_point( index_t u, index_t v, const std::optional<input_segment>& segment )
        {
            if ( segment ) return add_segment_point( u, v, *segment );
            const vec midpoint = scale( add( m_mesh.position( u ), m_mesh.position( v ) ), 0.5 );
            if ( m_subfacets.empty() ) return m_points.add_interior( midpoint );
            // Not expected at an edge that is no constraint.
            const index_t facet = m_subfacets.front().facet;
            for ( const subfacet& f : m_subfacets )
                if ( f.facet != facet ) return invalid_index;
            return add_facet_point( facet, midpoint );
        }

        index_t splitter::add_segment_point( index_t u, index_t v, const input_segment& segment )
        {
            const geometry::point_store& store = m_mesh.tr.store();
            const double a = segment_parameter( store, u, segment ), b = segment_parameter( store, v, segment );
            if ( !std::isfinite( a ) || !std::isfinite( b ) ) return invalid_index;
            const double t = geometry::quantize_lnc_parameter( 0.5 * ( std::min( a, b ) + std::max( a, b ) ) );
            if ( !( t > std::min( a, b ) && t < std::max( a, b ) ) ) return invalid_index;
            return m_points.add_on_segment( segment, t );
        }

        index_t splitter::add_facet_point( index_t facet, const vec& x )
        {
            const auto group = m_facet_triangles.find( facet );
            const std::vector<index_t> triangles =
                group == m_facet_triangles.end() ? std::vector<index_t>{ facet } : group->second;
            for ( const index_t triangle : triangles )
            {
                const auto v = m_options.triangles.subspan( 3 * std::size_t{ triangle }, 3 );
                const triangle_chart chart( m_mesh.position( v[ 0 ] ), m_mesh.position( v[ 1 ] ),
                                            m_mesh.position( v[ 2 ] ) );
                if ( !( chart.det > 0 ) ) continue;
                triangle_parameters p = chart.project( x );
                if ( pull_inside( p ) && geometry::quantize_facet_parameters( p.t, p.s ) )
                    return m_points.add_on_facet( { v[ 0 ], v[ 1 ], v[ 2 ] }, p.t, p.s );
            }
            return invalid_index;
        }

        bool splitter::split_ring( index_t u, index_t v, index_t p )
        {
            m_new.clear();
            m_regions.clear();
            for ( const index_t t : m_ring )
                for ( const index_t gone : { u, v } )
                {
                    const tetrahedron_vertices half = replaced( m_mesh.tr.tet( t ).v, gone, p );
                    if ( is_finite( half ) && !m_mesh.is_positive_rounded( half ) ) return false;
                    m_new.push_back( half );
                    m_regions.push_back( m_mesh.region[ t ] );
                }
            return true;
        }

        void splitter::update_after( index_t u, index_t v, index_t p, const std::optional<input_segment>& segment )
        {
            m_mesh.ensure_slots();
            for ( std::size_t j = 0; j < m_created.size(); ++j ) m_mesh.region[ m_created[ j ] ] = m_regions[ j ];
            for ( const auto& [ w, facet ] : m_subfacets )
            {
                m_constraints.erase_face( support::sorted( { u, v, w } ) );
                m_constraints.set_face( support::sorted( { u, p, w } ), facet );
                m_constraints.set_face( support::sorted( { p, v, w } ), facet );
            }
            if ( segment )
            {
                m_constraints.erase_edge( edge_key( u, v ) );
                m_constraints.set_edge( edge_key( u, p ), *segment );
                m_constraints.set_edge( edge_key( p, v ), *segment );
            }
        }
    } // namespace

    result<std::size_t> split_long_edges( working_mesh& mesh, const split_options& options,
                                          anisotropy_statistics& stats )
    {
        if ( !options.target.has_lengths() )
            return std::unexpected( error{ error_code::invalid_input, "split: a size field or a metric is required" } );
        mesh.ensure_slots();
        return splitter( mesh, options, stats ).run();
    }
} // namespace tetramesh::remesh
