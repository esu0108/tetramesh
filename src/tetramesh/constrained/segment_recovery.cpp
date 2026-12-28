#include "tetramesh/constrained/segment_recovery.hpp"

#include "tetramesh/constrained/constrained_triangulation.hpp"
#include "tetramesh/constrained/point_on_constraint.hpp"
#include "tetramesh/constrained/recover_each.hpp"
#include "tetramesh/delaunay/point_editor.hpp"
#include "tetramesh/geometry/point_store.hpp"
#include "tetramesh/geometry/vec3.hpp"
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
    using geometry::point3d;
    using geometry::point_store;
    using geometry::sign;

    namespace
    {
        class missing_segment final : public missing_constraint
        {
        public:
            missing_segment( const point_store& store, index_t a, index_t b ) : m_store( store ), m_a( a ), m_b( b ) {}

            [[nodiscard]] std::span<const index_t> vertices() const override { return { &m_a, 1 }; }

            [[nodiscard]] bool crosses( const triple& f ) override
            {
                if ( std::any_of( f.begin(), f.end(),
                                  [ this ]( index_t v )
                                  {
                                      return v == m_a || v == m_b;
                                  } ) )
                    return false;
                const std::array<int, 3> sides{ side( f[ 0 ], f[ 1 ] ), side( f[ 1 ], f[ 2 ] ),
                                                side( f[ 2 ], f[ 0 ] ) };
                const auto [ low, high ] = std::minmax_element( sides.begin(), sides.end() );
                if ( *low < 0 && *high > 0 ) return false; // the line passes the face
                const sign a = geometry::orient3d( m_store, f[ 0 ], f[ 1 ], f[ 2 ], m_a );
                const sign b = geometry::orient3d( m_store, f[ 0 ], f[ 1 ], f[ 2 ], m_b );
                return a != sign::zero && b != sign::zero && a != b;
            }

        private:
            // On which side of the line the edge uv passes.
            int side( index_t u, index_t v )
            {
                const auto [ it, is_new ] = m_sides.emplace( support::edge_key( u, v ), 0 );
                if ( is_new )
                    it->second = static_cast<std::int8_t>(
                        geometry::orient3d( m_store, m_a, m_b, std::min( u, v ), std::max( u, v ) ) );
                return u < v ? it->second : -it->second;
            }

            const point_store& m_store;
            index_t m_a, m_b;
            support::edge_hash_map<std::int8_t> m_sides; ///< most edges belong to several faces
        };

        class segment_recovery
        {
        public:
            segment_recovery( delaunay::triangulation& tr, std::span<const segment> segments,
                              const segment_recovery_options& options )
                : m_tr( tr ), m_store( tr.store() ), m_segments( segments ), m_options( options ),
                  m_budget( options.max_steiner_points != 0 ? options.max_steiner_points
                                                            : 32 * segments.size() + 1024 ),
                  m_constrained( tr )
            {
            }

            [[nodiscard]] result<segment_recovery_result> run();

        private:
            [[nodiscard]] result<void> make_chains();
            [[nodiscard]] std::vector<std::size_t> missing_chains() const;
            // Makes the missing edge ab.
            bool make_by_flips( index_t a, index_t b );
            // False if some are still missing.
            bool make_pieces( const segment_chain& chain );
            // Puts a point on a missing piece.
            bool split( segment_chain& chain );
            bool split_piece( segment_chain& chain, std::size_t k );

            delaunay::triangulation& m_tr;
            const point_store& m_store;
            std::span<const segment> m_segments;
            const segment_recovery_options& m_options;
            std::size_t m_budget;
            constrained_triangulation m_constrained;
            segment_recovery_result m_out;
        };

        result<segment_recovery_result> segment_recovery::run()
        {
            if ( auto r = make_chains(); !r ) return std::unexpected( r.error() );
            std::vector<std::size_t> missing = missing_chains();
            m_out.statistics.initially_missing = missing.size();
            if ( missing.empty() ) return std::move( m_out );

            for ( const segment& s : m_segments ) m_constrained.keep_edge( s.a, s.b );
            missing = recover_each(
                std::move( missing ),
                [ this ]( std::size_t c )
                {
                    return make_pieces( m_out.chains[ c ] );
                },
                [ this ]( std::size_t c )
                {
                    return split( m_out.chains[ c ] );
                },
                m_options.progress );
            if ( !missing.empty() )
            {
                std::vector<index_t> names;
                for ( const std::size_t c : missing )
                    names.insert( names.end(), { m_segments[ c ].a, m_segments[ c ].b } );
                return not_recovered( failure_stage::segment_recovery, "segment", std::move( names ), 2,
                                      m_out.statistics.steiner_points == m_budget );
            }
            return std::move( m_out );
        }

        result<void> segment_recovery::make_chains()
        {
            const std::size_t n = m_store.input_count();
            m_out.statistics.segments = m_segments.size();
            m_out.chains.reserve( m_segments.size() );
            for ( const segment& s : m_segments )
            {
                if ( s.a >= n || s.b >= n || s.a == s.b || m_tr.vertex_of_point()[ s.a ] != s.a ||
                     m_tr.vertex_of_point()[ s.b ] != s.b )
                    return std::unexpected(
                        error{ error_code::invalid_input, "segment endpoints must be distinct input vertices" } );
                m_out.chains.push_back( { s, { s.a, s.b }, { 0.0, 1.0 } } );
            }
            return {};
        }

        std::vector<std::size_t> segment_recovery::missing_chains() const
        {
            std::vector<char> is_missing( m_segments.size(), 0 );
            support::parallel_for( m_segments.size(), 1024, m_options.threads,
                                   [ & ]( std::size_t begin, std::size_t end )
                                   {
                                       for ( std::size_t c = begin; c < end; ++c )
                                           is_missing[ c ] = !m_tr.has_edge( m_segments[ c ].a, m_segments[ c ].b );
                                   } );
            std::vector<std::size_t> missing;
            for ( std::size_t c = 0; c < is_missing.size(); ++c )
                if ( is_missing[ c ] ) missing.push_back( c );
            return missing;
        }

        bool segment_recovery::make_by_flips( index_t a, index_t b )
        {
            missing_segment s( m_store, a, b );
            if ( !m_constrained.remove_crossed_faces( s ) ) return false;
            m_constrained.restore_delaunay();
            return m_tr.has_edge( a, b );
        }

        bool segment_recovery::make_pieces( const segment_chain& chain )
        {
            bool all = true;
            for ( std::size_t k = 0; k + 1 < chain.vertices.size(); ++k )
            {
                const index_t a = chain.vertices[ k ], b = chain.vertices[ k + 1 ];
                all = ( m_tr.has_edge( a, b ) || make_by_flips( a, b ) ) && all;
            }
            return all;
        }

        bool segment_recovery::split( segment_chain& chain )
        {
            for ( std::size_t k = 0; k + 1 < chain.vertices.size(); ++k )
                if ( !m_tr.has_edge( chain.vertices[ k ], chain.vertices[ k + 1 ] ) && split_piece( chain, k ) )
                    return true;
            return false;
        }

        bool segment_recovery::split_piece( segment_chain& chain, std::size_t k )
        {
            if ( m_out.statistics.steiner_points == m_budget ) return false;
            const index_t a = chain.vertices[ k ], b = chain.vertices[ k + 1 ];
            const double low = chain.params[ k ], high = chain.params[ k + 1 ];
            missing_segment s( m_store, a, b );
            const point3d origin = m_store.approx( chain.seg.a );
            const point3d direction = geometry::sub( m_store.approx( chain.seg.b ), origin );
            std::vector<crossing<1>> crossings;
            for ( const tetrahedron_face& f : m_constrained.crossed_faces( s ) )
            {
                const auto [ x, y, z ] = support::inward_face( m_tr.tet( f.t ).v, f.i );
                const point3d corner = m_store.approx( x );
                const point3d normal = geometry::triangle_normal( corner, m_store.approx( y ), m_store.approx( z ) );
                const double at =
                    geometry::dot( geometry::sub( corner, origin ), normal ) / geometry::dot( direction, normal );
                crossings.push_back( { { at }, f } );
            }
            const auto depth = [ & ]( const std::array<double, 1>& at )
            {
                return std::min( at[ 0 ] - low, high - at[ 0 ] );
            };
            const auto add = [ & ]( const crossing<1>& c )
            {
                return delaunay::point_editor( m_tr ).add_on_segment( { chain.seg.a, chain.seg.b }, c.at[ 0 ] );
            };
            const index_t p =
                put_point_on<1>( m_constrained, crossings, geometry::fine_lnc_parameter_step, depth, add );
            if ( p == invalid_index ) return false;
            const auto next = static_cast<std::ptrdiff_t>( k + 1 );
            chain.vertices.insert( chain.vertices.begin() + next, p );
            chain.params.insert( chain.params.begin() + next, m_store.segment_point( p ).t );
            m_constrained.keep_edge( a, p );
            m_constrained.keep_edge( p, b );
            m_constrained.restore_delaunay();
            ++m_out.statistics.steiner_points;
            return true;
        }
    } // namespace

    std::vector<segment> segments_of_triangles( std::span<const index_t> triangles )
    {
        std::vector<segment> s;
        s.reserve( triangles.size() );
        for ( std::size_t t = 0; t + 2 < triangles.size(); t += 3 )
        {
            for ( std::size_t k = 0; k < 3; ++k )
            {
                const index_t a = triangles[ t + k ];
                const index_t b = triangles[ t + ( k + 1 ) % 3 ];
                s.push_back( { std::min( a, b ), std::max( a, b ) } );
            }
        }
        std::sort( s.begin(), s.end(),
                   []( const segment& x, const segment& y )
                   {
                       return x.a != y.a ? x.a < y.a : x.b < y.b;
                   } );
        s.erase( std::unique( s.begin(), s.end(),
                              []( const segment& x, const segment& y )
                              {
                                  return x.a == y.a && x.b == y.b;
                              } ),
                 s.end() );
        return s;
    }

    bool chain_is_recovered( const delaunay::triangulation& tr, const segment_chain& chain )
    {
        for ( std::size_t k = 0; k + 1 < chain.vertices.size(); ++k )
            if ( !tr.has_edge( chain.vertices[ k ], chain.vertices[ k + 1 ] ) ) return false;
        return true;
    }

    result<segment_recovery_result> recover_segments( delaunay::triangulation& tr, std::span<const segment> segments,
                                                      const segment_recovery_options& options )
    {
        return segment_recovery( tr, segments, options ).run();
    }
} // namespace tetramesh::constrained
