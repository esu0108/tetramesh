#include "tetramesh/delaunay/triangulation_detail.hpp"
#include "tetramesh/geometry/predicates.hpp"
#include "tetramesh/geometry/vec3.hpp"
#include "tetramesh/spatial/insertion_order.hpp"
#include "tetramesh/support/mesh_keys.hpp"

#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <new>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace tetramesh::delaunay
{
    using namespace triangulation_detail;

    namespace
    {
        // Of a cavity, until its uncertain signs count as a contradiction.
        constexpr std::size_t max_changes = 256;

        // Uncertain signs, which count as 0, contradict each other.
        struct contradicting_signs
        {
        };

        std::uint64_t next_random( std::uint64_t& state ) noexcept
        {
            state += 0x9E3779B97F4A7C15ull;
            std::uint64_t z = state;
            z = ( z ^ ( z >> 30 ) ) * 0xBF58476D1CE4E5B9ull;
            z = ( z ^ ( z >> 27 ) ) * 0x94D049BB133111EBull;
            return z ^ ( z >> 31 );
        }

        [[nodiscard]] result<void> check_points( std::span<const point3d> points )
        {
            if ( !checked_index( points.size() ) || points.size() >= infinite_vertex )
                return std::unexpected(
                    error{ error_code::unsupported_geometry, "too many points for 32-bit indices" } );
            for ( std::size_t i = 0; i < points.size(); ++i )
            {
                if ( !geometry::is_finite( points[ i ] ) )
                    return std::unexpected( error{ error_code::invalid_input,
                                                   "point " + std::to_string( i ) + " has a non-finite coordinate" } );
                if ( !geometry::in_guaranteed_range( points[ i ] ) )
                    return std::unexpected(
                        error{ error_code::numerical_failure,
                               "point " + std::to_string( i ) + " is outside the guaranteed coordinate range" } );
            }
            return {};
        }

        bool is_permutation( std::span<const index_t> order, std::size_t n )
        {
            std::vector<char> seen( n, 0 );
            for ( index_t i : order )
            {
                if ( i >= n || seen[ i ] ) return false;
                seen[ i ] = 1;
            }
            return order.size() == n;
        }

        // The point farthest from the line through a and b.
        index_t farthest_from_line( const geometry::point_store& s, index_t a, index_t b )
        {
            const point3d& origin = s.approx( a );
            const point3d line = geometry::sub( s.approx( b ), origin );
            index_t farthest = a;
            double largest = 0;
            for ( index_t v = 0; v < s.size(); ++v )
            {
                const double distance =
                    geometry::length( geometry::cross( line, geometry::sub( s.approx( v ), origin ) ) );
                if ( distance > largest )
                {
                    largest = distance;
                    farthest = v;
                }
            }
            return farthest;
        }

        // Empty if there are none.
        std::vector<index_t> independent_points( const geometry::point_store& s, std::span<const index_t> order )
        {
            std::vector<index_t> v;
            for ( index_t i : order )
            {
                const bool independent =
                    v.empty() || ( v.size() == 1 && !geometry::same_point( s, i, v[ 0 ] ) ) ||
                    ( v.size() == 2 && geometry::projection_axis( s, v[ 0 ], v[ 1 ], i ) >= 0 ) ||
                    ( v.size() == 3 && geometry::orient3d( s, v[ 0 ], v[ 1 ], v[ 2 ], i ) != sign::zero );
                if ( independent ) v.push_back( i );
                // Within a tolerance, nearly collinear points are coplanar with every other one.
                if ( v.size() == 3 && s.has_planes() ) v[ 2 ] = farthest_from_line( s, v[ 0 ], v[ 1 ] );
                if ( v.size() == 4 ) return v;
            }
            return {};
        }
    } // namespace

    // Inserts the points one by one (Bowyer 1981, Watson 1981).
    class triangulation::point_insertion
    {
    public:
        point_insertion( triangulation& tr, std::uint64_t seed, delaunay_statistics& statistics )
            : m_tr( tr ), m_store( tr.m_store ), m_tets( tr.m_tets ), m_rng( seed ), m_stats( statistics )
        {
        }

        // Starts with the tetrahedron of these points.
        void initialize( index_t a, index_t b, index_t c, index_t d );
        void insert( index_t p );

    private:
        // Collects the tetrahedra in conflict with p in m_cavity and the faces around
        // them in m_boundary.
        void grow_cavity( index_t p, index_t start );
        // Joins p to every face of m_boundary.
        void fill_cavity();
        // Changes the cavity so that p sees all of its boundary and every vertex stays on it. Only
        // uncertain signs can make that necessary. Throws contradicting_signs if it cannot.
        void make_star_shaped( index_t p, index_t start );
        // One change for a face that p does not see; false if there is none.
        bool fix_hidden_face( index_t p, index_t start );
        // One change for a vertex that is not on the boundary; false if there is none.
        bool fix_enclosed_vertex( index_t p );
        // Leaves out what is not connected to start.
        void keep_connected_cavity( index_t start );
        void add_boundary_face( index_t c, std::size_t i, index_t p );
        // Whether tetrahedron t contains p, also on its boundary.
        [[nodiscard]] bool contains( index_t t, index_t p ) const;
        // The marks of the current cavity.
        [[nodiscard]] std::uint32_t in_cavity() const { return m_epoch; }
        [[nodiscard]] std::uint32_t outside() const { return m_epoch + 1; }
        // A tetrahedron that contains p, or a ghost that p is beyond.
        [[nodiscard]] index_t locate( index_t p );

        triangulation& m_tr;
        const geometry::point_store& m_store;
        std::vector<tetrahedron>& m_tets;
        std::uint64_t m_rng;
        delaunay_statistics& m_stats;
        index_t m_hint = 0;                // where the next search starts
        std::vector<std::uint32_t> m_mark; // per tetrahedron: in_cavity(), outside() or an older mark
        std::uint32_t m_epoch = 0;         // increased by 2 for every cavity

        // Of the current point.
        std::vector<index_t> m_stack;
        std::vector<index_t> m_cavity;
        std::vector<index_t> m_removed; // left out of the cavity by make_star_shaped()
        struct boundary_face
        {
            std::array<index_t, 4> v; // vertices of the tetrahedron, with p in place of the cavity vertex
            std::size_t p_index;
            index_t outer; // encoded neighbor
        };
        std::vector<boundary_face> m_boundary;
        struct pending_link
        {
            index_t lo, hi; // the vertices of a face besides p
            index_t face;   // encoded
        };
        std::vector<pending_link> m_links;
    };

    void triangulation::point_insertion::initialize( index_t a, index_t b, index_t c, index_t d )
    {
        if ( geometry::orient3d( m_store, a, b, c, d ) == sign::negative ) std::swap( b, c );
        m_tets.assign( 1, { { a, b, c, d }, {} } );
        const std::array<index_t, 4> faces{ encode( 0, 0 ), encode( 0, 1 ), encode( 0, 2 ), encode( 0, 3 ) };
        for ( index_t v : { a, b, c, d } )
        {
            m_tr.m_star_seeds.set( v, 0 );
            m_tr.m_vertex_of_point[ v ] = v;
        }
        const result<void> closed = m_tr.close_boundary( faces );
        assert( closed );
        ( void )closed;
        m_mark.assign( m_tets.size(), 0 );
        m_stats.inserted_points = 4;
    }

    index_t triangulation::point_insertion::locate( index_t p )
    {
        index_t t = m_hint;
        const std::size_t limit = 4 * m_tets.size() + 64;
        std::size_t steps = 0;
        while ( !m_tr.is_ghost( t ) )
        {
            const tetrahedron& tt = m_tets[ t ];
            const std::uint64_t start = next_random( m_rng );
            bool moved = false;
            for ( std::size_t k = 0; k < 4; ++k )
            {
                const std::size_t i = ( start + k ) & 3u;
                std::array<index_t, 4> w = tt.v;
                w[ i ] = p;
                if ( geometry::orient3d( m_store, w[ 0 ], w[ 1 ], w[ 2 ], w[ 3 ] ) == sign::negative )
                {
                    t = tt.neighbor( i );
                    moved = true;
                    break;
                }
            }
            ++m_stats.walk_steps;
            if ( !moved ) return t;
            if ( ++steps > limit )
            {
                // Not expected to happen.
                ++m_stats.walk_fallbacks;
                for ( index_t s = 0; s < m_tets.size(); ++s )
                {
                    if ( m_tr.alive( s ) && !m_tr.is_ghost( s ) && contains( s, p ) ) return s;
                }
                for ( index_t s = 0; s < m_tets.size(); ++s )
                {
                    if ( m_tr.alive( s ) && m_tr.is_ghost( s ) && m_tr.in_conflict( s, p ) ) return s;
                }
                if ( m_store.has_planes() ) throw contradicting_signs();
                assert( false && "point location failed" );
                return t;
            }
        }
        return t;
    }

    void triangulation::point_insertion::insert( index_t p )
    {
        const index_t start = locate( p );

        if ( !m_tr.is_ghost( start ) )
        {
            for ( index_t v : m_tets[ start ].v )
            {
                if ( geometry::same_point( m_store, v, p ) )
                {
                    m_tr.m_vertex_of_point[ p ] = v;
                    ++m_stats.duplicate_points;
                    return;
                }
            }
        }
        grow_cavity( p, start );
        make_star_shaped( p, start );
        fill_cavity();
        m_tr.m_vertex_of_point[ p ] = p;
        ++m_stats.inserted_points;
    }

    void triangulation::point_insertion::grow_cavity( index_t p, index_t start )
    {
        // Uncertain signs may contradict each other. make_star_shaped() corrects that.
        assert( m_store.has_planes() || m_tr.in_conflict( start, p ) );
        if ( m_epoch >= 0xFFFFFFF0u )
        {
            std::fill( m_mark.begin(), m_mark.end(), 0u );
            m_epoch = 0;
        }
        m_epoch += 2;
        m_cavity.clear();
        m_boundary.clear();
        m_stack.clear();
        m_stack.push_back( start );
        m_mark[ start ] = in_cavity();
        while ( !m_stack.empty() )
        {
            const index_t c = m_stack.back();
            m_stack.pop_back();
            m_cavity.push_back( c );
            for ( std::size_t i = 0; i < 4; ++i )
            {
                const index_t n = m_tets[ c ].neighbor( i );
                if ( m_mark[ n ] == in_cavity() ) continue;
                if ( m_mark[ n ] != outside() && m_tr.in_conflict( n, p ) )
                {
                    m_mark[ n ] = in_cavity();
                    m_stack.push_back( n );
                    continue;
                }
                m_mark[ n ] = outside();
                add_boundary_face( c, i, p );
            }
        }
        m_stats.cavity_tetrahedra += m_cavity.size();
        m_stats.max_cavity_tetrahedra = std::max( m_stats.max_cavity_tetrahedra, m_cavity.size() );
    }

    void triangulation::point_insertion::add_boundary_face( index_t c, std::size_t i, index_t p )
    {
        boundary_face b{ m_tets[ c ].v, i, m_tets[ c ].adj[ i ] };
        b.v[ i ] = p;
        m_boundary.push_back( b );
    }

    void triangulation::point_insertion::fill_cavity()
    {
        for ( index_t c : m_cavity ) m_tr.release( c );
        m_links.clear();
        index_t finite_hint = invalid_index;
        for ( const boundary_face& b : m_boundary )
        {
            const index_t nt = m_tr.allocate();
            if ( nt == m_mark.size() ) m_mark.push_back( 0 );
            m_tets[ nt ].v = b.v;
            m_tr.link( encode( nt, b.p_index ), b.outer );
            // Each other face joins p to an edge of the boundary face.
            for ( std::size_t k = 0; k < 4; ++k )
            {
                if ( k == b.p_index ) continue;
                const std::size_t i = first_other( k, b.p_index ), j = 6 - k - b.p_index - i;
                const index_t x = b.v[ i ], y = b.v[ j ];
                m_links.push_back( { std::min( x, y ), std::max( x, y ), encode( nt, k ) } );
            }
            if ( finite_hint == invalid_index && !m_tr.is_ghost( nt ) ) finite_hint = nt;
            for ( index_t v : b.v )
                if ( v != infinite_vertex ) m_tr.m_star_seeds.set( v, nt );
        }
        std::sort( m_links.begin(), m_links.end(),
                   []( const pending_link& a, const pending_link& b )
                   {
                       return a.lo != b.lo ? a.lo < b.lo : a.hi < b.hi;
                   } );
        assert( m_links.size() % 2 == 0 );
        for ( std::size_t i = 0; i + 1 < m_links.size(); i += 2 )
        {
            assert( m_links[ i ].lo == m_links[ i + 1 ].lo && m_links[ i ].hi == m_links[ i + 1 ].hi );
            m_tr.link( m_links[ i ].face, m_links[ i + 1 ].face );
        }
        assert( finite_hint != invalid_index );
        m_hint = finite_hint;
    }

    void triangulation::point_insertion::make_star_shaped( index_t p, index_t start )
    {
        const auto has_uncertain_signs = [ & ]( index_t t )
        {
            return m_store.any_uncertain( m_tets[ t ].v );
        };
        if ( !( m_store.uncertainty( p ) > 0 ) && std::ranges::none_of( m_cavity, has_uncertain_signs ) ) return;

        m_removed.clear();
        for ( std::size_t changes = 0; fix_hidden_face( p, start ) || fix_enclosed_vertex( p ); ++changes )
        {
            if ( changes == max_changes ) throw contradicting_signs();
            keep_connected_cavity( start );
        }
        m_boundary.clear();
        for ( const index_t c : m_cavity )
            for ( std::size_t i = 0; i < 4; ++i )
                if ( m_mark[ m_tets[ c ].neighbor( i ) ] != in_cavity() ) add_boundary_face( c, i, p );
    }

    bool triangulation::point_insertion::contains( index_t t, index_t p ) const
    {
        for ( std::size_t i = 0; i < 4; ++i )
        {
            std::array<index_t, 4> v = m_tets[ t ].v;
            v[ i ] = p;
            if ( geometry::orient3d( m_store, v[ 0 ], v[ 1 ], v[ 2 ], v[ 3 ] ) == sign::negative ) return false;
        }
        return true;
    }

    bool triangulation::point_insertion::fix_hidden_face( index_t p, index_t start )
    {
        for ( const index_t c : m_cavity )
            for ( std::size_t i = 0; i < 4; ++i )
            {
                const index_t n = m_tets[ c ].neighbor( i );
                if ( m_mark[ n ] == in_cavity() ) continue;
                std::array<index_t, 4> v = m_tets[ c ].v;
                v[ i ] = p;
                if ( support::place_of( v, infinite_vertex ) < 4 ||
                     geometry::orient3d( m_store, v[ 0 ], v[ 1 ], v[ 2 ], v[ 3 ] ) == sign::positive )
                    continue;
                // A ghost needs the tetrahedron below its hull face, because p is in the plane of the
                // face. If that one was left out before, p is beside the face, and the ghost goes
                // too: to take it back would never end.
                const bool was_removed = std::ranges::find( m_removed, n ) != m_removed.end();
                const bool must_stay = m_tr.is_ghost( c ) ? c == start || !was_removed : contains( c, p );
                if ( must_stay )
                {
                    m_mark[ n ] = in_cavity();
                    m_cavity.push_back( n );
                }
                else
                {
                    m_mark[ c ] = outside();
                    m_removed.push_back( c );
                }
                return true;
            }
        return false;
    }

    bool triangulation::point_insertion::fix_enclosed_vertex( index_t p )
    {
        std::vector<index_t> on_boundary;
        for ( const index_t c : m_cavity )
            for ( std::size_t i = 0; i < 4; ++i )
            {
                if ( m_mark[ m_tets[ c ].neighbor( i ) ] == in_cavity() ) continue;
                for ( std::size_t k = 0; k < 4; ++k )
                    if ( k != i ) on_boundary.push_back( m_tets[ c ].v[ k ] );
            }
        std::sort( on_boundary.begin(), on_boundary.end() );
        for ( const index_t c : m_cavity )
        {
            const auto& v = m_tets[ c ].v;
            const bool all_there =
                std::all_of( v.begin(), v.end(),
                             [ & ]( index_t x )
                             {
                                 return std::binary_search( on_boundary.begin(), on_boundary.end(), x );
                             } );
            if ( all_there || m_tr.is_ghost( c ) || contains( c, p ) ) continue;
            m_mark[ c ] = outside();
            m_removed.push_back( c );
            return true;
        }
        return false;
    }

    void triangulation::point_insertion::keep_connected_cavity( index_t start )
    {
        std::vector<index_t> connected;
        // Marks what was reached as outside for now.
        const auto visit = [ & ]( index_t t )
        {
            if ( m_mark[ t ] != in_cavity() ) return;
            m_mark[ t ] = outside();
            connected.push_back( t );
        };
        visit( start );
        for ( std::size_t k = 0; k < connected.size(); ++k )
            for ( std::size_t i = 0; i < 4; ++i ) visit( m_tets[ connected[ k ] ].neighbor( i ) );
        for ( const index_t t : m_cavity ) m_mark[ t ] = outside();
        for ( const index_t t : connected ) m_mark[ t ] = in_cavity();
        m_cavity = std::move( connected );
    }

    result<triangulation> triangulation::build( std::span<const point3d> points, const delaunay_options& options,
                                                delaunay_statistics* statistics )
    {
        if ( auto r = check_points( points ); !r ) return std::unexpected( r.error() );
        const std::size_t n = points.size();
        try
        {
            if ( !options.insertion_order.empty() && !is_permutation( options.insertion_order, n ) )
                return std::unexpected(
                    error{ error_code::invalid_input, "insertion_order is not a permutation of the points" } );
            const std::vector<index_t> order = options.insertion_order.empty()
                                                   ? spatial::brio_order( points, options.seed, options.threads )
                                                   : options.insertion_order;
            triangulation tr;
            tr.m_store = geometry::point_store( points, options.planes );
            tr.m_vertex_of_point.assign( n, invalid_index );
            tr.m_star_seeds.clear( n );
            const std::vector<index_t> first = independent_points( tr.m_store, order );
            if ( first.empty() )
                return std::unexpected(
                    error{ error_code::unsupported_geometry,
                           "fewer than four affinely independent points (all points are coplanar, collinear or "
                           "coincident)" } );
            delaunay_statistics counted;
            counted.input_points = n;
            point_insertion insertion( tr, options.seed, counted );
            insertion.initialize( first[ 0 ], first[ 1 ], first[ 2 ], first[ 3 ] );
            options.progress.expect( n );
            for ( index_t i : order )
            {
                options.progress.advance();
                if ( std::find( first.begin(), first.end(), i ) == first.end() ) insertion.insert( i );
            }
            if ( statistics != nullptr ) *statistics = counted;
            return tr;
        }
        catch ( const std::bad_alloc& )
        {
            return std::unexpected(
                error{ error_code::out_of_memory, "out of memory during Delaunay tetrahedralization" } );
        }
        catch ( const capacity_exceeded& )
        {
            return std::unexpected(
                error{ error_code::unsupported_geometry, "tetrahedron count exceeds the 32-bit index range" } );
        }
        catch ( const contradicting_signs& )
        {
            return std::unexpected( error{ error_code::internal_error, "uncertain signs contradict each other" } );
        }
    }
} // namespace tetramesh::delaunay
