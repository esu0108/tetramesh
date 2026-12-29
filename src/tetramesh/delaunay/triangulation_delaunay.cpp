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
        // Collects the tetrahedra in conflict with p in m_cavity.
        void grow_cavity( index_t p, index_t start );
        // Collects the faces around m_cavity in m_boundary, and for each of their edges the two faces
        // there in m_links, one after the other.
        void find_boundary( index_t p );
        // Joins p to every face of m_boundary.
        void fill_cavity();

        // Changes the cavity until p sees all of its boundary, and the boundary is a sphere with every
        // vertex on it. With exact signs every cavity is so. Uncertain ones can contradict each other,
        // and they also made the tetrahedra that are there: even a cavity without uncertain signs can
        // need a change. Throws contradicting_signs if there is no such cavity.
        void make_star_shaped( index_t p, index_t start );
        // Each makes one change; false if it finds nothing wrong.
        bool fix_hidden_face();
        bool fix_touching_edge();
        bool fix_enclosed_vertex();
        // Leaves out a tetrahedron with the vertices x and y, which can be the same.
        void leave_out_one_at( index_t x, index_t y );
        [[nodiscard]] bool is_required( index_t t ) const
        {
            return std::ranges::find( m_required, t ) != m_required.end();
        }
        // Leaves out what is not connected to start.
        void keep_connected_cavity( index_t start );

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
        std::vector<index_t> m_required; // those of the cavity that cannot be left out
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
            index_t face;   // encoded, with the index in m_boundary in place of the tetrahedron
        };
        std::vector<pending_link> m_links;
        std::vector<index_t> m_new_tets; // per face of m_boundary
        mark_set m_on_boundary;          // the vertices of m_boundary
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
        find_boundary( p );
        if ( m_store.has_planes() ) make_star_shaped( p, start );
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
            }
        }
        m_stats.cavity_tetrahedra += m_cavity.size();
        m_stats.max_cavity_tetrahedra = std::max( m_stats.max_cavity_tetrahedra, m_cavity.size() );
    }

    void triangulation::point_insertion::find_boundary( index_t p )
    {
        m_boundary.clear();
        m_links.clear();
        for ( const index_t c : m_cavity )
            for ( std::size_t i = 0; i < 4; ++i )
            {
                const tetrahedron& t = m_tets[ c ];
                if ( m_mark[ t.neighbor( i ) ] == in_cavity() ) continue;
                const auto f = static_cast<index_t>( m_boundary.size() );
                boundary_face& b = m_boundary.emplace_back( t.v, i, t.adj[ i ] );
                b.v[ i ] = p;
                // Each other face joins p to an edge of the boundary face.
                for ( std::size_t k = 0; k < 4; ++k )
                {
                    if ( k == i ) continue;
                    const std::size_t x = first_other( k, i ), y = 6 - k - i - x;
                    m_links.push_back(
                        { std::min( b.v[ x ], b.v[ y ] ), std::max( b.v[ x ], b.v[ y ] ), encode( f, k ) } );
                }
            }
        std::sort( m_links.begin(), m_links.end(),
                   []( const pending_link& a, const pending_link& b )
                   {
                       return a.lo != b.lo ? a.lo < b.lo : a.hi < b.hi;
                   } );
    }

    void triangulation::point_insertion::fill_cavity()
    {
        for ( index_t c : m_cavity ) m_tr.release( c );
        m_new_tets.clear();
        index_t finite_hint = invalid_index;
        for ( const boundary_face& b : m_boundary )
        {
            const index_t nt = m_tr.allocate();
            if ( nt == m_mark.size() ) m_mark.push_back( 0 );
            m_tets[ nt ].v = b.v;
            m_tr.link( encode( nt, b.p_index ), b.outer );
            m_new_tets.push_back( nt );
            if ( finite_hint == invalid_index && !m_tr.is_ghost( nt ) ) finite_hint = nt;
            for ( index_t v : b.v )
                if ( v != infinite_vertex ) m_tr.m_star_seeds.set( v, nt );
        }
        const auto new_face = [ & ]( const pending_link& l )
        {
            return encode( m_new_tets[ tet_of( l.face ) ], face_of( l.face ) );
        };
        assert( m_links.size() % 2 == 0 );
        for ( std::size_t i = 0; i + 1 < m_links.size(); i += 2 )
        {
            assert( m_links[ i ].lo == m_links[ i + 1 ].lo && m_links[ i ].hi == m_links[ i + 1 ].hi );
            m_tr.link( new_face( m_links[ i ] ), new_face( m_links[ i + 1 ] ) );
        }
        assert( finite_hint != invalid_index );
        m_hint = finite_hint;
    }

    void triangulation::point_insertion::make_star_shaped( index_t p, index_t start )
    {
        // Ends: what was left out can only come back as required, and what is required stays.
        m_required.assign( 1, start );
        while ( fix_hidden_face() || fix_touching_edge() || fix_enclosed_vertex() )
        {
            keep_connected_cavity( start );
            find_boundary( p );
        }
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

    bool triangulation::point_insertion::fix_hidden_face()
    {
        const auto hidden = std::ranges::find_if( m_boundary,
                                                  [ & ]( const boundary_face& b )
                                                  {
                                                      const auto& v = b.v;
                                                      return support::place_of( v, infinite_vertex ) == 4 &&
                                                             geometry::orient3d( m_store, v[ 0 ], v[ 1 ], v[ 2 ],
                                                                                 v[ 3 ] ) != sign::positive;
                                                  } );
        if ( hidden == m_boundary.end() ) return false;
        // The tetrahedron on this side goes, or the one behind joins.
        const index_t behind = tet_of( hidden->outer ), inside = m_tets[ behind ].neighbor( face_of( hidden->outer ) );
        if ( is_required( inside ) )
        {
            m_required.push_back( behind );
            m_mark[ behind ] = in_cavity();
            m_cavity.push_back( behind );
        }
        else
        {
            m_mark[ inside ] = outside();
        }
        return true;
    }

    bool triangulation::point_insertion::fix_touching_edge()
    {
        // The boundary touches itself where more than two of its faces share an edge.
        for ( std::size_t i = 2; i < m_links.size(); i += 2 )
        {
            const pending_link &a = m_links[ i - 2 ], &b = m_links[ i ];
            if ( a.lo != b.lo || a.hi != b.hi ) continue;
            leave_out_one_at( a.lo, a.hi );
            return true;
        }
        return false;
    }

    bool triangulation::point_insertion::fix_enclosed_vertex()
    {
        m_on_boundary.reset();
        for ( const pending_link& l : m_links )
        {
            m_on_boundary.add( l.lo );
            m_on_boundary.add( l.hi );
        }
        for ( const index_t c : m_cavity )
            for ( const index_t v : m_tets[ c ].v )
                if ( !m_on_boundary.count( v ) )
                {
                    leave_out_one_at( v, v );
                    return true;
                }
        return false;
    }

    void triangulation::point_insertion::leave_out_one_at( index_t x, index_t y )
    {
        for ( const index_t c : m_cavity )
        {
            const auto& v = m_tets[ c ].v;
            if ( support::place_of( v, x ) == 4 || support::place_of( v, y ) == 4 || is_required( c ) ) continue;
            m_mark[ c ] = outside();
            return;
        }
        throw contradicting_signs();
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
