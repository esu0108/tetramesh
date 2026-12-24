#pragma once
// Remembers failed operations of the optimizer, so that they are tried again only after
// something around their vertices has changed. Every change gets a time. A region of a
// parallel round has its own clock, which starts from the shared one.

#include "tetramesh/editing/constraints.hpp"
#include "tetramesh/support/mesh_maps.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

namespace tetramesh::optimize
{
    using namespace editing;

    class attempt_memory
    {
    public:
        attempt_memory() = default;
        /// For a region; `main` must have room for all points (reserve()).
        explicit attempt_memory( attempt_memory& main ) : m_main( &main ), m_clock( main.m_clock ) {}

        /// Room for this many points. Needed before a round, as it cannot grow during one.
        void reserve( std::size_t points )
        {
            if ( m_touched.size() < points ) m_touched.resize( points, 0 );
            if ( m_vertex_failed.size() < points ) m_vertex_failed.resize( points, 0 );
        }

        void touch( index_t v )
        {
            std::vector<std::uint64_t>& touched = shared().m_touched;
            if ( touched.size() <= v ) touched.resize( std::size_t{ v } + 1, 0 );
            touched[ v ] = ++m_clock;
        }

        /// The operation failed before, and the ends of the edge have not changed since.
        [[nodiscard]] bool edge_would_fail( std::uint64_t edge ) const
        {
            if ( const auto it = m_edge_failed.find( edge ); it != m_edge_failed.end() )
                return is_unchanged( edge, it->second );
            return m_main != nullptr && m_main->edge_would_fail( edge );
        }
        void edge_failed( std::uint64_t edge ) { m_edge_failed[ edge ] = m_clock; }

        /// Moving v failed before, and nothing around it has changed since.
        [[nodiscard]] bool vertex_would_fail( index_t v ) const
        {
            const std::vector<std::uint64_t>& failed = shared().m_vertex_failed;
            return v < failed.size() && failed[ v ] != 0 && time_of( v ) < failed[ v ];
        }
        void vertex_failed( index_t v )
        {
            std::vector<std::uint64_t>& failed = shared().m_vertex_failed;
            if ( failed.size() <= v ) failed.resize( std::size_t{ v } + 1, 0 );
            failed[ v ] = m_clock + 1;
        }

        /// Takes over the records of a region once its round is over.
        void merge( const attempt_memory& region )
        {
            m_clock = std::max( m_clock, region.m_clock );
            for ( const auto& [ edge, when ] : region.m_edge_failed ) m_edge_failed[ edge ] = when;
        }

        /// Drops the records of edges with a changed end.
        void forget_stale()
        {
            constexpr std::size_t worthwhile = std::size_t{ 1 } << 12;
            if ( m_edge_failed.size() < worthwhile ) return;
            time_map live;
            for ( const auto& [ edge, when ] : m_edge_failed )
                if ( is_unchanged( edge, when ) ) live.emplace( edge, when );
            m_edge_failed = std::move( live );
        }

    private:
        using time_map = support::edge_hash_map<std::uint64_t>;

        [[nodiscard]] attempt_memory& shared() { return m_main != nullptr ? *m_main : *this; }
        [[nodiscard]] const attempt_memory& shared() const { return m_main != nullptr ? *m_main : *this; }
        [[nodiscard]] std::uint64_t time_of( index_t v ) const
        {
            const std::vector<std::uint64_t>& touched = shared().m_touched;
            return v < touched.size() ? touched[ v ] : 0;
        }
        [[nodiscard]] bool is_unchanged( std::uint64_t edge, std::uint64_t since ) const
        {
            const auto [ a, b ] = edge_vertices( edge );
            return time_of( a ) <= since && time_of( b ) <= since;
        }

        attempt_memory* m_main = nullptr;
        std::uint64_t m_clock = 0;
        time_map m_edge_failed;                     ///< directed edge -> time
        std::vector<std::uint64_t> m_touched;       ///< per vertex: time of the last change
        std::vector<std::uint64_t> m_vertex_failed; ///< per vertex: time + 1; 0: never
    };
} // namespace tetramesh::optimize
