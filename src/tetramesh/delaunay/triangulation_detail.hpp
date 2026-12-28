#pragma once
// Shared by the source files of the triangulation.

#include "tetramesh/delaunay/triangulation.hpp"
#include "tetramesh/delaunay/sos.hpp"
#include "tetramesh/geometry/predicates.hpp"
#include "tetramesh/spatial/insertion_order.hpp"
#include "tetramesh/support/grow.hpp"
#include "tetramesh/support/mesh_keys.hpp"

namespace tetramesh::delaunay
{
    namespace triangulation_detail
    {
        // Set of ids by open addressing, emptied in O(1). One per thread, for the
        // read-only queries, so that they can run concurrently.
        struct mark_set
        {
            struct entry
            {
                index_t key = 0;
                std::uint32_t tag = 0; ///< epoch, with erased_bit once erased
            };
            static constexpr std::uint32_t erased_bit = 0x80000000u;
            std::vector<entry> table;
            std::uint32_t epoch = 0;
            std::size_t used = 0;
            std::vector<index_t> items; // in order of insertion; may hold erased ids
            void reset()
            {
                if ( table.empty() ) table.resize( 256 );
                if ( ++epoch == erased_bit )
                {
                    for ( auto& x : table ) x.tag = 0;
                    epoch = 1;
                }
                used = 0;
                items.clear();
            }
            [[nodiscard]] bool live( std::size_t h ) const { return ( table[ h ].tag & ~erased_bit ) == epoch; }
            // The entry of x, or where it would go.
            [[nodiscard]] std::size_t slot_of( index_t x ) const
            {
                const std::size_t mask = table.size() - 1;
                std::size_t h = static_cast<std::size_t>( x * 2654435761u ) & mask;
                while ( live( h ) && table[ h ].key != x ) h = ( h + 1 ) & mask;
                return h;
            }
            [[nodiscard]] bool count( index_t x ) const
            {
                const std::size_t h = slot_of( x );
                return live( h ) && ( table[ h ].tag & erased_bit ) == 0;
            }
            // Without recording x in `items`; false if it is there already.
            bool add( index_t x )
            {
                if ( 2 * ( used + 1 ) > table.size() ) grow();
                const std::size_t mask = table.size() - 1;
                std::size_t h = static_cast<std::size_t>( x * 2654435761u ) & mask;
                while ( ( table[ h ].tag & ~erased_bit ) == epoch )
                {
                    if ( table[ h ].key == x ) return false;
                    h = ( h + 1 ) & mask;
                }
                table[ h ] = { x, epoch };
                ++used;
                return true;
            }
            [[nodiscard]] bool was_erased( index_t x ) const
            {
                const std::size_t h = slot_of( x );
                return live( h ) && ( table[ h ].tag & erased_bit ) != 0;
            }
            bool insert( index_t x )
            {
                if ( 2 * ( used + 1 ) > table.size() ) grow();
                const std::size_t h = slot_of( x );
                if ( live( h ) )
                {
                    if ( ( table[ h ].tag & erased_bit ) == 0 ) return false;
                    table[ h ].tag = epoch;
                }
                else
                {
                    table[ h ] = { x, epoch };
                    ++used;
                }
                items.push_back( x );
                return true;
            }
            bool erase( index_t x )
            {
                const std::size_t h = slot_of( x );
                if ( !live( h ) || ( table[ h ].tag & erased_bit ) != 0 ) return false;
                table[ h ].tag |= erased_bit;
                return true;
            }
            void grow()
            {
                std::vector<entry> old( table.size() * 2 );
                old.swap( table );
                for ( std::size_t k = 0; k < old.size(); ++k )
                    if ( ( old[ k ].tag & ~erased_bit ) == epoch ) table[ slot_of( old[ k ].key ) ] = old[ k ];
            }
        };

        struct query_scratch
        {
            mark_set must, in, vertices, star;
            std::vector<index_t> edge_walk;
            std::vector<std::int32_t> replace_table, star_partner;
            std::vector<index_t> star_outer;
        };

        inline query_scratch& scratch()
        {
            thread_local query_scratch s;
            return s;
        }
    } // namespace triangulation_detail

    using geometry::sign;

    namespace triangulation_detail
    {
        constexpr index_t encode( index_t tet, std::size_t face ) noexcept
        {
            return ( tet << 2 ) | static_cast<index_t>( face );
        }
        constexpr index_t tet_of( index_t e ) noexcept
        {
            return e >> 2;
        }
        constexpr std::size_t face_of( index_t e ) noexcept
        {
            return e & 3u;
        }

        // Sorted vertices, and the parity of the permutation that sorts them.
        struct face_key
        {
            std::array<index_t, 3> s;
            bool odd;
        };

        [[nodiscard]] inline face_key make_face_key( std::array<index_t, 3> f ) noexcept
        {
            bool odd = false;
            if ( f[ 0 ] > f[ 1 ] )
            {
                std::swap( f[ 0 ], f[ 1 ] );
                odd = !odd;
            }
            if ( f[ 1 ] > f[ 2 ] )
            {
                std::swap( f[ 1 ], f[ 2 ] );
                odd = !odd;
            }
            if ( f[ 0 ] > f[ 1 ] )
            {
                std::swap( f[ 0 ], f[ 1 ] );
                odd = !odd;
            }
            return { f, odd };
        }

        // The smallest of 0 .. 3 that is neither a nor b.
        inline std::size_t first_other( std::size_t a, std::size_t b )
        {
            std::size_t i = 0;
            while ( i == a || i == b ) ++i;
            return i;
        }

        inline std::unexpected<error> out_of_slots( bool in_round )
        {
            return std::unexpected(
                error{ error_code::unsupported_geometry, in_round ? "replace_tetrahedra: the region's slots are used up"
                                                                  : "too many tetrahedra for 32-bit indices" } );
        }

        struct capacity_exceeded
        {
        };
        /// Uncertain signs, which count as 0, contradict each other.
        struct contradicting_signs
        {
        };

        inline std::uint64_t next_random( std::uint64_t& state ) noexcept
        {
            state += 0x9E3779B97F4A7C15ull;
            std::uint64_t z = state;
            z = ( z ^ ( z >> 30 ) ) * 0xBF58476D1CE4E5B9ull;
            z = ( z ^ ( z >> 27 ) ) * 0x94D049BB133111EBull;
            return z ^ ( z >> 31 );
        }
    } // namespace triangulation_detail
} // namespace tetramesh::delaunay
