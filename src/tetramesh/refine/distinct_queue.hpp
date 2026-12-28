#pragma once

#include "tetramesh/support/flat_hash_map.hpp"

#include <tetramesh/index.hpp>

#include <cstddef>
#include <deque>
#include <optional>
#include <utility>

namespace tetramesh::refine
{
    /// A queue of edges or faces in which nothing waits twice.
    template <typename Key, typename Hash>
    class distinct_queue
    {
    public:
        struct entry
        {
            Key key;
            index_t tetrahedron; ///< contained it when it was pushed last; invalid_index: unknown
        };

        [[nodiscard]] std::size_t size() const noexcept { return m_order.size(); }

        /// Something that waits already keeps its place.
        void push( const Key& key, index_t tetrahedron = invalid_index )
        {
            const auto [ waiting, is_new ] = m_tetrahedra.emplace( key, tetrahedron );
            if ( is_new )
                m_order.push_back( key );
            else if ( tetrahedron != invalid_index )
                waiting->second = tetrahedron;
        }

        /// Takes out the first one, if there is one.
        [[nodiscard]] std::optional<entry> pop()
        {
            if ( m_order.empty() ) return std::nullopt;
            const auto first = m_tetrahedra.find( m_order.front() );
            const entry e{ first->first, first->second };
            m_tetrahedra.erase( first );
            m_order.pop_front();
            return e;
        }

        /// Takes out all.
        [[nodiscard]] std::deque<Key> take()
        {
            m_tetrahedra.clear();
            return std::exchange( m_order, {} );
        }

        void clear()
        {
            m_tetrahedra.clear();
            m_order.clear();
        }

    private:
        std::deque<Key> m_order;
        support::flat_hash_map<Key, index_t, Hash> m_tetrahedra; ///< of those that wait
    };
} // namespace tetramesh::refine
