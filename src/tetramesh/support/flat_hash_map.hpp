#pragma once
// Hash map with linear probing. Unlike std::unordered_map, any insertion or erase can
// move other elements and invalidates all iterators and references. The order of
// iteration is the same with every standard library.

#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

namespace tetramesh::support
{
    template <class Key, class Value, class Hash>
    class flat_hash_map
    {
    public:
        using value_type = std::pair<Key, Value>;

        template <bool Const>
        class basic_iterator
        {
        public:
            using map_type = std::conditional_t<Const, const flat_hash_map, flat_hash_map>;
            using reference = std::conditional_t<Const, const value_type&, value_type&>;
            using pointer = std::conditional_t<Const, const value_type*, value_type*>;
            basic_iterator() = default;
            basic_iterator( map_type* m, std::size_t i ) : m_map( m ), m_index( i ) { skip(); }
            reference operator*() const { return m_map->m_slots[ m_index ]; }
            pointer operator->() const { return &m_map->m_slots[ m_index ]; }
            basic_iterator& operator++()
            {
                ++m_index;
                skip();
                return *this;
            }
            friend bool operator==( const basic_iterator& a, const basic_iterator& b )
            {
                return a.m_index == b.m_index;
            }
            friend bool operator!=( const basic_iterator& a, const basic_iterator& b )
            {
                return a.m_index != b.m_index;
            }

        private:
            void skip()
            {
                while ( m_index < m_map->m_used.size() && !m_map->m_used[ m_index ] ) ++m_index;
            }
            map_type* m_map = nullptr;
            std::size_t m_index = 0;
            friend class flat_hash_map;
        };
        using iterator = basic_iterator<false>;
        using const_iterator = basic_iterator<true>;

        flat_hash_map() = default;

        [[nodiscard]] std::size_t size() const noexcept { return m_size; }
        [[nodiscard]] bool empty() const noexcept { return m_size == 0; }

        iterator begin() { return iterator( this, 0 ); }
        iterator end() { return iterator( this, m_used.size() ); }
        const_iterator begin() const { return const_iterator( this, 0 ); }
        const_iterator end() const { return const_iterator( this, m_used.size() ); }

        void clear()
        {
            m_slots.clear();
            m_used.clear();
            m_size = 0;
        }

        void reserve( std::size_t n )
        {
            std::size_t cap = 16;
            while ( cap < 2 * n ) cap *= 2;
            if ( cap > m_used.size() ) rehash( cap );
        }

        iterator find( const Key& k )
        {
            const std::size_t i = locate( k );
            return i == npos ? end() : iterator( this, i );
        }
        const_iterator find( const Key& k ) const
        {
            const std::size_t i = locate( k );
            return i == npos ? end() : const_iterator( this, i );
        }
        [[nodiscard]] std::size_t count( const Key& k ) const { return locate( k ) == npos ? 0 : 1; }

        Value& at( const Key& k )
        {
            const std::size_t i = locate( k );
            if ( i == npos ) throw std::out_of_range( "flat_hash_map::at" );
            return m_slots[ i ].second;
        }
        const Value& at( const Key& k ) const
        {
            const std::size_t i = locate( k );
            if ( i == npos ) throw std::out_of_range( "flat_hash_map::at" );
            return m_slots[ i ].second;
        }

        Value& operator[]( const Key& k ) { return m_slots[ insert_slot( k, Value{} ).first ].second; }

        std::pair<iterator, bool> emplace( const Key& k, Value v )
        {
            const auto [ i, inserted ] = insert_slot( k, std::move( v ) );
            return { iterator( this, i ), inserted };
        }
        std::pair<iterator, bool> insert( const value_type& kv ) { return emplace( kv.first, kv.second ); }

        std::size_t erase( const Key& k )
        {
            std::size_t i = locate( k );
            if ( i == npos ) return 0;
            erase_slot( i );
            return 1;
        }
        void erase( iterator it ) { erase_slot( it.m_index ); }

    private:
        static constexpr std::size_t npos = static_cast<std::size_t>( -1 );

        std::size_t mask() const noexcept { return m_used.size() - 1; }

        std::size_t locate( const Key& k ) const
        {
            if ( m_used.empty() ) return npos;
            for ( std::size_t i = Hash{}( k )&mask();; i = ( i + 1 ) & mask() )
            {
                if ( !m_used[ i ] ) return npos;
                if ( m_slots[ i ].first == k ) return i;
            }
        }

        std::pair<std::size_t, bool> insert_slot( const Key& k, Value&& v )
        {
            if ( const std::size_t i = locate( k ); i != npos ) return { i, false };
            if ( 2 * ( m_size + 1 ) > m_used.size() ) rehash( m_used.empty() ? 16 : 2 * m_used.size() );
            std::size_t i = Hash{}( k )&mask();
            while ( m_used[ i ] ) i = ( i + 1 ) & mask();
            m_slots[ i ] = value_type( k, std::move( v ) );
            m_used[ i ] = 1;
            ++m_size;
            return { i, true };
        }

        // Moves later members of the run into the hole, so no tombstones are needed.
        void erase_slot( std::size_t i )
        {
            m_used[ i ] = 0;
            --m_size;
            for ( std::size_t j = ( i + 1 ) & mask(); m_used[ j ]; j = ( j + 1 ) & mask() )
            {
                const std::size_t home = Hash{}( m_slots[ j ].first ) & mask();
                // Move j to the hole i unless its home lies cyclically in ( i, j ].
                const bool keep = i <= j ? ( i < home && home <= j ) : ( i < home || home <= j );
                if ( keep ) continue;
                m_slots[ i ] = std::move( m_slots[ j ] );
                m_used[ i ] = 1;
                m_used[ j ] = 0;
                i = j;
            }
        }

        void rehash( std::size_t cap )
        {
            std::vector<value_type> old_slots = std::move( m_slots );
            std::vector<std::uint8_t> old_used = std::move( m_used );
            m_slots.assign( cap, value_type{} );
            m_used.assign( cap, 0 );
            m_size = 0;
            for ( std::size_t i = 0; i < old_used.size(); ++i )
            {
                if ( !old_used[ i ] ) continue;
                std::size_t j = Hash{}( old_slots[ i ].first ) & mask();
                while ( m_used[ j ] ) j = ( j + 1 ) & mask();
                m_slots[ j ] = std::move( old_slots[ i ] );
                m_used[ j ] = 1;
                ++m_size;
            }
        }

        std::vector<value_type> m_slots;
        std::vector<std::uint8_t> m_used;
        std::size_t m_size = 0;
    };

    template <class Key, class Hash>
    class flat_hash_set
    {
    public:
        [[nodiscard]] std::size_t size() const noexcept { return m_map.size(); }
        void reserve( std::size_t n ) { m_map.reserve( n ); }
        [[nodiscard]] bool contains( const Key& k ) const { return m_map.count( k ) != 0; }
        /// False if it is there already.
        bool insert( const Key& k ) { return m_map.emplace( k, {} ).second; }

    private:
        struct nothing
        {
        };
        flat_hash_map<Key, nothing, Hash> m_map;
    };

    /// The identity as a hash would cluster edge keys.
    struct mix_hash
    {
        std::size_t operator()( std::uint64_t x ) const noexcept
        {
            x ^= x >> 30;
            x *= 0xBF58476D1CE4E5B9ull;
            x ^= x >> 27;
            x *= 0x94D049BB133111EBull;
            x ^= x >> 31;
            return static_cast<std::size_t>( x );
        }
    };
} // namespace tetramesh::support
