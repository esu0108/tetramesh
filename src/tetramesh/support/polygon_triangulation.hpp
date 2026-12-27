#pragma once
// The best triangulation of a polygon, by dynamic programming over the parts between two of
// its vertices (Klincsek 1980).

#include <array>
#include <cstddef>
#include <span>
#include <vector>

namespace tetramesh::support
{
    template <typename Value>
    class polygon_triangulation
    {
    public:
        /// Of the vertices i, ..., j.
        struct part
        {
            Value value{};
            std::size_t apex = 0; ///< of the triangle at the edge ij
        };

        /// storage: n * n parts for n >= 3 vertices, which must outlive this.
        polygon_triangulation( std::span<part> storage, std::size_t n ) : m_parts( storage ), m_n( n ) {}

        /// side: the value of a side of the polygon. bound: parts that are not better are of no use.
        /// join( i, k, j, left, right, best ): the value of the triangle ikj with the parts of ik
        /// and kj; any that is not better than `best` if that is not either.
        template <typename Better, typename Join>
        void run( const Value& side, const Value& bound, const Better& is_better, const Join& join )
        {
            for ( std::size_t i = 0; i + 1 < m_n; ++i ) at( i, i + 1 ).value = side;
            for ( std::size_t length = 2; length < m_n; ++length )
                for ( std::size_t i = 0; i + length < m_n; ++i )
                {
                    const std::size_t j = i + length;
                    part best{ bound };
                    for ( std::size_t k = i + 1; k < j; ++k )
                    {
                        const Value value = join( i, k, j, at( i, k ).value, at( k, j ).value, best.value );
                        if ( is_better( value, best.value ) ) best = { value, k };
                    }
                    at( i, j ) = best;
                }
        }

        /// Of the whole polygon.
        [[nodiscard]] const Value& value() const { return at( 0, m_n - 1 ).value; }

        /// Calls f( i, k, j ), i < k < j, for its triangles. Only if value() is better than the bound.
        template <typename F>
        void for_each_triangle( F&& f ) const
        {
            std::vector<std::array<std::size_t, 2>> open{ { 0, m_n - 1 } };
            while ( !open.empty() )
            {
                const auto [ i, j ] = open.back();
                open.pop_back();
                if ( j == i + 1 ) continue;
                const std::size_t k = at( i, j ).apex;
                f( i, k, j );
                open.push_back( { i, k } );
                open.push_back( { k, j } );
            }
        }

    private:
        part& at( std::size_t i, std::size_t j ) { return m_parts[ i * m_n + j ]; }
        const part& at( std::size_t i, std::size_t j ) const { return m_parts[ i * m_n + j ]; }

        std::span<part> m_parts;
        std::size_t m_n;
    };
} // namespace tetramesh::support
