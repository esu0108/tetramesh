#pragma once
// Random numbers that are the same on every platform.

#include <cstdint>

namespace tetramesh::support
{
    class splitmix64
    {
    public:
        explicit constexpr splitmix64( std::uint64_t seed ) noexcept : m_state( seed ) {}
        constexpr std::uint64_t next() noexcept
        {
            m_state += 0x9E3779B97F4A7C15ull;
            std::uint64_t z = m_state;
            z = ( z ^ ( z >> 30 ) ) * 0xBF58476D1CE4E5B9ull;
            z = ( z ^ ( z >> 27 ) ) * 0x94D049BB133111EBull;
            return z ^ ( z >> 31 );
        }
        /// Uniform in [ 0, 1 ).
        constexpr double next_double() noexcept { return static_cast<double>( next() >> 11 ) * 0x1.0p-53; }

    private:
        std::uint64_t m_state;
    };
} // namespace tetramesh::support
