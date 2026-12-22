#pragma once
// Exact sums of doubles (Shewchuk 1997). The components are in increasing order, do not
// overlap and are not zero (zero has none), so the last one has the sign of the sum. Up
// to `inline_capacity` components need no allocation.

#include <array>
#include <cstddef>
#include <span>
#include <vector>

namespace tetramesh::numeric
{
    class expansion
    {
    public:
        expansion() noexcept = default;
        explicit expansion( double value ) noexcept;
        expansion( const expansion& other );
        expansion( expansion&& other ) noexcept;
        expansion& operator=( const expansion& other );
        expansion& operator=( expansion&& other ) noexcept;
        ~expansion() = default;

        [[nodiscard]] static expansion difference( double a, double b );
        [[nodiscard]] static expansion product( double a, double b );

        friend expansion operator+( const expansion& e, const expansion& f );
        friend expansion operator-( const expansion& e, const expansion& f );
        friend expansion operator*( const expansion& e, const expansion& f );
        [[nodiscard]] expansion operator-() const;

        [[nodiscard]] expansion scaled( double b ) const;

        /// The same value with fewer components.
        [[nodiscard]] expansion compressed() const;

        /// -1, 0 or 1; exact.
        [[nodiscard]] int sign() const noexcept;

        /// Rounded.
        [[nodiscard]] double estimate() const noexcept;

        [[nodiscard]] std::span<const double> components() const noexcept { return { data(), m_size }; }
        [[nodiscard]] bool is_zero() const noexcept { return m_size == 0; }

        static constexpr std::size_t inline_capacity = 16;

    private:
        [[nodiscard]] const double* data() const noexcept { return m_on_heap ? m_heap.data() : m_inline.data(); }
        [[nodiscard]] double* data() noexcept { return m_on_heap ? m_heap.data() : m_inline.data(); }
        /// Room for `capacity` components, not initialized.
        double* prepare( std::size_t capacity );
        void copy_from( const expansion& other );

        std::array<double, inline_capacity> m_inline; // the first m_size are used
        std::vector<double> m_heap;
        std::size_t m_size = 0;
        bool m_on_heap = false;
    };

    /// Kernels on arrays; each returns the number of components of h. h needs room for
    /// elen + flen (sum) or 2 * elen (scale) components.
    std::size_t fast_expansion_sum_zeroelim( std::span<const double> e, std::span<const double> f, double* h ) noexcept;
    std::size_t scale_expansion_zeroelim( std::span<const double> e, double b, double* h ) noexcept;
    /// h may be e.
    std::size_t compress( std::span<const double> e, double* h ) noexcept;

    /// a * b - c, compiled with the flags of the library: tests detect contraction to FMA
    /// with it.
    double contraction_canary( double a, double b, double c ) noexcept;
} // namespace tetramesh::numeric
