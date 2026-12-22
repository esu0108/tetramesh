#pragma once
// Simple big integers for reference results, independent of the arithmetic of tetramesh.

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <initializer_list>
#include <vector>

namespace tetramesh::test
{
    class big_int
    {
    public:
        big_int() = default;
        explicit big_int( std::int64_t v )
        {
            if ( v < 0 )
            {
                m_neg = true;
                std::uint64_t m = static_cast<std::uint64_t>( -( v + 1 ) ) + 1u;
                set_u64( m );
            }
            else
            {
                set_u64( static_cast<std::uint64_t>( v ) );
            }
        }

        [[nodiscard]] int sign() const { return m_mag.empty() ? 0 : ( m_neg ? -1 : 1 ); }

        [[nodiscard]] big_int shifted_left( unsigned bits ) const
        {
            if ( m_mag.empty() ) return *this;
            big_int r;
            r.m_neg = m_neg;
            const unsigned words = bits / 32;
            const unsigned rem = bits % 32;
            r.m_mag.assign( words, 0u );
            std::uint32_t carry = 0;
            for ( std::uint32_t w : m_mag )
            {
                if ( rem == 0 )
                {
                    r.m_mag.push_back( w );
                }
                else
                {
                    r.m_mag.push_back( ( w << rem ) | carry );
                    carry = w >> ( 32 - rem );
                }
            }
            if ( carry != 0 ) r.m_mag.push_back( carry );
            r.trim();
            return r;
        }

        friend big_int operator-( const big_int& a )
        {
            big_int r = a;
            if ( !r.m_mag.empty() ) r.m_neg = !r.m_neg;
            return r;
        }

        friend big_int operator+( const big_int& a, const big_int& b )
        {
            if ( a.m_neg == b.m_neg )
            {
                big_int r;
                r.m_mag = add_mag( a.m_mag, b.m_mag );
                r.m_neg = a.m_neg;
                r.trim();
                return r;
            }
            const int c = cmp_mag( a.m_mag, b.m_mag );
            if ( c == 0 ) return big_int{};
            big_int r;
            if ( c > 0 )
            {
                r.m_mag = sub_mag( a.m_mag, b.m_mag );
                r.m_neg = a.m_neg;
            }
            else
            {
                r.m_mag = sub_mag( b.m_mag, a.m_mag );
                r.m_neg = b.m_neg;
            }
            r.trim();
            return r;
        }

        friend big_int operator-( const big_int& a, const big_int& b ) { return a + ( -b ); }

        friend big_int operator*( const big_int& a, const big_int& b )
        {
            if ( a.m_mag.empty() || b.m_mag.empty() ) return big_int{};
            big_int r;
            r.m_mag.assign( a.m_mag.size() + b.m_mag.size(), 0u );
            for ( std::size_t i = 0; i < a.m_mag.size(); ++i )
            {
                std::uint64_t carry = 0;
                for ( std::size_t j = 0; j < b.m_mag.size(); ++j )
                {
                    const std::uint64_t cur =
                        static_cast<std::uint64_t>( a.m_mag[ i ] ) * b.m_mag[ j ] + r.m_mag[ i + j ] + carry;
                    r.m_mag[ i + j ] = static_cast<std::uint32_t>( cur );
                    carry = cur >> 32;
                }
                std::size_t k = i + b.m_mag.size();
                while ( carry != 0 )
                {
                    const std::uint64_t cur = static_cast<std::uint64_t>( r.m_mag[ k ] ) + carry;
                    r.m_mag[ k ] = static_cast<std::uint32_t>( cur );
                    carry = cur >> 32;
                    ++k;
                }
            }
            r.m_neg = a.m_neg != b.m_neg;
            r.trim();
            return r;
        }

        friend bool operator==( const big_int& a, const big_int& b )
        {
            return a.m_neg == b.m_neg && a.m_mag == b.m_mag;
        }

    private:
        void set_u64( std::uint64_t m )
        {
            m_mag.clear();
            while ( m != 0 )
            {
                m_mag.push_back( static_cast<std::uint32_t>( m ) );
                m >>= 32;
            }
            if ( m_mag.empty() ) m_neg = false;
        }
        void trim()
        {
            while ( !m_mag.empty() && m_mag.back() == 0 ) m_mag.pop_back();
            if ( m_mag.empty() ) m_neg = false;
        }
        static int cmp_mag( const std::vector<std::uint32_t>& a, const std::vector<std::uint32_t>& b )
        {
            if ( a.size() != b.size() ) return a.size() < b.size() ? -1 : 1;
            for ( std::size_t i = a.size(); i-- > 0; )
            {
                if ( a[ i ] != b[ i ] ) return a[ i ] < b[ i ] ? -1 : 1;
            }
            return 0;
        }
        static std::vector<std::uint32_t> add_mag( const std::vector<std::uint32_t>& a,
                                                   const std::vector<std::uint32_t>& b )
        {
            std::vector<std::uint32_t> r( std::max( a.size(), b.size() ) + 1, 0u );
            std::uint64_t carry = 0;
            for ( std::size_t i = 0; i < r.size(); ++i )
            {
                std::uint64_t s = carry;
                if ( i < a.size() ) s += a[ i ];
                if ( i < b.size() ) s += b[ i ];
                r[ i ] = static_cast<std::uint32_t>( s );
                carry = s >> 32;
            }
            return r;
        }
        // |a| >= |b|
        static std::vector<std::uint32_t> sub_mag( const std::vector<std::uint32_t>& a,
                                                   const std::vector<std::uint32_t>& b )
        {
            std::vector<std::uint32_t> r( a.size(), 0u );
            std::int64_t borrow = 0;
            for ( std::size_t i = 0; i < a.size(); ++i )
            {
                std::int64_t d = static_cast<std::int64_t>( a[ i ] ) - borrow -
                                 ( i < b.size() ? static_cast<std::int64_t>( b[ i ] ) : 0 );
                borrow = 0;
                if ( d < 0 )
                {
                    d += ( std::int64_t{ 1 } << 32 );
                    borrow = 1;
                }
                r[ i ] = static_cast<std::uint32_t>( d );
            }
            assert( borrow == 0 );
            return r;
        }

        std::vector<std::uint32_t> m_mag;
        bool m_neg = false;
    };

    /// mant * 2^exp
    struct dyadic
    {
        big_int mant;
        int exp = 0;
    };

    inline dyadic to_dyadic( double v )
    {
        assert( std::isfinite( v ) );
        if ( v == 0.0 ) return {};
        int e = 0;
        const double f = std::frexp( v, &e );
        return { big_int( static_cast<std::int64_t>( std::ldexp( f, 53 ) ) ), e - 53 };
    }

    inline dyadic operator*( const dyadic& a, const dyadic& b )
    {
        return { a.mant * b.mant, a.exp + b.exp };
    }

    inline dyadic operator+( const dyadic& a, const dyadic& b )
    {
        if ( a.mant.sign() == 0 ) return b;
        if ( b.mant.sign() == 0 ) return a;
        const int e = std::min( a.exp, b.exp );
        return { a.mant.shifted_left( static_cast<unsigned>( a.exp - e ) ) +
                     b.mant.shifted_left( static_cast<unsigned>( b.exp - e ) ),
                 e };
    }

    inline bool exactly_equal( const dyadic& a, const dyadic& b )
    {
        const dyadic d = a + dyadic{ -b.mant, b.exp };
        return d.mant.sign() == 0;
    }

    /// The doubles as integers with a common power of two as scale, which does not change
    /// signs.
    inline std::vector<big_int> to_common_scale( std::initializer_list<double> values )
    {
        struct mantissa_exponent
        {
            std::int64_t mant;
            int exp;
        };
        std::vector<mantissa_exponent> mparts;
        int emin = 1 << 20;
        for ( double v : values )
        {
            assert( std::isfinite( v ) );
            if ( v == 0.0 )
            {
                mparts.push_back( { 0, 0 } );
                continue;
            }
            int e = 0;
            const double f = std::frexp( v, &e ); // v = f * 2^e
            const auto m = static_cast<std::int64_t>( std::ldexp( f, 53 ) );
            mparts.push_back( { m, e - 53 } );
            emin = std::min( emin, e - 53 );
        }
        std::vector<big_int> out;
        out.reserve( mparts.size() );
        for ( const mantissa_exponent& p : mparts )
        {
            if ( p.mant == 0 )
            {
                out.emplace_back();
            }
            else
            {
                out.push_back( big_int( p.mant ).shifted_left( static_cast<unsigned>( p.exp - emin ) ) );
            }
        }
        return out;
    }
} // namespace tetramesh::test
