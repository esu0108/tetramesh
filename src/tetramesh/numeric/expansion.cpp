#include "tetramesh/numeric/expansion.hpp"

#include "tetramesh/numeric/eft.hpp"

#include <algorithm>
#include <utility>

namespace tetramesh::numeric
{
    namespace
    {
        // A single zero becomes the empty expansion.
        std::size_t normalize_zero( double* h, std::size_t n ) noexcept
        {
            return ( n == 1 && h[ 0 ] == 0.0 ) ? 0 : n;
        }

        // Shewchuk's test for |enow| < |fnow|, with his rule for ties.
        inline bool take_e( double enow, double fnow ) noexcept
        {
            return ( fnow > enow ) == ( fnow > -enow );
        }
    } // namespace

    std::size_t fast_expansion_sum_zeroelim( std::span<const double> e, std::span<const double> f, double* h ) noexcept
    {
        const std::size_t elen = e.size();
        const std::size_t flen = f.size();
        if ( elen == 0 )
        {
            std::copy( f.begin(), f.end(), h );
            return flen;
        }
        if ( flen == 0 )
        {
            std::copy( e.begin(), e.end(), h );
            return elen;
        }

        std::size_t ei = 0;
        std::size_t fi = 0;
        double q;
        if ( take_e( e[ 0 ], f[ 0 ] ) )
        {
            q = e[ ei++ ];
        }
        else
        {
            q = f[ fi++ ];
        }

        std::size_t hi = 0;
        double qnew;
        double hh;
        if ( ei < elen && fi < flen )
        {
            if ( take_e( e[ ei ], f[ fi ] ) )
            {
                fast_two_sum( e[ ei++ ], q, qnew, hh );
            }
            else
            {
                fast_two_sum( f[ fi++ ], q, qnew, hh );
            }
            q = qnew;
            if ( hh != 0.0 ) h[ hi++ ] = hh;
            while ( ei < elen && fi < flen )
            {
                if ( take_e( e[ ei ], f[ fi ] ) )
                {
                    two_sum( q, e[ ei++ ], qnew, hh );
                }
                else
                {
                    two_sum( q, f[ fi++ ], qnew, hh );
                }
                q = qnew;
                if ( hh != 0.0 ) h[ hi++ ] = hh;
            }
        }
        while ( ei < elen )
        {
            two_sum( q, e[ ei++ ], qnew, hh );
            q = qnew;
            if ( hh != 0.0 ) h[ hi++ ] = hh;
        }
        while ( fi < flen )
        {
            two_sum( q, f[ fi++ ], qnew, hh );
            q = qnew;
            if ( hh != 0.0 ) h[ hi++ ] = hh;
        }
        if ( q != 0.0 || hi == 0 ) h[ hi++ ] = q;
        return normalize_zero( h, hi );
    }

    std::size_t scale_expansion_zeroelim( std::span<const double> e, double b, double* h ) noexcept
    {
        if ( e.empty() || b == 0.0 )
        {
            return 0;
        }
        double bhi;
        double blo;
        split( b, bhi, blo );

        double q;
        double hh;
        two_product_presplit( e[ 0 ], b, bhi, blo, q, hh );
        std::size_t hi = 0;
        if ( hh != 0.0 ) h[ hi++ ] = hh;
        for ( std::size_t i = 1; i < e.size(); ++i )
        {
            double p1;
            double p0;
            double sum;
            two_product_presplit( e[ i ], b, bhi, blo, p1, p0 );
            two_sum( q, p0, sum, hh );
            if ( hh != 0.0 ) h[ hi++ ] = hh;
            fast_two_sum( p1, sum, q, hh );
            if ( hh != 0.0 ) h[ hi++ ] = hh;
        }
        if ( q != 0.0 || hi == 0 ) h[ hi++ ] = q;
        return normalize_zero( h, hi );
    }

    std::size_t compress( std::span<const double> e, double* h ) noexcept
    {
        // Shewchuk's COMPRESS.
        if ( e.empty() ) return 0;
        const std::size_t n = e.size();
        std::size_t bottom = n - 1;
        double q_big = e[ bottom ];
        for ( std::size_t i = n - 1; i-- > 0; )
        {
            double q_new = 0.0, q_small = 0.0;
            fast_two_sum( q_big, e[ i ], q_new, q_small );
            if ( q_small != 0.0 )
            {
                h[ bottom-- ] = q_new;
                q_big = q_small;
            }
            else
            {
                q_big = q_new;
            }
        }
        std::size_t top = 0;
        for ( std::size_t i = bottom + 1; i < n; ++i )
        {
            double q_new = 0.0, q_small = 0.0;
            fast_two_sum( h[ i ], q_big, q_new, q_small );
            if ( q_small != 0.0 ) h[ top++ ] = q_small;
            q_big = q_new;
        }
        h[ top ] = q_big;
        return normalize_zero( h, top + 1 );
    }

    double contraction_canary( double a, double b, double c ) noexcept
    {
        return a * b - c;
    }

    expansion::expansion( double value ) noexcept
    {
        if ( value != 0.0 )
        {
            m_inline[ 0 ] = value;
            m_size = 1;
        }
    }

    void expansion::copy_from( const expansion& other )
    {
        double* dst = prepare( other.m_size );
        const double* src = other.data();
        std::copy( src, src + other.m_size, dst );
        m_size = other.m_size;
    }

    expansion::expansion( const expansion& other )
    {
        copy_from( other );
    }

    expansion::expansion( expansion&& other ) noexcept
        : m_heap( std::move( other.m_heap ) ), m_size( other.m_size ), m_on_heap( other.m_on_heap )
    {
        if ( !m_on_heap ) std::copy( other.m_inline.data(), other.m_inline.data() + m_size, m_inline.data() );
        other.m_size = 0;
        other.m_on_heap = false;
    }

    expansion& expansion::operator=( const expansion& other )
    {
        if ( this != &other ) copy_from( other );
        return *this;
    }

    expansion& expansion::operator=( expansion&& other ) noexcept
    {
        if ( this == &other ) return *this;
        m_heap = std::move( other.m_heap );
        m_size = other.m_size;
        m_on_heap = other.m_on_heap;
        if ( !m_on_heap ) std::copy( other.m_inline.data(), other.m_inline.data() + m_size, m_inline.data() );
        other.m_size = 0;
        other.m_on_heap = false;
        return *this;
    }

    double* expansion::prepare( std::size_t capacity )
    {
        if ( capacity <= inline_capacity )
        {
            m_on_heap = false;
            return m_inline.data();
        }
        m_heap.resize( capacity );
        m_on_heap = true;
        return m_heap.data();
    }

    expansion expansion::difference( double a, double b )
    {
        double x;
        double y;
        two_diff( a, b, x, y );
        expansion r;
        if ( y != 0.0 ) r.m_inline[ r.m_size++ ] = y;
        if ( x != 0.0 ) r.m_inline[ r.m_size++ ] = x;
        return r;
    }

    expansion expansion::product( double a, double b )
    {
        double x;
        double y;
        two_product( a, b, x, y );
        expansion r;
        if ( y != 0.0 ) r.m_inline[ r.m_size++ ] = y;
        if ( x != 0.0 ) r.m_inline[ r.m_size++ ] = x;
        return r;
    }

    expansion operator+( const expansion& e, const expansion& f )
    {
        if ( e.m_size == 0 ) return f;
        if ( f.m_size == 0 ) return e;
        expansion r;
        double* h = r.prepare( e.m_size + f.m_size );
        r.m_size = fast_expansion_sum_zeroelim( e.components(), f.components(), h );
        return r;
    }

    expansion expansion::operator-() const
    {
        expansion r = *this;
        double* d = r.data();
        for ( std::size_t i = 0; i < r.m_size; ++i ) d[ i ] = -d[ i ];
        return r;
    }

    expansion operator-( const expansion& e, const expansion& f )
    {
        return e + ( -f );
    }

    expansion expansion::scaled( double b ) const
    {
        expansion r;
        double* h = r.prepare( 2 * m_size );
        r.m_size = scale_expansion_zeroelim( components(), b, h );
        return r;
    }

    expansion operator*( const expansion& e, const expansion& f )
    {
        if ( e.m_size == 0 || f.m_size == 0 ) return {};
        if ( e.m_size == 1 && f.m_size == 1 ) return expansion::product( e.data()[ 0 ], f.data()[ 0 ] );
        // The longer one times each component of the shorter one.
        const expansion& lng = e.m_size >= f.m_size ? e : f;
        const expansion& sht = e.m_size >= f.m_size ? f : e;
        if ( sht.m_size == 1 ) return lng.scaled( sht.data()[ 0 ] );
        expansion acc;
        for ( double b : sht.components() )
        {
            acc = acc + lng.scaled( b );
        }
        return acc;
    }

    expansion expansion::compressed() const
    {
        expansion r;
        double* h = r.prepare( m_size );
        r.m_size = compress( components(), h );
        return r;
    }

    int expansion::sign() const noexcept
    {
        if ( m_size == 0 ) return 0;
        return data()[ m_size - 1 ] > 0.0 ? 1 : -1;
    }

    double expansion::estimate() const noexcept
    {
        double s = 0.0;
        for ( double v : components() ) s += v;
        return s;
    }
} // namespace tetramesh::numeric
