#pragma once
// Error-free transformations (Dekker 1971; Knuth, TAOCP 2; Shewchuk 1997).
// Every source file that includes this header needs the flags of
// tetramesh_apply_strict_fp(): with contraction to FMA or fast-math, the results are not
// exact. Overflow and underflow must not occur.

#include <cfloat>
#include <limits>

#if defined( __FAST_MATH__ )
#error "tetramesh numeric code must not be compiled with -ffast-math"
#endif

static_assert( std::numeric_limits<double>::is_iec559, "IEEE-754 binary64 required" );
static_assert( std::numeric_limits<double>::digits == 53, "binary64 required" );
#if defined( FLT_EVAL_METHOD )
static_assert( FLT_EVAL_METHOD == 0, "double expressions must be evaluated in double precision (no x87)" );
#endif

namespace tetramesh::numeric
{
    /// 2^-53
    inline constexpr double epsilon = 0x1p-53;

    inline constexpr double splitter = 134217729.0; // 2^27 + 1

    /// x = fl( a + b ), y = a + b - x
    inline void two_sum( double a, double b, double& x, double& y ) noexcept
    {
        x = a + b;
        const double bv = x - a;
        const double av = x - bv;
        const double br = b - bv;
        const double ar = a - av;
        y = ar + br;
    }

    /// The same for |a| >= |b| or a == 0.
    inline void fast_two_sum( double a, double b, double& x, double& y ) noexcept
    {
        x = a + b;
        const double bv = x - a;
        y = b - bv;
    }

    /// x = fl( a - b ), y = a - b - x
    inline void two_diff( double a, double b, double& x, double& y ) noexcept
    {
        x = a - b;
        const double bv = a - x;
        const double av = x + bv;
        const double br = bv - b;
        const double ar = a - av;
        y = ar + br;
    }

    /// a = hi + lo, each of at most 26 bits.
    inline void split( double a, double& hi, double& lo ) noexcept
    {
        const double c = splitter * a;
        const double big = c - a;
        hi = c - big;
        lo = a - hi;
    }

    /// x = fl( a * b ), y = a * b - x
    inline void two_product( double a, double b, double& x, double& y ) noexcept
    {
        x = a * b;
        double ahi, alo, bhi, blo;
        split( a, ahi, alo );
        split( b, bhi, blo );
        const double err1 = x - ahi * bhi;
        const double err2 = err1 - alo * bhi;
        const double err3 = err2 - ahi * blo;
        y = alo * blo - err3;
    }

    /// b already split.
    inline void two_product_presplit( double a, double b, double bhi, double blo, double& x, double& y ) noexcept
    {
        x = a * b;
        double ahi, alo;
        split( a, ahi, alo );
        const double err1 = x - ahi * bhi;
        const double err2 = err1 - alo * bhi;
        const double err3 = err2 - ahi * blo;
        y = alo * blo - err3;
    }
} // namespace tetramesh::numeric
