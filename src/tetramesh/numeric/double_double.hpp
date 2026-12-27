#pragma once
// A number as the sum of two doubles: about 32 digits, much faster than an expansion, not exact.

#include "tetramesh/numeric/eft.hpp"

namespace tetramesh::numeric
{
    struct double_double
    {
        double high = 0;
        double low = 0;

        [[nodiscard]] static double_double difference( double a, double b ) noexcept
        {
            double_double r;
            two_diff( a, b, r.high, r.low );
            return r;
        }
        [[nodiscard]] double_double scaled( double b ) const noexcept { return *this * double_double{ b, 0 }; }
        [[nodiscard]] double estimate() const noexcept { return high; }

        friend double_double operator+( const double_double& a, const double_double& b ) noexcept
        {
            double sum = 0, rest = 0;
            two_sum( a.high, b.high, sum, rest );
            return normalized( sum, rest + ( a.low + b.low ) );
        }
        friend double_double operator-( const double_double& a, const double_double& b ) noexcept
        {
            return a + double_double{ -b.high, -b.low };
        }
        friend double_double operator*( const double_double& a, const double_double& b ) noexcept
        {
            double product = 0, rest = 0;
            two_product( a.high, b.high, product, rest );
            return normalized( product, rest + ( a.high * b.low + a.low * b.high ) );
        }

    private:
        static double_double normalized( double high, double low ) noexcept
        {
            double_double r;
            two_sum( high, low, r.high, r.low );
            return r;
        }
    };
} // namespace tetramesh::numeric
