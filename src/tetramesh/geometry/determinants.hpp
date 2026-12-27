#pragma once
// The determinants of the predicates for any number type, and the error of their values in double.

#include "tetramesh/geometry/point_store.hpp"
#include "tetramesh/numeric/expansion.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>

namespace tetramesh::geometry::detail
{
    // A number that is not negative, and whose difference is the sum. A determinant of these is
    // the sum of the absolute values of its terms.
    struct magnitude
    {
        double value;

        friend magnitude operator+( magnitude a, magnitude b ) noexcept { return { a.value + b.value }; }
        friend magnitude operator-( magnitude a, magnitude b ) noexcept { return { a.value + b.value }; }
        friend magnitude operator*( magnitude a, magnitude b ) noexcept { return { a.value * b.value }; }
    };

    template <typename T>
    T tidied( const T& x )
    {
        return x;
    }
    // Keeps products of it short.
    inline numeric::expansion tidied( const numeric::expansion& x )
    {
        return x.compressed();
    }
    // An interval has a better one.
    template <typename T>
    T square( const T& x )
    {
        return x * x;
    }

    // Rows a - d, b - d, c - d. Opposite in sign to orient3d.
    template <typename T>
    T orient3d_determinant( const std::array<T, 3>& ad, const std::array<T, 3>& bd, const std::array<T, 3>& cd )
    {
        const auto& [ adx, ady, adz ] = ad;
        const auto& [ bdx, bdy, bdz ] = bd;
        const auto& [ cdx, cdy, cdz ] = cd;
        return adz * ( bdx * cdy - cdx * bdy ) + bdz * ( cdx * ady - adx * cdy ) + cdz * ( adx * bdy - bdx * ady );
    }

    // Rows a - e, b - e, c - e, d - e. Opposite in sign to insphere.
    template <typename T>
    T insphere_determinant( const std::array<T, 3>& ae, const std::array<T, 3>& be, const std::array<T, 3>& ce,
                            const std::array<T, 3>& de )
    {
        const auto& [ aex, aey, aez ] = ae;
        const auto& [ bex, bey, bez ] = be;
        const auto& [ cex, cey, cez ] = ce;
        const auto& [ dex, dey, dez ] = de;

        const T ab = tidied( aex * bey - bex * aey );
        const T bc = tidied( bex * cey - cex * bey );
        const T cd = tidied( cex * dey - dex * cey );
        const T da = tidied( dex * aey - aex * dey );
        const T ac = tidied( aex * cey - cex * aey );
        const T bd = tidied( bex * dey - dex * bey );

        const T abc = tidied( aez * bc - bez * ac + cez * ab );
        const T bcd = tidied( bez * cd - cez * bd + dez * bc );
        const T cda = tidied( cez * da + dez * ac + aez * cd );
        const T dab = tidied( dez * ab + aez * bd + bez * da );

        const T alift = tidied( square( aex ) + square( aey ) + square( aez ) );
        const T blift = tidied( square( bex ) + square( bey ) + square( bez ) );
        const T clift = tidied( square( cex ) + square( cey ) + square( cez ) );
        const T dlift = tidied( square( dex ) + square( dey ) + square( dez ) );

        return ( dlift * abc - clift * dab ) + ( blift * cda - alift * bcd );
    }

    // For points in one plane. Rows a - p, b - p, c - p. u, v: the axes of the projection.
    template <typename T>
    T circle_determinant( const std::array<T, 3>& ap, const std::array<T, 3>& bp, const std::array<T, 3>& cp,
                          std::size_t u, std::size_t v )
    {
        // The lengths are those in 3D.
        const auto lift = []( const std::array<T, 3>& d )
        {
            return tidied( square( d[ 0 ] ) + square( d[ 1 ] ) + square( d[ 2 ] ) );
        };
        const T aw = lift( ap ), bw = lift( bp ), cw = lift( cp );
        return ap[ u ] * ( bp[ v ] * cw - bw * cp[ v ] ) - ap[ v ] * ( bp[ u ] * cw - bw * cp[ u ] ) +
               aw * ( bp[ u ] * cp[ v ] - bp[ v ] * cp[ u ] );
    }

    // With xt the rounded differences, D the determinant and P the same expression with absolute
    // values and only +: |fl(D(xt)) - D(xt)| <= theta P(|xt|). P is a sum of `terms` products of
    // `degree` differences each. docs/en/numerics.md, sections 4 and 6.
    struct determinant_shape
    {
        int degree;
        double terms;
        double theta;
    };
    inline constexpr double unit_roundoff = 0x1p-53;
    inline constexpr determinant_shape orient3d_shape{ 3, 6, 8 * unit_roundoff };
    inline constexpr determinant_shape insphere_shape{ 5, 72, 16 * unit_roundoff };
    inline constexpr determinant_shape circle_shape{ 4, 18, 16 * unit_roundoff };

    // The rounded differences between N points and the point w.
    template <std::size_t N>
    struct rounded_differences
    {
        std::array<std::array<double, 3>, N> v;
        std::array<double, N> point_error; // of both points, on every axis

        rounded_differences( const point_store& s, const std::array<index_t, N>& points, index_t w ) noexcept
        {
            const point3d& pw = s.approx( w );
            const double error = s.approx_error( w );
            for ( std::size_t i = 0; i < N; ++i )
            {
                const point3d& pu = s.approx( points[ i ] );
                for ( std::size_t k = 0; k < 3; ++k ) v[ i ][ k ] = pu[ k ] - pw[ k ];
                point_error[ i ] = s.approx_error( points[ i ] ) + error;
            }
        }

        // Bounds the error of a difference, given that of the points and |xt|.
        static double error( double of_points, double difference ) noexcept
        {
            return ( of_points + 2.0 * unit_roundoff * difference ) * ( 1.0 + 4.0 * unit_roundoff );
        }
        // |xt| + grow * e
        [[nodiscard]] std::array<std::array<magnitude, 3>, N> magnitudes( double grow ) const noexcept
        {
            std::array<std::array<magnitude, 3>, N> m{};
            for ( std::size_t i = 0; i < N; ++i )
                for ( std::size_t k = 0; k < 3; ++k )
                {
                    const double x = std::fabs( v[ i ][ k ] );
                    m[ i ][ k ] = { x + grow * error( point_error[ i ], x ) };
                }
            return m;
        }

        // Bounds the error of a determinant of the rounded differences. Let w be the largest |xt|
        // plus the largest error e. The change by the errors is at most
        // terms degree e w^(degree - 1), and P(|xt|) <= terms w^degree.
        [[nodiscard]] double determinant_error( const determinant_shape& shape ) const noexcept
        {
            double largest = 0;
            for ( const auto& row : v )
                for ( const double d : row ) largest = std::max( largest, std::fabs( d ) );
            const double e = error( *std::max_element( point_error.begin(), point_error.end() ), largest );
            const double w = largest + e;
            double power = shape.terms;
            for ( int i = 1; i < shape.degree; ++i ) power *= w;
            // Relative bounds need normal numbers.
            if ( power * w < 0x1p-900 ) return std::numeric_limits<double>::infinity();
            return power * ( shape.degree * e + shape.theta * w ) * ( 1.0 + 32.0 * unit_roundoff );
        }
    };

    // u - v from the points that define them. T: exact if it is.
    template <typename T>
    std::array<T, 3> precise_difference( const point_store& s, index_t u, index_t v )
    {
        const affine_form fu = s.form( u ), fv = s.form( v );
        std::array<T, 3> r;
        for ( std::size_t axis = 0; axis < 3; ++axis )
        {
            const auto coordinate = [ & ]( index_t w )
            {
                return s.approx( w )[ axis ];
            };
            T x = T::difference( coordinate( fu.base ), coordinate( fv.base ) );
            for ( std::size_t k = 0; k < fu.terms; ++k )
                x = x + T::difference( coordinate( fu.to[ k ] ), coordinate( fu.base ) ).scaled( fu.coef[ k ] );
            for ( std::size_t k = 0; k < fv.terms; ++k )
                x = x + T::difference( coordinate( fv.to[ k ] ), coordinate( fv.base ) ).scaled( -fv.coef[ k ] );
            r[ axis ] = tidied( x );
        }
        return r;
    }
} // namespace tetramesh::geometry::detail
