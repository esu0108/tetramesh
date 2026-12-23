#pragma once
// parallel_for( n, grain, threads, f ) calls f( begin, end ) for the chunks of [ 0, n ).
// They depend only on n and grain, so results combined in the order of the chunks do not
// depend on the number of threads (0: all hardware threads). A call inside a parallel
// loop runs sequentially. The exception of the lowest chunk that throws is passed on.

#include "tetramesh/support/function_ref.hpp"

#include <algorithm>
#include <atomic>
#include <cstddef>
#include <vector>

namespace tetramesh::support
{
    /// 0: all hardware threads.
    [[nodiscard]] unsigned resolve_threads( unsigned threads ) noexcept;

    void parallel_for( std::size_t n, std::size_t grain, unsigned threads,
                       function_ref<void( std::size_t, std::size_t )> f );

    /// out[ k ] = f( begin, end ) of chunk k.
    template <class T, class F>
    std::vector<T> map_chunks( std::size_t n, std::size_t grain, unsigned threads, F&& f )
    {
        if ( grain == 0 ) grain = 1;
        const std::size_t chunks = ( n + grain - 1 ) / grain;
        std::vector<T> out( chunks );
        parallel_for( n, grain, threads,
                      [ & ]( std::size_t b, std::size_t e )
                      {
                          out[ b / grain ] = f( b, e );
                      } );
        return out;
    }

    /// Sorts by `less`. If equal values can be told apart, it must be a total order, or
    /// the result depends on the threads.
    template <class T, class Less>
    void parallel_sort( std::vector<T>& v, Less less, unsigned threads, std::size_t grain = std::size_t{ 1 } << 15 )
    {
        const std::size_t n = v.size();
        if ( grain == 0 ) grain = 1;
        if ( n <= grain || resolve_threads( threads ) == 1 )
        {
            std::sort( v.begin(), v.end(), less );
            return;
        }
        parallel_for( n, grain, threads,
                      [ & ]( std::size_t b, std::size_t e )
                      {
                          std::sort( v.begin() + static_cast<std::ptrdiff_t>( b ),
                                     v.begin() + static_cast<std::ptrdiff_t>( e ), less );
                      } );
        std::vector<T> buffer( n );
        std::vector<T>* from = &v;
        std::vector<T>* to = &buffer;
        for ( std::size_t width = grain; width < n; width *= 2 )
        {
            const std::size_t pairs = ( n + 2 * width - 1 ) / ( 2 * width );
            parallel_for( pairs, 1, threads,
                          [ & ]( std::size_t pb, std::size_t pe )
                          {
                              for ( std::size_t p = pb; p < pe; ++p )
                              {
                                  const std::size_t lo = p * 2 * width;
                                  const std::size_t mid = std::min( n, lo + width );
                                  const std::size_t hi = std::min( n, lo + 2 * width );
                                  const auto at = []( std::vector<T>& x, std::size_t i )
                                  {
                                      return x.begin() + static_cast<std::ptrdiff_t>( i );
                                  };
                                  std::merge( std::make_move_iterator( at( *from, lo ) ),
                                              std::make_move_iterator( at( *from, mid ) ),
                                              std::make_move_iterator( at( *from, mid ) ),
                                              std::make_move_iterator( at( *from, hi ) ), at( *to, lo ), less );
                              }
                          } );
            std::swap( from, to );
        }
        if ( from != &v ) v = std::move( *from );
    }

    /// parallel_sort() for values that `less` orders first by bucket_of( value ), a number
    /// below `buckets`; fast if the buckets are small. Returns where each bucket starts, and
    /// the end.
    template <class T, class BucketOf, class Less>
    std::vector<std::size_t> bucket_sort( std::vector<T>& v, std::size_t buckets, BucketOf bucket_of, Less less,
                                          unsigned threads )
    {
        constexpr std::size_t grain = std::size_t{ 1 } << 14;
        const bool shared = v.size() > grain && resolve_threads( threads ) > 1;
        // Returns the value before.
        const auto increment = [ shared ]( std::size_t& x )
        {
            return shared ? std::atomic_ref<std::size_t>( x ).fetch_add( 1, std::memory_order_relaxed ) : x++;
        };
        // One place further, so that they are the starts after the values were moved.
        std::vector<std::size_t> start( buckets + 2, 0 );
        parallel_for( v.size(), grain, threads,
                      [ & ]( std::size_t b, std::size_t e )
                      {
                          for ( std::size_t i = b; i < e; ++i ) increment( start[ bucket_of( v[ i ] ) + 2 ] );
                      } );
        for ( std::size_t k = 2; k < start.size(); ++k ) start[ k ] += start[ k - 1 ];
        std::vector<T> sorted( v.size() );
        parallel_for( v.size(), grain, threads,
                      [ & ]( std::size_t b, std::size_t e )
                      {
                          for ( std::size_t i = b; i < e; ++i )
                              sorted[ increment( start[ bucket_of( v[ i ] ) + 1 ] ) ] = std::move( v[ i ] );
                      } );
        v = std::move( sorted );
        start.pop_back();
        const auto at = [ & ]( std::size_t k )
        {
            return v.begin() + static_cast<std::ptrdiff_t>( start[ k ] );
        };
        parallel_for( buckets, 1024, threads,
                      [ & ]( std::size_t b, std::size_t e )
                      {
                          for ( std::size_t k = b; k < e; ++k ) std::sort( at( k ), at( k + 1 ), less );
                      } );
        return start;
    }
} // namespace tetramesh::support
