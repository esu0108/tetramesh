#include "tetramesh/refine/candidate_lists.hpp"

#include "tetramesh/support/parallel.hpp"

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <utility>
#include <vector>

namespace tetramesh::refine
{
    namespace
    {
        bool by_tetrahedron( const candidate& a, const candidate& b )
        {
            return a.tetrahedron.id != b.tetrahedron.id ? a.tetrahedron.id < b.tetrahedron.id : a.order < b.order;
        }

        // The n-th smallest of the values that `get` returns.
        template <typename T, typename Get>
        T nth_smallest( std::span<const candidate> candidates, std::size_t n, Get&& get )
        {
            std::vector<T> values;
            values.reserve( candidates.size() );
            for ( const candidate& c : candidates ) values.push_back( get( c ) );
            const auto nth = values.begin() + static_cast<std::ptrdiff_t>( n );
            std::nth_element( values.begin(), nth, values.end() );
            return *nth;
        }
    } // namespace

    std::vector<candidate> split_off_first( std::vector<candidate>& candidates, double largest_usual_radius )
    {
        return split_off( candidates,
                          [ largest_usual_radius ]( const candidate& c )
                          {
                              return goes_first( c, largest_usual_radius );
                          } );
    }

    std::vector<candidate> split_off_after( std::vector<candidate>& candidates, std::size_t count )
    {
        if ( candidates.size() <= count ) return {};
        const auto first = nth_smallest<std::uint64_t>( candidates, count,
                                                        []( const candidate& c )
                                                        {
                                                            return c.order;
                                                        } );
        return split_off( candidates,
                          [ first ]( const candidate& c )
                          {
                              return c.order >= first;
                          } );
    }

    double median_radius( std::span<const candidate> candidates )
    {
        assert( !candidates.empty() );
        return nth_smallest<double>( candidates, candidates.size() / 2,
                                     []( const candidate& c )
                                     {
                                         return c.radius;
                                     } );
    }

    std::vector<queued_tetrahedron> in_queue_order( std::vector<candidate> candidates )
    {
        std::sort( candidates.begin(), candidates.end(),
                   []( const candidate& a, const candidate& b )
                   {
                       return a.order < b.order;
                   } );
        std::vector<queued_tetrahedron> tetrahedra;
        tetrahedra.reserve( candidates.size() );
        for ( const candidate& c : candidates ) tetrahedra.push_back( c.tetrahedron );
        return tetrahedra;
    }

    void waiting_candidates::hold( std::vector<candidate> candidates, double largest_usual_radius )
    {
        assert( empty() );
        if ( candidates.empty() ) return;
        m_held = std::move( candidates );
        m_largest_usual_radius = largest_usual_radius;
    }

    std::vector<candidate> waiting_candidates::join( std::vector<candidate> candidates )
    {
        std::vector<candidate> first = split_off_first( candidates, m_largest_usual_radius );
        m_joined.insert( m_joined.end(), candidates.begin(), candidates.end() );
        return first;
    }

    std::vector<candidate> waiting_candidates::take( unsigned threads )
    {
        std::vector<candidate> all = std::exchange( m_held, {} );
        std::vector<candidate> joined = std::exchange( m_joined, {} );
        m_largest_usual_radius = std::numeric_limits<double>::infinity();
        support::parallel_sort( joined, by_tetrahedron, threads );
        const auto middle = static_cast<std::ptrdiff_t>( all.size() );
        all.insert( all.end(), joined.begin(), joined.end() );
        std::inplace_merge( all.begin(), all.begin() + middle, all.end(), by_tetrahedron );
        // A tetrahedron can be queued more than once. The first one in the order of the queue
        // is kept.
        const auto repeated = std::ranges::unique( all, {},
                                                   []( const candidate& c )
                                                   {
                                                       return c.tetrahedron.id;
                                                   } );
        all.erase( repeated.begin(), repeated.end() );
        return all;
    }
} // namespace tetramesh::refine
