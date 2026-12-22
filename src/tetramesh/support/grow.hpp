#pragma once

#include <cstddef>
#include <vector>

namespace tetramesh::support
{
    /// Room for n elements. A large jump is allocated exactly, not up to twice as much.
    template <class T>
    void grow_capacity( std::vector<T>& v, std::size_t n )
    {
        if ( n > v.capacity() && n - v.size() > v.size() / 8 ) v.reserve( n );
    }

    template <class T>
    void grow_to( std::vector<T>& v, std::size_t n, const T& value )
    {
        if ( n <= v.size() ) return;
        grow_capacity( v, n );
        v.resize( n, value );
    }
} // namespace tetramesh::support
