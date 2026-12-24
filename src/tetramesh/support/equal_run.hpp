#pragma once

#include <algorithm>
#include <cstddef>
#include <functional>
#include <span>

namespace tetramesh::support
{
    /// The values from `first` on that are the same as v[ first ], where the same values are next
    /// to each other. key( value ): what decides. first must be below v.size().
    template <class T, class Key = std::identity>
    [[nodiscard]] std::span<const T> equal_run( std::span<const T> v, std::size_t first, Key key = {} )
    {
        const std::span<const T> rest = v.subspan( first );
        const auto end = std::find_if( rest.begin(), rest.end(),
                                       [ & ]( const T& x )
                                       {
                                           return !( std::invoke( key, x ) == std::invoke( key, rest.front() ) );
                                       } );
        return rest.first( static_cast<std::size_t>( end - rest.begin() ) );
    }
} // namespace tetramesh::support
