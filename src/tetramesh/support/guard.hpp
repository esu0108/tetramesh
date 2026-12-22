#pragma once
// Turns failed allocations into error_code::out_of_memory. Exceptions of the user's
// functions pass through.

#include <tetramesh/result.hpp>

#include <new>
#include <stdexcept>
#include <string>

namespace tetramesh::support
{
    template <class F>
    auto guard_memory( const char* who, F&& f ) -> decltype( f() )
    {
        try
        {
            return f();
        }
        catch ( const std::bad_alloc& )
        {
            return error{ error_code::out_of_memory, std::string( who ) + ": out of memory" };
        }
        catch ( const std::length_error& )
        {
            return error{ error_code::out_of_memory, std::string( who ) + ": a size limit was exceeded" };
        }
    }
} // namespace tetramesh::support
