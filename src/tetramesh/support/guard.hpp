#pragma once
// Turns failed allocations into error_code::out_of_memory and stopped runs into
// error_code::cancelled. Exceptions of the user's functions pass through.

#include <tetramesh/result.hpp>

#include "tetramesh/support/run_monitor.hpp"

#include <new>
#include <stdexcept>
#include <string>

namespace tetramesh::support
{
    template <class F>
    auto guard( const char* who, F&& f ) -> decltype( f() )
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
        catch ( const run_stopped& )
        {
            return error{ error_code::cancelled, std::string( who ) + ": stopped by on_progress" };
        }
    }
} // namespace tetramesh::support
