set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
# With gnu++20, GCC contracts a*b+c to FMA.
set(CMAKE_CXX_EXTENSIONS OFF)

# The exact arithmetic needs strict IEEE-754 doubles: no contraction to FMA, no
# fast-math and no extended precision.
function(tetramesh_apply_strict_fp target)
    if(MSVC)
        # From VS 2022 on, this does not contract to FMA.
        target_compile_options(${target} PRIVATE /fp:precise)
    else()
        target_compile_options(${target} PRIVATE
            -ffp-contract=off
            -fno-fast-math
            -frounding-math
            # Inlines std::sqrt, which stays correctly rounded.
            -fno-math-errno)
        if(CMAKE_SYSTEM_PROCESSOR MATCHES "^(i[3-6]86|x86)$")
            # SSE2 instead of the extended precision of x87.
            target_compile_options(${target} PRIVATE -msse2 -mfpmath=sse)
        endif()
    endif()
endfunction()

function(tetramesh_apply_warnings target)
    if(MSVC)
        target_compile_options(${target} PRIVATE /W4 /permissive- /utf-8)
        if(TETRAMESH_WARNINGS_AS_ERRORS)
            target_compile_options(${target} PRIVATE /WX)
        endif()
    else()
        target_compile_options(${target} PRIVATE
            -Wall -Wextra -Wpedantic -Wshadow -Wconversion -Wsign-conversion)
        if(TETRAMESH_WARNINGS_AS_ERRORS)
            target_compile_options(${target} PRIVATE -Werror)
        endif()
    endif()
endfunction()
