# Results, errors and basic types

[日本語](../../ja/api/basics.md) | English

- [`result<T>`](#resultt), [`bad_result_access`](#bad_result_access)
- [`error`](#error), [`error_code`](#error_code), [`failure_stage`](#failure_stage)
- [`progress`](#progress)
- [`index_t`](#index_t), [version](#version)

## `result<T>`

`#include <tetramesh/result.hpp>`

Holds a value or an error, like `std::expected<T, error>` of C++23.

```cpp
const auto result = tetramesh::generate( surface );
if ( !result )
{
    std::cerr << result.error().message << '\n';
    return 1;
}
use( result->mesh );
```

| Member | Meaning |
|---|---|
| `has_value()`, `explicit operator bool()` | `true` if it holds a value |
| `value()` | Returns the value. Throws `bad_result_access` if it holds an error |
| `operator*`, `operator->` | Access the value. Undefined behavior if it holds an error (stopped by `assert` in debug builds) |
| `error()` | Returns the error. Undefined behavior if it holds a value (stopped by `assert` in debug builds) |
| `value_type`, `error_type` | `T` and `error` |

It converts implicitly from `T` and from `error`. `result<void>` has no `value()`, `operator*` or `operator->`.

## `bad_result_access`

The exception thrown by `value()` of a `result` that holds an error. It derives from `std::exception`, and `error()` returns the original error.

## `error`

`#include <tetramesh/error.hpp>`

| Member | Type | Meaning |
|---|---|---|
| `code` | `error_code` | The kind of error |
| `message` | `std::string` | Description. The wording may change between versions |
| `stage` | `failure_stage` | The stage that detected the error |
| `elements` | `std::vector<index_t>` | Indices of the elements concerned, at most 1000. See [`failure_stage`](#failure_stage) for their meaning |

## `error_code`

| Value | Meaning |
|---|---|
| `invalid_input` | The input or an option is invalid |
| `unsupported_geometry` | The input is valid, but its shape is not supported or there are too many elements |
| `numerical_failure` | Coordinates outside the supported range |
| `boundary_recovery_failure` | An edge or face of the input could not be recovered |
| `out_of_memory` | Out of memory |
| `internal_error` | A bug in tetramesh |
| `cancelled` | Stopped because [`on_progress`](#progress) returned `false` |
| `refinement_failure` | Reserved; not used at present |

`std::string_view to_string( error_code code )` returns the name of the value. The numbers of the enumerators do not change between versions.

## `failure_stage`

| Value | Meaning of `elements` |
|---|---|
| `unspecified` | None |
| `input_validation` | Input triangles, or input vertices for problems of vertices |
| `delaunay` | None |
| `segment_recovery` | The two ends (input vertex indices) of each edge that could not be recovered |
| `facet_recovery` | Input triangles that could not be recovered |
| `region_classification` | Indices into `region_seeds`. For triangles or segments that border no meshed space, their indices |
| `output_validation` | Output tetrahedra |

`std::string_view to_string( failure_stage stage )` returns the name of the value.

## `progress`

`#include <tetramesh/progress.hpp>`

```cpp
using progress_callback = std::function<bool( const progress& )>;
```

The function for the option `on_progress`. If it returns `false`, the function that was called stops and returns `error_code::cancelled`. It is called at the start of each stage, and at most about 20 times a second in between, by the thread that called `generate()` or one of the other functions. See the [user guide](../usage.md#progress-and-stopping) for an example.

| Member | Type | Meaning |
|---|---|---|
| `stage` | `progress_stage` | The current stage |
| `fraction` | `double` | Estimated part of the whole call that is done (0 to 1). It never decreases |

Values of `progress_stage`, in the order of the stages:

| Value | Meaning |
|---|---|
| `input_validation` | Checking the input |
| `tetrahedralization` | Connecting the input vertices to tetrahedra (`generate()` only) |
| `boundary_recovery` | Recovering the edges and faces of the input (`generate()` only) |
| `refinement` | Refinement (`generate()`, `refine_mesh()`) |
| `coarsening` | Coarsening (`coarsen_mesh()`) |
| `anisotropic_adaptation` | Anisotropic adaptation (`adapt_anisotropic()`) |
| `optimization` | Optimization, and the repair of tetrahedra inverted by rounding |
| `output` | Writing and checking the result |

`std::string_view to_string( progress_stage stage )` returns the name of the value as a string.

## `index_t`

`#include <tetramesh/index.hpp>`

| Name | Meaning |
|---|---|
| `index_t` | Index of a vertex, triangle, tetrahedron and so on; `std::uint32_t` |
| `invalid_index` | The value that means "no element" |
| `max_element_count` | Upper bound on the number of elements |
| `checked_index( value )` | Converts an integer to `index_t`; `std::nullopt` if it is out of range |

## Version

`#include <tetramesh/version.hpp>`

| Name | Meaning |
|---|---|
| `TETRAMESH_VERSION_MAJOR`, `TETRAMESH_VERSION_MINOR`, `TETRAMESH_VERSION_PATCH` | Version of the headers (integer macros) |
| `TETRAMESH_VERSION_STRING` | Version of the headers (a string such as `"0.10.0"`) |
| `version_info version()` | Version of the library, with the members `major`, `minor` and `patch` |
| `std::string_view version_string()` | Version of the library as a string |
