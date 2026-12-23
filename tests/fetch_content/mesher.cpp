#include <array>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <filesystem>
#include <functional>
#include <istream>
#include <limits>
#include <memory>
#include <optional>
#include <ostream>
#include <span>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <variant>
#include <vector>

// Function macros as <windows.h> defines them.
#define min( a, b ) ( ( a ) < ( b ) ? ( a ) : ( b ) )
#define max( a, b ) ( ( a ) > ( b ) ? ( a ) : ( b ) )

#include <tetramesh/adapt.hpp>
#include <tetramesh/adjacency.hpp>
#include <tetramesh/convex_volume.hpp>
#include <tetramesh/error.hpp>
#include <tetramesh/generate.hpp>
#include <tetramesh/imprint.hpp>
#include <tetramesh/index.hpp>
#include <tetramesh/io.hpp>
#include <tetramesh/locate.hpp>
#include <tetramesh/mesh_validation.hpp>
#include <tetramesh/metric.hpp>
#include <tetramesh/quality.hpp>
#include <tetramesh/repair.hpp>
#include <tetramesh/report.hpp>
#include <tetramesh/result.hpp>
#include <tetramesh/size_field.hpp>
#include <tetramesh/sizing.hpp>
#include <tetramesh/surface_mesh.hpp>
#include <tetramesh/validation.hpp>
#include <tetramesh/version.hpp>

std::size_t mesh_cube()
{
    const std::vector<double> coordinates{ 0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0, 0, 0, 1, 1, 0, 1, 1, 1, 1, 0, 1, 1 };
    const std::vector<tetramesh::index_t> triangles{ 0, 2, 1, 0, 3, 2, 4, 5, 6, 4, 6, 7, 0, 1, 5, 0, 5, 4,
                                                     1, 2, 6, 1, 6, 5, 2, 3, 7, 2, 7, 6, 3, 0, 4, 3, 4, 7 };
    const auto result = tetramesh::generate( { coordinates, triangles } );
    return result ? result->mesh.tetrahedra.size() / 4 : 0;
}
