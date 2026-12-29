cmake_minimum_required(VERSION 3.25)

project(tetramesh
    VERSION 0.11.0
    DESCRIPTION "Cross-platform Tetrahedral Mesh Generation Library"
    LANGUAGES CXX)

option(TETRAMESH_BUILD_TESTS      "Build unit tests (GoogleTest via FetchContent)" ${PROJECT_IS_TOP_LEVEL})
option(TETRAMESH_BUILD_BENCHMARKS "Build micro benchmarks"                         ${PROJECT_IS_TOP_LEVEL})
option(TETRAMESH_BUILD_EXAMPLES   "Build the examples"                             ${PROJECT_IS_TOP_LEVEL})
option(TETRAMESH_WARNINGS_AS_ERRORS "Treat compiler warnings as errors"            OFF)

include(cmake/TetrameshCompilerSettings.cmake)

# Static also with BUILD_SHARED_LIBS: the symbols are not exported.
add_library(tetramesh STATIC
    src/tetramesh/version.cpp
    src/tetramesh/numeric/expansion.cpp
    src/tetramesh/geometry/predicates.cpp
    src/tetramesh/geometry/tetrahedron_shape.cpp
    src/tetramesh/geometry/location.cpp
    src/tetramesh/geometry/distance.cpp
    src/tetramesh/geometry/intersection.cpp
    src/tetramesh/geometry/point_store.cpp
    src/tetramesh/geometry/point_predicates.cpp
    src/tetramesh/geometry/uncertain_predicates.cpp
    src/tetramesh/validation/surface_validation.cpp
    src/tetramesh/spatial/insertion_order.cpp
    src/tetramesh/spatial/box_tree.cpp
    src/tetramesh/spatial/tet_tree.cpp
    src/tetramesh/delaunay/lawson_flip.cpp
    src/tetramesh/delaunay/ghost_pairs.cpp
    src/tetramesh/delaunay/sos.cpp
    src/tetramesh/delaunay/triangulation.cpp
    src/tetramesh/delaunay/triangulation_replace.cpp
    src/tetramesh/delaunay/triangulation_star.cpp
    src/tetramesh/delaunay/triangulation_visibility.cpp
    src/tetramesh/delaunay/triangulation_cavity.cpp
    src/tetramesh/delaunay/triangulation_build.cpp
    src/tetramesh/delaunay/validate.cpp
    src/tetramesh/constrained/constrained_triangulation.cpp
    src/tetramesh/constrained/edge_ring.cpp
    src/tetramesh/constrained/facet_table.cpp
    src/tetramesh/constrained/kept_constraints.cpp
    src/tetramesh/constrained/segment_recovery.cpp
    src/tetramesh/constrained/facet_recovery.cpp
    src/tetramesh/adapt/remesh.cpp
    src/tetramesh/adapt/refine_mesh.cpp
    src/tetramesh/adapt/coarsen_mesh.cpp
    src/tetramesh/adapt/adapt_anisotropic.cpp
    src/tetramesh/generate.cpp
    src/tetramesh/spaces.cpp
    src/tetramesh/meshed_domain.cpp
    src/tetramesh/meshed_surface.cpp
    src/tetramesh/mesh_output.cpp
    src/tetramesh/io/surface.cpp
    src/tetramesh/io/text.cpp
    src/tetramesh/io/obj.cpp
    src/tetramesh/io/stl.cpp
    src/tetramesh/io/ply.cpp
    src/tetramesh/io/off.cpp
    src/tetramesh/io/vtu.cpp
    src/tetramesh/io/msh.cpp
    src/tetramesh/adjacency.cpp
    src/tetramesh/arrangement/common_parts.cpp
    src/tetramesh/arrangement/connect.cpp
    src/tetramesh/arrangement/connected_faces.cpp
    src/tetramesh/arrangement/intersections.cpp
    src/tetramesh/arrangement/split_triangle.cpp
    src/tetramesh/arrangement/vertex_pool.cpp
    src/tetramesh/arrangement/winding_number.cpp
    src/tetramesh/arrangement/working_surface.cpp
    src/tetramesh/combine.cpp
    src/tetramesh/combine/body_spaces.cpp
    src/tetramesh/combine/interior_points.cpp
    src/tetramesh/combine/short_edges.cpp
    src/tetramesh/combine/split_bodies.cpp
    src/tetramesh/convex_volume.cpp
    src/tetramesh/imprint.cpp
    src/tetramesh/locate.cpp
    src/tetramesh/option_checks.cpp
    src/tetramesh/quality.cpp
    src/tetramesh/repair.cpp
    src/tetramesh/repair/boundary.cpp
    src/tetramesh/repair/contacts.cpp
    src/tetramesh/repair/fill_holes.cpp
    src/tetramesh/repair/pieces.cpp
    src/tetramesh/sizing/region_borders.cpp
    src/tetramesh/sizing/shapes.cpp
    src/tetramesh/sizing/size_evaluator.cpp
    src/tetramesh/sizing.cpp
    src/tetramesh/report.cpp
    src/tetramesh/surface/check_arrays.cpp
    src/tetramesh/surface/clip_by_volume.cpp
    src/tetramesh/surface/coplanar.cpp
    src/tetramesh/surface/connectivity.cpp
    src/tetramesh/surface/editable_surface.cpp
    src/tetramesh/surface/find_planes.cpp
    src/tetramesh/surface/kept_edges.cpp
    src/tetramesh/surface/mark_areas.cpp
    src/tetramesh/surface/outline_marker.cpp
    src/tetramesh/surface/patch_displacement.cpp
    src/tetramesh/surface/read_outlines.cpp
    src/tetramesh/surface/split_surface.cpp
    src/tetramesh/surface/thin_triangle_remover.cpp
    src/tetramesh/surface/triangle_conflict.cpp
    src/tetramesh/surface_improvement.cpp
    src/tetramesh/editing/constraint_table.cpp
    src/tetramesh/editing/constrained_mesh.cpp
    src/tetramesh/refine/candidate_lists.cpp
    src/tetramesh/refine/candidate_rounds.cpp
    src/tetramesh/refine/constrained_editor.cpp
    src/tetramesh/refine/constraint_splitter.cpp
    src/tetramesh/refine/constraint_steps.cpp
    src/tetramesh/refine/encroachment.cpp
    src/tetramesh/refine/feature_size.cpp
    src/tetramesh/refine/meshed_directions.cpp
    src/tetramesh/refine/given_up.cpp
    src/tetramesh/refine/input_facets.cpp
    src/tetramesh/refine/narrow_triangles.cpp
    src/tetramesh/refine/point_budget.cpp
    src/tetramesh/refine/point_inserter.cpp
    src/tetramesh/refine/protection.cpp
    src/tetramesh/refine/protection_pass.cpp
    src/tetramesh/refine/refinement_state.cpp
    src/tetramesh/refine/refinement_steps.cpp
    src/tetramesh/refine/refiner.cpp
    src/tetramesh/refine/region_runner.cpp
    src/tetramesh/refine/split_floor.cpp
    src/tetramesh/refine/tetrahedron_refiner.cpp
    src/tetramesh/refine/tetrahedron_steps.cpp
    src/tetramesh/refine/work_queue.cpp
    src/tetramesh/optimize/flipper.cpp
    src/tetramesh/optimize/improvement_context.cpp
    src/tetramesh/optimize/inserter.cpp
    src/tetramesh/optimize/optimizer.cpp
    src/tetramesh/optimize/quality_limits.cpp
    src/tetramesh/optimize/smoother.cpp
    src/tetramesh/adapt/coarsener.cpp
    src/tetramesh/adapt/splitter.cpp
    src/tetramesh/metric.cpp
    src/tetramesh/validation/mesh_validation.cpp
    src/tetramesh/validation/retriangulation_check.cpp
    src/tetramesh/support/parallel.cpp
)
add_library(tetramesh::tetramesh ALIAS tetramesh)

target_compile_features(tetramesh PUBLIC cxx_std_23)
# So that shared libraries can link to it.
set_target_properties(tetramesh PROPERTIES POSITION_INDEPENDENT_CODE ON)
find_package(Threads REQUIRED)
target_link_libraries(tetramesh PUBLIC Threads::Threads)
configure_file(cmake/version_config.hpp.in
    ${CMAKE_CURRENT_BINARY_DIR}/include/tetramesh/version_config.hpp @ONLY)
target_include_directories(tetramesh
    PUBLIC
        ${CMAKE_CURRENT_SOURCE_DIR}/include
        ${CMAKE_CURRENT_BINARY_DIR}/include
    PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/src)

tetramesh_apply_strict_fp(tetramesh)
if(PROJECT_IS_TOP_LEVEL)
    tetramesh_apply_warnings(tetramesh)
endif()

# The internal headers, for tests and benchmarks only.
add_library(tetramesh_internal INTERFACE)
target_include_directories(tetramesh_internal INTERFACE ${CMAKE_CURRENT_SOURCE_DIR}/src)
target_link_libraries(tetramesh_internal INTERFACE tetramesh::tetramesh)

if(TETRAMESH_BUILD_TESTS)
    enable_testing()
    add_subdirectory(tests)
endif()

if(TETRAMESH_BUILD_EXAMPLES)
    add_subdirectory(examples)
endif()

if(TETRAMESH_BUILD_BENCHMARKS)
    add_subdirectory(bench)
endif()
