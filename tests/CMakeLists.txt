include(FetchContent)

FetchContent_Declare(googletest
    URL https://github.com/google/googletest/archive/refs/tags/v1.15.2.tar.gz
    URL_HASH SHA256=7b42b4d6ed48810c5362c265a17faebe90dc2373c885e5216439d37927f02926
    DOWNLOAD_EXTRACT_TIMESTAMP TRUE
    FIND_PACKAGE_ARGS NAMES GTest)
set(gtest_force_shared_crt ON CACHE BOOL "" FORCE)
set(INSTALL_GTEST OFF CACHE BOOL "" FORCE)
FetchContent_MakeAvailable(googletest)

add_executable(tetramesh_tests
    test_core_types.cpp
    numeric/test_double_double.cpp
    numeric/test_eft.cpp
    numeric/test_expansion.cpp
    numeric/test_interval.cpp
    geometry/test_predicates_basic.cpp
    geometry/test_predicates_degenerate.cpp
    geometry/test_predicates_random.cpp
    geometry/test_location.cpp
    geometry/test_intersection.cpp
    geometry/test_common_planes.cpp
    geometry/test_distance.cpp
    geometry/test_point_store.cpp
    test_validation.cpp
    delaunay/test_delaunay.cpp
    delaunay/test_concurrent_queries.cpp
    delaunay/test_region_rounds.cpp
    test_work_shares.cpp
    delaunay/test_cavity.cpp
    delaunay/test_lawson_flip.cpp
    delaunay/test_star.cpp
    constrained/test_segment_recovery.cpp
    constrained/test_facet_recovery.cpp
    test_generate.cpp
    test_quality.cpp
    test_sizing.cpp
    test_refine.cpp
    test_optimize.cpp
    test_report.cpp
    test_merge.cpp
    test_meshed_surface.cpp
    test_merge_tilted.cpp
    test_flat_hash_map.cpp
    test_equal_run.cpp
    test_small_sort.cpp
    test_support_sets.cpp
    test_io.cpp
    test_shapes.cpp
    test_parallel.cpp
    test_parallel_determinism.cpp
    test_edge_floor.cpp
    test_capsule_set.cpp
    test_feature_size.cpp
    test_adapt.cpp
    test_box_tree.cpp
    test_polygon_triangulation.cpp
    test_constrained_editor.cpp
    test_smooth_bodies.cpp
    test_spatial_regions.cpp
    test_coarsen.cpp
    test_plc.cpp
    test_anisotropy.cpp
    test_candidate_lists.cpp
    test_refine_rounds.cpp
    test_attempt_memory.cpp
    test_distinct_queue.cpp
    test_editing.cpp
    test_api.cpp
    test_progress.cpp
    test_output.cpp
    test_combine.cpp
    test_connectivity.cpp
    test_hollow_cylinder.cpp
    test_touching_bodies.cpp
    test_imprint.cpp
    test_locate.cpp
    test_repair.cpp
    test_surface_improvement.cpp
)
target_include_directories(tetramesh_tests PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/support)
find_package(Threads REQUIRED)
target_link_libraries(tetramesh_tests PRIVATE tetramesh_internal GTest::gtest_main Threads::Threads)
# The tests include eft.hpp.
tetramesh_apply_strict_fp(tetramesh_tests)
tetramesh_apply_warnings(tetramesh_tests)

include(GoogleTest)
gtest_discover_tests(tetramesh_tests DISCOVERY_TIMEOUT 60)

# A project that gets tetramesh by FetchContent.
add_test(NAME FetchContent
    COMMAND ${CMAKE_CTEST_COMMAND}
        --build-and-test ${CMAKE_CURRENT_SOURCE_DIR}/fetch_content ${CMAKE_CURRENT_BINARY_DIR}/fetch_content
        --build-generator ${CMAKE_GENERATOR}
        --build-makeprogram ${CMAKE_MAKE_PROGRAM}
        --build-config $<CONFIG>
        --build-options
            -DCMAKE_CXX_COMPILER=${CMAKE_CXX_COMPILER}
            -DCMAKE_BUILD_TYPE=$<CONFIG>
            -DTETRAMESH_DIR=${PROJECT_SOURCE_DIR}
        --test-command consumer)
set_tests_properties(FetchContent PROPERTIES TIMEOUT 1500)
