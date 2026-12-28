# API reference

[日本語](../../ja/api/README.md) | English

The namespace is `tetramesh` (`tetramesh::io` for file input and output). Include headers as `#include <tetramesh/…>`.

## Pages

| Page | Headers | Contents |
|---|---|---|
| [Generation](generate.md) | `generate.hpp`, `size_field.hpp` | `generate()`, options, size field, statistics |
| [Input and validation](surface.md) | `surface_mesh.hpp`, `validation.hpp` | `surface_mesh_view`, `surface_mesh`, `validate_surface()` |
| [Repairing surfaces](repair.md) | `repair.hpp` | `repair_surface()` |
| [Improving a surface](surface_improvement.md) | `surface_improvement.hpp` | `improve_surface()` |
| [Combining bodies](combine.md) | `combine.hpp` | `combine_bodies()` |
| [Marking parts of a surface](imprint.md) | `imprint.hpp`, `convex_volume.hpp` | `imprint()`, `convex_volume` |
| [Mesh](mesh.md) | `generate.hpp`, `adjacency.hpp`, `locate.hpp`, `mesh_validation.hpp` | `tet_mesh`, `build_adjacency()`, `build_point_locator()`, `validate_mesh()` |
| [Changing a mesh](adapt.md) | `adapt.hpp`, `metric.hpp` | `refine_mesh()`, `coarsen_mesh()`, `adapt_anisotropic()`, metrics |
| [Quality and targets](quality.md) | `quality.hpp`, `sizing.hpp`, `report.hpp` | `analyze()`, `analyze_size()`, `report_unmet()` |
| [Input and output](io.md) | `io.hpp` | `read_surface()`, `write_vtu()`, `write_msh()` |
| [Results, errors and basic types](basics.md) | `result.hpp`, `error.hpp`, `progress.hpp`, `index.hpp`, `version.hpp` | `result<T>`, `error`, `progress`, `index_t`, version |

## Functions

| Function | Return type |
|---|---|
| [`generate( surface, options )`](generate.md#generate) | `result<generate_result>` |
| [`validate_surface( surface, options )`](surface.md#validate_surface) | `result<validation_report>` |
| [`to_error( report )`](surface.md#to_error) | `error` |
| [`repair_surface( input, options )`](repair.md#repair_surface) | `result<repair_result>` |
| [`improve_surface( input, tolerance, options )`](surface_improvement.md#improve_surface) | `result<improve_surface_result>` |
| [`combine_bodies( bodies, options )`](combine.md#combine_bodies) | `result<combine_result>` |
| [`imprint( input, areas, options )`](imprint.md#imprint) | `result<imprint_result>` |
| [`box_volume( min, max )`, `prism_volume( polygon, depth )`, `cylinder_volume( center, axis, radius, depth, corners )`](imprint.md#functions-that-make-volumes) | `result<convex_volume>` |
| [`validate_mesh( mesh, input, threads )`](mesh.md#validate_mesh) | `mesh_validation_report` |
| [`build_adjacency( mesh )`](mesh.md#build_adjacency) | `result<mesh_adjacency>` |
| [`build_point_locator( mesh )`](mesh.md#build_point_locator) | `result<point_locator>` |
| [`refine_mesh( mesh, input, options )`](adapt.md#refine_mesh) | `result<refine_mesh_result>` |
| [`coarsen_mesh( mesh, input, options )`](adapt.md#coarsen_mesh) | `result<coarsen_mesh_result>` |
| [`adapt_anisotropic( mesh, input, options )`](adapt.md#adapt_anisotropic) | `result<adapt_anisotropic_result>` |
| [`metric_from_directions( directions, sizes )`](adapt.md#making-and-checking-metrics) | `result<metric_tensor>` |
| [`isotropic_metric( h )`](adapt.md#making-and-checking-metrics) | `metric_tensor` |
| [`is_metric( m )`](adapt.md#making-and-checking-metrics) | `bool` |
| [`metric_length( m, a, b )`](adapt.md#making-and-checking-metrics) | `double` |
| [`analyze_metric( mesh, field, min_length, max_length )`](adapt.md#analyze_metric) | `metric_report` |
| [`evaluate_tetrahedron( a, b, c, d )`](quality.md#evaluate_tetrahedron-and-evaluate_tetrahedra) | `tetrahedron_quality` |
| [`evaluate_tetrahedra( mesh, threads )`](quality.md#evaluate_tetrahedron-and-evaluate_tetrahedra) | `std::vector<tetrahedron_quality>` |
| [`analyze( mesh, targets, threads )`](quality.md#analyze) | `quality_report` |
| [`compare( before, after )`](quality.md#compare) | `quality_comparison` |
| [`check_size_field( field )`](quality.md#check_size_field-and-evaluate_size) | `result<void>` |
| [`evaluate_size( field, p, region_id )`](quality.md#check_size_field-and-evaluate_size) | `double` |
| [`surface_patch( input, surface_id, size, distance )`](quality.md#surface_patch-and-segment_patch) | `result<size_field::patch>` |
| [`segment_patch( input, segments, size, distance )`](quality.md#surface_patch-and-segment_patch) | `result<size_field::patch>` |
| [`analyze_size( mesh, field )`](quality.md#analyze_size) | `size_report` |
| [`report_unmet( mesh, options, refinement )`](quality.md#report_unmet) | `unmet_report` |
| [`io::read_surface( path )`](io.md#reading) and others | `result<surface_mesh>` |
| [`io::write_vtu( mesh, path )`, `io::write_msh( mesh, path )`](io.md#writing) | `result<void>` |
| [`version()`, `version_string()`](basics.md#version) | `version_info`, `std::string_view` |

## Conventions

- **Arrays**: one-dimensional, with x y z per vertex, 3 vertex indices per triangle and 4 per tetrahedron. Indices start at 0.
- **Lifetime of arrays**: arrays passed as `std::span` (`surface_mesh_view`, `region_seeds`, `element_sizes` and so on) must stay alive until the function returns. The input is not modified.
- **Errors**: functions that return `result<T>` report failures through it and do not throw. Running out of memory is reported as `out_of_memory`. Exceptions are thrown only in these cases:
  - A user function (`size_field::function`, `metric_field::function`, `on_progress`) throws. `std::bad_alloc` and `std::length_error` become `out_of_memory`, however
  - `value()` is called on a `result` that holds an error (`std::bad_expected_access<error>`)
  - A function that does not return `result` runs out of memory (`std::bad_alloc`)
- **Threads**: `threads` set to 0 uses all threads, and 1 runs sequentially. Results do not depend on the number of threads.
- **Compatibility**: the API may change while the version is 0.x.
