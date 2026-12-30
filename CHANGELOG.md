# Changelog

[日本語](CHANGELOG.ja.md) | English

Version numbers have the form `major.minor.patch`. While the version is 0.x, a new minor version may change the public API. In that case, this file describes how to migrate.

## 0.12.2 (2026-12-30)

Fixes a problem that could leave flat tetrahedra, with dihedral angles below 1°, after the optimization. The public API is that of 0.12.1. Optimized meshes of some shapes differ from those of 0.12.1.

**Fixes**

- Flat tetrahedra with all four vertices on almost flat parts of the surface could remain after the optimization. The position of the interior points added there is now searched for, and points are added twice. If no position keeps the size everywhere, only the new edges have to keep it. Edges that were there before can then be too long for a few new tetrahedra, which slightly exceed the size (see `report_unmet()`).

## 0.12.1 (2026-12-29)

Fixes a problem that could leave flattened tetrahedra in tilted smooth shapes with areas such as electrodes. The public API is that of 0.12.0. The meshes of some shapes differ from those of 0.12.0.

**Fixes**

- On tilted smooth shapes with areas such as electrodes cut into the surface, `generate()` often failed with the default `coplanar_tolerance` and started again with exact predicates (`statistics.exact_fallback`). Such a mesh can keep flattened tetrahedra. Two causes are fixed:
  - The first tetrahedralization did not take into account that uncertain signs also affect points inserted later whose own signs are certain.
  - When nearly flat triangles were merged into planes, small triangles beyond a fold tilted a plane, and the triangles were then assigned by that tilted plane.

## 0.12.0 (2026-12-29)

The `enabled` flags of the refinement and the optimization are gone. Existing code needs small changes. The meshes from `generate()` are the same as those of 0.11.0, except for the fix of inner faces below.

**Migration**

- `refinement` and `optimization` in `generate_options`, and `optimization` in `adapt_options`, `coarsen_options` and `anisotropic_options`, are now `std::optional`. A step is done if it has a value. Replace `options.refinement.enabled = true;` with `options.refinement.emplace();`, and change settings through `options.refinement->size` and so on.
- `coarsen_mesh()` and `adapt_anisotropic()` still optimize by default. To turn that off, use `options.optimization.reset();`.
- `adapt_options::refinement` is still a `refinement_options`. To reuse the settings of `generate()`, pass `*options.refinement`.
- `default_optimization()` is gone. `optimization_options{}` has the same values.

**Changes**

- The results of `coarsen_mesh()` and `adapt_anisotropic()` differ slightly for some shapes, with about the same quality.

**Fixes**

- `generate()` accepted a negative or NaN `refinement.max_radius_edge_ratio`. It now returns `invalid_input`, as `refine_mesh()` does.
- Options out of range are found before any tetrahedra are made.
- With `plc = false`, `generate()` left inner faces out of `boundary_triangles` if both sides had the same region id. They are now listed from both sides, as documented.

## 0.11.0 (2026-12-29)

tetramesh now requires C++23, and `result<T>` is `std::expected<T, error>`. The meshes of many shapes differ slightly from those of 0.10.0, with about the same quality.

**Migration**

- A C++23 compiler with `std::expected` is required: GCC 12, Clang 19 or MSVC 2022 17.3, or later. Targets that link to tetramesh are compiled as C++23 too.
- `result<T>` no longer converts from `error`. Return errors as `std::unexpected( error{ ... } )`.
- `bad_result_access` is gone. If it holds an error, `value()` throws `std::bad_expected_access<error>`.
- The type `result<T>` is no longer `[[nodiscard]]`. All functions of tetramesh that return it are.

**Changes**

- `result<T>` is an alias of `std::expected<T, error>`, so members such as `value_or()` can be used.
- Large meshes of shapes with a few flat faces are generated slightly faster (about 3 % in an example with 1.3 million tetrahedra).
- Shapes with many points on flat faces, such as cylinders, are generated faster.
- The edges of the input are recovered faster if it has many narrow triangles. For cylinders with electrodes, the generation takes about 15 % less time together with the change above.
- The refinement is slightly faster for shapes with a fine surface.

## 0.10.0 (2026-12-28)

Flat faces are now merged by default even if the coordinates were rounded to float, as in binary STL files. This avoids flat tetrahedra. The public API has the same form as that of 0.9.0, but the default and the meaning of `coplanar_tolerance` have changed. The meshes of many shapes with tilted flat faces or curved surfaces differ from those of 0.9.0.

**Migration**

- `generate_options::coplanar_tolerance` is now relative to the longest side of the bounding box, not to the largest absolute coordinate. Check the values you set: for a shape centered at the origin, the same value allows twice the distance.
- For about the former default behavior, set it to `1e-12`.

**Changes**

- **Coordinates rounded to float**: The default of `coplanar_tolerance` is now `3e-7` instead of `1e-12`. Tilted flat faces are recognized as planes even if the coordinates were rounded to float, as in binary STL files. Such shapes get almost no flat tetrahedra, and fewer tetrahedra. In a shape of 1 m, steps and bends of up to 0.3 µm may be taken as flat. Set a smaller value to keep them.
- The distance allowed no longer depends on how far the shape is from the origin. For float coordinates more than about three times the size of the shape away from it, the default may be too small; `docs/en/usage.md` describes what to do.

**Fixes**

- For shapes with faces at slightly different angles, the calculation with a tolerance could fail depending on the order of the input, and was repeated with exact signs (`statistics.exact_fallback`).
- A tiny triangle right beside a fold could be merged into the plane beyond the fold. Triangles are now merged into the plane that fits them best.
- Near almost flat faces, an edge that must be kept could be lost during the refinement. The mesh then failed the validation and was made again.

## 0.9.0 (2026-12-28)

Meshes have fewer unnecessary tetrahedra and fewer flat ones, and tiny differences in the coordinates no longer make the generation extremely slow. The public API is that of 0.8.2, except for one member of `recovery_statistics`. The meshes of most shapes differ from those of 0.8.2.

**Migration**

- `recovery_statistics::cavity_expansions` is gone. Instead, `steiner_points` gives the number of points added for the recovery.

**Changes**

- **Recovery of faces and edges**: The edges and faces of the surface are now made part of the tetrahedralization in a different way. The tetrahedra that cross them are replaced by others if possible, and only otherwise points are added. Far fewer points are needed. Thin plates and surfaces with many long, narrow triangles get fewer tetrahedra, and fewer flat ones.
  - Triangles in one plane are recovered as one face (if `merge_coplanar_facets` is `true`). Before, the diagonals inside of it were recovered one by one, which needed additional points.
  - Without refinement, there can now be added points inside of faces, too (`steiner_kind::facet`).
  - Some shapes no longer fail with `boundary_recovery_failure`.
  - If `merge_coplanar_facets` is `false` and no size is given, shapes such as thin plates may not be refined. Before, they were refined because of the additional points of the recovery.
- **Refinement without the outside**: The tetrahedra that fill the space around the solids, and cavities that are not meshed, are now removed before the refinement. Points across a narrow gap, for example, could make the mesh finer than needed. Solids next to each other with a narrow gap between them now need fewer tetrahedra, and hollow cylinders, for example, are meshed in about half the time.

**Fixes**

- For meshes of solids that touch only along an edge, `refine_mesh()` and the other functions that change a mesh failed.
- For shapes such as hollow cylinders with electrodes, a difference in about the 16th digit of the coordinates could make the generation tens of times slower and give several times as many tetrahedra. There were two causes:
  - Signs that were only rounding noise were trusted, and contradicted each other. This left tetrahedra that were not Delaunay, around which the refinement kept adding points, or flipped the diagonal of a nearly flat quadrilateral back and forth until a limit was reached.
  - When the edges of long, narrow faces next to each other were recovered, each split to avoid the points of the neighboring edge led to the next one, which gave tens of times the points needed. Such shapes now need fewer tetrahedra, whatever their last digits are.
- Where nearly flat faces met others at very small angles, triangles of different planes could be merged. The calculation with a tolerance then failed and was repeated with exact signs (`statistics.exact_fallback`), which gave more flat tetrahedra. The meshes of such shapes change.
- The width of a narrow gap between solids could be taken for a small feature of the shape. The mesh could then become too fine near the gap.

## 0.8.2 (2026-12-27)

Fixes cases with far too many tetrahedra, mostly for round surfaces, and makes the refinement faster. The public API is that of 0.8.1. The meshes of some shapes differ from those of 0.8.1.

**Changes**

- **Faster**: the refinement of solids with a fine surface and few points inside, such as a sphere of small triangles, takes less than half the time in the cases measured. This does not change the meshes.

**Fixes**

- Around surface edges that still had to be split, the refinement could leave tetrahedra behind that did not fit the new points. The surface was then split far too often in some shapes, such as spheres with marked areas: up to twice the tetrahedra. The meshes of such shapes change.
- With a large `coplanar_tolerance` such as `1e-7`, round surfaces could be split far too often, depending on the order of the input: up to more than twice the tetrahedra, or a refinement that did not end within minutes. `coplanar_tolerance` now decides only which triangles are merged into one plane. How far points may be off a plane in the calculations follows from the measured distances of the merged vertices. The meshes of shapes with faces that rounding moved slightly off their planes, such as tilted ones, change.

## 0.8.1 (2026-12-26)

Fixes the extremely slow refinement of some round surfaces, and errors in distances and in `imprint()`. The public API is that of 0.8.0. The meshes of some shapes differ from those of 0.8.0.

**Changes**

- **Faster**: the refinement could be extremely slow for round surfaces of small triangles, such as a sphere, that are refined in some places only. Meshes with little surface for their volume are a little faster, too.
- Round surfaces are split less often without need. The mesh of some shapes changes for this reason.

**Fixes**

- Distances to triangles with almost no area and to flat tetrahedra could be far off. They decide how fine the refinement may get, and which tetrahedra the `patches` and `balls` of a `size_field` apply to.
- With a `tolerance`, `imprint()` could cut through an area at a vertex of the input, so that its parts only touched at that point.

## 0.8.0 (2026-12-25)

The new `combine_bodies()` combines overlapping, touching and nested bodies to one surface with their regions. Generating a mesh is faster, and several cases in which it was very slow or failed are fixed. The public API of 0.7.0 can be used as before, but some meshes differ from those of 0.7.0.

**New**

- **Combining bodies**: `combine_bodies()` combines bodies that overlap, touch or contain each other to one surface that separates their regions. The order of the bodies decides which region the overlapping parts belong to. Bodies can also be cut out of others. The function finds the points for `region_seeds`, too.
- `threads` in the options of `validate_surface()`, `repair_surface()` and `improve_surface()`: the number of threads. By default (0), they use all hardware threads; before, they used one.

**Changes**

- **Faster**: refining large meshes no longer examines the same candidates again and again. The structure checks during the generation do less, and more steps run in parallel, such as the validation of the input. The refinement and the optimization also skip computations that do not affect the result. For many shapes, the mesh differs from that of 0.7.0, with about the same quality.
- At points added inside the volume, `mesh_diagnostics::feature_size` is now an upper bound instead of the exact value.

**Fixes**

- `repair_surface()` could crash or never finish for bodies whose tilted faces touch or overlap.
- In builds with `assert` (such as Debug), a `coplanar_tolerance` too large for the shape could stop the program instead of falling back to the exact method.
- Faces that are almost flat, but not within `coplanar_tolerance`, could lead to tens of times more tetrahedra than needed, or could not take new points.
- Surfaces next to a narrow gap that is not meshed, such as between two parts, could be refined more than needed.
- With a `tolerance`, `imprint()` could leave gaps and holes between volumes or areas that share a side.
- Fans of thin triangles around a vertex could add thousands of points on the edges of the surface, which was very slow or failed.
- When `region_seeds` limited the meshed space, triangles and segments outside it were refined too, which added unused vertices to the output.

## 0.7.0 (2026-12-24)

Far fewer flat tetrahedra remain on tilted and curved surfaces. The new `improve_surface()` prepares input surfaces for this. The public API of 0.6.0 can be used as before, but optimized meshes differ from those of 0.6.0.

**New**

- **Improving a surface**: `improve_surface()` reduces the thin triangles of an input surface within a given tolerance. Used before generating a mesh, it greatly reduces the flat tetrahedra at thin triangles of curved surfaces. There are often fewer tetrahedra, and generating them is faster.

**Changes**

- **Optimization removes more flat tetrahedra**: to remove a tetrahedron with a dihedral angle below 10°, the ratio of circumradius to shortest edge around it may now exceed `max_radius_edge_ratio`, up to twice its value. Finely divided cylinders and curved surfaces with thin triangles have far fewer flat tetrahedra. In return, more tetrahedra are slightly above `max_radius_edge_ratio`. There are often fewer that are far above it.

**Fixes**

- **Needless second attempts at tilted flat faces**: with tilted flat faces, such as the caps of a cylinder, the mesh could be made again with only exactly flat faces merged, although merging was possible (`exact_fallback` was `true`). The many flat tetrahedra of these meshes are gone, and there are far fewer tetrahedra.
- **Marking parts of tilted surfaces**: `imprint()` rounded the coordinates of the input, so tilted flat faces were no longer flat, and many flat tetrahedra remained. For some shapes, generating the mesh took so long that it did not seem to end. The coordinates of the input are no longer rounded. The parts of a triangle are no longer in exactly the same plane, except for faces parallel to the axes. This has no effect while `merge_coplanar_facets` is on (the default).

## 0.6.0 (2026-12-24)

Flat faces, tilted ones included, are now merged by default, so that the default options give well-shaped tetrahedra. Generating a mesh is also faster. The new default of `merge_coplanar_facets` may require a migration.

**Changes**

- **Faster**: more steps run in parallel, and refinement and optimization take less time. Depending on the shape and the number of threads, generating a mesh takes about 10 to 20 % less time. This does not change the meshes.
- **Flat faces are merged by default**: `merge_coplanar_facets` is now `true` by default. Surfaces from CAD, for example, give well-shaped tetrahedra without any setting.
  - Migration: set `merge_coplanar_facets = false` to keep the input edges inside flat faces, or to use `boundary_triangle_sources` as numbers of input triangles. The surface ids (`boundary_triangle_surface_ids`) work as before.
- **Merging tilted planes**: `merge_coplanar_facets` now also merges triangles that rounding moved slightly off their plane. So far, it mainly worked for faces parallel to the axes. Tilted thin plates and cylinders have almost no flat tetrahedra any more, and often need far fewer tetrahedra. The new option `coplanar_tolerance` sets the largest distance; `0` gives the behavior of 0.5.0.

**New**

- `generate_options::coplanar_tolerance` and `tet_mesh::coplanar_tolerance`: the distance allowed when tilted planes are merged (see above).
- `generate_statistics::exact_fallback`: whether merging within that distance gave no valid mesh, so that the mesh was made again with only exactly flat faces merged.

**Fixes**

- **Refinement near small steps and thin walls**: necessary splits on the edges of small steps and thin walls could be refused. The mesh then became fine far away from them, and flat tetrahedra remained. Shapes with small steps often need far fewer tetrahedra now, with better quality. For such shapes, the mesh differs from that of 0.5.0 also without `merge_coplanar_facets`.

## 0.5.0 (2026-12-24)

Adds progress reports and stopping for long runs, and refines the sides of thin plates again. Code written for the public API of 0.4.0 still works.

**New**

- **Progress and stopping** with `on_progress`: receives the current stage and an estimate of the part that is done, for `generate()`, `refine_mesh()`, `coarsen_mesh()` and `adapt_anisotropic()`. If the function returns `false`, they stop and return `error_code::cancelled`.

**Fixes**

- **Sides of thin plates**: next to the sides of plates that are much wider than thick, hardly anything was refined, and many flat tetrahedra remained (since 0.4.0). Such shapes get more tetrahedra than with 0.4.0.

## 0.4.0 (2026-12-23)

Makes meshing faster, and avoids meshes that are much too fine near narrow triangles. Code written for the public API of 0.3.0 still works.

**Changes**

- **Speed**: generating a mesh is about 1.2 to 3.4 times as fast, depending on the shape. Refining a mesh again is faster for many shapes, too.
- The refinement now uses multiple CPU cores also for shapes with many surface triangles.
- **Better meshes near narrow triangles**: for curved surfaces with rows of narrow triangles, the mesh could become much finer than necessary. Many curved surfaces now need fewer tetrahedra, in the best cases a fraction of them. The quality is similar or often better. For stacks of thin layers, and when a mesh is refined again, more tetrahedra can miss the shape targets.
- `report_unmet()` is much faster for surfaces with many triangles.
- The mesh generated from the same input differs from that of 0.3.0.

## 0.3.0 (2026-12-23)

Adds the repair of input surfaces with problems. Code written for the public API of 0.2.0 still works.

**New**

- **Repairing surfaces** with `repair_surface()`: repairs gaps, holes, degenerate and duplicate triangles, inconsistent orientation and self-intersections, only where they are. Bodies that overlap become one. Problems that could not be repaired are returned in `remaining`.

**Changes**

- Validating the input is faster for most surfaces.
- `imprint()` can split the triangles differently. The marked areas stay the same.

## 0.2.0 (2026-12-23)

Adds what finite element codes need before and after the meshing. Code written for the public API of 0.1.0 still works.

**New**

- **Point location** with `build_point_locator()`: finds the tetrahedron that contains a point, and its barycentric coordinates.
- **Size near faces and segments** with `size_field::patches`: refines near faces (`surface_ids`) or constraint segments of the input. Made with `surface_patch()` and `segment_patch()`.
- **Marking parts of a surface** with `imprint()`: cuts out the part of a surface inside a volume (a cylinder, box, prism and so on) and gives it a surface id, for boundary conditions on areas that do not match the triangles of the input, such as electrodes and loaded faces.
- **Gradation of the size** with `size_field::gradation`: how fast the size may grow outside fine parts.

**Fixes**

- Sizes given by `balls` and `boxes` smaller than the tetrahedra could be missed, and `analyze_size()` and `report_unmet()` did not report it. They now apply to every tetrahedron that meets them. Meshes generated with balls or boxes change.
- Sizes below 1/32 of the shortest input edge could not be reached.
- Tetrahedra that miss the size or shape targets tended to remain where the size changes suddenly. Meshes generated with sizes for regions change.

## 0.1.0 (2026-12-22)

First release.

- **Generation** with `generate()`: tetrahedral meshes from closed triangle surfaces. `plc` adds support for internal boundaries, faces inside a space and open surfaces. Constraint segments and regions given by seeds are supported.
- **Refinement and optimization**: sizes given globally, by balls, boxes and regions, or by a function; targets for the radius-edge ratio and the dihedral angles. `report_unmet()` returns unmet targets with the reasons.
- **Changing a generated mesh**: refinement with `refine_mesh()`, coarsening with `coarsen_mesh()`, anisotropic adaptation with `adapt_anisotropic()`.
- **Validation and evaluation**: input validation with `validate_surface()`, output validation with `validate_mesh()`, quality evaluation with `analyze()`.
- **Input and output**: reads OBJ / STL / PLY / OFF, writes VTU / Gmsh MSH 4.1; vertex, edge and face adjacency with `build_adjacency()`.
- **Parallel processing**: uses multiple CPU threads. Results do not depend on the number of threads.
- **Integration**: CMake `FetchContent`, on Linux (GCC, Clang) and Windows (MSVC).

See [docs/en/usage.md](docs/en/usage.md#8-known-limitations) for known limitations.
