# API リファレンス

日本語 | [English](../../en/api/README.md)

名前空間は `tetramesh`（入出力は `tetramesh::io`）。ヘッダは `#include <tetramesh/…>` でインクルードする。

## ページ一覧

| ページ | ヘッダ | 内容 |
|---|---|---|
| [生成](generate.md) | `generate.hpp`、`size_field.hpp` | `generate()`、オプション、サイズ場、統計 |
| [入力と検証](surface.md) | `surface_mesh.hpp`、`validation.hpp` | `surface_mesh_view`、`surface_mesh`、`validate_surface()` |
| [表面の修復](repair.md) | `repair.hpp` | `repair_surface()` |
| [表面の改善](surface_improvement.md) | `surface_improvement.hpp` | `improve_surface()` |
| [立体の組み合わせ](combine.md) | `combine.hpp` | `combine_bodies()` |
| [表面の切り分け](imprint.md) | `imprint.hpp`、`convex_volume.hpp` | `imprint()`、`convex_volume` |
| [メッシュ](mesh.md) | `generate.hpp`、`adjacency.hpp`、`locate.hpp`、`mesh_validation.hpp` | `tet_mesh`、`build_adjacency()`、`build_point_locator()`、`validate_mesh()` |
| [メッシュの変更](adapt.md) | `adapt.hpp`、`metric.hpp` | `refine_mesh()`、`coarsen_mesh()`、`adapt_anisotropic()`、計量 |
| [品質と目標](quality.md) | `quality.hpp`、`sizing.hpp`、`report.hpp` | `analyze()`、`analyze_size()`、`report_unmet()` |
| [入出力](io.md) | `io.hpp` | `read_surface()`、`write_vtu()`、`write_msh()` |
| [結果・エラー・基本の型](basics.md) | `result.hpp`、`error.hpp`、`progress.hpp`、`index.hpp`、`version.hpp` | `result<T>`、`error`、`progress`、`index_t`、バージョン |

## 関数一覧

| 関数 | 戻り値 |
|---|---|
| [`generate( surface, options )`](generate.md#generate) | `result<generate_result>` |
| [`validate_surface( surface, options )`](surface.md#validate_surface) | `result<validation_report>` |
| [`to_error( report )`](surface.md#to_error) | `error` |
| [`repair_surface( input, options )`](repair.md#repair_surface) | `result<repair_result>` |
| [`improve_surface( input, tolerance, options )`](surface_improvement.md#improve_surface) | `result<improve_surface_result>` |
| [`combine_bodies( bodies, options )`](combine.md#combine_bodies) | `result<combine_result>` |
| [`imprint( input, areas, options )`](imprint.md#imprint) | `result<imprint_result>` |
| [`box_volume( min, max )`、`prism_volume( polygon, depth )`、`cylinder_volume( center, axis, radius, depth, corners )`](imprint.md#立体を作る関数) | `result<convex_volume>` |
| [`validate_mesh( mesh, input, threads )`](mesh.md#validate_mesh) | `mesh_validation_report` |
| [`build_adjacency( mesh )`](mesh.md#build_adjacency) | `result<mesh_adjacency>` |
| [`build_point_locator( mesh )`](mesh.md#build_point_locator) | `result<point_locator>` |
| [`refine_mesh( mesh, input, options )`](adapt.md#refine_mesh) | `result<refine_mesh_result>` |
| [`coarsen_mesh( mesh, input, options )`](adapt.md#coarsen_mesh) | `result<coarsen_mesh_result>` |
| [`adapt_anisotropic( mesh, input, options )`](adapt.md#adapt_anisotropic) | `result<adapt_anisotropic_result>` |
| [`metric_from_directions( directions, sizes )`](adapt.md#計量を作る調べる) | `result<metric_tensor>` |
| [`isotropic_metric( h )`](adapt.md#計量を作る調べる) | `metric_tensor` |
| [`is_metric( m )`](adapt.md#計量を作る調べる) | `bool` |
| [`metric_length( m, a, b )`](adapt.md#計量を作る調べる) | `double` |
| [`analyze_metric( mesh, field, min_length, max_length )`](adapt.md#analyze_metric) | `metric_report` |
| [`evaluate_tetrahedron( a, b, c, d )`](quality.md#evaluate_tetrahedronevaluate_tetrahedra) | `tetrahedron_quality` |
| [`evaluate_tetrahedra( mesh, threads )`](quality.md#evaluate_tetrahedronevaluate_tetrahedra) | `std::vector<tetrahedron_quality>` |
| [`analyze( mesh, targets, threads )`](quality.md#analyze) | `quality_report` |
| [`compare( before, after )`](quality.md#compare) | `quality_comparison` |
| [`check_size_field( field )`](quality.md#check_size_fieldevaluate_size) | `result<void>` |
| [`evaluate_size( field, p, region_id )`](quality.md#check_size_fieldevaluate_size) | `double` |
| [`surface_patch( input, surface_id, size, distance )`](quality.md#surface_patchsegment_patch) | `result<size_field::patch>` |
| [`segment_patch( input, segments, size, distance )`](quality.md#surface_patchsegment_patch) | `result<size_field::patch>` |
| [`analyze_size( mesh, field )`](quality.md#analyze_size) | `size_report` |
| [`report_unmet( mesh, options, refinement )`](quality.md#report_unmet) | `unmet_report` |
| [`io::read_surface( path )`](io.md#読み込み) など | `result<surface_mesh>` |
| [`io::write_vtu( mesh, path )`、`io::write_msh( mesh, path )`](io.md#書き出し) | `result<void>` |
| [`version()`、`version_string()`](basics.md#バージョン) | `version_info`、`std::string_view` |

## 共通の約束

- **配列**：座標は頂点ごとに x y z、三角形は頂点番号 3 つ、四面体は頂点番号 4 つを順に並べた 1 次元の配列。番号は 0 から始まる。
- **配列の寿命**：`std::span` で渡す配列（`surface_mesh_view`、`region_seeds`、`element_sizes` など）は、関数の呼び出しが終わるまで保持する必要がある。入力は変更されない。
- **エラー**：`result<T>` を返す関数は、失敗を戻り値で返し、例外を投げない。メモリ不足も `out_of_memory` として返す。例外を投げるのは次の場合だけ。
  - 利用者の関数（`size_field::function`、`metric_field::function`、`on_progress`）が例外を投げた場合。ただし `std::bad_alloc` と `std::length_error` は `out_of_memory` になる
  - エラーを持つ `result` の `value()` を呼んだ場合（`std::bad_expected_access<error>`）
  - `result` を返さない関数でメモリが不足した場合（`std::bad_alloc`）
- **スレッド**：`threads` が 0 ならすべてのスレッドを使い、1 なら逐次処理になる。結果はスレッド数によらない。
- **互換性**：0.x の間は API を変更することがある。
