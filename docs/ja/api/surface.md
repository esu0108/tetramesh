# 入力と検証

日本語 | [English](../../en/api/surface.md)

- [`surface_mesh_view`](#surface_mesh_view)、[`surface_mesh`](#surface_mesh)、[`surface_read_info`](#surface_read_info)
- [`validate_surface`](#validate_surface)、[`validation_options`](#validation_options)、[`validation_report`](#validation_report)
- [`to_error`](#to_error)

## `surface_mesh_view`

`#include <tetramesh/surface_mesh.hpp>`

入力の表面。配列を参照するだけで、所有しない。

| メンバー | 型 | 意味 |
|---|---|---|
| `coordinates` | `std::span<const double>` | 頂点ごとに x y z |
| `triangles` | `std::span<const index_t>` | 三角形ごとに頂点番号 3 つ |
| `surface_ids` | `std::span<const std::int32_t>` | 三角形ごとの番号。出力の境界三角形に引き継がれる。空の場合はすべて 0 |
| `segments` | `std::span<const index_t>` | メッシュの辺として残す線分。1 本につき頂点番号 2 つ。三角形やほかの線分と、頂点以外で接してはならない。三角形の辺を指定してもよい |

```cpp
const auto result = tetramesh::generate( { coordinates, triangles } );
```

## `surface_mesh`

配列を所有する表面。`io::read_surface()` の戻り値。

| メンバー | 型 | 意味 |
|---|---|---|
| `coordinates`、`triangles`、`surface_ids`、`segments` | `std::vector` | `surface_mesh_view` と同じ |
| `info` | `surface_read_info` | 読み込み時に行った変換 |
| `view()` | `surface_mesh_view` | この表面を参照する `surface_mesh_view` |

## `surface_read_info`

| メンバー（`std::size_t`） | 意味 |
|---|---|
| `merged_vertices` | 座標が等しいため統合した頂点（STL） |
| `triangulated_polygons` | 三角形に分割した、4 角以上の面 |
| `ignored_elements` | 読み飛ばした要素（OBJ の点） |

## `validate_surface`

`#include <tetramesh/validation.hpp>`

```cpp
result<validation_report> validate_surface( const surface_mesh_view& mesh, const validation_options& options = {} );
```

表面を検証し、見つかった問題を報告する。入力は変更しない。`generate()` も同じ検証を行うため、問題の一覧が必要な場合だけ呼び出せばよい。

表面の問題は `validation_report` に入る。`result` がエラーになるのは、配列の大きさが不正な場合（`invalid_input`）と、メモリ不足の場合（`out_of_memory`）だけ。

```cpp
const auto report = tetramesh::validate_surface( surface );
if ( report && !report->is_valid() )
    for ( const auto& issue : report->issues )
        std::cerr << to_string( issue.kind ) << ' ' << issue.elements[ 0 ] << '\n';
```

## `validation_options`

| メンバー | 型 | 既定値 | 意味 |
|---|---|---|---|
| `check_self_intersections` | `bool` | `true` | 自己交差を検査する。最も時間のかかる検査 |
| `plc` | `bool` | `false` | 開いた面、3 枚以上の三角形が共有する辺、任意の向きを許可する |
| `max_stored_issues` | `std::size_t` | `1000` | 記録する問題の数の上限。エラーと警告のそれぞれに適用する |
| `threads` | `unsigned` | `0` | スレッド数。0 ならすべてのハードウェアスレッドを使う。結果は変わらない |

## `validation_report`

| メンバー | 型 | 意味 |
|---|---|---|
| `is_valid()` | `bool` | エラーがなく、すべての検査が完了した |
| `issues` | `std::vector<validation_issue>` | 見つかった問題 |
| `error_count`、`warning_count` | `std::size_t` | エラーと警告の数（記録しなかったものを含む） |
| `truncated` | `bool` | 上限を超えて記録しなかった問題がある |
| `skipped_checks` | `std::vector<validation_check>` | ほかの問題のために省略した検査 |
| `vertex_count`、`triangle_count` | `std::size_t` | 頂点と三角形の数 |
| `component_count` | `std::size_t` | 頂点を共有してつながった部分（連結成分）の数 |
| `count( kind )` | `std::size_t` | 記録した問題のうち、`kind` の数 |

### `validation_issue`

| メンバー | 型 | 意味 |
|---|---|---|
| `kind` | `issue_kind` | 種類 |
| `severity` | `issue_severity` | `error` か `warning` |
| `elements` | `std::array<index_t, 2>` | 問題のある要素。意味は種類によって異なる。使わない要素は `invalid_index` |

### `issue_kind`

「要素」は `elements` に入る番号の種類で、V は頂点、T は三角形、S は線分。* の付いた種類は、`plc` が `true` なら報告しない。

| 値 | 要素 | 意味 |
|---|---|---|
| `empty_mesh` | | 三角形がない |
| `non_finite_coordinate` | V | 座標が無限大か NaN |
| `coordinate_out_of_range` | V | 座標が対応範囲外 |
| `index_out_of_range` | T | 頂点番号が範囲外 |
| `repeated_vertex_in_triangle` | T | 同じ頂点を 2 回使っている |
| `degenerate_triangle` | T | 3 頂点が一直線に並んでいる |
| `duplicate_vertex` | V, V | 座標が等しい |
| `duplicate_triangle` | T, T | 頂点が同じ |
| `open_boundary_edge` * | V, V | 三角形が 1 枚だけの辺 |
| `non_manifold_edge` * | V, V | 三角形が 3 枚以上の辺 |
| `inconsistent_orientation` * | T, T | 隣り合う三角形の向きが不一致 |
| `non_manifold_vertex` * | V | 周囲の三角形が、辺でつながらない 2 つ以上の部分に分かれている頂点 |
| `self_intersection` | T, T | 共有する頂点と辺以外で交差する |
| `unreferenced_vertex` | V | どの三角形・線分にも使われていない頂点（警告）。メッシュになる空間の中にある場合は、メッシュの頂点になる |
| `invalid_segment` | S | 頂点番号が範囲外、または両端が同じ |
| `duplicate_segment` | S, S | 両端が同じ |
| `segment_intersection` | S, T | 共有する頂点以外で交差する |
| `segments_intersect` | S, S | 共有する端点以外で交差する |
| `vertex_on_segment` | V, S | 線分の途中に頂点がある |
| `vertex_on_triangle` | V, T | 三角形の上に、どの三角形・線分にも使われていない頂点がある |

`std::string_view to_string( issue_kind kind )` は、値の名前を文字列で返す。

### `validation_check`

| 値 | 検査 |
|---|---|
| `geometry` | 退化した三角形、重複した頂点 |
| `topology` | 辺と頂点の接続、向き |
| `self_intersection` | 交差 |

## `to_error`

```cpp
error to_error( const validation_report& report );
```

報告の最初のエラーを `error` に変換する。`report.is_valid()` が `false` であること。
