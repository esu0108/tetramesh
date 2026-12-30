# 生成

日本語 | [English](../../en/api/generate.md)

`#include <tetramesh/generate.hpp>`

- [`generate`](#generate)
- [`generate_options`](#generate_options)、[`region_seed`](#region_seed)
- [`refinement_options`](#refinement_options)、[`size_field`](#size_field)
- [`optimization_options`](#optimization_options)
- [`generate_result`](#generate_result)
- [`generate_statistics`](#generate_statistics) と段階ごとの統計

## `generate`

```cpp
result<generate_result> generate( const surface_mesh_view& surface, const generate_options& options = {} );
```

三角形表面から四面体メッシュを生成する。返されるメッシュは `validate_mesh()` で検証済み。

| エラー | 条件 |
|---|---|
| `invalid_input` | 入力に誤りがある（[`validate_surface`](surface.md#validate_surface)）。オプションの値が範囲外。シードが空間の外か面の上にある。1 つの空間に異なる番号のシードがある。シードを指定せず、メッシュになる空間に接しない三角形か線分がある |
| `numerical_failure` | 座標が対応範囲外 |
| `unsupported_geometry` | シードを指定せず、面が 3 重以上の入れ子になっている。要素の数が `index_t` の範囲を超える |
| `boundary_recovery_failure` | 入力の辺または面を復元できない |
| `out_of_memory` | メモリ不足 |
| `cancelled` | `on_progress` が `false` を返した |
| `internal_error` | tetramesh の不具合 |

## `generate_options`

| メンバー | 型 | 既定値 | 意味 |
|---|---|---|---|
| `region_seeds` | `std::span<const region_seed>` | 空 | 空の場合、最も外側の面の内側から、その中にある面の内側を除いた部分をメッシュにする。指定した場合、シードのある空間だけをメッシュにする |
| `refinement` | `std::optional<refinement_options>` | 空 | 細分化。空の場合は行わない |
| `optimization` | `std::optional<optimization_options>` | 空 | 最適化。空の場合は行わない |
| `merge_coplanar_facets` | `bool` | `true` | 同じ平面上（`coplanar_tolerance` 以内）で隣り合い、面の番号も同じ三角形を分割し直す。平らな面に含まれる細長い三角形の影響を防ぐ。結果は [`tet_mesh::surface_triangles`](mesh.md#tet_mesh) に入る |
| `repair_rounding` | `bool` | `true` | 座標の丸めで反転した四面体を修復する |
| `plc` | `bool` | `false` | 開いた面と、3 枚以上の三角形が共有する辺を許可する。三角形の向きは問わない |
| `threads` | `unsigned` | `0` | スレッド数。0 ですべて使う。出力には影響しない |
| `on_progress` | [`progress_callback`](basics.md#progress) | なし | 進み具合を受け取る関数。`false` を返すと中断する |
| `coplanar_tolerance` | `double` | `3e-7` | `merge_coplanar_facets` で、同じ平面とみなす頂点のずれ。外接直方体の最も長い辺に対する比で、0〜0.001。既定値は、float に丸めた座標（バイナリ STL など）でも傾いた平らな面をまとめられる大きさ。大きさ 1 m の形状では 0.3 µm にあたる。これより小さい段差や曲がりを残すには小さくする（double の丸めだけなら `1e-12` 程度）。float に丸めた座標で、形状が原点から離れている場合は、大きくする（[使い方](../usage.md)に式がある）。0 の場合と、許容誤差を使って正しいメッシュを作れなかった場合は、厳密に同じ平面にある三角形だけをまとめる |

`options.refinement.emplace()` で、細分化が既定値で有効になる。戻り値の参照を通して値を変えられる。`optimization` も同じ。

## `region_seed`

| メンバー | 型 | 意味 |
|---|---|---|
| `point` | `std::array<double, 3>` | 空間の内部の点。面の上は不可 |
| `region_id` | `std::int32_t` | その空間の四面体に割り当てる番号 |

## `refinement_options`

点を挿入して、四面体をサイズと形の目標に近づける。

| メンバー | 型 | 既定値 | 意味 |
|---|---|---|---|
| `max_radius_edge_ratio` | `double` | `2.0` | （外接球の半径 / 最短の辺）の上限。0 で制限なし。小さくするほど点が増え、点の上限に達しやすくなる。最適化は、つぶれた四面体をなくすために、この 2 倍まで許す |
| `size` | `size_field` | なし | 辺の長さの上限。四面体の最も長い辺を、[四面体に適用されるサイズ](quality.md#analyze_size)と比較する |
| `max_points` | `std::size_t` | `0` | 挿入する点の数の上限。0 の場合、入力とサイズから自動で決める。実際の値は `statistics.refinement.point_budget` に入る |
| `regions` | `std::size_t` | `0` | 並列に処理する区域の数。0 で自動（処理の途中で変わる）、1 で逐次処理。出力に影響する |
| `feature_size_factor` | `double` | `0.125` | 形を改善するための分割で作る辺の、長さの下限。入力の局所的な細かさ（互いに接していない、近くの面どうしの距離。四面体を作らない隙間をはさむ面は、表面の上の点では数えない。表面のすぐ内側の点では数えることがある）に対する倍率で指定する。0 で無効 |

## `size_field`

`#include <tetramesh/size_field.hpp>`

目標の辺の長さ。複数の指定が重なる点では、最も小さい値を使う。指定のない点では制限しない。

| メンバー | 型 | 意味 |
|---|---|---|
| `global_size` | `double` | 全体のサイズ。0 で指定なし（既定値） |
| `balls` | `std::vector<ball>` | 球の内部のサイズ。球に一部でも重なる四面体すべてに適用する。`ball` は `center`、`radius`、`size` |
| `boxes` | `std::vector<box>` | 座標軸に平行な直方体の内部のサイズ。直方体に一部でも重なる四面体すべてに適用する。`box` は `min`、`max`、`size` |
| `regions` | `std::vector<region>` | 領域のサイズ。`region` は `region_id`、`size` |
| `patches` | `std::vector<patch>` | 面や線分の近くのサイズ。三角形または線分からの距離が `distance` 以下の部分に、一部でも重なる四面体すべてに適用する。`patch` は `triangles`、`segments`、`distance`、`size`。入力の面や線分から作るには [`surface_patch()`・`segment_patch()`](quality.md#surface_patchsegment_patch) を使う |
| `gradation` | `double` | 球・直方体・面や線分の近く・領域の外側で、サイズが大きくなる割合。そこから距離 `d` の位置のサイズを「指定したサイズ + `gradation` × `d`」以下にする。0 の場合は制限しない（既定値） |
| `function` | `std::function<double( const std::array<double, 3>&, std::int32_t )>` | 点と領域の番号からサイズを返す関数。四面体の重心で評価するので、四面体より小さい範囲の変化は見落とす場合がある。確実に細かくする範囲は `balls`、`boxes`、`patches` のいずれかでも指定する。0 以下、無限大、NaN を返した点では制限しない。複数のスレッドから同時に呼ばれる |

サイズ場を扱う関数は [品質と目標](quality.md#check_size_fieldevaluate_size) にある。

## `optimization_options`

二面角の小さい四面体を、つなぎ替えと点の移動によって改善する。サイズと形の目標は維持する。

| メンバー | 型 | 既定値 | 意味 |
|---|---|---|---|
| `min_dihedral_deg` | `double` | `30.0` | 最小の二面角（度）がこの値より小さい四面体を対象にする。0 以上 90 以下 |
| `max_passes` | `std::size_t` | `2` | 繰り返しの回数。増やすと品質は少し上がるが、時間がかかる |
| `flips` | `bool` | `true` | 四面体をつなぎ替える |
| `smoothing` | `bool` | `true` | 点を移動する。入力の頂点は移動しない |
| `boundary_smoothing` | `bool` | `true` | 表面に追加した点も、表面に沿って移動する |
| `insertion` | `bool` | `true` | 4 頂点がすべて表面にある四面体の近くに、内部の点を追加する。元からある辺が新しい四面体には長すぎて、サイズの上限をわずかに超えることがある |
| `regions` | `std::size_t` | `0` | `refinement_options::regions` と同じ |

## `generate_result`

| メンバー | 型 | 意味 |
|---|---|---|
| `mesh` | [`tet_mesh`](mesh.md#tet_mesh) | メッシュ |
| `statistics` | `generate_statistics` | 統計 |

## `generate_statistics`

| メンバー | 型 | 意味 |
|---|---|---|
| `input_vertices` | `std::size_t` | 入力の頂点の数 |
| `steiner_points` | `std::size_t` | 追加した点の数 |
| `tetrahedra` | `std::size_t` | 四面体の数 |
| `regions` | `std::size_t` | 領域の数 |
| `hole_spaces` | `std::size_t` | メッシュにしなかった空間の数 |
| `recovery` | `recovery_statistics` | 境界の復元 |
| `rounding` | `rounding_statistics` | 座標の丸め |
| `refinement` | `refinement_statistics` | 細分化 |
| `optimization` | `optimization_statistics` | 最適化 |
| `timings` | `generate_timings` | 段階ごとの時間 |
| `exact_fallback` | `bool` | `coplanar_tolerance` の範囲でまとめると正しいメッシュを作れず、厳密に同じ平面にある三角形だけをまとめて作り直した。丸めでわずかにずれた平らな面に、つぶれた四面体が残ることがある |

### `recovery_statistics`

| メンバー（`std::size_t`） | 意味 |
|---|---|
| `missing_segments` | 最初の Delaunay 分割に含まれなかった入力の辺 |
| `missing_facets` | 辺の復元後も含まれなかった入力の面 |
| `steiner_points` | 辺と面の復元のために追加した点の数 |

### `rounding_statistics`

| メンバー（`std::size_t`） | 意味 |
|---|---|
| `inverted_before_repair` | 座標の丸めで反転した四面体 |
| `repair_points` | 修復のために追加した点 |
| `inverted_after` | 修復後も反転している四面体。通常は 0 |

### `refinement_statistics`

| メンバー | 型 | 意味 |
|---|---|---|
| `segment_points`、`facet_points`、`interior_points` | `std::size_t` | 入力の辺の上、面の上、内部に挿入した点 |
| `rejected` | `std::size_t` | 検査で不正と判定され、取り消した挿入 |
| `unsplittable` | `std::size_t` | 辺が短くなりすぎるため行わなかった分割 |
| `flips` | `std::size_t` | つなぎ替えの回数 |
| `budget_exhausted` | `bool` | 点の上限に達した |
| `point_budget` | `std::size_t` | 実際に適用された点の上限 |
| `feature_floor` | `double` | 分割で作る辺の長さの下限。サイズの 1/32 の方が小さい場所では、そちらを使う |
| `protected_skips` | `std::size_t` | 入力の鋭い角や細長い三角形の近くに残った、目標を満たさない四面体 |
| `protected_insertions` | `std::size_t` | 入力の鋭い角や細長い三角形の近くに挿入した点 |
| `parallel_rounds` | `std::size_t` | 並列処理の回数 |
| `round_insertions`、`round_boundary_points` | `std::size_t` | 並列処理で挿入した点と、そのうち表面の点 |
| `round_deferred` | `std::size_t` | 逐次処理に回した候補 |

### `optimization_statistics`

| メンバー | 型 | 意味 |
|---|---|---|
| `passes` | `std::size_t` | 繰り返した回数 |
| `face_removals`、`edge_removals` | `std::size_t` | 面または辺を取り除くつなぎ替え |
| `smoothed`、`boundary_smoothed` | `std::size_t` | 移動した点と、そのうち表面の点 |
| `insertions` | `std::size_t` | 追加した内部の点 |
| `parallel_rounds`、`round_changes` | `std::size_t` | 並列処理の回数と、並列処理で行った操作の数 |
| `min_dihedral_before`、`min_dihedral_after` | `double` | 最適化の前後の、最小の二面角（度） |

### `coarsening_statistics`

[`coarsen_mesh()`](adapt.md#coarsen_mesh) と [`adapt_anisotropic()`](adapt.md#adapt_anisotropic) の統計。

| メンバー（`std::size_t`） | 意味 |
|---|---|
| `passes` | 繰り返した回数 |
| `short_edges` | 見つかった短い辺（全繰り返しの合計） |
| `removed_interior`、`removed_facet`、`removed_segment` | 削除した点（内部、面の上、辺の上） |
| `rejected_boundary`、`rejected_quality`、`rejected_invalid` | 行わなかった縮約（境界が変わる、目標を満たさなくなる、メッシュが不正になる） |
| `parallel_rounds` | 並列処理の回数 |

### `anisotropy_statistics`

[`adapt_anisotropic()`](adapt.md#adapt_anisotropic) の統計。

| メンバー | 型 | 意味 |
|---|---|---|
| `passes` | `std::size_t` | 繰り返した回数 |
| `long_edges` | `std::size_t` | 見つかった長い辺（全繰り返しの合計） |
| `split_interior`、`split_facet`、`split_segment` | `std::size_t` | 分割した辺（内部、面の上、入力の辺の上） |
| `rejected_splits` | `std::size_t` | 行わなかった分割 |
| `point_limit` | `bool` | 点の上限に達した |

### `generate_timings`

実時間（秒）。`input_validation`、`delaunay`、`segment_recovery`、`facet_recovery`、`regions`、`refinement`、`optimization`、`rounding_repair`、`output`、`output_validation`、`total`。
