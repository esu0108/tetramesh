# メッシュ

日本語 | [English](../../en/api/mesh.md)

- [`tet_mesh`](#tet_mesh)、[`steiner_point`](#steiner_point)、[`mesh_diagnostics`](#mesh_diagnostics)
- [`build_adjacency`](#build_adjacency)、[`mesh_adjacency`](#mesh_adjacency)
- [`build_point_locator`](#build_point_locator)、[`point_locator`](#point_locator)、[`point_location`](#point_location)
- [`validate_mesh`](#validate_mesh)、[`mesh_validation_report`](#mesh_validation_report)

## `tet_mesh`

`#include <tetramesh/generate.hpp>`

四面体メッシュ。以下の表で、`n` は頂点、`m` は四面体、`b` は境界三角形、`e` は線分に沿った辺の数を表す。

**頂点**

| メンバー | 型 | 大きさ | 意味 |
|---|---|---|---|
| `coordinates` | `std::vector<double>` | 3n | x y z。入力の頂点が元の順に並び、その後に追加した点が並ぶ |
| `input_vertex_count` | `std::size_t` | | 入力の頂点の数 |
| `steiner_points` | `std::vector<steiner_point>` | n − `input_vertex_count` | 追加した点。`steiner_points[ k ]` は頂点 `input_vertex_count + k` |

**四面体**

| メンバー | 型 | 大きさ | 意味 |
|---|---|---|---|
| `tetrahedra` | `std::vector<index_t>` | 4m | 頂点番号 a b c d。`det[ b - a, c - a, d - a ] > 0` の向き |
| `tetrahedron_regions` | `std::vector<std::int32_t>` | m | 領域の番号。シードを指定しない場合は 0 |
| `neighbors` | `std::vector<index_t>` | 4m | 四面体ごとに 4 つ。`i` 番目は、頂点 `i` に向かい合う面を共有する四面体。ない場合は `invalid_index` |

**境界**

境界三角形には、メッシュの外側の面、領域の境界面、`plc` で指定した空間内部の面が含まれる。領域の境界面と空間内部の面は、両側から 1 回ずつ現れる。

| メンバー | 型 | 大きさ | 意味 |
|---|---|---|---|
| `boundary_triangles` | `std::vector<index_t>` | 3b | 頂点番号。法線は、属する四面体の外を向く |
| `boundary_triangle_sources` | `std::vector<index_t>` | b | 対応する入力の三角形。`merge_coplanar_facets` が有効（既定）の場合は、`surface_triangles` の中で、同じグループの最初の三角形 |
| `boundary_triangle_tetrahedra` | `std::vector<index_t>` | b | 属する四面体 |
| `boundary_triangle_surface_ids` | `std::vector<std::int32_t>` | b | 対応する入力の三角形の `surface_ids`。指定がなければ 0 |

**線分**（入力で `segments` を指定した場合）

| メンバー | 型 | 大きさ | 意味 |
|---|---|---|---|
| `segment_edges` | `std::vector<index_t>` | 2e | 線分に沿ったメッシュの辺。線分ごとに、端から順に並ぶ |
| `segment_edge_sources` | `std::vector<index_t>` | e | 対応する入力の線分 |

**分割し直した表面**（`merge_coplanar_facets` を `false` にした場合は空）

| メンバー | 型 | 意味 |
|---|---|---|
| `surface_triangles` | `std::vector<index_t>` | 分割し直した後の三角形。数は入力と同じ |
| `surface_triangle_groups` | `std::vector<index_t>` | `surface_triangles` の三角形ごとの、グループの番号。グループは、同じ平面上でつながった三角形の集まり |
| `input_triangle_groups` | `std::vector<index_t>` | 入力の三角形ごとの、グループの番号 |
| `coplanar_tolerance` | `double` | グループの頂点と平面との距離の上限（座標と同じ単位）。0 の場合、グループは厳密に同じ平面にある |

**その他**

| メンバー | 型 | 意味 |
|---|---|---|
| `diagnostics` | `mesh_diagnostics` | 細分化に関する補助情報 |

## `steiner_point`

追加した点の正確な位置。辺と面の上の点の正確な位置は次の式で表され、`coordinates` にはそれを丸めた値が入る。

| `kind` | 位置 |
|---|---|
| `steiner_kind::segment` | `a + t (b - a)`。入力の辺か線分の上 |
| `steiner_kind::facet` | `a + t (b - a) + s (c - a)`。入力の三角形の中 |
| `steiner_kind::interior` | `coordinates` の値 |

| メンバー | 型 | 意味 |
|---|---|---|
| `kind` | `steiner_kind` | 種類 |
| `a`、`b`、`c` | `index_t` | 入力の頂点の番号。使わない場合は `invalid_index` |
| `t`、`s` | `double` | 式の係数 |

## `mesh_diagnostics`

細分化に関する補助情報。`report_unmet()` や可視化に使う。細分化が無効の場合は空。

| メンバー | 型 | 意味 |
|---|---|---|
| `protected_vertices` | `std::vector<index_t>` | 入力の鋭い角の頂点 |
| `protected_radii` | `std::vector<double>` | 形を改善するための分割を行わない、頂点を中心とする球の半径 |
| `protected_segments` | `std::vector<index_t>` | 面と面が狭い角度で接する入力の辺と、表面のなめらかな部分にある、サイズに比べて細長い入力三角形の長い辺。1 本につき頂点番号 2 つ |
| `protected_segment_radii` | `std::vector<double>` | 形を改善するための分割を行わない、辺からの距離 |
| `feature_size` | `std::vector<double>` | 頂点ごとの、入力の局所的な細かさ。体積の内部に追加した点では、実際の値以上の見積もり。`feature_size_factor` が 0 の場合は空 |

## `build_adjacency`

`#include <tetramesh/adjacency.hpp>`

```cpp
result<mesh_adjacency> build_adjacency( const tet_mesh& mesh );
```

頂点・辺・面と四面体の隣接関係を求める。四面体どうしの隣接は `tet_mesh::neighbors` を使う。

エラー：`invalid_input`（頂点番号が範囲外）、`unsupported_geometry`（辺または面が多すぎる）、`out_of_memory`。

```cpp
// 頂点 v を含む四面体
for ( std::size_t k = a.vertex_tetrahedra_offsets[ v ]; k < a.vertex_tetrahedra_offsets[ v + 1 ]; ++k )
    use( a.vertex_tetrahedra[ k ] );
```

## `mesh_adjacency`

| メンバー | 型 | 意味 |
|---|---|---|
| `vertex_tetrahedra_offsets` | `std::vector<std::size_t>` | `vertex_tetrahedra` の中で、頂点ごとの範囲が始まる位置。末尾に全体の要素数が入る |
| `vertex_tetrahedra` | `std::vector<index_t>` | 頂点を含む四面体 |
| `edges` | `std::vector<index_t>` | 辺。頂点番号 2 つ（小さい方が先） |
| `tetrahedron_edges` | `std::vector<index_t>` | 四面体ごとに辺 6 つ：ab、ac、ad、bc、bd、cd |
| `edge_tetrahedra_offsets` | `std::vector<std::size_t>` | `edge_tetrahedra` の中で、辺ごとの範囲が始まる位置。末尾に全体の要素数が入る |
| `edge_tetrahedra` | `std::vector<index_t>` | 辺を含む四面体 |
| `faces` | `std::vector<index_t>` | 面。頂点番号 3 つ（小さい順） |
| `tetrahedron_faces` | `std::vector<index_t>` | 四面体ごとに面 4 つ。`i` 番目は頂点 `i` に向かい合う面 |
| `face_tetrahedra` | `std::vector<index_t>` | 面ごとに四面体 2 つ。四面体が 1 つだけの場合、2 つ目は `invalid_index` |

## `build_point_locator`

`#include <tetramesh/locate.hpp>`

```cpp
result<point_locator> build_point_locator( const tet_mesh& mesh );
```

点を含む四面体を検索する [`point_locator`](#point_locator) を作る。正の向きでない四面体は検索の対象にしない。

エラー：`invalid_input`（頂点番号が範囲外）、`numerical_failure`（対応範囲外の座標）、`out_of_memory`。

```cpp
const auto locator = tetramesh::build_point_locator( mesh );
if ( !locator ) return 1;
const auto at = locator->locate( { 0.5, 0.5, 0.5 } );
if ( at.is_inside() )
{
    double value = 0; // 頂点の値から補間した値
    for ( std::size_t i = 0; i < 4; ++i )
        value += at.weights[ i ] * vertex_values[ mesh.tetrahedra[ 4 * std::size_t{ at.tetrahedron } + i ] ];
}
```

## `point_locator`

```cpp
point_location locate( const std::array<double, 3>& p ) const;
std::vector<point_location> locate_all( std::span<const double> points, unsigned threads = 0 ) const;
```

| メンバー | 意味 |
|---|---|
| `locate` | 点 `p` を含む四面体を返す |
| `locate_all` | 複数の点（点ごとに x y z）を並列に検索し、点の順に結果を返す。`threads` は結果に影響しない |

- 点がメッシュの内部にあるかどうかは、`coordinates` の値に対して厳密に判定する。隣り合う四面体の間で見落とすことはない。曲面を三角形で近似した形状では、元の曲面上の点がメッシュの外になる場合がある。
- 必要なデータの写しを持つので、作成後に元のメッシュを破棄できる。
- 複数のスレッドから同時に使用できる。

## `point_location`

| メンバー | 型 | 意味 |
|---|---|---|
| `tetrahedron` | `index_t` | 点を含む四面体。点が共有された面・辺・頂点の上にある場合は、番号が最も小さいもの。メッシュの外では `invalid_index` |
| `weights` | `std::array<double, 4>` | 重心座標。四面体の頂点の順に並び、0 以上で、合計は 1。点が面の上にある場合、向かい合う頂点の値は正確に 0。メッシュの外ではすべて 0 |
| `is_inside()` | `bool` | メッシュの内部または境界上にある |

## `validate_mesh`

`#include <tetramesh/mesh_validation.hpp>`

```cpp
mesh_validation_report validate_mesh( const tet_mesh& mesh, const surface_mesh_view& input, unsigned threads = 0 );
```

メッシュの整合性と、入力の表面との一致を厳密に検証する。`generate()` などが返すメッシュは検証済みなので、ファイルから読み直したメッシュなどに使う。

面を共有しない部分どうしの重なりは検出しない。

## `mesh_validation_report`

| メンバー | 型 | 意味 |
|---|---|---|
| `is_valid()` | `bool` | 問題が見つからなかった |
| `issues` | `std::vector<mesh_issue>` | 見つかった問題。最大 100 件 |
| `issue_count` | `std::size_t` | 問題の数 |
| `uncovered_facets` | `std::size_t` | 対応する境界三角形のない、入力の三角形の数。シードを指定した場合だけ生じる |
| `uncovered_segments` | `std::size_t` | 対応する辺のない、入力の線分の数。シードを指定した場合だけ生じる |

### `mesh_issue`

| メンバー | 型 | 意味 |
|---|---|---|
| `kind` | `mesh_issue_kind` | 種類 |
| `element` | `index_t` | 問題のある要素の番号（四面体、境界三角形、入力の三角形のいずれか） |
| `detail` | `std::string` | 説明 |

### `mesh_issue_kind`

| 値 | 意味 |
|---|---|
| `malformed_arrays` | 配列の大きさが不正、または入力の頂点が変更されている |
| `invalid_steiner_point` | 追加した点の座標が `steiner_points` の式と一致しない |
| `invalid_tetrahedron` | 頂点番号が範囲外、または重複している |
| `non_positive_tetrahedron` | 向きが正でない |
| `non_conforming_face` | 1 つの面を、3 つ以上の四面体または同じ側の 2 つの四面体が共有している |
| `wrong_neighbor` | `neighbors` が実際の隣接と一致しない |
| `wrong_boundary_triangle` | 境界三角形が実際の境界と一致しない |
| `facet_not_covered` | 入力の三角形と、対応する境界三角形の範囲が一致しない |
| `surface_retriangulation` | `surface_triangles` が入力の表面と一致しない |
| `segment_not_covered` | 入力の線分に沿ったメッシュの辺が途切れている |
