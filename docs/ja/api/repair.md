# 表面の修復

日本語 | [English](../../en/api/repair.md)

`#include <tetramesh/repair.hpp>`

`validate_surface()` が問題を報告する表面を、問題のある場所だけ直す。

- [`repair_surface`](#repair_surface)、[`repair_options`](#repair_options)
- [`repair_result`](#repair_result)、[`repair_counts`](#repair_counts)

## `repair_surface`

```cpp
result<repair_result> repair_surface( const surface_mesh_view& input, const repair_options& options = {} );
```

```cpp
const auto surface = tetramesh::io::read_surface( "part.stl" );
if ( !surface ) return 1;
tetramesh::repair_options repair;
repair.tolerance = 1e-4; // 閉じる隙間の幅
const auto repaired = tetramesh::repair_surface( surface->view(), repair );
if ( !repaired ) return 1;
if ( !repaired->remaining.is_valid() )
    std::cerr << to_error( repaired->remaining ).message << '\n'; // 直せなかった問題
const auto result = tetramesh::generate( repaired->surface.view(), options );
```

次の順に直す。

1. 有限でない座標を使う三角形を取り除き、座標の等しい頂点を統合する。
2. 閉じていて問題のない立体はそのままにし、それ以外の部分のつながりを直す。
   - 開いた辺（三角形が 1 枚だけの辺）どうしの隙間を、`tolerance` の幅まで閉じる。辺の途中にほかの辺の頂点がある場合は、その位置で辺を分ける。
   - 面積が 0 の三角形と、重複した三角形を取り除く。
   - 閉じた表面から出ている余分な面（3 枚以上の三角形が共有する辺につながる、開いた部分）を取り除く。
   - 隣り合う三角形の向きを、面積の大きい側にそろえる。
   - 残った穴を、縁の頂点を結ぶ三角形で塞ぐ。
3. `min_piece_size` より小さい部分を取り除く。
4. 交差する三角形を、交わる線に沿って分ける。そのうえで、全体の外側の面だけを残す。重なる立体や接する立体は 1 つになり、表面が裏返って重なった部分は消える。

- 問題のない部分の頂点、三角形、面の番号、並び順は変わらない。
- `plc` が `true` の場合は、余分な面の除去、向きの統一、穴埋めを行わない。交差する三角形は分けるだけで、内部の面も残す。
- **別の立体の中に、接触せずに入っている立体**は空洞とみなし、そのまま残す。
- **立体どうしが辺や頂点だけで接する場合**は、直さずに `remaining` で報告する（`non_manifold_edge`、`non_manifold_vertex`）。このような表面は、`generate_options::plc` を `true` にすると `generate()` に渡せる。
- 交差する線の上に作る頂点の座標は、double に丸める。交差している部分では、10⁻¹¹（全体の大きさに対する比）または `tolerance` 以内の点を 1 つにまとめる。
- 穴を塞ぐ面は、縁を結ぶ面積の小さい面になる。大きな穴の元の曲面は再現しない。
- すべての問題を直せる保証はない。結果は必ず `remaining` で確認する。

| エラー | 条件 |
|---|---|
| `invalid_input` | 配列の大きさまたは頂点番号が不正。`tolerance` または `min_piece_size` が負か、有限でない |
| `unsupported_geometry` | 要素の数が `index_t` の範囲を超える |
| `out_of_memory` | メモリ不足 |

## `repair_options`

| メンバー | 型 | 既定値 | 意味 |
|---|---|---|---|
| `tolerance` | `double` | `0` | 開いた辺どうしの隙間を、この幅まで閉じる。0 の場合は、正確に重なる辺だけをつなぐ。交差している部分では、この距離以内の点を 1 つにまとめる。表面の細かい部分より小さい値にする |
| `plc` | `bool` | `false` | `generate_options::plc` と同じ。開いた面、3 枚以上の三角形が共有する辺、任意の向き、立体の内部の面を残す |
| `resolve_intersections` | `bool` | `true` | 交差する三角形を分け、外側の面だけを残す |
| `fill_holes` | `bool` | `true` | 残った穴を塞ぐ |
| `hole_surface_id` | `std::int32_t` | `0` | 穴を塞ぐ三角形の面の番号 |
| `min_piece_size` | `double` | `0` | 外接箱の対角線がこれより短い、つながった部分を取り除く。0 の場合は取り除かない |
| `threads` | `unsigned` | `0` | スレッド数。0 ならすべてのハードウェアスレッドを使う。結果は変わらない |

## `repair_result`

| メンバー | 型 | 意味 |
|---|---|---|
| `surface` | [`surface_mesh`](surface.md#surface_mesh) | 修復した表面。どこからも使われない頂点は含まない |
| `vertex_sources` | `std::vector<index_t>` | 頂点ごとに、入力の頂点の番号。交差する線の上に作った頂点は `invalid_index` |
| `triangle_sources` | `std::vector<index_t>` | 三角形ごとに、入力の三角形の番号。穴を塞ぐ三角形は `invalid_index` |
| `counts` | `repair_counts` | 直した箇所の数 |
| `remaining` | [`validation_report`](surface.md#validation_report) | 修復後の検証の結果。`is_valid()` が `true` なら `generate()` に渡せる。`plc` を `true` にして修復した場合は、`generate_options::plc` も `true` にする |

## `repair_counts`

| メンバー（`std::size_t`） | 意味 |
|---|---|
| `merged_vertices` | 統合した頂点 |
| `removed_triangles` | 取り除いた、つぶれた・重複した・座標が不正な三角形 |
| `split_edges` | 開いた辺を分けた回数 |
| `removed_flaps` | 取り除いた余分な面 |
| `removed_pieces` | 取り除いた小さい部分 |
| `flipped_triangles` | 向きを変えた三角形 |
| `resolved_intersections` | 解消した交差（三角形の組の数） |
| `filled_holes` | 塞いだ穴 |
| `open_holes` | 塞げなかった穴。`resolve_intersections` が `false` で、塞ぐ面が表面のほかの部分と交差する場合など |
