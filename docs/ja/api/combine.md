# 立体の組み合わせ

日本語 | [English](../../en/api/combine.md)

`#include <tetramesh/combine.hpp>`

重なる立体、接する立体、入れ子の立体を、領域ごとに分かれた 1 つの表面にまとめる。材料の異なる部品を 1 つのメッシュにする場合に使う。領域の境界の節点は、両側の四面体が共有する。

- [`combine_bodies`](#combine_bodies)、[`body`](#body)、[`combine_options`](#combine_options)、[`combine_result`](#combine_result)

## `combine_bodies`

```cpp
result<combine_result> combine_bodies( std::span<const body> bodies, const combine_options& options = {} );
```

```cpp
// 重なる部分は、後に書いた立体の領域になる
const std::vector<tetramesh::body> bodies{ { outer.view(), 1 }, { b.view(), 3 }, { a.view(), 2 } };
const auto combined = tetramesh::combine_bodies( bodies );
if ( !combined || !combined->remaining.is_valid() ) return 1;

tetramesh::generate_options options;
options.plc = true; // 必ず指定する
options.region_seeds = combined->region_seeds;
const auto result = tetramesh::generate( combined->surface.view(), options );
```

- **重なる部分**は、最後に書いた立体の領域になる。外側の立体から順に書けば、入れ子の立体もそのまま扱える。
- **領域の番号を省略した立体**（`std::nullopt`）は、それより前の立体をくり抜く。
- **同じ番号の立体**は 1 つの領域になり、間に面は残らない。
- ほかの立体からはみ出した部分も、その立体の領域として残る。
- 番号が異なる領域の境界の三角形は、出力の `boundary_triangles` に両側から 1 回ずつ現れる。外側の表面だけを選ぶには、立体ごとに異なる `surface_ids` を付ける。
- 立体の表面が別の立体の頂点のすぐ近くを通ると、短い辺と細い三角形ができ、つぶれた四面体が増える。曲面では `tolerance` を指定すると、大きく減ることが多い。
- 平行に近い角度で交わる面や、ごく狭い隙間がある形状では、まとめた表面から `generate()` でメッシュを作るのに時間がかかることや、失敗することがある。`tolerance` を指定すると解決する場合がある。

| エラー | 条件 |
|---|---|
| `invalid_input` | 立体が 1 つもない。`generate()` が受け付けない表面がある（先に [`repair_surface()`](repair.md) で直す）。`gap` または `tolerance` が負か、有限でない |
| `numerical_failure` | 座標が範囲外。または、立体の間の空間が薄すぎて、内部の点が見つからない |
| `unsupported_geometry` | 拘束線分がある。または、要素の数が `index_t` の範囲を超える |
| `out_of_memory` | メモリ不足 |

## `body`

| メンバー | 型 | 意味 |
|---|---|---|
| `surface` | [`surface_mesh_view`](surface.md#surface_mesh_view) | 閉じた表面。内側にある別の面は空洞になる。`surface_ids` は結果に引き継がれる |
| `region_id` | `std::optional<std::int32_t>` | 領域の番号。値がなければ、くり抜く |

## `combine_options`

| メンバー | 型 | 既定値 | 意味 |
|---|---|---|---|
| `gap` | `double` | `0` | この距離までの隙間や食い込みは、接しているとみなして閉じる。double の丸めによるずれは、0 でも考慮する。バイナリ STL のように座標が float に丸められている場合は、丸めの数倍（最大の座標の `1e-6` 倍程度）にする。大きすぎると失敗することがある |
| `tolerance` | `double` | `0` | 表面の点をこの距離まで動かして、短い辺を取り除く。曲面では、表面の辺の長さの 1/10〜1/4 程度が目安になる。0 の場合、短い辺は取り除かない。点が動くのは立体が接する所だけで、丸め誤差の程度（`gap` が 0 なら、全体の大きさの約 1e-11 倍まで） |
| `threads` | `unsigned` | `0` | スレッド数。0 ならすべてのハードウェアスレッドを使う。結果は変わらない |

## `combine_result`

| メンバー | 型 | 意味 |
|---|---|---|
| `surface` | [`surface_mesh`](surface.md#surface_mesh) | まとめた表面。`generate_options::plc` を `true` にして使う |
| `region_seeds` | `std::vector<region_seed>` | 各領域の内部の点。1 つの領域に複数の点があることもある |
| `triangle_bodies` | `std::vector<index_t>` | 三角形ごとに、元の立体の番号 |
| `triangle_sources` | `std::vector<index_t>` | 三角形ごとに、その立体の中での元の三角形の番号 |
| `remaining` | [`validation_report`](surface.md#validation_report) | まとめた表面の検証の結果。`is_valid()` が `true` なら `generate()` に渡せる |
