# 表面の改善

日本語 | [English](../../en/api/surface_improvement.md)

`#include <tetramesh/surface_improvement.hpp>`

入力の表面から、細い三角形を減らす。細い三角形は、メッシュの表面にそのまま残り、接する四面体がつぶれる原因になる。

- [`improve_surface`](#improve_surface)、[`improve_surface_options`](#improve_surface_options)、[`improve_surface_result`](#improve_surface_result)

## `improve_surface`

```cpp
result<improve_surface_result> improve_surface( const surface_mesh_view& input, double tolerance,
                                                const improve_surface_options& options = {} );
```

隣り合う三角形の間の辺を入れ替え、頂点を取り除いて、小さい角のある三角形を減らす。

```cpp
const auto improved = tetramesh::improve_surface( surface->view(), 0.05 ); // 形のずれは 0.05 まで
if ( !improved ) return 1;
const auto result = tetramesh::generate( improved->surface.view(), options );
```

- `tolerance` は、形のずれの上限を長さで指定する（正の値）。元の表面のどの点からも、改善した表面までの距離はこの値以下になる。逆も同じ。
- 形全体の大きさの 0.05〜0.2 % 程度が目安になる。大きくするほど、細い三角形は減る。
- 残る頂点の位置は変わらない。新しい頂点も作らない。
- 表面は、自分自身と交差しない。拘束線分や、三角形に使われていない頂点とも接触しない。
- 次の辺と、その両端の頂点はそのまま残る。
  - 折れ目（2 枚の三角形の法線の角度が `sharp_angle_deg` を超える辺）。ただし、`tolerance` より細い三角形の辺は折れ目とみなさない
  - 面の番号（`surface_ids`）の境目
  - 拘束線分（`segments`）
  - 三角形が 1 枚だけの辺、3 枚以上で共有する辺、両側の三角形の向きがそろっていない辺
- 平らな面の中にある細い三角形の影響は、[`merge_coplanar_facets`](generate.md#generate_options)（既定で有効）だけで防げる。この関数は、細い三角形のある曲面に使う。
- 残す辺に囲まれた細い三角形や、`tolerance` を超えないと直せない三角形は残る。残った数は `thin_triangles` で確認できる。

| エラー | 条件 |
|---|---|
| `invalid_input` | `tolerance` またはオプションが不正。`plc` を `true` にしても `generate()` が受け付けない表面（交差、重複、面積が 0 の三角形など）。先に [`repair_surface()`](repair.md) で直す |
| `numerical_failure` | 座標が範囲外 |
| `unsupported_geometry` | 要素の数が `index_t` の範囲を超える |
| `out_of_memory` | メモリ不足 |

## `improve_surface_options`

| メンバー | 型 | 既定値 | 意味 |
|---|---|---|---|
| `min_angle_deg` | `double` | `25` | これより小さい角のある三角形を改善する。0 より大きく 60 以下 |
| `sharp_angle_deg` | `double` | `40` | 2 枚の三角形の法線の角度がこれを超える辺を、折れ目として残す。0 より大きく 90 未満 |
| `threads` | `unsigned` | `0` | スレッド数。0 ならすべてのハードウェアスレッドを使う。結果は変わらない |

## `improve_surface_result`

| メンバー | 型 | 意味 |
|---|---|---|
| `surface` | [`surface_mesh`](surface.md#surface_mesh) | 改善した表面。面の番号と拘束線分も含む |
| `vertex_sources` | `std::vector<index_t>` | 頂点ごとに、入力の頂点の番号 |
| `triangle_sources` | `std::vector<index_t>` | 三角形ごとに、近くにあった入力の三角形の番号。面の番号は同じ |
| `deviation` | `double` | 2 つの表面の距離の上限。`tolerance` 以下 |
| `thin_triangles` | `std::size_t` | `min_angle_deg` より小さい角が残った三角形の数 |
