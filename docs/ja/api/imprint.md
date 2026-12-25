# 表面の切り分け

日本語 | [English](../../en/api/imprint.md)

`#include <tetramesh/imprint.hpp>`（`convex_volume.hpp` を含む）

表面の一部を切り分けて、面の番号（`surface_ids`）を付ける。電極、荷重をかける面、流入口など、入力の三角形の分割と合わない範囲に境界条件を設定する場合に使う。

- [`imprint`](#imprint)、[`imprint_area`](#imprint_area)、[`imprint_options`](#imprint_options)、[`imprint_result`](#imprint_result)
- [`convex_volume`](#convex_volume)、[立体を作る関数](#立体を作る関数)

## `imprint`

```cpp
result<imprint_result> imprint( const surface_mesh_view& input, std::span<const imprint_area> areas,
                                const imprint_options& options = {} );
```

表面のうち立体の内部にある部分を、その輪郭に沿って切り分け、番号を付ける。

```cpp
// 上面の円形の範囲に番号 1 を付ける
const auto disc = tetramesh::cylinder_volume( { 0.5, 0.5, 1 }, { 0, 0, 1 }, 0.1, 0.05 );
if ( !disc ) return 1;
const std::vector<tetramesh::imprint_area> areas{ { { *disc }, 1 } };
const auto marked = tetramesh::imprint( surface, areas );
if ( !marked ) return 1;
const auto result = tetramesh::generate( marked->surface.view(), options );
```

- 立体の表面ではなく、立体と重なる部分の入力表面に番号を付ける。裏側の面に番号が付かないように、立体の奥行きを決める。
- 範囲が重なる場合は、後の範囲の番号になる。範囲の外側の番号は変わらない。
- `tolerance` が範囲の幅に近いと、細い部分が途切れて分かれることがある。小さくても、面を共有する範囲では、ごくまれに起きる。
- 表面の形と、入力の頂点の座標は変わらない。
- 1 つの三角形を分けた部分は、double の丸めの範囲で同じ平面にある。[`merge_coplanar_facets`](generate.md#generate_options) が有効（既定）なら、平らな面を細かく分けた影響はない。番号の異なる部分はまとめないので、輪郭は残る。
- 拘束線分（`segments`）は、対応する辺が分かれると、同じ位置で分かれる。
- 三角形 3 枚以上で共有する辺や、開いた表面にも使える。

| エラー | 条件 |
|---|---|
| `invalid_input` | 配列の大きさ、頂点番号、座標が不正。立体または `tolerance` が不正。立体の内部に表面がない範囲がある |
| `unsupported_geometry` | 要素の数が `index_t` の範囲を超える |
| `out_of_memory` | メモリ不足 |

## `imprint_area`

| メンバー | 型 | 意味 |
|---|---|---|
| `volumes` | `std::vector<convex_volume>` | 1 つ以上の凸な立体。いずれかの内部にある部分を対象にする。凸でない範囲は、複数の立体を組み合わせて表す |
| `surface_id` | `std::int32_t` | 付ける番号 |

## `imprint_options`

| メンバー | 型 | 既定値 | 意味 |
|---|---|---|---|
| `tolerance` | `double` | `0` | 輪郭が表面の頂点や辺（平らな面の内側の辺を除く）のすぐ近くを通る場合に、輪郭を最大でこの距離だけ動かして、その頂点や辺に合わせる。面を共有する立体や範囲の境目は、両側で同じように動くので、間に隙間はできない。輪郭と辺の間に小さい角度ができて、形の悪い四面体が残るのを防ぐ。曲面では、輪郭の辺と表面の三角形の辺のうち、最も短い辺の長さの 1/4 が目安。`cylinder_volume()` の輪郭の辺の長さは、約 `2π × radius / corners`。目安よりずっと小さい値では、0 の場合より形が悪くなることがある |

## `imprint_result`

| メンバー | 型 | 意味 |
|---|---|---|
| `surface` | [`surface_mesh`](surface.md#surface_mesh) | 切り分けた表面。入力の頂点は、元の順序で先頭に並ぶ |
| `triangle_sources` | `std::vector<index_t>` | 三角形ごとに、元の三角形の番号 |

## `convex_volume`

凸な立体。すべての側面について `dot( normal, x ) <= offset` を満たす点 `x` の集まり。閉じていなくてもよい（2 枚の平行な平面の間など）。

| メンバー | 型 | 意味 |
|---|---|---|
| `sides` | `std::vector<side>` | 側面。`side` は `normal`（外向きの法線。長さは 0 以外で任意）と `offset` |

## 立体を作る関数

```cpp
result<convex_volume> box_volume( const std::array<double, 3>& min, const std::array<double, 3>& max );
result<convex_volume> prism_volume( std::span<const std::array<double, 3>> polygon, double depth );
result<convex_volume> cylinder_volume( const std::array<double, 3>& center, const std::array<double, 3>& axis,
                                       double radius, double depth, std::size_t corners = 32 );
```

| 関数 | 立体 |
|---|---|
| `box_volume` | 座標軸に平行な直方体 |
| `prism_volume` | 平らな凸多角形 `polygon` を、面の両側へ `depth` ずつ伸ばした角柱。頂点の並びの向きは問わない |
| `cylinder_volume` | `center` を中心とし、`axis` の両方向へ `depth` ずつ伸ばした円柱。円は、円周上に `corners` 個の頂点を持つ正多角形で近似する。32 個の場合、面積は円より約 0.6 % 小さい |

エラー：`invalid_input`（値が有限でない、`min` が `max` より小さくない、`radius` または `depth` が正でない、`corners` が 3 未満、多角形が凸でない・平らでない・面積がない）。
