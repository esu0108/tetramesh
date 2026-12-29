# メッシュの変更

日本語 | [English](../../en/api/adapt.md)

- [共通の約束](#共通の約束)、[`adapt_result`](#adapt_result)
- [`refine_mesh`](#refine_mesh)、[`coarsen_mesh`](#coarsen_mesh)、[`adapt_anisotropic`](#adapt_anisotropic)
- [計量](#計量)：[`metric_tensor`・`metric_field`](#metric_tensormetric_field)、[計量を作る・調べる](#計量を作る調べる)、[`analyze_metric`](#analyze_metric)

## 共通の約束

`#include <tetramesh/adapt.hpp>`

- `mesh` には、`generate()` またはこのページの関数で作ったメッシュを渡す。`input` には、そのメッシュの生成に使った入力を渡す。
- 境界、領域、入力の頂点は保たれる。返されるメッシュは検証済み。
- `threads` はスレッド数で、0 ですべて使う。結果には影響しない。
- `on_progress` は進み具合を受け取る関数で、`false` を返すと中断する。[`progress`](basics.md#progress) を参照。
- `repair_rounding` は [`generate_options`](generate.md#generate_options) と同じで、既定は `true`。

| エラー | 条件 |
|---|---|
| `invalid_input` | オプションの値が範囲外。要素ごとの配列の大きさが四面体の数と異なる。`mesh` が `input` と対応していない |
| `unsupported_geometry` | 要素の数が `index_t` の範囲を超える |
| `out_of_memory` | メモリ不足 |
| `cancelled` | `on_progress` が `false` を返した |
| `internal_error` | tetramesh の不具合 |

## `adapt_result`

3 つの関数の結果。`refine_mesh_result`、`coarsen_mesh_result`、`adapt_anisotropic_result` は、統計の型だけが異なる。

| メンバー | 型 | 意味 |
|---|---|---|
| `mesh` | [`tet_mesh`](mesh.md#tet_mesh) | 新しいメッシュ |
| `parent_tetrahedra` | `std::vector<index_t>` | 新しい四面体ごとの、その重心を含む元の四面体の番号 |
| `statistics` | 下の表 | 統計 |

| 統計の型 | `steiner_points`、`tetrahedra`、`regions` のほかのメンバー |
|---|---|
| `refine_mesh_statistics` | `refinement`、`optimization`、`rounding` |
| `coarsen_mesh_statistics` | `coarsening`、`optimization`、`rounding` |
| `adapt_anisotropic_statistics` | `anisotropy`、`coarsening`、`optimization`、`rounding` |

各メンバーの詳細は [生成の統計](generate.md#generate_statistics) を参照。

## `refine_mesh`

```cpp
result<refine_mesh_result> refine_mesh( const tet_mesh& mesh, const surface_mesh_view& input,
                                        const adapt_options& options );
```

目標を満たさない四面体の周辺だけを細かくする。元の点は残る。最適化を行わない場合、細分化の対象にならなかった四面体は変化しない。

### `adapt_options`

| メンバー | 型 | 既定値 | 意味 |
|---|---|---|---|
| `refinement` | [`refinement_options`](generate.md#refinement_options) | | サイズと形の目標 |
| `element_sizes` | `std::span<const double>` | 空 | 元の四面体ごとの目標サイズ。`refinement.size` も指定した場合は、小さい方を使う。0 以下、無限大、NaN の要素では制限しない |
| `optimization` | `std::optional<`[`optimization_options`](generate.md#optimization_options)`>` | 空 | 最適化。空の場合は行わない。行うと、細分化の対象にならなかった部分も変化する |
| `repair_rounding`、`threads`、`on_progress` | `bool`、`unsigned`、`progress_callback` | `true`、`0`、なし | [共通の約束](#共通の約束) を参照 |

## `coarsen_mesh`

```cpp
result<coarsen_mesh_result> coarsen_mesh( const tet_mesh& mesh, const surface_mesh_view& input,
                                          const coarsen_options& options );
```

短い辺を縮約して点を減らす。削除するのは追加した点だけで、入力の頂点は残る。

### `coarsen_options`

| メンバー | 型 | 既定値 | 意味 |
|---|---|---|---|
| `size` | [`size_field`](generate.md#size_field) | なし | 目標サイズ h。`element_sizes` も指定しない場合は何も変わらない |
| `element_sizes` | `std::span<const double>` | 空 | `adapt_options` と同じ |
| `min_edge_ratio` | `double` | `0.5` | `min_edge_ratio` × h より短い辺を縮約する。ただし、h より長い辺ができる場合は縮約しない。0 より大きく 1 より小さい値 |
| `max_radius_edge_ratio` | `double` | `2.0` | 縮約後の四面体の（外接球の半径 / 最短の辺）の上限。0 で制限なし |
| `min_dihedral_deg` | `double` | `5.0` | 縮約後の四面体の、最小の二面角の下限（度） |
| `max_passes` | `std::size_t` | `8` | 繰り返しの上限。1 回ごとに最適化を行う |
| `optimization` | `std::optional<`[`optimization_options`](generate.md#optimization_options)`>` | `optimization_options{}` | 最適化。空の場合は行わない |
| `repair_rounding`、`threads`、`on_progress` | `bool`、`unsigned`、`progress_callback` | `true`、`0`、なし | [共通の約束](#共通の約束) を参照 |

`max_radius_edge_ratio` と `min_dihedral_deg` は、縮約前の四面体がすでに満たしていない場合には、縮約後も満たさないことがある。

## `adapt_anisotropic`

```cpp
result<adapt_anisotropic_result> adapt_anisotropic( const tet_mesh& mesh, const surface_mesh_view& input,
                                                    const anisotropic_options& options );
```

辺の分割と縮約、つなぎ替え、点の移動によって、方向ごとに異なる目標の長さに合わせる。目標は [計量](#計量) で指定する。

### `anisotropic_options`

| メンバー | 型 | 既定値 | 意味 |
|---|---|---|---|
| `metric` | `metric_field` | なし | 計量の関数。`metric.function` と `element_metrics` のどちらか一方だけを指定する |
| `element_metrics` | `std::span<const metric_tensor>` | 空 | 元の四面体ごとの計量 |
| `max_length` | `double` | √2 | 計量で測った長さがこの値を超える辺を分割する |
| `min_length` | `double` | 1/√2 | 計量で測った長さがこの値を下回る辺を縮約する |
| `max_radius_edge_ratio` | `double` | `2.0` | `coarsen_options` と同じ。ただし計量で測る |
| `min_dihedral_deg` | `double` | `5.0` | `coarsen_options` と同じ。ただし計量で測る |
| `max_passes` | `std::size_t` | `10` | 繰り返しの上限。変化が少なくなった時点で終了する |
| `max_points` | `std::size_t` | `0` | 頂点の数の上限。0 の場合、計量から自動で決める。上限に達すると `statistics.anisotropy.point_limit` が `true` になる |
| `optimization` | `std::optional<`[`optimization_options`](generate.md#optimization_options)`>` | `optimization_options{}` | 最適化。空の場合は行わない。品質は計量で測る。`insertion` は無視する |
| `repair_rounding`、`threads`、`on_progress` | `bool`、`unsigned`、`progress_callback` | `true`、`0`、なし | [共通の約束](#共通の約束) を参照 |

## 計量

`#include <tetramesh/metric.hpp>`

計量は、方向ごとの目標の長さを表す 3 × 3 の対称正定値行列 M。ベクトル w の長さを √(wᵀ M w) と定義し、すべての辺の長さが 1 に近いメッシュを目標とする。通常は `metric_from_directions()` で作る。

### `metric_tensor`・`metric_field`

```cpp
using metric_tensor = std::array<double, 6>; // xx, yy, zz, xy, yz, xz
```

`metric_field` のメンバーは `function`（`std::function<metric_tensor( const std::array<double, 3>& )>`）で、点の座標から計量を返す。戻り値は常に `is_metric()` を満たす必要がある。複数のスレッドから同時に呼ばれる。

### 計量を作る・調べる

```cpp
result<metric_tensor> metric_from_directions( const std::array<std::array<double, 3>, 3>& directions,
                                              const std::array<double, 3>& sizes );
metric_tensor isotropic_metric( double h ) noexcept;
bool is_metric( const metric_tensor& m ) noexcept;
double metric_length( const metric_tensor& m, const std::array<double, 3>& a, const std::array<double, 3>& b ) noexcept;
```

| 関数 | 意味 |
|---|---|
| `metric_from_directions` | `directions[ k ]` の方向の辺の長さを `sizes[ k ]` とする計量を返す。方向ベクトルの長さは任意。直交していない場合は、先に指定した方向を基準に直交化する。エラー：`invalid_input`（サイズが有限の正の値でない、方向が一次独立でない、サイズの差が大きすぎる） |
| `isotropic_metric` | すべての方向の辺の長さを `h` とする計量を返す |
| `is_metric` | 有限かつ正定値なら `true` |
| `metric_length` | `a` から `b` までの長さを計量で測る |

### `analyze_metric`

```cpp
metric_report analyze_metric( const tet_mesh& mesh, const metric_field& field,
                              double min_length = 0.70710678118654752, double max_length = 1.4142135623730951 );
```

メッシュが計量にどれだけ適合しているかを評価する。辺は中点での計量、四面体は重心での計量で測る。

| `metric_report` のメンバー | 型 | 意味 |
|---|---|---|
| `edges` | `std::size_t` | 評価した辺の数 |
| `short_edges`、`long_edges` | `std::size_t` | `min_length` より短い辺と、`max_length` より長い辺の数 |
| `min_length`、`max_length`、`mean_length` | `double` | 辺の長さの最小・最大・平均 |
| `efficiency` | `double` | 適合度。理想的なメッシュで 1、目標から外れるほど小さくなる |
| `tetrahedra` | `std::size_t` | 評価した四面体の数 |
| `min_dihedral_deg` | `double` | 最小の二面角（度） |
| `max_radius_edge_ratio`、`mean_radius_edge_ratio` | `double` | （外接球の半径 / 最短の辺）の最大と平均 |
| `below_10_deg` | `std::size_t` | 最小の二面角が 10 度未満の四面体の数 |
| `invalid_metrics` | `std::size_t` | 計量が不正なため評価しなかった辺と四面体の数 |
