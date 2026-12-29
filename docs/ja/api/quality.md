# 品質と目標

日本語 | [English](../../en/api/quality.md)

- 品質：[`evaluate_tetrahedron`・`evaluate_tetrahedra`](#evaluate_tetrahedronevaluate_tetrahedra)、[`analyze`](#analyze)、[`compare`](#compare)
- サイズ：[`check_size_field`・`evaluate_size`](#check_size_fieldevaluate_size)、[`surface_patch`・`segment_patch`](#surface_patchsegment_patch)、[`analyze_size`](#analyze_size)
- 満たせなかった目標：[`report_unmet`](#report_unmet)

## `evaluate_tetrahedron`・`evaluate_tetrahedra`

`#include <tetramesh/quality.hpp>`

```cpp
tetrahedron_quality evaluate_tetrahedron( const std::array<double, 3>& a, const std::array<double, 3>& b,
                                          const std::array<double, 3>& c, const std::array<double, 3>& d );
std::vector<tetrahedron_quality> evaluate_tetrahedra( const tet_mesh& mesh, unsigned threads = 0 );
```

四面体 1 つ、またはメッシュのすべての四面体の品質を評価する。

### `tetrahedron_quality`

| メンバー（`double`） | 意味 | 正四面体 | 向きが正でないとき |
|---|---|---|---|
| `volume` | 符号付き体積 | | 0 以下 |
| `min_dihedral_deg`、`max_dihedral_deg` | 最小・最大の二面角（度） | 70.5 | 0、180 |
| `radius_edge_ratio` | 外接球の半径 / 最短の辺。つぶれた四面体（sliver）でも小さい値になることがある | 0.612 | 無限大 |
| `radius_ratio` | 3 × 内接球の半径 / 外接球の半径。0 から 1 | 1 | 0 |
| `shortest_edge`、`longest_edge` | 最短・最長の辺 | | |
| `aspect_ratio` | 最長の辺 / (2√6 × 内接球の半径)。1 以上 | 1 | 無限大 |
| `jacobian` | 体積の 6 倍 | | 0 以下 |
| `scaled_jacobian` | 頂点ごとに求めた √2 × det /（3 辺の長さの積）の最小値。−1 から 1 | 1 | 0 以下 |

## `analyze`

```cpp
quality_report analyze( const tet_mesh& mesh, const quality_targets& targets = {}, unsigned threads = 0 );
```

メッシュ全体の品質の統計を求め、目標を満たさない四面体を数える。

### `quality_targets`

| メンバー（`double`） | 既定値 | 意味 |
|---|---|---|
| `max_radius_edge_ratio` | `0` | （外接球の半径 / 最短の辺）の上限。0 で目標なし |
| `min_dihedral_deg` | `0` | 最小の二面角の下限（度）。0 で目標なし |
| `max_dihedral_deg` | `180` | 最大の二面角の上限（度）。180 で目標なし |
| `min_radius_ratio` | `0` | `radius_ratio` の下限。0 で目標なし |
| `sliver_dihedral_deg` | `10` | 最小の二面角がこの値より小さく、（外接球の半径 / 最短の辺）が `sliver_radius_edge_ratio` 以下の四面体を sliver とみなす |
| `sliver_radius_edge_ratio` | `2` | 同上 |

### `quality_report`

| メンバー | 型 | 意味 |
|---|---|---|
| `tetrahedra` | `std::size_t` | 四面体の数 |
| `total_volume` | `double` | 体積の合計 |
| `volume`、`min_dihedral_deg`、`max_dihedral_deg`、`radius_edge_ratio`、`radius_ratio`、`aspect_ratio`、`jacobian`、`scaled_jacobian` | `metric_summary` | 項目ごとの統計 |
| `non_positive_volume` | `std::size_t` | 体積が 0 以下の四面体の数（出力座標を使って厳密に判定） |
| `negative_jacobian` | `std::size_t` | そのうち反転している四面体の数 |
| `degenerate` | `std::size_t` | double の精度では体積が 0 とみなせる四面体の数 |
| `slivers`、`sliver_fraction` | `std::size_t`、`double` | sliver の数と割合 |
| `dihedral_histogram` | `std::array<std::size_t, 18>` | すべての二面角の分布（10 度刻み） |
| `radius_ratio_histogram` | `std::array<std::size_t, 10>` | `radius_ratio` の分布（0.1 刻み） |
| `targets` | `quality_targets` | 評価に使った目標 |
| `radius_edge_violations`、`min_dihedral_violations`、`max_dihedral_violations`、`radius_ratio_violations` | `std::size_t` | 目標ごとの、満たさない四面体の数 |
| `violating_tetrahedra` | `std::size_t` | いずれかの目標を満たさない四面体の数 |
| `violating` | `std::vector<index_t>` | いずれかの目標を満たさない四面体の番号。先頭の 1000 個 |

`metric_summary` のメンバーは `min`、`max`、`mean` と、最小・最大となる四面体の番号 `argmin`、`argmax`。

## `compare`

```cpp
quality_comparison compare( const quality_report& before, const quality_report& after );
```

2 つの報告を比較する。最適化の前後の比較などに使う。

| `quality_comparison` のメンバー | 型 |
|---|---|
| `tetrahedra`、`slivers`、`violating_tetrahedra` | `metric_change` |
| `worst_min_dihedral_deg`、`worst_max_dihedral_deg`、`worst_radius_edge_ratio`、`worst_radius_ratio`、`worst_scaled_jacobian` | `metric_change`（最も悪い四面体の値） |
| `mean_radius_ratio` | `metric_change` |
| `dihedral_histogram_change` | `std::array<std::int64_t, 18>` |
| `radius_ratio_histogram_change` | `std::array<std::int64_t, 10>` |

`metric_change` のメンバーは `before`、`after`、`difference()`（after − before）。

## `check_size_field`・`evaluate_size`

`#include <tetramesh/sizing.hpp>`

```cpp
result<void> check_size_field( const size_field& field );
double evaluate_size( const size_field& field, const std::array<double, 3>& p, std::int32_t region_id );
```

- `check_size_field`：[サイズ場](generate.md#size_field) の値を検査し、不正な場合は `invalid_input` を返す。`function` は呼び出さない。`generate()` も同じ検査を行う。
- `evaluate_size`：点 `p` でのサイズを返す。制限がない場合は無限大。

`evaluate_size` は、`patches` の検索の準備を呼び出しごとに行う。三角形の多い `patches` を使う場合、多数の点での評価には時間がかかる。また、領域の位置はメッシュがないと決まらないので、`evaluate_size` は領域の外側に対する `gradation` を含まない。

## `surface_patch`・`segment_patch`

```cpp
result<size_field::patch> surface_patch( const surface_mesh_view& input, std::int32_t surface_id, double size,
                                         double distance = 0 );
result<size_field::patch> segment_patch( const surface_mesh_view& input, std::span<const index_t> segments,
                                         double size, double distance = 0 );
```

入力の面または線分の近くに適用するサイズを作る。結果は `size_field::patches` に追加する。

| 引数 | 意味 |
|---|---|
| `surface_id` | 面の番号。`input.surface_ids` がこの番号の三角形を対象にする。`surface_ids` が空の場合、すべての三角形の番号は 0 |
| `segments` | 線分の番号（`input.segments` の何番目の線分か）。1 つ以上を指定する |
| `size` | サイズ |
| `distance` | サイズを適用する距離。0 の場合、面または線分に接する四面体だけに適用する |

エラー：`invalid_input`（`surface_id` の三角形がない、`segments` が空、番号が範囲外）。`size` と `distance` の値は `check_size_field()` と `generate()` が検査する。

## `analyze_size`

```cpp
size_report analyze_size( const tet_mesh& mesh, const size_field& field );
```

各四面体の最も長い辺を、次のうち最も小さい値と比較する。

- 重心でのサイズ（領域の外側に対する `gradation` も含む）
- 四面体に一部でも重なる球（`balls`）、直方体（`boxes`）、面や線分の近く（`patches`）のサイズ

| `size_report` のメンバー | 型 | 意味 |
|---|---|---|
| `tetrahedra` | `std::size_t` | 四面体の数 |
| `oversized` | `std::size_t` | サイズを超える四面体の数 |
| `max_ratio`、`mean_ratio` | `double` | （最長の辺 / サイズ）の最大と平均。制限のない四面体は除く |
| `violating` | `std::vector<index_t>` | サイズを超える四面体の番号。先頭の 1000 個 |

## `report_unmet`

`#include <tetramesh/report.hpp>`

```cpp
unmet_report report_unmet( const tet_mesh& mesh, const generate_options& options,
                           const refinement_statistics& refinement );
```

`options` の細分化と最適化の目標を満たさない四面体を、推定される原因とともに返す。`refinement` には、そのメッシュを生成したときの `statistics.refinement` を渡す。

### `unmet_report`

| メンバー | 型 | 意味 |
|---|---|---|
| `all_met` | `bool` | すべての目標を満たした |
| `radius_edge_violations`、`size_violations`、`dihedral_violations` | `std::size_t` | 目標ごとの、満たさない四面体の数 |
| `by_cause` | `std::array<std::size_t, unmet_cause_count>` | 原因ごとの四面体の数。`unmet_cause` の値を添字にする |
| `tetrahedra` | `std::vector<unmet_tetrahedron>` | 目標を満たさない四面体。先頭の 1000 個 |

### `unmet_tetrahedron`

| メンバー | 型 | 意味 |
|---|---|---|
| `tetrahedron` | `index_t` | 四面体の番号 |
| `radius_edge`、`size`、`dihedral` | `bool` | それぞれの目標を満たさない場合に `true` |
| `radius_edge_ratio`、`min_dihedral_deg` | `double` | 四面体の値 |
| `size_ratio` | `double` | 最長の辺 / サイズ。サイズの指定がない場合は 0 |
| `cause` | `unmet_cause` | 原因 |

### `unmet_cause`

生成されたメッシュから推定した原因。複数該当する場合は、表で上にあるものになる。

| 値 | 意味 |
|---|---|
| `budget_exhausted` | 点の上限に達した |
| `acute_input_angle` | 入力の鋭い角や細長い三角形の近くにあり、形を改善するための分割の対象外 |
| `feature_floor` | これ以上分割しない大きさ |
| `boundary_only` | 4 頂点がすべて表面にある |
| `other` | 上のいずれにも該当しない |

対策は [使い方](../usage.md#4-オプションの選び方) を参照。
