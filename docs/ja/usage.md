# 使い方

日本語 | [English](../en/usage.md)

1. [取り込み](#1-取り込み)
2. [基本の流れ](#2-基本の流れ)
3. [入力の条件](#3-入力の条件)
4. [オプションの選び方](#4-オプションの選び方)
5. [領域・内部の面・線分](#5-領域内部の面線分)
6. [生成したメッシュを変える](#6-生成したメッシュを変える)
7. [スレッドと再現性](#7-スレッドと再現性)
8. [既知の制約](#8-既知の制約)

## 1. 取り込み

CMake 3.25 以上と `std::expected` のある C++23 コンパイラ（GCC 12 以上、Clang 19 以上、MSVC 2022 17.3 以上）が必要。tetramesh をリンクするターゲットも C++23 でコンパイルされる。

```cmake
include(FetchContent)
FetchContent_Declare(tetramesh
    GIT_REPOSITORY https://github.com/esu0108/tetramesh.git
    GIT_TAG        v0.12.1)
FetchContent_MakeAvailable(tetramesh)
target_link_libraries(my_app PRIVATE tetramesh::tetramesh)
```

- **手元のソースを使う場合**：`FetchContent_Declare(tetramesh SOURCE_DIR C:/path/to/tetramesh)` と書くか、構成のときに `-DFETCHCONTENT_SOURCE_DIR_TETRAMESH=C:/path/to/tetramesh` を付ける。
- **作られるもの**：静的ライブラリ `tetramesh` だけ。`BUILD_SHARED_LIBS` が ON でも静的のままで、共有ライブラリ（DLL）に組み込むこともできる。
- **コンパイラの設定**：プロジェクト側で `-ffast-math` や `/fp:fast` を使っていても、tetramesh のソースには正しいフラグが設定される。`<windows.h>` の `min` / `max` マクロがあってもヘッダを使用できる。

## 2. 基本の流れ

```cpp
#include <tetramesh/generate.hpp>
#include <tetramesh/io.hpp>
#include <tetramesh/report.hpp>

#include <iostream>

int main()
{
    // 1. 入力を用意する。配列を使う場合は surface_mesh_view に渡す。
    const auto surface = tetramesh::io::read_surface( "part.stl" );
    if ( !surface )
    {
        std::cerr << surface.error().message << '\n';
        return 1;
    }

    // 2. 生成する。
    tetramesh::generate_options options;
    options.refinement.emplace().size.global_size = 0.1;
    options.optimization.emplace();
    const auto result = tetramesh::generate( surface->view(), options );

    // 3. エラーを確認する。
    if ( !result )
    {
        std::cerr << result.error().message << '\n';
        return 1;
    }

    // 4. 満たせなかった目標を確認する（エラーにはならない）。
    const auto unmet = tetramesh::report_unmet( result->mesh, options, result->statistics.refinement );
    std::cout << result->statistics.tetrahedra << " tetrahedra, " << unmet.size_violations << " too large\n";

    // 5. メッシュを書き出す。
    return tetramesh::io::write_msh( result->mesh, "part.msh" ) ? 0 : 1;
}
```

座標と四面体は、どちらも 1 次元の配列に入っている。四面体 `t` の `i` 番目の頂点の座標は、次のように取得する。

```cpp
const tetramesh::index_t v = mesh.tetrahedra[ 4 * t + i ];
const double x = mesh.coordinates[ 3 * v ], y = mesh.coordinates[ 3 * v + 1 ], z = mesh.coordinates[ 3 * v + 2 ];
```

各配列の詳細は [api/mesh.md](api/mesh.md) を参照。

任意の点でメッシュ上の値を求めるには、点を含む四面体と重心座標を [`build_point_locator()`](api/mesh.md#build_point_locator) で検索する。

## 3. 入力の条件

既定では、次の条件を満たす三角形表面を受け付ける。満たさない入力は修復せず、`invalid_input` を返す。問題の一覧は `validate_surface()` で得られる。多くの問題は [`repair_surface()`](api/repair.md) で直せる。

- 閉じている（すべての辺を、ちょうど 2 枚の三角形が共有している）
- 隣り合う三角形の向きがそろっている（全体が外向きか内向きかは問わない）
- 頂点を三角形の間で共有している（同じ座標の頂点が 2 つない）
- 面積が 0 の三角形、重複した三角形がない
- 三角形どうしが、共有する頂点と辺以外で交差しない（接触も不可）
- 座標の絶対値が 0 か、2⁻¹⁰⁰（約 8 × 10⁻³¹）以上 2¹⁴⁰（約 1.4 × 10⁴²）以下

座標の範囲を外れた場合は `numerical_failure` を返す。閉じていない面や、3 枚以上の三角形が共有する辺は、`plc = true` で受け付ける（[§5](#5-領域内部の面線分)）。

STL は三角形ごとに頂点を持つ形式なので、読み込み時に座標の等しい頂点を統合する。座標がわずかに異なる頂点は統合しない。統合するには、`repair_surface()` に `tolerance` を指定する。

複数の閉じた面がある場合は、入れ子の関係からメッシュにする部分を決める。

| 配置 | メッシュになる部分（シードなし） |
|---|---|
| 1 つの閉じた面 | 内側 |
| 離れた複数の面 | それぞれの内側 |
| 面の中に面 | 外の面と内の面の間（内側は空洞） |
| 3 重以上の入れ子 | `unsupported_geometry`。シードで指定する |

## 4. オプションの選び方

| 目的 | 設定 |
|---|---|
| 四面体にするだけ | 既定。細分化と最適化は行わない（表面の頂点と、面の復元に必要な点だけを使う） |
| 要素の大きさを決める | `refinement.emplace()`、`refinement->size.global_size`（辺の長さの上限） |
| 一部だけ細かくする | `refinement->size` の `balls`・`boxes`・`regions`・`patches`・`function` |
| 有限要素法に使える形にする | `refinement.emplace()` と `optimization.emplace()` の両方 |
| 平らな面の中にある入力の辺も残す | `merge_coplanar_facets = false` |
| 曲面の細い三角形によるつぶれた四面体を減らす | 生成の前に [`improve_surface()`](api/surface_improvement.md) で表面を改善する |
| 境界条件を付ける面を区別する | 入力の `surface_ids`、出力の `boundary_triangle_surface_ids`。三角形の分割と合わない範囲には [`imprint()`](api/imprint.md) で番号を付ける |
| 点の数を抑える | `refinement->max_points` |

`refinement` と `optimization` は `std::optional` で、値があるときだけ、その処理を行う。`emplace()` で既定値が入り、その参照が返る。値が空のまま `->` で設定を変えてはいけない。

- **細分化**は、大きすぎる四面体と、外接球の半径に対して辺が短すぎる四面体を、点を挿入して分割する。つぶれた四面体（sliver）は残ることがある。
- **最適化**は、二面角の小さい四面体を、つなぎ替えと点の移動によって改善する。必要な場所には点も加える。sliver はこの処理で減る。二面角が 10° 未満の四面体をなくすためなら、周りの四面体の（外接球の半径 / 最短の辺）が、`max_radius_edge_ratio` の 2 倍まで（元からそれより大きければ、その値まで）大きくなることを許す。
- **`merge_coplanar_facets`**（既定で有効）は、同じ平面上で隣り合う三角形を分割し直す。CAD の表面などにある細長い三角形の影響を防ぐ。形は変わらないが、平らな面の内部にある元の辺は残らない。一部の辺だけを残すには、両側の面の番号を変えるか、`segments` で指定する。傾いた面は、座標の丸めで平面からわずかにずれるので、`coplanar_tolerance` 以内のずれを同じ平面とみなす。既定値は、バイナリ STL のように座標が float に丸められている場合も含む大きさで、形状の大きさの 1000 万分の 3 にあたる。

  float の丸めは、原点から遠いほど大きい。形状の大きさの 3 倍以上離れていると、既定値では足りず、つぶれた四面体が残ることや、やり直し（`statistics.exact_fallback`）になることがある。float に丸める前に、形状を原点の近くへ移すのが最もよい。丸めた後なら、`coplanar_tolerance` を「6e-7 ×（座標の絶対値の最大）÷（外接直方体の最も長い辺）」にする（上限は 0.001）。その分、大きな段差まで平らとみなす。double のままの座標では、どちらも要らない。

サイズの指定が重なる場合は、最も小さい値を使う。

```cpp
tetramesh::generate_options options;
auto& refinement = options.refinement.emplace();
refinement.size.global_size = 0.2;
refinement.size.balls = { { { 0, 0, 0 }, 0.3, 0.05 } }; // 中心、半径、サイズ
refinement.size.function = []( const std::array<double, 3>& p, std::int32_t )
{
    return 0.05 + 0.1 * p[ 2 ];
};
```

入力の面や線分の近くを細かくする場合は、`patches` を使う。`surface_ids` で区別した面は `surface_patch()`、拘束線分は `segment_patch()` で指定する。

```cpp
const auto electrode = tetramesh::surface_patch( surface, 1, 0.02 );      // 面 1 に接する四面体
const auto near_wall = tetramesh::surface_patch( surface, 2, 0.05, 0.1 ); // 面 2 から 0.1 以内
if ( !electrode || !near_wall ) return 1;
refinement.size.patches = { *electrode, *near_wall };
```

細かい部分の外側で要素を徐々に大きくする場合は、`gradation` を指定する。値を小さくするほど変化が緩やかになり、四面体は増える。0.2〜0.5 程度が目安になる。サイズ関数には適用しないので、関数の値が急に変わらないようにする。

```cpp
refinement.size.gradation = 0.3;
```

関数は複数のスレッドから同時に呼ばれる。関数が投げた例外は、呼び出し元に伝わる。

目標を満たせなくても、生成は失敗にならない。満たせなかった四面体とその原因は `report_unmet()` で取得できる。

| 原因 `unmet_cause` | 意味と対策 |
|---|---|
| `budget_exhausted` | 点の上限に達した。`max_points` を増やすか、サイズを大きくする |
| `acute_input_angle` | 入力の鋭い角、小さい角度で接する 2 つの面、細長い三角形のいずれかの近くにある。入力の表面を変えない限り残る |
| `feature_floor` | 入力の局所的な細かさに対する下限に達したため、分割しなかった。`feature_size_factor` を小さくするとさらに分割できるが、点は増える |
| `boundary_only` | 4 頂点がすべて表面にある。サイズを小さくするか、最適化を有効にする |
| `other` | 上のいずれにも該当しない |

## 5. 領域・内部の面・線分

**材料を分ける**：領域の内部の点（シード）と番号を渡す。シードのある空間だけがメッシュになり、各四面体の領域の番号は `tetrahedron_regions` に入る。シードを指定しない場合、番号はすべて 0 になる。

```cpp
const std::vector<tetramesh::region_seed> seeds{ { { 0.5, 0.5, 0.5 }, 1 }, { { 1.5, 0.5, 0.5 }, 2 } };
tetramesh::generate_options options;
options.plc = true;
options.region_seeds = seeds; // generate() が終わるまで保持する
```

**面を共有する**：隣り合う 2 つの領域が面を共有するときは、その面を 1 回だけ渡し、`plc = true` にする。空間内部の開いた面（薄い板、ひびなど）も `plc` で指定できる。領域の境界面と空間内部の面は、出力の `boundary_triangles` に両側から 1 回ずつ現れる。空間内部の面をはさむ四面体どうしの隣接は維持され、メッシュはその面で切り離されない。

**内部の線を残す**：`surface_mesh_view::segments` に頂点の組を渡すと、メッシュの辺として残る。線分は、三角形やほかの線分と、頂点以外で接してはならない。`plc` が `false` でも使える。

シードを指定しない場合は、すべての三角形と線分が、メッシュになる空間に接している必要がある。

**立体をまとめる**：重なる立体や、別々に作った部品は、[`combine_bodies()`](api/combine.md) で 1 つの表面にまとめる。重なる部分は、後に書いた立体の領域になる。シードも自動で求まる。

```cpp
const std::vector<tetramesh::body> bodies{ { outer.view(), 1 }, { inner.view(), 2 } };
const auto combined = tetramesh::combine_bodies( bodies );
if ( !combined || !combined->remaining.is_valid() ) return 1;
options.plc = true;
options.region_seeds = combined->region_seeds;
const auto result = tetramesh::generate( combined->surface.view(), options );
```

完全な例は [examples/regions.cpp](../../examples/regions.cpp) と [examples/combine.cpp](../../examples/combine.cpp) を参照。

## 6. 生成したメッシュを変える

| 関数 | 機能 |
|---|---|
| `refine_mesh()` | 目標を満たさない部分だけを細かくする |
| `coarsen_mesh()` | 短い辺を縮約して粗くする |
| `adapt_anisotropic()` | 方向ごとに異なるサイズに合わせる |

いずれも、`generate()` またはこれらの関数で作ったメッシュと、その生成に使った入力を渡す。境界、領域、入力の頂点は保たれる。

要素ごとの値は、`parent_tetrahedra`（新しい四面体の重心を含む、元の四面体）を使って引き継ぐ。

```cpp
tetramesh::adapt_options adapt;
adapt.element_sizes = sizes; // 元の四面体ごとの目標サイズ
const auto refined = tetramesh::refine_mesh( mesh, surface, adapt );
if ( refined )
    for ( const tetramesh::index_t parent : refined->parent_tetrahedra ) new_values.push_back( values[ parent ] );
```

異方性の適応では、方向と、その方向の辺の長さから計量を作る。次の例では、`z = 0` の近くの四面体を z 方向に薄くする。

```cpp
tetramesh::anisotropic_options options;
options.metric.function = []( const std::array<double, 3>& p )
{
    const double thin = 0.02 + 0.3 * p[ 2 ];
    return *tetramesh::metric_from_directions( { { { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 } } }, { 0.2, 0.2, thin } );
};
const auto adapted = tetramesh::adapt_anisotropic( mesh, surface, options );
```

## 7. スレッドと再現性

- `threads` は使用するスレッド数で、0 ならすべて使う。**出力はスレッド数によらない**。
- `regions`（並列に処理する区域の数）を変えると、品質は同程度の別のメッシュになる。0 なら自動で決め、1 なら逐次処理になる。
- `generate()` などの関数は、複数のスレッドから同時に呼び出せる。

### 進み具合の表示と中断

`generate()`、`refine_mesh()`、`coarsen_mesh()`、`adapt_anisotropic()` は、オプションの `on_progress` に渡した関数を呼び、処理中の段階と、全体のうち終わった割合（0〜1）を知らせる。関数が `false` を返すと処理を中断し、`error_code::cancelled` を返す。

```cpp
std::atomic<bool> stop = false; // 中断ボタンなどで true にする
options.on_progress = [ & ]( const tetramesh::progress& p )
{
    std::cout << tetramesh::to_string( p.stage ) << ' ' << static_cast<int>( 100 * p.fraction ) << "%\n";
    return !stop;
};
const auto result = tetramesh::generate( surface, options );
if ( !result && result.error().code == tetramesh::error_code::cancelled ) return 0;
```

- 関数は、`generate()` などを呼び出したスレッドから、多くても 1 秒に約 20 回呼ばれる。画面を固まらせないためには、別のスレッドで `generate()` を実行する。
- 割合は推定値で、減ることはない。進む速さは一定ではなく、細長い三角形の多い形状では大きくずれることがある。
- 中断までの時間は、多くの場合 0.1 秒程度。大きなメッシュでは、入力や出力の検証が終わるまで数秒かかることがある。

## 8. 既知の制約

- **自己交差のある入力**は、そのままでは扱わない。先に `repair_surface()` で直す。すべてを直せる保証はないので、残った問題を `remaining` で確認する。頂点の位置の乱れが大きく、多数の三角形が交差する表面では、修復に時間がかかる。
- **小さな入力角**：鋭い角、小さい角度で接する 2 つの面、細長い三角形の近くでは、形の目標を満たさない四面体が残る。薄い層や、ほぼ直角の辺が密集した形状では、点の上限に達することがある。`max_radius_edge_ratio` を 2 より少し大きく（2.05 など）すると収まることがある。
- **傾いた平らな面のまとめ**：まれに、わずかなずれを許すと正しいメッシュを作れず、厳密に平らな面だけをまとめて作り直す。この場合、`statistics.exact_fallback` が `true` になり、つぶれた四面体が多く残ることがある。原点から離れた、float に丸めた座標で起きやすい（対処は「[オプションの選び方](#4-オプションの選び方)」の `merge_coplanar_facets`）。
- **ごく小さい段差**：全体の大きさに比べてごく小さい段差が長く続く形状では、四面体が増え、つぶれた四面体も残る。
- **曲面の細い三角形**：入力の表面は正確に守るので、細い三角形に接する四面体はつぶれることが多い。形がわずかに変わってもよければ、[`improve_surface()`](api/surface_improvement.md) で減らせる。
- **表面の頂点だけでできた四面体**は、最適化してもつぶれたまま残ることがある。
- **丸め**：追加した表面の点の座標は double に丸めたもの。丸めで反転した四面体は修復するが、すべて修復できる保証はない。残った数は `statistics.rounding.inverted_after` に入る。
- **面の復元の失敗**：入力の面を復元できず、`boundary_recovery_failure` を返す可能性がある（テストに使った入力では発生していない）。
- **粗大化と異方性の適応は遅い**。どちらも入力の頂点を削除しないため、入力の表面が細かい部分は粗くならない。
- **規模**：メッシュ全体をメモリに保持する。1,600 万四面体で約 4 GB が目安。頂点・四面体の番号は 32 ビット。
- **進み具合の通知と中断**に対応しているのは、`generate()` とメッシュを変える 3 つの関数だけ。
