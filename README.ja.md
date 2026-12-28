[English](README.md) | [日本語](README.ja.md)

# tetramesh

三角形の表面メッシュから四面体メッシュを生成する、クロスプラットフォームの C++23 ライブラリ（MIT License）。メッシュ生成アルゴリズムはすべて独自に実装している。

<table>
  <tr>
    <td width="50%" align="center" valign="top">
      <picture>
        <source media="(prefers-color-scheme: dark)" srcset="docs/images/mesh-dark.png">
        <img src="docs/images/mesh-light.png" alt="三角形の表面メッシュと、生成した四面体メッシュの断面">
      </picture>
      <br>
      <sub>入力の三角形表面（灰）と、生成した四面体メッシュ（一部を切り取り、内部をオレンジで表示）</sub>
    </td>
    <td width="50%" align="center" valign="top">
      <picture>
        <source media="(prefers-color-scheme: dark)" srcset="docs/images/imprint-dark.png">
        <img src="docs/images/imprint-light.png" alt="電極の範囲を切り分け、その近くを細かくしたメッシュ">
      </picture>
      <br>
      <sub>円筒の表面から電極の範囲（赤）を切り分け、その近くだけを細かくした例</sub>
    </td>
  </tr>
</table>

主な機能：

- 閉じた三角形表面、または内部境界・空間内部の面・拘束線分を含む形状（PLC）からの四面体メッシュ生成
- サイズ場と品質目標に基づく細分化、最適化、未達の目標とその原因の報告
- 生成したメッシュの再細分化、粗大化、異方性適応
- 読み込み（OBJ / STL / PLY / OFF）、書き出し（VTU / Gmsh MSH 4.1）、頂点・辺・面の隣接関係の計算
- 任意の点を含む四面体と重心座標の検索
- 隙間、穴、重複、向きの不一致、自己交差のある入力表面の修復、重なる立体の合体
- 重なる立体、接する立体、入れ子の立体を、領域ごとに分かれた 1 つの表面にまとめる機能
- 許容するずれの範囲で、入力の曲面から細い三角形を減らす機能
- 円柱や直方体などと重なる範囲の表面を切り分け、境界条件用の番号を付ける機能
- CPU での並列処理（結果はスレッド数に依存しない）
- 進み具合の通知と、処理の中断

> **最新バージョンは 0.11.0。** 0.x の間は公開 API を変更する場合がある。変更履歴は [CHANGELOG.ja.md](CHANGELOG.ja.md)、既知の制約は [docs/ja/usage.md](docs/ja/usage.md#8-既知の制約) を参照。

## 使い方

CMake の `FetchContent` で取り込む。CMake 3.25 以上と `std::expected` のある C++23 コンパイラが必要。ほかのライブラリには依存しない。

```cmake
include(FetchContent)
FetchContent_Declare(tetramesh
    GIT_REPOSITORY https://github.com/esu0108/tetramesh.git
    GIT_TAG        v0.11.0)
FetchContent_MakeAvailable(tetramesh)

target_link_libraries(my_app PRIVATE tetramesh::tetramesh)
```

立方体のメッシュを生成する例：

```cpp
#include <tetramesh/generate.hpp>
#include <tetramesh/io.hpp>

#include <iostream>
#include <vector>

int main()
{
    // 三角形の向きは統一する（この例では外から見て反時計回り）
    const std::vector<double> coordinates{ 0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0, 0, 0, 1, 1, 0, 1, 1, 1, 1, 0, 1, 1 };
    const std::vector<tetramesh::index_t> triangles{ 0, 2, 1, 0, 3, 2, 4, 5, 6, 4, 6, 7, 0, 1, 5, 0, 5, 4,
                                                     1, 2, 6, 1, 6, 5, 2, 3, 7, 2, 7, 6, 3, 0, 4, 3, 4, 7 };

    tetramesh::generate_options options;
    options.refinement.enabled = true;
    options.refinement.size.global_size = 0.2; // 辺の長さの上限
    options.optimization.enabled = true;

    const auto result = tetramesh::generate( { coordinates, triangles }, options );
    if ( !result )
    {
        std::cerr << result.error().message << '\n';
        return 1;
    }
    // result->mesh.coordinates：頂点の x y z、result->mesh.tetrahedra：四面体ごとに 4 つの頂点番号
    return tetramesh::io::write_vtu( result->mesh, "cube.vtu" ) ? 0 : 1;
}
```

オプションの選び方、CMake での取り込みの詳細、既知の制約は [docs/ja/usage.md](docs/ja/usage.md) を参照。[examples/](examples) には次のサンプルプログラムがある。

| 例 | 内容 |
|---|---|
| `cube.cpp` | 立方体のメッシュ生成（上の例と同じ） |
| `mesh_file.cpp` | ファイルの読み込み、入力の検証、品質の報告、Gmsh / ParaView 用ファイルの書き出し |
| `regions.cpp` | 面を共有する 2 つの領域、領域ごとのサイズ、境界条件の設定に使う面の番号 |
| `combine.cpp` | 重なる立体を、優先順位を付けて 1 つのメッシュにする。くり抜きも含む |
| `imprint.cpp` | 円筒の水槽の壁に円形の電極の範囲を付け、その近くを細かくする |
| `repair.cpp` | 隙間、穴、交差のある表面（`broken.off`）の修復、直した箇所の数と残った問題の確認、メッシュ生成 |
| `adapt.cpp` | 誤差推定に基づく再細分化の反復、要素データの引き継ぎ |

## tetramesh 自体のビルド（開発者向け）

CMake 3.25 以上（Visual Studio 2026 を使用する場合は CMake 4.2 以上、または Visual Studio 2026 に付属の CMake）と、`std::expected` のある C++23 コンパイラ（GCC 12 以上、Clang 19 以上、MSVC 2022 17.3 以上、MSVC 2026）が必要。テスト、ベンチマーク、サンプルプログラムは、このリポジトリを直接ビルドする場合だけビルドされる。GoogleTest は、システムにインストールされていればそれを使用し、なければ自動でダウンロードする。

```sh
# Linux
cmake --preset linux-debug
cmake --build --preset linux-debug
ctest --preset linux-debug

# Windows：x64 の MSVC 環境で実行する。既定の Developer PowerShell は x86 用なので、通常の PowerShell で
# 次の 3 行を実行して x64 環境に切り替える（インストール済みの最新の Visual Studio を使用する）
$vs = & "${env:ProgramFiles(x86)}\Microsoft Visual Studio\Installer\vswhere.exe" -latest -property installationPath
Import-Module "$vs\Common7\Tools\Microsoft.VisualStudio.DevShell.dll"
Enter-VsDevShell -VsInstallPath $vs -SkipAutomaticLocation -DevCmdArguments "-arch=x64 -host_arch=x64"
cmake --preset windows-msvc
cmake --build --preset windows-msvc-debug
ctest --preset windows-msvc-debug
```

Windows のプリセットは、ジェネレーターに Ninja Multi-Config、コンパイラに実行環境の MSVC（cl）を使用する。使用される Visual Studio は、起動した Developer PowerShell、またはこのフォルダーを CMake プロジェクトとして開いた Visual Studio によって決まる。Ninja は Visual Studio 2022 と 2026 に付属している。実行ファイルは各フォルダーの `Debug` または `Release` に出力される（例：`build/windows-msvc/bench/Release/`）。ジェネレーターを変更する場合は、`build/windows-msvc` を削除してから再度構成する。

ベンチマーク：`build/<preset>/bench/tetramesh_bench_predicates [呼び出し回数]`、`tetramesh_bench_validation [最大リング数]`、`tetramesh_bench_delaunay [最大点数]`、`tetramesh_bench_boundary_stress 種類 最初のシード 最後のシード`（境界回復のストレス試験）

## 文書

- [使い方](docs/ja/usage.md)：入力の条件、オプションの選び方、領域、メッシュの変更、既知の制約
- [API リファレンス](docs/ja/api/README.md)：公開 API のすべての型と関数
- [数値計算](docs/ja/numerics.md)：幾何判定の前提と、誤差の上限の導出

## ビルド設定の注意

幾何判定が正しく動作するには、浮動小数点演算が IEEE 754 に厳密に従う必要がある。必要なフラグは CMake が自動で設定する。CMake を使わずにビルドする場合は、`-ffast-math`、`/fp:fast`、FMA への縮約を無効にする必要がある。理由は [docs/ja/numerics.md](docs/ja/numerics.md) の §5 を参照。

## ライセンス

MIT License（[LICENSE](LICENSE)）。テストには GoogleTest（BSD-3-Clause）を使用する。
