# 入出力

日本語 | [English](../../en/api/io.md)

`#include <tetramesh/io.hpp>`、名前空間 `tetramesh::io`

## 読み込み

```cpp
result<surface_mesh> read_surface( const std::filesystem::path& path );

result<surface_mesh> read_obj( std::istream& in );
result<surface_mesh> read_stl( std::istream& in );
result<surface_mesh> read_ply( std::istream& in );
result<surface_mesh> read_off( std::istream& in );
```

`read_surface` は、拡張子（大文字小文字は問わない）で形式を選ぶ。ストリームからバイナリの STL・PLY を読む場合は、`std::ios::binary` で開く。

表面が閉じているか、自己交差がないかなどは検査しない。検査は `generate()` または [`validate_surface()`](surface.md#validate_surface) で行う。

エラー：`invalid_input`（ファイルを開けない、拡張子に対応していない、形式に誤りがある）、`out_of_memory`。形式に誤りがある場合は、メッセージに行番号またはバイト位置が入る。

| 形式 | 対応する内容 | `surface_ids` |
|---|---|---|
| OBJ | `v`、`f`、`l`（線分として `segments` に入る）。負の番号にも対応。法線・テクスチャ・材質は無視する | `g` または `o` がある場合、出現順に 0 から |
| STL | ASCII とバイナリ。座標の等しい頂点を統合する | ASCII で `solid` が 2 つ以上ある場合、出現順に 0 から |
| PLY | ASCII とバイナリ（両方のバイト順）。`vertex` の `x` `y` `z` と、`face` の `vertex_indices`（`vertex_index`）。その他は無視する | なし |
| OFF | 頂点と面。色は無視する | なし |

4 角以上の面は、最初の頂点を中心とする扇形の三角形に分割する。凹んだ面は正しく分割できないことがある。読み込み時に行った変換の数は [`surface_mesh::info`](surface.md#surface_read_info) に入る。

## 書き出し

```cpp
result<void> write_vtu( const tet_mesh& mesh, const std::filesystem::path& path );
result<void> write_msh( const tet_mesh& mesh, const std::filesystem::path& path );

void write_vtu( const tet_mesh& mesh, std::ostream& out );
void write_msh( const tet_mesh& mesh, std::ostream& out );
```

パスを指定する関数は、書き出しに失敗すると `invalid_input` を返す。ストリームに書き出す関数では、ストリームの状態で成否を確認する。座標は、double の値を正確に復元できる桁数で書き出す。

| 形式 | 内容 |
|---|---|
| VTU（VTK XML、ASCII） | 四面体。セルのデータ `region`（領域の番号）と、点のデータ `steiner`（追加した点は 1）。ParaView などでの可視化用 |
| MSH（Gmsh 4.1、ASCII） | 四面体、境界三角形、線分に沿った辺。有限要素法のソルバーなどでの利用向け |

MSH の物理グループの名前は、領域が `region <番号>`、境界が `surface <番号>`、線分が `segments`。節点の番号は、頂点の番号 + 1。両側から現れる境界三角形は、1 回だけ書き出す。
