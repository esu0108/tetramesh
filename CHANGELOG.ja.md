# 変更履歴

日本語 | [English](CHANGELOG.md)

バージョン番号は `メジャー.マイナー.パッチ` の形式。0.x の間は、マイナーバージョンの更新で公開 API を変更することがある。その場合は、移行方法をここに記載する。

## 0.1.0（2026-12-22）

最初のリリース。

- **生成** `generate()`：閉じた三角形表面から四面体メッシュを生成する。`plc` で、内部境界・空間内部の面・開いた面にも対応する。拘束線分と、シードによる領域の指定に対応する。
- **細分化と最適化**：全体・球・箱・領域・関数によるサイズの指定、radius-edge 比と二面角の目標。満たせなかった目標は `report_unmet()` が原因とともに返す。
- **生成したメッシュの変更**：再細分化 `refine_mesh()`、粗大化 `coarsen_mesh()`、異方性の適応 `adapt_anisotropic()`。
- **検証と評価**：入力の検証 `validate_surface()`、出力の検証 `validate_mesh()`、品質の評価 `analyze()`。
- **入出力**：OBJ / STL / PLY / OFF の読み込み、VTU / Gmsh MSH 4.1 の書き出し、頂点・辺・面の隣接 `build_adjacency()`。
- **並列処理**：CPU のマルチスレッドに対応。結果はスレッド数によらない。
- **取り込み**：CMake の `FetchContent`。Linux（GCC、Clang）と Windows（MSVC）に対応。

既知の制約は [docs/ja/usage.md](docs/ja/usage.md#8-既知の制約)。
