# 結果・エラー・基本の型

日本語 | [English](../../en/api/basics.md)

- [`result<T>`](#resultt)、[`bad_result_access`](#bad_result_access)
- [`error`](#error)、[`error_code`](#error_code)、[`failure_stage`](#failure_stage)
- [`index_t`](#index_t)、[バージョン](#バージョン)

## `result<T>`

`#include <tetramesh/result.hpp>`

値またはエラーを保持する。C++23 の `std::expected<T, error>` に相当する。

```cpp
const auto result = tetramesh::generate( surface );
if ( !result )
{
    std::cerr << result.error().message << '\n';
    return 1;
}
use( result->mesh );
```

| メンバー | 意味 |
|---|---|
| `has_value()`、`explicit operator bool()` | 値を保持している場合に `true` |
| `value()` | 値を返す。エラーの場合は `bad_result_access` を投げる |
| `operator*`、`operator->` | 値にアクセスする。エラーの場合の動作は未定義（デバッグビルドでは `assert` で停止する） |
| `error()` | エラーを返す。値を保持している場合の動作は未定義（同上） |
| `value_type`、`error_type` | `T` と `error` |

`T` と `error` から暗黙に変換できる。`result<void>` には `value()`、`operator*`、`operator->` がない。

## `bad_result_access`

エラーを保持する `result` の `value()` を呼び出したときに投げられる例外。`std::exception` の派生クラスで、`error()` で元のエラーを取得できる。

## `error`

`#include <tetramesh/error.hpp>`

| メンバー | 型 | 意味 |
|---|---|---|
| `code` | `error_code` | 種類 |
| `message` | `std::string` | エラーの説明。文面はバージョンによって変わることがある |
| `stage` | `failure_stage` | エラーを検出した段階 |
| `elements` | `std::vector<index_t>` | 問題のある要素の番号。最大 1000 個。意味は [`failure_stage`](#failure_stage) を参照 |

## `error_code`

| 値 | 意味 |
|---|---|
| `invalid_input` | 入力またはオプションが不正 |
| `unsupported_geometry` | 入力は正しいが、対応していない形状か、要素の数が上限を超える |
| `numerical_failure` | 座標が対応範囲外 |
| `boundary_recovery_failure` | 入力の辺または面を復元できない |
| `out_of_memory` | メモリ不足 |
| `internal_error` | tetramesh の不具合 |
| `refinement_failure`、`cancelled` | 予約済み。現在は使われない |

`std::string_view to_string( error_code code )` は、値の名前を文字列で返す。列挙子の数値は、バージョンが変わっても変更しない。

## `failure_stage`

| 値 | `elements` の意味 |
|---|---|
| `unspecified` | なし |
| `input_validation` | 入力の三角形。頂点の問題では入力の頂点 |
| `delaunay` | なし |
| `segment_recovery` | 復元できない辺の両端（入力の頂点番号）を、1 本につき 2 つ |
| `facet_recovery` | 復元できない入力の三角形 |
| `region_classification` | `region_seeds` の番号。メッシュになる空間に接しない三角形・線分がある場合は、その番号 |
| `output_validation` | 出力の四面体 |

`std::string_view to_string( failure_stage stage )` は、値の名前を文字列で返す。

## `index_t`

`#include <tetramesh/index.hpp>`

| 名前 | 意味 |
|---|---|
| `index_t` | 頂点・三角形・四面体などの番号。`std::uint32_t` |
| `invalid_index` | 該当する要素がないことを表す値 |
| `max_element_count` | 要素の数の上限 |
| `checked_index( value )` | 整数を `index_t` に変換する。範囲外なら `std::nullopt` |

## バージョン

`#include <tetramesh/version.hpp>`

| 名前 | 意味 |
|---|---|
| `TETRAMESH_VERSION_MAJOR`、`TETRAMESH_VERSION_MINOR`、`TETRAMESH_VERSION_PATCH` | ヘッダのバージョン（整数のマクロ） |
| `TETRAMESH_VERSION_STRING` | ヘッダのバージョン（`"0.2.0"` 形式の文字列） |
| `version_info version()` | ライブラリのバージョン。メンバーは `major`、`minor`、`patch` |
| `std::string_view version_string()` | ライブラリのバージョンの文字列 |
