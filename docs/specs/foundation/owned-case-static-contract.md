# Python で取得した Case の準備と実行

[数量別の SI 変換要求](public-si-requirements-contract.md)に、Python で取得した Case を使うときの IO4-02 の規約を追加する。対象はファイルの `prepare` と `run` で扱える静解析である。

## 入力の所有と出力先

`load_case` または `case_from_dict` が成功したとき、返り値の `value` は Case と検証済みの外部参照を所有する。これを `case` として `uvlas.prepare(case, *, si_requirements)` と `uvlas.run(case, *, si_requirements)` に渡せる。呼出しのたびに、指定された別ファイルから SI 変換要求を取得して所有 Case と照合する。元の辞書、Case ファイル、メッシュ、対応表、観測の外部参照は読み直さない。

| Case の取得方法 | `prepare` | `run` で使う `output.directory` の基点 |
|---|---|---|
| `load_case(path)` | 可 | 取得時に開いた Case ファイルの親ディレクトリ |
| `case_from_dict(document, reference_root=directory)` | 可 | 明示して開いた `directory` |
| `case_from_dict(document)` で参照先の基点なし | 可 | 求解前に `InvalidInput` を返す。結果を作らない |

辞書から外部参照を解決する場合は、取得時に `reference_root` を必ず指定する。出力先は従来どおり正規化した相対パスで指定し、既存の出力先を上書きしない。出力先の親ディレクトリは利用者が用意する。取得後に作業ディレクトリが変わっても、保持した基点から出力先を解決する。SI 変換要求の相対パスは呼出し時の作業ディレクトリを起点とする。

## 同じ入力を使う条件と検証

各呼出しで資源の計上を始め、同じ Case と SI 変換要求を使うファイル入力と同じ検査を行う。`prepare` は結果ファイルを作らず、成功時の `value` は `None` とする。`run` はファイル入力と同じ条件で結果を確定し、成功時の `value` は状態文書のバイト列を所有する。呼出しによって所有 Case は変わらない。[単独再開](standalone-resume-contract.md)の元の Case は引き続きファイルパスで指定する。

ファイル入力と同じ平板で、取得後に元の入力を変更しても取得済みの数量、外部参照、出力先が変わらないことを検査する。別の入力への要求、基点の省略、資源不足、既存の出力先も検査する。物理モデル、解析解、許容差、既存の結果形式に変更はない。
