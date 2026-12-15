# Case の再開先を CLI と Python で検査する

[Case の復元契約](../../specs/foundation/case-checkpoint-compatibility-contract.md)に従い、FD-08、IO4-01、IO4-02、IO4-06 のうち再開先の検査を確認した。2026-12-14 に Linux x86_64、GCC 14.2、Release、CPython 3.12.14、NumPy 2.3.5、pybind11 3.1.0 で次の 5 件が通過した。手元の依存パッケージと PyPI 版の pybind11 を使った。

```sh
ctest --preset linux-release -j3 -R '^(cli.validate|io.checkpoint_directory|io.case_schema|python.case_file_operations|python.ownership)$'
```

- CLI の `validate`、Python の `load_case` と `case_from_dict` で、相対パス 14 件を照合した。正規化した 128 成分と UTF-8 の 4096 バイトは受理し、各上限を 1 だけ超えると資源超過を返した。根の外への移動、絶対パス、先頭ゼロ付きの番号、64 ビット符号なし整数の範囲を超える番号は入力不正になった。
- 再開を指定した辞書入力で `reference_root` を省略すると、ほかに外部参照がなくても入力不正になった。Gmsh と Nastran の例では、作業ディレクトリに同名の改変ファイルを置いても、元の Case と同じディレクトリのファイルで照合できた。改変した側を取得元に指定すると SHA-256 の不一致を検出した。
- 取得時の検査を外した CLI を別にリンクすると、`../checkpoint-17` に対して期待した終了コード 2 が 0 になり、`cli.validate` が失敗した。
- 実ファイルの読戻しと改変拒否は `io.checkpoint_directory` で確認した。入力検査では保存内容を開かない。単独の `uvlas resume`、物理状態からの計算再開、Windows での動作は今回の確認範囲に含めていない。
