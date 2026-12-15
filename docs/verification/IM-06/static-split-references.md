# 二つの参照ファイルから変位の比較対象を選ぶ

[観測の比較条件](../../specs/foundation/observation-reference-json-contract.md) に従い、同じファイルを使う二つの観測と、別のファイルを使う一つの観測を組み合わせた。[wheel の検査](wheel-static-observations.md) と異なり、ここでは同じビルドの CLI と Python 拡張を直接使った。

## 参照先の間違いを特定する

Case の宣言位置と、参照ファイル内の節点番号または構文エラーのバイト位置を診断に残す。例えば、二つ目の観測の不確かさを変更すると、`reference node 35` と `/observations/1/comparison/reference/source` が両方表示される。節点番号は参照先の JSON を解析したときの番号である。

ファイルの入れ替え、不確かさの変更、観測の欠落と重複、成分の余分な指定と欠落、構文エラーの 7 通りを試した。いずれも変更後の SHA-256 を Case に記録した。CLI の `validate`、`si-catalog`、`prepare`、`run`、`resume` は終了コード 2、Python の `load_case`、`case_from_dict`、`prepare`、`run`、`resume` は `InvalidInput` を返した。70 通りで両方の位置が一致し、入力の変更や出力の作成はなかった。診断から参照先の節点番号を取り除くと、ファイルを入れ替えた CLI の試験が失敗した。

## 求解後に比較する 5 成分

参照長さ 1 m の無荷重の平板を使った。Case の観測番号 31 と 17 は `additional.json`、番号 2 は `primary.json` に対応する。Case の列を参照ファイル内の成分と逆順に並べ、CSV では番号 17、2、31 の順に各点の変位 3 成分を出力した。9 成分のうち比較を指定したのは次の 5 成分である。境界を調べるため、参照値と不確かさには試験用の値を与えた。

| 観測番号と成分 | 参照値 (m) | 不確かさ (m) | 誤差の上限 (m) | Case の許容値 (m) | Case | A5-01 |
| --- | ---: | ---: | ---: | ---: | --- | --- |
| 17 y | 0.0625 | 0.0625 | 1/8 | 1/8 | 合格 | 不合格 |
| 2 x | 0 | 0 | 0 | 1/8 | 合格 | 合格 |
| 2 y | −10⁻¹⁰ | 10⁻¹¹ | 1.1 × 10⁻¹⁰ | 1/8 | 合格 | 不合格 |
| 31 x | 6 × 10⁻¹¹ | 4 × 10⁻¹¹ | 10⁻¹⁰ | 1/8 | 合格 | 合格 |
| 31 z | 0.075 | 0.025 | 1/10 | 3/32 | 不合格 | 不合格 |

変位の上位語、下位語と半径はすべて 0 なので、二進指数によらず誤差の上限は参照値の絶対値と不確かさの和になる。Python で十進数を分数として読み、Case の絶対許容差に相対許容差と尺度の積を加えた値と比較した。別に、A5-01 のこの試験の零変位に対する上限 10⁻¹⁰ m とも分数のまま比較した。どちらも上限と等しい場合は合格とした。

試験用の C++ 実行ファイルでは CSV を使わず、求解後の確定状態から製品の比較処理を呼び出した。比較対象と異なる成分を指定すると拒否され、正しく指定すると 5 成分の誤差、許容値と両方の判定が Python の計算と一致した。比較結果を改変して二つの境界でそれぞれ不合格にした場合、指定外の成分を加えた場合、不確かさを二重に加えた場合のいずれも検出した。

公開の `run` の成功は求解の完了を表す。この試験で照合した合否は `run` の戻り値には含まれない。一般の Case に対する固定尺度の指定方法も変更していない。

CLI と Python は、同じ Case に対応する 322 件の SI 変換要求を別ファイルから取得した。Python では Case の取得後に参照ファイルを二つとも書き換え、取得済みの Case を使って実行した。両経路の `status.json`、`provenance.json`、`resolved-case.json`、`observations.csv` はバイト単位で一致した。Python の `inspect_result` で CLI の結果を読み出しても、Python の `run` の戻り値と一致した。

## 再現手順

```sh
cmake --preset linux-release -DUVLAS_BUILD_PYTHON=ON -DUVLAS_VERIFY_FLAT_EQUILIBRIUM_SEED=ON
cmake --build out/build/linux-release -j2 --target uvlas_cli uvlas_python uvlas_test_static_observation_probe
ctest --preset linux-release --output-on-failure -R '^python\.static_(split_references|run_inputs)$'
```

## 検証用 wheel と辞書の参照先を組み合わせる

[Python の所有 Case](../../specs/foundation/owned-case-static-contract.md) を対象に、Linux 上で取得時と実行時のディレクトリを分けた。CLI で使う Case、二つの参照ファイル、322 件の SI 変換要求は、上記の直接実行と同じバイト列を使う。[検査コード](check-wheel-split-root.py) にその SHA-256 を記録した。

1. 検証用 wheel を入れた環境で、`case_from_dict(document, reference_root="input")` を呼び出す。十進数は `Decimal` として辞書に取り込む。
2. 取得後に元の辞書を空にする。`input/` を `moved/` に改名し、空の `input/` を作り直す。実行時の作業場所 `caller/` を用意する。
3. 3 か所すべてに無効な内容の `additional.json` と `primary.json` を置く。正しい `requests.json` は `caller/` にだけ置き、残る 2 か所には無効な同名ファイルを置く。
4. `caller/` から `run(owner, si_requirements="requests.json")` を呼び出す。取得済みの参照を使い、結果は `moved/results/` にだけ保存する。別の `cli/` にある未変更の Case と参照ファイルを使い、同じ SI 変換要求で CLI からも実行する。

CLI の結果は Python で、Python の結果は CLI で読み出す。双方の `inspect` で読み出すのは状態、来歴、解決済み Case の 3 文書である。観測 CSV は別に読み、9 成分の変位を確認する。上の表にある 5 成分の誤差と判定を Python で再計算する。wheel の求解結果には比較の合否を追加していない。

### 新規環境での実行

[検証用 wheel の作成手順](wheel-static-observations.md#再現手順) に従い、変更のないソースから `pip check` まで進める。そこまでに設定した変数を使って以下を実行する。再計算せずに保存済みの結果を検査するには、末尾に `--verify-only` を追加する。

```sh
env -i HOME="$e" PATH="$e/bin:/usr/bin:/bin" "$e/bin/python" -I \
  "$m/check-wheel-split-root.py" "$w/transport/cli/bin/uvlas" "$w/split-root"
```

製品の版は `e0172aff`。Linux x86-64、GCC 14.2、CPython 3.12.14 で検証用 wheel と NumPy 2.3.5 を新しい仮想環境にオフラインで導入し、`pip check` が通った。導入した拡張と実行した CLI の SHA-256 が同じ製造記録の各欄に一致することを確認した。公開用 wheel の配布認定や Windows でのディレクトリの改名は対象外とした。

### 取得した内容と再取得した内容の違い

正しい 2 ファイルがある `cli/` に移動してから、`reference_root` を省いて新たに辞書から取得すると `InvalidInput` になった。次に、片方のファイルの末尾に空白を 1 バイト足した複製を指定した。作業場所の正しいファイルを使って処理を続けることはなかった。`additional.json` の変更では `/observations/0`、`primary.json` の変更では `/observations/2` の比較元を指し、SHA-256 の不一致を報告した。

一方、取得済みの Case では `moved/results/` に 4 ファイルを保存でき、CLI の結果とすべてバイト単位で一致した。9 成分の変位と、選択した 5 成分の誤差・許容値・判定は上の表と一致した。

求解を開始した後、取得し直した場合の拒否と入力の照合を検査コードに加えた。保存した結果に対し、最終版の `--verify-only` で再検査した。観測 CSV の SHA-256 は `0880ee7f495b5267beae6b971ba22dfc8ec34c61bef77111da82e0c3c60f5b7f` だった。

結果の複製に次の変更を一つずつ加え、再検査が 5 通りとも失敗することを確認した。

- 余分な出力を `input/` または `caller/` に置く。
- `moved/` にも正しい SI 変換要求を置き、取得元が一意に分からない条件にする。
- `caller/requests.json` の末尾に空白を 1 バイト加える。
- 両方の CSV の先頭行で、変位の上位語を 0 から 1 に変更する。CSV 同士は一致するので、無荷重で変位が 0 になることを調べる検査で検出した。
