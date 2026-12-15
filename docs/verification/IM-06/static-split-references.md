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
