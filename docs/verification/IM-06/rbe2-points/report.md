# I33　RBE2 の取付点と偏心力の仕事

[既存の射影試験](../nastran-rbe2-projection.md)に加え、[外部入力の試験](../../../../tests/io/reference_input_test.cpp)で、RBE2 の両端を Case の質量の取付点と照合した。別のカードで従属成分を重複させると、入力の準備までは通った。

## 位置と仮想仕事を別の計算で確かめる

混合質量の例では RBE2 の要素 907 を接続 1 に対応付けた。独立点は GRID 10、従属点は GRID 20、従属成分は並進 123 である。CaseNastranMassSet が認定した剛体質量と質点の取付点について、デッキの指紋、シェル、パッチ、面と節点番号を照合した。独立点には偏心した質量中心を使わず、取付点を使った。CQUAD4 の要素 701 の先頭 2 頂点はそれぞれ (0, 0, 0) m と (1, 0, 0) m である。両端の位置とその差の各成分は、区間の上下限とも頂点から求めた値に一致した。

独立点を (2, 3, 4) m に置き、z 軸回りに正の向きへ 90 度回した。腕は (0, 1, 0) m、従属点は (2, 4, 4) m となる。並進速度 (1, −2, 3) m/s と角速度 (2, −1, 4) rad/s を与えると、回転による速度は (−4, 0, 2) m/s、合計は (−3, −2, 5) m/s となる。

従属点に力 (3, −5, 7) N だけを加えた。独立点回りのモーメントは力の z 成分、0、x 成分の符号を変えた値の順に (7, 0, −3) N m となる。従属点での仕事率は −9 + 10 + 35 = 36 W、独立点では並進の 3 + 10 + 21 = 34 W と回転の 14 − 12 = 2 W の和である。両方に同じ仮想時間を掛けると仮想仕事が一致する。試験では各成分と仕事率を有理数で照合し、許容差は設けなかった。

Linux、GCC 14、Release で io.reference_input の 17 試験 3,530 項目が通った。次のコマンドで全 17 試験を実行できる。

```sh
ctest --test-dir out/build/linux-release -R '^io\.reference_input$' -V
```

上のコマンドが表示する試験用実行ファイルに、引数 `'[MAT-D05]' -c 'Mixed Case mass evidence preserves sidecar order' --rng-seed 19` を渡すと該当する 117 項目を実行できる。別の複製で nastran_rigid_attachment.cpp の腕と力の外積の順序を逆にすると、モーメントの x、z 成分が −7、3、独立点の仕事率が 32 W になり、3 項目が失敗した。

## 2 枚のカードに同じ従属点を指定する

次の 2 組は上記の混合質量の例とは別に用意した。どちらも独立点は 10、従属点は 20 とし、要素 907 と 909 を接続 1 と 2 にそれぞれ対応付けた。デッキの違いは要素 909 の成分欄だけで、Case はデッキの SHA-256 だけが異なる。対応表は共通である。

| 入力 | 要素 907 | 要素 909 | 共通成分 |
|---|---|---|---|
| [Case](separate/case.json)・[デッキ](separate/external.dat)・[対応表](separate/sidecar.json) | 123 | 45 | なし |
| [Case](shared/case.json)・[デッキ](shared/external.dat)・[対応表](shared/sidecar.json) | 123 | 34 | 3 |

このディレクトリで `uvlas validate separate/case.json` と `uvlas validate shared/case.json` はともに終了コード 0 を返した。さらに診断用の複製では CaseNastranReferenceInputs::prepare で両方の接続を準備し、各従属点が GRID 20 であることと、成分マスクの論理積が順に 0 と 4 であることを確認した。検査は各 25 項目で、重複の受入れを回帰試験の期待値にはしていない。

1 枚のカード内での成分数字の重複と従属節点の重複は既存の試験で拒否を確認した。io.nastran_shell_cards は 14 試験 971 項目、うち RBE2 は 4 試験 342 項目が通った。カードごとに外部入力を準備する段階では、選択した複数のカードにまたがる重複を検出しない。拘束全体の整合性や、この 2 組の求解の可否は判定していない。

[重複の診断用差分](duplicate.patch)を使って入力を再生成する場合は、この変更を含む検証用の複製で次を実行する。出力先は新しい一時ディレクトリとする。

```sh
git apply docs/verification/IM-06/rbe2-points/duplicate.patch
cmake --build out/build/linux-release --target uvlas_test_io_reference_input
exe="$PWD/out/build/linux-release/tests/uvlas_test_io_reference_input"
work=$(mktemp -d)
(cd "$work" && "$exe" '[MAT-D05]' -c 'Separate GM components' --rng-seed 19)
(cd "$work" && "$exe" '[MAT-D05]' -c 'Shared GM component' --rng-seed 19)
```
