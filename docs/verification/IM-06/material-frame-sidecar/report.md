# Nastran の材料軸と Gmsh の幾何 ID

## I32　一定厚の直交異方性層

要素 701 の CQUAD4 に PCOMP 90 を割り当てた。厚さは各層 0.125、両層とも MAT8 の材料 6 を使う。Case には直交異方性材料を指定し、面内のヤング率を 130 と 9、ポアソン比を 0.28 とした。検査対象は材料軸の向きであり、応力の計算は含まない。

要素の接線は正の x 方向、法線は正の z 方向にある。要素の角度 30 度に層の角度を加え、正の z 軸まわりの回転行列を接線に掛けた。0 度では単位行列、90 度では $(x,y,z)$ を $(-y,x,z)$ に移す行列を使った。[独立計算](check_material_frame.py)では、Case の方向を面内に射影した結果と整数で比較する。Case 側の追加回転は 0 度とした。

| 層 | 層の角度 | 合計 | 行列で求めた方向 | Case の方向 | 判定 |
|---|---:|---:|---|---|---|
| 下層 | 60 度 | 90 度 | (0,1,0) | (0,1,2) | 一致 |
| 上層 | −30 度 | 0 度 | (1,0,0) | (1,0,1) | 一致 |
| 上層だけ軸を交換 | −30 度 | 0 度 | (1,0,0) | (0,1,2) | 不一致 |

C++ の試験では製品が返した回転前の接線、法線、層ごとの合計角を照合した。上層の方向だけを下層と同じにすると、形状と厚さの照合は通るが、材料軸の照合は InvalidInput となった。診断には Difference、要素 701、プロパティ 90、層 2、要素と層の入力欄が残った。

追加した正例で 57 項目、負例で 37 項目、これらを含む io.reference_input 全 17 件で 3,205 項目が通った。別の作業用コピーで、投影軸が一致しないときに check_case_axis が失敗を返さずに戻るよう変えると、軸を交換した条件の REQUIRE_FALSE(matched) が失敗した。

## I34　Gmsh の対応表が指す幾何

R-05 の Gmsh 入力で、観測ファイルの照合が判定に影響しないよう、全条件で観測の参照を none とした。メッシュは固定し、plate-gmsh.json の幾何 ID を 2、1、2 の順で指定した。ID 1 は同じ Case にある別の幾何を指す。対応表の 1 バイトだけを変え、各回の SHA-256 を計算して Case に記録した。

| 幾何 ID | CLI validate の終了コード | Python load_case | Python case_from_dict |
|---|---:|---|---|
| 2 | 0 | 成功 | 成功 |
| 1 | 2 | InvalidInput | InvalidInput |
| 2 に戻す | 0 | 成功 | 成功 |

全入口が同じ宣言位置 `/model/geometry/1/sidecar` で Gmsh sidecar format を報告した。各回とも Case、メッシュ、対応表の内容は読み込みの前後で変わらなかった。SHA-256 の更新を省いた試験では、同じ位置で reference SHA-256 mismatch となり、期待した診断との照合に失敗した。終了コードと位置だけではこの違いを検出できない。python.case_file_operations は追加分を含む全 18 件が通った。

## 再現手順

Linux Release の既存ビルドを利用した。I32 は試験の翻訳単位を GCC 14 で再コンパイルして既存のライブラリとリンクし、乱数シード 19 で実行した。I34 は CLI のビルド識別子が 3270b037d40635fec280381ac75230d070886b2b のビルドで、試験用に複製した入力と Python 3.12 用拡張を使った。製品コードの変更はない。試験を追加した後、リポジトリのルートから次の手順で再実行できる。独立計算にはこの文書と同じ場所のスクリプトを使う。

```sh
cmake --build out/build/linux-release --target uvlas_test_io_reference_input uvlas_cli uvlas_python
ctest --test-dir out/build/linux-release --output-on-failure -R '^(io\.reference_input|python\.case_file_operations)$'
```
