# R-05の9観測量を得るまでの費用

新実装の内部試験で、3形式とも載荷平板の平衡に到達した。変位3成分、反力3成分、モーメント3成分が参照値に合った。[9回の記録](r05-linux.csv)を示す。

| 入力 | 実時間の中央値（秒） | 最小〜最大（秒） | 最大常駐量の最大値（KiB） |
|---|---:|---:|---:|
| パラメトリック | 0.48 | 0.48〜0.49 | 17,364 |
| Gmsh | 0.48 | 0.47〜0.48 | 17,524 |
| Nastran | 0.48 | 0.48〜0.49 | 17,580 |

[旧実装の公開入口](../IM-06/r05-resources/report.md)は3形式とも領域分割の外部見積もりが23,158,024,136 Bとなり、64 MiBの上限で反復開始前に停止した。新実装は[同じ入力](../../../tests/io/fixtures/r05-dead-traction-v1)を使い、[試験用の資源上限と一様引張の求解](../../../core/io/test_traction_plate.cpp)で平衡まで進んだ。一般の連成Newton反復、公開入口の起動と結果ファイルの出力は含まない。常駐量から累積確保量や外部見積もりは求められない。速度比と10秒・64 MiBの合否は未確定。5.1aで同じ資源制約を課して両入口を比較する。

## 再現方法

Linux、Ryzen 7 8845HS、GCC 14、Release。実装は 1d0fce3d に入力別の試験選択を加えた。実行ファイルのSHA-256は `8906e8b397734a1ce6d5cd9cc50a36dd262e0c827cd591b4ef6878a0b2cdd857`。各回を別プロセスで直列に実行した。GNU timeの時間分解能は0.01秒。各回43個の検査に合格した。応力、質量、固有振動の追加試験は通常のCTestで実行する。

```sh
cmake --build "$build" --target traction_plate --config Release
cd "$build"
for run in 1 2 3; do
  for route in parametric gmsh nastran; do
    /usr/bin/time -f "$run,$route,%e,%U,%S,%M,%x" ./traction_plate 'Three R-05*' -c "$route" -c 'nine observations' || exit 1
  done
done
```
