# R-05の所有配列と外部見積もり

**判定は64 MiB未達。** 5f796902 の[全18回](before/runs.csv)は、基底の独立な列を選ぶ段階だけで107,470,452 Bを確保した。上限は67,108,864 B。別に、接線の準備時に外部見積もりも上限を超えた。公開入口が完走するのは個別のホスト上限を使うためで、Case全体の上限を守れていない。

## 新旧の比較

[旧実装のLinux診断](../../IM-06/r05-resources/report.md)と同じ原文、独立に作った数量別SI条件、1スレッド、10秒、64 MiBで、CLIとPythonをそれぞれ別プロセスで3回ずつ動かした。各形式の記録は両入口・全試行で一致した。時間と最大常駐量には[計測コードを入れない実行](../r05-linux.md)の結果を使う。新実装の9成分は計測の有無で変わらない。旧実装は領域分割で停止しており、観測量は得られない。

| 形式と処理別の記録 | 旧・失敗出力後 B | 新・準備後 B | 新・平衡後 B | 新・出力後 B |
|---|---:|---:|---:|---:|
| [パラメトリック](before/parametric.csv) | 8,774,612 | 123,390,649 | 173,127,537 | 173,128,696 |
| [Gmsh](before/gmsh.csv) | 9,057,601 | 123,647,729 | 173,384,617 | 173,385,776 |
| [Nastran](before/nastran.csv) | 9,000,977 | 123,598,673 | 173,335,561 | 173,336,720 |

旧実装はResourcePlanの累積値。新実装ではファイル入力の `run_static` に入ってから結果を公開して戻るまで、成功した `std::vector` の確保容量と `make_unique<T[]>` の要素数にそれぞれ要素の大きさを掛けて足した。再確保も数え、解放しても引かない。外部JSONパーサ内の配列は除いた。文字列、連想コンテナのノード、多倍長整数の動的領域、アロケータの付加領域、Python自体はこの配列集計に含めない。プロセスの使用量はこの値から推定できない。

3形式とも `dictionary` から `rank` までに4,309回の確保があった。[独立性の証明](../../../../core/structure/pg_rank_proof.cpp)は列ごとに分数と整数の作業配列を作る。反復に入る前の確保が大きいため、まず列間で再利用できるかを確かめる。

## 外部見積もり

旧実装は領域分割で23,158,024,136 Bを見込み、事前に拒否した。新実装では入力文書ごとのパーサ見積もりと、PGの作業単位ごとの[多倍長領域](../../../../core/structure/pg_chart_detail.hpp)と[疎LLT](../../../../core/structure/pg_static_llt.cpp)の外部分を調べ、その最大値を記録した。別の作業単位や実測した配列の累積は加えていない。外部見積もりは実際の確保を表さない。

- 最初の超過は[接線準備の勾配項](../../../../core/structure/pg_stiffness_prepare.cpp)で67,141,632 B。平衡反復の開始前には2,489,286,656 Bに達した。
- [接線組立](../../../../core/structure/pg_stiffness.cpp)の外部見積もりは最大6,661,472,256 B。配列を含めた同処理の計画量は6,667,978,176 B。ホストの上限は10,000,000,000 Bで、Caseより大きい。
- [個別に最も大きな項](before/terms.csv)は1セルの `Kernel` 410個、各63整数。PGの共通見積式が各整数にも有理数と同じ32,768 Bを割り当てるので、410 × 63 × 32,768 = 846,397,440 Bとなる。格子整数の必要幅とセル間で再利用できる範囲の証明が残る。

## 再現

Linux x86_64、Ryzen 7 8845HS、GCC 14.2.0、CPython 3.12.3、Release。別のビルドで[診断用のヘッダーと翻訳単位](overlay.py)を作り、GCCと製品の原本は変更しない。計測用の標準ヘッダーの複製は配布しない。5f796902 の診断版CLIのSHA-256は `059422a5c8940f70978ca082205ef0b90eae5ecc6583cecc45caafa5fad7db55`、Python拡張は `3a6d639588fe094dc6dc001c478904f3f8b989b8ee1c0dd203461573da5ad10e`。集計には[report.py](report.py)を使う。

```sh
dir=$PWD/docs/verification/G5/r05-memory
work=$(mktemp -d)
python3 -B "$dir/overlay.py" /usr/include/c++/14 "$work/overlay"
g++-14 -std=c++23 -I"$work/overlay" -include "$dir/probe.hpp" -O3 \
  "$dir/test_probe.cpp" -o "$work/test_probe"
"$work/test_probe"
cmake -S core -B "$work/build" -G Ninja -DCMAKE_CXX_COMPILER=g++-14 \
  -DCMAKE_BUILD_TYPE=Release -DUVLAS_OPERATOR_PYTHON=ON \
  -DPython3_EXECUTABLE="$(command -v python3.12)" \
  -DCMAKE_TOOLCHAIN_FILE="$VCPKG_ROOT/scripts/buildsystems/vcpkg.cmake" \
  -DCMAKE_PROJECT_INCLUDE="$work/overlay/probe.cmake"
cmake --build "$work/build" --target uvlas_cli uvlas_python -j 4
taskset -c 6 python3 -B "$dir/../r05_public.py" "$work/build" "$work/solve" --solve
python3 -B "$dir/report.py" "$work/solve" "$work/summary"
```

## 基底の独立性を証明する作業配列の再利用

87579b67 では[素数ごとに5配列を保持](../../../../core/structure/pg_rank_proof.cpp)し、次の列の計算前に初期条件を復元した。[独立な有理数消去と照合する試験](../../../../core/structure/test_pg_rank.cpp)に、独立列、従属列、空列を交互に含む行列を加えた。変更前に測った142操作で全列の係数が分数として一致し、141操作では資源超過で停止した。

[再測定18回](rank/runs.csv)で、独立性の判定は4,309回・107,470,452 Bから3,170回・3,270,812 Bになった。1入力あたり104,199,640 B減った。[計測コードを外した18回](rank/timing.csv)も5反復で完走し、9成分の照合値は変わらなかった。出力までの累積は68,929,056〜69,186,136 B。最大のGmshでは上限を2,077,272 B超えた。次に接線組立で各セルに必要な配列を調べる。
