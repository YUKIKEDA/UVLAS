# 水平 M32/N128 の四格子混合差

既存証拠の基準は `f9cc4f8e518b9f1d5dfed43cedd115496d952994`。理想核、閉端128 mの指定直線後流、水平二翼を使った。流速・角周波数・原点・4駆動・翼別 Fz/My 16観測は、保存済みの M16/N64、M32/N64、M16/N128 と同じ。M32/N128 の8,192元を、BLAS 1スレッドで1回だけ計算した。

## 四頂点の有限格子差

混合増分は `Q(32,128)-Q(32,64)-Q(16,128)+Q(16,64)`。各頂点の保存Binary64値を有理数へ変換して足し引きし、外側格子 M32/N128 の複素荷重の大きさで割った。最大は **0.0211555%** で、尾翼上下動に対する主翼 My。同じ尺度で保存済み粗い矩形の最大は0.05709%だった。 [全16混合差と入力のSHA-256](mixed.json)・[先行した翼弦比較](../horizontal-chord-extension-v1/verification.md)・[先行した翼幅比較](../horizontal-span-extension-v1/verification.md)

| 細分の比較 | 最大振幅差 | 最大位相差 | 振幅1%超 | 位相0.6°超 |
| --- | ---: | ---: | ---: | ---: |
| M16/N64 → M32/N128 | 1.37645% | 0.85764° | 5/16 | 8/16 |
| M32/N64 → M32/N128 | 0.80085% | 0.10116° | 0/16 | 0/16 |
| M16/N128 → M32/N128 | 0.56497% | 0.82299° | 0/16 | 8/16 |

振幅差は細分先の振幅で割る。位相閾値は有理数の外積・内積とTaylor包絡で判定した。内側 M16/N64 と外側 M32/N128 が同じ未知の極限値に対し総予算内となるための必要条件には、保存値で矛盾が見つからなかった。表は指定した有限格子間の差であり、位相予算を満たす候補や連続極限までの上限は確定していない。 [観測別の判定](verified.json)

## 全元行の照合

直接閉輪郭と水平簡約を、両規則で同じ6受け行（0、127、4095、4096、8063、8191）について比較した。最大相対行差は2.576e−12。Gauss24・各年齢区間2分割とGauss48・4分割を使い、同規則の全8,192元行・4右辺に対する最大相対L2残差は6.400e−14。Gauss24で解いた循環をGauss48の元行に入れる交差残差も最大6.400e−14だった。規則間の最大相対係数行差は6.878e−18、最大相対循環差は8.338e−17、16荷重の最大相対差は2.579e−16。独立な閉輪郭比較は6行、数値解の元残差検査は全行。規則間差から求積の連続誤差は確定しない。 [数値結果](d0-m32-n128.json)

## 資源の実測

- 着手直前の MemAvailable は20,444,376 KiB。ホスト上の同格子の重複プロセスは見つからず、実行中は同格子の排他ロックを保持した。
- 実測経過は **17分26.20秒**。組立と元行列の書込みは978.146秒、二規則の逐次求解は62.183秒、観測と全元行の再評価は0.967秒。その他は直接行照合と準備。
- ピークRSSは **2,197,192 KiB（約2.10 GiB）**、スワップは0。元行列ファイルは各1,073,741,952バイトで、逐次求解と64行ごとの再読みに使った。 [実測と行検査の記録](execution.json)

準備時の4 GiB、25〜35分は作業の見積もりだった。ここで報告した数値は今回の1回の実行に限る。

## 保存値を再集計する

`repo` は V-MULTI 作業リポジトリのルート、`run` はこのディレクトリ。Python 3.12.3 の標準ライブラリだけで、既存三頂点のSHA-256、全元行の実行記録、相対差を検査できる。作業ツリーのルートで実行する。 [入出力のハッシュ索引](manifest.json)

```bash
repo=$(pwd)
run="$repo/docs/verification/IM-03/vmulti-harmonic-v1/horizontal-joint-extension-v1"
out=$(mktemp -d)
python3 -B -O "$run/mixed_compare.py" "$repo" "$run/d0-m32-n128.json" > "$out/mixed.json"
python3 -B -O "$run/check_full_evidence.py" "$repo" "$run" > "$out/verified.json"
cmp "$out/mixed.json" "$run/mixed.json"
cmp "$out/verified.json" "$run/verified.json"
```

記録追加時は全行計算を再実行せず、保存値からの集計を照合した。元行列は実行時に使った隔離領域に置き、記録には計測値・行検査の記録・入力ハッシュを収めた。

### 全行計算を再現するとき

初回は、既存の水平閉帯ドライバーをそのまま読み、別ディレクトリで実行した。Python 3.12.3、NumPy 2.3.5、OpenBLAS 1スレッド。次の手順は元行列ファイル二枚を作る。完了時に `record_execution.py` がファイルのサイズ・資源計測・進捗を小さなJSONにまとめる。

```bash
set -eu
work=$(mktemp -d)
cp "$run"/{joint_preflight,monitored_full}.py "$work/"
cp "$run"/../grid-axes-v1/{horizontal_wake,refine_grid}.py "$work/"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
awk '/MemAvailable|MemTotal|SwapFree/ {print}' /proc/meminfo > "$work/start-resources.txt"
/usr/bin/time -v -o "$work/resources.txt" python3 -B -O -u "$work/monitored_full.py" \
  "$repo" "$work/full" full > "$work/pending.json" 2> "$work/progress.jsonl"
mv "$work/pending.json" "$work/d0-m32-n128.json"
python3 -B -O "$run/record_execution.py" "$work" > "$work/execution.json"
python3 -B -O "$run/mixed_compare.py" "$repo" "$work/d0-m32-n128.json" > "$work/mixed.json"
python3 -B -O "$run/check_full_evidence.py" "$repo" "$work" > "$work/verified.json"
```

再実行の所要時間・RSS・ファイル出力は実行ごとに計測する。実行値を含むJSONのバイト一致は、保存値の再集計に適用する。
