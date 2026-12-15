# 再現と入力の照合

基準は `945f118bb6841ed7c0613aecc706f0067b47d624`。Python 3.12.3、NumPy 2.3.5、BLAS 1スレッド。既存の `horizontal_wake.py` と `refine_grid.py` は元版とバイト一致する。実行用 `replay_span.py` は受け行バッチの進捗を出す。閉帯、行順、求積則、求解、荷重の集計には既存実装をそのまま使う。

作業ツリーのルートから実行する。保存値を使って集計を再計算するだけなら、次のコマンドで確認できる。翼幅の集計には、先行する翼弦の集計器の複製へ [軸差分](span-analysis.patch) を適用する。

```bash
set -eu
repo=$(pwd)
base="$repo/docs/verification/IM-03/vmulti-harmonic-v1"
record="$base/horizontal-span-extension-v1"
out=$(mktemp -d)
cp "$base/horizontal-chord-extension-v1/axis_high.py" "$out/axis_span.py"
cp "$record/fixed_candidate_axes.py" "$out/"
(cd "$out" && git apply "$record/span-analysis.patch")
python3 -B -O "$out/axis_span.py" "$repo" "$record/d0-m16-n128.json" > "$out/result.json"
python3 -B -O "$out/fixed_candidate_axes.py" "$repo" "$record/d0-m16-n128.json" > "$out/axes.json"
cmp "$out/result.json" "$record/result.json"
cmp "$out/axes.json" "$record/axes.json"
```

独立な全行計算を再現する場合は、同じ設定で次を実行する。今回の記録を格納した際には、保存値を使った再集計と同格子の小さい検査記録の照合を行った。

```bash
cp "$base/grid-axes-v1/"{horizontal_wake,refine_grid}.py "$out/"
cp "$record/replay_span.py" "$out/"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python3 -B "$out/replay_span.py" "$repo" "$out/d0-m16-n128.json"
cmp "$out/d0-m16-n128.json" "$record/d0-m16-n128.json"
```
