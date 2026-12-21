# S09　片持ち板の自由端に分布荷重を与えたときの曲げ

**自由端中央の下向き変位はUVLASで23.8466 µm、Chronoの4×4要素で23.4741 µmだった。** UVLASの格子を固定してChronoを32×32要素まで細かくすると、相対差は1.587%から0.0244%まで下がった。両者とも固定端の反力が外力と釣り合った。

## 同じ荷重と観測点を作る

[引張試験](../chrono-axial/report.md)の1 m角、厚さ0.02 mの平板を使った。ヤング率200 Pa、ポアソン比0、密度5 kg/m³、重力なし。$x=0$ の端面全体を固定した。[比較計画](../../../plans/solver-comparison-structure.md)の分布荷重案を採用した。文献の隅への集中荷重とは別の問題である。

[Case](case.json)では $x=1$ の端面全体に参照面積あたり $-2^{-21}$ Pa の世界 $z$ 方向荷重を与えた。[Chrono](chrono_bend.py)では端の形状関数を積分し、分割数を $N$ として両隅に全荷重の $1/(2N)$ ずつ、内側の節点に $1/N$ ずつを与えた。厚さ方向の一次モーメントはゼロである。合力は $-9.5367431640625\times10^{-9}$ N、作用点は参照配置で $(1,0.5,0)$ m。両方でこの物質点の変位を観測した。

## 変位と反力

[UVLASのCSV](results/observations.csv)の上位語と下位語を有理数で足し、二進指数を適用した。[比較表](comparison.txt)では各成分について中心値の差の絶対値にUVLASの半径を足した。次の相対差は $|u_{z,\mathrm{UVLAS}}-u_{z,\mathrm{Chrono}}|/|u_{z,\mathrm{Chrono}}|$ で、中心値を使った。

| Chronoの格子 | 下向き変位 (µm) | UVLASとの差 (µm) | 相対差 | Chronoのプロセス経過時間 (秒) |
|---|---:|---:|---:|---:|
| [2×2](n2.log) | 22.35651 | 1.490116 | 6.665% | 0.116 |
| [4×4](n4.log) | 23.47410 | 0.372529 | 1.587% | 0.123 |
| [8×8](n8.log) | 23.75349 | 0.093132 | 0.3921% | 0.136 |
| [16×16](n16.log) | 23.82334 | 0.023283 | 0.0977% | 0.190 |
| [32×32](n32.log) | 23.84081 | 0.005821 | 0.0244% | 0.611 |

5格子で $N^2$ と変位差の積は約5.96046 µmとなった。Chronoの格子に依存する差が支配的と考えられる。UVLASはPGの面内分割1のみで、連続体の解に対する誤差やUVLAS側の格子収束は未確認である。

固定端ではChronoの要素ごとに固定節点の内力と勾配に対応する力を取り出した。原点 $(2,1,3)$ m からの腕と節点力の外積に、厚さ勾配とその共役力の外積を加え、符号を反転して支持モーメントを求めた。[4×4の出力](n4.json)とUVLASの $F_z$ はともに約 $9.53674\times10^{-9}$ N、$M_x$ は約 $-4.76837\times10^{-9}$ N m、$M_y$ は約 $9.53674\times10^{-9}$ N m だった。

[照合](compare.py)では全5格子で反力3成分とモーメント3成分の差をそれぞれ $10^{-12}$ N、$10^{-12}$ N m 以内とした。これは[既存の平衡検査](../chrono-axial/equilibrium.py)と同じ異常検出用の閾値である。Chrono側でも変形後の荷重位置を使い、外力との釣り合いを残差停止値と同じ数値の $10^{-13}$ N、$10^{-13}$ N m で検査した。[荷重の反転](reverse.json)と[半減](half.json)では変位の符号と大きさの変化を確認し、いずれも元のUVLASとの鉛直反力差は $10^{-9}$ N を超えた。

## 計測の範囲

[UVLASの実行](uvlas.log)は282.737秒。Linux x86-64、[GCC 14.2 Releaseの既存ビルド](results/provenance.json)で、入力取得、SI変換、準備、非線形静解析、結果確定を含む。反復予算は4、許容時間は7,200秒、メモリ上限は1 TiBで、R-05の制限下での実行ではない。比較用の変位参照にはChronoの4×4の値を使った。CLIの[正常終了](results/status.json)はこの参照との数値的一致を意味しない。

Chrono 10.0.0の表の時間はPython起動、モデル構築、非線形静解析、反力の回収、JSON出力を含む。ANCF 3423、SparseLU、最大40反復、残差停止値 $10^{-13}$ を指定した。両コードとも1スレッド指定で、異なる時点に他の作業と並行して1回ずつ測った。処理内容と自由度が異なるため、速度倍率や各工程の寄与は判定しない。S10で両コードの格子を変え、S22で準備と求解を分けて調べる。

## 再現

保存値だけを確認する場合はこのディレクトリで `python3 -B compare.py .` を実行する。計算し直す場合は[引張試験の手順](../chrono-axial/report.md)でPyChronoを用意し、リポジトリ直下で次を実行する。`UVLAS_BIN` は実行ファイルの絶対パスとする。

```bash
set -eu
root=$PWD
dir=$root/docs/verification/IM-02/chrono-bending
work=$(mktemp -d)
cd "$dir/../chrono-axial"
source activate
cd "$work"
for n in 2 4 8 16 32; do
    time python3 -B "$dir/chrono_bend.py" -1/2097152 "n$n.json" "$n"
done
python3 -B "$dir/chrono_bend.py" 1/2097152 reverse.json 4
python3 -B "$dir/chrono_bend.py" -1/4194304 half.json 4
python3 -B "$dir/make.py" "$root"
cmp "$dir/case.json" case.json
time "$UVLAS_BIN" run "$work/case.json" --si-requirements "$work/requirements.json"
python3 -B "$dir/compare.py" .
```
