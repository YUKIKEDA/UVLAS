# 尾翼の変位の保持と内力の演算が残差に及ぼす影響

[荷重倍率1/32の終点](../aircraft-five-jet-reduce-rd/README.md)で元の式を直接積分し、同じ倍率のままさらに3回補正した。**最終試行での非線形残差の比は拡張精度で1.07e−9、変位を倍精度に丸めると2.09e−7、演算も倍精度に戻すと1.83e−6だった。** 力の釣合いの目標1e−10を超えたため、次の荷重に進める親は得られなかった。

## 直接積分と補正

[積分](actual.py)では、拘束後の変位係数から積分点の変位と勾配を求め、各層のひずみ、応力、一般化力を計算した。これらの積和と変位の保持に仮数64ビットの拡張精度を使った。基底、材料定数、幾何と求積則は前回と同じ倍精度の値を使った。変位の表現と積和の影響を調べるための試算であり、幾何や求積の精度を認定するものではない。

出発点の非線形残差は、現在の外力のノルムで割ると前回の倍精度で4.07e−5、拡張精度で4.06e−5だった。両者の残差ベクトルの差は、外力のノルムに対して2.09e−6であった。

[補正](diagnose.py)の接線行列は各試行の変位を倍精度に丸めて組み立てた。右辺には拡張精度で積分した残差を使い、線形方程式を解いた後、拡張精度での再残差から1回だけ反復改良した。線形残差の分母はその方程式の右辺のノルムである。線探索では全候補で元の式を積分し直した。

| 補正 | 線形残差 | 改良後の線形残差 | 採った倍率 | 補正後の非線形残差 |
|---|---:|---:|---:|---:|
| 1 | 1.10e−9 | 8.36e−13 | 1 | 1.35e−9 |
| 2 | 8.06e−13 | 5.22e−16 | 1/2 | 1.31e−9 |
| 3 | 3.71e−13 | 2.79e−16 | 1/2 | 1.07e−9 |

[結果](result.json)のとおり、改良後は3回とも線形残差の[目標](protocol.md)1e−12以下だった。2回目と3回目の補正は短縮する前でも変位係数のノルムの2.77e−16、1.38e−16であった。初回のような大きな残差の低下はなかった。

## 変位の丸めと演算の影響

最終試行の変位を倍精度に丸める前後で、どちらも拡張精度で元の式を評価した。残差ベクトルの差を丸める前の外力のノルムで割ると2.09e−7だった。変位を丸めたまま演算も倍精度に戻すと、さらに同じ分母に対して1.83e−6の差が生じた。変位の保持と式の評価の両方が影響している。

[実上面の143,360点](observations.json)では、最終試行で変位の大きさは最大1.66213447 mmだった。直前の試行との変位の差は最大1.66e−19 m、倍精度への丸めによる差は最大1.43e−19 mだった。これは試行間の変化を表す。変位の真値に対する誤差は未評価である。

前回と同じLinux環境で最大4区間を並行に計算した。直接積分と補正、最終の格納と演算の比較に305.15秒、1プロセスの最大常駐量は365,348 KiBを要した。実上面の観測はその後に行った。

## 再実行

前回と同じLinux環境で、直前までの計算で保存した配列を使う。

~~~sh
sha256sum --check SHA256SUMS
export PRODUCT POWER GEOMETRY assembly build strip common whole retain JETS JET_BOND JET_SPAR JET_WEB JET_TAIL JET_PART JET_MOMENT JET_AXIS JET_SPAN JET_REUSE JET_BORDER JET_INNER JET_JUNCTION JET_FRONT JET_GRAVITY JET_RESIDUAL JET_PRESSURE JET_NONLINEAR JET_VERTICAL JET_BALANCE
export JET_NEWTON="$(mktemp -d)"
export JET_PARENT JET_PREDICT JET_REDUCE JET_DIRECT="$(mktemp -d)"
bash run.sh
source environment.sh
python -B observe_direct.py 16 extended > "$JET_DIRECT/observations.json"
cmp observations.json "$JET_DIRECT/observations.json"
~~~

`$JET_DIRECT/result.json` の経過時間は実行ごとに異なる。
