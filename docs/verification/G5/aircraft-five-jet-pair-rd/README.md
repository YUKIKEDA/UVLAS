# 尾翼の荷重を1/32倍にした段階で力が釣り合った

重力と現在の実上面の圧縮側10 Paの法線圧力を、ともに1/32倍にした。[前回の変位](../aircraft-five-jet-direct-rd/README.md)から尾翼の全14,886成分を1回だけ補正した。**元の式を直接積分した残差のノルムは、現在の外力のノルムの4.22e−22になった。** [今回の目標](protocol.md)は1e−10以下である。続いてこの位置で接線を更新し、荷重を1/16倍にした段階の予測変位を求めた。1/16倍の釣合いと全荷重での変位はまだ確認していない。

## 補正と次の段階の予測

[演算](kernel.cpp)では倍精度の上位語と下位語に値を分けた。和の丸めによる残りを足し戻し、積では積和演算で上位語の積の丸めを補った。[直接積分](paired.py)では、変位係数から物質点の変位勾配への変換、ひずみ、応力、節点への集計、外力との差まで二語で保った。固定した求積点、基底、材料、幾何、重力は前回の倍精度の値を使う。判定のためのノルムは仮数64ビットで求めた。

[線形方程式](balance_pair.py)の接線は変位を倍精度に丸めた位置で作った。線形残差の分母はそれぞれの右辺のノルムである。1/32倍では線形残差が4.13e−13で、補正の倍率は1だった。1/16倍への増分の右辺は、釣り合った点での荷重倍率の微分に1/32を掛けたものである。線形残差は3.72e−6から1回の反復改良で4.69e−14になった。

## 変位の保持と環境の違い

[初回](first.json)と[従来の環境での試験](result.json)の両方で、補正後の変位を仮数64ビットに丸めると、同じ二語の演算でも力の残差は目標を超えた。[再確認の計画](repeat-plan.md)に従い、判定には従来の環境を使った。

| Python、NumPy、SciPy | 出発点の残差 | 補正後の残差 | 変位を丸めた後の残差 |
|---|---:|---:|---:|
| 3.12、2.3.5、1.16.3 | 2.70e−9 | 1.60e−21 | 1.07e−10 |
| 3.11.18、1.26.4、1.13.1 | 6.45e−10 | 4.22e−22 | 1.06e−10 |

[実上面143,360点](observations.json)の変位の最大値は1.662 mmだった。補正による変位の変化は最大1.63e−19 m、両環境の解の差は最大2.54e−19 m、仮数64ビットに丸めた影響は最大5.13e−23 mだった。差を二語で求めてから実上面に写した。力の残差が小さくなっても、幾何、求積、変位そのものに同じ桁数の精度があるとはいえない。主翼、全機の平衡と製品への採用はG5で引き続き調べる。

Linux、GCC 14、最大4区間を並行して計算し、各BLASは1スレッドとした。プロセスの経過時間は初回が132.30秒、従来の環境が124.05秒だった。1プロセスの最大常駐量はそれぞれ329,220 KiBと318,724 KiBだった。補正前の積分から予測、丸め後の再積分までを含み、ビルドと実上面の観測を除く。

[別プロセスでの計算](crosscheck.json)では、前回の積分で同じ出発点の残差1.07e−9を再現した。二語での積分との差を外力のノルムで割ると、残差は8.72e−10、外力は3.86e−19だった。保存した補正後の位置でも二語での残差4.22e−22を再現した。後者は同じ手順の再実行であり、力の独立照合は次の継続試験で行う。

## 再実行

前回と同じLinux環境で、直前までの計算で保存した配列を使う。

~~~sh
sha256sum --check SHA256SUMS
export PRODUCT POWER GEOMETRY assembly build strip common whole retain JETS JET_BOND JET_SPAR JET_WEB JET_TAIL JET_PART JET_MOMENT JET_AXIS JET_SPAN JET_REUSE JET_BORDER JET_INNER JET_JUNCTION JET_FRONT JET_GRAVITY JET_RESIDUAL JET_PRESSURE JET_NONLINEAR JET_VERTICAL JET_BALANCE
export JET_NEWTON="$(mktemp -d)"
export JET_PARENT JET_PREDICT JET_REDUCE JET_DIRECT JET_FIRST="$(mktemp -d)" JET_PAIR="$(mktemp -d)"
# 初回の環境で実行する。
JET_PAIR="$JET_FIRST" bash run.sh
# 従来の環境に切り替える。
bash run.sh
source environment.sh
python -B crosscheck.py 16 extended > "$JET_PAIR/crosscheck.json"
python -B observe.py 16 extended > "$JET_PAIR/observations.json"
cmp crosscheck.json "$JET_PAIR/crosscheck.json"
cmp observations.json "$JET_PAIR/observations.json"
~~~
