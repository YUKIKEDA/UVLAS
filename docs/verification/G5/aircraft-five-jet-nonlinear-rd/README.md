# 線形応答の位置での外板の内力と接線

[重力と圧力による線形応答](../aircraft-five-jet-gravity-rd/README.md)を仮の現在配置とした。尾翼の線形応答では翼端が約52 mm動く。この位置で変形勾配の二次項も含めて求めた外板のひずみエネルギーは75.46 Jだった。線形解をそのまま非線形平衡の解としては使えない。

## 何を比較したか

[主翼](shell.py)では外板の変位に、接着した前桁の有限回転と偏心による変位を加えた。[尾翼](tail_shell.py)では外板のPG変位を使った。外板の厚さは主翼1 mm、尾翼0.6 mmである。両翼とも[各層の材料軸](material.py)で、変位勾配を $G$、変形勾配を $F=I+G$、第2 Piola–Kirchhoff応力を $S$ として次の量を計算した。

$$
E=\\tfrac12(G+G^\\mathsf T+G^\\mathsf T G),\\qquad
P=FS,\\qquad D_dP=(D_dF)S+F(D_dS).
$$

方向 $d$ は[圧力の試験](../aircraft-five-jet-pressure-rd/README.md)と同じ重力だけの線形応答とした。前桁の節点への作用には、回転と外板の位置を結ぶ変換の二階微分も含めた。

照合側は $E=(F^\\mathsf TF-I)/2$ と材料のコンプライアンスの逆行列から内力を求め、虚数方向の増分1e−25で接線とエネルギーの方向微分を求めた。形状、材料軸、求積、節点の補間と拘束を両側で共有する。独立した離散化との比較ではない。

## 指定した方向での検査

[比較結果](result.json)は照合側のノルムを分母とした相対差である。右の2列は接線の項を省いたときの値である。

| 外板から作用を受ける成分 | 内力 | 接線 | 幾何接線を省略 | 回転の二階微分を省略 |
|---|---:|---:|---:|---:|
| 主翼全61,623成分 | 4.15e−10 | 5.65e−13 | 0.00580 | 0.00358 |
| うち前桁の節点96成分 | 4.17e−10 | 5.67e−13 | 0.00582 | 0.00360 |
| うちPGと補助場61,527成分 | 4.59e−11 | 2.80e−13 | 0.00337 | 対象外 |
| 尾翼14,886成分 | 1.27e−15 | 2.91e−16 | 0.0643 | 対象外 |

| 外板 | 面内点数 | 変形勾配の行列式の最小値 | ひずみエネルギー、J | 仮想仕事、J | エネルギーの方向微分との相対差 |
|---|---:|---:|---:|---:|---:|
| 主翼 | 410,624 | 0.999919 | 0.002366 | 0.003938 | 5.65e−12 |
| 尾翼 | 143,360 | 0.999599 | 75.46 | 146.35 | 2.74e−14 |

全8層で各層7点を使った。[事前の目標](protocol.md)の1e−8以下を満たした。基準配置の外板の剛性に線形応答を掛けた値と、今回の内力との相対差は主翼0.787、尾翼1.00だった。特に尾翼では一般化力のノルムが線形の6.24e−5から335に変わった。ここでの値は仮の配置での評価であり、変形後の平衡や材料の適用範囲を保証しない。前桁本体と縦材の内力、重力の更新、全体の残差と接線による反復は別途必要となる。

## 再実行

前回と同じLinux環境で主翼3プロセス、尾翼1プロセス、各BLAS 1スレッドで計算した。主翼の最長のプロセスは62.02秒、尾翼は48.37秒、1プロセスの最大常駐量は229,836 KiBだった。これらは内力、1方向の接線と照合の時間であり、行列を組み立てる時間を含まない。

~~~sh
sha256sum --check SHA256SUMS
export PRODUCT POWER GEOMETRY assembly build strip common whole retain JETS JET_BOND JET_SPAR JET_WEB JET_TAIL JET_PART JET_MOMENT JET_AXIS JET_SPAN JET_REUSE JET_BORDER JET_INNER JET_JUNCTION JET_FRONT JET_GRAVITY JET_RESIDUAL JET_PRESSURE
export JET_NONLINEAR="$(mktemp -d)"
bash wing.sh & pid=$!
bash tail.sh
wait "$pid"
source environment.sh
python -B assess.py 16 extended > "$JET_NONLINEAR/result.json"
cmp result.json "$JET_NONLINEAR/result.json"
~~~
