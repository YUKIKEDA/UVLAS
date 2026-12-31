# 尾翼の1/32倍の釣合いから2次まで予測すると初期残差が約16分の1になった

[1次の予測で棄却した荷重段階](../aircraft-five-jet-chain-rd/continuation.md)について、[同じ親の接線](protocol.md)から変位増分の2次の項を求めた。荷重は重力と現在の実上面全面の圧縮側10 Paの法線圧力である。両方を1/32倍から1/16倍に増やした。

[結果](result.json)では、元の式の残差のノルムを各位置の外力のノルムで割ると、1次予測は91,533、2次予測は5,740だった。比は0.0627となり、**予測位置での残差は減った。** それでも釣合いの目標1e−10を大きく超えている。予測の改善だけから補正の回数や時間が減るとは判断できない。

[計算](curve.py)では、前回保存した親の接線に対して右辺を変えてもう一度解いた。2次の項のノルムは1次の増分の2.93%だった。線形方程式の残差のノルムを右辺のノルムで割ると6.37e−13であり、目標1e−12を満たした。2次予測の変形勾配の行列式の最小値は0.999976、面の向きを表す内積の最小値は1.000077だった。

Linux、Python 3.11.18、NumPy 1.26.4、SciPy 1.13.1を使用した。BLASは1スレッド。1プロセスの経過時間は214.57秒で、最大常駐量は297,120 KiBだった。親、1次予測、逆方向、2次予測の4回の積分と線形求解を含む。親での接線の作成は含まない。1次の試験は4区間を並行に計算したため、実行時間を直接比較していない。

## 再実行

前回と同じLinux環境で、直前までの計算で保存した配列を使う。

~~~sh
sha256sum --check SHA256SUMS
export PRODUCT POWER GEOMETRY assembly build strip common whole retain JETS JET_BOND JET_SPAR JET_WEB JET_TAIL JET_PART JET_MOMENT JET_AXIS JET_SPAN JET_REUSE JET_BORDER JET_INNER JET_JUNCTION JET_FRONT JET_GRAVITY JET_RESIDUAL JET_PRESSURE JET_NONLINEAR JET_VERTICAL JET_BALANCE
export JET_NEWTON="$(mktemp -d)"
export JET_PARENT JET_PREDICT JET_REDUCE JET_DIRECT JET_PAIR JET_CURVE="$(mktemp -d)"
bash run.sh
cmp result.json "$JET_CURVE/result.json"
~~~
