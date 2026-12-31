# 尾翼の荷重1/32倍の釣合いを別の演算で確認した

[二語の補正で得た変位](../aircraft-five-jet-pair-rd/README.md)を変えずに、[別経路の積分](reference.cpp)で全7区間の内力と外力を計算した。荷重は重力と、現在の実上面全面に加える圧縮側の法線圧力10 Paで、どちらも1/32倍にした。**力の残差のノルムを外力のノルムで割ると3.91e−22であり、目標1e−10以下だった。** 補正時の二語の演算では4.22e−22だった。

[照合の手順](reference-plan.md)に従い、変位の上位語と下位語を仮数113ビットの実数に足し合わせた。[計算](verify_force.py)では区間への変換、変位勾配とひずみ、各層の応力、面積ベクトル、節点への集計をやり直した。ひずみは変形前後の計量の差から求め、積分点を足し合わせる順序も変えた。解法と共通にしたのは拘束の変換、基底、求積点、幾何、材料と重力のデータである。これらの入力の精度や、釣り合う解が一つに限られることは確認していない。

[照合結果](ref4.json)は荷重倍率の分母を128とし、分子を `step` に記録した。スクリプトが出力した残差の比を、記録時に目標と照らし合わせた。14,886成分の外力ノルムは1.95e−6、残差ノルムは7.62e−28だった。これらは拘束後の座標に対応する一般化力である。1/32倍から先の継続と最後の点の照合はG5で実行する。

Linux、GCC 14、Python 3.11.18、NumPy 1.26.4、SciPy 1.13.1で計算した。BLASは1スレッドとした。ビルドを除く1プロセスの経過時間は350.51秒、最大常駐量は158,000 KiBだった。

## 再実行

前回と同じLinux環境で、直前までの計算で保存した配列を使う。

~~~sh
sha256sum --check reference.sha256
export PRODUCT POWER GEOMETRY assembly build strip common whole retain JETS JET_BOND JET_SPAR JET_WEB JET_TAIL JET_PART JET_MOMENT JET_AXIS JET_SPAN JET_REUSE JET_BORDER JET_INNER JET_JUNCTION JET_FRONT JET_GRAVITY JET_RESIDUAL JET_PRESSURE JET_NONLINEAR JET_VERTICAL JET_BALANCE
export JET_NEWTON="$(mktemp -d)"
export JET_PARENT JET_PREDICT JET_REDUCE JET_DIRECT JET_PAIR JET_CHAIN="$(mktemp -d)"
bash reference.sh 4
cmp ref4.json "$JET_CHAIN/ref4.json"
~~~
