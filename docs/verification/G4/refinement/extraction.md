# 6 m/sで抽出数を増やしたときの全6組の照合

[単点診断](../extraction-range.md)で使った基準の Case と抽出数4の Case を、
同じビルドの CLI で別々に実行し、第1世代の保存記録を使う。
要求数1で得た共役な2候補を、抽出数4で得た4候補のうち
2候補ずつから作る全6組と比べる。時間刻みはどちらも0.25秒、後流は2行である。
再開には元の Case が必要である。

[照合プログラム](check_extraction.py)はそれぞれの Case と SI 条件の SHA-256、
実行環境、試行番号、平衡枝、風速、刻みと候補数を確かめる。
[復元結果](restore.cpp)の候補番号は元の4候補の中でゼロから数える。
各組の2対2の比較を全て検査し、同じ候補どうしの比較が別の組に現れたときも結果が一致することを確かめる。
組の順序を対応の根拠にはしない。

## 共役関係と部分空間角

[乗数の共役](../conjugates.md)に加えて、右固有ベクトルの908成分を二語から復元する。
一方の絶対値が最大の成分を使い、その複素共役から他方への倍率を有理数で求めて全成分を照合する。
異なる共役対から1候補ずつ選んだ組でも比較を行う。

変位を列とする複素行列を $X,Y$、同一の質量作用を $M$ とする。
保存した変位と質量作用の値から、$A=X^*MX$、$B=Y^*MY$、$C=X^*MY$ を計算する。
両側の列が独立であることを確かめ、最大主角の余弦の二乗を次の式の小さい方の根として求める。

$$
D x^2-T x+E=0,\qquad D=\det A\det B,\qquad
T=\operatorname{tr}(\operatorname{adj}(B) C^* \operatorname{adj}(A) C),\qquad
E=|\det C|^2 .
$$

1 rad の上限との比較には、余弦の交代級数を40次と42次で打ち切った値を使う。
両方を二乗し、小さい方の根との大小を二次式の値と傾きから有理数で確かめる。
判定が定まらなければ照合を止める。表示用の角度は十進200桁で別に計算する。

[既存の照合処理](check_refinement.py)を使い、全8通りの候補の組み合わせについて、
変位の質量内積、力とモーメントの MAC と複素伝達係数、同じ時間刻みでの成長率差と位相差を再計算する。
同じ保存値を使った比較処理の検査であり、構造の質量行列や元の固有対を独立に計算し直したものではない。
部分空間角が上限内でも、対応の一意性、物理モードの適格性や探索域の被覆は保証しない。

## 実行方法

`reference` と `count` にそれぞれの Case、SI 条件と保存記録を置く。
保存時の版のライブラリを使い、[取り出し](export.cpp)と[復元](restore.cpp)のプログラムをビルドする。
`scripts` にはこの文書のディレクトリを指定する。

~~~sh
./export reference checkpoint-1 --extraction >reference-1.json
./export count checkpoint-1 --extraction >count-1.json
./restore reference checkpoint-1 count --count >subsets-1.json
python3 -B "$scripts/check_extraction.py" reference-1.json count-1.json subsets-1.json
python3 -B "$scripts/test_extraction.py" reference-1.json count-1.json subsets-1.json
~~~

探索空間だけを16から24に増やした場合は、候補が2個ずつなので部分集合を選ばず比較する。
次の手順では `space` に変更後の Case と SI 条件、保存記録を置く。

~~~sh
./export space checkpoint-1 --extraction >space-1.json
./restore reference checkpoint-1 space --space >space-1-sets.json
python3 -B "$scripts/check_extraction.py" reference-1.json space-1.json space-1-sets.json --space
python3 -B "$scripts/test_extraction.py" reference-1.json space-1.json space-1-sets.json --space
~~~

第2、第3世代でも、両側の世代をそろえて最後の受理点を比較する。
`--space` では復元結果に共役関係の表示がないため、個別の保存記録から両側の乗数と右固有方向の共役関係を確かめる。

## 合成した候補での検査

[再開試験](../../../../core/io/test_static_plate.cpp)の `save_two_point_session` で
`solve-flutter-archive-base-free-zero` と `solve-flutter-archive-count-free-zero` の第2世代までを用意した。
初回の保存に使った版と取り出しに使った版が異なるため、通常の復元は実行環境の照合で停止した。
そこで、取り出しと同じ `3cf56b86` のライブラリで同じ合成入力を再実行した。
両側とも平衡2件、固有対と正則性2件、キュー、臨界区間の計6ファイルは、初回の記録とバイト単位で一致した。

~~~sh
./export base checkpoint-2 --extraction >base.json
./export count checkpoint-2 --extraction >count.json
./restore base checkpoint-2 count --count >sets.json
python3 -B "$scripts/check_extraction.py" base.json count.json sets.json --manufactured
python3 -B "$scripts/test_extraction.py" base.json count.json sets.json --manufactured
~~~

初回の `sets.json` の全6組、候補の組み合わせ延べ24通りで、復元結果と別計算が一致した。
添字2と3の共役対だけが最大主角0で、添字0と1の共役対と、共役対を混ぜた4組の最大主角は
$\pi/2$ となった。位相差がちょうど $\pi$ のときは、周回数と周波数を確定せず、成長率の差だけを検査する。
[試験](test_extraction.py)では共役の判定、添字、角度、荷重、位相、成長率など336通りの改変を検出した。
この結果は合成した候補に限る。

## 風速を変えたときの照合

[風速間の検査](check_extraction_edges.py)では、6→7 m/sと7→8 m/sを別々に調べる。
共役対ごとに一方の変位の実部と虚部を並べる。抽出数4なら、2対から作る4列全体が張る空間を比較する。
風速を変える前後の列をそれぞれ $X,Y$、質量行列を $M$ として、次の行列を有理数で作る。

$$
A=X^T M X,\quad B=Y^T M Y,\quad C=X^T M Y.
$$

$A,B$ の正定値性を確認し、$C^T A^{-1} C-tB$ の正定値性を消去時のピボットの符号で調べる。
$t$ に $\cos^2(1)$ の上界を入れて正定値なら、最大主角は1ラジアン未満である。
下界でも正定値でなければ上限超過とし、上下界で判定が変われば検査を止める。
変位の群が一つになる条件で、親と子の全候補の力とモーメントも照合する。

~~~sh
python3 -B "$scripts/check_extraction_edges.py" base.json --manufactured
python3 -B "$scripts/check_extraction_edges.py" count.json --manufactured
python3 -B "$scripts/test_extraction_edges.py" base.json count.json
~~~

合成試験の6→7 m/sでは、2候補側の4通りと4候補側の16通りが一致した。
[検査側の試験](test_extraction_edges.py)では列の入替え、1列だけの回転、従属列を確認し、
保存した試行の親、世代、候補番号、主角の判定、荷重などを変えた54例を拒否した。

[復元後の比較](../../../../core/io/flutter_refinement.cpp)は、抽出数を変えた場合と探索空間だけを広げた場合に、
各風速の候補の組を選び、同一分枝の親から子へ追う。選んだ組の添字には元の候補番号を使う。
合成試験の乗数は純虚数で、親子の各4組から選べる16通りのうち、4か所全てで虚部の符号がそろう2通りだけ
位相の周回数を一意に決められる。他の14通りには位相差がちょうど $\pi$ の辺がある。
この場合も変位の群と荷重の比較は残す。
