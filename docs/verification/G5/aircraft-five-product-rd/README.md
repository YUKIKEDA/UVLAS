# 主翼16区間で変換の作成と評価に同じ補間の積を使う

[前回](../aircraft-five-precision-rd/README.md)は、変換を作る際に展開済みの多項式を使い、物質点で補間を計算するときだけ積の形に替えた。[今回の計画](protocol.md)では主翼の全80区画で、準備と評価の両方に次の形を用いた。$p$ は翼幅方向が4、翼弦方向が6である。各方向の座標を $x$ とする。

$$
L_i(x)=\prod_{0\le j\le p,\ j\ne i}\frac{p x-j}{i-j}
$$

[補間の検査](reproduction-plan.md)では4次までと6次までの単項式をそれぞれ[39点と41点](reproduction.json)で再現した。絶対差は値で最大5.55e−16、導関数で最大1.78e−14だった。中央の節点を外すと、定数1の再現で絶対差1を検出した。拘束、接着面、PGと補助場の列は変えていない。

## 同じ方向を比べているか

[前の変換](../aircraft-five-pg-first-rd/README.md)と[今回の変換](prepare.json)のそれぞれで最も弱い方向を取り出した。ともに今回の16点の圧縮後の質量を使って正規化すると、[内積の絶対値](angle.json)は0.999999999999919で、向きをそろえた差のノルムは4.02e−7だった。

[第2区間での追加検査](second-strip-plan.md)では、前回と同じ方法で評価時だけ仮数64ビットの拡張精度にした。[16点](16-extended.json)での区間内の作用のノルムは1.45e−8、[18点](18-extended.json)では1.43e−8となった。変換の作成時にも積の形を使うと、補間式を評価時だけ変えた前回の約2.35e−7からは減ったものの、どちらも1e−8を上回った。

## 主翼全体の作用

| 単位行列の作用からの相対ノルム差 | 余弦 | 最も弱い方向 | 翼端側の境界の末尾 |
|---|---:|---:|---:|
| [物質点、16点](main16.json) | 2.24e−9 | 2.62e−8 | 2.11e−10 |
| [物質点、18点](main18.json) | 2.26e−9 | 2.66e−8 | 2.12e−10 |
| [圧縮後、16点](operator16.json) | 1.67e−9 | 1.73e−8 | 1.16e−10 |
| [圧縮後、18点](operator18.json) | 2.32e−9 | 3.29e−8 | 2.33e−10 |

**最も弱い方向は4通りとも1e−8を超えた。** 内積は各9組とも基準内だった。物質点では、以前の18点での8.34e−8からは減ったが、16点での2.43e−8からは増えた。積で補間するだけでは変換の精度が不足する。前桁と縦材内部は動かしていない。全機の格納量と動的な応答は今回の判定に含めず、製品採用は保留する。

## 再実行

前のPG先行変換と同じLinux環境と出力先を使った。区間因子の生成は4区間ずつ8過程に分け、最長61.22秒、最大常駐量830,128 KiBだった。物質点の検査は16点と18点を並行して行い、それぞれ59.86秒と78.69秒かかった。

~~~sh
sha256sum --check SHA256SUMS
export assembly build strip common whole retain PGFIRST
export PRODUCT="$(mktemp -d)"
bash run.sh
for n in 16 18; do
    for kind in double extended; do cmp "$n-$kind.json" "$PRODUCT/second/$n-$kind.json"; done
    for action in main operator; do cmp "$action$n.json" "$PRODUCT/check$n/$action.json"; done
done
cmp prepare.json "$PRODUCT/pg/prepare.json"
for key in angle reproduction; do cmp "$key.json" "$PRODUCT/$key.json"; done
~~~
