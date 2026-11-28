# 平面シェルの非アフィン試行と積分モーメント

[静的 Case の契約](../../../specs/structure/pg-flat-static-equilibrium-contract.md)に用いる独立検証を記す。Python の `Fraction` で、固定厚と層内一定の StVK を評価した。

## 厚さの必要次数

全厚2.54 mm、長さ2 m、Young率200 GPa、Poisson比0の矩形で、軸変位を $u_Y=a Ls\zeta^2$ とした。$a=127/10^6$、$s\in[0,1]$、$\zeta\in[-1,1]$。固定端では変位が零、$\det F=1+a\zeta^2$ は全域で正である。

独立に展開すると Green ひずみエネルギーに厚さ8次の項が生じた。面内を解析積分して厚さだけを比べたとき、3点 Simpson 則ではエネルギーの相対差が1.875873%だった。正の有理数則は0〜9次のモーメントに厳密に一致し、エネルギーも解析積分と一致した。 [厚さ積分の対照](trial_quadrature.py)

## エネルギー、元力、接線

別の対照では、回転・並進した矩形を幅の異なる二つの区画を各2三角形に分け、幅の異なる2層で積分した。Poisson比は2/7。4形状の元 Cartesian 12列を使い、三つの非アフィン試行で正の変形を確かめた。

三角形のモーメントで評価したエネルギー、元力12成分、接線作用12成分は、Cartesian 座標で Green ひずみの不変量を微分した別計算と有理値で一致した。エネルギーが四次となる方向に沿った5点の厳密な差分でも二つの変分が一致した。層の分割と接線の双対性を照合した。接線応力作用から幾何項 $HS$ を除くと、三試行の各12成分で参照から外れた。対照で保持した係数の整数幅は最大134ビットだった。 [作用の独立検算](moment_witness.py)

## 求積の構成と再現

二進有理節点と補間重みを使い、0次から指定次数までの全モーメントを厳密に照合した。面内次数36と Duffy 変換後の次数37には37点と38点の正の則を得た。厚さ次数8には9点の正の則を得た。面内の重みの整数幅は最大820ビットだった。二つの面内の則と厚さ則を別々に使って Duffy 則の6,327個のモーメントを求め、すべて連続積分と照合した。係数の次数包絡からエネルギー、元力、接線一方向に必要な積の上限を求めた。 [モーメントと作業量の検算](support_and_rule.py) [正の有理数則の検算](positive_rational_rules.py)

以下の4本を Python 3.12 の標準ライブラリで実行する。通常実行と `-O` の出力がそれぞれ一致した。作用の対照出力の SHA-256 は `26c23a9dc22d58014b4510cfd56e4b63e159bbabf5218c1ca1f922e6f2903994`、作業量の対照出力は `307eacb4fc6b1e4a6de0ea1bba5b6e81441c9b7a0a0282bd976b9bea7efe967b`。

```bash
python3 -B docs/verification/IM-02/pg-flat-static-equilibrium/trial_quadrature.py
python3 -B docs/verification/IM-02/pg-flat-static-equilibrium/moment_witness.py
python3 -B docs/verification/IM-02/pg-flat-static-equilibrium/positive_rational_rules.py
python3 -B docs/verification/IM-02/pg-flat-static-equilibrium/support_and_rule.py
```

製品では、参照 seed から求めた変位・元自由行の残差・拘束反力を三つの Case 入力経路で比較する。三つの経路の結果は、独立な軸伸長の式と FEM の不確かさを含む受入幅で照合する。有限則と連続積分の誤差を分け、反力は同じ受理状態で求める。固有対はその平衡を次の入力に使う。

## 無荷重の参照平衡

手入力 Case の全厚側面に零の牽引力を指定する。参照 seed から元接線を組み立て、固定チャートで縮約し、疎 LLT で補正を求める。全元座標が参照値と厳密に一致し、補正、世界座標の点変位3成分、指定原点回りの支持レンチ6成分が零であることを確認する。同じ平衡から元接線と縮約疎行列を取得する。

この検証では Newton の相対許容差を零に設定する。疎 LLT の資源上限には、次数384までの全要素が非零の場合に製品の見積式が返す 151,191,552 バイトを指定する。荷重を与えた三経路と独立参照との照合は、上記の受入条件に従う。

```bash
cmake --preset linux-release -DUVLAS_VERIFY_FLAT_EQUILIBRIUM_SEED=ON
cmake --build --preset linux-release --target uvlas_test_coupling_case_pg_flat_quadrature
ctest --preset linux-release -R '^coupling.case_pg_flat_equilibrium_seed$' --output-on-failure
```

### 参照配置に近い載荷試行の向き

三角柱で、変形勾配と単位行列の差を成分ごとに囲う。標準座標の単項式を同次数のBernstein基底に移した係数は0以上1以下である。したがって各成分の絶対係数和で、変形勾配のBernstein係数を囲える。積の係数は同じ総次数における係数積の凸結合である。単位行列との差を各成分で1/4以下に囲えた場合、行列式の各Bernstein係数の下限は $(3/4)^3-3(5/4)(1/4)^2-2(1/4)^3=5/32$。この下限を得られない場合は、行列式を展開して検査する。

保存したR-05の載荷配置と、その配置に認定済みの補正を加えた候補で、それぞれ2体積を再評価した。従来の行列式展開と成分ごとの包絡は、同じ4体積を区分なしで認定した。GCC 14 Releaseで、向き判定だけの実測は従来が1体積32.3〜37.1秒、変更案が4.5〜9.3ミリ秒だった。課金演算数は各約123万〜138万回から4,959〜5,117回に減った。Linux perfはこの環境の権限設定で採取できず、この値は関数の前後で計測した。

独立対照の行列式 $1-(u^9w^2/4)^3$ は全域で $63/64$ 以上で、500演算の上限内で認定した。変更経路を外した版はこの上限で失敗した。同じ多項式の振幅を1にして頂点で零となる例は拒否した。Linux Releaseで `structure.pg_flat_orientation` と `coupling.case_pg_flat_quadrature` を通過した。

## R-05の3入力経路

パラメトリック・認証済みGmsh・認証済みNastranで、同じ矩形、固定支持、全厚側面の一定牽引を準備する。各Caseと観測参照のダイジェスト、独立した変位・レンチの式は[検証入力](../../../../tests/io/fixtures/r05-dead-traction-v1/README.md)に記載した。GCC 14 Releaseで、Caseが指定する参照配置から開始した3経路が平衡を確定した。変位3成分と支持レンチ6成分を、Caseの許容値と独立式に基づく試験の固定幅で照合した。試験はパラメトリックで51件、Gmsh・Nastranで各52件のアサーションを通過した。

保存候補から平衡を確定する診断でも、3経路で全8体積の応力が解析解と一致した。総質量79.756 kgと仮想場 `Y-2` の慣性仕事 $39878/375$ kg m²は、参照体積上の独立積分と厳密に一致した。応力と質量の比較には同じ確定済みのチャートとモデルを使う。

固有対の抽出では `PrecisionUnresolved` が残る。パラメトリック経路の診断では、接線・質量の丸め包絡を加える前の固有残差上界は $1.378\times10^{-9}$、試験の要求は $10^{-12}$ だった。独立参照の第1軸モードは631.867089 Hz。確定後の固有振動数・先端変位・全固有残差の照合を統合試験で続ける。


216次の中心行列に対する独立検算では、既存候補の最大残差成分を有理数で計算し、無次元値 $1.365\times10^{-9}$ を得た。同じ行列を192ビットで解いてから実際の返却語へ丸め、全列の元残差を別の区間計算で包絡した。Binary64の上界は $3.72\times10^{-11}$、TwoWordは $1.46\times10^{-27}$ だった。中心行列に対する比較であり、元の接線半径と整合質量の有理値を含む製品認定は残る。

```bash
cmake --preset linux-release -DUVLAS_VERIFY_R05_DEAD_TRACTION=ON
cmake --build --preset linux-release --target uvlas_test_io_external_shell_cross_format
ctest --preset linux-release -R '^io\.r05_dead_traction\.' --output-on-failure
```
