# 直交接合で反力の比較に進めない8条件

[これまでの記録](../pg-flat-joint-response.md)で連立求解と反力まで照合したのは18条件中10条件である。残る8条件では、反力のどの成分に差が出るかはまだ分からない。[常設試験](../../../../tests/structure/pg_flat_joint_response_test.cpp)の `verify` は、8条件とも `Check::Assembly` で拘束の作用と転置を照合して戻る。`Check::Response` に切り替えても、面内分割 $n$ と層数 $L$ の条件で荷重作成前に停止する。これは試験側の制限である。

## 枝の先端で積分した荷重

[切り出した試験](probe.cpp)で、枝の各層の配置と基底を製品で準備した。先端面の分布荷重を既存の試験と同じ方法で基底ごとに積分し、並進と参照座標を掛けて合力と原点まわりのモーメントを求めた。照合には先端面の図心を使った。厚さを $h$ m とすると、各層に働く力は $+x$ 方向に $1/L$ N、図心の $y,z$ 座標は $1/10,(1+h)/2$ m である。したがって各層の $M_y,M_z$ はそれぞれ $(1+h)/(2L),-1/(10L)$ N m となる。

| $n$ | $L$ | 厚さ (m) | 各厚さで有理数が一致した項目数 |
|---:|---:|---|---:|
| 2 | 4 | 0.05、0.1 | 12 |
| 4 | 1 | 0.05、0.1 | 3 |
| 4 | 2 | 0.05、0.1 | 6 |
| 4 | 4 | 0.05、0.1 | 12 |

全22層で3成分ずつ、計66項目が一致した。全層の合計は $F_x=1$ N、$M_y=0.525$ または $0.55$ N m、$M_z=-0.1$ N m となる。$n=2,L=4,h=0.05$ で `moment_z -=` を `moment_z +=` に変えると、最初の層で力と $M_y$ は一致し、$M_z$ は期待値 $-1/40$ に対して $+1/40$ N m となり失敗した。

## 反力までの残作業

- $n=2,L=4$ では、現在の試験が期待する独立行数261は1層の値である。4層の独立行数と消去に必要な記憶量を測り、既知の1層・2層の値と分けて検証する。
- $n=4$ の1層では、既存の診断で独立行を545行選んだ。2層と4層には同じ値を仮定できない。まず1層の両厚さで行と因子の数を再現し、多層で同じ手順を使えるかを決める。
- 各条件で連立求解に到達してから、元の拘束行に戻した反力の合力3成分、モーメント3成分、拘束仕事を照合する。荷重の一致だけでは支持部と接合部の反力を保証できない。

## 再現

Linux x86-64、GCC 14.2 Release で試験を別にコンパイルし、既存のライブラリにリンクした。以下は `213a94e07` の作業用複製に試験を追加して同じ8条件を実行する手順である。記録のディレクトリを `HERE`、複製のルートを `COPY` とする。

```bash
cd "$COPY"
cp "$HERE/probe.cpp" tests/structure/pg_joint_tip_probe.cpp
printf '\ntarget_sources(uvlas_test_structure_pg_joint_fold PRIVATE structure/pg_joint_tip_probe.cpp)\n' >> tests/CMakeLists.txt
cmake --preset linux-release
cmake --build --preset linux-release --target uvlas_test_structure_pg_joint_fold -j2
out/build/linux-release/tests/uvlas_test_structure_pg_joint_fold 'Load *' --rng-seed 19
```
