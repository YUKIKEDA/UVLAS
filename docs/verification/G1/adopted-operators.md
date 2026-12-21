# G1　採用式の最初の独立検証

[作業 #713](https://github.com/YUKIKEDA/UVLAS/issues/713) ｜ [設計](../../plans/solver-redesign.md) ｜ [WBS](../../plans/active-package-progress.md)

新しいライブラリはリポジトリ直下の依存定義だけを使い、旧本体をリンクしない。Linux x86-64、GCC 14.2、Boost 1.92、Catch2 3.16.1のDebug、Release、ASanとUBSanを併用した構成で各5対象を検査した。Releaseで23ケース639項目が合格した。Windowsの結果はPRのCIで判定する。

| WBS | 採用判断と照合先 | Releaseでの結果 |
|---|---|---|
| 1.1a | [SI変換](../../specs/foundation/si-precision-conversion-contract.md) の有理数の零幅判定と数量別誤差 | 4ケース96項目。500 mmと0.1 kmは厳密に表現でき、1.20 inは零幅を満たさない。両符号、同点丸め、下位語の最小非正規数、区間の最小絶対値、次元、資源境界を照合 |
| 1.2 | [SH-D01・02](../../specs/structure/main-shell-adopted-specification.md) の両方向の直接持上げ、基本場 | 3ケース256項目。n=1の全15単項式に両族の全区間・次数0〜7を適用。n=1、2、4の全84セルで混合項を含む係数と積分の持越しを独立表と有理数で照合。原列数は122、246、530 |
| 1.5 | [N4-06](../../specs/foundation/precision-contract.md) の小系の精度保持と消費 | 8ケース177項目。実・複素の元残差と上界を多倍長参照と比較。3x=1の補正、相殺、最大有限値近傍、丸め環境、投影棄却時の親状態を検査 |
| 1.7a | [大域所有](../../specs/aero/global-geometry-te-contract.md) と[追加規約](../../specs/aero/global-geometry-te-review-addendum.md) | 接続5ケース75項目、運動学3ケース35項目。三角形と四辺形の有向境界、逆向きの別名、後縁、放出時点、疎な微分と時間項、二語の速度を照合 |

## 誤りを検出できる条件

- PGの積分の持越しを消す、基本dの計量因子を外す、SIの分母が2冪かの判定を外す、後縁の束縛面数を検査しない、原残差の下位語を無視する、丸め包絡を省く、の各変更で独立試験が失敗した。
- 複素数の試験で $h=2^{-60}$ としたとき、主和と補正の両方から $2h^2$ が丸めで消える場合がある。診断値だけでは小さい残差を判定できない。誤差上界でこの項を覆うことと、一次項を先に相殺する別の例で下位語同士の積が診断値に残ることを確認した。
- 最大有限値と逆符号の小さい数の和では中間の差があふれる場合がある。絶対値の大きい方を先にするFastTwoSumで、両符号と引数順4通りを照合した。

## 費用と認定範囲

PGの完了区間ではLegendre直交性により次数k未満のモーメントが零になる。発生前のセルと併せて零の演算を省き、列の順序と個数を保った。同じLinux機でReleaseのPG試験全体を変更前、後、後、前、前、後の順で実行した。プロセス起動と独立照合を含む経過秒は変更前1.3252、1.3320、1.3390、変更後1.2894、1.2907、1.2941。製品規模の性能判定はG5で行う。

1.1はCase全項目、要求別ファイル、外部参照と両入口を扱う。1.3はアンカー補完、必須30場、階数、条件付け、全厚トレースを扱う。PGのここでの容量はセルの論理量であり、多倍長演算の一時確保を含む上限は1.3と5.2で検証する。1.7は交差・有限核、1.9は材料点写像と大域の力の受渡しを扱う。小系の精度は各消費先でも原式で再検査する。

## 再現

リポジトリ直下で実行する。既に固定版を導入した環境では、toolchainの指定をその導入先の CMAKE_PREFIX_PATH に置き換えられる。

```bash
cmake -S core -B out/operators -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_CXX_COMPILER=g++-14 \
  -DCMAKE_TOOLCHAIN_FILE="$VCPKG_ROOT/scripts/buildsystems/vcpkg.cmake"
cmake --build out/operators
ctest --test-dir out/operators --no-tests=error --output-on-failure
```

Debugは別のビルド先で構成する。サニタイザ構成はDebugに `-DCMAKE_CXX_FLAGS_DEBUG="-O1 -g1 -fsanitize=address,undefined -fno-omit-frame-pointer -fno-sanitize-recover=all"` を付ける。
