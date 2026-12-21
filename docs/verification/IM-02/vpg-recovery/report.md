# S21　凍結した曲面シェル32配置で残る応答と回復の照合

[V-PG・V-RECOVER の受入計画](../../../requirements/practical-acceptance-plan.md)と[IM-02 の担当範囲](../../../plans/pg-verification-gate-ownership.md)に従い、同じ配置、支持、荷重、材料、状態を結び付けた製品の観測を調べた。**32配置すべてで参照形状と有限則の基底を照合済みだが、載荷した平衡状態から切断面の合力とモーメントまで照合した記録は見つからなかった。** 未照合の欄は誤差や不合格件数を表さない。

## 32配置の内訳

[配置別の一覧](inventory.csv)では、原本ファイル名と0始まりの行番号をキーにした。各形状で2格子、基準厚さ $h=1/100,1/10000$ m の2種類を使う。凍結した応答参照には各配置3右辺があり、R4の84右辺とR5の12右辺を区別する。独立な体積力と全面力による比較も必要になる。

| 原本 | 形状と格子 | 配置数 | 独立な荷重について確認した範囲 |
|---|---|---:|---|
| [R4品質系列](../../../../rd/structure/main-shell/paired-geometry/records/mass-paired-quality-result.json) | 柱面・楕円・ねじれ・鞍面は2と4、混合4次面と歪んだ混合4次面は1と2 | 24 | [参照幾何](../../IM-01/pg-r4-domain-geometry.md)で局所の物理測度を照合 |
| [R4明示係数](../../../../rd/structure/main-shell/paired-geometry/records/mass-paired-coefficient-input-result.json) | 明示係数の曲面、1と2 | 4 | 同じく局所の測度まで。[別の独立荷重参照](../../../../rd/structure/main-shell/paired-geometry/records/mass-paired-body-result.json)の4例を配置数だけで対応させない |
| [R5第2版](../../../../rd/structure/main-shell/paired-geometry/records/paired-shell-r5-domain-v2-result.json) | 後退テーパ、1と2 | 4 | [体積力と全外面力](../../IM-01/pg-r5-swept-taper-reference.md)の積分で指定した場の仕事・合力を照合。求解した変位の仕事は未照合 |

[Case の再生成](../../IM-01/vpg-case-reference.md)で数える34件には、上記とは別に[二曲面の接続](../../IM-01/pg-r4-curved-interface/verification.md)が2件ある。分割は左右で1と1、1と2。元拘束を満たすことを確認済みで、載荷後の両側値は別途必要である。[有限則の32配置](../../IM-01/pg-vpg-finite-conditioning/verification.md)は全て単層なので、積層界面の両側値は[3層の材料点試験](../pg-frozen-material-probes/verification.md)などの複層対照で検査する。複層試験の合格を32配置の載荷試験に転記しない。

## 製品で不足する照合

[次の実装範囲](../../../plans/next-package-work-breakdown.md)と[構造の採用仕様5節](../../../specs/structure/structural-adopted-specification.md)を基準とした。一覧の `open` は以下の組合せが未照合、`geometry_integral` は指定場の荷重積分までを表す。

| CSV の欄 | 同じ状態で必要な比較 |
|---|---|
| physical_load、energy_mass_trace | 独立な体積力・全面力、全3Dエネルギー、整合質量、全厚トレース。製品の剛性行列と既知変位の積を独立荷重に代用しない |
| equilibrium_displacement、external_work | 支持付き原系の停留、原拘束の反力、位置・変位と全荷重仕事。受理した平衡で質量・剛性・減衰を対応させ、失敗後に受理状態を保持する |
| layer_stress_axes | 層・側・評価点と材料軸を固定し、Greenひずみ、第二・第一Piola–Kirchhoff応力、Cauchy応力を比較。弾性・粘性・合計の区別を保持 |
| modes_frequency | 平衡点の対象モードと振動数。基底の独立列数や質量の最小固有値だけでは対象固有対を確認できない |
| cut_force_moment、origin_shift | 物理切断面で第一Piola–Kirchhoff応力を積分した力3成分と現在位置によるモーメント3成分。基準点を $d$ だけ移すと $M_{o+d}=M_o-d\times F$ となる。反力への補正を行わず、切断面収支の誤差と分割を残す |
| recovery_budget | [回復の参照](../../../../rd/structure/integration/records/structural-recovery-result.json)と照合し、観測ごとに1%の数値予算と尺度を確認。[梁の断面力](../beam-section-recovery.md)の検証はシェル切断面の照合に含めない |

## 次の作業案

| ID | 先行 | 工数 | 次を割り当てるために確かめること |
|---|---|---:|---|
| S42 | S21 | 2時間 | R4の84右辺と独立荷重4例の形状、厚さ、支持、荷重の定義を対応付け、追加の独立参照が必要な配置を列挙する |
| S43 | S21 | 2時間 | R5第2版の各配置で3右辺と体積力・6面力の別、積分点、仕事と力の尺度を確定し、旧版の荷重混入を検出する |
| S44 | S42・S43 | 4時間 | 両系列の粗い格子各1件で製品の支持付き原系に独立荷重を渡す。最初に一致しない入力・作用か、同じ平衡での質量・剛性・減衰、反力、変位、仕事を記録し、残りを配置別に分ける |
| S45 | S21 | 2時間 | 各凍結記録にある対象固有対、支持、正規化と対応判定を確認し、独立参照を新たに求める配置を分ける |
| S46 | S21 | 2時間 | [回復の独立式](../../../../rd/structure/integration/experiments/check_structural_recovery.py)で層側・測度・切断面法線・基準点を特定。単層、複層、実二曲面で共用できる観測と追加すべき対照を分ける |

表の12時間には、調査で判明する追加実装や全配置の再試験は含まない。配置ごとに求積と格子を区別し、原停留 $10^{-8}$、3閾値での階数、最細1%、薄肉増幅2倍、剛性の逆条件数と質量の固有値に対する既存条件を維持する。[R5の300秒](../../../../rd/structure/main-shell/paired-geometry/records/paired-shell-r5-domain-protocol.md)は1配置の参照準備から求解・観測までを含む。

## 一覧の再生成

このディレクトリで `python3 -B inventory.py | cmp - inventory.csv` を実行する。[集計処理](inventory.py)は[有限則の認定結果](../../IM-01/pg-vpg-finite-conditioning/result.json)と凍結3ファイルから、原行の重複と欠落、格子、基準厚さ、3右辺の記録を検査する。基底の列数と点数は有限則の認定値である。未照合の判断は上記記録と[製品試験の登録](../../../../tests/CMakeLists.txt)を読んだ結果で、スクリプトは新しい試験の追加を自動判定しない。
