# Nastran の 4 本の梁と Case の連結梁を照合する

[入力例](../../../tests/io/fixtures/nastran-weld-v1/)の `case.json` は、同じディレクトリにある `chain.bdf` と `chain.json` を参照する。前者は GRID、CBEAM、PBEAM、MAT1 のデッキである。後者の対応表には、要素 101〜104 と梁 1〜4 の組を要素番号の降順で記載した。固定支持、梁端の溶接、荷重は Case に明示した。RBE2 から溶接条件を推定する処理は含まない。

## 入力検査と梁の準備

```sh
uvlas validate tests/io/fixtures/nastran-weld-v1/case.json
uvlas si-catalog tests/io/fixtures/nastran-weld-v1/case.json
```

Python では `case = uvlas.load_case("tests/io/fixtures/nastran-weld-v1/case.json").value` として `uvlas.si_catalog(case).value` を読む。両入口で SI 変換の対象 800 件が同じバイト列になった。断面ごとに 51 件の次元を独立に求めた。例えば剛性の並進・回転の混合項は N m、回転同士の項は N m² であり、値が 0 の項も調べた。デッキか対応表の一方だけに改行を足し、元の SHA-256 を残すと両入口が拒否した。

過渡の入力例による物理照合と求解は C++ から実行した。公開の `run` による静解析は末尾で扱う。`prepare_case_beam_reference_input` の末尾に同じ Case から準備した `CaseNastranReferenceInputs` を渡すと、該当する CBEAM を 1 件だけ選び、両端の座標と姿勢、長さ、剛性 36 成分、線密度、重心、重心慣性 9 成分を SI 単位で照合する。

対象は長さが弧長と等しい直線梁で、Case には `Section.matrix` を使う。断面は一定で、偏心と非構造質量がなく、両主軸の断面二次モーメントが等しく、断面相乗モーメントは 0、両方向のせん断剛性も等しいものに限る。位置や姿勢の区間が一点に定まらなければ、近似値を使わずに精度不足を返す。断面の外形や応力回復の等価性は判定しない。

## 独立な計算

全長 1 m を 4 等分し、各断面の面積を 0.02 m²、密度を 2.3 kg/m³ とした。線密度は 0.046 kg/m である。断面二次モーメントは各軸で $2\times10^{-5}$ m⁴ なので、単位長さ当たりの重心慣性の対角は軸方向から順に $9.2\times10^{-5},4.6\times10^{-5},4.6\times10^{-5}$ kg m になる。ねじり定数 $3\times10^{-5}$ m⁴ は極断面二次モーメントと区別した。

最初の 3 本は $E=10^6$ Pa、$G=4\times10^5$ Pa で、軸剛性は 20,000 N、両方向のせん断剛性は 8,000 N、ねじり剛性は 12 N m²、両方向の曲げ剛性は 20 N m² になる。最後の 1 本では両弾性係数を 2 倍にした。

既存の矩形断面の連結梁と長さ、軸剛性、荷重をそろえた。左端を固定し、中央と右端に軸の正方向へ 10 N と 20 N を加えたときの平衡を調べる。左から 2 本ずつ軸力が 30 N、20 N となり、各梁の伸び $NL/(EA)$ は順に 0.375、0.375、0.25、0.125 mm である。右端の位置は 1.001125 m、固定端の反力は −30 N になる。全 8 端の位置と固定端の反力は有理数で比較する。溶接の前後の力とモーメントには、既存の連結梁試験と同じ絶対誤差の上限 $10^{-12}$ N、$10^{-12}$ N m を使う。過渡の入力例から一定荷重の下での平衡を求める範囲で、時刻歴は計算しない。

## 試験

```sh
ctest --preset linux-release --output-on-failure -R '^(python\.case_file_operations|coupling\.case_(nastran_weld|beam_reference_weld))$'
```

ねじり剛性、線密度、極慣性、梁の位置、断面の向きのいずれかを変えた 5 例は、Case の梁だけを準備するときは有効である。同じ梁をデッキと照合すると `InvalidInput` になった。梁番号とデッキが同じでも出典の文字列が異なる別の Case を渡すと `StaleGeneration` になった。メモリ上限を 0 にした呼び出しと、キャンセルを通知した呼び出しの後も、同じ入力から正常に平衡を求められた。

最初は正例で試験を抜けたため、試験全体を実行しても不一致を見逃す変異を検出できなかった。各条件を独立に実行するように直してから、デッキとの照合を省く変異で上記 6 例がすべて失敗した。

## 静解析の準備を CLI と Python で確認する

4 本の梁と荷重を上の例のまま使い、静解析を指定した。リポジトリのルートから次の Python コードを実行する。空の作業先にデッキと対応表を複製し、静解析用の Case と SI 変換要求を作る。CLI と同じビルドの Python 拡張を使う。

```python
import json
import shutil
import subprocess
from pathlib import Path

import _uvlas as uvlas

fixture = Path("tests/io/fixtures/nastran-weld-v1")
root = Path("out/beam-chain-static")
root.mkdir(parents=True)
for name in ("chain.bdf", "chain.json"):
    shutil.copyfile(fixture / name, root / name)
case = json.loads((fixture / "case.json").read_bytes())
del case["initial"], case["analysis"]["intervals"]
case["analysis"].update(kind="static", speed={"kind": "none"})
case["observations"][0]["comparison"].update(window=[0, 0], side="right")
path = root / "case.json"
path.write_text(json.dumps(case, separators=(",", ":")), encoding="utf-8")
doc = json.loads(subprocess.check_output(["uvlas", "si-catalog", path]))
doc["schema"] = "uvlas.si-requirements/1"
for row in doc["quantities"]:
    row.update(si_scale="1", absolute="1e-25", relative="1e-25")
si = root / "requirements.json"
si.write_text(json.dumps(doc), encoding="utf-8")
subprocess.run(["uvlas", "prepare", path, "--si-requirements", si], check=True)
assert uvlas.prepare(path, si_requirements=si).ok
```

8 端に各 6 成分ある。溶接 3 か所で各 6 成分を共有し、左の固定端で 6 成分を拘束すると、自由な成分は 24 個となる。Case に列挙した順に梁の終端と次の梁の始端が一致し、全梁が同じ向きの直線上にあることを調べた。初期ひずみはゼロで、軸力と他の成分に剛性の連成はない。端点に作用する荷重も共通の軸方向に限った。

`python.static_beam_preparation` では SI 変換要求 653 件を指定し、外部デッキを使う場合と Case だけで断面を与えた場合の両方で準備が通った。ファイルと辞書から取得した Python の所有 Case では、元の辞書を空にし、Case、デッキ、対応表の各ファイルを差し替えても取得時の入力で準備できた。準備では結果ディレクトリを作らない。

- Case の軸剛性、溶接の相対位置、固定端の原点の不一致を拒否した。デッキの材料定数を倍にした場合と対応表にない要素を追加した場合も、SHA-256 と SI 変換要求を更新した上で拒否した。
- 溶接が 1 か所足りない場合、固定端の拘束が 1 成分足りない場合、横荷重を与えた場合は対応範囲外とした。
- 梁の参照配置の準備に使う整数の作業領域は、平板のパッチ用の上限ではなく、参照幾何用の上限で見積もった。Case の上限が 64 MiB なら準備が通り、24 MiB なら両入口で資源不足を報告した。

端点の連結順序を確認する処理を省いた CLI に差し替えると、溶接が 1 か所足りない入力に対する終了コードが 2 から 0 に変わり、試験が失敗した。この節で検証した公開機能は準備までで、静解析の結果は出力しない。

## 静解析を実行して位置、変位、反力を取り出す

上の Python コードで作成した静解析用の入力を使う。作業先は `out/beam-chain-static` である。結果は Case と同じディレクトリの `results` に保存する。次の例では CLI の結果を移してから Python で実行し、同名のファイルを上書きせずに比較する。

```python
import csv

subprocess.run(["uvlas", "run", path, "--si-requirements", si], check=True)
results = root / "results"
cli = results.rename(root / "cli")
reply = uvlas.run(path, si_requirements=si)
assert reply.ok, reply.diagnostic
assert uvlas.inspect_result(results).value == reply.value
assert {p.name: p.read_bytes() for p in cli.iterdir()} == {
    p.name: p.read_bytes() for p in results.iterdir()
}
for row in csv.DictReader((results / "observations.csv").read_text().splitlines()):
    print(row["component"], row["value_hi"], row["value_lo"], row["radius"], row["exponent2"])
```

外力を右端から左へ足し、各区間の軸力 $N_i$ を求める。梁の材料長を $L_i$、断面の軸剛性を $K_{11,i}$ とすると、左端から順に変位を $N_i L_i/K_{11,i}$ ずつ増やせばよい。得られた両端の位置の差を梁の軸に射影し、材料長で割って参照配置での比を引く。このひずみと断面剛性から再計算した軸力で、固定端の反力を含む各節点の力の残差が有理数で厳密に 0 になることを確認する。回転は変わらず、軸方向に伸びてもせん断力や偶力を生じない断面で、荷重の作用線は梁の軸に一致する。

`python.static_beam_run` で出力順を観測番号の降順にし、世界座標で次の 7 観測、計 24 成分を調べた。

- 右端の位置は $(1.001125,0,0)$ m となった。各梁の終端の軸変位は左から 0.375、0.75、1、1.125 mm、最後の梁の中点では 1.0625 mm である。
- 固定端の反力は $(-30,0,0)$ N となった。観測の基準点 $(0,1,2)$ m から固定端への腕は $(0,-1,-2)$ m なので、腕と反力の外積は $(0,60,-30)$ N m となる。
- 観測 CSV の上位語と下位語、半径をそれぞれ二進浮動小数点数に戻してから有理数に変換した。両語の和と半径にそれぞれ $2^{e}$（$e$ は `exponent2`）を掛けたものを中心と半径とした。各区間は上記の解析値を含み、半径は Case の代数誤差の絶対配分 $10^{-14}$ 以下だった。単位は各成分に応じて m、N、N m である。

CLI とファイルから取得した Python の所有 Case とで、結果の 4 ファイルがバイト単位で一致した。辞書から取得した Case では、辞書を文書化した内容に対応する SI 変換要求を使った。いずれの所有 Case でも、取得後に Case、デッキ、対応表を差し替えてから求解した。辞書入力と、外部デッキを使わずに直接断面を指定した入力でも CLI と同一の観測 CSV が得られた。

直接断面を指定した入力の梁と荷重を $z$ 軸の周りに 90 度回し、固定端を $(1,2,3)$ m に移した。基準点を動かさず、右端位置 $(1,3.001125,3)$ m、右端変位 $(0,0.001125,0)$ m、反力 $(0,-30,0)$ N、モーメント $(30,0,-30)$ N m の 12 成分を同じ方法で照合した。

総反復上限を 0 とした。梁の直接解は Newton の外反復を開始せずに求まった。これに対し、同じ上限で外反復が必要な平板の `python.static_run_inputs` は資源不足を報告した。静解析では最初の確定番号が 0 で、過渡の時刻列は生成しない。

先端荷重を −40,000 N に変更すると梁の長さが正に保てず、幾何の不成立を報告した。時刻 1 s の指定と梁の範囲を超える観測点も拒否した。3 件とも両入口の失敗記録が一致し、観測 CSV を出力しなかった。モーメントの外積の引き算を足し算に変えた場合には、解析値との差が 60 N m になり試験が失敗した。

## 入力座標系と観測軸を別々に指定する

梁の端点を入力する座標系と、結果を表示する軸は別に選べる。`python.static_beam_run` では、基本座標系で指定した 5 個の GRID を、次の CORD2R を参照する形に変更した。

```text
CORD2R,50,0,1.,2.,3.,1.,2.,4.
,1.,3.,3.
GRID,11,50,-2.,1.,-3.
GRID,12,50,-2.,0.75,-3.
GRID,13,50,-2.,0.5,-3.
GRID,14,50,-2.,0.25,-3.
GRID,15,50,-2.,0.,-3.
```

この座標系の原点は $(1,2,3)$ m で、第 1 軸は世界の $+y$、第 2 軸は $-x$、第 3 軸は $+z$ を向く。局所座標 $(-2,1-s,-3)$ は世界座標 $(s,0,0)$ となる。デッキを差し替えた後に SHA-256 と SI 変換要求を更新し、CBEAM の向き、Case の梁、支持、荷重は変えていない。

右端位置と固定端の反力には次の `basis` を指定した。各列が世界座標で表した観測軸である。

```json
{"kind":"explicit","rotation":[[0.6,0,-0.8],[0.8,0,0.6],[0,-1,0]]}
```

右端変位の観測軸は順に世界の $+y,-x,+z$ とした。右端位置は世界座標でも出力した。位置を $x=1.001125$ m、変位を $u=0.001125$ m とすると、CSV の順に次の値が得られる。

| 観測 | 観測軸に沿った成分 | 単位 |
|---|---|---|
| 固定端の反力 | $(-18,0,24)$ | N |
| 基準点 $(0,1,2)$ m まわりのモーメント | $(48,30,36)$ | N m |
| 右端変位 | $(0,-u,0)$ | m |
| 右端位置 | $(3x/5,0,-4x/5)$ | m |
| 右端位置、世界座標 | $(x,0,0)$ | m |

モーメントは世界座標で基準点から固定端への腕と反力の外積を求めてから、各軸に射影する。入力座標系の原点を腕の計算に使わない。3 個の基底を指定する 27 成分はすべて無次元として SI 変換要求に含めた。

CLI と Python で `prepare` と `run` を実行した。結果の 4 ファイルはバイト単位で一致し、観測 CSV は GRID を基本座標系で指定した場合とも一致した。全 15 成分で区間が解析値を含み、半径は各成分の単位で $10^{-14}$ 以下だった。世界座標で出力した右端位置の観測番号は `18446744073709551615` のままで、明示した基底は Case での宣言順に従って識別できた。

出力を世界座標の 1 観測に絞り、出力しない変位の基底を変えた。鏡映、1 軸の長さを 1.000000000000001 とした場合、長さが 1 でも直交しない場合の 3 件で、CLI と Python の `prepare` と `run` がいずれも `GeometryInvalid` に相当する失敗を報告した。準備時はファイルを作らず、実行時は観測 CSV を作らなかった。

変更前の `be9463e0` では、鏡映を指定した梁の `prepare` が成功した。修正後に観測基底の検査回数を出力件数に減らす変異を加えると、出力しない変位に指定した鏡映を再び見逃した。CLI の終了コードは 3 から 0 に変わり、試験が失敗した。
