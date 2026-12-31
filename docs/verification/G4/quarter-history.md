# 8行の自由後流で6 m/sの固有対を検査する

[既存の抽出試験](flutter-extraction.md)と同じ迎角1度の翼で、刻みを0.0625秒、保持時間を0.5秒とする。
[8行の平衡と履歴](history-rank.md)の準備後、[単点の診断](../../../core/io/test_static_plate.cpp)で
枝1の下端6 m/sを調べる。実行時と同じ `visit_flutter`、`extract`、`verify_regularity`、`check_right` を通す。
全候補を検査した後は次の風速に進まず、診断側で停止を要求する。モードの対応、チェックポイントの出力、
成長率の不確かさと安定性の判定はこの試験には含めない。

## 入力と再現方法

[4行の探索](flutter-directory.md)に対して変更したのは時間刻みと固有対の次数上限だけである。
1,028成分の履歴を入れるため次数上限を1,000から1,028にした。
探索空間16、抽出許容差 $10^{-14}$、物理残差の上限 $10^{-12}$、抽出器の反復上限8、作用上限1,000、
探索点の上限5、実行時間の上限10,800秒を使う。SI条件は変更後のCaseの原本バイト数とSHA-256だけを更新する。

[試験入力の生成](../../../core/io/static_plate_fixtures.py)後、空の作業ディレクトリで次を実行する。
`build` には `static_plate` と `plate-inputs` のあるディレクトリの絶対パスを設定しておく。
診断で読むファイル名は刻みによらず `solve-flutter-wide-search` である。

~~~sh
python3 - "$build/plate-inputs" <<'PY'
import hashlib
import json
import sys
from pathlib import Path

base = Path(sys.argv[1]) / "solve-flutter-quarter-wide-search"
output = Path("solve-flutter-wide-search")
case = json.loads(base.with_suffix(".json").read_bytes())
si = json.loads(base.with_suffix(".si").read_bytes())
case["resources"].update(maximum_wall_seconds=10800, checkpoint_temporary_bytes=32 << 20)
case["output"]["checkpoint"] = dict(kind="on", every_steps=1, directory="history", retain=5)
raw = json.dumps(case, separators=(",", ":")).encode()
si.update(source_byte_count=len(raw), source_sha256=hashlib.sha256(raw).hexdigest())
output.with_suffix(".json").write_bytes(raw)
output.with_suffix(".si").write_bytes(json.dumps(si, separators=(",", ":")).encode())
PY
sha256sum solve-flutter-wide-search.{json,si}
cp "$build/static_plate" ./diagnostic
/usr/bin/time -v ./diagnostic '[.wide-target]' -c 6 -d yes --abort
~~~

次の2ファイルは、4行の実行入力から作ったものと上の手順で再生成したものがバイト単位で一致した。

| 入力 | バイト数 | SHA-256 |
| --- | ---: | --- |
| Case | 24,181 | `6374e0443591adfc9de7863c543fcd121d2ee885542a4439ebb388caeedf2834` |
| SI条件 | 106,501 | `43e449fdf381d8d6759a7b6e27cd3cd32ff6fde0e30d68a1346c75cfc4e6edc7` |

## 工程別の測定

Linux、GCC 14、Releaseで各版の実行ファイルを複製し、各1回測定した。
他の解析とビルドを並行しており、各版の実行時間を測ったときの負荷は異なる。
[再利用表の容量と保持する項目](station-terms.md)以外の計算条件はそろえた。

2表分を確保する `0eeb5aeb` と同じ計算処理を使い、1表6,201,792バイトを確保した。
候補と比較行列などに残った容量は54,668,342バイトだった。試験全体は4,166.067秒、最大常駐量138,516 KiBだった。

| 工程 | その工程の秒数 | 履歴作用の累計 | 結果 |
| --- | ---: | ---: | --- |
| 平衡と抽出条件の準備 | 185.962 | 0 | 平衡の反復5回 |
| 候補抽出 | 2,666.168 | 73 | 反復8回、候補2件 |
| 平衡の正則性検査 | 559.164 | 73 | 行ランク290 |
| 候補0の物理残差 | 677.166 | 75 | 許容内。比較行列の準備を含む |
| 候補1の物理残差 | 77.580 | 77 | 許容内。比較行列を再利用 |

比較行列は48,441,600バイト、97,808,300単位を要し、[静的な検査](history-rank.md)と一致した。
乗数の表示値は $0.98689776106813787 \pm 0.15287531705566954i$ である。
候補0の虚部が負、候補1の虚部が正で、共役を独立に収束した2モードとは数えない。
どちらも最大の物理残差の上界は $5.2236880955213533\times10^{-15}$ で、許容値 $10^{-12}$ を満たした。

最大の行は0始まりで1,013だった。[履歴の並び](../../../core/coupled/history_vector.cpp)では
構造の2時刻分864成分、束縛循環4成分、物質点24点の位置2時刻分144成分に続く
放出済みの強度に当たる。ここでは二語をそのまま移すため、作用の誤差半幅は0である。
他の行の誤差や成長率の総不確かさが0という意味ではない。

## 残りの風速を実行できるか

抽出器は反復上限の8回を使った。他の速度で同じ上限内に収束する保証はない。
6、7、8 m/sを各1回ずつ解くと仮定し、6 m/sの時間をそのまま3倍すると12,498秒となる。
このCaseの上限10,800秒に対して1,698秒長い。6 m/sの実測分を引くと、残り2点に使える時間は
継続補正や保存を含めて1点平均約3,317秒である。追加の点が必要なら1点に使える時間はさらに短くなる。
これは時間配分の目安であり、全探索を実測した値ではない。
