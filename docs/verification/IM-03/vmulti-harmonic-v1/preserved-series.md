# 上反角5°の2翼の調和応答を M64/N128 まで照合した記録

主翼と尾翼の上下動とピッチを1種類ずつ与え、両翼の $F_z$ と $M_y$ を求めた。
独立計算と製品計算を照合したのは、後流を128 mで閉じた有限格子の16観測である。
空間極限までの誤差は、この照合だけでは決まらない。

| 確かめる内容 | 記録 |
|---|---|
| 2翼の格子と鏡映した元の面の対応 | [M64/N128の製品Case](dihedral-m64-product-case-v1/verification.md) |
| 同じ格子での正コアと理想核の差 | [有限後流での16観測](dihedral-m64-positive-observations-v1/verification.md) |
| 後流を半無限に延ばす補正とその剰余 | [独立な閉輪郭を使う検査](dihedral-infinite-mixed-v1/verification.md) |
| 翼弦、翼幅、両方向を同時に変えたときの差 | [偶対称な成分の逆作用と翼弦方向の増分](dihedral-m64-even-chord-v1/verification.md) |

## 保存された入力と結果の照合

この系列の基点は `a57e726e83e7cd875c3659dd587247afb12c23b7` である。
この版にあった529ファイルのうち、主要ブランチに既にあった5ファイルを除く524ファイルを取り込んだ。
記録には当時のソースも照合対象として指定されている。
特に `dihedral-m64-core-screen-v1/input-SHA256SUMS` の対象のうち、
`closed_contour.hpp` と `discrete_nonpenetration.cpp`、`discrete_nonpenetration.hpp` はその後変わった。
旧版を別の作業場所に展開し、記録したハッシュは更新せずに照合する。

リポジトリのルートから次の手順を実行する。
Python 3.12.3 と python-flint 0.8.0 を使用した。
照合先はリポジトリのルート、検証系列のルート、一覧のあるディレクトリのうち、ファイルが一意に見つかる場所である。

```sh
set -eu
work=$(mktemp -d)
git clone --local --quiet --no-checkout . "$work/frozen"
git -C "$work/frozen" switch --detach a57e726e83e7cd875c3659dd587247afb12c23b7
cd "$work/frozen"
python3 -B - <<'PY'
from hashlib import sha256
from pathlib import Path
root = Path.cwd()
series = root / "docs/verification/IM-03/vmulti-harmonic-v1"
seen = set()
count = 0
manifests = sorted(series.glob("*/*SHA256SUMS"))
for manifest in manifests:
    for line in manifest.read_text().splitlines():
        expected, name = line.split(None, 1)
        paths = [(base / name).resolve() for base in (root, series, manifest.parent)
                 if (base / name).is_file()]
        if len(paths) != 1 or not paths[0].is_relative_to(root):
            raise ValueError((manifest, name))
        file = paths[0]
        if sha256(file.read_bytes()).hexdigest() != expected:
            raise ValueError(file)
        seen.add(file)
        count += 1
if (len(manifests), count, len(seen)) != (42, 1085, 377):
    raise ValueError("Incomplete manifests")
print(len(manifests), count, len(seen))
PY
p=docs/verification/IM-03/vmulti-harmonic-v1/dihedral-m64-positive-observations-v1
python3 -B "$p/compare_u.py" "$p/formal-product-observations.json" \
    "$p/positive-observations.json" "$p/ideal-observations.json" > "$work/finite-u.json"
cmp "$p/product-u.json" "$work/finite-u.json"
```

42個の一覧で、重複を含む1,085件、異なる377ファイルのSHA-256が一致した。
製品、正コアと理想核の3組の保存値から16観測の差を求め直すと、`product-u.json` とバイト単位で一致した。
検査用の複製でこのファイルの末尾に改行を1個足すと、ハッシュの照合がそのファイルで止まった。

この手順では全格子の行列や循環は再生成しない。
行列の組立から実行する場合は、各記録の再現手順とそこに指定された版を使う。
