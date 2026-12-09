# 特殊位置の明示固定sof（2026-10-21、spec §6.2 D-36）

## 観測した条件

SHELXL 2025/1を作業用コピーで、鍵経由の1本ずつ、`-t1`、2gで実行した。
小さいC/O構造のL.S.0を使い、sofの読み取りと書き戻しを精密化の移動から分離した。
散乱因子は既存の標準表を使い、両プログラムに同じDISP 0を明示した。
内部表の抽出はしていない。

| 入力の固定sof | P-1反転中心（一般位置の1/2） | 一般位置 |
|---|---|---|
| 省略 | 10.5 | 11.0 |
| 11.0 | 10.5 | 11.0 |
| 10.5 | 10.5 | 10.5 |
| 10.25 | 10.25 | 10.25 |
| 10.8 | 10.8 | 10.8 |

固定11は特殊位置の割合へ直る。その他を上限へclampする動作ではない。
P-1の10.9999と11.0001もそのまま残るので、近い値まで11とみなして広げない。
調整外の対称性としてP222の原点とP4の四回軸も調べ、11が10.25へ直ることを確認した。
P222で10.5を指定すると10.5のまま（物理占有率2）、省略なら10.25となる。
P4で10.25を明示しても保たれた。

PART/AFIXからの有効なsofが11の場合も、原子行は10.5へ直った。
PART 1 11の命令自体は残るため、出力を単にreaderで読むとPARTの11が原子行に
優先するが、モデルを再び組むと特殊位置の割合へ再解決される。
観測の入力・出力・要約は `out/special-sof/probe/` と `independent/`、
ログは `observe.log` と `independent.log`。再現スクリプトは同じ親ディレクトリの
`observe.py` と `observe_independent.py`。

## 最小修正と入力表現への影響

`shelx.build`でcctbxが特殊位置へ乗せた後、割合が1未満で、**有効sofが固定の11**
の場合だけ、モデル内のAtom.sofを `10 + weight_without_occupancy()` に解決する。
scattererの占有率も、多重度で割り戻した物理占有率1となる。
sof省略の既存処理、その他の固定値、自由なsof、自由変数によるsofは変更しない。
特殊位置へ乗せる距離の判定自体も変更しない。

入力の文字列とlexerの原子・命令レコードは保つ。変更するのは、このbuild呼び出しが
新しく作ったモデル内の解決済みAtom.sofだけ。sof_fromも元のatom/part/afixを保つ。
`insfile.read`を入力に再適用すれば元の11が得られ、同じ入力を再buildしても同じ結果。
一方、`model.ins.atoms[i].sof.written`はこの場合、元の原子行ではなく解決後の値を表す。
元の字面が必要な呼び出し元は保持されたAtom.recordを参照する。

この解決済みsofを既存のwrite_resとfcf.atom_contentsが共に参照するので、
占有率を1へ直すだけで.resに11を残す不整合や、UNITの計数とのずれを避けられる。
PART/AFIX命令は残し、原子行には解決後の10.5などを書く。再buildとSHELXLによる
再読を確認した。統計量・反射・HFIX生成のコードは変更していない。

## 検証

- 新規単体47件：特殊位置/一般位置、省略/11/部分占有/11の近傍、非固定の区別、
  PART/AFIX、原子数、書式、再読、入力レコードと繰り返しbuildを検査。
- 単体全体：**584 passed（9.41秒）**。
- SHELXL比較：**17 passed（19.54秒）**。P-1/P222/P4で、原子行のsof、モデルへの
  再読、UNIT警告が無いこと、LIST 6の全ヘッダ・反射・Fc²・Fo²・sigma・位相を
  既存のspec §2比較器で照合した。P222の出力はSHELXLにも再読させた。
- 既存CCDCのbuilder回帰：**2 passed（10.18秒）**。2333601/2506278をメインの
  tests/dataへの未追跡symlinkで読み、既存経路とのモデル・restraint・統計量の一致を確認。

ログは `out/special-sof/unit.log`、`unit-all.log`、`comparison.log`、
`regression.log`。SHELXL比較の入力・出力は `comparison/`。
全体試験はオーケストレーターが行う。基準の緩和やKNOWN追加は無い。

再現はworktreeで `PYTHONPATH=src ~/claude/takanawa/env/bin/python -m pytest`
に続けて `tests/unit`、`tests/shelxl/test_special_sof_compare.py`、または
`tests/regression/test_builder_parity.py` を指定する。

## slowのv110失敗と合成データの固定（2026-10-21）

rootの全体試験は通常735 passed・5 xfailed、slowは238 passed・21 xfailed・1 failed。
失敗は `test_fourier_synth.py::test_agrees_with_shelxl[v110-P63/mmc]`。
sof修正による退行かを、base 55c6749のbuildとf0fc0eaのbuildの限定対照で確認した。
以下でbase/headはこの2つのbuilderを意味し、他の製品コードは同じである。

合成HKLの生成器もbuildを使う。v110の「一般位置」に乱数で置いたC2とC3が、
実際には特殊位置へ寄り、どちらも入力sof11、サイトの割合0.5となっていた。
baseはこの原子を物理占有率2としてデータを作り、headは意図どおり完全占有1とする。
.insのSHA1は両方 `d2ccee38886d` だが、HKLは旧 `84f60e63cf8c` から新
`527a59ad45c1` へ変わった。完全構造の最大|ΔFc|は84.7801。
生成器の強度尺度 `3000/max|Fc|²` も0.0252038から0.0162411へ変わるため、
異なるデータ同士の地図をそのまま比べず、同じHKLに両builderを適用した。

| モデル / 合成HKLの生成 | 最高の高さ差 | 穴の高さ差 | 穴の最短位置差 | 穴の最寄り原子（takanawa / SHELXL） |
|---|---|---|---|---|
| base / base | +1.75 | +0.44 | 7.790 Å | C3 / C2 |
| head / base | −0.47 | +0.13 | 0.033 Å | C2 / C2 |
| base / head | +0.96 | −0.44 | 7.735 Å | C3 / C2 |
| head / head | −0.33 | +0.12 | 0.023 Å | C2 / C2 |

古いデータを使うと、正しい完全占有1のモデルではC2/C3のUが−0.001へ張り付く。
旧データには二重原子からの寄与が含まれるためで、この対照を収束した通常の
精密化の合格に数えない。新データとheadの組合せではUは0.02482/0.02674となり、
最終FVARはSHELXL 0.11275に対しtakanawa 0.11276（同データのbaseは0.10626）。
元のsof誤りを復活させる必要は無く、物理占有率の同等化で穴の差は改善した。

入力の変化を捕まえる既存検査は.insだけを固定していた。全15ケースのbase/headを
監査し、.insは全件同じ、HKLが変わったのはv110だけと確認した。
全15件の現行HKLハッシュも実行前に検査するよう追加し、入力の変化を既知差の
上限の陰で通さない。生成器自体を過去の二重占有へ戻す変更はしていない。

v110のKNOWNは原子名だけを置き換えず、最高の上限を
高さ1.97→0.37、位置0.032→0.025 Å、原子距離0.048→0.025 Åへ縮めた。
穴は高さ0.50→0.14、位置8.728→0.026 Å、原子距離0.384→0.025 Åへ縮め、
「takanawaはC3ならよい」をやめ、SHELXLと同じ原子を必須にした。
SHELXL自身のFCFからのKNOWN_OWNと、格子の記録は変更していない。

**これは仕様合格への変更ではない。** 新データでも高対称の地図差は残り、
最高の位置差0.022 Å、穴の高さ差0.12と位置差0.023 Åはspec §2を満たさない。
既存のHIGHの未解決差として保留する。旧Qの原因探索は再開していない。

修正後の対象合成試験全体は **45 passed（20.38秒）**。
v110のSHELXL自身のFCF、自前の精密化、格子の3方式を含む全15ケースで確認した。
製品コードの追加変更は無い。ログは `out/special-sof/synth-fixed.log`。
2×2の全出力・要約は `v110-baseline/`、ログは `v110-models.log` と
`v110-matrix.log`。ハッシュ監査は `synth-hash-audit.json` と `.log`。
再現スクリプトは `compare_v110_models.py`、`compare_v110_matrix.py`、
`audit_synth_hashes.py`（全て `out/special-sof/` 内）。
対象試験は同じPython/PYTHONPATHで
`-m pytest tests/shelxl/test_fourier_synth.py -m slow` として実行できる。
