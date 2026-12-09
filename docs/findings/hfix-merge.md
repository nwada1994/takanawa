# HFIX と ANIS のマージ時の確認（D47、2026-10-24）

持ち主の決定 D47（HFIX の残る差を、観測した差に印字の丸めほどの余裕を足した上限で KNOWN に載せ、マージする）に従って、`stage1/hfix` に main ad5bd9b を取り込み、全体の試験を回し、残る差を上限付きの KNOWN にした記録。製品のコード（`src/`）は変えていない。変えたのは試験の KNOWN と、そのための補助関数、COD の CIF 1 件。原因の調べ、新しい探索、閾値の追加はしていない。SHELXL 2025/1、`takanawa.dev.shelxl.run`（鍵付き）、`-t1`、`SHELXL_MEM=2g`、メインの env に `PYTHONPATH=src`。

## 1. マージ

`git merge main`（ad5bd9b）は衝突なし（0c5de0d）。main 側の 11 ファイル（docs、`fourier.py` と `dev/fourier_check.py` の残基ラベル、その試験 2 本）が入っただけで、HFIX のコードには触れない。

## 2. 試験の結果

| 実行 | 先頭 | 結果 | 時間 |
|---|---|---|---|
| `python -m pytest -q`（通常） | 0c5de0d（マージ直後） | 1637 passed、18 skipped、288 deselected、3 xfailed、6 warnings | 1415.04 秒 |
| `python -m pytest -q`（通常） | 816b4ce（KNOWN を足した後） | 1638 passed、18 skipped、288 deselected、3 xfailed、6 warnings | 1133.91 秒 |
| `python -m pytest -q -m slow` | 816b4ce | 272 passed、1659 deselected、16 xfailed、1 warning | 563.21 秒 |

- マージ前の保存結果（a43ba75: 通常 1631 passed・3 xfailed、slow 271 passed・16 xfailed・**1 failed**）との違い: 通常は passed が 6 件増えた（main から入った `test_fourier_labels.py` と `test_fourier_residue_labels.py` の 6 件）。slow の失敗 1 件（2022811 の収束後の H）が、KNOWN を足して消えた。
- 通常の 6 warnings は `test_the_order_of_the_checks_on_an_atom_line` の free 入力 6 例の `refine.py:585` の除算 RuntimeWarning（`invalid value encountered in divide`）で、a43ba75 の全体と同じ。slow の 1 warning は `test_fourier_compare.py` の 2243994 Deepest hole の KNOWN が要らなくなったという通知（§5）。

### 失敗と xfail の分類

| 区分 | 件数 | D47 の対象か |
|---|---|---|
| 失敗（通常） | 0 | - |
| 失敗（slow） | 0（KNOWN を足す前は 2022811 の収束後の H 1 件） | 対象（§3） |
| xfail（通常 3） | `test_compare.py::test_probe_wr2`（I-1）、`test_ls0.py::test_statistics_at_the_default_osf_agree_with_shelxl`（L.S. 0 の osf）、`test_stop_read.py::test_a_dfix_for_a_residue_before_its_atoms_stops_as_shelxl` | 対象外。main にもあるもの（main には、この 3 件のほかに `test_stop_read.py` の AFIX の文言と非 H の riding の 2 件があり、このブランチは直した） |
| xfail（slow 16） | すべて `test_suggestion.py`（次の WGHT の提案の格子の 1 刻み、D-37 の既知の差） | 対象外。main と同じ |
| 2022795 C7 の L.S. 0 | 試験が無かった（データが `tests/data` に無い） | 対象（§3 で試験を足した） |

D47 の対象外の失敗は無い。

## 3. KNOWN に載せた項目

上限は「観測した最大の差 ＋ 0.002 Å を 0.001 Å に切り上げた値」。`.res` の座標は分率で小数 6 桁（10〜17 Å のセルで約 1e-5 Å の丸め）なので、0.002 Å は印字の丸めの 100 倍ほどだが、Å の桁（0.001 Å）に合わせた最小の余裕とした。上限を超えると落ちる。KNOWN の名前がすでに spec の基準内になると警告が出る（`test_cod.py` と同じ形）。試験は `tests/shelxl/test_hfix_cod.py`。

### 2022795 C7（L.S. 0、`KNOWN_SEARCH`）

COD 2022795（Pnma、`tests/data/cod/extra/2022795.cif`）から H を除き、AFIX の群ごとに HFIX を足した入力（`hinputs.stripped`、DFIX を外し、DISP は CIF の値）。試験は `test_hydrogen_atoms_of_a_cod_structure_with_a_known_search_difference[2022795]`（通常、3.3 秒）。名前・sof・U・AFIX 行・群の数は他の COD と同じに比べ、座標は spec §2 の 0.1 Å で比べる。C7 の H だけ上限が別。

| H | 観測（Å） | 上限（Å） |
|---|---:|---:|
| H7A | 0.372376 | 0.375 |
| H7B | 0.372383 | 0.375 |
| H7C | 0.372374 | 0.375 |

同じ入力の C6 の群（H6A〜C）は 0.0195 Å で、0.1 Å の基準内。上限なしの 0.1 Å では H7A で落ちる（`H7A AFIX 137 0.3724 0.1`）ことと、上限を 0.37 に下げると落ちることを確かめた。

調整に使っていない `tests/data/cod/extra` の 16 構造（Q ブランチのデータ）のうち CH3・OH のある 9 構造（CH3・OH の無い 6 構造と、負の PART で takanawa が止まる 2022833 は除く）を現 head の L.S. 0 で比べた結果、**0.1 Å を超えるのは 2022795 C7 だけ**だった（その他は 1569379 0.0043、1569406 0.0073、1569883 0.0223、1570100 0.0229、2022851 0.0100、2023082 0.0030、2023087 0.0046、2023294 0.0119 Å）。`out/` 以下の保存（git に入らない）に結果がある。

### 2022811 の収束後（`KNOWN_CONVERGED`）

COD 2022811（C2/m）の 3 つの CH3（C2、C3、C4。どれも鏡映面 y = 0 の上）。15 サイクル（`test_hydrogen_atoms_of_a_cod_structure_after_refinement[2022811]`、slow）の収束後、同名の H の位置の差（既存の鏡映の例外 `same_up_to_symmetry` はどの群にも当たらない）。

| 群 | H | 観測（Å） | 上限（Å） |
|---|---|---:|---:|
| C2 | H2A / H2B / H2C | 1.507816 / 1.507487 / 1.507046 | 1.510 |
| C3 | H3A / H3B / H3C | 1.746449 / 1.746939 / 1.746607 | 1.749 |
| C4 | H4A / H4B / H4C | 0.376237 / 0.375143 / 0.376746 | 0.379 / 0.378 / 0.379 |

takanawa の 3 群は、1 つの H が鏡映面の上（y = 0）、残り 2 つが ±0.119 の鏡映対という対称な配置のまま（D40、D-50 の数値安定化で対称点に留まる）。shelxl の 3 H は非対称な位置に着く。H の名前の入れ替えや鏡映像では重ならない（`same_up_to_symmetry` は 3 群とも False）。これは D47 が述べた差そのもの。ほかの H は 0.001 Å 以内で、この試験は他の 17 構造を 0.001 Å で比べ続ける。上限を 1.74 に下げると H3A で落ちること、存在しない名前が KNOWN に残ると警告が出ることを確かめた。

### 載せなかったもの

- 他の構造・他の H は 0.001 Å（収束後）か 0.1 Å（L.S. 0）のまま。
- 2022795 の収束後（L.S. 15）は試験が無い（D47 の対象は L.S. 0 の C7 だけ）。測っていないので、収束後に C7 が shelxl と一致するかは分からない。

## 4. main との比較（COD 18 構造、L.S. 10、`compare.compare`）

`test_cod.py` と同じ入力（`shelxl.edited(res, drop={"ACTA"}, ls_cycles=10)`）を、main（ad5bd9b）の `src` とこのブランチの `src` で、同じ shelxl で比べた。基準を外れる行（`Comparison.failures`）:

| 構造 | main | このブランチ |
|---|---:|---:|
| 2243994 | 64 | 3（GooF の末尾 1 桁、CU1 z su、N2 z su。どれも `test_cod.py` の KNOWN の範囲） |
| 2244034 | 11 | 5（I-9 の su だけ） |
| 1571068 | 7 | 7 |
| 2023249 | 19 | 19 |
| 2023085 | 3 | 3 |
| 2022811、2243787、2243923 | 2、2、2 | 2、2、2 |
| 2022948 | 1 | 1 |
| 他の 8 構造 | 0 | 0 |
| 合計 | 111 | 44 |

- 基準内から外れた行は無い。基準外の行で、main より差が大きくなったものも無い（67 行が基準内になった）。wR2 と Restrained GooF は 2243994 で main の不一致が一致になった（GooF の 1.061 対 1.062 は残り、KNOWN の範囲）。他の構造は同じ。
- H の位置の行（233 行）の最大の差: main 0.071 Å（2243994 H2）→ このブランチ 2.7e-5 Å（1567881）。AFIX 83（2244034 の OH 4、2243994 の OH 1）、N–H、S–H の距離、H の順、結合表（HFIX が触る部分）は、いずれも悪くなっていない。
- 基準内で動いた行: 2243994 の su の 45 行で、shelxl との差が main より許容（su の 1%）の 0.1 倍以上増えた（最大でも許容の 0.78 倍で、基準の内。main では 0 か 0.04 倍だった行）。
- `test_cod.py` の KNOWN は、このブランチの方が小さい（main の N–H の項目 `XH` を外してある）。slow の全体で `test_cod.py` が通っている。

## 5. 診断スクリプトと依存

- `scripts/dev/probe_hfix_*.py` の 4 本は、通常の試験（`testpaths = tests`）にも `src/` にも、CI（`.github/workflows/tests.yml`）にも呼ばれない。import は互いと numpy、scitbx、takanawa だけ（`py_compile` を通る）。そのまま残す。
- 新しい依存は無い。`pyproject.toml`、`environment.yml`、`scripts/bootstrap.sh`、`scripts/build_binary.sh` は main と同じ。`src/` に増えた import は numpy、cctbx、smtbx（`smtbx.refinement.constraints.geometrical.hydrogens` と `smtbx.utils`）、標準ライブラリで、main がすでに使っているパッケージの中。
- 2243994 の Deepest hole の KNOWN（`tests/shelxl/test_fourier_compare.py:73`）は、HFIX の N–H 距離で精密化の差が消えたため、slow で「KNOWN から外す」警告が出ている。Q ブランチが同じ表を書き換えているので、衝突を避けてここでは外していない。Q のマージの時に外してよい。

## 6. spec への提案（docs/spec.md、decisions.md はここでは触らない）

D47 の残る差は、どれも「受け入れ基準は変えず、上限付きの既知の差」として [暫定] にする。

1. **§5 の命令表**: ANIS を **[済]**（`findings/anis.md`、`test_anis.py` 40 件。既知の差は `$H` と L.S. の nrf > 0 だけ）。HFIX は **[済]**（H の名前・順・sof・U・AFIX 行・座標を COD 18 構造と合成入力で shelxl と 1e-5 で比べている）。ただし座標が 0 の CH3・OH の初期ねじれ角は **[暫定]**（§6.4、D-45、D47）と注記する。`§1.2` の段階 1 の行の HFIX、ANIS も同じ。
2. **§6.4 の 1 行目**（m = 1, 2, 3, 4, 8, 9, 13, 14, 15, 16 と n = 3, 4, 7, 8）: 「m = 8, 15, 16 と伸縮は [調べる] I-11」を直せる。`test_hfix_with_n_3_4_7_8`（m = 1, 2, 3, 4, 8, 9, 13, 14, 15, 16 × n = 3, 4, 7, 8）と `test_xh_geometry_in_many_environments` で、m = 15（B–H 4 結合と 5 結合）、m = 16、n = 4 の伸縮（m = 1, 2, 3, 4, 9, 15, 16）、n = 7, 8（m = 3, 9, 16）は座標 1e-5 で一致した。m = 8 は座標のある群を比べて一致、座標が 0 の群は D-46 で比べない。残る **[調べる]** は AFIX 47、48（shelxl が H を面外に置く）、n = 9（剛体基）、n = 0 の理想化。I-11 をこの 4 つに絞る。X–H の距離は shelxl の値（`hfix.md` §5 の表、N–H₃⁺ 0.89 と N–H₂ 0.89、三級 N–H 0.98、S–H 1.20 は温度補正なし）で、smtbx の値と違う点を 1 行足す。
3. **§6.4 の「H の順番」の行**: 古い説明（「入力の座標に最も近い H に割り当てる」「逆の回転の順番で shelxl は別の割り当て」）を直す。shelxl の順番は入力の H の順番に依らず、群の中の位置で決まる（m = 2、3、9。AFIX 13 だけ最初の H の座標を読む）。`test_explicit_groups_whatever_the_order_of_the_atoms`（4 通りの並べ方）で一致。**I-21 は閉じてよい**。この行は **[済]**、ただし CH3（m = 13）の H1 の窓 [−112.5°, 7.5°) は合成データと COD 14 個からの経験則なので **[暫定]**。
4. **§6.4 の「座標が 0 の m = 13、14」と §2 の riding の行、I-29**: [暫定] のまま、D47 を足す。例の書き方:
   - 「調整に使っていない COD 2022795 の C7（Pnma の鏡映面 y = 3/4 の上の CH3）は L.S. 0 の初期ねじれ角が shelxl と 23.5° 違い、H の位置が 0.372 Å 違う。0.1 Å の基準は変えず、観測 0.372 Å ＋ 印字の丸めの 0.375 Å を上限の既知の差とする（D47、`KNOWN_SEARCH`）。」
   - 「COD 2022811（C2/m）の鏡映面上の 3 つの CH3 は、収束後も takanawa が鏡映の対称点に留まり、shelxl は抜け出すため、名前ごとの差が 0.378〜1.749 Å 残る。0.001 Å の基準は変えず、観測 ＋ 丸めを上限の既知の差とする（D47、`KNOWN_CONVERGED`）。」
   - **「鏡映面上の CH3 の例外」の行（D-48）**: 今の COD の試験では、2022811 の 3 群とも例外に当たらない（D40、D-50 の安定化のあと、takanawa は鏡映像の極小に着かず、対称点に留まる）。例外は残してよいが、2022811 は D47 の上限付きの既知の差で扱う、と 1 文足すと混乱しない。
5. **§6.4 の AFIX 83**: 座標が 0 の群は takanawa 自身の規則で、shelxl と比べない（D-46）。合成の環境 355 通りで shelxl と同じ候補を選ぶ割合は 96%（数える受容体あり）、87%（受容体が遠い既定）、COD の OH 5 個は 5 個一致。**[暫定]** と明記してよい。
6. **§6.4 の「n = 0（m ≠ 0）」の行**: 座標が 0 の HFIX の n = 0、1、2 は n = 3 と同じ位置に置いて、n = 0 は自由、n = 1 は固定、n = 2 は sof・U が固定（`hfix.md` §4）と確かめた。座標のある n = 0 の群は未確認のまま **[暫定]**。
7. **§8.3 の数値安定化（D-50）**: [暫定] のまま。2022811 の収束後の差（上記）が、この限界の現れであることを 1 文足してよい。
8. **spec のバージョンの記録（先頭）**: v1.24 に D47 を書き足す。

## 7. 持ち主の判断が要る点

- `tests/data/cod/extra/2022795.cif`（CC0、998 KB）を足した。`stage1/qpeaks` の同名のファイルと内容が同じ（git の blob が同じ）なので、両方をマージしても衝突しない。Q ブランチは `tests/data/cod/README.md` の表に載せている。このブランチでは README を書き換えず、試験のコメントとこの記録に書いた（衝突を避けるため）。
- 2022795 の C7 の L.S. 0 の試験は通常の試験（3.3 秒）。shelxl が無い環境では他の HFIX の試験と同じく skip。
- 2243994 Deepest hole の KNOWN は、Q のマージ時に外せる（§5）。

## 8. Codex のレビュー（414f99c）の 4 点と直し方

1〜3 は直して試験を足した。4 は直さず、D40 の限界として記録した。

1. **ANIS の名前の先読み**（`insfile._atoms_in_order`）が FRAG〜FEND の中の行を原子として拾っていた。例: `ANIS C1` の後の `FRAG 17`、`C1 1 0 0 0`、`FEND`、そのあとの本物の `C1 1 0.2 0.3 0.4 11 0.03`。修正前は本物の C1 が等方性のまま、名前が「見つかった」ので警告も出なかった。先読みも本の読み込みと同じく FRAG〜FEND を除くようにした。この入力は shelxl でも回し、C1 が異方性になることを確かめた。名前が FRAG の中にしか無いときは、shelxl と同じく「Warning: no match for 1 atoms in ANIS」を出す。試験は `tests/shelxl/test_anis.py` の 2 件と `tests/unit/test_insfile.py` の 2 件。HFIX の名前も同じ先読みを使うので、FRAG の名前は HFIX でも数えない。HFIX の範囲の端に FRAG だけの名前を書いた入力（1573263、`HFIX 13 C2 > C3 C4 > C9`）は、直す前と直した後の takanawa の出力が同じで、shelxl と同じ警告と停止になった。
   - 別件（直していない）: shelxl の .res は FRAG〜FEND を書かないが、takanawa は書く（`write_res` は FRAG の行をそのまま残す）。COD の入力には FRAG が無いので、比べには影響しない。`write_res.py` は今回の範囲外。
2. **HFIX の受け渡しの丸め**（`hfix._g`、`%.6g`）。H に渡す親の sof と U が 6 桁で丸まり、親 10.123456 が H 10.1235 になっていた（書き戻しでは親 10.12346、H 10.12350）。`_g` を `repr(float(x))` の `_exact` に変えた。.res の印字（`write_res` の `%12.5f`、`%11.5f`）は変えていない。試験は `tests/unit/test_hfix_anis_unit.py`（sof 10.123456 と 21.123456 の H が親と同じ値・同じ印字）と、`tests/shelxl/test_hfix.py` の `PARENT_FORMS` の 2 件。修正前の src では両方とも落ちることを確かめた。COD 19 構造（tests/data/cod の 18 件と extra の 2022795）の takanawa の L.S. 0 の .res は、修正の前後でバイト単位で同じだった（時刻の行を除く）。
   - 範囲外として残したもの: AFIX 行の d（`afix_line`、`%6.4f`）も同じ種類の丸めをする。小数 5 桁を超える d を HFIX で書いたとき、H の位置に差が出うるが、未確認。`write_res.afix_line` も 4 桁で書くので、.res の印字は変わらない。
3. **L.S. 0 の比べ合わせの穴**。`same_groups()` は元素を比べていなかった（SFAC の番号を捨てていた）。また、親の原子の欠落や群の外の原子は、どの比べにも入っていなかった。直し: `groups()` が各原子の元素記号（SFAC のラベル）を 4 番目に返し、`same_groups()` が元素を比べる（番号を使う既存の呼び出しはそのまま）。新しい `atoms_of()` と `same_atoms()`（全原子の名前・元素・残基・PART を順に比べる）を L.S. 0 の `check()` に入れた。単体試験（`tests/unit/test_hfix_anis_unit.py`、「the comparison of two .res files」）でレビューの 2 例を確かめた（親の C1 行を消す。H1A の SFAC を 2 から 1 にする）。旧 `same_groups()` は、この 2 例とも通ることを確かめた。
4. **（直さない）D40 の数値安定化の尺度依存**（`refine.py` の `_regularize_unidentifiable_columns`）。指摘: 消す条件 `N[j,j] < eps·n·max(diag N)` は最大の対角に対する相対の閾値なので、パラメータの単位の取り方で、識別できる小さな方向まで消しうる（例: N = diag(1, 1e-16)、右辺 (1, 1e-16) で第 2 列が消える。変数を x = diag(1, 1e8)·z と取り替えると消えない）。判断（オーケストレーター）: 実際に当たるのは、鏡映の対称点に近いねじれ角のような微分がほぼ 0 の方向で、通常のパラメータの対角の幅は閾値に届かず、COD の比べでも main からの変化は無い。直すと D47 で止めた調べになるので、今回は直さず、D40 の限界として記録する。コードは変えない。

### 試験の結果（直したあと、a4b8f75）

| 実行 | 結果 | 時間 |
|---|---|---|
| unit の insfile・hfix・symmetry（`tests/unit/test_insfile.py`、`test_hfix_anis_unit.py`、`test_hfix_symmetry.py`） | 210 passed | 3.13 秒 |
| `tests/unit` 全体（shelxl を使わない） | 871 passed | 16.43 秒 |
| shelxl の `test_hfix.py`、`test_hfix_cod.py`、`test_anis.py`、`test_syntax.py`（通常） | 440 passed、8 skipped、18 deselected | 885.76 秒 |
| `python -m pytest -q`（通常） | 1654 passed、18 skipped、288 deselected、3 xfailed、6 warnings | 1121.35 秒 |
| `python -m pytest -q -m slow` | 272 passed、1675 deselected、16 xfailed、1 warning | 567.13 秒 |

- 直す前（816b4ce の記録）と比べて、通常は 1638 から 1654（新しい試験 16 件: unit 12、shelxl 4）、slow は deselected が 1659 から 1675 に増えた（同じ 16 件）。失敗は 0。xfail と warning は変わらない（通常の 6 warnings と slow の 1 warning は、前の記録と同じ RuntimeWarning と KNOWN の通知）。
- 直す前の src に対して、新しい試験のうち ANIS の FRAG（unit 2、shelxl 2）と sof の桁（unit 2、shelxl 2）は落ちることを確かめた。
- COD 19 構造の takanawa の L.S. 0 の .res は、修正の前後でバイト単位で同じ。
