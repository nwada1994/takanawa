# 出力の全体のレビューの直し（step L-6r、2026-11-24。前半は §1〜§8、後半は §9 以降）

出力のステップ L-0〜L-6o を通して読んだレビュー（Opus 5.5 の high、main 5e483695、読み取りだけ。指摘の要点は §1）の指摘のうち、**MORE の読み方（1-1、6-1）、restraint の名前の順（1-2、6-2）、su を書くかの判定（1-3 の su の部分、6-3）** と、それに関わる試験（5 の 3 点）を直した。CGLS の conjugate gradient の行、名指しの漏れ、`**` の形、比べの道具は L-6r の後半の範囲で、ここでは触っていない。実装は `src/takanawa/listing_values.py`（`level_of`、`listing_level`、`restraint_table_level`、`esds_solved`、`su_written`）、`listing.py`（`display_name`、`part_mark`）、`cycle_tables.py`、`job.py`、`bond_listing.py`、`geometry_listing.py`、`hydrogen_listing.py`、`peaks_listing.py`、`atom_listing.py`、`refine.py`、`shelx/insfile.py`。

## 基準

- main のコミット: 9797699f（spec v2.02、D-123、decisions D119）から。ブランチ `output/l6r-review`。shelxl: SHELXL 2025/1（`-t1`、`SHELXL_MEM=2g`）。
- **shelxl を試験の外で回したのは 3 回**（前半。後半は別に 3 回で §9。`out/l6r/` の下。どれも `probe.ins_text` の入力に足した命令だけ）:
  1. `out/l6r/shelxl-A`: MORE −2 に DFIX・DANG・SIMU・DELU を足して L.S. 2（初めの Summary が MORE −2 で出るか）。
  2. `out/l6r/cgls`: CGLS 3 に BOND $H、CONF、HTAB（探索と `HTAB C3 O1`）、MPLA、RTAB の DIST・ANGL・TORS を足した入力（CGLS の su、conjugate gradient の行の形。後半が同じ出力を使う）。
  3. `out/l6r/shelxl-C`: MORE −1 に同じ restraint を足し、UNIT を原子に合わない数にした入力（MORE −1 で初めの Summary が出ないこと、`Unit-cell contents` が UNIT の不一致で出ること）。
  足した比べの試験（`tests/shelxl/`）は試験の中で shelxl を回す（数えない）。
- 保存した 40 入力（`out/listing-survey/` の 28 と `out/l6survey/` の 12）を main と今のブランチで回して比べた（`scripts/dev/probe_listing_format.py l6r/before`、`l6r/after`）。**40 入力の .lst・標準出力・.res・.fcf はどれも変わらない**（日時と時間・メモリの数を除く）。40 入力に負の MORE、PART と EQIV を一緒に使う restraint、CGLS が無いため。変わるはずの入力は別の 15 入力で前後を比べた（§5）。

## 1. レビューの指摘と、前半と後半で扱ったもの

| 指摘 | 内容 | 前半 | 後半 |
|---|---|---|---|
| 1-1【高】 | 負の MORE（−1、−2）で、shelxl が書く H の生成の表と `Unit-cell contents` を takanawa は書かない | 直した（§2）。MORE の読み方を 1 つにした（6-1） | |
| 1-2【中〜高】 | restraint の名前で PART の文字と対称の番号の順が shelxl と逆（`C2_$1^a`） | 直した（§3）。名前を作る所を 1 つにした（6-2） | |
| 1-3【中】 | CGLS で BOND・幾何の表と FVAR の su を書く。conjugate gradient の行を書かない | su の部分を直した（§4）。su を書くかの判定を 1 つにした（6-3） | conjugate gradient の行と `Mean shift/esd` を shelxl の形に（§10）。Iterations・Ratio・Memory は名指す。classical Flack は確かめた（§10.4） |
| 1-4【中】 | MORE 3 の `Most Disagreeable` の行の数（takanawa 50、shelxl 約 100） | | 直した: MORE 2 以上で 99、それ以下で 50（過去の出力 14434 本。§12.1） |
| 1-5【中】 | L.S. 0 で入力の osf を保つときの 2 つの尺度（R1 などと `Most Disagreeable`・`Analysis of variance`） | | k が 0.5% 以上違うときに名指す（後の直しで 1% から 0.5% に。§20）。試験は osf 2.0・0.5・0.3852（§12.2） |
| 1-6【低〜中】 | FMAP −2（穴を含む Q の表）を L-6e で比べていない | | 比べた。違い無し。試験を足した（§12.3） |
| 1-7【低】 | classical Flack の su が 0.0005 未満の `(0)` と |x| の 99.999 の切り | | 警告を外した。shelxl は `(0)`・`(999)`・`-99.999` を書く（§12.4、§20） |
| 2-1【中】 | 比べの道具が片方だけの行の前後の空行を見ない | | 直した: takanawa だけの行を数え、前後の空行を比べる。40 入力で回して直した（§14.1、§14.2） |
| 2-2【低】 | 節の順は shelxl と同じ | （確かめただけ） | |
| 2-3【低】 | 標準出力の policy の警告が `Read instructions and data` の前 | | 直した（shelxl の `**` 2259 行はどれも後。§15.1） |
| 3-1【中】 | FVAR の su が .lst に 2 つ（パラメータの表と `Free variables`） | CGLS の su だけ外した（§4） | `Free variables` を警告にした。2 つの su の違いは記録（§13） |
| 3-2【低】 | OSF の値が 2 つ（.res の FVAR とパラメータの表） | | 記録だけ（収束すれば同じ） |
| 3-3【低】 | 新しい EQIV の番号が .lst（欠番を埋める）と .res（最大 + 1）で違う | | shelxl の .lst 338 本と 3 回目の shelxl で、どちらも最小の空き番号。.res を直した（§11.4） |
| 4-1【中】 | `Free variables` の塊は shelxl に無く `**` でない | | `**` の警告にした（§13） |
| 4-2【中】 | ` note:` の行が shelxl に無く `**` でない | | `**` の警告にした（§13） |
| 4-3【低〜中】 | policy の MORE の警告文と spec §5 の MORE の行が古い | | 警告文を直し、確かめた値では出さない（§15.2）。spec は §17 の案 |
| 4-4【低】 | 古い文（`GUI が読む行だけ`）、spec §9.1 に HTAB の行が無い | | docstring を直した（§15.3）。spec は §17 の案 |
| 4-5【低】 | L-6e の `Analysis of variance` の文は L.S. 0 で正しくない（1-5） | | §12.2、§17 |
| 5 | 負の MORE、PART と EQIV の名前、CGLS の su を試していない | 足した（各節の「試験」） | |
| 5 | `Analysis of variance` の比べが緩い | | 許容、割合、群を強めた。強めても通る（§14.3） |
| 5 | Windows の改行 | | 決まり（spec §3）にそろえて試験を足した。Windows の shelxl は未確認（§15.4、§19） |
| 6-1〜6-3 | MORE の読み方、名前、su の判定が複数 | 1 つにした | |
| 6-4 | EXTI の二重読み、HKLF の後の判定、結合表の作り直し、使っていない引数 | | 直した（§15.5） |
| 前半が見つけた差 | torsion が無い `CONF` の見出し、H...A が遠い `HTAB D A` | 名指した（§4.3） | 直した（§11） |

## 2. MORE

### 2.1 前と後

前: MORE の読み方が 5 通りあり、負の MORE と読めない MORE で節ごとに食い違っていた。

| 読む所 | 前 |
|---|---|
| `listing_values.more_level(ins)` | 実数（最後の MORE、無ければ 1、数のない MORE は 0、読めない語は NaN）。`more >= 2`、`more == 0` で節を決める所が多い |
| `_RestraintTables.configure` | `.ins` の MORE 行を自分で読み直して `self.more`（0、1、3）と `more_unverified` を決める |
| `cycle_tables.table_level` | 整数部分（−1 は −1、NaN は 1）。パラメータの表・相関は `abs` で、H の表（`>= 2`、`< 1`）と相関の毎サイクル（`>= 2 or == -2`）は符号つきで決める |
| `MORE_OBSERVED_REFLECTION_LISTINGS` と `rejection_listing`・`inconsistent_listing` | 実数のまま `== 0`、`>= 3` |
| `job._print_model`、`_unit_cell_section` | 実数のまま `>= 2`、`!= 0` |

その結果、読めない MORE（NaN）では初めの Summary は MORE 2 以上として書き、H の表とパラメータの表は MORE 1 として書いた。

後: **1 つの読み**にした。

- `listing_values.more_level(ins)`: `.ins` の MORE の数（最後の HKLF の前の MORE、これまでどおり）。警告が値を名指すために残す。
- `listing_values.level_of(more)`: **節を決めるレベル**。`abs(int(MORE))`（整数部分の絶対値。shelxl は MORE 2.5 を 2 と読み、MORE −1・−2 は MORE 1・2 と同じ節を書く）。数でない MORE（NaN）と ±inf は 1。
- `listing_values.listing_level(ins)`: `level_of(more_level(ins))`（`ins` が None なら 1）。
- `listing_values.restraint_table_level(more)`: restraint の表だけの別の写像（0、1、3 と「確かめていない値」）。ここも同じ `more_level` の数から作る（`configure` の自前の読みを無くした）。
- `cycle_tables` のパラメータの表の行、相関の規則、`job` の H の表（毎サイクル `>= 2`、最終の前 `>= 1`）、`Unit-cell contents`（`>= 2`）、初めの Summary（`>= 2`、見出しだけは `>= 3`）、結合表と MORE 0 の節、`Floating origin` の空行、反射の表（`Why rejected`、`Inconsistent equivalents`）の条件は、**すべて `level_of` を通す**。

読めない MORE（`MORE abc`）は、どの節も MORE 1 として書く（前: 初めの Summary だけ MORE 2 以上）。restraint の表は、値が確かめていない側（`RESTRAINT_TABLE_CHECKED` に無い）なので、これまでどおり全行を書いて名指す。`MORE 0.5`（整数部分 0）は、MORE 0 の節（サイクルの見出しなし、結合表なし、ATOM の表なし）を書く（前: サイクルの見出しだけ restraint の表の側の値で決め、MORE 0 と違った。どちらも確かめていない値で、`Warning: the parameter table and the correlation matrix for MORE 0.5 are not verified` が出る）。

`input_echo`（`job.py`）は `.ins` の字面の `MORE 0` で echo を止める別の読みで、そのまま（shelxl の出力で確かめた形。`MORE 0.5` や数のない MORE で止まるかは確かめていない）。`MORE_OBSERVED_REFLECTION_LISTINGS` は「見た値の一覧」で、読みではない。

### 2.2 shelxl で確かめたこと

| 節 | MORE −1 | MORE −2 |
|---|---|---|
| H の表（`Idealized hydrogen atom generation`） | 最終の構造因子の計算の前に 1 回（MORE 1 と同じ。`out/listing-basics/probe_more_minus1/shelxl/t.lst` の 188 行） | 各サイクルの前と最終の前（MORE 2 と同じ。`probe_more_minus2` の 132、178、216、254 行） |
| `Unit-cell contents` | 書かない。UNIT が原子に合わないときは、警告（`Cell contents from UNIT instruction and atom list do not agree`）の後に書く（MORE 1 と同じ。`out/l6r/shelxl-C`、**shelxl 3 回目**） | 書く（`probe_more_minus2` の 122 行）。UNIT の不一致は見ていない |
| 初めの Summary of restraints | restraint があっても書かない（`out/l6r/shelxl-C`） | restraint があれば書く（`out/l6r/shelxl-A`、**shelxl 1 回目**。形は MORE 2 と同じ） |
| 相関の表 | 最後のサイクルだけ（MORE 1 と同じ） | 各サイクル（MORE 2 と同じ） |
| パラメータの表 | MORE 1 と同じ行（`test_listing_atoms.py` の `MOVED_MORE_2` など、L-6c から） | MORE 2 と同じ行 |
| `Why rejected` などの反射の表 | MORE 1 と同じ（L-6b から） | **MORE 1 と同じ**（今回、`test_synthetic_input_with_every_reason_for_every_more[-2]` で shelxl と比べて合った。前は「見ていない値」として名指していたので、`MORE_OBSERVED_REFLECTION_LISTINGS` に −2 を足した） |

直す前の takanawa: MORE −1 は最終の前の H の表を書かず、MORE −2 は各サイクルと最終の前の H の表、`Unit-cell contents`、初めの Summary を書かなかった（`out/l6r/extra/before/more_minus{1,2}`、`more_minus2_restraints`）。後: どちらも shelxl の節と同じ見出しの並び・空行（`listing_format_check`、`listing_diagnostics_check` の形の比べで差 0）。

### 2.3 確かめられず名指した形

- **MORE −2 で UNIT が原子に合わない入力の `Unit-cell contents`**: 書くが `Warning: Unit-cell contents written for MORE -2 (SHELXL's form is not verified)` で名指す（前は MORE −1 も、MORE 0 の不一致も名指していた。−1 は 3 回目の shelxl で確かめたので名指さなくなった。MORE 0 の不一致は前と同じ）。
- **MORE −3 以下の値**: `abs` で MORE 3 以上と同じ節を書く（前は MORE 1 の側で書いていた）。確かめていない値で、パラメータの表・相関の警告（`more_verified`）と反射の表の警告（`MORE_OBSERVED_REFLECTION_LISTINGS`）が名指す。
- **MORE −1・−2 の restraint の表の行の選び**: `RESTRAINT_TABLE_CHECKED` に −2、−1 があり（前から確かめた値）、MORE 1 の側で書く。

### 2.4 試験

- 単体 `tests/unit/test_listing_more.py`（40）: `level_of` の表、`listing_level`（最後の MORE、HKLF の後の MORE、数のない MORE は 0、読めない MORE は 1）、`restraint_table_level`、各 MORE（−2、−1、0、1、2、2.5、3）の H の表・`Unit-cell contents`・相関・初めの Summary の数、−2 と 2 の見出しの並び、`Unit-cell contents` の名指し（−1、1、−2）。
- shelxl との比べ（`tests/shelxl/`）: `test_listing_atoms_compare.py::test_converged_probe_agrees_with_shelxl` に MORE −1、−2（パラメータの表、相関の表の数、ATOM の表）、`test_listing_format_compare.py::test_a_negative_more_writes_the_sections_of_its_absolute_value`（`Unit-cell contents` と H の表の数、空行、節の数）、`test_listing_diagnostics_compare.py::test_a_negative_more_writes_the_diagnostic_sections_of_its_absolute_value`（初めの Summary、H の表、形と空行）、`test_listing_reflections_compare.py` の MORE −2。

## 3. 名前

### 3.1 前と後

shelxl は `名前_残基番号^PART の文字_$n` の順で書く（`out/restraint-names/eqiv_parts/t.lst:151` の `DFIX C1^a C2^a_$1`、`eqiv_part0/t.lst:148` の `DFIX C1 C2^a_$1`。残基と PART は `O2B_3^b`、残基と対称は `C4_1_$1`）。負の PART の文字は絶対値（`negative_parts/t.lst`、`eqiv_negative`: PART −1 は `^a`）。

前: 名前を作る所が 8 つで、順と負の PART の扱いが違った。

| 所 | 前の形 |
|---|---|
| `listing.restraint_atom`（restraint の表、初めの Summary、rms と表の警告） | `名前_残基_$n^a`（**対称が PART の前**） |
| `bond_listing.Operators.name`、`geometry_listing._plain_name` | `名前_残基^a_$n`（正しい順） |
| `geometry_listing._plain_name_no_part`（.res の HTAB） | `名前_残基`（PART なし） |
| `hydrogen_listing._name`、`peaks_listing.mark` | PART の文字を 26 文字までに限る |
| `refine.display_labels`、`atom_listing.listed_names` | PART の文字を 26 に限らない（`chr(ord('a') + abs(part) - 1)`） |
| `shelx/insfile.display_name` | PART が正のときだけ文字（`atom.part > 0`）、名前は大文字にしてから要素の大文字小文字を直す |

後: `listing.display_name(name, element, residue=0, part=0, symmetry=None)` が **名前を作る唯一の関数**（`名前_残基^a_$n`）。`listing.part_mark(part)` が PART の文字（`^a`。絶対値の文字、0 と 26 より大きい PART は無し）。上の 8 つはすべてこれを通す（`peaks_listing.mark` は `part_mark` の別名）。

- 変わった出力は **PART の付いた原子に EQIV の対称が付く restraint の名前**だけ（初めの Summary の対、`Disagreeable restraints` の行、`R.m.s. bond length` の警告）。`C2_$1^a` が `C2^a_$1` になる。
- `insfile.display_name` は、AFIX の連結の誤りなどの文言の名前で、**負の PART に文字を付けない**形のまま（shelxl の文言は正の PART だけ見ていた。`docs/findings/hfix.md` の 27 行）。この関数は `atom.name.upper()` を渡す（大文字にするのはこれまでどおり、ここだけ）。
- PART の文字が 26 を超える所（PART 27 以上）は文字を付けない。前は 2 つの所が文字を付けない、6 つの所が `{` などの文字を付けていた。確かめていない値。
- 3 つ全部が付く形（残基と PART と対称）は shelxl の出力に無い。順は 2 つずつの形（`O2B_3^b`、`C4_1_$1`、`C2^a_$1`）と同じ並びで書く。

### 3.2 試験

- 単体 `tests/unit/test_listing_names.py`（21）: `display_name` の表、各所が同じ名前を返す、PART の pivot の H の名前、PART と EQIV の restraint（PART 1、−1、`C1^a C2_$1^a` の入力）の表と初めの Summary の名前。
- shelxl との比べ `tests/shelxl/test_restraint_names.py::test_an_equivalent_of_an_atom_in_a_part_is_named_in_the_order_of_shelxl`（保存した `eqiv_parts`、`eqiv_part0`、`eqiv_tag_a_after`、`eqiv_tag_b_before`、`eqiv_tag_b_after`、`eqiv_negative`）: 初めの Summary の対と `Disagreeable restraints` の行が shelxl と同じ（前は 6 つとも落ちる）。

## 4. su

### 4.1 前と後

前: su を書くかを 3 通りで決めていた（ATOM の表 `_atom_table_has_esds`: 1 サイクル以上で CGLS でない。BOND と幾何の表: `bool(result.cycles)`。`Free variables`: いつも書く）。CGLS で ATOM の表は esd を書かず、BOND・CONF・RTAB・HTAB・MPLA と `Free variables` は書いた。

shelxl の CGLS（`out/l6r/cgls/shelxl/t.lst`、比べの試験）:

- ATOM の表に esd の行が無い（前から）。パラメータの表と相関の表も無い（前から）。
- BOND の表の行は L.S. 0 と同じ形（`O1        1.7615          `、距離は小数 4 桁で括弧なし）、RTAB は `6.4147  C1 - C2`、`113.08  C1 - C2 - C3`、`3.29  C1 - C2 - C3 - O1`、MPLA の平面と偏差にも括弧がない。COD 2244206 の CONF の torsion、HTAB の探索の表、COD 2023085 の `HTAB D A_$n`（EQIV）の行も同じ（比べで形と値が合った）。

後: `listing_values.su_written(ins, cycles)` が**唯一の判定**（1 サイクル以上、かつ CGLS でない）。`job._su_written(result)` から、ATOM の表（`_print_atoms`、最後の `Final Structure Factor` の前の空行の数）、BOND の表（`bond_lines` の `has_su`）、幾何の表（`Measure` の `has_su`）が同じ判定を使う。`Free variables` の塊は `esds_solved(ins)`（CGLS でない）で su を書き、CGLS では見出しを ` Free variables: value`、行を ` FVAR 2  0.61129` にする（L.S. 0 では前と同じく su を書く。**この塊は takanawa だけの行で、D119 の 2 で後半が `**` の形にする。L.S. 0 の su の扱いはそのとき決める**）。CGLS の最後のサイクルの行列が特異のときの `the esds ... are those of the last cycle` の警告は、esd を書かないので CGLS では出さない。

### 4.2 試験

- 単体 `tests/unit/test_listing_su.py`（10）: `su_written` と `esds_solved` の表（CGLS が最後の命令のときだけ False）、L.S. 2 と CGLS 2 の BOND・RTAB・MPLA の su の有無、`Free variables` の見出しと行、L.S. 0 は前のまま。
- shelxl との比べ `tests/shelxl/test_listing_geometry_compare.py`: `test_cgls_writes_the_tables_without_su_as_ls_0_does`（COD 2244206、CGLS 2。CONF・RTAB TORS・MPLA・HTAB の探索）、`test_cgls_writes_the_specified_hydrogen_bonds_without_su`（COD 2023085。CONF 2.4・DIST・ANGL・`HTAB D A_$n`）、`test_cgls_writes_distances_angles_and_planes_without_su_in_the_form_of_ls_0`（probe、収束まで）。main では前の 2 つが落ちる（括弧つきの su）。

### 4.3 確かめられず名指した形、後半に渡すこと

- CGLS の conjugate gradient の行（`Conjugate gradient solution of sparse normal equations`、`  1 Iterations   Ratio of residuals =  0.00000   Maximum memory (B) =      456`、`Parameter shifts / values:     OSF -0.00139/0.38475   FVAR  2  -0.00064/0.59936`）は `out/l6r/cgls/shelxl/t.lst` の 137〜139、152〜154、167〜169 行（サイクルごと）にある。takanawa は書かず、`Mean shift/esd` の行を代わりに書く（後半）。
- probe の `CONF`（torsion が 1 つもない入力）は、shelxl が見出しを書かず takanawa は `Selected torsion angles` の見出しだけを書く（`DIST` の前の空行が 2 と 3）。probe の `HTAB C3 O1`（H...A が 5.6 Å）は shelxl が `** No suitable H-bond found for C3...O1 = 5.647 A **` と書き、takanawa は行を書く。**どちらも CGLS の差でなく、L.S. 0 や L.S. 3 でも同じと思う（確かめていない）。範囲の外なので触っていない**。

## 5. 保存した 40 入力の前後と、変わるはずの入力

- 40 入力: 差 0（`out/l6r/compare_runs.py`: 日時、時間の行、メモリの数を除く .lst、標準出力、.res、.fcf の行の比べ）。
- 変わるはずの 15 入力（`out/l6r/extra/before`、`after`。before は main の `src`。11 入力が変わった）の違いは、期待どおりこれだけ:
  - `more_minus1`: 最終の前の H の表が増える。`more_minus1_unit`: H の表が増え、`Unit-cell contents written for MORE -1 ... not verified` の警告が無くなる。
  - `more_minus2`: 各サイクルと最終の前の H の表、`Unit-cell contents` が増え、反射の表の「MORE −2 は確かめていない」の警告が無くなる。`more_minus2_restraints`: 加えて初めの Summary が増える。
  - `eqiv_parts`、`eqiv_part0`、`eqiv_negative`、`eqiv_tag_a_after`、`eqiv_tag_b_before`、`eqiv_tag_b_after`: restraint の名前（`C2_$1^a` が `C2^a_$1`）。
  - `cgls`: BOND の表、RTAB、MPLA の su、`Free variables`。
  - 変わらない: `eqiv`、`eqiv_part_after`、`eqiv_part_before`、`negative_parts`。

## 6. spec の直しの文案（持ち主が了承してから、オーケストレーターが書く）

**§9.3 の .lst の節の条件（MORE の段落）の案**:

> 節を書く条件の MORE は、整数部分の絶対値（`level_of`）で読む。MORE −1 と −2 は MORE 1 と 2 と同じ節を書く（H の生成の表、`Unit-cell contents`、初めの Summary、パラメータの表、相関の表、反射の表。D-124）。数でない MORE は MORE 1 として書く（警告で名指す）。restraint の表だけは、確かめた値（−2、−1、0、1、1.5、2、2.5、3、3.5、4、5）の外では全行を書いて名指す。

**§9.3 の名前の段落の案**:

> 原子の名前は、restraint の表、結合表、幾何の表、H の表、Q の表、ATOM の表のすべてで `名前_残基^PART の文字_$n` の順に書く（`C2^a_$1`）。PART の文字は PART の絶対値の文字（PART −1 も `^a`）。1 つの関数で作る（D-124）。

**§9.3 の su の段落の案**:

> su は、1 サイクル以上の最小二乗で、CGLS でないときだけ書く（ATOM の表の esd の行、BOND・CONF・RTAB・HTAB・MPLA の su）。CGLS では、shelxl に合わせて書かない（D-124）。

**D-124 の案**: 「出力の全体のレビューの直し（前半）。MORE の読み（`level_of`）、名前を作る関数（`display_name`）、su の判定（`su_written`）をそれぞれ 1 つにした。MORE −1・−2 は MORE 1・2 と同じ節を書く（shelxl の出力で確かめた）。restraint の名前は PART の文字の後に対称の番号を付ける（shelxl と同じ）。CGLS は BOND・CONF・RTAB・HTAB・MPLA の su を書かない（shelxl と同じ）。」

## 7. 後半に渡すこと、持ち主に聞くこと

後半に渡すこと:

- CGLS の conjugate gradient の行と、`Mean shift/esd` を書かない形: `out/l6r/cgls/shelxl/t.lst`（§4.3）。
- `Free variables` の塊（takanawa だけの行、D119 の 2）は、この前半で CGLS の su だけ外した。L.S. 0 では su（`0.01281` など。shelxl に対応する行は無い）を書いたまま。`**` の形にするとき、L.S. 0 の su をどうするか決める。
- CGLS の classical Flack（`absolute_structure.ordinary_classical`）の su は、CGLS でも全行列から出して書く。shelxl の CGLS の Flack の行は見ていない（probe は中心対称）。確かめるなら非中心対称の CGLS の入力が要る。
- MORE のコード上の読み: `input_echo` の `MORE 0` の判定（字面）、`policy.py` の MORE の警告文（4-3。今は −1・−2 を含めて「MORE 0 のとき…」と読めるまま）は触っていない。
- 見つけた差（CGLS と関係ない）: torsion が 1 つもない `CONF`、H...A が遠い `HTAB D A`（§4.3）。

持ち主に聞くこと: なし（確かめられない形はすべて確かめた形のとおりに書き、警告で名指した）。

## 8. 試験の結果

製品のコードの最後のコミット cfe3e744 で回した（そのあとは文書だけのコミット）。

- 単体（`tests/unit`）: **3360 passed**、0 failed（main の 3289 から 71 増: `test_listing_more.py` 40、`test_listing_names.py` 21、`test_listing_su.py` 10）。
- 全体（`PYTHONPATH=src SHELXL_MEM=2g pytest -q`、1 時間 11 分 40 秒）: **5298 passed、18 skipped、2 xfailed、0 failed**（606 は slow で外れる。警告 5 件は前と同じ種類）。L-6o の記録（5204）から 94 増えた。この前半で足したのは 87（単体 71 と、shelxl と比べる 16: 負の MORE 6、名前 6、CGLS 3、MORE −2 の反射 1）で、残りの 7 は L-6o のあとの main の試験。
- slow（`-m slow`、26 分 25 秒）: **590 passed、16 xfailed、0 failed**（警告 2 件は `fourier_check.py` の `Q peak list no longer differs`: COD 2244034 と 2237875 の記録で、今回の変更と関わらない）。全体と slow は同時に回した。
- shelxl を試験の外で回した回数: **3 回**（§基準）。

---

# 後半（2026-11-24）: CGLS の行、名指しの漏れ、`**` の形、比べの道具ほか

前半が残した指摘（1-3 の conjugate gradient の行、1-4〜1-7、2-1〜2-3、3-1〜3-3、4-1〜4-4、5 の残り、6-4）と、前半が見つけた 2 つの差（torsion が無い `CONF`、H...A が遠い `HTAB D A`）を直した。持ち主の決定は decisions D119（指摘の全部を L-6r で直す。takanawa だけの行は `**` の形にする。CGLS は shelxl に合わせる）。コミットは製品のコードの最後が §18、文書だけがその後。

## 9. 後半の基準と shelxl の回数

- ブランチ `output/l6r-review`、前半の最後 a9c75aff から。shelxl は SHELXL 2025/1（`-t1`、`SHELXL_MEM=2g`、鍵を取る `takanawa.dev.shelxl.run` を通す）。バイナリの解析はしていない。
- **shelxl を試験の外で回したのは 3 回**（`out/l6r/` の下。入力はどれも保存した非中心対称の 1 構造 `out/listing-survey/noncentro`（P212121、3786 反射、228〜230 パラメータ、riding の H あり）に命令を足したもの）:
  1. `out/l6r/s1`: `CGLS 3`、`EXTI 0.01`、FVAR 2〜8（O7・O8・N3・O3 の占有率が FVAR 2〜5。FVAR 6〜8 はどの原子も使わない）、`HTAB D A` を 36 組（炭素の D 6 つ × 受容体 6 つ）。CGLS の各行（EXTI と 8 個のパラメータの折り返し）、非中心対称の CGLS の Flack、`HTAB D A` の条件。
  2. `out/l6r/s2`: 1 に `TWIN` と `BASF 0.2` を足したもの（230 パラメータ）。BASF の行と、BASF・EXTI・FVAR の並び。
  3. `out/l6r/t3`: EXTI を外した CGLS 3（takanawa が受け付ける形）に、名前なしの `HTAB`（探索）、`HTAB D A` の 15 組、`EQIV $1`・`EQIV $3`（使わない操作。欠番 $2 を作る）を足したもの。`HTAB D A` の境、.res の EQIV の番号、takanawa との比べ（CGLS の `Max. shift` などの行）。
  足した比べの試験（`tests/shelxl/`）は試験の中で shelxl を回す（数えない）。
- 保存した過去の出力は、shelxl の .lst 6610 本の標準出力（`**` の位置）、CGLS の .lst 39 本、`Most Disagreeable` の表のある .lst 14434 本、.ins に隙間のある EQIV を持つ .lst 338 本を使った（内容が同じものは 1 本に数えた）。CCDC の値は写していない。

## 10. CGLS の各サイクルの行（指摘 1-3、D119 の 3）

### 10.1 shelxl の形

CGLS のサイクルで shelxl は、`Weight =` の後に次の塊を書き、`Mean shift/esd` の行を書かない（name.lst も標準出力も）。

```
 Weight = 1 / [ ... ]   where  P = ( ... ) / 3

 Conjugate gradient solution of sparse normal equations
   1 Iterations   Ratio of residuals =  0.00000   Maximum memory (B) =      456
 Parameter shifts / values:     OSF -0.00139/0.38475   FVAR  2  -0.00064/0.59936 

 Max. shift = 0.026 A for H3C        Max. dU =-0.001 for C3        
```

- 標準出力は `Max. shift` の行（78 桁まで空白で埋める）だけで、conjugate gradient の 3 行も `Mean shift/esd` の行も無い（`out/l6r/s1/shelxl/stdout.txt`）。
- `Iterations` の行は `"%4d Iterations   Ratio of residuals = %8.5f   Maximum memory (B) = %8d"`（行頭の空白なし）。
- 空行: `Weight` の後 1、`Parameter shifts` の後 1、`Max. shift` の後 2（次のサイクルの見出し）。L.S. の `Mean shift/esd` と `Max. shift` の間の空行と同じ置き方。

### 10.2 `Parameter shifts / values` の規則

過去の出力 3125 行（OSF だけ 2703、OSF と FVAR 2・3 が 400、FVAR 2 まで 21、OSF と SWAT 1・2 が 1）と、3 回の shelxl（OSF、FVAR 2〜8、BASF 1、EXTI の 10 項目まで）から:

| 決まり | 内容 |
|---|---|
| 入るもの | OSF、使う FVAR と**使わない FVAR**（shift は `0.00000`、値は入力のまま）、BASF、EXTI、SWAT。原子のパラメータ（座標、U、sof、riding の torsion）は入らない（パラメータの表の OSF〜SWAT の行と同じ集まり） |
| 並び | OSF、FVAR 2…、BASF 1…、EXTI、SWAT 1、2（パラメータの表の並びと同じ。BASF と EXTI の並びは 2 回目の shelxl で確かめた。EXTI と SWAT は一緒に使えない） |
| 形 | `OSF ` + `%.5f/%.5f`、`FVAR %2d  `、`BASF %2d  `、`SWAT %2d  `（名前の欄は 9 桁）、`EXTI     `（EXTI と空白 5）に続けて shift/値（shift は適用した値の変化で符号つき。`-0.00000` も出る）。値は適用した後の値 |
| 行 | 先頭は ` Parameter shifts / values:     `（空白 5）、次の行は空白 1 から。項目の間は空白 3、行末は空白 1。先頭の行に 3 項目、次の行に 4 項目（10 項目の run で確かめた）。takanawa は幅 120 桁で折り返す（shelxl の幅は分からない。3 項目と 4 項目の行は 106〜115 桁で、どの符号の組み合わせでも同じに折れる） |
| OSF の shift | 入力の FVAR 1 から（入力が 1.0 のときは shelxl が推定した尺度から）の変化 |

`cycle_tables.ListedParameter` に `change`（値の単位での shift。OSF は適用後の値 − 前のサイクルの値、FVAR は勾配と shift の積、BASF・EXTI・SWAT は shift）を足し、`listing.parameter_shift_lines` が書く。takanawa の CGLS で出るのは OSF と FVAR だけ（EXTI・SWAT・TWIN と CGLS は `policy` が拒む。`policy.py` の `_check_correction` と `_check_twin` の `blocked`）。ほかの形は shelxl の出力で確かめた形を試験（`tests/unit/test_listing_cgls.py`）が逐語で比べる。

### 10.3 takanawa に同じ量が無いもの

- **Iterations**: shelxl の共役勾配の反復数（過去の出力で 1〜55）。takanawa は全行列を 1 回で解くので **1** と書く。
- **Ratio of residuals**: 共役勾配が届いた残差の比（`0.00000` か `0.00001`）。直接に解くので **0.00000**。
- **Maximum memory (B)**: shelxl の疎行列の記憶。takanawa は持たないので **0**（D-89: 測れないものは 0）。参考: restraint の無い入力では **7n + 1**（n はパラメータの数）に 5 通りとも合う（n = 56、65、228、229、230）。restraint のある 30 通り（n と記憶と restraint の数の組）は全部 7n + 1 より大きい（restraint の数と形による。n = 109 の run は 807〜1107）。式は使わない（restraint のある入力では合わず、測った値のように見えてしまう）。
- **CGLS で MORE が 1 でないとき**（0、2、3、−2）は、conjugate gradient の行を MORE 1 と同じに書き、`Warning: CGLS with MORE %g: ... were seen with MORE 1 only, and are written as for MORE 1` で名指す（見た shelxl の CGLS の .lst 35 本は MORE が無い入力だけ）。
- 名指しは **CGLS の命令の警告 1 つ**（`policy.py`。入力に CGLS が何行あっても 1 行ごと）: `Warning: CGLS is solved by full-matrix least squares (line 13): the lines of each cycle that SHELXL's conjugate gradients write give 1 iteration, a ratio of residuals of 0.00000 and a maximum memory of 0, which are not SHELXL's figures`。shift と値は takanawa の全行列の解のもの（shelxl の CGLS は 1 反復で止まる入力が多く、サイクルごとの値は一致しない。前からの差で、spec §5 の CGLS の行にある）。

### 10.4 非中心対称の CGLS の classical Flack

shelxl は CGLS でも `Flack x =    0.079(116) by classical fit to all intensities` と Parsons の行を書く（`out/l6r/t3/shelxl/t.lst`）。takanawa は全行列から su を出して書く。同じ構造で比べるため、shelxl の CGLS 3 の最後の .res を `L.S. 0` の入力にして takanawa で回すと `0.082(115)`（shelxl `0.079(116)`、R1 と wR2 は同じ）。x で 0.003、su で 1 の違いがある（L.S. では同じ構造で `0.084(107)` どうしが一致する）。原因は調べていない（収束していない CGLS の最後の座標を .res から読み直したことなど）が、su の式は L.S. と同じ関数で、違いは最後の桁の範囲。**名指さない**。Parsons の警告（takanawa は書かない）は前のまま。

### 10.5 そのほかの違う行

`out/l6r/formdiff.py`（数を # にして .lst の行の並びを比べる）で、CGLS 3 の shelxl と takanawa（`out/l6r/t3`）は、次を除いて行の形と空行が同じ: 起動の説明の段落と X-H の説明の段落（書かない決まり）、`Memory required` の欄の幅（takanawa は測った値）、`Most Disagreeable` の行の数（§12.1）、`Parsons` の行（名指す）、前に ` note:` と `Free variables` だった行（§13）。最後のサイクルの後と `Final Structure Factor` の辺りに、CGLS だけの違いは無かった。`Max. shift` と `Max. dU` の規則は L.S. と同じ（`Max. shift` の原子は riding の H も含む: `H10C`、`H3C`。`Max. dU` の原子は H を含まない: `N3`、`C3`、`O3`。桁は `%6.3f`。takanawa は同じ関数で書く）。

### 10.6 試験

- 単体 `tests/unit/test_listing_cgls.py`（18）: 3 回の shelxl の行を逐語で（EXTI、BASF、SWAT、8 項目の折り返し、`-0.00000`、2 桁の FVAR）、CGLS 2 の run の行の並びと空行、標準出力に conjugate gradient も `Mean shift/esd` も無いこと、値が前の値 + shift であること、使わない FVAR の 0.00000、CGLS の警告の文、`ListedParameter.change`、MORE が 1 でないときの名指し（8 通り）。
- shelxl との比べ `tests/shelxl/test_listing_format_compare.py::test_a_cgls_cycle_has_the_lines_of_the_conjugate_gradients_as_shelxl_writes_them`: probe の CGLS 3（FVAR 3・4 は使わない）の各サイクルの行（数と符号と原子の名前を除く）と空行が shelxl と同じ、標準出力は `Max. shift` だけ。

## 11. `HTAB D A` と `CONF`（前半が見つけた差）、EQIV の番号（3-3）

### 11.1 `No suitable H-bond found` の形と順序

shelxl（1 回目と 3 回目）: D に H があっても、H...A が遠いか角度が小さいと、行の代わりに ` ** No suitable H-bond found for C3...O1 = 5.647 A **`（D...A）を書く。

- **順序**: `HTAB D A` の命令の順に、行か警告のどちらかを 1 つずつ（3 回目の shelxl: 行 8 つの後に警告 7 つ。警告は行の前にまとめて書かない）。takanawa は警告を先にまとめていた。
- **標準出力にも**同じ行が出る（`atoms may be split and NPD` の行の後、`R1 = ... after merging` の前）。takanawa は .lst だけだった。
- **距離の桁**: su のある run は CIF の形（`3.25(3)`）、su の無い run（CGLS、L.S. 0）は 3 桁（`4.244`、`5.647`）。

### 11.2 行か警告かを決める規則

2 回の shelxl の 45 組（行 8、警告 37。同じ構造で、D は C-H、受容体は N・O）で、H は D の H のうち A に最も近いもの（takanawa のこれまでの選び方）:

| | H...A（Å） | 角 D-H...A（°） |
|---|---|---|
| 行を書いた | 2.66〜3.42（最大は C5-H5A...N3 の 3.42） | 95.3〜173.3（最小は C12-H12B...O8 の 95.3） |
| 警告 | 3.73 以上（角は 104〜152。C8...O1 3.73/116.5、C10...O1 3.77/104.3、C8...N3 3.97/139.5、C8...O8 4.44/151.6、C7...O4 4.81/114.0） | 68.8 以下（H...A は 2.55〜3.40。C10...O4 2.55/68.8、C12...O1 2.56/64.1、C4...O4 3.40/65.4、C2...O1 3.22/34.5） |

H...A が 3.42〜3.73 Å の間、または角が 68.8〜95.3° の間は shelxl の規則が見つからない（名前なしの `HTAB` の探索の条件 H...A < r(A) + 2.0 Å、角 > 110° より広い。距離の上限は D...A でなく H...A: D...A 4.26 Å の行があり、D...A 4.12 Å の警告がある）。

takanawa: 行は H...A < 3.5 Å かつ角 > 90° のとき、そうでなければ警告（`geometry_listing.specified_suitable`）。**確かめた範囲の外（H...A が 3.42〜3.73 Å か角が 68.8〜95.3°）の組は、上の丸めた境で書き、`**` の警告で 1 度名指す**: `Warning: HTAB the rule by which SHELXL writes a row or no row was not found between H...A 3.42 and 3.73 A and between the angles 69 and 95 degrees (...): C5...N3: row`。

**規則が確かめられたのは D が C、受容体が N・O の組だけ**（45 組の元素）。D が C でない組、受容体が N・O でない組（S・Cl など）は、同じ規則で行か警告を書き、`**` の警告で名指す（後の直し、§20）: `Warning: HTAB the rule by which SHELXL writes a row or no row was seen for a C donor and an N or O acceptor only (45 pairs); written by it here for this donor and acceptor: O1...S2: row`。`geometry_listing.rule_seen_for`。試験 `test_a_pair_of_another_donor_or_acceptor_is_written_by_the_rule_and_named`（C と N・O は名指さない。O・N の D、S・Cl の受容体は名指す）。

### 11.3 torsion が 1 つも無い `CONF`

shelxl は見出し（` Selected torsion angles`）も空行も書かない。takanawa は見出しだけ書いていた。**直した**: 行が無いときは表を書かない（前の `BOND` の表と次の節の間の空行は shelxl と同じ数になる。`out/l6r/cgls`）。名前つきの CONF で原子が見つからないときの形は変えていない（`**` の警告のまま）。

### 11.4 新しい EQIV の番号（3-3）

- **.lst の凡例**（`bond_listing.Operators`）は欠番を埋める。shelxl の .lst 338 本（.ins の EQIV に欠番があり、凡例に .ins に無い操作が出るもの）で、新しい操作は最小の空き番号を取る（.ins が $3〜$7 なら $1。`out/warnings/*/shelxl`、`out/xnpd/converged/shelxl/2244157`）。takanawa と同じ。
- **.res の HTAB の EQIV**（`geometry_listing.res_htab_lines`）は最大 + 1 としていた（前半では隙間のある .ins の例が無かった）。**3 回目の shelxl**: .ins が `EQIV $1`、`EQIV $3` のとき、探索が見つけた新しい操作は `EQIV $2`、`EQIV $4`（最小の空き番号。最大 + 1 なら $4、$5）。**直した**（空き番号の最小）。takanawa の .res の追記は shelxl と逐語で合う（WGHT の行を除く）。`docs/findings/listing-geometry.md` の「隙間は埋めない」の 2 か所を直した。

### 11.5 試験

- 単体 `tests/unit/test_geometry_listing.py`: `specified_suitable` の 20 組（確かめた組と境）、遠い H と小さい角が警告になること、境の中の組が書かれて名指されること、命令の順に行と警告が並び標準出力にもあること、CONF が見出しを書かないこと、`cif_number` の桁、.res の EQIV の番号（$2、$1、$3）。
- 試験の期待値は shelxl に合わせる向きにだけ直した（`No suitable` の距離は su が無いと 3 桁、EQIV は最小の空き番号）。

## 12. 知っている差と確かめていない形の名指し

### 12.1 `Most Disagreeable Reflections` の行の数（1-4）

過去の shelxl の .lst 14434 本（`Most Disagreeable` の表のあるもの）の行の数は、**|MORE| の整数部分が 2 以上（MORE 2、2.5、3、3.5、4、5、−2）では 99 行**（4622 本、1 本の例外もない）、**それ以下（MORE 1、1.5、−1、MORE が無い）では 50 行**。データの反射の数がそれより少ないときはその数（14414 本が合う。残る 20 本のうち 3 本を見た。見た 3 本は、`*` つきの行を数え損ねたものだった。残る 17 本は見ていない）。takanawa は 50 に固定していた。**直した**（`listing_values.most_disagreeable_rows(level)`）。MORE 3 で行の数が合わないという名指しは要らない。前半の「約 100」は 99。

### 12.2 L.S. 0 で入力の osf を保つときの 2 つの尺度（1-5、4-5）

R1・wR2・GooF は入力の osf（k_res）、`Most Disagreeable` と `Analysis of variance` は最小二乗の尺度（K）。保存した shelxl の L.S. 0 の出力（`ls0_more3`、`bond_ls0`、`nc_ls0_tables`）の k_res と K の差は 0.2〜0.4% で、2 つの表は shelxl と合っている。probe の osf が 2.0 と 0.5 の入力では、shelxl の表は takanawa の表と違う（`Error/esd` が 0.54 と 3.72 など。`ls0-and-sigma0.md` の I-25）。

**k_res と K が 0.5% 以上違うとき**（後の直しで 1% から。§20）、`Analysis of variance` の後に `**` の警告 1 行（両方の尺度の値と、表が shelxl と桁より大きく違いうること）を書く（`listing_values.scales_differ`、`OSF_SCALES_DIFFER = 0.005`。保存した 40 入力では 1 本も出ない）。0.43 から 0.5% の間は確かめていない（合った上限が 0.43%）。試験 `tests/shelxl/test_ls0.py::test_the_two_scales_are_named_where_the_most_disagreeable_table_differs_from_shelxls`: osf 2.0 と 0.5 では shelxl の表と違い、警告が出る。osf 0.3852（最小二乗が与える値）では表が合い、警告は出ない（L.S. 2 の run でも出ない）。spec §9.3 の L-6e の「値は最終の統計と同じ尺度」は L.S. 0 では正しくない（§17）。

### 12.3 FMAP −2（1-6）

保存した shelxl の出力 `out/listing-basics/probe_fmap_minus2/shelxl` と takanawa を L-6e の比べ（`listing_diagnostics_check`）に当てると、4 節の形が合い、Q の行と穴（負の高さ）10 本が全部、最も近い原子 40 が全部、Q の間の距離 19 組が全部合う。**直す所は無かった**。試験 `test_a_signed_fmap_lists_the_holes_among_the_peaks_as_shelxl_does` を足した（probe を L.S. 10 まで回す。shelxl を試験の中で回す）。

### 12.4 classical Flack の端（1-7）

su が 0.0005 未満は `(0)`、su の上限は `(999)`、|x| が 99.999 を超えるときは `-99.999` と書く形を、shelxl が書いている（保存した shelxl の .lst の Flack の行: `out/bond-listing/full-tmp/test_a_group_written_by_hand_w13/shelxl/x.lst:139` の `-99.999(999)`、`out/bond-listing/full-tmp/test_a_hydroxyl_group_in_noise1/shelxl/x.lst:141` の `0.492(0)`、`out/bond-listing/full-tmp/test_a_methyl_group_in_noise_f6/shelxl/x.lst:145` の `0.627(0)`、`out/absolute/holdout/1571068/shelxl/x.lst:717` の `-0.953(999)`）。前の「見ていない」は誤りだった（前半の 1-7 の警告の根拠の誤り）。**警告は外した**（`listing.classical_flack_edge` と、run_both の除外の一覧の該当）。takanawa の書く形は `listing.classical_flack` の単体の試験で、この 4 つの行の形と同じ書式（`test_the_classical_flack_keeps_shelxl_forms_at_the_edges_without_a_warning`）。値は shelxl の行の形だけで、CCDC の値は使わない。

## 13. takanawa だけの行を `**` の形に（3-1、4-1、4-2、D119 の 2）

- **f'/f'' の ` note:` の行**（標準出力と .lst。出どころは `build.py`・`model.py` の `notes`）は `** Warning: no DISP for O; using Sasaki f'=0.0079 f''=0.0061 **` の形にした。ほかの notes（`... is not applied`、`AFIX n at line m: geometry is not re-idealised ...`）も同じ形（先頭は `Warning: `）。`**` の行は直前の行の下にすぐ書く（ほかの `**` の行と同じ。前に空行を 1 つ入れていたのを止めた）。
- **`Free variables: value and su` の塊**は 1 行の警告にした: `** Warning: free variables after the last cycle (a line SHELXL does not write; value and su): FVAR 2 0.61129 0.01281; FVAR 3 ... **`。CGLS は su を書かない（`; value)`）。L.S. 0 は前のまま su も書く（中身を残す。D119）。使わない FVAR は前から書かない（`Refinement.free_variables()` が占有率に結びついたものだけを返す。パラメータの表と CGLS の行は使わない FVAR も書く）。
- 3-1（FVAR の su が 2 つ）の違いは前のまま（記録。パラメータの表は最後のサイクルの行列、警告は最後の構造の行列）。3-2（OSF の 2 つの値）も記録だけ。
- ` note:` の元の形は 3 通りあり、どれも 1 つの `**` の行にした（`job.note_message`）: 普通の文（`Warning: ` を付ける）、`Warning:` で始まる文（CONN の選択。そのまま）、`** ... **` の形の文（CHIV の中心。星を外して 1 組にする）。
- 比べの試験の補助 `tests/shelxl/test_stop_read.py::run_both` は takanawa の `**` の行を shelxl の `**` の行と比べ、takanawa だけの警告の名前を一覧で除く。新しい警告（notes の各文、`no WGHT suggested`、`CHIV centre`、free variables、L.S. 0 の 2 つの尺度、classical Flack の端、`HTAB` の境、`CGLS with MORE`）を一覧に足した（足す前は tests/shelxl の 100 本以上が落ちた: notes は前は ` note:` の行で、`**` の行ではなかった）。
- 試験: 単体 `tests/unit/test_listing_warnings_l6r.py`（notes が警告で ` note:` が無いこと、標準出力にも、free variables の警告の形、`note_message` の 5 つの形）と `test_listing_su.py`、`test_listing_atoms.py`、`test_distance_restraints.py` の期待値の直し（行を警告から読む）。

## 14. 比べの道具と試験の比べ（2-1、5）

### 14.1 `listing_format_check`

- `takanawa_only_lines(shelxl, takanawa)`: takanawa だけが書く行で、警告（`**`）でなく、shelxl の .lst にその種類（`kind_of`: 4 文字以上の語の最初の 2 つ。表の行は種類なし）が無いものを数える。表の行（値によって出る行）は数えない。
- `one_sided_gaps(shelxl, takanawa)`: shelxl も takanawa も書く 2 つの行の間に takanawa だけの行（警告も）が入るとき、その間の空行の数が shelxl の 2 行の間の空行の数と同じであること。shelxl だけが書く行（説明の段落）の隣は比べない。
- この 2 つを `check` に足し（`lines only takanawa writes, not warnings`、`blank lines round the lines only takanawa writes`）、`listing_check.check` の `extra` にも、どの KINDS でもない行を数えて足した。
- 知っている差 1 つだけ許す: 表の下の警告（ATOM 表の 1 列目の警告 `the first column of the esds...`、最後のサイクルの行列の警告）の前の空行（前半の指摘 4-1 で持ち主の見直しが入れた。shelxl より空行が 1 つ多い）。`SET_OFF_WARNINGS`。
- `_contents_rows` は `**` の行で止める（警告が直後に来るため）。

### 14.2 保存した 40 入力で回した結果

前半の最後（a9c75aff）の出力に新しい検査を当てた（shelxl の保存した出力と比べる）:

| | 入力の数 | 内容 |
|---|---|---|
| takanawa だけの `**` でない行（name.lst） | 26 | ` note:` の行（17）、`Free variables` の塊（8）、`eqiv` の入力の写しの余り（1: shelxl は `EQIV` を定義し直した行で写しを止める。takanawa は止めなかった。**直した**: `job.input_echo`） |
| 同（標準出力） | 7 | ` note:` の行 |
| 空行の数の違い（name.lst） | 17 | ` note:` の前の空行（shelxl の 3 行に対して 4 行） |

直した後は、takanawa だけの行の塊 202 を比べて違い 0（`SET_OFF_WARNINGS` の許す 1 つを除く）。`out/l6r/survey40.py`。

### 14.3 `Analysis of variance` の比べ（5）

保存した 40 入力のうち 33 入力（群の反射の数が shelxl と同じ表）の 1134 の値（GooF、K、R1）の差:

| | GooF | K | R1 |
|---|---|---|---|
| 値の数 | 425 | 425 | 284 |
| 差の中央値 | 0.0010 | 0.0000 | 0.0000 |
| 差の 90% 点 | 0.0140 | 0.0030 | 0.0030 |
| 新しい許容（GooF の 0.6% + 0.0006、K 0.0026、R1 0.0036）の中 | 91.5% | 89.4% | 90.8% |

全体で 90.6%、模型が shelxl と違う 5 入力（`npd`、`split`、`exti`、`twin2`、`disorder_more3`）を除くと 95.4%。**1 つの群が系統的に違う**: 抵抗の表（Resolution）の最後の群（d が最小）の値は許容の中が 72%（52/72）で、ほかの群は 87〜99%（`Fc/Fc(max)` の表の 4 番目は値が 4 つで 3 つ）。`bond`、`ccdc` などの同じ構造（`1573263` 系の 25 入力）で、この群の GooF が shelxl 1.754 に対して takanawa 1.740（L.S. 0 は 1.731）と 0.8〜1.3% 低い。原因は調べていない（記録だけ。範囲外）。保存した 40 入力にこの許容を当てると、この群の 25 入力が落ちる（試験は保存した 40 入力を使わないので、試験は落ちない）。

強めた比べ（`tests/shelxl/test_listing_diagnostics_compare.py`）:

- 許容を GooF 1.5% → 0.6%、K 0.003 → 0.002、R1 は 0.003 のまま（`listing_diagnostics_check.VARIANCE_TOLERANCE`）。
- 合う値の割合 90% → 95%、境の割合 80%（2023085 は 75%）→ 90%。
- **`groups_off`**: 1 つの群で GooF・K・R1 のうち 2 つ以上が許容の外なら、その群は「違う」とし、1 つでもあれば落ちる（割合では見えない系統的な違い）。
- COD 2244206（L.S. 2）は 30 の値が全部、2023085（L.S. 2）は 50 のうち 48（96%）で、強めても通る。上の 72% の群は試験の入力（COD 2 本）には出ないので、**強めた試験は落ちない**。保存した 40 入力の群は試験にしない（shelxl の保存した出力が要る）。

## 15. 低い指摘

### 15.1 標準出力の policy の警告の位置（2-3）

保存した shelxl の標準出力 6610 本の `**` の行 2259 は、**どれも `Read instructions and data` の後**（前は 0）。takanawa は前に書いていた。**直した**: 読む段階の警告（policy、`SAME` の元素、EXTI > 1 など）は、.lst には前と同じ所に書き、標準出力には `Read instructions and data` の次に書く（`Listing.early_stars`、`flush_early`）。エラーで止まる run は、エラーの前に書く（前と同じ順）。

後の直し（§20）で、残っていた読む段階の警告（restraint の表の組み立て: `SAME`・DELU/RIGU の順、結合表、`Summary of restraints`、`Floating origin restraints`、`restraint_operations` の legend）も同じ経路に回した。前の文は「全部」を満たしていなかった（前の版の §15.1 は、残りを直したように書いていた）。保存した 40 入力の標準出力は、`Read instructions and data` より前に `**` が 1 行も無い（§20）。

### 15.2 policy の MORE の警告文（4-3）

「しきい値と MORE 0 の 4 節だけに効く」と読める文を、今の MORE の効く範囲（restraint の表、パラメータの表、相関、H の生成の表、初めの Summary、Unit-cell contents、棄却の表、MORE 0 の節）に直し、**確かめた値（−2〜3 と 2.5）では出さない**ようにした。確かめていない値（1.5、4、−3、0.5 など）には、効く範囲と「−2〜3 だけ確かめた」を書く。MORE が数のないとき（MORE 0 と読む）の警告は前のまま。

### 15.3 docstring（4-4）

`listing.py` と `job.py` の docstring の「GUI が読む行だけ」を、今の決まり（shelxl が書く節と行をすべて、takanawa だけの行は警告）に直した。`fcf.write` の docstring の改行の文も直した（§15.4）。

### 15.4 `.res` と `.fcf` の改行（5）

- 決まり: spec §3「書くときの改行は shelxl に合わせる（Windows 版の shelxl は手元に無いので、そのときに調べる）」。findings: `listing-format.md` 145 行に「.lst は text モードで書き、改行はどちらの OS でも同じ数」。
- 今: .lst・.res・.fcf はどれも text モードで書く（`Listing`、`write_text`）。OS の改行（Linux・macOS は LF、Windows は CRLF）で、1 つのファイルに混ざらない。`fcf.write` は LF の文字列を返す。
- **直した**: `fcf.write` の docstring（「shelxl と同じ LF」でなく、text モードで OS の改行になる、Windows の shelxl は未確認）。試験 `tests/unit/test_line_ends.py`（.lst・.res・.fcf が OS の改行だけで、混ざらない）を足した。Linux では通る。**Windows の CI では未だ回していない**（後の直し、§20: マージの前に workflow_dispatch で ubuntu と windows を回す）。
- 持ち主に聞くこと（§19）: Windows の shelxl が書く .res・.fcf の改行（CRLF か）が分かったら、spec §3 を確かめる。

### 15.5 コードの健康（6-4）

- **EXTI を 2 回読む**: `job.refine_files` の 1 回目の読みを 2 回目に使った（`exti_value`）。
- **`refine.py` の HKLF の後の判定が `in`**: `id()` の集合にした（`su_scale` の TWIN）。出力は同じ。
- **結合表の作り直し**: `_RestraintTables.configure` が `bond_graph`（`refine_files` が作ったもの）を使う（`_graph`）。3 回の `connectivity.build` を無くした。
- **使っていない引数**: `restraint_summary._by_sigma(restraints, ins, order)` の `ins` と `order`、`_fill(items, head, longest)` の `longest` を外した。試験の呼び出しも直した。
- 出力は変わらない（保存した 40 入力で確かめた。§16）。

## 16. 保存した 40 入力の前後

前半の最後（a9c75aff、`out/l6r/after`）と今（`out/l6r/now`）の .lst・標準出力・.res・.fcf を比べた（日時、時間、メモリの数を除く）。**40 入力のうち 34 が変わった**。変わったのは、直した節だけ（`out/l6r/classify.py` で、直した節の行に当たらない行を数えた。残りは 0）:

| 変わった節 | 入力 | 内容 |
|---|---|---|
| ` note:` → `**` の警告 | 24（.lst と標準出力） | f'/f'' の既定値の行。前の空行が 1 つ減る（30 入力で .lst の空行が 1 つ減る） |
| `Free variables` → `**` の警告 | 8（.lst と標準出力） | `disorder_eadp`、`disorder_more3`、`exyz_site`、`names`、`names_long`、`npd`、`short`、`split` |
| `MORE` の policy の警告が消える | 7 | MORE 0〜3 の入力（`ccdc`、`disorder_more3`、`ls0_more3`、`more0`〜`more3`）。確かめた値 |
| `Most Disagreeable` の行が 50 → 99 | 4 | MORE 2 以上の `disorder_more3`、`ls0_more3`、`more2`、`more3` |
| 入力の写しが `EQIV` の定義し直しで止まる | 1 | `eqiv` |
| 標準出力の警告の位置 | 1 | `fmap3`（`Read instructions and data` の後に動いた） |

変わらないはずの節（精密化の数値、前半の MORE・名前・su、`.res`、`.fcf`）は 40 入力とも同じ（`t.res` と `t.fcf` は日時の行を除いて 0 本変わった）。前半の変わるはずの 15 入力（`out/l6r/extra`）は、`cgls`（`Mean shift/esd` が conjugate gradient の行に、`Free variables` が警告に、HTAB の警告の形と順序、CONF の見出しが無い）、`more_minus*`（Free variables、MORE の警告、Most Disagreeable）、`eqiv_*`（Most Disagreeable の行 99、MORE の警告）が変わる。osf が収束していない 10 入力（`eqiv_*`、`negative_parts`）で、2 つの尺度の警告が新しく出る（L.S. 0 の合成の入力）。

## 17. spec の直しの文案（持ち主が了承してから、オーケストレーターが書く）

前半の §6 の案（MORE の段落、名前の段落、su の段落、D-124）に次を足す。

**§9.1（.res）**: HTAB の追記の `EQIV $n` は、.ins が使っていない最小の番号を取る（`EQIV $1`、`$3` を持つ .ins で `$2`、`$4`。凡例の番号と同じ。D-124）。.res・.fcf・.lst の改行は、text モードで OS の改行（Linux・macOS は LF、Windows は CRLF。Windows の shelxl は未確認）。

**§9.2（標準出力）**: 読む段階の警告（policy、`SAME`・DELU/RIGU の順、結合表、`Summary of restraints`、`Floating origin restraints` など takanawa の警告）は `Read instructions and data` の行の次に書く（shelxl の警告 2259 行はどれもそこ）。`HTAB D A` の `No suitable H-bond found` の行は標準出力にも書く。CGLS の標準出力には `Mean shift/esd` の行が無い。

**§9.3（.lst）**:
- 「**CGLS のサイクル**」: `Mean shift/esd` の行の代わりに `Conjugate gradient solution of sparse normal equations`、`   1 Iterations   Ratio of residuals =  0.00000   Maximum memory (B) = ...`、`Parameter shifts / values:` の行（OSF、FVAR、BASF、EXTI、SWAT の shift と値。1 行に 3、次の行に 4 項目）を書く。Iterations は 1、Ratio of residuals は 0.00000、Maximum memory は 0（takanawa に同じ量が無い。CGLS の命令の警告で名指す、D-89）。
- 「**`Most Disagreeable Reflections`**」の行は、|MORE| の整数部分が 2 以上で 99、そうでなければ 50（反射の数が少ないときはその数）。
- 「**`HTAB D A`**」の行は、H...A が 3.42 Å 以下で角が 95.3° 以上なら書き、H...A が 3.73 Å 以上か角が 68.8° 以下なら ` ** No suitable H-bond found for D...A = d A **`（命令の順、標準出力にも）。間は 3.5 Å と 90° で決め、警告で名指す。torsion が 1 つも無い `CONF` は見出しを書かない。
- 「**takanawa だけの行**」（f'/f'' の注記、最後のサイクルの後の自由変数）は `** Warning: ... **` の形。直前の行のすぐ下に書き、前に空行を入れない（D-89）。§8.4 の `Free variables` の塊の記述（383 行）は警告の形に直す。§9.3 の L-6a の節の「空行の置き方は同じ」は「shelxl も書く隣り合う 2 行の間と、takanawa だけの行の前後の空行が shelxl と同じ（40 入力の 202 の run で違い 0）」に直す（D-122 の後の `listing_format_check`）。
- 「**L.S. 0 で入力の osf を保つとき**」: R1・wR2・GooF は入力の osf の尺度、`Most Disagreeable` と `Analysis of variance` は最小二乗の尺度。2 つの k が 0.5% 以上違うときは警告で名指す。§9.3 の L-6e の「値は最終の統計と同じ尺度」は L.S. 0 では正しくない。
- 「**classical Flack**」: su が 0.0005 未満は `(0)`、su の上限は `(999)`、|x| > 99.999 は `-99.999` と書く（shelxl の形。名指さない、§12.4）。

**§5 の MORE の行**: 「`Disagreeable restraints` の表のしきい値と…」を、「MORE は、restraint の表のしきい値、パラメータの表と相関、H の生成の表、初めの Summary、`Unit-cell contents`、棄却と不一致の反射の表、`Most Disagreeable` の行の数（99 か 50）、MORE 0 の節（入力の写し、サイクルの見出し、結合表、X-H の表、主値、`Most Disagreeable`）を変える。−2〜3 と 2.5 は shelxl と比べ、ほかの値は各節が名指す。MORE の policy の警告は、確かめた値では出さない（D-124）」に直す。

**§5 の CGLS の行**: 「全行列で解く」に、「各サイクルは shelxl の CGLS と同じ行（conjugate gradient の行の 3 つの数は takanawa の値）」を足す。

**D-124 の案の後半の分**: 「後半。CGLS のサイクルを shelxl の形で書く（Iterations は 1、Ratio of residuals は 0、Maximum memory は 0 と名指す）。takanawa だけの行（f'/f'' の注記、自由変数）は `**` の警告にした。`HTAB D A` は shelxl の規則（C の D と N・O の受容体の 45 組で確かめた。H...A 3.42〜3.73 Å と 69〜95° の間は丸めた境と名指す。ほかの元素の組は同じ規則で書き名指す）、`No suitable H-bond found` は命令の順に標準出力にも書く。CONF は torsion が無ければ見出しを書かない。.res の EQIV は最小の空き番号。`Most Disagreeable` は MORE 2 以上で 99 行。L.S. 0 の 2 つの尺度を名指す（0.5% から）。classical Flack は shelxl の形を書く（名指さない）。読む段階の警告は標準出力の `Read instructions and data` の後。比べの道具は takanawa だけの行と空行を数える。`Analysis of variance` の比べを強める（許容、割合、群）。」

## 18. 試験の結果

製品のコードの最後のコミット 42525019 で回した（そのあとは文書だけのコミット）。

- 単体（`tests/unit`）: **3446 passed**、0 failed（前半の 3360 から 86 増: `test_listing_cgls.py` 18、`test_listing_warnings_l6r.py` 30、`test_listing_format_check_one_sided.py` 7、`test_line_ends.py` 4、`test_geometry_listing.py` に 27（`specified_suitable` の 20 組を含む）、`test_listing_basics.py` に 1 ほか）。
- 全体（`PYTHONPATH=src SHELXL_MEM=2g pytest -q`、1 時間 12 分 8 秒）: **5387 passed、18 skipped、2 xfailed、0 failed**（606 は slow で外れる。警告 5 件は前と同じ `refine.py` の `invalid value encountered in divide`）。前半の 5298 から 89 増（単体 86 と、shelxl と比べる 3: CGLS の行、FMAP −2、2 つの尺度）。
- slow（`-m slow`、26 分 21 秒）: **590 passed、16 xfailed、0 failed**（前半と同じ。警告 2 件は `fourier_check.py` の `Q peak list no longer differs`）。全体と slow は同時に回した。
- 途中で落ちたもの: notes を `**` の警告にしたため、`tests/shelxl/test_stop_read.py::run_both`（takanawa の `**` の行を shelxl の `**` の行と比べる補助。takanawa だけの警告の名前を一覧で除く）が新しい警告を拾って 100 本以上が落ちた（`test_anis.py` 114 ほか、slow の `test_hfix_cod.py[2023249]`、`test_stop_read.py` の 5 本）。一覧に足して直した（§13）。製品の出力は変えていない。
- shelxl を試験の外で回した回数: **3 回**（§9）。
- 比べ: shelxl と比べる listing の 9 ファイル（`test_listing_*_compare.py`、`test_restraint_names.py`、`test_ls0.py`）は 270 passed、1 xfailed（osf 1.0 の L.S. 0。前から）。

## 19. 持ち主に聞くこと

- **Windows の shelxl の .res・.fcf の改行**（CRLF か LF か）。spec §3 は「書くときの改行は shelxl に合わせる」とし、Windows の shelxl が手元に無いので未確認。持ち主も知らない（2026-11-24）。今のまま text モードで OS の改行（§15.4）とし、Windows の shelxl の出力が手に入ったら確かめる。
- なし（確かめられない形は、確かめた形のとおりに書いて警告で名指した: CGLS の 3 つの数、`HTAB D A` の境と元素の範囲、L.S. 0 の 2 つの尺度）。

## 20. レビューの後の直し（2026-11-24）

L-6r のレビュー（Opus 5.5 の high）の中の 3 つと低の指摘を直した。製品のコードの最後のコミットは dd8ff89a（src）。その後はテストの直しだけ（02044c26）で、全体と slow は 02044c26 で回した（src は dd8ff89a と同じ）。

- **1【中】標準出力の読む段階の警告（レビュー 3）**: restraint の表の組み立て（`configure`、`write_summary`、`write_floating_origin`、`restraint_operations` の legend と結合表の警告）を `Listing.early_stars` に回した。`Read instructions and data` より前に `**` が出るものは無くなった。.lst の位置は変えていない。移した警告: 結合表の MORE 0 の legend、connectivity equal-distance と symmetry operator numbering の警告、`SAME`・`DELU/RIGU` の順、`Summary of restraints` の警告と失敗、`Floating origin restraints` の警告と失敗、`restraint_operations` の legend の警告。試験 `test_every_warning_of_the_reading_is_after_read_instructions_and_data_on_the_terminal_in_name_lst_order`（OMIT・DELU 2 つ・CGLS の 3 つの順。直す前の版では落ちる）。エラーで止まる入力の既存の試験は通る。
- **2【中】classical Flack の端（レビュー 1 の 1 つめ）**: 警告を外した（`listing.classical_flack_edge`、`job.py` の呼び出し、`run_both` の一覧）。shelxl は `(0)`・`(999)`・`-99.999` を書いている（§12.4）。試験 `test_the_classical_flack_keeps_shelxl_forms_at_the_edges_without_a_warning` で、その 3 つの書式を `classical_flack` が書くことを確かめる（値は shelxl の行の形だけ）。
- **3【中】`HTAB D A` の規則の範囲（レビュー 1 の 2 つめ）**: 規則は C の D と N・O の受容体の 45 組で確かめた（§11.2）。ほかの元素の組は、同じ規則で行か警告を書き、`**` の警告で名指す（`geometry_listing.rule_seen_for`）。試験 `test_a_pair_of_another_donor_or_acceptor_is_written_by_the_rule_and_named`（C と N・O は名指さず、O・N の D、S・Cl の受容体は名指す、7 組 × 行と警告の行の 2 通りで 14 件）。`test_a_near_hydrogen_atom_with_a_good_angle_gives_the_row_and_no_note` と「境の外は名指さない」の試験は、確かめた組（C と O）に変えた。`run_both` の一覧に足した。
- **4【低】L.S. 0 の 2 つの尺度の閾**: 1% から 0.5% に（`OSF_SCALES_DIFFER = 0.005`）。確かめた上限は 0.43%（§12.2）。試験は 0.6% で名指し、0.4% で名指さない。
- **4【低】`most_disagreeable_rows` の数**: docstring と §12.1 を 4622 本にそろえ、残る 20 本のうち 3 本を見たこと（`*` つきの行の数え損ね）、17 本は見ていないことを書いた。4622 と 14434 の集合は、この直しでは数え直していない（`out/` を今数えると、`shelxl` の下の .lst で表のあるものは 9241 本、|MORE| ≥ 2 で 99 行のものは 1482 本で、例外は無い。14434 の集合の同定はできなかった）。
- **4【低】MORE 0.5 の反射の表の警告**: 0.5 と −0.5 は MORE 0 の節を書くので、警告は「as for MORE 0」（前は MORE 1）。試験 `test_more_levels_that_were_not_seen_are_named` に足した。
- **4【低】PART が 26 を超えるとき**: 文字を付けない形を、警告 1 度で名指す（`Warning: the names of the atoms of a PART beyond 26 have no letter (SHELXL's form was not seen)`）。試験 `test_a_part_beyond_26_is_named_once_and_its_names_have_no_letter`。
- **4【低】CGLS と MORE の警告（`policy.py`）**: 判定を `listing_values.conjugate_gradient(ins)`（最後の L.S. か CGLS が CGLS）にそろえた。名指す行は HKLF の前の最初の CGLS。最後が L.S. の run では出ない。試験 `test_the_cgls_warning_is_for_a_cgls_that_solves_and_names_the_first_one`。
- **4【低】MORE の警告文（レビュー 5 の 2 つめ）**: 「compared for the integers -2 to 3 and 2.5」（parameter table と相関）、restraint の表（−2、−1、0、1、1.5、2、2.5、3、3.5、4、5）、反射の表（整数の −2 から 4）の確かめた値を書き、節は、その値で確かめていないものだけを挙げる（1.5 は parameter table と反射、4 は parameter table だけ、0.5 は MORE 0 の節も）。試験 `test_more_policy_names_the_sections_of_a_more_that_was_not_compared`。
- **5【低】EQIV の定義し直しの判定（`job.input_echo`）**: `restraints.py` と同じに、番号を整数で読み（`$01` は `$1`）、FRAG ... FEND の中を除く。試験 `test_input_echo_ends_with_an_eqiv_that_defines_a_number_again`（`$01` と `$1`、FRAG の中）。

**試験の数**: 追加・直した試験は上の各項。単体の試験（`tests/unit`）は全体に含まれる。最初の単体の実行では 2 本（`test_delu_rows`、`test_rigu_rows`）が、警告を `flush_early` の後に読む形に直していなかったので落ちた。試験の期待値を直して通した。

**結果**（02044c26）: 全体（`PYTHONPATH=src SHELXL_MEM=2g pytest -q`、1 時間 11 分 34 秒）: **5399 passed、18 skipped、2 xfailed、0 failed**（606 は slow で外れる。前半の 5387 から 12 増）。slow（`-m slow`、26 分 19 秒）: **590 passed、16 xfailed、0 failed**（前と同じ）。警告は前と同じ種類（`refine.py` の `invalid value encountered in divide`、`fourier_check.py` の KNOWN）。shelxl を試験の外で回したのは、この直しの中では 0 回。

**保存した 40 入力の前後**（`out/l6r/now`＝325b5408 の製品の出力と、dd8ff89a の出力 `out/l6r/final`、`out/l6r/compare_runs.py`）: 変わったのは 4 入力（more0、more1、more2、more3）で、どれも標準出力の `Read instructions and data` の位置だけ（DELU/RIGU の順の警告が、それより前から後に移った）。.lst、.res、.fcf は 40 入力とも変わらない。classical Flack の警告は元から無い（40 入力に端の形が無い）。標準出力は 40 入力とも、`Read instructions and data` より前に `**` の行が無い。

**まだ済んでいない**: Windows の CI（`tests/unit/test_line_ends.py` を含む）は回していない。マージの前に `workflow_dispatch` でブランチを ubuntu と windows で回す（レビュー 4）。shelxl の出力の Windows は未確認（§19）。

### 20.1 見直し（Opus 5.5 の medium）の後に残したもの

- 見直しで指摘は低 2 つ。§20 の試験の数（14 件）は直した。
- EXTI > 1 の警告だけは、標準出力で .lst と違う順に出る（前からの経路。`on_exti_warning` が `early_warnings` に積み、`flush_early` の後に書く）。.lst では PART の警告の次、restraint の表と OMIT の警告の前。EXTI > 1 と restraint・OMIT の警告が一緒に出る入力では、標準出力で EXTI の警告が最後に回る。表示だけの違いなので記録して残す（直すなら `exti_warning` を `out.early_stars` に替える）。
