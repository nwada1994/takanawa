# .lst の残りの節の調べ直しと L-6 の分け方の案（step L-6-0、2026-11-16）

[listing-sections.md](listing-sections.md)（L-0、2026-11-03）の 34 種の塊を、L-1〜L-5 が済んだ今の main で数え直し、残りの節ごとに「要る値を takanawa が持つか、新しい計算が要るか」を分けて、L-6 の分け方の案を 3 通り出す。決めるのは持ち主で、plan・spec・decisions は触っていない。製品（`src/takanawa/`）も変えていない。

## 基準

- main のコミット: fb722d8f（Plan history の整理。実装の最後は step 29、D108）。spec は v1.96。takanawa 0.0.1。
- shelxl: SHELXL 2025/1（L-0 と同じ）。L-0 の 28 例は保存した shelxl の出力を使い、回し直さない。
- 数え直しは「行の形と出る条件」だけで、値の一致は確かめていない（指示どおり）。空行の置き方（§1.3）と行末の空白（§1.4。shelxl は一部の行を行末まで空白で埋める）は別の項目として数え、節の同・差には入れない。節の判定は行末の空白を除いた形で揃える。

## 結論と限界

- L-0 の 34 種の塊は、済（L-1〜L-5）6、同 7、差 9、無 12 になった（L-0 は同 5、差 10、無 19）。row 34 は内訳 13 行の集まりなので別に数え、内訳は済 3、同 1、差 1、無 8（§1.2）。書く対象の残りは 28 行（34 種のうち row 34 を除く差 8 と無 12、内訳のうち差 1 と無 7。Please cite は写さない決定）。同じ仕事でまとまるものが多く、仕事の単位は 5〜6（§4）。
- 新しく分かったこと（L-0 の表に無かったもの）: (1) 空行の置き方が shelxl と広く違う（サイクルの塊、Final の塊、見出しの前後）。(2) MORE 0 では shelxl は多くの節を書かない（結合表、`Why rejected`、X-H の表、H の生成、`Least-squares cycle` の見出し、相関、原子の表、主値、Most Disagreeable）が、takanawa は結合表・主値・Most Disagreeable を書いている。`N value esd shift/esd parameter` の表は最後のサイクルに 1 回だけ（OSF の行だけ。§1.5）。(3) 全部等方性の入力では shelxl は主値の節を書かない。(4) HTAB は .res にも書く（`REM Instructions for potential hydrogen bonds` と HTAB の行）ので、.res のバイト一致に関わる。(5) MORE 2 以上の初めの `Summary of restraints for` は restraint の種類ごとに別の形を持つ（DFIX・DANG、SAME・SADI、FLAT、SIMU、ISOR、RIGU を観察）。(6) 双晶では反射の統計の見出しが `for twin component 1 only (TWST 1 set)` になる。(7) `Inconsistent equivalents (first 50 only)` の一覧がある（`Bad equivalents` の規則の手がかり）。(8) パラメータの表は MORE 3 で全パラメータ、MORE 1・2 は OSF・FVAR・EXTI・BASF・SWAT だけ。(9) shelxl が行末を空白で埋める行のうち takanawa が書く節で埋めが違うのは、`Mean shift/esd`（.lst の名前の欄が takanawa は 2 つ多い）、`Max. shift`（takanawa は埋めない）、`Final Structure Factor Calculation` の見出し（takanawa は埋めない）の 3 種だけ（§1.4）。
- shelxl が動く範囲の入力でも takanawa が動かない形がある（§3）。これらは L-6 の確かめの入力に使えない。
- 値は比べていない。規則が決めにくい節（`Analysis of variance` の区分、`Why rejected` の並び、ATOM 表の su の行の 1 列目、MPLA の su）は、保存した 28 出力と今回の 12 出力で offline に試せるものと、shelxl をあと数回要るものに分けた（§2、§4）。相関の要素の数（23）は、保存した出力から手がかりが出た（§2.3）。

## 1. 数え直し

### 1.1 L-0 の 34 種（番号は L-0 の表）

済=L-1〜L-5 で書いた。同=行の形が shelxl と同じ（値と空行は別）。差=一部だけ、見出し・欠けた行がある。無=書いていない。「L-0」は前の判定。

| # | 節 | L-0 | 今 | 備考 |
|---|---|---|---|---|
| 1 | 起動の枠 | 差 | 差 | `+` の枠と Copyright の行が無い（名前と時刻の行はある）。標準出力も同じ |
| 2 | Command line parameters | 無 | 無 | 値の 1 行は書く案（説明の段落は写さない）。標準出力にも出る |
| 3 | Running N threads | 同 | 同 | |
| 4 | 入力の写しと V の行 | 無 | 済（L-2） | |
| 5 | Covalent radii と結合表 | 無 | 済（L-3） | MORE 0 では shelxl は書かない（takanawa は書く。§1.5） |
| 6 | Operators for generating equivalent atoms | 無 | 差 | 結合表・BOND が使う操作は済（L-3）。shelxl は restraint だけが使う EQIV の凡例も書く（保存した `symbond` の `DFIX C1 C2_$1` の `$1`）が、takanawa は書かない。spec §9.3 の 9 と `bond-listing.md` の「書かない」は HTAB の EQIV と負の PART の入力に限り、restraint の EQIV は決めていない |
| 7 | Summary of restraints for（初め） | 無 | 済（L-6e）→ [listing-diagnostics.md](listing-diagnostics.md) | MORE 2 以上で出る。restraint が無くても見出しは出る（MORE 3 の 1 入力）。MORE 2 で restraint が無い入力は L-6e で観察: 見出しも出ない |
| 8 | Why rejected | 無 | 済（L-6b） | 棄却があるとき。MORE 0 では見出しと行は出ない（件数の行は出る）。[listing-reflections.md](listing-reflections.md) |
| 9 | Reflections read、範囲、系統消滅、Inconsistent equivalents | 差 | 済（L-6b） | 標準出力の `Data:`・`Systematic absence violations` の行は済（L-2）。.lst の塊と `Bad equivalents` の規則が済（L-6b） |
| 10 | Unique reflections、R(int)、Friedel opposites、メモリ | 差 | 差 | R(int)・Friedel の行（L-5）とメモリの行（L-2）は済。`Unique reflections, of which N suppressed` の行が無 |
| 11 | Reflection statistics | 無 | 済（L-6b） | |
| 12 | Default effective X-H and X-D distances | 無 | 無 | |
| 13 | Unit-cell contents | 差 | 差 | 不一致の警告の行はある（D-29）。表が無 |
| 14 | Idealized hydrogen atom generation | 無 | 済（L-6e）→ [listing-diagnostics.md](listing-diagnostics.md) | |
| 15 | Least-squares cycle | 無 | 同 | L-2 で書いた。最大ベクトル長は 0（持たない値の決定）、メモリは実測 |
| 16 | wR2 before cycle | 同 | 同 | |
| 17 | Disagreeable restraints | 差 | 済（L-1） | |
| 18 | Summary of restraints applied | 差 | 済（L-1） | |
| 19 | GooF; Restrained GooF | 同 | 同 | |
| 20 | Weight = 1 / [ ... | 無 | 無 | spec は「値の行として書く」と決めた（L-0）が、まだ書いていない |
| 21 | N value esd shift/esd parameter | 無 | 済（L-6c） | OSF・FVAR・EXTI・BASF・SWAT と、MORE 3 の全パラメータ、MORE 0〜2 のしきい値の行（[listing-atoms.md](listing-atoms.md)） |
| 22 | Mean shift/esd、Max. shift | 同 | 同 | 行末の空白は shelxl と違う（§1.4） |
| 23 | correlation matrix elements | 無 | 済（L-6c） | MORE 1 は最後のサイクルだけ、MORE 2 以上は毎サイクル。MORE 0 では書かない |
| 24 | ATOM 表（su つき） | 無 | 済（L-6c） | 1 列目だけ takanawa の見積もり（名指し） |
| 25 | Final Structure Factor Calculation、Total number of l.s. parameters | 差 | 同 | 総数・メモリの行は済（L-2）。見出しの行の末尾の空白埋め（shelxl は 116 文字まで埋める）は別の項目（§1.4） |
| 26 | wR2/GooF、R1 | 同 | 同 | |
| 27 | Flack・Parsons | 無 | 済（L-5） | classical は書く。Parsons と 3 種の警告は書かずに名指す（決定済）。0.3.0 で書くようにした（D-145） |
| 28 | R.m.s. bond length・angle | 無 | 済（L-2） | |
| 29 | Occupancy sum | 無 | 無 | |
| 30 | Principal mean square atomic displacements U、split・NPD | 差 | 差 | 主値と NPD・split（L-4）は済。見出しが違う。全部等方性・MORE 0 では shelxl は主値の節を書かない。L-0 の 30 が含んでいた EXTI・SWAT の助言（`** Extinction (EXTI) or solvent water (SWAT) correction may be required **`）は、L-4 の決定（D-106）で書かずに名指す。`Final diffuse solvent parameters (SWAT) are …` の行（Final の節の R1 の行の後）は済（D-104） |
| 31 | Analysis of variance | 無 | 済（L-6e）→ [listing-diagnostics.md](listing-diagnostics.md) | |
| 32 | Recommended weighting scheme | 無 | 無 | 値は .res の WGHT と同じものを持つ |
| 33 | Most Disagreeable Reflections | 差 | 差 | 見出しが短い。MORE 0 では shelxl は書かない |
| 34 | 終盤の派生表（内訳は §1.2） | 差 | 差 | |

集計: 済 6（4、5、17、18、27、28）、同 7（3、15、16、19、22、25、26）、差 9（1、6、9、10、13、21、30、33、34）、無 12（2、7、8、11、12、14、20、23、24、29、31、32）。

L-0 から変わったもの: 無→済 4（4、5、27、28）、差→済 2（17、18）、無→同 1（15）、差→同 1（25。行末の空白を判定から外したため）、無→差 2（6、21）。30 と 33 は変わらず差。

### 1.2 row 34 の内訳 13 行

| 見出し | L-0 | 今 | 備考 |
|---|---|---|---|
| Bond lengths and angles（BOND） | 無 | 済（L-3） | |
| Selected torsion angles（CONF） | 無 | 済（L-6d） | → [listing-geometry.md](listing-geometry.md) |
| Hydrogen bonds with（HTAB） | 無 | 済（L-6d） | .res にも書く（§2.3）。名前つきの `HTAB D A` の表 `Specified hydrogen bonds` も → [listing-geometry.md](listing-geometry.md) |
| Dihedral angle TORS（RTAB）、Least-squares planes（MPLA） | 無 | 済（L-6d） | 命令が違うので §2 では 2 行に分ける。RTAB は DIST・CONT・ANGL も → [listing-geometry.md](listing-geometry.md) |
| R1 ... unique reflections after merging for Fourier | 同 | 同 | |
| FMAP and GRID set by program（FMAP 2） | 無 | 済（L-2） | FMAP 3〜5 は takanawa が非対応（警告だけ） |
| Highest peak、Deepest hole、Electron density synthesis | 同 | 済（L-2） | |
| Fourier peaks appended to .res file（Q の表） | 無 | 済（L-6e）→ [listing-diagnostics.md](listing-diagnostics.md) | |
| Molecule（PLAN の負値の文字図） | 無 | 無 | 持ち主に聞く（§5） |
| Shortest distances between peaks | 無 | 済（L-6e）→ [listing-diagnostics.md](listing-diagnostics.md) | |
| Time profile in seconds | 無 | 無 | |
| Please cite | 無 | 無 | 写さない（決定済） |
| 終了の枠 | 差 | 差 | 枠の上下の `+` の行が無 |

集計: 済 3、同 1、差 1、無 8（Please cite は写さない決定なので、書く対象は 7）。

### 1.3 全体の空行（節の同・差には入れていない）

同じ見出しの前後の空行の数を、shelxl と takanawa が両方書く節で数えた（`probe_listing_matrix2.py blanks`。見出しは同じ道具の見出しと同じ。保存した 28 例と今回の 12 例のうち、両方が最後まで走った 33 入力。shelxl の .lst は保存した出力と足した 12 入力の両方から読む）。括弧は（見出しの前, 後）の空行の数。見出し 1 つずつの数で、多い 2 通りまで書く。

| 節 | shelxl（前, 後） | takanawa（前, 後） |
|---|---|---|
| 3 Running | (1, 1) | (0, 1) |
| 10b R(int) | (1, 1) | (3, 1)（反射の塊が無いため）か (1, 1) |
| 10c メモリ | (1, 2) | (1, 1) か (1, 2) |
| 15 Least-squares cycle | (2, 1) | (0, 1) か (1, 1) |
| 16 wR2 before cycle | (1, 1) か (1, 2) | (1, 0)（1 見出しだけ (0, 0)） |
| 17 Disagreeable restraints | (2, 1) | (0, 1) |
| 19 GooF | (1, 1) か (2, 1) | (0, 0) か (0, 1)（(2, 1) が 4 見出し） |
| 21 N value | (2, 1) | (1, 1) |
| 22a Mean shift | (1, 1) | (0, 0)（4 見出しは (1, 0)） |
| 22b Max. shift | (1, 2) か (1, 1) | (0, 0)（5 見出しは (0, 1)） |
| 25a Final Structure Factor | (3, 1) か (2, 1) | (1, 1)（4 見出しは (2, 1)） |
| 30a 主値 | (3, 1) | (1, 1) |
| 30b NPD・split の個数の行 | (1, 3) | (1, 0)（(1, 1)、(2, 0) が各 1 見出し） |
| 33 Most Disagreeable | (2, 0) | (1, 1) |
| 34f R1 merging for Fourier | (1, 2)（1 見出しは (2, 2)） | (1, 1) か (1, 2) |
| 34n 終了の行 | 枠が前後に付く | 前に 1 行 |

同じ空行の数になる節: 1、4a・4b（入力の写しと V の行）、5（結合表。前 3）、6、25b、26a、26b、27a、28a、34a（BOND、前 3 後 1）、34g、34h、34h2（Fourier の塊）。18、26b、28b、34g は、`dang_only`（18、26b、28b）と `noncentro_bond`（34g）の各 1 入力だけ違う。サイクルの塊が最も違い、shelxl は行ごとに空行を挟み、takanawa は詰めて書く。spec は §9.3 で「見出し・欄の幅・桁まで同じ形式」と決めたが、空行の置き方まで同じにするかは書いていない（§5 の問い）。

### 1.4 行末の空白（節の同・差には入れていない）

shelxl は一部の行を行末まで空白で埋める。takanawa が書く節で、shelxl と同じ形（桁を `#` にした形）の行を並べ、行末の空白を含む長さを 33 入力で比べた（`probe_listing_matrix2.py trail`、標準出力は `trail stdout`。比べた行は .lst で 5290、標準出力で 514）。見出しの行の長さも節ごとに比べた。節の同・差の判定（§1.1）は行末の空白を除いた形で行い、行末は次の別の項目にする。

埋めが shelxl と違う行は、次の 3 種だった（ほかには無い）。

| 行 | shelxl | takanawa | 数（33 入力） |
|---|---|---|---|
| 22a `Mean shift/esd = … for <名前>` | .lst は全行 65 文字、標準出力は全行 78 文字（名前の後の空白で埋める） | .lst は原子のパラメータの名前（`y  C1`、`U12 O3` など）の行が 67 文字（空白が 2 つ多い。45 行）。`EXTI`・`BASF  1` の行は 65 文字で同じ（3 行）。標準出力は 78 文字で同じ | 48 行 |
| 22b `Max. shift = … Max. dU = … for <名前>` | .lst は全行 67 文字、標準出力は全行 78 文字 | 埋めない（.lst も標準出力も 58〜64 文字） | 48 行 |
| 25a `Final Structure Factor Calculation for <TITL>` | 全行 116 文字まで埋める（名前の後の空白 47〜74） | 埋めない | 33 行（.lst のみ） |

同とした 3、15、16、19、26 の行は、長さも同じ（行末を見ても変わらない）。ほかに長さが同じ節: 4a・4b、5（`Covalent radii` の見出し。119 文字）、6、10b、10c、17、18、21（`EXTI`・`BASF  1` の行）、25b、27a、28a・28b、30b、34a、34f、34g、34n。空白だけの行は、入力の写しの 2 空白の行（両方同じ）と、shelxl の `Molecule` の図（takanawa は書かない）にある。

shelxl だけが書く節にも、行末を空白で埋める行がある（takanawa がその節を書くとき合わせる。確かめは `trail` を使う）: 7（見出し。TITL を 103 文字まで）、12（見出し。57 文字）、14（H の行。75 文字）、23（表の行。名前の後に空白が付く）、24（表の前の題名の行。2 空白と TITL を 77 文字まで）、34d（見出し。22 文字）、34e（平面の式の行。82 文字）、34j（Molecule の行。81 文字）。

### 1.5 MORE 0 と全部等方性での差

MORE 0 では shelxl は次を書かない（保存した `more0`）: 5（結合表）、8（Why rejected）、12（X-H の表）、14（H の生成）、15（`Least-squares cycle` の見出し。takanawa も書かない、D-96）、23（相関）、24（原子の表）、30a（主値）、33（Most Disagreeable）。takanawa は 5、30a、33 を書く。20（Weight）は毎サイクル、21（`N value esd shift/esd parameter`）は最後のサイクルに 1 回だけ（OSF の行だけ）書く。全部等方性の入力（双晶の合成例 `twin2`）では shelxl は 30a を書かず、takanawa は見出しだけ書く。

## 2. 残りの節の表

「書式」は takanawa が値を今持っている（書式の仕事）、「新計算」は新しい計算が要る。大きさは 小=約 1〜2 時間、中=2〜4 時間、大=それ以上（作業者 1 本）。shelxl の回数は、規則を決めるのに追加で要る見込み（保存した出力で offline に試せるものは 0 とする）。

### 2.1 書式だけ（値は持つ）

全部 L-6a で済（[listing-format.md](listing-format.md)）。

| 節 | 出る条件 | 場所（標準出力） | 要る値 | 規則の不確かさ、shelxl | 大きさ |
|---|---|---|---|---|---|
| 1 起動の枠（差）**済（L-6a）** | 常に | .lst と標準出力の先頭（標準出力にも） | 名前（takanawa）・版・時刻。SHELXL を名乗らない（D-89） | 枠の幅（shelxl は始めの枠が 67 の `+`、終わりの枠が 77 の `+`）に合わせて名前を入れる。0 回 | 小 |
| 2 Command line parameters **済（L-6a）** | 常に | 先頭（標準出力にも） | takanawa が受けた引数（`-t1` など）と、shelxl の既定の `-a50000 -b3000 -c624 -g0 -m0` の値の行 | 既定値は保存した 40 出力にある。説明の段落は写さない。0 回 | 小 |
| 6 Operators for generating equivalent atoms（差）**済（L-6a）** | restraint が EQIV の対称像を使うとき（保存した `symbond` の `DFIX C1 C2_$1`）。結合表・BOND が使う操作は済 | 結合表の後（.lst のみ） | restraint が使う `$n` の操作の式（EQIV の行。takanawa は持つ）。番号は EQIV で明示した番号を保つ（L-3 と同じ） | 使われない EQIV を shelxl が凡例に書くか、結合表・BOND の操作と同じ表に入る順は未観察（shelxl の凡例にだけある使われない操作は、HTAB の EQIV と負の PART の入力で出る。L-3 の決定で書かない）。0〜1 回 | 小 |
| 34n 終了の枠（差）**済（L-6a）** | 常に | 末（標準出力にも） | 持つ | 0 回 | 小 |
| 34l Time profile **済（L-6a）** | 常に（MORE 0 でも） | 末（.lst のみ） | 30 行の名前。測れる行（読み込み、構造因子、方程式、Fourier）は実測し、他は 0 | 行名と順は shelxl の全出力（保存した 28＋足した 12 のうち出たもの）で同じ 30 行。0 回 | 小 |
| 29 Occupancy sum **済（L-6a）** | 常に（MORE 0 でも） | 最終の後（.lst のみ） | 非 H と H・D の sof の和 | 特殊位置・部分占有の数え方。shelxl 1 回（PART と特殊位置の入力） | 小 |
| 32 Recommended weighting scheme **済（L-6a）** | 常に（MORE 0 でも） | 最終（.lst のみ） | 持つ（.res の WGHT と同じ） | `[... appear excessive]` は L-4 の名指しのまま。0 回 | 小 |
| 20 Weight = 1 / [ ... **済（L-6a）** | 常に（サイクルごと、最終の前後） | .lst のみ | WGHT の a、b。WGHT なしは 0.1000 と 0.00（観察済） | takanawa は WGHT の c〜f を拒否する（`WGHT 0.05 0.2 0.1 0.15 0.2 0.4` の shelxl の式は別の形で、観察したが書かない）。0〜1 回 | 小 |
| 12 Default effective X-H and X-D distances **済（L-6a）** | H を AFIX で作るとき。MORE 0 では出ない | 初め（.lst のみ） | T 依存の 11 の距離（AFIX m = 1、2、3、4、4[N]、3[N]、15[B]、8[O]、9、9[N]、16）。smtbx の `room_temperature_bond_length` と温度の式があり、takanawa の補正（`shelx/constraints.py`、N = 0.98 など）と合わせる | 保存した出力は T = −173、25 の 2 通り。別の TEMP で shelxl 1〜2 回。説明の段落は写さない | 小〜中 |
| 13 Unit-cell contents **済（L-6a）** | MORE 2 以上か、UNIT と原子表が合わないとき | 初め（.lst のみ） | 元素ごとの UNIT の数と原子表の数（`cellsummary.py` が不一致の警告のために持つ） | 占有率・特殊位置・D と T の行の数え方。shelxl 1 回 | 小 |
| 30a 主値の見出し、33 の見出し **済（L-6a）** | 30a は全部等方性と MORE 0 で書かない | 最終（.lst のみ） | 持つ | 見出しの文言は観察済。0 回 | 小 |
| 10a Unique reflections, of which N suppressed **済（L-6a）** | 常に | 初め（.lst のみ） | unique の数は持つ（`Report.n_merged`）。suppressed は標準出力の `Data:` の行で今 0 を書いている。`OMIT h k l` は suppressed でなく rejected に数える（§2.2 の 8） | suppressed が 0 でない入力は、shelxl が走った 39 出力のうち omit_shel の 1 だけで、`OMIT 3 50` の s によるのかは未確認。0〜1 回 | 小 |
| 行末の空白（§1.4）**済（L-6a）** | 常に | 22a・22b の行（.lst と標準出力）、25a の見出しの行（.lst） | 持つ | shelxl の行の長さは 33 入力で一定（.lst は 22a 65、22b 67、25a 116 文字。標準出力は 22a・22b 78 文字）。takanawa の 22a の名前の欄は .lst で 2 つ多い。0 回 | 小 |
| 空行の置き方（§1.3）、MORE 0 で書かない節（§1.5）**済（L-6a）** | — | — | — | 両方が走った 33 入力で見出しと空行を機械的に比べられる（`probe_listing_matrix2.py blanks`）。0 回 | 小〜中 |

### 2.2 反射の統計（反射の処理に新しい保存と計算が要る）

| 節 | 出る条件 | 場所 | 要る値 | 規則の不確かさ、shelxl | 大きさ |
|---|---|---|---|---|---|
| 8 Why rejected **済（L-6b）** | 棄却があるとき。一覧に出る理由は系統消滅 > 3σ だけ（観察。MORE 3 以上は SHEL と OMIT の限界も。L-6b で直した）。MORE 0 では出ない | 初め、Operators の後（.lst のみ） | 一覧: 棄却した反射の h k l、Fo²、σ と理由（`systematically absent but >3sig(I)`。見出しは `Why rejected (first 50 of each listed)`）を先頭 50 件と ` ** etc. **`（`reflections.py` は数だけ持ち、一覧は持たない。新しい保存）。一覧の後に理由ごとの件数の行（`Reflections outside SHEL resolution limits rejected`、`Systematically absent reflections rejected`） | 観察した形（omit_shel）: 一覧は系統消滅 > 3σ の 51 件のうち先頭 50 件（系統消滅 448 件のうち、> 3σ のものだけ）。SHEL の外の 33314 件は件数の行だけで一覧に出ない。`OMIT h k l` の 2 反射は読み込みで棄却され、対称等価の測定 17 件が `Reflections read, of which 33779 rejected` に入る（33779 = 33314 + 448 + 17。.hkl から数えて合った）が、一覧にも理由の行にも出ず、10a の suppressed にも数えない（既存の `findings/listing.md` の観察と同じ）。並びが入力順でない（保存した出力では h の絶対値の昇順に近いが、同じ h の中の l の順は一定でない）。負の強度などほかの理由が未観察（takanawa は OMIT s > 0 を拒否する）。shelxl 2〜3 回 | 中 |
| 9 Reflections read、範囲、系統消滅、Inconsistent equivalents **済（L-6b）** | 常に | 初め（.lst のみ。標準出力の `Data:`・`Systematic absence violations` は済） | 読んだ数・棄却数（持つ）、h k l の範囲と Max. 2-theta（持つデータから計算）、系統消滅違反の数（持つ）、Inconsistent equivalents の数と一覧（`First 50 only`、h k l、Fo²、σ、N、Esd of mean）。標準出力の `Bad equivalents` と同じ規則 | 不一致の等価反射の判定が未解明（takanawa は 0 を書いている）。保存した CCDC の出力に 2 件の例があり、その入力の .hkl に候補の規則を offline で試せる。確かめに shelxl 2 回（合成の外れ値） | 中 |
| 11 Reflection statistics **済（L-6b）** | 常に（MORE 0 でも） | 初め（.lst のみ） | found・possible（point group、Laue group、Friedel pairs）を 2 つの d の境（データの d_min と 0.833 Å）で。双晶は見出しが `for twin component 1 only (TWST 1 set)` | possible は cctbx `miller.build_set` で作れる。試したところ d_min = 0.5297 で 4820（shelxl 4819）、0.833 で 1235（同 1234）で、境目の 1 本の扱い（> か ≥）が違う。Friedel pairs の行は非中心・併合しないときだけ出る。保存した 33 出力で offline に確かめられる。shelxl 1〜2 回（双晶の列の意味。possible が 351 と 601 になる） | 中 |

### 2.3 サイクルごとの表

| 節 | 出る条件 | 場所 | 要る値 | 規則の不確かさ、shelxl | 大きさ |
|---|---|---|---|---|---|
| 7 Summary of restraints for **済（L-6e）→ [listing-diagnostics.md](listing-diagnostics.md)** | MORE 2 以上。見出しは restraint が無くても出る（MORE 3 の `disorder_more3` は `for 0 restraints` で見出しだけ。MORE 2 で restraint が無い入力は L-6e で観察: 見出しも出ない）。restraint があると中身が付く（DFIX・DANG・SAME・SADI・FLAT・SIMU・ISOR・RIGU を観察） | 初め、Operators の後、Why rejected の前（.lst のみ） | 展開した restraint の組・target・σ（L-1 の表の `DisplayRow` を作る展開と同じ。新計算なし） | 種類ごとの形（DFIX・DANG は target と σ の昇順で 1 行に何組か、SAME・SADI は組の対、RIGU は 1 行に 9 組）と折り返し、DELU・CHIV・BUMP の形が未観察。shelxl 3〜4 回 | 中 |
| 14 Idealized hydrogen atom generation **済（L-6e）→ [listing-diagnostics.md](listing-diagnostics.md)** | H を AFIX で作るとき。MORE 0 では出ない。MORE 1 は最終の前に 1 回、MORE 2 以上は毎サイクルの前、L.S. 0 は 1 回 | サイクルの前（.lst のみ） | H ごとの座標（4 桁）、AFIX m、d(X-H)、shift（置き直しの移動量）、親、`Conformation determined by`（親の近傍 2 原子）。riding H の配置は持つが、置く前の座標と conformation の 2 原子の選び方は持たない | 回転する CH3 の例（`C6 H7A`）と、親が 1 つ・2 つの場合の 2 原子の選び方。shelxl 2〜3 回 | 中 |
| 21 N value esd shift/esd parameter（差）**済（L-6c）** | L.S. 1 以上。毎サイクル（MORE 0 は最後のサイクルに 1 回）。出す行は MORE と、サイクルが最後かで決まる → [listing-atoms.md](listing-atoms.md) §2.1（L-0 のときの見込みの「MORE 1・2 は OSF・FVAR・EXTI・BASF・SWAT の行だけ」は違った） | 各サイクルの Mean shift の前（.lst のみ） | 値・su・shift/su・名前（`x  Cl1`、`U11 Cl1`、`FVAR  2`、`BASF  1`、`SWAT  1`）。shift の最大の名前を作る部品が `listing.py` にある。takanawa は EXTI・BASF・SWAT の行だけ書き、OSF・FVAR・MORE 3 の全行が無い | MORE 3 の並び（原子の順に x y z U11…U12。EADP でつながる原子の U の行は無、riding H は無。観察した）、等方性の原子の名前、sof の行、constraint で消える行。保存した `more3` と、足した `disorder_more3`（PART・EADP の合成）で大半が決まる。shelxl 1〜2 回 | 中 |
| 23 correlation matrix elements **済（L-6c）** | L.S. 1 以上。MORE 1 は最後のサイクルだけ、MORE 2 以上は毎サイクル。MORE 0 では出ない | サイクルの後（.lst のみ） | 相関（takanawa は各サイクルで全共分散を持つ）。件数の手がかりは保存した出力にある（`probe_listing_matrix2.py corr`）: MORE ごとのしきい値と上限（MORE 2 の 21 要素は定数でなく、\|r\| > 0.25 で最大 24）→ [listing-atoms.md](listing-atoms.md) §2.2（L-0 のときの見込みの「MORE 2 は 21 要素」は違った）。3 列 | （MORE 2 の 21、MORE 3 の境、OSF・FVAR の名前の組は → listing-atoms.md §2.2 で決まった。）同じ値の並び。並びは大きさの順で、1 列目の上から下、次に 2 列目、3 列目（保存した 6 つの表すべてで確かめた）。shelxl 1〜2 回（MORE 2 の別のパラメータ数の入力） | 中 |

### 2.4 最終の表

| 節 | 出る条件 | 場所 | 要る値 | 規則の不確かさ、shelxl | 大きさ |
|---|---|---|---|---|---|
| 24 ATOM 表（su つき）**済（L-6c）** | 常に（L.S. 0 でも）。MORE 0 では出ない。L.S. 0 は su の行が無い | 最終の構造因子の前（.lst のみ） | 座標・sof・U・Ueq と、その su の 2 行（riding H は座標の su なし、sof と Ueq の su は 0.00000）。su は共分散から（L-3 の BOND と同じ経路）。異方性の原子の Ueq の su は `cctbx/xray/structure.py` の `as_cif_block`（2168〜2169 行の `u_star_to_u_iso_linear_form` と、2199〜2204 行の `extract_covariance_matrix_for_u_aniso` と一次の式 `var = L Σ Lᵀ`）の作り方が使える。等方性の原子は `cctbx.covariance.variance_for_u_iso`（同じファイルの 2196 行）。セルの su（ZERR）の入れ方。**su の行の 1 列目**: 原子名の下の 1 つの値（`0.00367`、`0.01199` など。`disorder_more3` の ATOM 表）。takanawa は持たない。**表の前の題名の行**: 2 空白と TITL を 77 文字まで空白で埋めた行 | 1 列目の定義は未解明。位置の su（Å）に近く、`disorder_more3` の 5 原子で √((a·su_x)² + (b·su_y)² + (c·su_z)²)（共分散の項を除く）の 1.08〜1.11 倍で、一定でない（桁の丸めと共分散の項で説明できるかは未確認）。固定・FVAR・EXYZ・特殊位置・constraint での su、su の桁、等方性の行。shelxl 4〜6 回（1 列目の確かめで 1 回増えた。決まらなければ、確かめた形だけ書いて 1 列目を名指す） | 中〜大 |
| 31 Analysis of variance **済（L-6e）→ [listing-diagnostics.md](listing-diagnostics.md)** | 常に（MORE 0 でも） | 最終（.lst のみ） | 反射ごとの Fo²、Fc²、重み（持つ）。Fc/Fc(max) と分解能の 10 区分で Number in group、GooF、K（分解能の区分は R1 も） | 区分の境界は 3 桁（Fc/Fc(max)）と 2 桁（分解能）の丸めた値を印字し、その丸めた境界で数えるらしい（人数が 451〜509 と等分でない）。K の定義は見出しの行にある（`K = Mean[Fo^2] / Mean[Fc^2]  for group`）。GooF・R1 の区分ごとの定義は未確認（値は L-0 で記録していない）。保存した 33 出力で offline に試せる。shelxl 0〜2 回 | 中 |

### 2.5 幾何の表（L-3 の共分散・Jacobian の経路を使う）

| 節 | 出る条件 | 場所 | 要る値 | 規則の不確かさ、shelxl | 大きさ |
|---|---|---|---|---|---|
| 34b CONF **済（L-6d）→ [listing-geometry.md](listing-geometry.md)** | CONF があるとき | BOND の後（.lst のみ） | 全ねじれ角（`A - B - C - D`、`%8.2f ( %4.2f)`）と su（L.S. 0 は su なし）。新計算だが、`cctbx.geometry.dihedral` と `variance` があり、BOND と同じ共分散の経路（`bond_listing.py`）に乗る | 角の選び方と並び（中心の結合ごとに両端の近傍の組。観察した 51 行は重原子だけで、H を含まない）。shelxl 2〜3 回 | 中 |
| 34d RTAB **済（L-6d）→ [listing-geometry.md](listing-geometry.md)**（`Dihedral angle TORS`） | RTAB tors があるとき | CONF の後（.lst のみ。順は BOND、CONF、RTAB、MPLA、HTAB、Fourier の塊） | 指定した 4 原子のねじれ角と su。CONF と同じ部品 | tors 以外の RTAB のコード（angle、bond）は未観察。shelxl 1〜2 回 | 小〜中（CONF と一緒に） |
| 34c HTAB **済（L-6d）→ [listing-geometry.md](listing-geometry.md)** | HTAB があるとき | MPLA の後、Fourier の塊の前（.lst のみ）。**.res にも追記** | D-H、H..A、∠DHA、D..A と対称操作（`[ -x+1, y+1/2, -z+1/2 ]`）。閾値は H..A < r(A) + 2.0 Å と ∠DHA > 110°。距離・角度の探索は `pair_asu_table` と `bond_listing.py` の部品で足りる。su は書かない（観察した 2 例） | .res の追記（`REM Instructions for potential hydrogen bonds` と `HTAB C7 O5_$1` の行）の条件と形（今は takanawa の .res が 4 行少ない）、対称操作の番号、原子名つき HTAB。shelxl 3 回 | 中 |
| 34e MPLA **済（L-6d）→ [listing-geometry.md](listing-geometry.md)**（`Least-squares planes`） | MPLA があるとき | RTAB の後（.lst のみ） | 平面の式（su つき）、各原子の偏差（su つき、`*` で定義の原子）、rms、前の平面との角（approximate esd）。`scitbx.math.least_squares_plane` で平面は作れるが、su の式の部品は無（共分散から数値微分で作る案はあるが、shelxl の「approximate esd」の定義が未解明） | su の定義、平面の定義に使う原子の重み。shelxl 3〜5 回 | 大 |

### 2.6 Fourier の表

| 節 | 出る条件 | 場所 | 要る値 | 規則の不確かさ、shelxl | 大きさ |
|---|---|---|---|---|---|
| 34i Fourier peaks appended to .res **済（L-6e）→ [listing-diagnostics.md](listing-diagnostics.md)** | PLAN があるとき。PLAN 0 でも出る（20 個） | FMAP の塊の後（.lst のみ） | Q の座標・ピーク（takanawa の .res と同じものを持つ）と近傍 4 原子（対称像を含む。最近接 1 つは `fourier.py` が持つ。4 つは新計算で `pair_asu_table` で足りる） | 近傍の数、距離の桁、並び、H の扱い。shelxl 1〜2 回 | 中 |
| 34k Shortest distances between peaks **済（L-6e）→ [listing-diagnostics.md](listing-diagnostics.md)** | PLAN があるとき | 34i の後（.lst のみ） | Q 対の距離（対称像を含む） | しきい値が未解明（5 つの Q で 4 組が出た）、1 行に何組。shelxl 1〜2 回 | 小〜中 |
| 34j Molecule | PLAN の負値のとき | 34k の位置（.lst のみ） | 文字で描いた分子図 | 描画の規則が重い。takanawa に意味が薄い。持ち主に聞く（§5） | 大 |
| FMAP 3〜5（34g、34h の別の形） | FMAP 3 以上 | .lst の `Electron density synthesis with coefficients Fo` | 差でない地図の計算 | takanawa は FMAP 2 だけ計算して警告する。出力ではなく機能。L-6 の外で、聞く（§5） | — |

### 2.7 ほかの節・ステップとの依存

- 24（ATOM 表の su）、34b〜34e、21 の MORE 3 の全行（su と shift）は、L-3 の `bond_listing.py` の共分散・constraint の Jacobian・su の尺度（D-102）と、段階 3 の constraint（EADP・EXYZ・自由変数・部分固定。step 20-1、21、24）を通った su に乗る。EADP・EXYZ・FVAR のある入力では、su の行と名前が段階 3 の結果で決まる。
- 34c HTAB は `shelx/write_res.py`（.res の追記）と、結合表・凡例の操作番号（L-3。HTAB の EQIV を使う入力は、番号を確かめていないと警告している）に依存する。
- 14 は `shelx/hfix.py`・`shelx/hydrogens.py` の riding H の配置に、12 は `shelx/constraints.py` の H の距離（smtbx の表）に依存する。
- 8、9、11 は `reflections.py` の `Report` を広げる（棄却した反射の一覧、範囲、Inconsistent equivalents）。`job.py` の初めの塊の順（結合表、凡例、Summary、Why rejected、反射、R(int)、メモリ、統計、X-H、Unit-cell、H の生成、サイクル。MORE 3 で観察）を一緒に直す。
- 7 は L-1 の `DisplayRow` を作る restraint の展開を使う。表示用の並べ直しだけ。
- 31 は最終の統計（`stats.py`）の反射ごとの値を使う。34i、34k は `fourier.py` の Q のリストを使う。
- 全体の空行と見出し（2a）は `listing.py`・`job.py` の送り先を触るので、ほかの L-6 のステップより先に済ませると、後のステップの差分が小さくなる。

## 3. 使った入力

保存した 28 例（`out/listing-survey/`、COD 1573263・2244206 と合成、CCDC 2333601）を今の main の takanawa で回し直した。足した 12 例は shelxl を 1 回ずつ回した。CCDC の中身は写していない。

| 入力 | 中身 | takanawa の今 |
|---|---|---|
| 保存した 28 例 | L-0 の `probe_listing_survey.py`・`probe_listing_synthetic.py` と同じ。BOND、BOND $H＋CONF＋HTAB、MORE 0〜3、FMAP/PLAN、PLAN 負、EXTI、MERG 4、非中心（MPLA・RTAB を含む）、LIST 4、DFIX・DANG 単独、EQIV、名前、PART、NPD・split、CCDC | 24 完走。次の 4 は止まる: `list4`（ACTA を拒否）、`merge`（MERG 4 を拒否）、`ccdc`（負の PART の H が対称の近くで拒否）、`eqiv`（shelxl も入力エラー。同じ文言） |
| `twin2` | 合成の 2 成分の双晶（TWIN、BASF）。`probe_twin_synth.case(79, .3, cycles=2)` | 完走 |
| `swat` | COD 1573263 に `SWAT 0.2 3` | 2 サイクルめで g が決まらず止まる（データが SWAT に合わない）。shelxl の書式は見た |
| `omit_shel` | 1573263 に `OMIT 3 50`、`OMIT 1 0 0`、`OMIT -2 3 5`、`SHEL 8 0.8` | `OMIT s`（s > 0）を拒否。shelxl の `Why rejected` の書式は見た |
| `ls4` | 1573263、L.S. 4 | 完走 |
| `wght6` | 1573263、WGHT に 6 つの数 | WGHT c〜f を拒否。shelxl の式の別形を見た |
| `nowght` | 1573263、WGHT なし | 完走 |
| `fmap3` | 1573263、FMAP 3、PLAN 5 | 走るが FMAP 3 の地図は無（警告） |
| `nc_conf_htab` | 2244206、BOND $H、CONF、HTAB（入力の MPLA・RTAB も） | 完走（CONF・HTAB・MPLA・RTAB は無視の警告） |
| `nc_ls0_tables` | 同、L.S. 0 | 完走（同上） |
| `disorder_eadp` | 合成（PART 1・2＋EADP）。`compare_eadp_exyz` の `t_disorder_eadp`、L.S. 2 | 完走 |
| `disorder_more3` | 同、MORE 3 | 完走 |
| `exyz_site` | 合成（EXYZ・EADP が同じ席）。`t_exyz_same_site`、L.S. 2 | 完走 |

両方が最後まで走った入力は 33 件。節ごとの出た入力の数（shelxl と takanawa）は、`probe_listing_matrix2.py summary` で出る。次の表は、残りの節（takanawa が 0）の shelxl の出た数。

| 節 | shelxl が出した入力 | 節 | shelxl が出した入力 |
|---|---|---|---|
| 2 Command line | 33 | 24 ATOM 表 | 32 |
| 7 Summary（初め） | 4 | 29 Occupancy | 33 |
| 8 Why rejected | 23 | 31 Analysis of variance | 33 |
| 9 Reflections read | 33 | 32 Recommended | 33 |
| 10a Unique reflections | 33 | 34a BOND | 12（takanawa も 12） |
| 11 Reflection statistics | 33 | 34b CONF・34c HTAB | 3 |
| 12 X-H の表 | 28 | 34d RTAB・34e MPLA | 4 |
| 13 Unit-cell contents | 7 | 34i Q の表 | 5 |
| 14 H の生成 | 28 | 34j Molecule | 1 |
| 20 Weight | 33 | 34k Shortest distances | 5 |
| 21 N value | 23（takanawa は 2） | 34l Time profile | 33 |
| 23 correlation | 22 | | |

## 4. L-6 の分け方の案

仕事の単位は §2 の表の節の群。どの案でも、確かめは保存した 40 入力（28＋12）と、必要なら shelxl の追加を使う。決まらない規則の節は、L-3・L-4 と同じに「確かめた形だけ書いて、確かめていない形は省かず警告で名指す」ことを前提にする（持ち主に §5 で聞く）。

### 案 1: 場所で分ける（6 ステップ）

| 順 | 中身 | 大きさ | 確かめの入力 | shelxl |
|---|---|---|---|---|
| 1a | 起動・終了の枠、Command line、Time profile、見出し・空行・行末の空白、MORE 0 で書かない節（1、2、34l、34n、30a・33 の見出し、§1.3、§1.4、§1.5） | 小〜中（空行と MORE 0 の節で L-1〜L-5 の .lst の試験の期待値が広く変わるなら中） | 保存した 40 | 0〜1 |
| 1b | 初めの節（6 の restraint の EQIV の凡例、8、9、10a、11、12、13、Inconsistent equivalents） | 中 | 保存した 40、双晶、SHEL・OMIT、CCDC の .hkl | 5〜7 |
| 1c | サイクルごとの節（7、14、20、21、23） | 大 | MORE 0〜3、L.S. 0・2・4、disorder_more3、twin2 | 5〜8（23 の件数の手がかりが出て 1〜2 回減った） |
| 1d | 最終の節（24、29、31、32） | 大 | 保存した 40 | 5〜8（24 の su の行の 1 列目で 1 回増えた） |
| 1e | 幾何の表（34b〜34e と .res の HTAB の行） | 大 | nc_conf_htab、nc_ls0_tables、2244206、別の COD | 8〜11 |
| 1f | Fourier の表（34i、34k。34j は持ち主の判断） | 中 | fmap_plan、plan0、plan_negative | 2〜4 |

見やすいが、サイクルごとの節に規則が決めにくいもの（21、7。23 は件数の手がかりが出た）が入り、ステップを閉じにくい。幾何の表（1e）が 1 本で大きい。

### 案 2: 要る計算で分ける（5 ステップ）

| 順 | 中身 | 大きさ | 確かめの入力 | shelxl |
|---|---|---|---|---|
| 2a | 書式だけの節（持つ値で足りるもの）: 1、2、6（restraint の EQIV の凡例）、34l、34n、29、32、20、12、13、10a、30a・33 の見出し、§1.3 の空行、§1.4 の行末の空白、§1.5 の MORE 0 の節 | 中〜大（空行と MORE 0 の節で L-1〜L-5 の .lst の試験の期待値が広く変わりうる。大きければ空行と行末の空白を 2a の後半に分けられる） | 保存した 40 | 2〜4 |
| 2b | 反射の統計: 8、9（Inconsistent equivalents と `Bad equivalents` の規則）、11（双晶の見出しを含む） | 中 | 保存した 40、双晶、SHEL・OMIT、CCDC の .hkl | 4〜6 |
| 2c | 共分散を使う原子ごとの表: 24（ATOM 表と su）、21（N value の全行）、23（相関） | 大 | MORE 0〜3、L.S. 0・2・4、EADP・EXYZ・PART・FVAR、特殊位置 | 6〜9（24 で 1 回増え、23 で 1〜2 回減って、合計は変わらない見込み） |
| 2d | 共分散を使う幾何の表: 34b CONF、34d RTAB、34c HTAB（.res の追記を含む）、34e MPLA | 大 | nc_conf_htab、nc_ls0_tables、2244206、別の COD | 8〜11 |
| 2e | 残りの診断の節: 7（初めの restraint）、14（H の生成）、31（Analysis of variance）、34i・34k（Q の表） | 中〜大 | MORE 2・3、fmap_plan、plan0、plan_negative | 6〜9 |

計 5 ステップ、shelxl はおよそ 26〜39 回（案ごとの見込みで、重複を除くと下がる。L-0 直後の見込みと同じ）。

### 案 3: 使う人の多さで分ける（4 ステップ）

| 順 | 中身 | 大きさ | 確かめの入力 | shelxl |
|---|---|---|---|---|
| 3a | どの入力にも出る行（2a の書式だけ（6 の restraint の EQIV の凡例を含む）と 2b の反射の統計） | 中〜大（2a と同じ注意） | 保存した 40 | 5〜8 |
| 3b | 論文の表の元になるもの（24 ATOM 表、34b CONF、34c HTAB、34d RTAB、34e MPLA） | 大（分ける必要がある） | nc_conf_htab 系、別の COD | 12〜17（24 で 1 回増えた） |
| 3c | MORE 2 以上の診断（7、14、21、23、31） | 大 | MORE 2・3 | 5〜8（23 で 1〜2 回減った） |
| 3d | Fourier の表（34i、34k。34j は持ち主の判断） | 中 | fmap_plan、plan0 | 2〜4 |

3b が大きすぎる（su つきの表を一度に）。共分散の経路は 2c と 2d で共通なので、分けるなら案 2 の形になる。

### おすすめ: 案 2

理由:
1. 最初の 2a は持つ値だけで書け、機械的に比べられる（保存した 40 入力の見出しと空行・行末の空白の骨組みを shelxl と並べる試験が作れる）。これで「どの入力にも出る行」と標準出力の差が閉じ、次のステップの結果が見やすくなる。
2. 2c と 2d は共分散・constraint の Jacobian を使う仕事で、L-3 の `bond_listing.py` と段階 3 の経路が共通。続けて進めると同じコードを読み直さずに済む。1 本の作業者に大きすぎるなら、2c を ATOM 表と N value・相関に、2d を CONF・RTAB・HTAB と MPLA に分けられる。
3. 規則が決めにくい節（31、MPLA の su、`Why rejected` の並び、24 の su の行の 1 列目、`Bad equivalents`）が 2b〜2e に分かれて入り、決まらなかったときに「確かめた形だけ書いて名指す」（L-3・L-4 と同じ）に落としても、他の節を止めない。23 は件数の手がかり（§2.3）が出たので、決めにくい節には挙げない。案 1 は 1c に 21・7 が入って、ステップを閉じにくい。
4. 案 3 は論文に使われる表を先に出せるが、共分散の仕事が 3b と 3c にまたがる。

## 5. 持ち主に聞くこと、決まっていること、示すこと

### 5.1 持ち主に聞くこと（6 点）

| 問い | 選択肢（おすすめ） |
|---|---|
| 空行の置き方と行末の空白を shelxl に合わせるか（§1.3、§1.4） | 合わせる（おすすめ）。2a に入れ、見出しと空行・行末の空白の骨組みを shelxl と並べる。合わせない場合は、同・差の判定が空行と行末の空白を見ない（今のまま） |
| `Molecule`（PLAN の負値の文字の分子図）。spec §5 の FMAP・PLAN の行は「負の PLAN の分子の表と図は作らず警告」（D-58）。節を省かない決まり（D-87、D-93）の下でも、これを続けるか | 続ける＝作らず警告のまま（おすすめ。takanawa に意味が薄く、描画の規則が重い。D-87・D-93 は省くのに持ち主の了承を求めているので、続けるならその了承になる）／見出しの行だけ書く／描く（大）。続けない場合は spec §5 のこの行を変える |
| MORE 0 で shelxl が書かない節（5、30a、33）を takanawa が書いている（§1.5） | shelxl に合わせて書かない（おすすめ）／今のまま残す |
| 規則が決められなかった節（31、MPLA の su、`Why rejected` の並び、24 の su の行の 1 列目、`Bad equivalents`）の扱い | L-3・L-4 と同じに、確かめた形だけ書いて確かめていない形は警告で名指す（おすすめ）／近似を書いて警告する／省く（許しが要る） |
| HTAB を書くとき .res に `REM Instructions for potential hydrogen bonds` と HTAB の行を足す（shelxl がそうする） | 足す（おすすめ。.res のバイト一致のため。4 行）／足さない |
| FMAP 3〜5（差でない地図）は takanawa が非対応で、`.lst` の `Electron density synthesis with coefficients Fo` が無（§2.6） | L-6 の外のまま警告（おすすめ。機能の仕事）／計算を足す |

### 5.2 決まっていること（聞かない）

| 項目 | 決まっていること | 出どころ |
|---|---|---|
| `Time profile` の時間 | takanawa が測れる行（読み込み・構造因子・方程式・Fourier）は実測し、持たない値は 0。警告は出さない | D-89（spec §9.3 の持たない値の方針） |
| ACTA で shelxl が .lst に足す表（BOND $H の表など） | ACTA は止めたままなので対象外 | spec §5、D-13 |
| 6 の restraint だけが使う EQIV の凡例 | shelxl の節はすべて書く（D-87、D-93）ので、6 の差（§1.1）として 2a に入れる。spec §9.3 の 9 と `bond-listing.md` の「書かない」は HTAB の EQIV と負の PART の入力に限り、restraint の EQIV は決めていない | D-87 |

### 5.3 持ち主に示すこと（聞く項目ではない）

spec §5 の `CONF, HTAB, MPLA, RTAB, WPDB` の行（spec の 215 行）は今「警告を出して続ける（.lst の表は作らない）」。2d（案 1 では 1e、案 3 では 3b）に入る前に、この行から CONF・HTAB・MPLA・RTAB を外し、.lst に表を書く形に変えることになる（WPDB は残る）。

## 6. 確かめていないこと

- 節の値の一致は 1 つも比べていない（行の形と出る条件だけ）。表の値は L-0 のとおり記録しない。
- takanawa が拒否する形（`OMIT s`（s > 0）、WGHT の c〜f、FMAP 3〜5、MERG 4、ACTA、負の PART と対称、SWAT で g が決まらない入力）の takanawa 側は見られない。`Why rejected` の OMIT の理由、`Weight =` の c〜f の式は shelxl 側だけ見た。
- 未観察の shelxl の形: CGLS、BLOC、HFIX の他の形、TWIN の別の法則、MORE −1・−2、RESI を含む MPLA・CONF、原子名つきの HTAB、tors 以外の RTAB、空間群が高い入力の `Reflection statistics`、PLAN 0 以外の Q の個数の規則。
- 空行の数え方は、見出しの行の前後の空行の数（連続）を比べたもので、節の中の空行（表の途中など）は比べていない。行末の空白は、桁を `#` にした形が同じ行だけ比べた（形が違う行の埋めは見ていない）。
- CCDC の入力は 1 つ（2333601）で、takanawa が拒否するので、takanawa 側の .lst は無い（shelxl 側の節の有無だけ使った）。CCDC の中身は写していない。
- `Unique reflections, of which N suppressed` の N が 0 でない出力は omit_shel の 1 つだけで、何が suppressed かは未確認。相関の表の MORE 2 の 21 件は 1 入力（2 サイクル）しか見ていない。ATOM 表の su の行の 1 列目の定義は未解明（§2.4）。
- `probe_listing_matrix2.py` の見出しは、観察した行の頭の語に合わせた正規表現。shelxl が別の入力で別の見出しを書く節は拾えない（未観察の命令）。

## 7. shelxl の実行回数と再現

この調べで shelxl を回したのは **12 回**（上限 15）。足した 12 入力を 1 回ずつ。保存した 28 例は回し直していない。

```sh
# 保存した 28 例を takanawa で回し直す（shelxl は回さない）。出力は out/l6survey/<例>/takanawa/
PYTHONPATH=src:scripts/dev ~/claude/takanawa/env/bin/python scripts/dev/probe_listing_sections2.py saved
# 足した 12 入力を shelxl と takanawa で回す（shelxl は 12 回。鍵、-t1、2g を通る）
PYTHONPATH=src:scripts/dev ~/claude/takanawa/env/bin/python scripts/dev/probe_listing_sections2.py extra
# takanawa だけ回し直す
PYTHONPATH=src:scripts/dev ~/claude/takanawa/env/bin/python scripts/dev/probe_listing_sections2.py extra-takanawa
# 節の有無の表（SHELXL 回数/takanawa 回数）と、両方が走った入力での集計
PYTHONPATH=src:scripts/dev ~/claude/takanawa/env/bin/python scripts/dev/probe_listing_matrix2.py
PYTHONPATH=src:scripts/dev ~/claude/takanawa/env/bin/python scripts/dev/probe_listing_matrix2.py summary
# 空行の表（§1.3）、見出しの形（digits を # にした形。節の id を渡す）、行末の空白（§1.4。標準出力は stdout を付ける）、相関の表の大きさ（§2.3）
PYTHONPATH=src:scripts/dev ~/claude/takanawa/env/bin/python scripts/dev/probe_listing_matrix2.py blanks
PYTHONPATH=src:scripts/dev ~/claude/takanawa/env/bin/python scripts/dev/probe_listing_matrix2.py shapes 22a 25a
PYTHONPATH=src:scripts/dev ~/claude/takanawa/env/bin/python scripts/dev/probe_listing_matrix2.py trail
PYTHONPATH=src:scripts/dev ~/claude/takanawa/env/bin/python scripts/dev/probe_listing_matrix2.py trail stdout
PYTHONPATH=src:scripts/dev ~/claude/takanawa/env/bin/python scripts/dev/probe_listing_matrix2.py corr
```

保存した shelxl の .lst は、メインの作業ツリーの `out/listing-survey/<例>/shelxl/`（`probe_listing_matrix2.py` が読む）。足した 12 入力の出力は worktree の `out/l6survey/`（git の外）。道具は `scripts/dev/listing_sections2.py`（見出しの正規表現と数え上げ、形の比べ）、`probe_listing_sections2.py`、`probe_listing_matrix2.py`（節の表、空行、見出しの形、行末の空白、相関の表）。レビューの後の直し（下）では shelxl を回していない（保存した出力と足した 12 入力の出力を読み直しただけ）。

## レビューの後の直し（2026-11-16）

Opus のレビュー（`reviewL6-0.out`）の指摘ごとに、出力を読み直して確かめてから直した。shelxl は回していない。製品（`src/takanawa/`）、spec、plan、decisions は触っていない。

1. 7 の出る条件: `disorder_more3` の shelxl の .lst（91 行）で、restraint 0・MORE 3 でも `Summary of restraints for` の見出しだけが出ることを確かめた。表 2 か所（§1.1 の 7、§2.3 の 7）を「MORE 2 以上。restraint が無くても見出しは出る」に直した。レビューの「MORE 2 以上」のうち、MORE 2 で restraint が 0 の入力は無く（MORE 2 は `more2` の 1 入力で restraint あり）、MORE 2 の方は未観察と書いた。
2. 6: 保存した `symbond` の shelxl の .lst は `$1   -x+1, -y+1, -z` の凡例を書き（99〜100 行）、takanawa の .lst は凡例が無いまま `DFIX C1 C2_$1` を表に出している（92 行）ことを確かめた。6 を済から差にし、§2.1 に行を足し、案 1 の 1b、案 2 の 2a、案 3 の 3a に入れた。備考に、spec §9.3 の 9 と `bond-listing.md` の決定は HTAB の EQIV と負の PART に限り restraint の EQIV は決めていないことを書いた。聞く項目にはしない（§5.2）。
3. 行末の空白: 判定の基準を揃え、行末の空白は空行と同じく節の同・差と別の項目にした（新しい §1.4）。25 は行末を除くと行の形が同じなので、差から同にした。22 は同のまま。同とした 3、15、16、19、22、26 の行を行末も含めて比べ、3、15、16、19、26 は長さも同じ、22 は違うことを確かめた。埋めが違う行は 22a（takanawa は .lst の名前の欄が 2 つ多い）、22b（takanawa は埋めない）、25a（takanawa は埋めない）の 3 種で、レビューの `Max. dU` と 25a の指摘は合っていた。22a は新しく分かった。形を比べる道具に `trail`（標準出力は `trail stdout`）を足した。
4. 24: su の行の 1 列目と表の前の題名の行を要る値に、1 列目の定義を規則の不確かさに足した（定義は未解明。位置の su（Å）の 1.08〜1.11 倍）。shelxl の回数を 3〜5 から 4〜6 にし、案 1 の 1d（4〜7 を 5〜8）、案 3 の 3b（11〜16 を 12〜17）を直した。大きさは中〜大のまま。案 2 の 2c は 23 の減りと打ち消し合うので 6〜9 のまま。
5. MORE 0: 保存した `more0` の shelxl の .lst で、`Least-squares cycle` の見出し（15）と相関（23）を書かないこと、21 を最後のサイクルに 1 回だけ（OSF の行、109 行）書くことを確かめた。takanawa も 15 は書かない。§1.5 と §2.3 の 21 の出る条件に足した。
6. 30: 備考に、EXTI・SWAT の助言（L-4 の決定、D-106 で書かずに名指す）と、`Final diffuse solvent parameters (SWAT) are …` の行（済、D-104）を足した。助言の行は `npd` と `split` の .lst にある。
7. 23: 保存した出力の相関の表を数えた（`corr`）。MORE 3 は `more3`（112・112 要素）の最小 0.101、`disorder_more3`（148・145 要素）の最小 0.101 と 0.100。MORE 1（と MORE の行が無いとき）は 0.5 を超える要素で、要素のある 6 入力の最小は 0.501。MORE 2 は 21 要素で最小 0.261。レビューの主張は合っていた。さらに、`more2` の 21 件は同じ入力の `more3` の表の大きい方の 21 件と同じ組だった。23 を中〜大から中、shelxl を 2〜4 から 1〜2 回にし、案 1 の 1c（6〜10 を 5〜8）、案 3 の 3c（6〜9 を 5〜8）、§1 の結論、おすすめの理由 3（決めにくい節から 23 を外した）、案 1 の欠点の文を直した。
8. 8: `omit_shel` の shelxl の .lst で、一覧に出る理由は `systematically absent but >3sig(I)` だけ（50 件と `** etc. **`）、SHEL の外の 33314 件は件数の行だけで一覧に出ないことを確かめた（レビューどおり）。`OMIT h k l` はレビューの主張と出力が合わなかった。2 反射（`1 0 0`、`-2 3 5`）の対称等価の測定 17 件は、`Reflections read, of which 33779 rejected` の数に入る（33779 = 33314 + 448 + 17。.hkl から数えて合った）が、一覧にも理由の行にも出ず、10a の `suppressed` にも数えない（`findings/listing.md` の観察と同じ。`ccdc` の OMIT h k l 13 行も suppressed 0）。`suppressed 1` が何かは未確認。§2.2 の 8 と §2.1 の 10a を観察した形に直した。
9. 31 の K: 見出しの行に `K = Mean[Fo^2] / Mean[Fc^2]  for group` があるのを確かめ、「K の定義は未確認」を直した。GooF・R1 の区分ごとの定義は未確認のまま。
10. 24 の Ueq の su の部品: env の `cctbx/xray/structure.py` で、異方性の原子は 2168〜2169 行（`u_star_to_u_iso_linear_form`）と 2199〜2204 行（`extract_covariance_matrix_for_u_aniso` と一次の式）、`variance_for_u_iso` は等方性の原子の用で 2196 行にあることを確かめた（レビューどおり）。参照を直した。
11. §5: 聞く項目を 6 点にし（空行と行末、Molecule、MORE 0 の節、規則が決まらない節、HTAB の .res、FMAP 3〜5）、Time profile と ACTA と 6 の restraint の EQIV を「決まっていること」（§5.2）に移した。Molecule は「D-58 を D-87・D-93 の下でも続けるか」の形にした。spec §5 の `CONF, HTAB, MPLA, RTAB, WPDB` の行は 2d に入る前に変える、と §5.3 に示した。
12. 2a の大きさ: 中から「中〜大。大きければ空行と行末の空白を 2a の後半に分けられる」に直した。案 1 の 1a にも同じ注意を足した。
13. §1.3 の空行の表と道具: `blanks.py` が `OLD/<例>/shelxl` の保存した 28 例しか読まないのを確かめた（レビューどおり）。`blanks.py` と `shapes.py` を `probe_listing_matrix2.py` の `blanks`・`shapes` に入れ、足した 12 入力の shelxl の .lst も読むようにした。両方が最後まで走った 33 入力（保存した 28 例のうち 24 と、足した 12 のうち 9）で数え直し、表と本文を直した（10c、18、21、30b を足し、同じ空行の数になる節の一覧と違う入力の名前も直した）。§7 に再現のコマンドを足した。
14. 道具の注釈: `probe_listing_sections2.py` の「EADP, EXYZ, PART from …」を EADP の入力（`compare_eadp_exyz`）の前に移し、`omit_shel` の前には「OMIT h k l and s, SHEL on a real structure」と書いた。

直した後の集計は、済 6、同 7、差 9、無 12（L-0 は同 5、差 10、無 19）。L-0 から変わったものは、無→済 4、差→済 2、無→同 1、差→同 1、無→差 2。書く対象の残りは 28 行のまま。おすすめは案 2 のまま。
