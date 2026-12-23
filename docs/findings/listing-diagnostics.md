# .lst の残りの診断の節（初めの Summary of restraints、H の生成、Analysis of variance、Q の表と Q の間の距離）（step L-6e、2026-11-23。レビューの後の直しは §13。origin-fixing restraint を shelxl に合わせた step L-6o は §14）

[listing-sections-2.md](listing-sections-2.md)（L-6-0）の §2 の 4 つの節（7、14、31、34i・34k）を、shelxl の .lst と同じ見出し・欄の幅・桁・空行・行末の空白で書いた。実装は `src/takanawa/variance.py`（31）、`peaks_listing.py`（34i・34k）、`restraint_summary.py`（7）、`hydrogen_listing.py`（14）、`listing.py`（行の書式）、`job.py`（置き場所と空行）、`refine.py`（`Refinement.variance_arrays`、`Cycle.sites_at_start`）、`fourier.py`（`Settings.plan_negative`）。比べの道具は `src/takanawa/dev/listing_diagnostics_check.py`（試験が使う）、`scripts/dev/listing_diagnostics.py`（過去の出力の読み取り）、`scripts/dev/probe_listing_diagnostics.py`（数える、規則を過去の出力で試す、保存した入力を比べる）。

## 基準

- main のコミット: e020a6ee（spec v2.02、D-121、decisions D116）。shelxl: SHELXL 2025/1（`-t1`、`SHELXL_MEM=2g`）。
- 規則は shelxl の過去の出力から決めた。数は `probe_listing_diagnostics.py count`（`out/` の下の shelxl の .lst、同じ内容を除いて **15971 本**）: `Analysis of variance` 14486、`Fourier peaks appended to .res file` 3004、`Shortest distances between peaks` 2789、`Summary of restraints for`（初め）3998、`Idealized hydrogen atom generation` 5572、`Molecule` 92。独立な構造の数は L-6b・L-6d と同じ集め（実データ 61 のセルと合成 119 のセル）に属する。CCDC の入力・出力の中身（座標、Fo²、Q の値）はここに写さない（数と規則だけ）。
- 保存した 40 入力（`out/listing-survey/` の 28 と `out/l6survey/` の 12）を main と今のブランチで回した（`probe_listing_format.py l6e/before`、`l6e/after`。takanawa が最後まで走ったのは 33 入力）。
- shelxl を回したのは試験の外で **1 回**（§9）。足した試験は shelxl を回す（`tests/shelxl/test_listing_diagnostics_compare.py`）。

## 1. 節ごとに書いた形と出る条件

| 節 | 形 | 出る条件と置き場所 |
|---|---|---|
| 31 `Analysis of variance` | 見出し `' Analysis of variance for reflections employed in refinement      K = Mean[Fo^2] / Mean[Fc^2]  for group'`（前に空行 3、後に 2）。表 2 つ（Fc/Fc(max)、`Resolution(A)`）。行は `Fc/Fc(max)` か `Resolution(A)` と 11 個の境（`%9.3f`、`%9.2f`。最後は `inf`）、`Number in group`（`%.0f.`）、`GooF`、`K`、分解能の表だけ `R1`。行の間に空行 1、2 つの表の間に空行 2（行末の空白なし） | 常に（MORE 0、L.S. 0、CGLS でも）。`N atoms may be split and NPD` の行（と EXTI・SWAT の助言）の後、`Recommended weighting scheme` の前（空行 2 を挟む） |
| 34i `Fourier peaks appended to .res file` | 見出し、空行 1、列の見出し、空行 1、行 `' %-5s%2d%9.4f%8.4f%8.4f%10.5f%6.2f%8.2f'` の後に `'   '` と、近い原子 4 つを `%.2f 名前` で 2 空白で並べる（Q の番号は左詰め、sof は 1 / 場所の重複度、U は 0.05） | `FMAP 2` があり、PLAN が負でないとき（PLAN 0 や PLAN なしは 20 個）。Highest peak・Deepest hole の行の後（前に空行 2）。ピークが 0 個でも見出しと列の見出しを書く（過去の出力 93 表） |
| 34k `Shortest distances between peaks` | 見出し `' Shortest distances between peaks (including symmetry equivalents)'`、空行 1、行は `%7d%4d%6.2f` の組を 1 行に 7 つ（最後の行は少ない）。組がないとき ` No peaks closer than 4 Angstroms to each other` の 1 行 | 34i の表がある所。表の前に空行 1（組がないときの 1 行も同じ。ピークが 0 個のとき空行 2）。その後に `Time profile`（既存の空行 2） |
| 7 初めの `Summary of restraints for` | 見出し `' Summary of restraints for  <TITL を 103 文字まで>'`（前に空行 2、後に 1）。restraint の種類ごとの塊（§2.3）。塊の前に空行 1（CHIV・SIMU は 2）。最後の塊の後の空行 2 は次の `Why rejected` の既存の空行 | MORE 2 以上。結合表と `Operators` の後、`Why rejected` の前。**MORE 3 は restraint が 0 でも見出しだけ書く。MORE 2 で restraint が 0 のときは見出しも書かない**（shelxl を 1 回回して確かめた。§9） |
| 14 `Idealized hydrogen atom generation before cycle n` | 見出し（前に空行 3）、空行 1、列の見出し `' Name     x       y       z    AFIX  d(X-H)  shift  Bonded to  Conformation determined by'`、H ごとの行 `' %-4s%8.4f%8.4f%8.4f%5d%8.3f%8.3f   %-14s'` に、conformation の原子を `名前` と 2 空白で並べる（行末に 2 空白が付く。親が 2 文字なら行は 75 文字）。表の後に空行 2 | H を AFIX・HFIX で作るとき（`afix_groups` の riding・rotating・placed のうち H）。MORE 0 は無。MORE 1 は最終の構造因子の前の 1 回（サイクルの数 + 1 の番号）、MORE 2 以上は各サイクルの前と最終の前。L.S. 0 は 1 回（番号 1）。MORE 1 と L.S. 0 の表は ATOM の表（`atom_title`）の前（相関の行の後）に置く |

名前: 1 列目は `atom_name`（残基の番号と PART のしるしは付けない）。親と conformation の原子には残基の番号（`_9999`）と PART のしるし（`^a`）を付ける（保存した `names_long` で確かめた）。

## 2. 規則

### 2.1 Analysis of variance（31）

**反射の集め**: 最終の構造因子の計算の全反射（`most_disagreeable` と同じ尺度。Fo² は尺度で割った値、Fc² は消衰の補正の前、EXTI のとき m でも割る）。

**グループ**: Fc/Fc(max) の 10 区分と分解能（sinθ/λ = 1/2d）の 10 区分。**境は 0.001 の格子の上にある**（過去の出力 150 listing の 1260 の境で、分解能の境が sinθ/λ の 0.001 の格子にあるのを 100 % 確かめた。Fc/Fc(max) は 3 桁で印字するので境そのもの）。反射は格子のどの升に入るか（`floor(1000 × 値)`）でグループに入る。人数は等分ではない（保存した `more3` で 462〜501）。分解能の表の最初の境は 1 つめの値が d の最小（`%.2f`）、最後は `inf`。Fc/Fc(max) は 0.000 から 1.000。

**境の選び方**（`variance.boundaries`）: 境 i（i = 1〜9）は、升ごとの人数の累積が `i N / 10 − 0.00075 N` に初めて届く升（Fc/Fc(max) は小さい方から、分解能は sinθ/λ の大きい方から）。**規則の全体は見つからなかった**: 単純な累積の `i N / 10` では過去の出力の境の 75〜81 % が合い、定数 0.00075 N を引くと分解能の境の 93 %（13500 の境のうち 12573）、Fc/Fc(max) の境の 89 %（11983）が合う（`probe_listing_diagnostics.py aov 1500`。.fcf の Fc が 2 桁なので Fc/Fc(max) の方は合う数を少なく数える）。外れる境は 1 つ升がずれる。等しい体積の等間隔（s³）、区間の補間、四捨五入、上の端の升での切り上げ、いくつもの i N / 10 の定義を試したが、これより合うものはなかった（試した形は 12 以上）。外れると、その境の両側のグループの人数が 1 つの升（多い入力では数十の反射）だけ違う。反射の少ない入力（数百）では、升に反射が少なく累積に隙間があるので、1 段より大きく違う（保存した `twin2` は分解能の境が 1.18・1.25 Å に対し shelxl は 1.20・1.26 Å、群の人数が 35/35/38 に対し 37/46/25。§13）。**書くたびに警告で名指す**（`variance.BOUNDARY_WARNING`。「ふつうは 0.001 の 1 段、反射の少ない入力ではそれより大きく」）。

**GooF**（群 g）: `sqrt(Σ_g w (Fo² − k Fc²)² / (n_g (N − p) / N))`（p は最終の統計のパラメータの数）。全体の GooF の分母の `N − p` を、群の人数の割合に分けた形（保存した `more3` の Fc/Fc(max) の 10 群で shelxl の .fcf から 3 桁目まで合った。人数が少ない入力で最も小さい Fc の群は、.fcf の Fc が 2 桁で合わない）。**K**: `Σ_g Fo²/(k(m)) / Σ_g Fc²`（Mean の比）。**R1**（分解能の表だけ）: `Σ_g | |Fo| − |Fc| | / Σ_g |Fo|`（全データ。Fo > 4σ でない。|Fc| は stats.compute と同じ。**|Fo| は Fo² が負のとき sqrt(|Fo²|)**: 精密化の R1 は 0 で、表の R1 は違う。弱い反射のある合成の双晶 2 形で全群の R1 が 3 桁で合った。前は 0 にしていたので、負の Fo² の多い群で R1 が最大 0.01 大きかった。2026-12-23、`twin.md` の「2 回目のレビューの直し」）。人数が 0 の群は GooF・K・R1 とも 0.000。N が 10 より小さいとき shelxl の群の数え方は未確認（1〜8 反射の過去の出力 61 本で形は同じ）。

**EXTI**: K だけ shelxl と違う（保存した `exti` で分解能の表の K が 0.007 低い。最も低い分解能の群は 1.335 に対し 1.25）。Fo² を m で割る・割らない、Fc² に m を掛ける・掛けないの 6 通りを試して合うものはなかった。EXTI があるときは **この節で名指す**（`variance.EXTI_WARNING`。L-4 の EXTI の警告は `EXTI > 1` のものだけで、K は名指されていなかった。直しは §13）。値の比べでは EXTI の入力 1 つの K に出る。

### 2.2 Q の表と Q の間の距離（34i・34k）

**近い原子**（`peaks_listing.nearest_atoms`）: Q の位置から、各原子の各対称操作の像（最も近い格子の移動）までの距離の小さい順に **4 つ**（原子が 4 つに満たない構造は全部。過去の出力で 1 つ・2 つの行 803 行）。H 原子も入る（H は名前の順ではなく距離の順）。一般位置の Q では同じ原子の別の像（別の操作）も別の項目になる（同じ名前が 2 回出る行が 10079 行）。**特殊位置の Q**（sof が 1 でない）では、Q の点対称で重なる像は 1 つに数える（`site_symmetry`）。過去の出力 586 listing の 10782 行のうち、4 つの距離が shelxl と 0.015 Å 以内で合うのは **10741 行（99.6 %）**、距離と名前が合うのは 10180 行（名前は距離が同じ原子の順の違いで外れる）。外れた 41 行は特殊位置の Q（例: sof 0.25 の Q で同じ原子の像が 2 つ別々に出る）。特殊位置の Q があるときは警告で名指す。距離の桁は 2 桁、名前は .res の名前（大文字）。

**名前の印**: `^a`・`^b` は PART の文字（PART 1 が `^a`）。過去の出力の項目の 94 % で原子の PART と合う（残りは、PART のない原子に付く 1534 項目と、PART のある原子に付かない 1956 項目で、規則は見つからなかった）。takanawa は PART に合わせて書き、PART のある原子があるときは警告で名指す。

**距離の組**（`peaks_listing.peak_pairs`）: Q i と Q j（i ≤ j）の、Q j の各対称操作と格子の移動の像までの距離が **3.00 Å 以下**（最大の出た距離が 3.00、出なかった最小は 3.003）で、0 でないものを全部。i = j の自分の像との距離も出る（像とその逆は 1 つ）。Q i の点対称で重なる像は 1 つ。距離の小さい順（表示 2 桁で同じものは i、j の順で並べない。shelxl の並びは丸める前の距離のため決まらない）。ほぼ 3.00 の組（0.01 Å 以内）は警告で名指す。過去の出力 287 listing のうち、全部の組が距離 0.015 Å 以内で合ったのは **234（81.5 %）**、36236 組のうち外れるのは、3.00 の境、三方晶の Q の自分の像、特殊位置の Q の対称操作の重なりの数え方。

**負の PLAN**: shelxl は `Molecule` の図だけ書き、34i・34k を書かない（`plan_negative`）。takanawa も書かない（警告は今のまま、D-116 の 2）。

### 2.3 初めの Summary of restraints（7）

**塊の順**: SUMP（先頭）、DFIX と DANG、SAME・SADI・NCSY、FLAT、CHIV、DELU、SIMU、ISOR、RIGU（過去の出力 3998 のうち順が違うものは無い）。塊の前の空行は 1（CHIV・SIMU は 2）。

| 塊 | 見出しの後の行 |
|---|---|
| DFIX・DANG | `%11.4f%7.3f` と 3 空白と、同じ target・sigma の組を `A - B` で 3 空白で並べる。target の昇順（負の DFIX の下限は負の値、自由変数の target は FVAR の値を掛けた値。この 2 つは確かめていない形） |
| SAME・SADI | `%9.4f` と 3 空白と、SADI の 1 組の距離を並べる（組の順は書いた順）。距離が 1 つの組は書かない（観察していない） |
| FLAT | `%9.4f` と 3 空白と、原子を 1 空白で並べる |
| CHIV | `' %-5s%7.4f  %6.4f  '` と、結合した原子を 2 空白で並べる |
| DELU・SIMU・RIGU | sigma ごとの行（sigma の昇順）。`%9.4f` と 3 空白と、組を 3 空白で並べる。組の順は restraint の表と同じ（保存した 2244206 の DELU 111 組で同じ並び。SIMU は表と同じ `_partition_pairs`） |
| ISOR | sigma ごとの行。`%9.4f` と 4 空白と、原子を 2 空白で並べる（端の原子は sigma の 2 倍で別の行） |
| SUMP | `' c, sigma, c1, #fv1, c2, #fv2, ... for SUMP:  c = c1*fv1 + c2*fv2 + ...'`、行は `%10.5f%10.5f` と項ごとの `%12.5f%5.0f.` |

**折り返し**: 組の数が多いと行が折り返され、各行に sigma が付く。過去の出力 3495 の群のうち、「1 行の組の数 = 12 − その行の最も長い名前の長さ」の規則で行の分け方が全部合うのは **3309（94.7 %）**（`probe_listing_diagnostics.py wrap`）。外れる群は、同じ名前の長さの行でも 9 組や 10 組になる（保存した 2244206 の DELU の 6 行目は名前 3 文字を含んで 10 組、1 行目は 9 組）。規則は見つからなかった。**折り返す行があるときは警告で名指す**（`restraint_summary.UNVERIFIED_FILL`）。

**書かないもの**: DANG の負の sigma（takanawa が拒否）。**書くが確かめていない形**は警告で名指す（§13）: 負の DFIX の下限（負の target）、DFIX・DANG・CHIV の target が自由変数のもの（自由変数の値を掛けた値。コードはこの形で IndexError になっていた）。`Floating origin restraints generated` は、極性の空間群などの条件で書く（§13）。

### 2.4 H の生成（14）

- 行: H ごと。座標は各サイクルの初めの位置（`Cycle.sites_at_start`: 拘束で置いた後）、AFIX は `mn`、d(X-H) は親までの距離、shift は前の表の位置からの移動量（Å）。最終の前の表は最後の構造の位置と、最後のサイクルの初めの位置の差。
- **shift の基準**: 最初の表は .ins の位置から。座標が 0 0 0 の H（HFIX）は、`m` が 3、8、13、14（shelxl が表の前に置く）のとき 0.000、それ以外（`m` が 1、2、4、16 ほか）は原点からの距離（過去の出力 14 入力で確かめた。33 の H の 2 番目・3 番目は 1.5 Å ほど違った入力が残る）。座標 0 0 0 の H が最初の表にあるときは警告で名指す（原点から測る形、33 の 2 番目・3 番目。§13）。
- **conformation の原子**（`hydrogen_listing.conformation`）: `m` が 1・2・4 は、親に結合した H でない原子を全部（接続表の距離の順）。`m` が 3・9 は、親の最初の隣と、その隣に結合した（親でない）最初の原子。`m` が 8・13・14 は、親の最初の隣とそのグループの最初の H。`m` が 16 は親の隣 1 つ。過去の出力 391 listing の最初の表で、`m` ごとに合った行（合った / 全部）: 13 は 918/918、14 は 49/49、8 は 33/33、9 は 22/22、3 は 258/261、1 は 133/140、2 は 826/870、4 は 941/999、16 は 52/53。**`m` が 15（B-H のクラスターで `Z001` などの仮の原子）は 0/6**: 書かず警告で名指す。全部は合わなかった `m`（1、2、3、4、16）は、その `m` の H があるとき警告で名指す（合った数と全部の数を書く。全部合った 8、9、13、14 は名指さない。§13）。
- 書かない: AFIX 7（m = 0）の H（水の H。表の形は観察していない）は行を書かず警告で名指す（`NOT_LISTED`）。
- MORE と L.S.: §1。

## 3. 確かめた入力と前後の数

保存した 40 入力を main と今のブランチで回した。

| 節（`probe_listing_matrix2.py summary`、shelxl / takanawa） | 前 | 後 |
|---|---|---|
| 7 初めの Summary of restraints | 4 / 0 | 4 / 4 |
| 14 H の生成 | 28 / 0 | 28 / 28 |
| 31 Analysis of variance | 33 / 0 | 33 / 33 |
| 34i Fourier peaks | 5 / 0 | 5 / 4 |
| 34k Shortest distances | 5 / 0 | 5 / 4 |

34i・34k の 1 入力の違いは FMAP 3（takanawa が計算しない。D-116 の範囲の外）。`plan_negative` は shelxl も書かない。

- **空行**（`gaps`）: 比べた隣り合う行の対 9165（前）、9743（後）で、空行の数が違う対 **0 と 0**。`blanks`: 7（2, 1）、14（3, 1）、31（3, 2）、34i（2, 1）、34k（1, 1）が shelxl と同じ（31 と 14 の前の空行 3 は、最初の実装で 2 にして `gaps` が 5 つ違ったのを直した）。
- **行末の空白**（`trail`）: 前は 14 の行 138 行（75 文字）と 7 の見出し 5 行が shelxl だけ空白を持っていたのが、後は 34j（Molecule、書かない）の 16 行だけ（L-6d までの 0 を悪くしていない）。

## 4. 値の一致

保存した 33 入力（`probe_listing_diagnostics.py compare l6e/after`。基準は `listing_diagnostics_check` の冒頭）。節の数は 7、14、31、34i・34k（34k は 34i と同じ表で数えない）の合計 77 で、**形（見出し、行数、空行、各行の digits を `#` にした形）が合ったのは 77 / 77**。

- Summary: 見出しと並びの項目は全部合った（21 / 21 項目）。行の分け方は 175 / 178 行。違う 3 行は折り返し（§2.3）。
- H の生成: 行ごとの値（座標 0.0006、d(X-H) 0.0005、shift 0.002 以内）は、`more2`・`more3`・`names` などで全部合った。違いが出る入力は、回転するグループ（`npd`）で H の位置が精密化の差で動いた入力。
- Analysis of variance: 境は 594 のうち **551（93 %）** が shelxl と同じ。人数が同じ群は 660 のうち 425。人数が同じ群の GooF・K・R1 は 1134 のうち **1068（94 %）**（GooF は 1.5 %、K と R1 は 0.003 以内）。違いの大きいのは `npd`・`split`（Fc の小さい群の K が大きい入力。K 310 対 352 など）と `exti`（§2.1）。
- Q の表: 55 行が全部、名前・位置（0.002）・sof・高さ（0.02）が合い、4 つの近い原子の距離 220 / 220 が合った。
- 距離の組: 253 組のうち 253 組が合った（`plan0` で shelxl に無い 1 組が出る）。

| 入力 | 節 | 形が合った | 境 | 人数が同じ群 | 値 | Q | 距離の組 | 違い |
|---|---|---|---|---|---|---|---|---|
| bond | 2 | 2 | 18/18 | 16/20 | 42/42 | 0/0 | 0/0 | 0 |
| bond_h | 2 | 2 | 18/18 | 16/20 | 42/42 | 0/0 | 0/0 | 0 |
| bond_ls0 | 2 | 2 | 17/18 | 11/20 | 32/32 | 0/0 | 0/0 | 0 |
| centro | 2 | 2 | 18/18 | 16/20 | 42/42 | 0/0 | 0/0 | 0 |
| dang_only | 2 | 2 | 17/18 | 11/20 | 32/32 | 0/0 | 0/0 | 0 |
| dfix_only | 2 | 2 | 17/18 | 11/20 | 32/32 | 0/0 | 0/0 | 0 |
| disorder_eadp | 1 | 1 | 18/18 | 18/20 | 38/46 | 0/0 | 0/0 | 8 |
| disorder_more3 | 2 | 2 | 18/18 | 18/20 | 38/46 | 0/0 | 0/0 | 8 |
| exti | 2 | 2 | 17/18 | 10/20 | 14/30 | 0/0 | 0/0 | 16 |
| exyz_site | 1 | 1 | 16/18 | 14/20 | 34/36 | 0/0 | 0/0 | 2 |
| fmap3 | 2 | 2 | 18/18 | 16/20 | 42/42 | 0/0 | 0/0 | 2 |
| fmap_plan | 4 | 4 | 18/18 | 16/20 | 42/42 | 10/10 | 29/29 | 0 |
| list4_only | 4 | 4 | 18/18 | 16/20 | 42/42 | 20/20 | 110/110 | 1 |
| ls0_more3 | 3 | 3 | 17/18 | 11/20 | 32/32 | 0/0 | 0/0 | 0 |
| ls4 | 2 | 2 | 18/18 | 16/20 | 42/42 | 0/0 | 0/0 | 0 |
| more0 | 1 | 1 | 17/18 | 13/20 | 36/36 | 0/0 | 0/0 | 0 |
| more1 | 2 | 2 | 17/18 | 13/20 | 36/36 | 0/0 | 0/0 | 0 |
| more2 | 5 | 5 | 17/18 | 13/20 | 36/36 | 0/0 | 0/0 | 0 |
| more3 | 5 | 5 | 17/18 | 13/20 | 36/36 | 0/0 | 0/0 | 0 |
| names | 2 | 2 | 15/18 | 12/20 | 29/29 | 0/0 | 0/0 | 0 |
| names_long | 2 | 2 | 15/18 | 12/20 | 29/29 | 0/0 | 0/0 | 0 |
| nc_conf_htab | 2 | 2 | 16/18 | 8/20 | 22/22 | 0/0 | 0/0 | 0 |
| nc_ls0_tables | 2 | 2 | 17/18 | 7/20 | 20/20 | 0/0 | 0/0 | 0 |
| noncentro | 2 | 2 | 16/18 | 8/20 | 22/22 | 0/0 | 0/0 | 0 |
| noncentro_bond | 4 | 4 | 16/18 | 8/20 | 22/22 | 5/5 | 4/4 | 0 |
| nowght | 2 | 2 | 17/18 | 13/20 | 36/36 | 0/0 | 0/0 | 0 |
| npd | 2 | 2 | 11/18 | 6/20 | 6/17 | 0/0 | 0/0 | 14 |
| plan0 | 4 | 4 | 18/18 | 16/20 | 42/42 | 20/20 | 110/110 | 1 |
| plan_negative | 2 | 2 | 18/18 | 16/20 | 42/42 | 0/0 | 0/0 | 0 |
| short | 2 | 2 | 17/18 | 15/20 | 32/35 | 0/0 | 0/0 | 3 |
| split | 2 | 2 | 16/18 | 13/20 | 13/31 | 0/0 | 0/0 | 18 |
| symbond | 2 | 2 | 17/18 | 11/20 | 32/32 | 0/0 | 0/0 | 0 |
| twin2 | 1 | 1 | 11/18 | 12/20 | 31/31 | 0/0 | 0/0 | 0 |

## 5. 決まらなかった形と名指しの警告

| 形 | 書いたもの | 警告 |
|---|---|---|
| 31 の境の升の選び方（§2.1） | 累積が `i N / 10 − 0.00075 N` に届く升 | 毎回 `Analysis of variance: the boundaries of the groups follow a rule found for …` |
| 31 の EXTI の K | 消衰の補正の前の Fc² と m で割った Fo² | EXTI があるとき `Analysis of variance: with EXTI the K of the groups …`（§13） |
| 34i の `^a` の印 | PART のある原子に PART の文字 | PART のある原子があるとき `Fourier peaks: the marks ^a, ^b …` |
| 34i の特殊位置の Q の近い原子 | 点対称で重なる像を 1 つ | sof が 1 でない Q があるとき `… special position (Q…)` |
| 34k の 3.00 Å の境 | 3.00 Å 以下 | 境から 0.01 Å 以内の組があるとき `Shortest distances between peaks: … within 0.01 A` |
| 7 の折り返し（§2.3） | 12 − 最も長い名前 | 折り返す行があるとき `Summary of restraints: the lines of the pairs of the … block …` |
| 7 の負の DFIX の下限、DFIX・DANG・CHIV の自由変数の target | 負の値、自由変数の値を掛けた値 | その形があるとき `Summary of restraints: the lower limits of the negative DFIX …`、`… the targets given by a free variable …`（§13） |
| `Floating origin restraints generated` | 極性の空間群、L.S. 1 以上、CGLS でない、全部の座標を固定した原子がないとき書く | CGLS で書かないとき `Floating origin restraints: with CGLS SHELXL generates no origin-fixing restraint …`（L-6o で狭めた。§14） |
| 14 の `m` が 15 などの conformation | 行は書き、conformation は空 | `… the atoms that determine the conformation of an AFIX … group (m = …) are not verified …` |
| 14 の AFIX 7（m = 0）の H | 行を書かない | `… the atoms of an AFIX … group are not listed …` |
| 14 の shift（0 0 0 の H の一部、33 の 2 番目以降） | §2.4 | 最初の表に座標 0 0 0 の H があるとき `… the shift of a hydrogen atom with no coordinates …`、33 の H の 2 番目以降は `… the shift of the second and third hydrogen atom …`（§13） |
| 14 の conformation の原子が全部は合わなかった `m`（1、2、3、4、16） | §2.4 の規則 | その `m` の H があるとき `… the atoms that determine the conformation of the groups with m = … may differ …`（§13） |

## 6. 期待値を直した既存の試験

shelxl の出力に合わせる方向にだけ直した（許容は緩めていない）:

| 試験 | 直したこと | 理由 |
|---|---|---|
| `tests/shelxl/test_stop_read.py`（`stars` を作る除外の一覧） | takanawa だけが書く警告（31 の境、34i の印と特殊位置、34k、7 の折り返し、14）を、shelxl の ` ** ` の行との比べから外す一覧に足した。レビューの後、14 の除外 `"Idealized hydrogen atom generation: "` は警告の文に固有な前方一致（`… the atoms that determine the conformation`、`… the atoms of an AFIX`、`… the shift of`）に狭め、H の表が例外で落ちた報告 `… generation: KeyError: …` がこの試験で見えるようにした（§13）。足した警告の文も固有な前方一致で足した | 診断の節の確かめていない形を名指す警告（D-116 の 4）は shelxl に無い。L-6c が ATOM 表の 1 列目の警告でしたのと同じ |

ほかの既存の試験（単体 3143、全体、slow）は、期待値を直さずに通った（§8）。

## 7. 実行時間と記憶

- 大きい入力: CCDC 2506278（約 600 原子、L.S. 0、MORE 3、PLAN 50、CONF・HTAB・BOND $H）で、前（main）は 57.30 秒、最大の記憶 643.6 MB。今は **57.53 秒、664.2 MB**（+3 %。H の生成と Summary と Q の表、Analysis of variance を足した）。
- 保存した 40 入力は 1 入力 1〜2 秒（前と同じ）。

## 8. 試験の結果

製品のコードの最後のコミットは `9eae249d`（全体と slow はこれで回した。そのあとは文書だけのコミット）。

- 単体（`tests/unit`）**3166 passed**（L-6d の 3143 に 23 足した）。
- 全体（`pytest -q`）**5036 passed、18 skipped、2 xfailed、0 failed**（606 は slow で外れる。1 時間 9 分 52 秒）。
- slow（`-m slow`）**590 passed、16 xfailed、0 failed**（26 分 47 秒）。
- 足した試験: 単体 23（`tests/unit/test_listing_diagnostics.py`: 群の人数・GooF・K・R1 の式と境の格子、行の桁、Q の近い原子と距離の組、Summary の行の形と折り返し・MORE 2 の見出し、H の行と shift の基準、比べの道具）、shelxl との比べ 4（`tests/shelxl/test_listing_diagnostics_compare.py`: COD 2244206 の L.S. 2 と 0、COD 2023085。形・空行・Summary の項目・H の行・Q の表・距離の組を比べ、境と人数が同じ群の値は割合で比べる）。
- shelxl の比べの試験の途中で見つけた直し: 最初の試験の入力の DANG が名前を 3 つ書いていた（shelxl の `WRONG NUMBER OF ATOM NAMES`。試験の入力の誤り）。Summary の SIMU の組の順を、restraint の表と同じ `_partition_pairs` に揃えた（試験で shelxl と違った）。
- 関わる既存の試験（`test_listing_*_compare`、`test_stop_read`、`test_qpeaks_compare`、`test_restraint_table_compare`）は、`test_stop_read` の除外の一覧（§6）のほかは直さずに通った。

## 9. shelxl の実行回数

試験の外で shelxl を回したのは、**最初の実装で 1 回、レビューの後の直しで 3 回（§13）、origin-fixing restraint を shelxl に合わせた L-6o で 3 回（§14.8）**。最初の 1 回（9 回の枠のうち）: `more2` の入力から DFIX・DANG・SADI・RIGU・SAME を除いたもの（MORE 2、restraint が 0）。shelxl は初めの `Summary of restraints for` を書かなかった（takanawa は書いていたので、MORE 2 で restraint が 0 のときは書かないように直した）。ほかは過去の出力 15971 本の保存したものと、足した試験の中の実行（shelxl の比べ 4 件）だけを使った。確かめたいことで shelxl を回さなかったもの: 負の DFIX の下限と FVAR の target の Summary、`m` が 15 の H の conformation、AFIX 7 の H の行、`Floating origin restraints generated` の出る条件、31 の境の規則（過去の出力と、shelxl の .fcf（Fc が 2 桁）が使えるだけ）。

## 10. 再現のコマンド

```sh
# 過去の shelxl の出力の数
PYTHONPATH=src:scripts/dev env/bin/python scripts/dev/probe_listing_diagnostics.py count
# 規則を過去の出力で試す（shelxl も takanawa の精密化も回さない）
PYTHONPATH=src:scripts/dev env/bin/python scripts/dev/probe_listing_diagnostics.py aov 1500
PYTHONPATH=src:scripts/dev env/bin/python scripts/dev/probe_listing_diagnostics.py qpeaks 600
PYTHONPATH=src:scripts/dev env/bin/python scripts/dev/probe_listing_diagnostics.py pairs 300
PYTHONPATH=src:scripts/dev env/bin/python scripts/dev/probe_listing_diagnostics.py hydrogens 400
PYTHONPATH=src:scripts/dev env/bin/python scripts/dev/probe_listing_diagnostics.py wrap
# `Floating origin restraints generated` の出る条件を過去の出力で数える（§13）
PYTHONPATH=src:scripts/dev env/bin/python scripts/dev/probe_listing_diagnostics.py floating
# 保存した 40 入力を takanawa で回して、4 つの節を shelxl と並べる
PYTHONPATH=src:scripts/dev env/bin/python scripts/dev/probe_listing_format.py l6e/after
for mode in summary blanks gaps trail; do
  L6_OUT=out/l6e/after PYTHONPATH=src:scripts/dev env/bin/python scripts/dev/probe_listing_matrix2.py $mode
done
PYTHONPATH=src:scripts/dev env/bin/python scripts/dev/probe_listing_diagnostics.py compare l6e/after --details
# 試験
PYTHONPATH=src env/bin/python -m pytest -q tests/unit/test_listing_diagnostics.py
PYTHONPATH=src:tests/shelxl SHELXL_MEM=2g env/bin/python -m pytest -q tests/shelxl/test_listing_diagnostics_compare.py
```

## 11. spec の直しが要りそうな点（文案。spec は触っていない）

- §9.3 に L-6e の節を足す: (a) 31 は常に、境は 0.001 の格子の上で、各群の人数・GooF・K（分解能は R1）の式（§2.1）。境の升の選び方は確かめた形（定数 0.00075 N の累積）で書き、確かめていない形を警告で名指す（D-116 の 4）。(b) 34i・34k は FMAP 2 で PLAN が負でないとき、近い原子 4 つ（H 込み、対称像込み）と、3.00 Å 以下の組（§2.2）。負の PLAN は書かない。(c) 7 は MORE 2 以上（MORE 3 は restraint が 0 でも見出し。MORE 2 は restraint がなければ見出しもなし）、種類ごとの形と折り返し（§2.3）。(d) 14 は MORE 1 が最終の前の 1 回、MORE 2 以上が各サイクルの前と最終の前、L.S. 0 が 1 回（§2.4）。
- §9.3 の空行の節に: 31 の前 3・後 2、14 の前 3・後 2、34i の前 2、34k の前 1、7 の前 2、`Floating origin restraints generated` の前 2（MORE 0 は 3）・後は反射の塊の先頭の空行の数に 1 足す（見出しと `Reflections read` は 3、件数の行だけは 2。§13.2）。
- §9.3 の L-6e の節に（レビューの後の直し。§13）: (e) 31 は EXTI があるときも書き、K は確かめていないと警告で名指す。(f) 14 は MORE 1 と L.S. 0 で ATOM の表（`atom_title`）の前に置く（相関の行の後）。(g) 7 の負の DFIX の下限と自由変数の target は書き、確かめていない形と警告で名指す。14 の座標 0 0 0 の H の shift と、conformation の原子が全部は合わなかった `m`（1、2、3、4、16）も名指す。(h) `Floating origin restraints generated` は、極性の空間群で L.S. 1 以上、CGLS でなく、全部の座標を固定した原子がないとき、name.lst だけに、最初の Summary の後（MORE 0 は入力の写しの後）に書く。CGLS か固定した原子のときは、書かない（L-6o で、origin-fixing restraint の数も shelxl に合わせた。文案は §14.9）。
- decisions に D-122 を足す案: 「L-6e の決定: 31 の境は 0.001 の格子で累積が `i N / 10 − 0.00075 N` に届く升とし、合わない境がある（約 1 割）ことを警告で名指す。34i の `^a` は PART の文字で書く。7 の折り返しは『12 − 行の最も長い名前』（94.7 %）で書き、警告で名指す。14 の conformation は `m` ごとの規則（§2.4）で書き、`m` が 15 などは名指す」。レビューの後の直し（§13）で足す案: 「31 の K は EXTI があるとき確かめていないと名指す。`Floating origin restraints generated` は、極性の空間群で L.S. 1 以上、CGLS でなく、全部の座標を固定した原子がないときに書く（過去の出力 825、shelxl 3 回と試験で確かめた。MORE 0 の形は 1 回）。14 の conformation の原子が全部は合わなかった `m`（1、2、3、4、16）と、座標 0 0 0 の H の shift は名指す。Q の間の距離の組は、座標がどの格子の移動にあっても同じ」。

## 12. L-6 の全体で残る節（L-6e の後）

- 34j `Molecule`（負の PLAN の文字の図）: 書かない（D-116 の 2）。35 の `Please cite` は写さない決定。
- FMAP 3〜5（差でない地図）、`WPDB`: L-6 の外。
- 負の DFIX の下限、FVAR の target（書くが、shelxl の Summary は観察していない。警告で名指す。§13）。
- `Floating origin restraints generated`: 書く（§13.2）。origin-fixing restraint の数は L-6o（§14）で shelxl に合わせた（CGLS と全部の座標を固定した原子では数えない。全部固定の原子では正規方程式にも足さない）。残るのは、CGLS で takanawa が origin-fixing の行を正規方程式に残すこと（数には入れない。warning で名指す。§14.4）と、MORE 2 の入力、MORE 0 で件数の行が先頭の塊の形。
- 14 の `m` が 15 などの H（`Z001` の仮の原子）と AFIX 7 の H の行、`Z` の仮の原子の入力の H の位置。conformation の原子が全部は合わなかった `m`（1、2、3、4、16）、座標 0 0 0 の H の shift（警告で名指す）。
- 31 の境の升の規則（全体）、EXTI の K（警告で名指す）。
- 34i の `^a` の印の残りと特殊位置の Q の近い原子、7 の折り返しの規則。
- L-6a〜L-6d の節に残した名指しの形（listing-geometry.md §6 など）。

## 13. レビューの後の直し（2026-11-23）

レビュー（Opus、bd3eb057、`harness` の外の報告）の指摘のうち、2-1・2-6（名指していない形）、2-2（`Floating origin restraints generated`）、2-4・6-2（Q の間の距離の組）、5-1（試験の除外）、3 と 6-1（小さい直し）、2-3（`BOUNDARY_WARNING` の文）、7（spec の文案）を直した。精密化の数値（shift、収束、su の尺度）、H の置き方、Q ピークの探し方は変えていない。範囲の外（負の PLAN の `Molecule`、FMAP 3〜5、WPDB、L-6a〜L-6d の節の中身）には手を付けていない。

### 13.1 名指していなかった形（レビュー 2-1、2-6）

どれも警告は 1 回の実行で 1 回（H の表は `tables.unverified_named` で 1 回）。

| 形 | 警告の文の始め | 出る条件 | 出ない条件 |
|---|---|---|---|
| 31 の EXTI の K | `Analysis of variance: with EXTI the K of the groups is not verified against SHELXL` | `refinement.extinction` があるとき（L.S. 0 でも）。`variance.EXTI_WARNING` | EXTI が無いとき |
| 7 の負の DFIX の下限 | `Summary of restraints: the lower limits of the negative DFIX targets …` | MORE 2 以上で Summary を書き、`lower_bound` の DFIX があるとき | 負でない DFIX |
| 7 の自由変数の target | `Summary of restraints: the targets given by a free variable …` | Summary を書き、DFIX・DANG・CHIV の target が自由変数（`DFIX 21.5 …`）のとき | 数の target |
| 14 の座標 0 0 0 の H の shift | `Idealized hydrogen atom generation: the shift of a hydrogen atom with no coordinates (0 0 0) in the first table is measured from the origin (AFIX m = …` | 最初の表に、書いた座標が 0 0 0 で `m` が 3・8・13・14 でない H があるとき | 座標のある H、2 番目以降の表、`m` が 3・8・13・14 |
| 14 の 33 の 2 番目・3 番目の H | `… the shift of the second and third hydrogen atom of an AFIX 33 group …` | 最初の表に、座標 0 0 0 の AFIX 33 の 2 番目以降の H があるとき | 最初の H、座標のある H、2 番目以降の表 |
| 14 の conformation の原子が全部は合わなかった `m` | `… the atoms that determine the conformation of the groups with m = 1 (the atoms agreed in 133 of 140 rows …`（`m` ごとに 1、2、3、4、16 の合った数 / 全部の数: 133/140、826/870、258/261、941/999、52/53） | その `m` の H の行を書くとき（`hydrogen_listing.AGREEMENT`） | `m` が 8、9、13、14（全部合った）。`m` が 15 などは、これまでの `… not verified against SHELXL; the row is written without them` |

試験: `tests/unit/test_listing_diagnostics.py` に、EXTI のあり・なし（`job.run` で端末と name.lst に 1 回ずつ）、負の DFIX・自由変数の target のあり・なし（`restraint_summary.summary`）、座標 0 0 0 の H（`HFIX 43` は原点から、`HFIX 33` の 2 番目・3 番目）と 2 番目以降の表、`m` = 3 の conformation の文を足した。

**job.py の EXTI・SWAT の警告の意味**（`Warning: Extinction (EXTI) or solvent water (SWAT) correction advice condition not verified`）: shelxl は ` ** Extinction (EXTI) or solvent water (SWAT) correction may be required **` を書くことがある（保存した 15971 本のうち 2859 本）。出す条件は見つかっておらず、takanawa は書かない。EXTI も SWAT も無いときに警告で名指す。K の警告ではない（EXTI があるときの K は上の警告）。警告は変えず、job.py にコメントを足した。

**Summary の自由変数の target は、コードが書けていなかった**（レビューは「コードは書いている」としたが）: `restraint_summary` は `Target.value(ins.fvar)` に `ins.fvar`（リスト）を渡していた。`Target.value` は自由変数の番号の dict を取るので、`DFIX 21.5 …` で `IndexError`（`write_summary` が `Summary of restraints: IndexError: …` と報告して Summary を書かなかった）、FVAR が 3 つ以上あるときは 1 つずれた値を黙って書く形だった。`_variables(ins)`（`{1: FVAR 1, 2: FVAR 2, …}`）を渡すように直した（DFIX 21.5、FVAR 2 が 0.7 のとき target は 1.0500）。shelxl が自由変数の target をどう書くかは観察していない。

### 13.2 `Floating origin restraints generated`（レビュー 2-2）

オーケストレーターの決め（持ち主の決まり: shelxl が .lst に書く行は省かない。D-116 の 4）により、書く方向にした。

**過去の出力**（`probe_listing_diagnostics.py floating`、保存した shelxl の .lst を内容が同じものを除いて 15971 本。数と規則だけで、CCDC の中身は写さない）:

| | 本数 | この行がある |
|---|---|---|
| .ins が読めて極性の空間群ではない | 11903 | **0** |
| 極性の空間群（`structure_seminvariants` の連続の数が 1・2・3 で 787・197・2352） | 3336 | 821 |
| 　のうち L.S. 0 | 2507 | **0** |
| 　のうち L.S. 1 以上 | 829 | 821 |
| 　　行がない 8 の内訳 | | shelxl の入力エラー 4（`FMAP 0` の `PARAMETER OUT OF RANGE`。行より前に止まる）、全部の座標を固定した原子がある 3（sump の対照の ZQ1）、CGLS 1 |
| .ins が takanawa で読めない | 707 | 4（特異な原点の入力） |
| .ins が無い | 25 | 0 |

規則（極性の空間群、L.S. 1 以上、CGLS でない、全部の座標を固定した原子がない）が .ins の読めた 15239 本のうち 15235 本で合う。合わない 4 本は上のエラーの出力。

**行の置き場所と空行**（821 本）: 前の空行は全部 2。後の空行は、反射の塊の最初の行が見出し（`Why rejected`、`Reflections read`）なら 3（571 本）、件数の行だけ（見出しなし）なら 2（250 本）。つまり行の前は結合表（MORE 3 以上は初めの Summary）の後の通常の 2、後は塊の先頭の通常の数に 1 足した形（`listing-reflections.md` §3）。MORE は -1（238）、3（42）、書かない（541）。**name.lst だけ**（端末に出ない。`shelxl.stdout` で確かめた）。行は ` Floating origin restraints generated`（先頭に空白 1、行末の空白なし。821 本全部）。反射の過去の出力の調べ（`survey_listing_reflections.py`）の、この行のある塊 100 は、前の空行の数と塊の全体が全部合う（直す前はこの入力を除いていた）。

**shelxl を試験の外で 3 回回した**（`exti-before/p1-control` の入力から作った P1。`L.S. 3`、`-t1`、`SHELXL_MEM=2g`。`out/l6e/floating/run1〜3`）:

| 回 | 入力 | 結果 |
|---|---|---|
| 1 | `MORE 0` | 行を書く。**前の空行 3（入力の写しの最後の行の後。MORE 0 の通常の数）、後の空行 3**（`Reflections read` の通常の 3 のうち、2 + 1）。restraint 3 |
| 2 | 原子 C1 の x・y・z を全部固定（`10.xxx`） | 行を**書かない**。restraint 0（`REM … using 0 restraints`） |
| 3 | 原子 C1 の x だけ固定 | 行を書く。restraint **2**（固定した方向だけ減る） |

3 は takanawa が拒否する形（極性の空間群の一部だけ固定の座標、`build` の `partly fixed coordinates … in a polar space group`）。takanawa が通すのは、全部固定（2）と固定なし（1）。

**書く条件**（`listing_values.floating_origin_of`）: 極性の空間群（`origin_directions` > 0。`Refinement.n_origin_fixing` と同じ数え方）、`L.S.` が 1 以上（`ins.ls_cycles`）、CGLS でない（`conjugate_gradient`）、全部の座標を固定した原子がない（`fixes_origin`）。**置き場所**: 結合表と初めの Summary の後（`restraint_tables.write_floating_origin`）。前の空行は 2（MORE 0 は 3）。反射の塊の先頭の空行は、通常の数に 1 足す（`listing_values.reflection_lines(…, floating)`。MORE 0 では、通常の MORE 0 で足す 1 を行の前に移す）。

**確かめた形と、確かめていない形**:

- 確かめた: 極性の空間群 3 方向（P1）と 1 方向（P2(1)）、MORE の書かない・0・3、L.S. 0、CGLS（過去の出力 1 本と試験の shelxl 1 回）、全部固定した原子、極性でない群。すべて `tests/shelxl/test_floating_origin.py` で shelxl と比べる（形、前後の空行、反射の塊の空行）。
- 確かめていない: MORE 2（MORE 1 と 3 の間。過去の出力に無い）、MORE 0 で件数の行が先頭の塊（行の後は 1 + 1 とみる。**警告で名指す**）、CGLS は 2 本（過去の出力 1 本と試験）だけ。
- **takanawa が origin-fixing restraint を数に入れること**: shelxl は、CGLS と全部固定した原子のとき origin-fixing restraint を作らず（行なし、`Restrained GooF … for N restraints` の N にも REM の `refined using N restraints` にも入れない）、takanawa は空間群の数（`Refinement.n_origin_fixing`）を入れる。保存した CGLS の入力（P1、DFIX 1・DANG 1）は shelxl 2、takanawa 5。全部固定した P1 の入力は shelxl 0、takanawa 3。収束した構造は変わらない（原点の restraint の残差は 0。Restrained GooF の差は 4 桁目より下）が、restraint の数と Restrained GooF の分母が違う。精密化の数値は変えない決まりなので、**警告で名指すだけ**にした（`Floating origin restraints: SHELXL generates no origin-fixing restraint with CGLS | with an atom that has all three coordinates fixed …`）。選択肢は報告に書いた。**この差は L-6o（§14）で直した**（持ち主の決定、decisions D117 の 1）。CGLS と全部固定した原子では数えず、全部固定した原子では正規方程式にも足さない。警告は CGLS だけに狭めた。

### 13.3 Q の間の距離の組の取りこぼし（レビュー 2-4、6-2）

`peaks_listing.all_pairs` は Q の座標を .ins の原子の近くの像のまま使い、格子の移動を ±(reach + 1) に限っていたので、座標が 1.3 や 3.1 のとき（反転の像との差が移動の範囲の外）、3 Å 以内の組が警告なしで落ちた。差 `p − 像` を先に `np.round` で丸めてから移動を探す形に直した（`fourier.shortest_vectors` と同じ考え）。対称操作と移動と Q をまとめて numpy で計算し（`_near_images`、2000000 要素の塊）、python のループは 3 Å 以内の候補（重なりの除き）だけにした。

- 単体: Q の座標を 1 つ、(1,0,0)、(-1,0,0)、(0,1,-1)、(2,-2,3)、(-3,0,2) ずらしても、組と距離が変わらない（P1、P2(1)、P-1 × 5 × 4 個の Q = 60 通り）。直す前は **60 通りのうち 28 で組が違った**。P-1 で (1.30, 0, 0) と (1.45, 0, 0) の反転の像の 2.5 Å の組は、直す前は落ちた。
- 速さ（`all_pairs`、座標は 0 から 1 の中。組と距離が前と同じ）:

| 空間群 | 操作の数 | PLAN | 前 | 後 | 組の数 |
|---|---|---|---|---|---|
| P 21/c | 4 | 20 | 0.01 秒 | 0.00 秒 | 63 |
| P 21/c | 4 | 50 | 0.05 秒 | 0.01 秒 | 431 |
| P 1 | 1 | 200 | 0.21 秒 | 0.05 秒 | 1729 |
| P 6/m m m | 24 | 200 | 4.57 秒 | 0.59 秒 | 64027 |
| F m -3 m | 192 | 50 | 2.32 秒 | 0.30 秒 | 15289 |
| F m -3 m | 192 | 200 | 36.14 秒 | 4.26 秒 | 247784 |

### 13.4 試験の除外（レビュー 5-1）

`tests/shelxl/test_stop_read.py` の除外 `"Idealized hydrogen atom generation: "` を、警告の文に固有な前方一致 3 つ（`… the atoms that determine the conformation`、`… the atoms of an AFIX`、`… the shift of`）に狭めた。H の表が例外で落ちたときの報告 `Idealized hydrogen atom generation: KeyError: …` はこの試験で見える。13.1・13.2 で足した警告（`Analysis of variance: with EXTI the K of the groups`、`Summary of restraints: the lower limits of the negative DFIX`、`… the targets given by a free variable`、`Floating origin restraints: SHELXL generates no origin-fixing restraint`、`Floating origin restraints: with MORE 0`）も固有な前方一致で足した。

### 13.5 小さい直し

- `variance.BOUNDARY_WARNING` と `test_listing_diagnostics_compare.py` の docstring の文: 「ふつうは 0.001 の 1 段、反射の少ない入力ではそれより大きく」（`twin2` は §2.1）に直した。
- `job._print_difference_map` の docstring（「the table of the .lst is not written」）: 実際（`_print_peaks` が Q の表を書く）に合わせた。
- `tests/unit/test_listing_diagnostics.py` の常に真の `or`（Q の近い原子の距離の順）と、conformation の 2 つの順をどちらも通す形をやめ、shelxl の順（近い順。C1 1.00 Å、C3 1.12 Å）だけにした。
- `Cycle.sites_before` と `_print_hydrogens` の `before` 引数（使われていなかった）を消した。`job.py` の何もしない文（`if previous is None: previous = None`）と重なったコメントを直した。精密化の数値は変わらない（`sites_before` は表示にだけ使うはずだったもの。出力は前と同じ）。
- `listing_reflections_check.py` の docstring、`survey_listing_reflections.py`（この行のある入力を除いていた 2 か所）、`probe_listing_reflections.py`（`reflection_lines` に `floating`）、`listing_diagnostics_check.py`（Summary の塊の終わりに `Floating origin` の行を含めていなかった条件）を、書く形に合わせた。

### 13.6 保存した 40 入力の前後（takanawa が走った 33、最後の製品のコミットで回し直した。`out/l6e/final`）

| 数 | 前（§3、§4） | 後 |
|---|---|---|
| summary（shelxl / takanawa） 7、14、31、34i、34k | 4/4、28/28、33/33、5/4、5/4 | 同じ |
| gaps（隣り合う行の対で空行の数が違う数） | 9743 対中 0 | 9737 対中 **0**（警告の行が増えて対の数が少し変わる） |
| blanks | 5 節とも shelxl と同じ | 同じ |
| trail（行末の空白が shelxl だけ） | 34j の 16 行だけ | 同じ |
| 値の一致 | 77 節の形、Summary 21/21、Q 55 行・近い原子 220/220、距離の組 253/253、境 551/594、人数が同じ群の値 1068/1134 | **全部同じ** |

保存した 40 入力に、極性の空間群で L.S. 1 以上のものは無い（極性は `ccdc`（Cc、L.S. 0）だけ）ので、`Floating origin` の行は前後とも出ない。この行の確かめは、過去の出力 821 本、shelxl の 3 回、試験（`test_floating_origin.py`）。

### 13.7 shelxl の実行回数（試験の外）

最初の実装で 1 回、レビューの後の直しで **3 回**（13.2。この行のためだけ）、計 4 回。バイナリの解析と定数の取り出しはしていない（出力ファイルだけ読んだ）。足した試験は shelxl を回す（`test_floating_origin.py` の 10 件、`test_listing_diagnostics_compare.py` の 4 件など）。

### 13.8 試験の結果

製品のコードの最後のコミットは `29bee75f`（`job.py` の docstring。全体と slow はこれで回した。そのあとは文書と試験のコミット）。

- 単体（`tests/unit`）**3201 passed**（直す前の 3166 に 35 足した）。
- 全体（`pytest -q`）**5081 passed、18 skipped、2 xfailed、0 failed**（606 は slow で外れる。1 時間 10 分。直す前の 5036 に、単体 35 と `test_floating_origin.py` 10 を足した数）。
- slow（`-m slow`）**590 passed、16 xfailed、0 failed**（26 分 35 秒。直す前と同じ数）。
- 足した試験: 単体 35（`tests/unit/test_listing_diagnostics.py`: Q の座標のずらし 15 通り + 反転の組 1、`floating_origin` の条件 9、行の置き場所（MORE 0 と 3 を含む）・CGLS と固定した原子の警告・サイクルなし・反射の塊の空行 6、名指し: conformation・shift・Summary・EXTI 4）、shelxl との比べ 10（`tests/shelxl/test_floating_origin.py`: P1 と P2(1) × MORE の書かない・0・3 の 6、L.S. 0・CGLS・固定した原子の 3、極性でない 1）。
- 期待値を直した既存の試験: `tests/unit/test_listing_diagnostics.py` の 2 つ（Q の近い原子の距離の順の常に真の `or`、conformation の順を近い順だけに。`m` = 4 の H の行の notes に `partly` が入る）。`tests/shelxl/test_stop_read.py` の除外の一覧は §13.4。shelxl の出力に合わせる方向にだけ直した（許容は緩めていない）。
- Windows の CI は未確認（新しい単体試験は `\r\n` と shelxl・CCDC のデータに依らない。shelxl の比べは skip）。

## 14. step L-6o: origin-fixing restraint

持ち主の決定（decisions D117 の 1、2026-11-23）: 精密化に足すかどうかと数を shelxl に合わせる。shelxl は CGLS のときと、全部の座標を固定した原子があるときに origin-fixing restraint を作らず、`Restrained GooF … for N restraints` の N にも .res の REM の `refined using N restraints` にも入れない（§13.2）。takanawa は空間群の数（P1 3、Pc 2、P2(1) 1）を正規方程式に足し、数にも入れていた。

### 基準

- main のコミット: 03064ce2（spec v2.03、D-122、decisions D117）。ブランチ `output/l6o-origin`。製品のコードの最後のコミット: 0460c6c9（`refine.py`、`listing_values.py`、`job.py`。最初の実装は 94463f32）。shelxl: SHELXL 2025/1（`-t1`、`SHELXL_MEM=2g`）。
- 測った 4 入力（CCDC のデータは使っていない。`out/l6o/cases/`）:
  - **A**: P1、C1 の x・y・z を固定、L.S. 3（L-6e の shelxl 2 回目の入力。13978 データ、52 parameters）。
  - **B**: P2(1)（極性の軸は b）、`tests/shelxl/probe.py` の構造（CO1 の x・y・z を固定、riding の CH3、2 つの PART の O）、L.S. 8、5318 データ、62 parameters。
  - **C**: P1、DFIX 1・DANG 1・riding の H、**CGLS 100**（L-6e の保存した CGLS の入力。14146 データ、54 parameters）。
  - **D**: P2(1)、probe の構造、**CGLS 5**、5318 データ、65 parameters。
  shelxl の出力は 4 入力とも保存してある（C の shelxl の出力は L-6e では保存していなかったので、今回回した）。

### 14.1 直す前（main の 03064ce2）と shelxl

restraint の数（`Restrained GooF … for N restraints` の全サイクルと最終の行、REM の数。どちらも同じ数）:

| 入力 | shelxl | takanawa（前） | takanawa（後、14.3） |
|---|---|---|---|
| A（P1、全部固定） | 0 | 3 | 0 |
| B（P2(1)、全部固定） | 0 | 1 | 0 |
| C（P1、CGLS、DFIX・DANG） | 2 | 5 | 2 |
| D（P2(1)、CGLS） | 0 | 1 | 0 |

最終の統計（shelxl / takanawa 前 / takanawa 後）。Restrained GooF は、データが 5000〜14000 あるので N が 3 や 1 違っても 3 桁目に出ない（`(n − p + R) / (n + N − p)` の N）:

| 入力 | Restrained GooF | wR2 | R1（Fo > 4σ / all） |
|---|---|---|---|
| A | 0.526 / 0.526 / 0.526 | 0.0631 / 0.0631 / 0.0630 | 0.0264 / 0.0272（3 つとも同じ） |
| B | 0.684 / 0.684 / 0.684 | 0.0558 3 つとも | 0.0223 / 0.0262（同じ） |
| C | 0.913 3 つとも | 0.2203 3 つとも | 0.0736 / 0.1022（同じ） |
| D | 0.684 3 つとも | 0.0558 3 つとも | 0.0223 / 0.0262（同じ） |

A の wR2 の 0.0630 は shelxl の 0.0631 と `compare` の印字の揺れの範囲（0.06300〜0.06320）の下の端で合う（L.S. 3 で shelxl も収束の途中。前は 0.0631）。最初のサイクルの GooF（A: shelxl 0.305、takanawa 0.528）は、この step の前からある差で、origin-fixing とは関係ない。

サイクルごとの最大の shift/esd（A、B の full matrix。shelxl / 前 / 後。1〜4 サイクル）:

| 入力 | shelxl | 前 | 後 |
|---|---|---|---|
| A | 492.011、−3.667、−0.120 | 492.497、0.039、0.045 | 492.323、0.039、0.047 |
| B | −1.475、0.424、0.031、0.015 | −1.946、0.216、0.076、0.007 | −1.967、0.097、0.071、−0.002 |

shift の差（2 サイクル目から shelxl と takanawa で違う）は直す前からの OSF の扱いなどの差で、origin-fixing を外しても残る。後の値は「前」より shelxl に近い場合も遠い場合もあり、どちらにも寄っていない。

座標（.res）と su（`.lst` の atom の表。5 桁。極性の方向を太字）:

| 入力 | .res の座標の最大の差（分率）前 → 後 | su（shelxl / 前 / 後） |
|---|---|---|
| A | 6.2e-5 → 1.0e-6 | C2 の x・y・z 0.00007 / 0.00006 / **0.00007**。C3 の x 0.00008 / 0.00007 / **0.00008**、y・z 0.00007 / 0.00006 / **0.00007**。ほかの原子も同じ形（前は 3 方向とも 1 桁小さい） |
| B | 3.8e-4 → 1.0e-6 | 極性の方向 y: C1 0.00043 / 0.00040 / **0.00043**、O2B 0.00053 / 0.00038 / **0.00053**、O2A 0.00031 / 0.00030 / **0.00031**。x・z は前から合う（O1、N1、C2、C3 とも） |
| C、D | 前も後も同じ。C は H4A・H4B・H4C の名前の入れ替えを除き 5e-6 以内、D は PART の O2A・O2B（2.3e-4、4.2e-4。CGLS 5 回で収束していない）を除き 1.7e-5 以内 | CGLS の shelxl は su を書かない |

前に su が shelxl より小さかったのは、固定した原子があるのに origin-fixing の行が「原子番号の 2 乗で重みをつけた移動の和 = 0」を余計に課していたためと考える（行を外すと消えた）。後は 5 桁の表の全部が shelxl と同じ。

`compare.compare`（§2 の基準。takanawa の statistics・座標・U・su・FVAR の行）で基準の外の行の数（比べた行の数）:

| 入力 | 前 | 後 |
|---|---|---|
| A | 34（101） | **0**（90） |
| B | 12（110） | **0**（108） |
| C | 20（109） | 19（109）。残りは CGLS の 5 桁の揺れと H4 の名前（前と同じ。`restraints` の行だけ直った） |
| D | 44（95） | 43（95）。残りは CGLS が収束していない途中の U と PART の O（前と同じ。`restraints` の行だけ直った） |

A と B の「基準の外」は、固定した原子があるのに origin-fixing の行が効いていたための座標・su の差だった（上の su と座標の表）。これが全部 shelxl の基準に入った。

### 14.2 直した形

- `listing_values.origin_restraints_generated(ins)`: CGLS でなく、全部の座標を固定した原子がない（`fixes_origin`）とき true。`floating_origin_of`（行を書く条件）はこれを使う（条件は変えていない）。
- **全部の座標を固定した原子がある**とき: `Refinement.origin_rows_in_matrix` が false で、smtbx の最小二乗に `origin_fixing_restraints_type=oop.null()` を渡す（その種類は smtbx の試験が使う手）。origin-fixing の行は正規方程式に足されず、`n_restraints` にも入らない。極性の方向は特殊位置では決まらないので、全部固定した原子 1 つで全部の方向の原点が決まる（方向ごとには作らない。全部固定の原子 1 つの有無だけを見る）。固定した原子の座標は parameter でないので、正規行列は特異にならない（下）。
- **CGLS** のとき: `Refinement.origin_restraints_counted` が false で、`n_restraints`（`Restrained GooF … for N restraints` の N、REM の数、`n_origin_fixing` を足す所）に入らない。**行は正規方程式に残す**（14.4）。
- 極性でない空間群（`n_origin_fixing` が 0）、極性で固定なしの L.S.（今まで通り足す、数える、行を書く）、L.S. 0（サイクルがないので足さない、数えない）は変えていない。`Refinement.n_origin_fixing`（空間群の方向の数）はそのまま。
- `FLOATING_ORIGIN_COUNT_WARNING`（takanawa が数に入れる、という名指し）は、数が shelxl と同じになったので消した。**CGLS だけ**に狭めた警告 `FLOATING_ORIGIN_CGLS_WARNING`（`Floating origin restraints: with CGLS SHELXL generates no origin-fixing restraint …`）を残した（CGLS で行を正規方程式に残すため。14.4）。全部固定の原子のときは（CGLS でも）行を足さないので、名指すものがなく警告を出さない。`Floating origin restraints generated` の行の条件（L-6e、§13.2）は変えていない。

### 14.3 直した後（4 入力）

14.1 の表の「後」の列のとおり。restraint の数は 4 入力とも shelxl と同じ（全サイクル・最終・REM）。A・B（full matrix で全部固定の原子）は、座標（最大 1e-6）と su（5 桁）が shelxl と同じになり、基準の外の行が 0 になった。C・D（CGLS）は、数だけ直り、座標・shift は変わらない（行を残すため。下の 14.4）。

極性で固定なしの L.S. と極性でない入力は変わらない: 保存した 40 入力（14.6）、`test_origin_restraints.py`（P1 3、Pc 2、P2(1) 1 を足す）、`test_su_and_origin.py`（COD の P1 3、Cc 2、Pna2(1) 1、ほか 0）が通る。

### 14.4 CGLS で足さないと正規行列が特異になる形（足さない形を止めた理由）

持ち主の取り決めどおり、まず CGLS で origin-fixing の行を足さない形を試した（正規方程式にも数にも入れない）。

- 固定なしの極性の空間群で、正規行列は origin-fixing の行が無いと**厳密に特異**（極性の方向に零のベクトルがある）。probe の構造（L.S. 3）の P1 で最小の固有値の最大に対する比は、行あり 5.3e-10（零のベクトルは無い）、行なし **−3.1e-18、1.5e-17、3.1e-17**（3 方向。1 つは丸めで負）。P2(1) は行なし **−7.8e-18**（1 方向）。全部固定した原子のあるときは、行の有無によらず 5.3e-10（特異でない。足さない形に問題なし）。
- 行なしの CGLS（takanawa は L.S. と同じく full matrix を Cholesky で解く）を回した。既定の DAMP 0.7（対角を 1.0007 倍）がサイクルの解を守るので、P1（probe、restraint なし、CGLS 6）のサイクルは収束したが、**最後の構造の正規行列は特異**だった（restraint の無いときの共分散の行列には DAMP を足さない。`the normal matrix of the final structure is singular`、su は最後のサイクルのもの）。**`DAMP 0` の P1（CGLS 6）は、1 サイクル目で `RuntimeError: scitbx Error: …normal_equations.h(161): SCITBX_ASSERT(!cholesky.failure) failure in index: 62` で止まった**（行ありは通る。試験 `test_cgls_without_damping_still_solves_because_the_origin_rows_are_kept`）。`DAMP 0` の P2(1)（CGLS 6）は通ったが、固有値が負なので、Cholesky が通るかは丸め次第。restraint のある C は DAMP の対角の足しで通った。
- 特異な行列を丸めの偶然で解く形は取らない（持ち主の取り決め: 特異や発散が出るなら「数にだけ入れない」形にして報告する）。**CGLS では行を正規方程式に残し、数には入れない**。これで CGLS の座標・shift は前と変わらない。

CGLS で行を残すことの影響（shelxl は origin-fixing の行を持たず、共役勾配が零のベクトルの方向へは動かないと推測する。内部は見ていない。takanawa は原子番号の 2 乗で重みをつけた行で原点を決める）: 構造全体が極性の軸に沿って一様にずれうる。C（P1、CGLS 100）と D（P2(1)、CGLS 5）の、shelxl との平均のずれ（分率）は x・y・z が C で +8e-7、+1.5e-6、**−4.6e-6**、D で +4e-7、**+4.2e-6**、−9e-7（C の H4 と D の PART の O を除く）。セル辺に直すと C で約 1.4e-4 Å、D で約 4.6e-5 Å。この一様なずれは restraint の数にも R 値にも効かない。CGLS の警告（上）で名指す。行なしのときは、D で H を除く原子の y が shelxl と 2e-6 以内（行ありは 4.2e-6 のずれ）に近づいたが、特異な行列の丸めの偶然に頼るので採らない。

共役勾配で動かない理由（レビュー 2-1 の補強。shelxl の内部は見ていない）: shift 0 から始めると反復は Krylov 空間 {g, Ng, …} の中だけを動く。N v = 0 の極性の方向 v では Jv = 0 なので vᵀg = 0 で、(N^k v)ᵀg = 0 だから、反復の解は全部 vᵀx = 0 を満たし、極性の一様な移動へは厳密に動かない。shelxl が対角 D（N の対角）で前処理しているなら、同じ導出で (Dv)ᵀx = 0、つまり極性の方向 v の成分で重みづけた Σ D_ii v_i Δx_i = 0 を課している。takanawa の原子番号の重みとの差は重みの差だけで、5e-6（分率）のずれはこの重みの差と合う大きさ。コードは直さない。

### 14.5 確かめていない形と範囲の外

- 持ち主の決定（2026-11-23）: 極性の空間群の一部だけ固定の座標はエラーのまま（上の `build.py` の拒否は変えない）。takanawa の精密化の入力は「確かめた形だけ通し、ほかはエラー」（段階 3・4 と同じ）。
- **拒否する形**（L.S. 1 以上、CGLS を含む。14.11）: (a) 3 つとも固定の符号（10 + x）の原子が、AFIX の拘束で動く（riding の H、AFIX 6・9 の pivot でない原子、AFIX 7・8 の回転群、placed の H）。空間群によらず（非極性の P2(1)/c でも）、`build` は受け付けるが、精密化は `KeyError`（`_parameter_names`）で止まるので、名指しのエラーにする。(1-2) 極性の空間群で、占有率 0（sof 10.0）の全部固定の原子だけ（占有率のある全部固定の原子が無い）。散乱せず、原点を決めない。
- **通す形**（同じ規則。shelxl と比べてはいない）: PART・負の PART・H・Q の全部固定の原子で占有率が 0 でないもの（原点を決める。PART 1 と負の PART 2 は単体の試験、H と Q は単体で試していない）。占有率 0 の原子と占有率のある全部固定の原子が両方あるときは、後者が原点を決める。
- **AFIX 1 の群の原子**（符号は free。`add_group_constraints` で座標を固定する）: shelxl は origin-fixing の行を作って 3 つ数える（14.11）。takanawa は今のまま（行を足して数える）。
- 一部だけ固定の座標（x だけなど）の、極性の空間群での拒否（`build.py` の `partly fixed coordinates … in a polar space group`）は変えていない。shelxl は方向ごとに減らす（§13.2 の run3: P1 で C1 の x だけ固定すると restraint 3 → 2）。受け付けるなら、(1) 固定した座標がどの極性の方向（`structure_seminvariants` のベクトル）を覆うかを原子ごとに調べる（P2(1) は y だけ、P1 は x・y・z それぞれ、Pc は x と z。極性でない軸の固定は覆わない）、(2) smtbx の origin-fixing は方向ごとに行を持つので、覆われた方向の行だけを外す（`origin_fixing_restraints_type` に方向を減らす種類が要る）、(3) 数を覆われた方向の分だけ減らす、(4) 特殊位置にある部分固定の原子の扱い、が要る。shelxl を方向の組ごとに回して確かめる必要がある（今回は 4 回の外）。
- 極性の空間群の L.S. 0 は変えていない（takanawa はサイクルがないので足さず数えない。shelxl は行を書かない: 過去の出力 2507 本。§13.2）。
- CGLS で shelxl が書く su のない atom の表、CGLS 100 回の収束の道筋（shift/esd、Max. shift は shelxl の共役勾配と full matrix で違う。前から）は範囲の外。
- Pc（2 方向）は試験で shelxl と比べた（restraint の数、全部固定の座標・su、CGLS の統計）。Cc、Pca2(1) などは比べていない（数え方は `structure_seminvariants` で同じ）。
- 原子番号の重みと shelxl の origin-fixing の重みの差（I-9。固定なしの L.S. の極性の方向の su）は範囲の外で、そのまま。

### 14.6 保存した 40 入力の前後（takanawa が走った 33、`out/l6o/after`。前は L-6e の最後の製品のコミットで回した `out/l6e/final`。main の 03064ce2 の `src` と同じ）

CGLS か全部固定の原子のある入力は、保存した 40 入力に無い（極性の L.S. 1 以上も無い）。.lst・.res・.fcf を時刻・メモリ・時間表を伏せて比べ、**40 入力とも前と同じ**（変わるものが無いことの確認）。`probe_listing_matrix2.py`: summary、blanks、trail は前と同じ、gaps は 9737 対中**違い 0**（前も 9737 対で 0）。`probe_listing_diagnostics.py compare`: 前と同じ（節 77 の形、Summary 21/21、Q 55 行、近い原子 220/220、距離の組 253/253、境 551/594、人数が同じ群の値 1068/1134）。

### 14.7 試験

- 足した（単体 53。`tests/unit/test_origin_restraints.py` 52、`test_listing_diagnostics.py` の CGLS と全部固定の原子の警告 +1）: P1・P2(1)・Pc × 4 つの形（full matrix、CGLS、全部固定、CGLS と全部固定）で、restraint の数（`n_restraints`）、行が正規方程式に入るか（smtbx の origin-fixing の `add_to` を数える）、`.lst` の `Restrained GooF … for N restraints`（全サイクルと最終）と .res の REM の数。DFIX があるときの数（4、1、1）、サイクルのないとき、極性でない空間群、全部固定の原子で行列が特異でなく収束すること（P1・P2(1)・Pc）、CGLS が収束し特異の警告が出ないこと、**CGLS で `DAMP 0` の P1 が解けること**（行を残す理由の試験）、`listing_values.origin_restraints_generated` の条件 6。
- 足した（shelxl との比べ 33、`tests/shelxl/test_floating_origin.py`）: P1・P2(1)・Pc × 4 つの形 × DFIX の有無の 24 で、restraint の数（全サイクル・最終・REM）が shelxl と同じで期待の数（DFIX を含む）であること。P1・P2(1)・Pc × DFIX の有無の 6 で、全部固定の原子の入力の座標・su・統計が `compare.compare` の基準で合うこと。P1・P2(1)・Pc の CGLS で統計と restraint の数が合うこと。shelxl が無いとき skip。CCDC のデータを使う試験は無い。
- 期待値を直した既存の試験（shelxl の出力に合わせる方向にだけ。許容は緩めていない）:
  - `tests/unit/test_listing_diagnostics.py` の `test_where_shelxl_generates_no_origin_restraint_the_count_that_takanawa_keeps_is_named`（CGLS と固定した原子の 2 通り）: 数が shelxl と同じになったので、CGLS は狭めた警告の文（`Floating origin restraints: with CGLS SHELXL generates no origin-fixing restraint …`）、固定した原子（L.S. と CGLS）は警告が出ないこと、に直した（名指すものが無くなったため）。
  - `tests/shelxl/test_stop_read.py` の除外の前方一致 `"Floating origin restraints: SHELXL generates no origin-fixing restraint"` を狭めた警告の文（`… : with CGLS SHELXL generates no origin-fixing restraint`）に直した。
  - `tests/unit/test_listing_diagnostics.py` の `polar_text` に Pc を足した（試験の道具。期待値ではない）。

### 14.8 shelxl の実行回数（試験の外）

**3 回**（上限の 4 回以内）: 入力 B、D、C。入力 A の shelxl の出力は L-6e の 2 回目のもの。バイナリの解析と定数の取り出しはしていない（出力ファイルを読んだだけ）。新しい試験は shelxl を回す（`test_floating_origin.py` の 33 件）が、これは試験の中。

### 14.9 spec の直しが要りそうな点（文案。spec は触っていない）

- §9.3 の L-6e の節の (h) を直す: 「`Floating origin restraints generated` は、極性の空間群で L.S. 1 以上、CGLS でなく、.ins の符号で 3 つとも固定した原子（AFIX・特殊位置・EXYZ で決まる座標は含まない）がないとき、name.lst だけに、最初の Summary の後（MORE 0 は入力の写しの後）に書く。**origin-fixing restraint は shelxl と同じ条件で作る**（極性の空間群で、CGLS でなく、.ins の符号で 3 つとも固定した原子（AFIX・特殊位置・EXYZ で決まる座標は含まない）がないとき、正規方程式に足し、`Restrained GooF … for N restraints` の N と .res の REM の数に入れる）。.ins の符号で 3 つとも固定した原子（AFIX・特殊位置・EXYZ で決まる座標は含まない）があるときは足さず数えない（その原子 1 つが全部の極性の方向の原点を決める）。CGLS では数えず、正規方程式の特異を避けるために行を残し、極性の軸に沿った一様なずれがありうると警告で名指す（step L-6o、findings listing-diagnostics.md §14）」。
- §9.3 の「名指す形（D-116 の 4）」の「CGLS か.ins の符号で 3 つとも固定した原子（AFIX・特殊位置・EXYZ で決まる座標は含まない）のときの origin-fixing restraint の数（`Floating origin` の行は書かない。step L-6o で shelxl に合わせる）」を「CGLS のときに正規方程式に残す origin-fixing の行（数には入れない。座標が極性の軸に沿って一様にずれうる）」に直す。
- §8（line 358 あたり）の「原点の固定（極性空間群）は smtbx の原子番号の重みの restraint。SHELXL と同じ効き目か [調べる] I-9」の後に「作る条件と数は shelxl と同じ（CGLS と全部固定の原子では作らない。step L-6o）。効き目（重み）の差は I-9」を足す。
- decisions に D-123 を足す案: 「L-6o の決定（持ち主、decisions D117 の 1）: origin-fixing restraint は、極性の空間群で CGLS でなく.ins の符号で 3 つとも固定した原子（AFIX・特殊位置・EXYZ で決まる座標は含まない）がないときだけ作り、数える。全部固定の原子では足さず数えない。CGLS では数えず、特異を避ける行は残す（足さない形は、固有値 −3e-18 の特異な行列を Cholesky で解くので採らない）。一部だけ固定の座標は引き続き拒否（範囲の外）」。
- （14.11 の直し後に足す）L.S. 1 以上（CGLS を含む）のとき、3 つとも固定の符号の原子（AFIX・特殊位置・EXYZ で決まる座標は含まない）が AFIX の拘束で動く形は、空間群によらずエラーにする。占有率 0 の全部固定の原子だけの形は、極性の空間群でエラーにする。極性の空間群の一部だけ固定の座標もエラーのまま（持ち主の決定、2026-11-23）。

### 14.10 試験の結果

製品のコードの最後のコミットは `0460c6c9`（全体と slow はこれで回した。そのあとは文書だけのコミット。最初の実装 94463f32 の後、CGLS と全部固定の原子の警告の条件と `DAMP 0` の試験を足した 1 コミットで、回し直した）。

- 単体（`tests/unit`）**3254 passed**（直す前の 3201 に 53 足した）。
- 全体（`pytest -q`）**5167 passed、18 skipped、2 xfailed、0 failed**（606 は slow で外れる。1 時間 11 分 35 秒。直す前の 5081 に、単体 53 と `test_floating_origin.py` 33 を足した数）。
- slow（`-m slow`）**590 passed、16 xfailed、0 failed**（26 分 45 秒。直す前と同じ数）。
- 既存の試験で期待値を直したのは 14.7 の 2 つだけ（全体・slow の既存の試験は、期待値を直さずに通った）。
- Windows の CI は未確認（新しい単体試験は `\r\n` と shelxl・CCDC のデータに依らない。shelxl の比べは skip）。

### 14.11 レビューの後の直し（レビュー 1-1、1-2、2-1、4-1、4-2、5-1。製品のコードの最後のコミット: 844bcf5a）

レビュー（`harness/handoff/2026-11-15/reviewL6o.out`）の指摘への直し。shelxl は試験の外で 2 回（上限）: (1) AFIX 1 の入力（P1、L.S. 3）、(2) その対照（AFIX 1 なし、P1、L.S. 8）。

- **1 (a) 3 つとも固定の符号の原子が AFIX の拘束で動く形**: takanawa は `build` で受け付け、精密化が `KeyError`（`refine.py` `_parameter_names` の `owner[j]`）で止まった。確かめた形: riding の H3A（AFIX 137）、riding の H3A・H3B・H3C、rigid 群（AFIX 66、C2 が pivot、C3 が 3 つとも固定）。いずれも P1 と P2(1)、Pc、非極性の P2(1)/c で止まった（P2(1)/c の H3A も KeyError）。直し: `build.py` の `_fixed_atoms_not_verified`。L.S. または CGLS（ls_cycles > 0）で、AFIX の拘束で動く原子（riding_h・riding・rotating・placed の H、rigid の pivot 以外）の 3 つとも固定の原子を、空間群によらず「not verified」の名指しのエラーにする。L.S. 0 は精密化がないので拒否しない。shelxl は回していない（拒否の形）。
- **1 (b) AFIX 1 の群の原子**（C1、符号は free、P1、L.S. 3）: shelxl は `Floating origin restraints generated` の行を書き、全サイクルと最終に `Restrained GooF … for 3 restraints`、.res の REM に `refined using 3 restraints`。takanawa も 3。よって製品は変えず、行を足して数える（`fixes_origin` は符号で決めるので、AFIX 1 の原子は数えない）。座標と su: L.S. 8 で、基準の外の行は P1 が 38 行（対照の AFIX 1 なし P1 は 31 行）、P2(1) が 10 行、Pc が 24 行。ずれは極性の軸に沿った 1e-5 級で、I-9（重みの差）と同じ大きさ。統計（R1・wR2・GooF・Restrained GooF）は 3 つとも合う。試験は統計と数だけを比べ、座標と su は書くにとどめた。L.S. 3 の保存出力（まだ収束していない）では FVAR 2 が 2e-3 級ずれるので、比べに使わない。
- **1-2 占有率 0 の全部固定の原子だけ**（極性の空間群、L.S. または CGLS）: 散乱せず原点を決めないので、名指しのエラーにする（CO1 の占有率を 10.0 にした入力）。占有率 0 の CO1 と、占有率のある全部固定の O1 があるときは、O1 が原点を決めて通す（rows は入らず、収束）。
- **1 の通す形**（同じ規則。shelxl とは比べていない）: PART 1（O2A）と負の PART 2（O2B）の全部固定で、占有率が 0 でないもの: 原点を決め、`origin_rows_in_matrix` は偽、`n_restraints` は 0、収束（単体の試験）。H と Q の全部固定の原子は同じ規則で通すが、単体では試していない。
- **2-1 共役勾配の理由**（§14.4 の最後に足した）: shift 0 から始めると反復は Krylov 空間 {g, Ng, …} の中だけを動く。N v = 0 の極性の方向 v で Jv = 0 なので vᵀg = 0、したがって (N^k v)ᵀg = 0 で、反復の解は全部 vᵀx = 0 を満たし、極性の一様な移動へは厳密に動かない。shelxl が対角 D で前処理しているなら、同じ導出で Σ D_ii v_i Δx_i = 0 を課している（shelxl の内部は見ていない）。コードは直さない。
- **4-1**: `test_cgls_without_damping_…` の後半の run に `DAMP 0` を入れた（`run(..., damp0=True)`）。試験の名前と docstring に合った。
- **4-2**: `polar_ins` の docstring を P1、P2(1)、Pc に直した。`KINDS` の注釈を `(kwargs of polar_ins, shelxl generates the origin-fixing restraints)` に直した（中身は 2 つ）。
- **5-1**: §14.9 の spec 文案と D-123 案を「.ins の符号で 3 つとも固定した原子（AFIX・特殊位置・EXYZ で決まる座標は含まない）」に直し、1 の形の扱いを足した。持ち主の決定（2026-11-23: 極性の空間群の一部だけ固定の座標はエラーのまま）を §14.5 に書いた。

試験（単体は `tests/unit/test_origin_restraints.py`、shelxl との比べは `tests/shelxl/test_floating_origin.py`）:
- 足した単体: `KINDS` に AFIX 1 の群を足し、既存の数・行・収束の試験に入れた（P1・P21・PC）。`test_the_condition_in_listing_values` に AFIX 1 の群（生成する）を足した。`test_a_fixed_atom_that_an_afix_constraint_moves_is_refused_with_cycles_in_any_space_group`（riding の H3A の拒否。P1・P21・PC・P2(1)/c の L.S. と CGLS）、`test_a_fixed_atom_of_a_rigid_group_after_its_pivot_is_refused_with_cycles`（rigid 群の C3 の拒否。P1・P2(1)/c。0 サイクルの入力では拒否しない）、`test_a_fixed_atom_that_a_constraint_moves_is_not_refused_without_cycles`（0 サイクル）、`test_the_occupancy_zero_refusal_is_for_polar_space_groups_with_cycles`（占有率 0 の拒否は極性の空間群で、0 サイクルと非極性では出ない）、`test_a_fixed_atom_of_occupancy_zero_alone_is_refused_in_a_polar_space_group_with_cycles`（P1・P21・PC）、`test_an_occupancy_zero_atom_next_to_a_fixed_atom_that_holds_the_origin_is_accepted`（占有率 0 の CO1 と占有率のある O1 は通り、収束する）、`test_a_fixed_part_atom_of_a_nonzero_occupancy_holds_the_origin_and_is_accepted`（PART 1 と負の PART 2 の全部固定で、占有率が 0 でないもの）。
- 足した shelxl との比べ: `test_the_number_of_restraints_is_shelxls_with_cgls_and_with_a_fixed_atom` の KINDS に AFIX 1 の群（P1・P21・Pc × DFIX の有無）、`test_an_atom_in_an_afix_1_group_gives_shelxls_statistics_with_the_origin_rows_counted`（統計と数。座標と su は比べていない）。
- 直した試験: `test_cgls_without_damping_…` の DAMP 0（4-1）と docstring（4-2）。期待値は変えていない。
- 単体: `tests/unit` の全部 **3282 passed**（844bcf5a、約 2 分）。
- slow（`-m slow`）: **590 passed、16 xfailed、0 failed**（844bcf5a、26 分 50 秒。直す前と同じ数）。
- 全体（`pytest -q`）: **5204 passed、18 skipped、2 xfailed、0 failed**（606 は slow で外れる。1 時間 11 分 41 秒。直す前（0460c6c9）の 5167 より 37 多い。844bcf5a）。全体と slow は同時に回した。警告は 5 件（`refine.py:1552` の `RuntimeWarning: invalid value encountered in divide`、`tests/shelxl/test_stop_read.py` の C9 の 5 件）。この直しで足した経路ではなく、直す前からあるかは確かめていない。

保存した 40 入力の前後（`out/l6o/after2` = 844bcf5a、`out/l6o/after` = 0460c6c9、`out/l6e/final` = 前の L-6e の製品）: .lst・.res・.fcf を時刻・メモリ・時間表を伏せて比べ、**40 入力とも `after` と同じ、`out/l6e/final` と同じ**。`probe_listing_matrix2.py`: summary と blanks と trail は前と同じ、gaps は 9737 対中**違い 0**（両方が最後まで走ったのは 33 入力）。CGLS か全部固定の原子のある入力は保存した 40 に無いので、これらの変化は確かめられていない（試験で確かめた）。
