# .lst の反射の節（step L-6b、2026-11-21）

[listing-sections-2.md](listing-sections-2.md)（L-6-0）の §2.2 の 3 つの節を、shelxl の .lst と同じ見出し・欄の幅・桁・出る条件・空行で書いた。`Why rejected`（8）、`Reflections read` の塊と `Inconsistent equivalents`（9）、`Reflection statistics`（11）。標準出力の `Bad equivalents: m` も、規則が決まったので計算した値を書く。実装は `src/takanawa/reflections.py`（`Report` を広げた。`reflection_statistics`）、`listing.py`（行の書式）、`listing_values.py`（MORE ごとに何を書くか、行の並びと空行、双晶の見出し）、`job.py`（初めの塊の順）。比べの道具は `src/takanawa/dev/listing_reflections_check.py`（試験が使う）と `scripts/dev/probe_listing_reflections.py`。過去の shelxl の出力を集めて比べる道具は `scripts/dev/survey_listing_reflections.py`（§0、§5.3、§8）。

## 基準

- main のコミット: b4bf6d41（spec v1.98、D-117、decisions D112）。shelxl: SHELXL 2025/1（`-t1`、`SHELXL_MEM=2g`）。
- 保存した 40 入力（L-0 の 28 と L-6-0 の 12）の shelxl の出力は回し直していない。takanawa が最後まで走るのは 34 入力（残りの 6 は takanawa が拒否するか shelxl が入力エラー。下の §5.2）。
- 規則を探すために、過去の作業の shelxl の出力も使った（shelxl は回していない）。集めて比べる道具は `scripts/dev/survey_listing_reflections.py`（§8）。CCDC の入力の反射の値と h k l の一覧はここに写さない（数と規則だけ）。以下「過去の出力」はこの集め（下の 1675 入力）。
  - **集め方**: メインの `out/` の下の `t.lst` は 12139 本で、`t.ins` と `t.hkl` が隣にあるものが 12017 本。SHELXL の .lst（先頭の見出しの行 `SHELXL -  CRYSTAL STRUCTURE REFINEMENT` で見分ける）は 8039 本、残り 3978 本は takanawa の .lst。SHELXL の .lst のうち反射の塊（`Reflections read` から `Reflection statistics` の終わりまで）があるのは 7602 本。それを (.hkl のバイト列の md5、塊の text) で重ならないようにして **1698 の塊（835 の .hkl）**にした（パスの順で最初のものを代表にする）。
  - **takanawa が読めるのは 1675**。読めない 23 は、D 指数の入力 17、等方性と異方性が混ざった EADP 2、OMIT s > 0 2、MERG 0・1 の 2。
  - **shelxl の版**: 7602 本の全部が `Version 2025/1`（.lst の先頭の見出しの行から数えた）。2019/1 などの古い版の出力は混ざっていない（定義の違いと版の違いを分ける必要はない）。
  - **内訳**（塊の数。`out/` の下の 1 つめのディレクトリの名前から分けたもので、作業の記録で確かめたものではない）:
    - listing の調べ（L-0 の `listing-survey` 13、L-6-0 の `l6survey` 5、`listing-basics` 14、`frag-lines` 4、`bond-listing` 215、`bond-table` 4、`warnings` 46）301。
    - 差分の試験と入力の監査（`differential-stage2` 156、`diff29` 114、`diff29b` 14、`diff2-investigation` 19、`fix29k` 11、`exyz29` 9、`fix29c` 1、`differential-review-300` 3、`silent-input-audit-2` 9、`silent-input-audit-3` 24、`silent-audit` 19、`interim-guards` 4）383。
    - restraint の表・規則の調べ（`restraint-order` 129、`rigu` 111、`delu` 81、`same-order` 74、`sump` 49、`restraint-combinations` 48、`rigu-triclinic` 41、`sadi` 33、`restraint-table-2` 29、`same` 26、`dfix` 22、`chiv` 20、`rigu-components` 19、`simu-isor` 18、`flat` 17、`restraint-weight-rule` 16、`restraint-names` 10、`special-restraints` 10、`chiv-table` 9、`restraint-table` 8、`rwrule` 4、`delu-table` 3、`flat-table` 2、`bump` 1）780。
    - そのほか（`qpeaks-2` 36、`qpeaks-centric` 30、`exti-before` 32、`exti` 10、`swat` 23、`fv-disorder` 19、`constraints-survey` 18、`eadp-exyz` 10、`stage4-survey` 15、`inversion-twin` 3、`negative-part` 1、`convergence` 1、`worktree-archive` 36）234。
  - **元の構造**: 835 の .hkl はバイト列が違うもので、行を並べ替えた中身の md5 でも 835（順を替えただけの写しは無い）。セル（小数 3 桁）で数えると **180**。そのうち 61 は COD・CCDC のデータ由来（CCDC の 2 構造は反射もセルも同じで 2 つの .hkl・32 の塊、`tests/data/cod/` の COD は反射が同じものが 54 の .hkl・223 の塊と、セルが同じで反射が違うもの 26 の .hkl・56 の塊、ほかの作業で `out/` に落とした COD は反射が同じものが 2 の .hkl・17 の塊とセルが同じで反射が違うもの 30 の .hkl・49 の塊）で、**119 は合成の入力のセル**（721 の .hkl、1321 の塊。`tests/data/cod/` の COD と同じものは takanawa の試験の入力と重なる。重なり自体は問題ない）。つまり 1675 は独立な入力の数ではなく、独立な構造はおよそ 180（実データ 61、合成 119）。規則の根拠は、実データでは 61 のセルの下で確かめたことになる。
  - 数え直しの手順は §8。代表の取り方（パスの順の最初）が最初の作業と違うため、同じ塊でも代表の `.ins` が違う入力があり、§2、§5.3 の数は最初の作業の findings から 1 つずつ変わった所がある（直した）。最初の作業で一度だけ調べて、スクリプトに入れていない数（§2.3 の倍精度と単精度の比べ、§2.4 の possible の余裕の試し 1e-9・1e-6・2.5e-6・3e-6、5/6 Å の境の数え）には「最初の調べ」と書いた。

## 1. 節ごとに書いた形と出る条件

| # | 節 | 形 | 出る条件 |
|---|---|---|---|
| 8 | `Why rejected` | 見出し `   h   k   l        Fo^2      Sigma    Why rejected (first 50 of each listed)`（前に空行 2）、行 `%4d%4d%4d%12.2f%10.2f     <理由>`、`** etc. **`、そのあと理由ごとの件数の行（`%9d  Reflections outside SHEL resolution limits rejected`、`…outside OMIT resolution limit rejected`、`Systematically absent reflections rejected`の順） | 行が 1 つでもあるとき見出しと行。件数の行は理由ごとに、その数が 0 でないとき（MORE 0 でも）。`OMIT h k l` の等価反射は行にも件数の行にも出ない（`rejected` の数には入る） |
| 9 | `Reflections read` の塊 | `%9d  Reflections read, of which %7d  rejected`（前に空行 2）、h k l の範囲と `Max. 2-theta`、`Systematic absence violations (I>3sig(I)) before merging`、`Inconsistent equivalents (first 50 only):` と列の見出しと行、`%9d  Inconsistent equivalents`。各行の前に空行 1（`Inconsistent equivalents` の見出しの前は 3） | 常に。`Inconsistent equivalents` の行は MORE 3 以上のとき |
| 11 | `Reflection statistics` | 見出し 1 行（`for all twin components combined (TWST 0 set)` か `for twin component 1 only (TWST 1 set)`）、`Number of data for d > %5.3fA (CIF: max) and d > 0.833A (CIF: full)`、`(ignoring systematic absences):`、found・possible の 4 行（point group と Laue group）、LATT < 0 のとき `Unique Friedel pairs found`・`possible` の 2 行。行の間に空行は無い。前に空行 2 | 常に（MORE 0 でも） |
| 10 | 初めの塊の順 | 結合表と凡例、（初めの Summary は L-6e）、`Why rejected`、`Reflections read` の塊、`Unique reflections`、R(int)、メモリ、`Reflection statistics`、X-H の表、Unit-cell、サイクル | — |

標準出力の ` Systematic absence violations: n    Bad equivalents: m` の m は、`Inconsistent equivalents` の数（§2.3）。

## 2. 規則

### 2.1 数え方（`Reflections read`）

- `rejected` は、SHEL の外 + OMIT の 2θ の限界の外 + 系統消滅 + `OMIT h k l` の等価反射の測定の数（OMIT の h k l の組の個数でなく、落ちた測定の数。`n_omitted_measurements`）。過去の出力 1675 のうち、非整数の OMIT の 1 入力（`x_omit_15`）を除く 1674 で一致した（反転でない法則の双晶 17 入力は §2.5 の規則で合う）。
- SHEL と OMIT の限界の両方の外にある反射は SHEL に数える（SHEL を先に判定する）。合成の入力（SHEL 8 0.8 と OMIT −2 40 を同時に）で、shelxl は SHEL の外 33320、OMIT の限界だけの外 1302 と書き、takanawa の数と一致した（過去の出力では SHEL と OMIT の限界が両方ある入力は無かった）。
- 範囲と `Max. 2-theta`: SHEL と OMIT の限界の内の反射（系統消滅と `OMIT h k l` の反射を含む。落とす前）の h k l の最小・最大と、最小の d から。過去の出力 1675 で全部一致（2θ は小数 2 桁）。
- `Systematic absence violations`（I ≥ 3σ、単精度）は L-2 のまま。

### 2.2 `Why rejected` の行

- **並びはファイルの順**（`.hkl` の順）。ソートはしない。保存した出力の「h の絶対値の昇順に近い」は、その .hkl がそう並んでいたため。確かめ: 並びを代表の指数でソートする案（代表を最大の h k l、最小の h k l、最大の (l, k, h) とし、キーを (h, k, l)・(l, k, h)・(|h|, k, l)、Friedel 反対を含めるか否かの 18 通りと、それに近い変形）は、中心対称の 1573263 の 23 入力では合ったが、非中心対称の P2(1)2(1)2(1) の入力（22 行）では合わなかった。ファイルの順は 28 入力（行がある保存した入力）で全部合い、.hkl の行を無作為の順にした合成の入力（§7）でも shelxl と takanawa の行が一致した（作業の中の考え方は「代表でソート」「ファイルの順」の 2 つ）。
- **行の指数**: 系統消滅の行は、その反射の対称等価の組の代表の指数（`reflections.representative`: 最大の (l, k, h)。Friedel 反対を併せるのは中心対称か MERG 3・4 のとき）。SHEL と OMIT の限界の行は、読んだままの指数。Fo² と σ は単精度で 2 桁。
- **理由**: `systematically absent but >3sig(I)`、`resolution outside SHEL limits`、`resolution outside OMIT limit`（過去の出力に、ほかの理由は無かった）。
- **MORE**:

| MORE | 見出しと行 | SHEL・OMIT の限界の行 | 系統消滅の行 | `Inconsistent equivalents` の一覧 |
|---|---|---|---|---|
| 0 | 無（件数の行は出る） | — | — | 無（数だけ） |
| −1、1（既定）、2 | 有 | 無 | 先頭 50 と、50 に達したら `** etc. **`（ちょうど 50 でも書く） | 無（数だけ） |
| 3、4 | 有 | 理由ごとに先頭 50（` ** etc. **` は無） | 全部（上限も etc も無い。133 で確かめた） | 先頭 50 と、50 に達したら etc |

  SHEL・OMIT の限界の行と系統消滅の行は、**ファイルの順に混ざる**（例: SHEL の行 49、OMIT の行、SHEL の 50 行目、OMIT の行 …、系統消滅の行）。SHEL の 51 行目以降は書かれず、OMIT の行はその後も 50 になるまで続く。MORE 0 では見出しの行がなく、件数の行だけが出る。MORE −1 と 4 は合成の入力（§7）で shelxl と takanawa が一致した。MORE 5 以上、−2、整数でない MORE は未確認で、MORE 3 以上は 3 の形、それ以外は 1 の形で書いて警告で名指す。
- 一覧がない入力（`ccdc` の OMIT h k l の 64 測定など、棄却が `OMIT h k l` だけ）は、`Why rejected` も件数の行も出ない。

### 2.3 `Inconsistent equivalents` と `Bad equivalents`

**規則が決まった。**対称等価の組（n ≥ 2、併合のときと同じ組）の esd of mean（内部の σ = Σ|I − 平均| / (n √(n − 1))）が、測定の σ から作る外部の σ（√(1 / Σ(1/σ²))）の **5 倍を超える**組。`Esd of mean` が内部の σ、`Sigma(Fo^2)` が外部の σ、`Fo^2` が SHELXL の重みつき平均（`shelx_merge` と同じ）。`Bad equivalents`（標準出力）と、.lst の `Inconsistent equivalents` の数は、この組の数。

- 試した候補は 1 つ（「内部の σ / 外部の σ が 5 を超える」）。保存した CCDC の出力の例 2 件は、その .hkl で内部の σ / 外部の σ の大きい方から 1・2 番目が境のすぐ外（1 % 以内）、3 番目は境の内で、数と一覧の値が合った。
- 過去の出力で数が一致: 1675 入力のうち 1673（外れた 2 つは shelxl の入力エラーの出力で、数の行が無い）。一覧の行（47 入力）は 45 入力で全部一致し、2 入力（`special_centre`、`special`）は `Esd of mean` の最後の桁が単精度の丸めで 1 違う（下）。
- shelxl で確かめた（合成の外れ値。1 回目と 2 回目、§7）: n = 2 と 3 の組で、比が 4.6・4.8・4.9 の 3 組は書かれず、5.1・5.2・5.4 の 3 組は書かれた（数 6）。一覧の 6 行（指数、値、N、`Esd of mean`）が takanawa と一致。境目は 4.9 と 5.1 の間で、5 より上と下で割れる。ちょうど 5 倍の組は試していない。
- 一覧の並びは、組の指数（代表の指数）の (l, k, h) の昇順。先頭 50 だけを書く。
- 値は単精度で計算する。倍精度では `Esd of mean` の 2 桁めが違う行が 50 行中 13 行あった（単精度にして 275 行中 273 行が合う。最初の調べ）。残りの 2 行は最後の桁が 1 違う。

### 2.4 `Reflection statistics`

- 見出しの d（CIF: max）: データの最小の d（併合した反射のもの）を小数 3 桁に丸める（過去の出力で 1659 / 1660 一致。ACTA の 15 入力を除く。外れた 1 つは別の HKLF の入力）。2 つめは 0.833 で一定（統計のある 1675 のうち 1674。残りの 1 つは ACTA の入力で、データが 0.833 より外まで届かないとき shelxl は 2 つめもデータの d にする。takanawa は ACTA を止めているので書かない）。
- found（point group）: 併合した unique 反射の数（Friedel 反対を併せるかは `Friedel opposites merged` と同じ）。1 列めは全部、2 列めは d > 5/6 Å。found（Laue group）は Friedel 反対を併せた数。`Unique Friedel pairs found` = point group − Laue group（MERG 4 では 0）。LATT < 0 のときだけ書く（空間群が中心対称でも、`SYMM` に反転を明示して LATT −1 の入力は 0 と 0 を書く。過去の出力で 4 入力）。
- possible: `miller.build_set`（cctbx）の unique 反射の数。point group は Friedel 反対を別に、Laue group は併せて（中心対称の群は同じ）。Friedel pairs possible = point group − Laue group。1 列めは d ≥ データの最小の d（**相対 2.5e-6 の余裕を足す**。余裕なしでは 4819 の期待に 4818 が出る入力があり、1e-6 では足りない入力と、3e-6 では足りすぎる入力があった（最初の調べ）。過去の出力の異なる組（データの最小の d、セル、対称、shelxl の数）294 のうち 293 が合う。合わない 1 つは別の HKLF の入力 `unsupported-006`）、2 列めは **データの届く範囲によらず** d > 5/6 Å（データが 1.0 Å までなら、2 列めの possible は found より多い）。
- 2 列めの境（d ちょうど 5/6 Å の反射）: shelxl は d = 5/6 Å の反射を、約半数だけ数える（単精度の丸めらしい）。1 本だけの入力は 60 入力のうち 52 が数え、8 が数えず、2 本の入力は 13 入力とも 2 本とも数え、辺が 10〜100 Å の立方晶の合成の入力では、13〜150 本のうち約半数を数えた。takanawa は全部数える（相対 1e-9 の余裕）。余裕を 0 にして厳密な `>` にすると、数える入力が 190 / 236 になる（余裕 1e-9 は 223 / 236。最初の調べ）。相対 1e-9 以内にちょうど 5/6 Å の反射がある入力は、整数の辺の合成の入力だけで、実データの入力は 236 のうち 0（最初の調べ）。
  - **shelxl の判定は、5/6 Å のちょうどだけでなく相対 1e-7 ほどの幅で揺れる**（単精度の丸め）。過去の出力（survey）で、相対 1e-6 以内に possible の反射がある入力（TWIN なし）は 996（34 の異なるセル）。2 列めの数が shelxl と違う 216 入力（21 の形）は全部ここに入り、残りの 780 は一致した。COD の実データ 2022851（セル 9.759 11.7951 16.7553、P2(1)2(1)2(1)）では、d が 5/6 Å の相対 1.3e-7 下の反射 1 本を shelxl が found の 2 列めに数え（3497）、takanawa は数えない（3496）。`chiv-table/width/-1_9999`（合成、セル 75.4153 80.8021 86.1889、P-1）では、d が 5/6 Å の相対 1.2e-7 上の反射 1 本を shelxl が possible の 2 列めに数えず、takanawa は数える（1900820 対 1900821）。そこで takanawa の数え方（相対 1e-9）は変えず、**相対 1e-6 以内の反射があるときは警告で名指す**（§4。直しの指示は相対 1e-9 以内だったが、この 6 入力が外れるので相対 1e-6 に広げた）。
- 1 列めの余裕の帯 [d(min)(1 − 2.5e-6), d(min)) に、データにない possible の反射が入る入力（d(min) の反射そのものは丸めの相対 1e-9 で除く）: 過去の出力で 12 入力（3 つの異なるセル・d(min)）で、12 とも shelxl の数と一致した（帯の反射を数える）。入る見込みは possible の数 N に対しておよそ 7.5e-6 × N（N = 5 千で約 0.04、5 万で約 0.4）で、大きいセルほど 1 多く数えやすい。この余裕は経験的なので、入るときは警告で名指す（§4）。
- 双晶: `TWIN` があり、n（成分の数）が正（省略は 2）で BASF があるとき `for twin component 1 only (TWST 1 set)`。BASF がない、n が負、TWIN がない（BASF だけも）ときは `for all twin components combined (TWST 0 set)`（双晶の 43 入力のうち、見出しが合わなかったものは無い）。数は、component 1 only では双晶でない入力と同じ。all components combined では、反転の双晶（takanawa が受けつける形）のとき、Laue の各組を Friedel 反対とともに見つかったと数える（`Unique Friedel pairs found` = Laue で見つかった数 − 中心対称の反射の数、point group の数 = Laue + Friedel pairs。Friedel 反対を半分にした P2(1)2(1)2(1) の入力で shelxl と一致、過去の出力でも `real_twin_no_basf` で一致）。反転でない法則では、データが完全のときは双晶でない入力と同じで、不完全なときは未確認（警告で名指す）。
- 空間群が高い入力（立方晶・六方晶）は過去の出力にあり、`probe_listing_matrix2.py` の保存した 40 入力には無い。

### 2.5 反転でない法則の双晶と系統消滅

`TWIN` の法則が反転（行列がない、または −1 の行列。成分 2）のときは、系統消滅の反射を通常どおり落とし、数える（過去の出力の cod-2020017、2023137、2023184）。**反転でない法則**（過去の出力の `TWIN 1 0 1 0 -1 0 0 0 -1 2` の 2023004 など。takanawa が受けつけない `TWIN -1 0 0 0 1 0 0 0 -1 -4` の 4 入力。shelxl で確かめた takanawa が受けつける法則 `TWIN 0 1 0 1 0 0 0 0 -1 2`）では、shelxl は系統消滅の反射を併合の前に落とさない:

- `rejected` にも `Systematic absence violations`（0 になる）にも、件数の行にも、行にも出ない。
- R(int) と `Inconsistent equivalents`（数と一覧）の併合には入る（系統消滅の反射だけの組が一覧に出る）。
- 併合のあと、系統消滅の組を落とす。`Unique reflections` の数と R(sigma) は、系統消滅を除いたもの。

確かめ: shelxl の 4 回目（§7。`TWIN 0 1 0 1 0 0 0 0 -1 2` の入力に、軸の系統消滅の強い測定（60）と弱い測定（1.5）を 9 つの指数に足した。takanawa が受けつける法則）で、R(int) 0.9512（系統消滅を併合に入れた値。落としてから併合すると 0.0000）、`Inconsistent equivalents` 9（足した 9 つの指数）、violations 0、unique は足す前と同じ。過去の出力で反転でない法則の TWIN になる 17 入力は、R(int)、`Inconsistent equivalents`、塊の全体が全部 shelxl と一致する。系統消滅を落としてから併合する形にすると、そのうち 3 入力で R(int) が最後の桁で外れる（併合に入れた値が shelxl の値）:

| 入力 | shelxl（併合に入れた値） | 系統消滅を落としてから併合した値 |
|---|---|---|
| `stage4-survey/real/2023004`（`TWIN 1 0 1 0 -1 0 0 0 -1 2`） | 0.0563 | 0.0556 |
| `stage4-survey/boundaries/noncent_equal`（`TWIN -1 0 0 0 1 0 0 0 -1 -4`） | 0.0369 | 0.0368 |
| `stage4-survey/boundaries/noncent_component_1`（同上） | 0.0369 | 0.0368 |

`prepare` の `Options.twin_composite`（`options_for` が反転でない TWIN から決める）で、系統消滅を併合のあとに落とす。精密化に使う反射（併合した反射）は変わらない（単体の試験で併合した Fo² と σ が双晶でない経路と同じことを確かめる）。

## 3. 空行

`Listing.gap` で、各行の前の空行の数（shelxl の数）を決める。

- 見出しの `Why rejected` と `Reflections read`: 前に 2（前の節が結合表か凡例のとき）。件数の行だけ（見出しなし）: 前に 1。行の後の件数の行（etc の後も）: 前に 1。`Reflections read` の前（件数の行の後）: 2。範囲、`Systematic absence violations`、`Inconsistent equivalents` の数: 各 1。`Inconsistent equivalents (first 50 only):` の見出し: 前に 3。一覧の後の etc: 前に 1。
- MORE 0 では、前の節が入力の写しの最後の行で、1 行増える（件数の行だけ 2、`Reflections read` の前 3）。
- ` Floating origin restraints generated` の後は、shelxl はさらに 1 行空けて（見出し 3、`Reflections read` の前 3、件数の行だけ 2）。保存した 40 入力にこの行は無く、過去の出力の 99 の塊にある。**takanawa は L-6e のレビューの後の直しでこの行を書く**（極性の空間群、L.S. 1 以上、CGLS でない、全部の座標を固定した原子がないとき。`listing_values.reflection_lines(…, floating)`。listing-diagnostics.md §13.2）。
- `Reflection statistics` の前は 2、行の間は 0。

過去の出力で、ブロックの中身と先頭の空行を比べた（上の `Floating origin` の入力を除く。L-6e の直しの後は、この行のある塊 100 も入れて比べ、全部一致する）: 1674 入力のうち 1665 でブロック全体が一致、先頭の空行は 1672 で一致。

## 4. 決まらなかった形と名指しの警告（D-116 の 4）

- 2 列めの境の d = 5/6 Å の反射（§2.4）: takanawa は相対 1e-9 以内の反射を全部数える。shelxl は一部しか数えず、判定は相対 1e-7 ほどの幅で揺れる。2 列めの possible か found に、d が 5/6 Å の相対 1e-6 以内の反射があるときだけ警告で名指す: `Warning: reflection statistics: N unique reflection(s) have d within a relative 1e-06 of 0.833A (5/6 A); SHELXL counts only some of the reflections at that limit, so the numbers for d > 0.833A may differ`（数は possible の Laue group の反射）。保存した 40 入力では出ない。過去の出力では TWIN なしの 996 入力（34 のセル）で出て、2 列めの数が違う 216 入力の全部を含む。
- 1 列めの possible の余裕 2.5e-6: 経験的で、294 のうち 1 つ（`unsupported-006`、別の HKLF の入力）が合わない。余裕の帯 [d(min)(1 − 2.5e-6), d(min)) に、データにない possible の反射が入るときだけ警告で名指す（d(min) の反射そのものは丸めの相対 1e-9 で除く）: `Warning: reflection statistics: n (point group) and m (Laue group) of the unique reflections possible for all the data are not in the data and lie within a relative 2.5e-06 below its d(min), where SHELXL's limit is not verified; its numbers possible may differ`（n、m は帯の反射の数）。保存した 40 入力では出ない。過去の出力では 12 入力（3 つのセル・d(min)）で出て、12 とも shelxl の数と一致した。
- `Why rejected`・`Inconsistent equivalents` の MORE 5 以上、−2、整数でない MORE: 書き方は MORE 3 以上は 3、それ以外は 1 とする。`Warning: the lists of the rejected and the inconsistent reflections are written as for MORE … (SHELXL's lists for MORE … are not verified)`。
- `Inconsistent equivalents` の一覧がちょうど 50 組のとき `** etc. **` を書くか（系統消滅の行ではちょうど 50 で書く観察がある。同じ作りにした）: 未確認。名指さない（珍しい境目）。
- 反転でない TWIN の法則で、all components combined（BASF なしか n < 0）のとき、found の数は双晶でない入力の数にして、データが不完全（found < possible）のときだけ警告: `Warning: reflection statistics of a TWIN law other than the inversion with all the twin components combined (TWST 0) are written as for untwinned data (not verified for incomplete data)`。
- 反転でない法則の TWIN の `Reflection statistics`（見出しは確かめた。数は、BASF があるときは双晶でない入力と同じで確かめた）。
- `OMIT h k l` に整数でない数を書いた入力（過去の出力の `x_omit_15`: `OMIT 1.5 0 0`）: shelxl は 2 測定を棄却し、takanawa は (1 0 0) の 1 測定を棄却する。形が違う入力なので扱わない。
- takanawa が受けつけない双晶の法則、`ACTA` の `CIF: full` の d、`HKLF 5` は扱わない（takanawa が止める入力）。双晶の法則は `policy` の検査（反転の双晶と、選んだ一般の法則だけ）で止まる。例: `TWIN -1 0 0 0 1 0 0 0 -1 -4` は反転でも選んだ一般の法則でもないので止まる（過去の出力の P1 と単斜晶の 4 入力）。`-4` で受けつけるのは `TWIN 0 1 0 1 0 0 0 0 -1 -4` だけで、a = b、γ = 90、LATT −1、SYMM が P2(1)2(1)2(1) の形のとき（`policy.is_verified_general_twin`。この法則は反転を含まない）。
- 反転でない法則の TWIN で `OMIT h k l` が系統消滅の組を指すとき: 系統消滅の反射を併合の前に落とさないので `OMIT h k l` が当たり、その測定は `rejected` に数える（前の takanawa は系統消滅を先に落とし、`OMIT h k l` は「見つからない」の警告になっていた）。shelxl の形は確かめていない（shelxl は回していない。名指す警告は無く、`OMIT h k l` の等価反射が `rejected` に入る数え方は §2.1 と同じ）。
- `MORE` の語が数として読めないとき（`MORE abc`）: 入力の検査では止まらない（`takanawa` を `MORE abc` の小さい入力で走らせて確かめた。値は NaN になり、L-6a の `Unit-cell contents written for MORE nan` の警告も出る）。反射の節は MORE 1 の形で書き、`Warning: the lists of the rejected and the inconsistent reflections are written as for MORE 1 (SHELXL's lists for MORE nan are not verified)` で名指す。
- 巨大なセル（possible の数が数千万）では `build_set` が数十秒かかる。省略はしない。

## 5. 確かめ

### 5.1 保存した 40 入力の前後（`probe_listing_matrix2.py`、`out/l6b/before` と `out/l6b/after`）

takanawa を main（前）とこのブランチ（後）で 40 入力とも回した（どれも終了コード 0）。両方が最後まで走る 33 入力（保存した 28 のうち 24 と、足した 12 のうち 9）で shelxl と並べた。

| 項目 | 前 | 後 |
|---|---|---|
| 節の入力数（`summary`）: 8 `Why rejected` | shelxl 23 / takanawa 0 | 23 / 23 |
| 同: 9 `Reflections read` | 33 / 0 | 33 / 33 |
| 同: 11 `Reflection statistics` | 33 / 0 | 33 / 33 |
| 空行（`blanks`、見出しの前, 後。同じだった入力数）: 8 | — | (2, 0) 23 / 23 |
| 同: 9 | — | (2, 1) 33 / 33 |
| 同: 11 | — | (2, 0) 33 / 33 |
| 同: 10c `Maximum memory` | 32 / 33 | 33 / 33（MORE 0 の入力で統計の前の空行が揃った） |
| 隣り合う行の組の空行の数（`gaps`。.lst） | 6027 組のうち違い 0 | 7549 組のうち違い 0 |
| 同（標準出力） | 467 組のうち違い 0 | 467 組のうち違い 0 |
| 行末の空白（`trail`。.lst） | 6909 行のうち違い 0 | 8406 行のうち違い 0（新しい節の見出しの長さも同じ: 8 は 77、9 は 55、11 は 61 と 68） |
| 同（標準出力） | 0 | 0 |

L-6a で揃えた空行と行末の空白は崩れない。

### 5.2 値の一致（保存した 40 入力。`probe_listing_reflections.py compare` と `offline`）

保存した shelxl の出力があり、takanawa の .lst も出た 34 入力（上の 33 入力と、takanawa は走るが `swat` のように途中で止まる 1 入力）で、次の値の全部が shelxl の .lst と同じだった: `Why rejected` の行と件数の行、`Reflections read` と `rejected`、範囲と 2θ、`Systematic absence violations`、`Inconsistent equivalents` の数と一覧、`Unique reflections`、`Reflection statistics` の全行と見出し。**34 入力のうち 34 が一致、違った入力は 0**。

takanawa が最後まで走らない入力は、反射の値だけを takanawa の反射の処理（`reflections.prepare`）から書いて比べた:

| 入力 | 結果 |
|---|---|
| `ccdc`（負の PART の H で拒否） | 一致（`Inconsistent equivalents` の 2 組と値、`Reflection statistics` の Friedel pairs の行を含む） |
| `list4`（ACTA を拒否） | 一致 |
| `merge`（MERG 4 を拒否） | 一致（`Friedel pairs found` は 0） |
| `wght6`（WGHT c〜f を拒否） | 一致 |
| `omit_shel`（OMIT s > 0 を拒否） | 一致、ただし `Unique reflections, of which 1 suppressed` の 1（L-6a の決定で 0 を書く。ここだけ違う） |
| `eqiv` | shelxl が入力エラーで、反射の節がない |

### 5.3 過去の出力での確かめ（shelxl は回していない）

1675 入力（重ならない 1698 の塊のうち takanawa が読めるもの。§0）で、takanawa の反射の処理と、行の組み立て（`listing_values.reflection_lines`、`listing.reflection_statistics`）の出力を shelxl の塊と比べた（`survey_listing_reflections.py compare` と `table`。§8）。

| 比べたもの | 一致 / 入力 |
|---|---|
| `Reflections read` の数 | 1675 / 1675 |
| 範囲、2θ | 1675 / 1675、1675 / 1675 |
| `rejected` | 1674 / 1675（外れた 1 は非整数の OMIT） |
| `Systematic absence violations` | 1675 / 1675 |
| `Inconsistent equivalents` の数 | 1673 / 1675（外れた 2 は shelxl の入力エラーの出力） |
| `Inconsistent equivalents` の行（47 入力） | 45 / 47（外れた 2 は `Esd of mean` の最後の桁が単精度で 1 違う） |
| `Why rejected` の系統消滅の行（160 入力） | 160 / 160 |
| R(int)（小数 4 桁） | 1672 / 1675（外れた 3 は shelxl の入力エラーの出力 2 と、takanawa が 0.08215004 の丸めの境で 0.0822 と書くもの 1（shelxl は 0.0821。`qpeaks-2/holdout/2023025`）） |
| 初めの塊（`Why rejected` から `Inconsistent equivalents` の数まで、空行を含む）の全体 | 1669 / 1675 |
| 同: 見出しの前の空行 | 1672 / 1675（外れた 3 は shelxl の入力エラーの出力 2 と `bump/above`。BUMP の表の後で shelxl は 3 行、takanawa は 2 行。L-6b の外。`Floating origin` の入力は別、§3） |
| `Reflection statistics` のブロック全体（TWIN のない 1617 入力） | 1401 / 1617（違う 216 入力は 21 の異なる形で、全部 d = 5/6 Å の相対 1e-6 以内に反射がある入力。§2.4） |
| 同（TWIN のある 43 入力） | 37 / 43（違う 6 入力は 4 つの形: 境の 1 入力、takanawa が受けつけない `TWIN -1 0 0 0 1 0 0 0 -1 -4` の 4 入力（P1 と単斜晶、BASF の有無）、別の HKLF の 1 入力） |

統計の列ごと（ACTA の 15 入力を除く 1660 入力）: 見出しの d の行 1659、found（全データ）1654、found（d > 0.833）1647、possible（全データ）1659、possible（d > 0.833）1449。違いは TWIN の 6 入力と、5/6 Å の入力。

初めの塊の 1675 のうち一致しない 6 入力: `Esd of mean` の最後の桁（`special_centre`、`special`）、shelxl の入力エラー（`basf_only`、`unsupported-007`）、ACTA の警告の行（`frag-lines/acta`）、`OMIT 1.5 0 0`（`x_omit_15`）。

新しい警告（§4）と shelxl との違いの組み合わせ（TWIN も含む 1660 入力）:

| 警告 | 警告あり・違う | 警告あり・一致 | 警告なし・違う | 警告なし・一致 |
|---|---|---|---|---|
| 余裕の帯（possible、全データの列） | 0 | 12 | 1（別の HKLF の `unsupported-006`） | 1647 |
| d = 5/6 Å（found と possible の d > 0.833 の列） | 219 | 792 | 3（`unsupported-006` と、受けつけない `-4` の双晶 2 入力） | 646 |

### 5.4 ほかに見つけたこと（L-6b の外）

- `R(sigma)`（`R(int) = … R(sigma) = …` の行と標準出力の `Data:` の行）は、過去の出力 1675 のうち、takanawa の値（丸める前）と shelxl の値（小数 4 桁）の差が 0.00005 以下（小数 4 桁の丸め）が 718、0.0001 以下が 257、0.001 以下が 495、それより大きいのが 203（shelxl の入力エラーの 2 は R(sigma) の行が無い）。差のある入力は全部 takanawa の値が大きい（203 のうち 203）。合成の入力が多い。takanawa の定義（併合した反射の Σσ / ΣI）が shelxl の定義と違う。R(int) は 1672 / 1675 が一致する。この節では直していない。次のステップ L-6s が使えるように、塊ごとの shelxl と takanawa の値（R(int)、R(sigma)、併合の数など）を `survey_listing_reflections.py compare --csv` が CSV に書く（§8）。**L-6s で定義が決まり直した（§11）。ΣI を OMIT s で置き換えたあとの値で作ると、1673 のうち 1671 が丸めの内に収まり、残りの 2 も差は 0.0001 以下。**

## 6. 試験

- 単体: `tests/unit/test_listing_reflections.py`（54 件。レビューの後の直しで 8 件足した）。行の書式（shelxl の行そのもの。範囲の幅、件数の行、統計の行、Friedel pairs、7 桁の数）、`Report` の値（範囲と 2θ、SHEL と OMIT の限界の数の分け方と先頭 50、行の順、`rejected` に `OMIT h k l` の測定が入ること、系統消滅の行の指数・位置・上限なし、`Inconsistent equivalents` の境の 5 倍・指数・(l, k, h) の順・ガウスの併合には一覧なし）、`reflection_statistics`（found と possible、2 列め、Friedel pairs の行、反転の双晶の数え方）、MORE ごとの行と空行（`reflection_lines`）、双晶の見出しと名指し、反転でない法則の双晶が系統消滅を併合に入れ、併合した Fo² と σ は双晶でない経路と同じこと、`takanawa` の走らせ（MORE 1・3・0 の .lst と標準出力）。レビューの後の直しの試験: possible の余裕の帯に反射が入る合成のセル（a = 7、b = 7.00001 の P222。(4 0 0) が (0 4 0) の相対 1.4e-6 下）と入らないセル（b = 7.001）、5/6 Å の反射のある合成のセル（a = 5）と相対 1e-6 以内・以外の境、警告の出る・出ない条件、読めない MORE（NaN）を名指す警告、`MORE abc` の入力で MORE の警告と 5/6 Å の警告が .lst と標準出力に出ること。
- shelxl と比べる: `tests/shelxl/test_listing_reflections_compare.py`（12 件）。`listing_reflections_check.differences` が、`Why rejected` から `Reflection statistics` までを shelxl と行ごとに（空行込み）比べる。入力は、probe の入力、COD 1573263 の合成の入力（`.hkl` を無作為の順、SHEL と OMIT の限界を同時に、系統消滅の測定を足し、5 倍の境の外れ値を足したもの。MORE −1、0、1、2、3、4 の 6 本）、5 倍の境の確かめ、COD 2244206 の反転の双晶（BASF あり・なし。Friedel 反対を半分にした .hkl）と非中心対称のデータの Friedel pairs の行、takanawa が受けつける反転でない法則の双晶に系統消滅の測定を足した入力。shelxl が無いとき skip。CCDC のデータは使わない。
- Windows の CI: 比べの試験は shelxl が無いと skip。単体の試験は `splitlines()` で読み、`\r\n` と `\n` の両方で通る（`test_blank_lines_and_crlf_do_not_matter_to_the_sections`）。
- 期待値を直した既存の試験: 次の §6.1。

### 6.1 期待値を直した既存の試験

**無し。**既存の試験の期待値は 1 つも変えていない（許容も緩めていない）。`tests/shelxl/test_listing_format_compare.py`、`test_listing_basics_compare.py`、`test_listing_compare.py`（slow を除く 29 件）は、新しい節を足したあとも通った。変えたのは、試験が使う比べの道具 1 つだけ: `src/takanawa/dev/listing_basics_check.py` が `Systematic absence violations: n    Bad equivalents: m` の行を比べるとき、n だけを比べて「takanawa は m に 0 を書く」としていたのを、n と m の両方を比べる形にした（shelxl に合わせる方向。CCDC のデータでも takanawa は shelxl と同じ m を書く）。

レビューの後の直しで 1 つ、試験が使う比べの道具を直した: `tests/shelxl/test_stop_read.py` の `run_both` が takanawa の標準出力から集める `** ... **` の行（shelxl と比べる）から、新しい統計の警告 2 種（§4。d が 5/6 Å の反射、余裕の帯）を除いた。shelxl の試験の合成の入力は辺が整数のセルで、ほとんどに d = 5/6 Å の反射があり、takanawa が警告を書くため（`test_hfix.py`、`test_anis.py` などが `stars(r, "takanawa") == stars(r, "shelxl")` で落ちた）。shelxl が書かない takanawa だけの警告を除く既存のやり方（`correction advice condition not verified` など）と同じ。期待値も許容も変えていない。

試験が見つけた直し: 全体の最初の回で `tests/regression/test_builder_parity.py`（iotbx の経路。モデルに `ins` が無い）の 2 件が `options_for` の `model.ins is None` で落ちた。`twin_composite` を `model.ins` があるときだけ決めるように直し、単体の試験（`test_options_of_a_model_without_instructions_have_no_twin_composite`）を足した。

### 6.2 試験の結果（コミット 801316d9 の製品のコードと試験で。それ以降の差は文書だけ）

- 単体（`tests/unit`）: 3001 passed（レビューの前の 2993 に 8 件足した）。
- 全体（`SHELXL_MEM=2g pytest -q`、1 時間 8 分）: 4849 passed、18 skipped、603 deselected、2 xfailed、0 failed（レビューの前の 4841 passed に 8 件足した）。
- slow（`-m slow`、25 分。全体と並べて回した）: 587 passed、4869 deselected、16 xfailed、0 failed（レビューの前と同じ数）。
- 全体の最初の回（コミット aca5f15c）は shelxl の試験の `test_hfix.py`、`test_anis.py` などが落ちた（新しい警告が標準出力の `**` の行に出るため。§6.1）ので、`run_both` の比べの道具を直して（801316d9）全体を最初から回し直した。slow はコード 801316d9 で回し直した。

## 7. shelxl の実行回数と合成の入力

試験の外で **4 回**（上限 8）。1〜3 回目は `scripts/dev/probe_listing_reflections.py` の合成の入力（保存した COD 1573263 の入力を L.S. 0 にして MORE を変え、SHEL 8 0.8 と OMIT −2 40 を足し、反射を無作為の順にして 133 の系統消滅の測定を足したもの）、4 回目は過去の出力の双晶の入力（`diff29/exact/072-1o`）の写し。

- 1 回目（MORE 2）: 系統消滅の行は先頭 50 と ` ** etc. **`、SHEL・OMIT の限界の行は無し、`Inconsistent equivalents` は数だけ（6）。
- 2 回目（MORE 3）: SHEL と OMIT の限界の行が 50 ずつ、系統消滅の行 133 すべて、ファイルの順に混ざる。` ** etc. **` なし。`Inconsistent equivalents` の一覧 6 行（5.1・5.2・5.4 倍の組）。`Reflections read` の rejected は 35146 = SHEL の外 33320 + OMIT の限界の外 1302 + 系統消滅 524（takanawa の数と同じ）。
- 3 回目（MORE 4）: MORE 3 と同じ形。
- 4 回目（`TWIN 0 1 0 1 0 0 0 0 -1 2`、BASF 0.3、MORE 3、L.S. 1 の入力に、軸の系統消滅の 9 つの指数の測定を、強いもの（60）と弱いもの（1.5）で 2 つずつ、18 測定足した）: `Reflections read` は 1196 で `rejected` 0、`Systematic absence violations` 0、`Inconsistent equivalents` 9（足した 9 つの指数）、R(int) 0.9512、unique は足す前と同じ 1178（§2.5）。

shelxl の起動は 2 回、container のサービスが止まっていて失敗した（`~/.local/container/bin/container system start --disable-kernel-install` で起こした。shelxl は走っていない）。

## 8. 再現のコマンド

```sh
# 保存した 40 入力を takanawa で回す（shelxl は回さない）
PYTHONPATH=src:scripts/dev env/bin/python scripts/dev/probe_listing_format.py l6b/after
for mode in summary blanks gaps trail; do
  L6_OUT=out/l6b/after PYTHONPATH=src:scripts/dev env/bin/python scripts/dev/probe_listing_matrix2.py $mode
done
# 反射の節の値を shelxl の保存した出力と比べる（takanawa が走る 34 入力と、走らない入力を反射の処理から）
PYTHONPATH=src:scripts/dev env/bin/python scripts/dev/probe_listing_reflections.py compare l6b/after
PYTHONPATH=src:scripts/dev env/bin/python scripts/dev/probe_listing_reflections.py offline ccdc list4 merge wght6 omit_shel
# 合成の入力（shelxl は回す。鍵、-t1、2g を通る）
PYTHONPATH=src:scripts/dev env/bin/python scripts/dev/probe_listing_reflections.py make more3 3
PYTHONPATH=src:scripts/dev env/bin/python scripts/dev/probe_listing_reflections.py shelxl more3
# 過去の shelxl の出力の集めと比べ（§0、§5.3。shelxl は回さない。メインの out/ を読み、約 80 秒）
PYTHONPATH=src env/bin/python scripts/dev/survey_listing_reflections.py collect ~/claude/takanawa/out out/l6b/survey_collection.json
PYTHONPATH=src env/bin/python scripts/dev/survey_listing_reflections.py compare out/l6b/survey_collection.json out/l6b/survey_result.json --csv out/l6b/survey_result.csv
PYTHONPATH=src env/bin/python scripts/dev/survey_listing_reflections.py table out/l6b/survey_result.json --show 3
PYTHONPATH=src env/bin/python scripts/dev/survey_listing_reflections.py breakdown out/l6b/survey_collection.json \
  --source "CCDC=cif:tests/data/*.cif" --source "COD in git=cif:tests/data/cod/**/*.cif" \
  --source "COD downloaded for other work=cif:~/claude/takanawa/out/**/*.cif"
# 試験（shelxl があるとき）
PYTHONPATH=src:tests/shelxl SHELXL_MEM=2g env/bin/python -m pytest -q tests/unit/test_listing_reflections.py tests/shelxl/test_listing_reflections_compare.py
```

`survey_listing_reflections.py` の出力（次のステップ L-6s が R(sigma) の定義を探すのに使う）:

- `collect` の JSON: 塊ごとに `dir`（`t.ins`、`t.hkl`、`t.lst` のあるディレクトリの絶対パス）、`rel`（`out/` からの相対）、`top`（1 つめのディレクトリ）、`hkl_md5`、`version`、`copies`（同じ塊の数）。
- `compare` の JSON（`results`）: 塊ごとに `shelxl`（`read`、`rejected`、`unique`、`rint`、`rsigma`（.lst に書かれた小数 4 桁の文字列）、`inconsistent`、`violations`、`friedel`、`statistics` ほか）、`takanawa`（同じ値に、丸める前の `rint_exact`、`rsigma_exact`（`Report.r_int`、`Report.r_sigma`）、`merg`、`more`、`omit_s`、`twin`、`twin_composite`、`acta`、`cell`、`space_group`）、`checks`（上の表の各比べ。True、False、当てはまらないときは null）。takanawa が読めない塊は `error`。
- `--csv`: 1 塊 1 行。列は `dir`、`top`、`copies`、`version`、`error`、`more`、`merg`、`omit_s`、`twin`、`acta`、`twin_composite`、`friedel`、`shelxl_*` と `takanawa_*`（`read`、`rejected`、`unique`、`rint`、`rsigma`、`inconsistent`、`violations`）、`takanawa_rint_exact`、`takanawa_rsigma_exact`、`rsigma_diff`（takanawa の丸める前の R(sigma) − shelxl の R(sigma)）、`check_*`（1 / 0 / 空）。L-6s は `dir` の `t.ins`・`t.hkl` を読んで、R(sigma) の定義の候補を試せる。

## 9. spec の直しが要りそうな点

- §9.2: 標準出力の `Systematic absence violations: n    Bad equivalents: m` の m は 0 でなく、`Inconsistent equivalents` の数（対称等価の組の esd of mean が測定の σ の 5 倍を超えるもの）。「m は規則が決まらないので 0」を直す。
- §9.3: `Why rejected`、`Reflections read` の塊（`Inconsistent equivalents` を含む）、`Reflection statistics` を書くこと。MORE ごとの書き方（§2.2 の表）、系統消滅の行の指数（代表の指数）と順（ファイルの順）、統計の数え方（§2.4）、反転の双晶の統計。
- §9.2: 同じ行の n の定義（「I ≥ 3σ(I) のものの数」）は、**反転でない法則の TWIN では 0** になる（系統消滅の反射を併合の前に落とさず、数えない。§2.5）と書き足す。
- §7 か §9.3（併合の順）: **反転でない法則の TWIN では、系統消滅の反射を併合の前に落とさない**（`rejected`・violations に数えず、R(int) と `Inconsistent equivalents` に入れ、併合のあとに落とす。`Unique reflections` の数と R(sigma) は系統消滅を除いたもの。精密化に使う反射は変わらない）。反転の双晶と双晶でない入力は、これまでどおり併合の前に落とす。
- D-116 の 4（決まらない形は確かめた形だけ書いて名指す）に、このステップの名指す形（§4）を足す。名指す形に、possible の余裕の帯（1 列め）、d が 5/6 Å の相対 1e-6 以内の反射（2 列め）、読めない MORE（NaN）が加わる。

## 10. レビューの後の直し（2026-11-22）

レビュー（Opus、2026-11-21）の指摘ごとに。

- **中: 過去の出力 1674 入力の出どころと再現**: 集めて比べるスクリプト `scripts/dev/survey_listing_reflections.py`（`collect`、`compare`、`table`、`breakdown`）をコミットし、§5.3 の表を再現して数を直した（1674 → 1675。代表の取り方が最初の作業と違う。R(sigma) の 4 区分は 718 / 257 / 495 / 203）。§0 に内訳・shelxl の版（7602 本の全部が 2025/1）・元の構造（セルで 180、うち実データ 61・合成 119）、§8 に手順と L-6s が読む出力の形。塊ごとの shelxl と takanawa の値を JSON と CSV に書く。
- **中: possible の余裕の帯**: 余裕の帯 [d(min)(1 − 2.5e-6), d(min)) にデータにない possible の反射が入るとき `**` の警告 1 行で名指す（`Statistics.band_possible`）。d(min) の反射そのものは相対 1e-9 で除く（指示は `build_set(d_min=余裕の d)` と `build_set(d_min=d_min)` の数の差だったが、過去の出力の異なる組 299 のうち、その差があるのは 91 で、うち 88 は帯の反射でなく d(min) の反射そのものを `build_set` が丸めで落とすためだった（警告が 3 割の入力に出る）。そこで帯の反射の d から数えた）。単体の試験を足した（帯に入るセルと入らないセル）。過去の出力で 12 入力に出て、12 とも shelxl と一致する。
- **中: d = 5/6 Å の反射**: 2 列めに d が 5/6 Å の相対 1e-6 以内の反射があるとき `**` の警告 1 行で名指す（`Statistics.n_at_cif_limit`）。指示は相対 1e-9 以内だったが、過去の出力に shelxl の数が 1 違う入力が 1e-9 の外にあった（COD の 2022851 など。相対 1.3e-7 と 1.2e-7）ので 1e-6 に広げた（数え方は 1e-9 のまま変えない）。TWIN なしの 216 の違いの全部が警告の入力に入る。単体の試験を足した。
- **中: findings §9 の spec の直し**: 反転でない法則の TWIN の併合の順と、§9.2 の n（反転でない TWIN では 0）を足した。
- **低: `-4` の法則と R(int) の例**: §4 と §5.3 の `-4` を行列を書き添えて正した（`policy` で確かめた: `TWIN -1 0 0 0 1 0 0 0 -1 -4` は止まり、`TWIN 0 1 0 1 0 0 0 0 -1 -4` は a = b、γ = 90、LATT −1、P2(1)2(1)2(1) の SYMM で受けつける）。§2.5 の R(int) の例は、shelxl（併合に入れた値）と落としてから併合した値の表にした。
- **低: MORE の語が読めないとき**: 入力の検査では止まらない（確かめた）。反射の節の警告に、読めない MORE（NaN）を「MORE 1 の形で書く」と名指す形を足した（`more == more` の条件を外した）。単体の試験と `MORE abc` の入力の走らせを足した。
- **低: `OMIT h k l` が系統消滅の組を指すとき**: §4 に、反転でない法則の TWIN では棄却に数えるようになったこと、shelxl で確かめていない形であることを 1 行書いた。
- **低: 試験の Fo² と σ の比べ**: `test_a_twin_composite_merges_the_absent_reflections_and_drops_them_afterwards` に、併合した反射の Fo² と σ が双晶でない経路と同じことの比べを足した。
- **試験の道具**: 新しい警告は shelxl の試験の合成の入力（辺が整数）のほとんどに出るため、shelxl と標準出力の `**` の行を比べる `tests/shelxl/test_stop_read.py` の `run_both` から、この 2 種の警告を除いた（§6.1）。
- **確かめ**: 保存した 40 入力を回し直し（`out/l6b/after2`）、`probe_listing_matrix2.py` の summary・gaps・trail・blanks（.lst と標準出力）は前（§5.1）と同じ（違いなし。.lst と標準出力は、時刻と測ったメモリ・時間を除いて前と同じ）。新しい警告は 40 入力のどれにも出ない（40 入力に d が 5/6 Å の反射も、余裕の帯の反射も、読めない MORE も無い）。値の比べ（`compare`、`offline`）は前と同じ。

## 11. R(sigma) の定義（step L-6s、2026-11-22）

- 基準のコミット: main 06b9546c（spec v1.99、decisions D113）。shelxl: SHELXL 2025/1（`-t1`、`SHELXL_MEM=2g`）。過去の出力は §0 の 1675 入力（takanawa が読めるもの）。そのうち R(sigma) の行がある 1673（残りの 2 は shelxl の入力エラーの出力）で数えた。
- 道具: `scripts/dev/search_rsigma.py`（`search`、`make`、`predict`、`shelxl`。再現は下）。併合の前の反射（takanawa の読み込みと棄却の後。系統消滅を除き、OMIT h k l を除き、漸近単位に写した後）を `reflections.prepare` の中の併合の入口から取り、shelxl と同じ併合（`shelx_merge` と同じ式）をして、候補ごとに R(sigma) を作る。数えるのは「shelxl の値（小数 4 桁）との差が 0.00005 以下」。

### 11.1 決まった定義

**R(sigma) = Σσ / ΣI。併合した反射について、σ は併合の σ（内部と外部の大きいほう、1 回だけ測った反射は測定の σ）、I は OMIT s で置き換えたあとの値（0.5·s·σ より小さい I は 0.5·s·σ。既定の s = −2 では −σ）。** 精密化に使う Fo² と σ は、これまでも併合のあとに同じ置き換えをしたものなので、R(sigma) は精密化に使う反射の Σσ / ΣFo² と同じ式になる。takanawa はこれまで置き換える前の値で ΣI を作っていた（置き換えは R(sigma) の後だった）。

| 候補（組み合わせは 1 つと数える） | 差 ≤ 0.00005 | ≤ 0.0001 | ≤ 0.001 | それより大きい |
|---|---|---|---|---|
| 以前の takanawa（置き換える前の併合した I。対照） | 718 | 257 | 495 | 203 |
| **A**: 併合した I を OMIT s で置き換えてから Σσ / ΣI（決めた定義） | **1671** | 2 | 0 | 0 |
| B: 測定ごとに併合の前に置き換え、併合し、Σσ / ΣI | 1569 | 17 | 78 | 9 |
| C: σ を外部の σ だけにする（n > 1。A の置き換えと） | 1352 | 2 | 106 | 213 |
| D: 分母を Σ\|I\|（置き換えなし） | 251 | 55 | 645 | 722 |
| E: 分母を Σ max(I, 0)（置き換えなし） | 294 | 88 | 865 | 426 |
| F: A を単精度で（単精度の併合と、単精度の逐次の和） | 1667 | 6 | 0 | 0 |
| G: 併合しない測定ごとの Σσᵢ / ΣIᵢ（A の置き換えで） | 1348 | 2 | 2 | 321 |

- 候補は A〜G の 7 つ（上限の 8 以内）と、対照の以前の定義。C は Opus のレビューの (1)、D と E は (2)、B と A は (3)。F は単精度の和、G は併合に入れる集合を測定のままにしたもの。併合に入れる集合（系統消滅、OMIT h k l、Friedel、MERG、反転でない TWIN の系統消滅）は、A が 1671 / 1673 で合うので、別の候補にしなかった。
- 以前の定義と A が 0.0001 より違う入力は 677。その 677 は全部 A が丸めの内に収まり、以前の定義は 0 だった。677 の内訳は、OMIT s は全部が既定の −2（過去の出力に、置き換えで R(sigma) が 0.0001 以上動く OMIT s の他の値の入力は無い。−3 が 8、−4 が 5、−5 が 2、0 が 2 の 17 入力は、置き換えの量が小さく、A と以前の定義の差が 0.00005 以下）、MERG 2 が 671・MERG 3 が 5・MERG 4 が 1、Friedel の併合ありが 605・なしが 72、TWIN が 1。測定の負の割合は 0.06〜0.44（670 入力が 0.1 以上）。
- 以前の定義の 203 入力（差が 0.001 を超え、全部 takanawa が大きい）は、弱いデータ（負の測定が 15〜44%）で、置き換えると ΣI が増えるので R(sigma) が小さくなる。合成の入力が多い（§0）。置き換えで ΣI がほとんど動かない強いデータは、以前の定義でも丸めの内だった（718）。
- 候補 B は 1569 で、A に届かない。shelxl は併合のあとで置き換える（精密化に使うデータと同じ順）。
- 候補 F（単精度）は A より悪い（1667）。A は倍精度のまま。

### 11.2 A で丸めの内に入らない 2 入力（どちらも差は 0.0001 以下）

- `silent-input-audit-3/x_omit_15`（shelxl 0.0691、A 0.0690341）: `OMIT 1.5 0 0` という非整数の OMIT h k l の入力で、shelxl の rejected は 2、takanawa は 1（§5.3 の `rejected` の外れた 1）。takanawa は 1 を `1 0 0` に切り、shelxl は 2 つ除く。2 つ（`1 0 0` と `2 0 0`）を除くと A は 0.0690697 で shelxl と同じ 0.0691 になる。R(sigma) の定義でなく、非整数の OMIT h k l の読み方の違い（L-6b の外。記録だけ）。
- `warnings/pytest-final2-temp/.../swat-centre11/control/shelxl`（shelxl 0.0635、A 0.06355017）: 丸めの境（0.06355）を 1.7e-7 超えるだけ。単精度の和でも 0.06355001 で、境を下回らない。shelxl の単精度の演算の順の違いと見て、記録だけにする。

### 11.3 shelxl で確かめた 2 回

過去の出力では OMIT s が −2 以外で置き換えが R(sigma) を動かす入力が無く、ΣI が負になる入力も無いので、合成の入力を 2 回だけ shelxl で回した（`search_rsigma.py make`、`shelxl`。入力は保存した COD 1573263 の入力の `.hkl` の強度を `I′ = 0.05·I − shift·σ + 2σ·N(0, 1)`（shift は無作為に選んだ類だけ）にして、L.S. 0 と MORE 1 にしたもの。弱いデータで、併合した類の内部の σ が外部の σ より大きい）。

| 入力 | OMIT | shelxl の R(sigma) | A | 以前の定義 | B | C | D | E | G |
|---|---|---|---|---|---|---|---|---|---|
| rs1（負の測定 49%、併合した 4816 類のうち −σ 未満 1571） | −4 | 0.8939 | 0.8939 | 0.9836 | 0.7045 | 0.5420 | 0.4983 | 0.6615 | 1.6645 |
| rs2（置き換えた ΣI が負） | 既定（−2） | **−1.5376** | −1.5376 | −0.3114 | −0.8472 | −0.9205 | 0.2706 | 4.1326 | −2.6197 |

- rs1: OMIT −4（−2σ で置き換え）と、併合のあとの置き換えを、一度に確かめた。A だけが 0.8939 に合う。
- rs2: ΣI（置き換えたあと）が負になる入力で、shelxl は R(sigma) を **負のまま**書く（0 でも `*` でもない）。R(int) は 0.0000（ΣI が 0 以下で 0 を書く D42 の規則）。
- shelxl が書く形: 負の R(sigma) は `R(sigma) =-1.5376`（`=` の後に空白が無い。F7.4）。takanawa は `= %6.4f` で `= -1.5376` と書いていたので、R(sigma) だけ `=%7.4f` に直した（0 以上 10 未満では同じ文字列。`.lst` の `R(int) = … R(sigma) =…` の行と標準出力の `Data:` の行）。R(int) の書式は、R(int) が 10 以上の shelxl の出力を見ていないので、直していない。R(sigma) が 100 以上のとき（`%7.4f` では 8 桁）と、置き換えた ΣI がちょうど 0 のとき（takanawa は R(sigma) を 0.0000 と書く）の shelxl は確かめていない。
- shelxl の実行は試験の外で **2 回**（上限 2）。

### 11.4 直したこと

- `src/takanawa/reflections.py`: `_r_sigma`（併合した反射の Σσ / ΣI。I は OMIT s で置き換えたあとの値）を足し、`prepare` の R(sigma) をこれにした。精密化に使う反射、併合の Fo² と σ、R(int)、`n_clipped` は変えていない（R(sigma) の表示だけ）。
- `src/takanawa/listing.py`: `data` と `friedel_merging` の R(sigma) を `=%7.4f` に（負の値のとき shelxl と同じ）。
- 保存した 40 入力（L-0 の 28 と L-6-0 の 12。takanawa が走る 34）: `.lst` の `R(int) = … R(sigma) = …` の行と標準出力の `Data:` の行が shelxl と同じなのは、直す前の 33 / 34 から **34 / 34**。直す前に違った 1 入力は `exyz_site`（0.0637 対 0.0638）。takanawa が走らない 6 入力は、過去の出力の比べ（上）に含まれる。
- 過去の出力 1675 の比べ（`survey_listing_reflections.py compare` と `table`）: R(sigma) は 1671 / 1675（外れた 4 は shelxl の入力エラーの出力 2 と、§11.2 の 2）。差の 4 区分は 1671 / 2 / 0 / 0、R(sigma) の行なしが 2。ほかの比べは L-6b のまま（R(int) 1672、`rejected` 1674、など）。

### 11.5 試験

- 単体 `tests/unit/test_listing_reflections.py` に 4 件: Σσ / ΣI が置き換えたあとの値（OMIT −2・−4・0 と、置き換えが精密化の Fo² に入ること）、置き換えは併合のあと（併合の前に置き換えた値と違うこと）、ΣI が負のとき負の値でゼロのとき None、R(sigma) の行の書式（負の値と、正の値のこれまでの形）。
- shelxl と比べる `tests/shelxl/test_listing_reflections_compare.py` に 2 件（rs1 と rs2 の形。COD 1573263 の `.hkl` を `listing_reflections_check.shifted_hkl` で弱く負にしたもの）。反射の節と `Data:` の行が shelxl と同じ。
- 既存の試験の期待値: R(sigma) の 1〜2 単位の許容を外した（shelxl に合わせる方向だけ）: `test_exti.py`（`test_extinction_listing_matches_shelxl`、`test_l_s_0_with_extinction_matches_shelxl`、`_agrees`）、`test_swat_compare.py`（同じ形）、`test_negative_part.py`。これらの許容は「P-1 の合成で 0.0926 対 0.0927、原因は未確認」としていたもの（`docs/findings/exti.md`、`swat.md`）で、この節が原因（置き換えを R(sigma) に入れていなかった）。

### 11.6 再現のコマンド

```sh
# 候補を過去の出力 1673 入力で比べる（shelxl は回さない。L-6b の CSV でも §8 の compare の新しい CSV でもよい。約 75 秒）
PYTHONPATH=src env/bin/python scripts/dev/search_rsigma.py search out/l6b/survey_result.csv --json out/l6s/search.json
# 過去の出力の比べを直したコードで回し直す（§8。R(sigma) の 4 区分が 1671 / 2 / 0 / 0）
PYTHONPATH=src env/bin/python scripts/dev/survey_listing_reflections.py compare out/l6b/survey_collection.json out/l6s/survey_result.json --csv out/l6s/survey_result.csv
PYTHONPATH=src env/bin/python scripts/dev/survey_listing_reflections.py table out/l6s/survey_result.json
# 保存した 40 入力を takanawa で回す（shelxl は回さない）
PYTHONPATH=src:scripts/dev env/bin/python scripts/dev/probe_listing_format.py l6s/after
# shelxl の 2 回（鍵、-t1、2g を通る）
PYTHONPATH=src env/bin/python scripts/dev/search_rsigma.py make rs1 0.05 1.5 -4 0.4 2
PYTHONPATH=src env/bin/python scripts/dev/search_rsigma.py make rs2 0.05 3 none 0.9 2
PYTHONPATH=src env/bin/python scripts/dev/search_rsigma.py predict rs1      # 候補ごとの値
PYTHONPATH=src env/bin/python scripts/dev/search_rsigma.py shelxl rs1
PYTHONPATH=src env/bin/python scripts/dev/search_rsigma.py shelxl rs2
# 試験
PYTHONPATH=src:tests/shelxl SHELXL_MEM=2g env/bin/python -m pytest -q tests/unit/test_listing_reflections.py tests/shelxl/test_listing_reflections_compare.py
```

### 11.7 試験の結果（コミット 7021f8ff の製品のコードと試験で。それ以降は `_r_sigma` の docstring と文書だけ）

- 単体（`tests/unit`）: 3005 passed（L-6b の 3001 に 4 件足した）。
- 全体（`SHELXL_MEM=2g pytest -q`、1 時間 8 分）: 4855 passed、18 skipped、603 deselected、2 xfailed、0 failed（L-6b の 4849 に 6 件: 単体 4、shelxl と比べる 2）。
- slow（`-m slow`、26 分。全体と並べて回した）: 587 passed、4875 deselected、16 xfailed、0 failed（L-6b と同じ数）。
- 許容を外した既存の試験（`test_exti.py`、`test_swat_compare.py`、`test_negative_part.py`）は、先に許容なしで回して（73 passed、落ちたのは centre11 の 1 件だけ）、centre11 にだけ 1 単位を残した（§11.2 の丸めの境）。

### 11.8 spec の直しが要りそうな点

- §7（反射データの処理）の R(int) の段落の後に足す: 「R(sigma) は、併合した反射の σ の合計を、6（OMIT s）の後の Fo² の合計で割る。ΣFo² が負のときは負の値を、0 のときは 0 を書く。負の値は `R(sigma) =-1.5376`（`=` の後に空白なし）の形（L-6s）。」
- §9.2 の `R(int) = … R(sigma) = …` の行（526 行）と `Data:` の行に、「R(sigma) が負のとき `=` の後に空白を置かない（F7.4）」。R(int) の 10 以上の書式と R(sigma) の 100 以上、ΣFo² がちょうど 0 のときの書き方は未確認と書く。
- 持ち主に聞くこと（あれば）: `OMIT 1.5 0 0` のような非整数の OMIT h k l を shelxl は 2 つ除き、takanawa は 1 つだけ除く（`rejected` の外れた 1。L-6b の外、R(sigma) の定義とは別）。直すか、記録だけにするか。おすすめは記録だけ（実際の入力に非整数の OMIT h k l は無い）。
