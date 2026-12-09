# .lst の値を持つ書式だけの節と、空行・行末の空白・MORE 0 の節（step L-6a、2026-11-16）

[listing-sections-2.md](listing-sections-2.md)（L-6-0）の §2.1 の表のうち、値を takanawa が持つ節と、空行・行末の空白・MORE 0 の節を shelxl に揃えた。実装は `src/takanawa/listing.py`（行の書式）、`listing_values.py`（モデルから出る値）、`job.py`（順番、空行、送り先）、`refine.py`（時間の実測）、`fcf.py`（セルの中身の数え方）。比べの道具は `scripts/dev/probe_listing_format.py`（保存した入力を takanawa で回す）、`probe_listing_matrix2.py` の `blanks`・`gaps`・`trail`・`summary`、`src/takanawa/dev/listing_format_check.py`（試験が使う）。

## 基準

- main のコミット: 4bcdbff7（spec v1.97、D-116、decisions D111）。takanawa 0.0.1。shelxl: SHELXL 2025/1（`-t1`、`SHELXL_MEM=2g`）。
- 保存した 40 入力（L-0 の 28 と L-6-0 の 12）の shelxl の出力は回し直していない。takanawa は 40 入力とも最後まで走る入力で比べた（両方が最後まで走るのは 33 入力。残り 7 は takanawa が拒否するか、shelxl が入力エラーになるもの。L-6-0 §3）。
- 値の一致は「行の形」と「出る条件」と、値が決まっている行（10a、12、13、20、29、2）の一致。32 の値（`Recommended weighting scheme`）は .res の WGHT と同じ値で、shelxl とは 3 桁目で違うことがある（WGHT の提案の既存の精度。33 入力のうち 9 で一致、24 で a か b が 3〜4 桁目から違う（`exti` の入力は a が 0.0513 に対し 0.0440））。

## 1. 節ごとに書いた形と出る条件

| # | 節 | 形 | 出る条件 |
|---|---|---|---|
| 1 | 起動の枠 | 前に空行 1、枠 5 行（68 文字）。takanawa の名前（`takanawa -  SHELXL-compatible refinement`）、`built on cctbx/smtbx` と `Version <版>`（版は右端）、ファイル名（25 文字で切る）と `started at HH:MM:SS on DD-Mon-YYYY`。標準出力にも | 常に |
| 2 | `Command line parameters` | ` Command line parameters: <名前> -a<n> -b<n> -c<n> -g<n> -m<n> -t<n>`。説明の段落は写さない。標準出力にも | 常に |
| 10a | `Unique reflections, of which N suppressed` | `%9d  Unique reflections, of which %7d  suppressed`。suppressed は 0 | 常に |
| 6 | `Operators for generating equivalent atoms` | 結合表・BOND が使う操作に加え、restraint が名指す `_$n` の操作（`DFIX C1 C2_$1`）。番号は EQIV の番号のまま | 使う操作があるとき（MORE 0 でも） |
| 12 | `Default effective X-H and X-D distances` | 見出し（`T = %6.1fC `）、`AFIX m =` の行、`d(X-H) =` の行。距離は takanawa の H の置き方の部品（`shelx/constraints.py`、smtbx の `ideal_bond_length`）の室温の距離に、−20 °C 未満で +0.01、−70 °C 未満で +0.02 | AFIX か HFIX で H を作るとき。MORE 0 では出ない |
| 13 | `Unit-cell contents from UNIT instruction and atom list resp.` | SFAC の各項（大文字の元素ラベル）の UNIT の数と、原子表の数（`fcf.atom_contents`）。不一致のときは前に ` ** Cell contents from UNIT instruction and atom list do not agree **`（.lst のみ） | MORE 2 以上、または UNIT と原子表が合わないとき |
| 20 | `Weight = 1 / [ sigma^2(Fo^2) + ( a * P )^2 + b * P ]   where  P = …` | 各サイクルの GooF の後と最終の GooF の後。a は `%6.4f`、b は `%6.2f`。WGHT なしは a = 0.1000、b = 0.00、a だけの WGHT は b = 0.00（shelxl で確かめた） | 常に（.lst のみ） |
| 29 | `Occupancy sum of asymmetric unit` | `%8.2f for non-hydrogen and %8.2f for H and D atoms`。最終の FVAR の値で、特殊位置は占有率に割合を掛けた数（`atom_contents / Z`）。D は H と一緒 | 常に（MORE 0 でも） |
| 32 | `Recommended weighting scheme:  WGHT a b` | `WGHT%10.4f%10.4f`。値は .res の WGHT と同じ（提案の a, b） | 常に（MORE 0 でも） |
| 30a | `Principal mean square atomic displacements U` | 見出しだけ shelxl の文言に（行は L-4 で済）。名前の行、3 つの値の行は今までどおり | U の行列を持つ原子があり、MORE 0 でないとき（全部等方性の入力と MORE 0 では見出しも書かない） |
| 33 | `Most Disagreeable Reflections (* if suppressed or used for Rfree).` | 見出しの直後に列の見出し（shelxl の説明の段落、2 行と空行 1 行は写さない）、空行 1、行。MORE 0 では出ない | MORE 0 以外 |
| 34l | `Time profile in seconds` | 見出し、`-----------------------`、空行、30 行（`%10.2f: <行名>`、行名と順は shelxl どおり） | 常に（MORE 0 でも） |
| 34n | 終了の枠 | 3 行（78 文字）。名前は 13 文字で切る。`Please cite` の段落は写さない。標準出力にも | 常に（.ins を開けないときと .hkl が無いときを除く） |
| 5 | `Covalent radii and connectivity table` | 今までどおり | MORE 0 では書かない（BOND の番号付けと凡例のために計算はする） |

`Time profile` の実測の行は、`Read and process instructions`（.ins の読みとモデルの組み立て）、`Read intensity data, sort/merge etc.`（.hkl の読みと併合）、`Structure factors and derivatives`（各サイクルの `_setup`、`refine.py:834`。最小二乗の対象と拘束を作り直すだけで、`build_up` は呼ばない。小さい入力では 0.00）、`Solve l.s. equations`（各サイクルの、微分つきの `build_up`（構造因子と微分から正規方程式を組み立てる）と解、`refine.py:858`。占有率のヤコビアンは入らない）、`Fourier summations`（差フーリエ）、`Fit rigid groups`（AFIX の剛体の当てはめ）。ほかの 24 行は 0（D-89）。`Structure factors and derivatives` の行の名前は、中身（組み立てと解）と合わない。測り方は変えない。

## 2. shelxl で確かめたこと（この作業の 5 回）

- 1 回目（`-b4000 -a1000 -m0`、49 文字の名前）: ` ** Bad command line **`（終了コード 1）。名前の長さか `-m0` のどちらが原因かは分けていない（takanawa は `-m0` を受けつける）。
- 2 回目（`-b4000 -a1000`、34 文字の名前、-t なし）: `Command line parameters: <名前> -a50000 -b4000 -c624 -g0 -m0 -t8`。**フラグの順は a b c g m t で決まり、指定の順によらない。`-a1000` は `-a50000` に直る（50000 より小さい値は 50000）。`-b4000` はそのまま。`-t` を付けないと、処理装置の数（VM で 8）が出る。**起動の枠のファイル名は 25 文字で切り、2 文字空けて `started at`。終了の枠の名前は 13 文字で切る。
- 3 回目（`-a60000 -b2000 -c1000 -t3`、TEMP −50、WGHT 0.05）: `-a60000 -b2000 -c1000 -g0 -m0 -t3`（指定のまま）。X-H の表は `T =  -50.0C` で 0.99 0.98 0.97 0.94 0.87 0.90 1.11 0.83 0.94 0.87 0.94（−20 °C 未満の +0.01）。WGHT が a だけのとき `Weight` の b は 0.00。
- 4 回目: SFAC に T を入れた入力。` ** UNKNOWN ELEMENT **` で止まった（shelxl は T を受けつけない。D は受けつける）。
- 5 回目（P2(1)/c、MORE 2、反転中心の原子の占有率の既定と明示、D、半分の H、FVAR のある水）: セルの中身は C 12.00 | 16.00、H 12.00 | 14.00、N 4.00 | 4.00、O 8.00 | 8.00、CO 4.00 | 4.00、D 4.00 | 4.00（反転中心で既定の占有率は多重度の分 2、明示の 0.5 は 2、半分の H は 2、D は 4）。占有率の和は 8.00 と 4.50（D は H と一緒）。

shelxl を試験の外で回したのは **5 回**（上限 8）。試験（`tests/shelxl/test_listing_format_compare.py` の 8 本）は shelxl を自分で回す。

保存した入力以外で、過去の作業の shelxl の出力（作業用の `out/` の下の `t.lst`）に当てた確かめ（shelxl は回していない）:

- `Occupancy sum`: .ins と同じ場所の shelxl の .lst と .res の組のうち、重ならない先頭 3000 入力（build できたのは 2864）で、`atom_contents / Z`（FVAR は shelxl の .res の最終の値）を、レビューの後に現在のコードで数え直した（2026-11-17）。2807 入力が 2 桁まで一致し、57 入力が合わない（前に書いた 2806 と 58 とは 1 入力違う。原因は調べていない）。名指しの対象で分けると（入力の数。重なりあり）: 特殊位置から 0.07〜0.13 Å 離れた原子を含む入力は 61。そのうち 54 が合わず、その 54 のうち 45 は、この原子をすべて一般位置として数えると shelxl と合う（残りは §12 の例）。PART が負の原子で、2 回軸の正確な位置以外の特殊位置にあるものを含む入力は 30（すべて合う）。反転中心でない特殊位置の既定の占有率の原子を含む入力は 43（すべて合う）。どの名指しにも当たらない不一致は 3。前の内訳（一般位置 2200 入力、FVAR の 357、明示の 179）は、この数え直しでは分けていない。→ §4 の名指しと、`atom_contents` の PART が負の規則。
- `Weight =`: 全部 105 文字の同じ形（b ≥ 10 の `31.70` を含む）。
- `Default effective X-H`: T = −180 から 27 までの 19 の温度で、距離は −73.2 以下の 1 組と 0 以上の 1 組のどちらか（−50 は上の 3 回目）。

## 3. 空行と行末の空白

### 3.1 空行の置き方

shelxl の空行は、見出しの前の数（`blanks` の before）が節で決まっている。`Listing`（`job.py`）は空行を書く場所で書かず、次の行が来るまで数えておき、見出しの前で `gap(n)` で数を決める（それまでに溜まった空行は捨てる）。takanawa だけの警告（`stars`）は溜まった空行より先に書くので、見出しと空行の間に入らない。標準出力の空行は shelxl が書く所（先頭、枠の前後、`Running` の後）だけ。

見出しの前の空行（shelxl の数。保存した入力でどれも同じ）: 起動の枠 0、`Command line` 1、`Running` 1、入力の写し 1、`Covalent radii` 3、`Operators` 2、`Unique reflections` 1、`R(int)` 1、メモリ 1、`Default effective X-H` 2、`Unit-cell contents` 2、`Least-squares cycle` 2、`wR2 … before cycle` 1、`Disagreeable restraints` 2、`Summary of restraints applied` 2、`GooF` 1（Summary の後は 2）、`Weight` 1、`N value` 2、`Mean shift` 1、`Max. shift` 1、`Final Structure Factor` 3（L.S. 0 と MORE 0 は 2）、`Total number of l.s. parameters` 1、`wR2 =` 1、`R1 =` 0、Flack 1、rms の行 1（DANG だけの入力では 0）、`Occupancy sum` 1、主値 3、`atoms may be split` 1、`Recommended weighting scheme` 2、`Most Disagreeable` 2、BOND 3、`FMAP and GRID` 2、`R1 … merging` 1、`Electron density` 2、`Highest peak` 1、`Time profile` 2、終了の枠 0。サイクルの最後の行（`Max. shift`）の後は 1 行溜めておき、次のサイクルの見出しや最後の枠の前の数がそれを置き換える。

MORE 0 では `Least-squares cycle` を書かず、`wR2` の前が 1（`blanks`）、`Disagreeable restraints` の表の行の後は Summary が無いので 1。

### 3.2 行末の空白

shelxl は次の行を空白で埋める。takanawa も同じ幅にした。

| 行 | 幅（.lst） | 幅（標準出力） |
|---|---|---|
| `Mean shift/esd` | 65 | 78 |
| `Max. shift` | 67 | 78 |
| `Final Structure Factor Calculation for <TITL>` | 116 | — |
| `Default effective X-H and X-D distances` | 57（見出しの末尾の空白 1） | — |

名前が欄より長いときは切らない（22a、22b）。

## 4. 決まらなかった形と名指しの警告（D-116 の 4）

次の形は shelxl の出力から決められなかったので、確かめた形だけ書き、`**` の警告で名指す（.lst と標準出力）。

- 29 と 13（占有率の数え方）:
  - 特殊位置から離れているが takanawa の許容（0.2 Å）には入る原子で、占有率が既定のもの: takanawa はモデルを特殊位置に動かして割合で数えるが、shelxl は一般位置として数えた（§2 の窓で、この原子を含む 54 入力が合わず、その 45 入力はこの原子を一般位置として数えると合う。近い原子は、一部だけ一般位置として数えられることもある（§12））。警告: `Warning: cell contents and occupancy sum: an atom near a special position, not on it, is counted as on it (SHELXL counted such atoms as general positions): C8`。
  - 占有率が既定で、反転中心でない特殊位置（2 回軸、鏡面など）の原子: 反転中心（5 回目の shelxl）と、占有率を明示した特殊位置（過去の出力 179 入力）は確かめた。既定の占有率の 2 回軸・鏡面は、shelxl の実行では未確認。過去の出力の窓では、この原子を含む 43 入力がすべて割合の数えで合った（§2。shelxl は回していない）。名指しは残す。警告: `… the default occupancy of an atom on a special position that is no inversion centre is counted as the share of the cell (not verified): …`。
  - PART −1 の原子の占有率が既定の特殊位置（2 回軸の正確な位置）: shelxl は一般位置として数える（過去の 3 入力。`fcf.atom_contents` を、PART が負の原子は割合でなく sof × Z で数えるように直した。`build` が特殊位置の既定の占有率を割合に書き換える前の値は `Atom.sof_read` に残す。UNIT の不一致の判定にも効く）。
  - PART が負の原子で占有率が既定の特殊位置のうち、2 回軸の正確な位置以外（反転中心、鏡面、2 回軸の近くの位置）: shelxl では確かめていない。過去の出力の窓では、この原子を含む 30 入力がすべて sof × Z の数えで合った（§2。shelxl は回していない）。shelxl で確かめたのは 2 回軸の上の 3 入力だけなので、名指す。警告: `Warning: cell contents and occupancy sum: an atom of a negative PART with the default occupancy on a special position other than a two-fold axis is counted as a general position (not verified): …`。
- 13（MORE の値）: MORE 2 以上か UNIT と原子表の不一致のとき書く。MORE 0・−1・−2 と、整数でない MORE で不一致があるとき書くが、shelxl の形は未確認なので `Warning: Unit-cell contents written for MORE …` と名指す。MORE の値は、使っている MORE（HKLF より前で最後のもの）を書く。HKLF の後の MORE は読まない。
- 12: TEMP がちょうど −20 か −70 のとき（距離が 0.01 変わる境目）は未確認。`Warning: X-H distances at TEMP …, where they change by 0.01 A, are not verified`。
- 10a の suppressed は 0。`OMIT s`（s > 0）を takanawa が拒否するので、suppressed が 0 でない shelxl の形（`omit_shel` の 1 件）は書かない。
- `Command line parameters` の `-g`・`-m`: takanawa は受けつけて無視する（自由 R の分割をしない）が、値は指定のまま表示する。shelxl は指定のままか未確認。
- `Command line parameters` の名前に経路が付く形（`takanawa dir/t`）: shelxl の形は未確認。takanawa は指定のまま書く（枠のファイル名は経路を除く）。
- 起動の枠と終了の枠の名前が 25・13 文字より長い形は shelxl に合わせて切った（2 回目の確かめ）。版の文字列が 17 文字を超えると `built on cctbx/smtbx` を短くする。
- 数の無い `MORE`（HKLF より前で最後の MORE に数が無い）: 既定の 1 ではなく 0 とみなす（値は変えない）。shelxl の形は未確認。MORE 0 として節を落とすので、`Warning: MORE without a number is taken as MORE 0 (not verified) (line N)` と名指す（`policy.py`）。
- MORE 0 で、restraint が名指す等価位置の凡例だけを書く形（結合の表は書かない）: 保存した入力に例が無く、shelxl で確かめていない。`Warning: the legend of the equivalent atoms written for MORE 0 (SHELXL's form is not verified)` と名指す。MORE 1 で restraint が名指す凡例（`symbond`）は shelxl と一致した。
- restraint が読めないとき（`restraint_operations` の例外）: 凡例が欠けうる。`Warning: the legend of the equivalent atoms may be incomplete (<型>: <内容>)` と名指す（restraint の誤りは restraint 自身が表示する）。

HFIX で H を作る入力（`test_hfix_makes_the_table_of_xh_distances`）、MORE 2 で UNIT が合う入力、PART の水（FVAR 2）、D は shelxl と行が全部一致した。

## 5. Copyright の行の扱い

shelxl の枠の 2 行目（プログラムの名前）と 3 行目（Copyright の文、著者名、年、`Version 2025/1`）は写さなかった。同じ位置に、takanawa の名前と説明（`takanawa -  SHELXL-compatible refinement`）と、`built on cctbx/smtbx` と `Version <takanawa の版>`（右端）を書いた。枠の形（68 文字、`+` の線、4 行目の `名前 started at …`）だけ shelxl に合わせた。試験（`test_start_frame_has_shelxls_shape_and_none_of_its_text`、`no text of SHELXL in the frames`）が、枠に `SHELXL -`、`Sheldrick`、`Copyright`、`MULTI-CPU` が入らないことを見る。`Please cite` の段落、`Command line parameters` の説明の段落、`Most Disagreeable` の説明の段落（2 行と空行 1 行）、X-H の表の説明の 4 行も写していない（spec §9.3）。

## 6. MORE 0 と全部等方性

- MORE 0: 結合表（5）、`Least-squares cycle`（15。前から書かない）、X-H の表（12）、主値（30a）、`Most Disagreeable Reflections`（33）を書かない。Weight（20）、occupancy（29）、`Recommended`（32）、`Time profile`（34l）は MORE 0 でも書く。`Final Structure Factor` の前の空行は 2。
- 全部等方性（`twin2` と、試験の等方性の入力）: 主値の見出しと表を書かない。`atoms may be split and NPD` の行は書く。
- spec §9.3 と §5 の MORE の行に「MORE 0 でも書く」と決めた節は無かった（書いてあるのは、入力の写しを MORE 0 の行で止めること、`Least-squares cycle` の行を書かないこと、途中のサイクルの Summary を書かないこと）。変えたものは無い。

## 7. 保存した入力での確かめ（前と後の数）

takanawa を今の main（前、`out/l6a/before/`）とこのブランチ（後、`out/l6a/after/`）で 40 入力とも回した（`probe_listing_format.py`。どれも終了コード 0）。両方が最後まで走る 33 入力で、shelxl と並べた。

### 7.1 節の有無（`summary`。shelxl の入力数 / takanawa の前 → 後）

| 節 | shelxl | takanawa |
|---|---|---|
| 2 Command line | 33 | 0 → 33 |
| 5 結合表 | 32 | 33 → 32 |
| 6 Operators | 3 | 2 → 3 |
| 10a Unique reflections | 33 | 0 → 33 |
| 12 X-H の表 | 28 | 0 → 28 |
| 13 Unit-cell contents | 7 | 0 → 7 |
| 20 Weight | 33 | 0 → 33 |
| 29 Occupancy sum | 33 | 0 → 33 |
| 30a 主値 | 31 | 33 → 31 |
| 32 Recommended | 33 | 0 → 33 |
| 33 Most Disagreeable | 32 | 33 → 32 |
| 34l Time profile | 33 | 0 → 33 |

起動・終了の枠は 33 入力とも形が揃った（`trail` の見出しの長さ）。takanawa が書かない節（L-6b〜L-6e の 7、8、9、11、14、21 の OSF 以外、23、24、31、34b〜34e、34i〜34k。書かないと決めた 27b、30c、34m。L-6 の外の FMAP 3 の 34g・34h）は変わらない。

### 7.2 空行（`blanks`、`gaps`）

- 見出しの前の空行の数が shelxl と同じだった入力の数（`blanks` の before。両方が書く入力のうち。前 → 後）: `Running` 0 → 33/33、`R(int)` 4 → 33、`Least-squares cycle` 0 → 22/22、`wR2 … before cycle` 32 → 33、`Disagreeable restraints` 0 → 7/7、`Summary` 7 → 8/8、`GooF` 4 → 33、`N value` 0 → 2/2、`Mean shift` 2 → 23/23、`Max. shift` 0 → 23/23、`Final Structure Factor` 4 → 33、DANG の rms 5 → 6/6、主値 0 → 31/31、`Most Disagreeable` 0 → 32/32、終了の枠 0 → 33（前は shelxl に枠の上の行が無く takanawa は前に空行 1）。ほかの節（`R1 =`、Flack、`Covalent radii`、BOND、FMAP など）は前も後も全部同じ。今回書いた節は後に全部同じ: `Command line` 33、`Unique reflections` 33、`X-H` 28/28、`Unit-cell contents` 7/7、`Weight` 33、`Occupancy sum` 33、`Time profile` 33、`Operators` 3/3、`Recommended weighting scheme` 31/33（残り 2 入力は shelxl が `Extinction (EXTI) or solvent water … may be required` の助言（30c）を `Recommended` の前の 1 行の空行で書く入力。takanawa は助言を書かず名指すので、前の空行が 2 のまま）。
- 見出しの後の空行の数（`blanks` の after）は、shelxl の次の節が takanawa に無い、または takanawa の警告が見出しの直後に付くと違う。`Weight` の後 11/33（shelxl は `N value` の OSF の行が続くと 2。L-6c）、`Max. shift` の後 13/23（shelxl の次が `23` か `14`・`24`。L-6c・L-6e）、`atoms may be split` の後 0/33（shelxl の次が `31`。takanawa は助言などの名指しの警告が直後に付く）、メモリの後 32/33（MORE 0 で shelxl の次が `11`。L-6b）、`wR2` の後 32/33（MORE 0 で takanawa が表の前の警告を付ける。D-93）、`Occupancy sum` の後 32/33（`split` の入力で、takanawa の `may be split into` の名指しが直後に付く）、`R1 … merging` の後 33/33。L-6b〜L-6e が節を足すとこれらの数は shelxl の次の節の前の空行で決まるので揃う。
- `gaps`（見出しに限らず、両方に並んで出る隣り合う行の組の間の空行の数）: 前 4495 組のうち 86 組が違い（.lst）、後 6027 組のうち 0 組。標準出力は前 335 組のうち 42 組、後 467 組のうち 0 組。
- 節の中の空行（restraint の表の途中、`Principal` の表、BOND の表）は、`gaps` の組に含まれる。

### 7.3 行末の空白（`trail`）

- .lst: 見出しに限らず、行の形が同じ行 5290 行のうち長さが違う行は前 62 行（`Mean shift` 18、`Max. shift` 11、`Final Structure Factor` 33）、後 6909 行のうち 0 行。見出しの長さは新しい節も全部 shelxl と同じ。
- 標準出力: 前 514 行のうち 11 行（`Max. shift`）、後 712 行のうち 0 行。

### 7.4 レビューの後の直し（`ca03a1de` の後）

40 入力を回し直した（`out/l6a/final`）。起動の時刻、メモリの実測、経過時間を除いて比べると、違うのは MORE を含む 7 入力（`ccdc`、`disorder_more3`、`ls0_more3`、`more0`〜`more3`）の .lst と標準出力の、MORE の警告の文の 1 行だけ（MORE 0 で落とす節を文に足した）。ほかの 33 入力の `blanks`・`gaps`（6027 組、違い 0）・`trail`・`summary` は、前（`out/l6a/after`）と一字も違わない。

## 8. 試験

- 単体: `tests/unit/test_listing_format.py`（53 件。レビューの後に 7 件足した: 負の PART の名指し、節の失敗のあとも不一致の行が残ること（2 通り）、数の無い MORE、HKLF の後の MORE を読まないこと、restraint の読めないときの警告、MORE 0 の凡例の警告）。枠、コマンドラインの行、新しい行の書式（shelxl の出力の行そのもの）、X-H の距離の温度の段、`Listing` の空行の規則（`gap`、警告の位置）、`listing_values`（MORE の値、H を作るか、セルの中身と占有率の和、特殊位置の名指し、restraint の等価位置）、PART −1 の数え方、走らせて見出しの前後の空行、MORE 0、MORE 2 の `Unit-cell contents`、`Time profile` の 30 行。
- shelxl と比べる: `tests/shelxl/test_listing_format_compare.py`（8 件。shelxl が無いときは skip）。`dev/listing_format_check.py` が、枠、コマンドラインの行（.lst と標準出力）、10a・12・13・20・29 の行、32 と時間の行の形、節の有無、隣り合う行の空行、行の長さを両方で比べる。入力は、probe（既定、MORE 2 と TEMP −50 と WGHT 0.05、MORE 0、HFIX、全部等方性、反転中心と D と占有率 0.5 と FVAR）、COD 1573263 に `DFIX C1 C2_$1`（restraint だけが使う等価位置）、フラグと長い名前。CCDC のデータは使わない。
- Windows の CI（shelxl と CCDC のデータなし）: 比べの試験は shelxl が無いと skip する。単体の試験は `read_text().splitlines()` で改行を読み、`\r\n` と `\n` の両方で通る。ファイルの書き出しは text モードで（`Listing`）、改行はどちらの OS でも同じ数。

### 8.1 期待値を直した既存の試験

**4 件（形を直した。許容は緩めていない）。** (1) `test_a_failure_of_a_model_section_does_not_stop_the_run`: 節の失敗の行に節の名前を付けた（` ** Default effective X-H distances: KeyError: … **`）。(2) `test_more0_run_writes_no_connectivity_principal_values_or_worst_table`: 見出しが書かれないことを、行の先頭で見る形にした（MORE 0 の警告の文に見出しの語が入ったため）。(3) `test_the_time_profile_measures_what_takanawa_measures`: 常に真だった assert（`… > 0 or … >= 0`）を、2 つの時間の和が 0 より大きいことに直した（この入力では 0.04 s）。(4) `tests/shelxl/test_listing_format_compare.py` の `test_probe_more0_leaves_sections_out`: (2) と同じ。全体の最初の回でこれだけが落ち、直して 8 件とも通った（`940f6450`）。そのほかの既存の試験は、期待値を変えずに通った。空行・行末の空白・節の有無は、既存の試験が行の形だけ（空行と行末の空白を除いた形、見出しの行の有無、表の中の行）を見ていたため。`tests/unit/test_listing.py` の `shift_mean_max` と `shift_max` の期待値は、行末の空白を落として比べる形（shelxl の行末の空白は写さないと書いてあった）のまま通る。`tests/shelxl/npd_scenarios.py` の主値の見出し（`principal_header()`）は、shelxl の文言に変えた見出しで同じ比べが通る。許容を緩めた試験は無い。

### 8.2 試験の結果（このブランチ、レビューの直しの後）

- 単体（`tests/unit`）: 2947 passed（`ca03a1de` の後。前の作業では 2940、そこに 7 件足した）。
- slow（`-m slow`、26 分）: 587 passed、4803 deselected、16 xfailed、0 failed（`ca03a1de` の後）。
- 全体（`pytest -q`、1 時間 7 分）の最初の回（`25e2dc16` の時点。製品のコードは `ca03a1de` と同じ）: 4782 passed、18 skipped、603 deselected、2 xfailed、**1 failed**。落ちたのは `tests/shelxl/test_listing_format_compare.py::test_probe_more0_leaves_sections_out` だけで、MORE 0 の警告の文に見出しの語（`Most Disagreeable`）が入ったため。見出しの確かめを行の先頭で見る形に直した（`940f6450`）。そのファイルを回し直すと 8 passed。
- 全体の回し直し（`940f6450` の後、同じ条件、1 時間 1 分、終了コード 0）: 4783 passed、18 skipped、603 deselected、2 xfailed、0 failed。

## 9. shelxl の実行回数

試験の外で 5 回（§2）。

## 10. 再現のコマンド

```sh
# 保存した 40 入力を takanawa で回す（shelxl は回さない）。before は main の src で
L6_SRC=~/claude/takanawa/src PYTHONPATH=src:scripts/dev env/bin/python scripts/dev/probe_listing_format.py l6a/before
PYTHONPATH=src:scripts/dev env/bin/python scripts/dev/probe_listing_format.py l6a/after
# shelxl（保存した出力）と並べる。L6_OUT は takanawa の出力の置き場
for mode in summary blanks gaps trail; do
  L6_OUT=out/l6a/after PYTHONPATH=src:scripts/dev env/bin/python scripts/dev/probe_listing_matrix2.py $mode
done
L6_OUT=out/l6a/after PYTHONPATH=src:scripts/dev env/bin/python scripts/dev/probe_listing_matrix2.py gaps stdout
L6_OUT=out/l6a/after PYTHONPATH=src:scripts/dev env/bin/python scripts/dev/probe_listing_matrix2.py trail stdout
# 試験（shelxl があるとき）
PYTHONPATH=src SHELXL_MEM=2g env/bin/python -m pytest -q tests/unit/test_listing_format.py tests/shelxl/test_listing_format_compare.py
# CIF 1 本を shelxl と比べる
PYTHONPATH=src env/bin/python -m takanawa.dev.listing_format_check tests/data/cod/1573263.cif
```

## 11. spec の直しが要りそうな点

- §9.3: 「起動の枠は形だけ shelxl に合わせ」の後に、枠の内容（takanawa の名前と版、`built on cctbx/smtbx`、ファイル名は 25 文字・終了の枠は 13 文字で切る）、`Command line parameters` の形（フラグの順と -a の下限と -t の既定）、`Occupancy sum` と `Unit-cell contents` の数え方（PART −1 の特殊位置を含む）、`Most Disagreeable` の見出しの直後が列の見出し、を足すとよい。
- §9.3: `Time profile` の実測の 6 行と、各行が測っているもの（§1 の段落）。
- §9.3: `Occupancy sum` と `Unit-cell contents` の数え方に、PART が負の原子の数え方（sof × Z）を書く。これは UNIT の不一致の警告にも効く（`unit.md` と合わせて）。
- §9.2: 標準出力の先頭の空行、枠、`Command line parameters` の行（shelxl の標準出力と同じ）。
- 「MORE 0 でも書く」と決めた節は無かったので、spec の MORE の行は変えなくてよい。

## 12. 確かめていないこと

- PART −1 の原子が 2 回軸の上にある 3 入力で、shelxl が模型（.res の sof、R1）でも一般位置として扱っているかは確かめていない（L-6a の範囲の外。3 入力の .res と R1 を当てれば分かる）。
- MORE 3 の `disorder_more3` で、shelxl の Most Disagreeable は 99 行、takanawa は 50 行（後の L-6 のステップで扱う）。
- §4 の名指しの形（反転中心でない特殊位置の既定の占有率、PART が負の原子の特殊位置、数の無い MORE、MORE 0 の凡例、restraint の読めない警告、TEMP が −20・−70 の境目、`-g`・`-m`、経路の付く名前）は、shelxl の出力で確かめていない。
- 過去の出力の全体（一意な 4611 入力に build できたもの）で、占有率の和が合わないのは 70 入力。そのうち PART が負の原子を含むのは 3 入力（`out/warnings/pytest-final2-temp` の試験の出力。近い原子 C3・C5 を含む）。shelxl の重い原子の和は takanawa より 0.5 大きい。C3 か C5 の一方だけを一般位置として数えると (6.5, 2.00) になり、shelxl と合う（両方を数えると 7.0 で合わない）。軽い原子の和（PART −1 の H2A、H2B を sof × Z で数えたもの）は 2.00 で合う。shelxl が近い原子の一方だけを一般位置に扱う理由は確かめていない。

## 13. レビューの後の直し（`ca03a1de`、文書の直し）

レビュー（`harness/handoff/2026-11-15/reviewL6a.out`）の指摘ごとに、何を直したか。

- 中（`job.py` の `_print_model`）: 不一致の警告（` ** Cell contents from UNIT … **`）は、節の失敗に関係なく今の位置（X-H の表の後、Unit-cell contents の前）に書く。節（名指し、12、13）ごとに `try` を分け、失敗は ` ** <節の名前>: <型>: <内容> ** ` と書く。Unit-cell の MORE は使っている値を書く（前は最後の MORE の語を使い、数の無い MORE で IndexError、HKLF の後の MORE では違う行の語を出していた）。試験: 節の失敗のあとも不一致の行が残ること（X-H と名指しの 2 通り）、数の無い MORE、HKLF の後の MORE を読まないこと。
- 低（`fcf.py:264`、PART −1）: 2 回軸以外の特殊位置にある PART が負の原子で、占有率が既定のものを名指す（`special_position_counts` の第 3 の一覧）。2 回軸の正確な位置の PART −1 は今までどおり名指さない。試験 1 本。
- 低（`listing_values.py:25`、`job.py:618`、数の無い MORE）: 値（0 とみなすこと）は変えない。HKLF より前で最後の MORE に数が無いとき、`policy.py` が名指す（`Warning: MORE without a number is taken as MORE 0 (not verified)`）。試験は上の 1 の「数の無い MORE」の試験に含む。
- 低（`job.py:306`、MORE 0 の凡例）: MORE 0 で restraint の凡例を書いたとき名指す。§4 に未確認と書いた。試験 1 本。
- 低（`listing_values.py:87`）: restraint が読めないとき、凡例が欠けうることを `**` の 1 行で知らせる。試験 1 本。
- 低（`tests/unit/test_listing_format.py:362`）: 常に真の assert を、2 つの時間の和が 0 より大きいことに直した（この入力では 0.04 s）。
- 低（§1 の 33 と §5、Time profile）: Most Disagreeable の説明は「2 行と空行 1 行」に直した（§5 も同じ）。Time profile の段落に、各行が測っているものを書いた。レビューの「`_setup` は objective だけの build_up まで」は確かめられなかった（`refine.py` の 638〜719 行と smtbx の最小二乗の初期化を見た。`_setup` は `build_up` を呼ばない）。
- 低（§2 と §4 の 42・3）: 先頭 3000 入力（build 2864）を現在のコードで数え直した。§2 は 2807 一致・57 不一致、近い原子を含む入力 61（うち不一致 54、その 45 は一般位置として数えると合う）。§4 の「3 入力」は、この数え直しの数（54、45）に揃えた。
- 低（`policy.py:122`）: MORE 0 で落とす節（結合表、X-H の表、主値、Most Disagreeable）を、警告の文に足した。`MORE 0 also ends the echo` の語句は残したので、`tests/unit/test_restraint_table.py` は変えていない。
- 低（`docs/findings/unit.md` の 19・45・68 行）: 「既定の sof 11.0 の特殊位置は多重度」に、PART が負の原子の例外（sof × Z）を 1 文ずつ足した。
- 試験: 単体の `test_more0_run_writes_no_connectivity_principal_values_or_worst_table` と、比べの `test_probe_more0_leaves_sections_out` は、見出しが書かれないことを行の先頭で見る形に直した（MORE 0 の警告の文に見出しの語が入るため。期待値は変えていない）。比べの試験は全体の最初の回で落ちて、直して通した（`940f6450`）。
- 記録だけ: §12 に (a) PART −1 の模型の扱い、(b) disorder_more3 の Most Disagreeable（99 行と 50 行）を書いた。
- 持ち主の判断（レビューの 10）: 起動の枠の「SHELXL-compatible」は変えていない（レビューの意見は「そのままでよい」）。
- 範囲の外（L-6b〜L-6e）には手を付けていない。`docs/spec.md`・`plan.md`・`decisions.md`、`harness/`、`CLAUDE.local.md` は触っていない。
