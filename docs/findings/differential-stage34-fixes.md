# 段階 3・4 の差分試験で見つかった 3 つの直し（step 29 の残り 6）

段階 3・4 の差分試験（`differential-stage34.md`）で見つかった差のうち、持ち主が直すと決めた 3 つ（2026-11-16）。

- **A**: 一般の双晶で BASF が精密化の途中で負になったとき、.res の `REM R1` が nan になる（seed 74 の最初の版）。Fc² が負の反射の |Fc| の出し方を shelxl に合わせる。
- **B**: 鏡面の近くの負の PART の原子を含む DFIX を、shelxl と比べて受け付ける。対称心の近くの DFIX が今どうなっているかも確かめ、止めているなら同じく比べる。
- **C**: EXYZ で座標を共有する相手（距離 0 の混合席）を結合表から外す（ISOR の末端の判定で σ が shelxl の半分になる）。外すのが EXYZ の相手だけか、距離 0 の組全部かを shelxl で確かめる。

道具は `scripts/dev/differential_stage34_fixes.py`（生成器 `differential_stage34.py` の上に作った。差分試験の 96 の seed には足していない）。作業用の出力は `out/fix29k/`（git の外）。

## 事前登録（shelxl を回す前にコミットした）

### 1. shelxl で確かめること

shelxl は `takanawa.dev.shelxl` の鍵を通し、`-t1`、`SHELXL_MEM=2g`。比べ方は spec §2（`probe_dfix_final.run_case`、差分試験と同じ）。

**A（R1 の nan）**: shelxl を回す前に、保存した shelxl の .lst（`out/diff29/runs-defect/074-100/t.lst` の `R1 = 0.0331 for 791 Fo > 4sig(Fo) and 0.0446 for all 909 data`）と、takanawa だけで出した候補の R1 を比べる。

| 候補 | |Fc| | 見る値 |
|---|---|---|
| (1) | sqrt(max(Fc², 0)) | R1(Fo>4σ) と R1(all) の 4 桁（0.0331、0.0446）に合うか |
| (2) | sign(Fc²)·sqrt(\|Fc²\|) | 同上 |
| (3) | sqrt(\|Fc²\|) | 同上 |

手がかりで 1 つに決まれば、shelxl は回さない。決まらなければ、Fc² が負の反射の多い入力で shelxl を回して R1 を見る（回数は下の予算）。そのほか |Fc| を Fc² から作る所（R1、Most Disagreeable の Fc/Fc(max) の列、.fcf、差フーリエの係数）を洗い、shelxl と比べられる所だけ直す。

**B（鏡面と対称心の近くの DFIX）**: 負の PART の等方性の原子 C2（対称要素から 0.06〜0.075 Å、像との距離 0.12〜0.15 Å）と、`DFIX d .02 C2 C3`（C3 は一般位置、像を名指さない）。near の判定は build.py が 0.4 Å（像との距離）、異方性は 0.5 Å 未満をエラーにするので、近くの原子は等方性で、相手の C3 などが異方性か等方性かを分ける。

| 入力 | 空間群と近くの要素 | 相手 | L.S. | 予想 | 見る値 |
|---|---|---|---|---|---|
| b1 | Pm、鏡面 y = 0（seed 49 に `DFIX 1.5 .02 C2 C3`） | 異方性 | 0、100 | I-9 の差（x・z と su、共通の並進）だけ | §2 の全項目、restraint 数 |
| b2 | P2/m、鏡面 y = 0 | 異方性 | 100 | 全項目が基準内（極性の方向が無い） | 同上 |
| b3 | P-1、対称心 | 異方性 | 0、100 | 全項目が基準内 | 同上 |

合否の規則: 全部が基準内（b1 は I-9 の型だけ）なら、DFIX のガードを二回軸・鏡面・対称心に広げる。値か su が基準外（I-22 の型の su の差を含めて、極性の原点で説明できないもの）なら、広げずに差を書いて止まる条件 2。比べるために build.py のガードを開発用に外した版で回す（外したのは DFIX の `symmetry == '2'` だけ。製品の変更として残すかは結果で決める）。

**C（EXYZ の相手と結合表）**: seed 8（P21/c、`EXYZ C5 O6`、`EADP C5 O6`、`ISOR .02 .04 C5`、距離 0）の入力から作る 3 つの形で、shelxl の .lst の `Covalent radii and connectivity table` に C5 と O6 が互いの行に出るか、`Summary of restraints` の ISOR の rms sigma が 0.0400（C5 を末端と数える）か 0.0200 か、を見る。

| 形 | 内容 | L.S. | 予想 | 見る値 |
|---|---|---|---|---|
| (i) | EXYZ と EADP の混合席（距離 0） | 保存した seed 8 の shelxl（L.S. 100 と 1、新しくは回さない） | 結ばない（`C5 - C3`、`O6 - C3`）、ISOR 0.0400 | 結合表の C5・O6 の行、ISOR の rms sigma |
| (ii) | (i) から EXYZ・EADP を外し、同じ座標に置いた PART 0 の 2 原子（占有率は自由変数 2 の 21、−21） | 0 | 結ぶか結ばないか分からない（これを見る） | 同上 |
| (iii) | (ii) に PART 1（C5）、PART 2（O6）を足す（対照。PART の規則で結ばないはず） | 0 | 結ばない、ISOR 0.0400 | 同上 |

結果で直し方を決める。(i) だけ結ばない（(ii) は結ぶ）なら、EXYZ の群の原子どうしを結合表から外す。(ii) も結ばないなら、座標が同じ（距離 0）の組を外す。(iii) が結ぶなら PART の規則の前提が違うので止まる条件 2。どちらの場合も、結ばない距離の境目の値は探さない（確かめていないと書く）。

### 2. 直しを確かめる調整外の合成入力

差分試験の seed（0〜95）と、この作業の実験（上の b1〜b3、(ii)、(iii)、seed 74）に使っていない形。直したあと 1 回だけ shelxl と比べ、結果を見て直しも入力も変えない（結果の節に書く）。takanawa だけで、入力が直す前の takanawa で実際に問題の状態に入る（A は Fc² が負の反射がある、C は結合表の差が出る）ことは確かめた。shelxl とは比べていない。

| 名前 | seed | 直す所 | 空間群 | 内容 | L.S. |
|---|---|---|---|---|---|
| a1 | 201 | A | P-1（a = b、γ = 60°、擬六方の格子） | 一般の双晶 `TWIN 0 -1 0 1 -1 0 0 0 1 3`（成分 3）、双晶の無いデータ、異方性、EXTI 0.02 から（データの EXTI は 0.03）、BASF 0.2 0.16。直す前は R1(all) が nan（Fc² が負の反射が 18 個、最小 −0.58） | 100 |
| a2 | 202 | A | P212121（a = b） | 一般の双晶 `TWIN 0 1 0 1 0 0 0 0 -1 -4`、双晶の無いデータ、異方性、EXTI なし（R1 が `stats.compute` を通る）、BASF 0.24 0.16 0.08。直す前は R1(all) が nan（負の反射は 1 個） | 100 |
| bu1 | 205 | B | P4/m、鏡面 z = 0 | 近くの原子は酸素 O2（0.06 Å）、ほかは等方性、`DFIX 1.43 .02 O2 C3` | 100 |
| bu2 | 206 | B | P21/c、対称心（原点） | 近くの原子は炭素 C2（0.072 Å）、相手は異方性、`DFIX 1.45 .02 C2 C3` | 100 |
| cu1 | 207 | C | P222 | EXYZ と EADP の混合席 C5・O6（固定の占有率 10.5）、`ISOR .02 .04 O6`、`RIGU .004 .008 C3 C5 O6`。直す前の takanawa は RIGU の距離 0 の組でエラーになる | 100 |
| cu2 | 208 | C | P41212 | EXYZ と EADP の混合席（自由変数の占有率）、`SIMU .01 .02 2 C3 C4 C5 O6` | 100 |

入力は `scripts/dev/differential_stage34_fixes.py` の `CASES` で、`--list` で表が出る。

### 3. shelxl の回数の予算

試験の外で **20 回まで**（試験の中は数えない）。予定は 14 回: A は調整外の a1・a2 の 2 回と、seed 74 の最初の版の回し直し 1 回（保存した shelxl の .res が takanawa の .res で上書きされていて、`probe_restraints_survey.reusable` が通らないため）、B は b1（0 と 100）・b2・b3（0 と 100）の 5 回と調整外の bu1・bu2 の 2 回、C は (ii)・(iii) の 2 回と調整外の cu1・cu2 の 2 回。残りの 6 回は、shelxl が入力を受け付けないときなどの回しの直しに使う。`out/fix29k/shelxl_runs.txt` に 1 回 1 行で書く。seed 8 の回し直しは保存した shelxl の出力（`reusable` が通る）で比べ、shelxl は回さない。

### 4. 製品の変更の範囲

A: |Fc| の出し方（`refine.py`、`stats.py`）。B: `build.py` の負の PART の DFIX のガード。C: `shelx/connectivity.py` の結合表。ほかの直しが要ると思ったら、直さずに書く。

### 登録の後に変えたもの

- **cu1 の RIGU**: 登録は `RIGU .004 .008 C3 C5 O6`。shelxl を回す前に `RIGU .004 .008 C3 C5` に直した。takanawa は、同じ座標の 2 原子を両方名指す DELU・RIGU を、直す前も後も `ValueError: ... pair has zero separation` で止める（直す前は C5-O6 の 1,2 の組、直した後は C3 を介した 1,3 の組）。この止まり方は直した（下の D。名指しの同じ座標の組は、行を作る前に原子名つきのエラーにする）。cu1 の結果は登録の入力ではなく、この直した入力のもの。
- ほかの入力と、直しの規則と、合否の規則は登録のまま。

## 結果

### shelxl を回した回数

試験の外で **17 回**（上限 20）。`out/fix29k/shelxl_runs.txt` に 17 行。内訳は、A が a1・a2・seed 74 の最初の版の回し直しの 3 回、B が b1（L.S. 0 と 100）・b2・b3（0 と 100）の 5 回と調整外の bu1・bu2 の 2 回、C が (ii)・(iii) の 3 回、調整外の cu1・cu2 の 2 回、cu2 の対照の 2 回。計画（14 回）より 3 回多い。理由は、(ii) を同じ入力で 2 回回したこと（c_ii が 2 回。道具の再実行が、保存した shelxl の出力を使わなかった）、cu2 から EADP を外した対照（takanawa が EXYZ の相手の U を EADP で結ばない入力を受け付けず、比べられなかった）を 2 回回したこと（1 回目の途中の失敗のあとに、同じ入力をもう 1 回回した）。seed 8 の回し直しは保存した shelxl の出力で、shelxl は回していない。

### A. R1 の nan

**手がかり（shelxl は回していない）**: 保存した shelxl の .lst（seed 74 の最初の版、`R1 = 0.0331 for 791 Fo > 4sig(Fo) and 0.0446 for all 909 data`）と、takanawa が同じ点（BASF −0.15066、−0.09143、0.14932、EXTI 0.031262）で出した Fc² から作った 3 つの候補の R1 を比べた。Fc²·K が負の反射は 909 個のうち 6 個（−0.109 から −0.002。Fo > 4σ の組には 1 個）。

| 候補 | R1(Fo>4σ) | R1(all) | 印字 | shelxl（0.0331、0.0446）と |
|---|---|---|---|---|
| (1) sqrt(max(Fc², 0)) | 0.033102 | 0.044562 | 0.0331、0.0446 | 合う |
| (2) sign(Fc²)·sqrt(\|Fc²\|) | 0.033110 | 0.044827 | 0.0331、0.0448 | R1(all) が違う |
| (3) sqrt(\|Fc²\|) | 0.033093 | 0.044478 | 0.0331、0.0445 | R1(all) が違う |
| 負の反射を外す | 0.032734 | 0.043562 | 0.0327、0.0436 | 違う |

(1) だけが両方に合う。R1(all) の (1) と (3) の差は 8e-5 で、(1) の値は印字の境目 0.04455 から 1.2e-5 上にある（takanawa と shelxl の模型の差が R1 に出すのは、これより小さいと見る）。手がかりで決まったので、候補を決める shelxl は回していない。

**shelxl の Most Disagreeable の表の行**: a1 と seed 74 の最初の版の shelxl の表に、Fc² が負の反射の行が 1 行ずつあった。どちらも行の先頭が ` *`（h の欄の先頭の 2 桁）で、Fc² は |Fc²|（takanawa の −0.0086 と −0.0060 を 0.01 と書く）、Fc/Fc(max) は sqrt(|Fc²|) / Fc(max)（0.002 と 0.001。|Fc| を 0 にすると 0.000 になる）。保存した 188 の shelxl の .lst（登録の 96 入力）にも、この 2 つのほかに ` *` の行は無い（Fc² が負の反射が無い）。表では R1 と違い絶対値を使う。表の行が 1 入力に 1 行なので、星は Fc² < 0 のときだけ付く規則と見るが、ほかの理由で付く星は確かめていない。この規則（星の付く条件、Fc² の書き方、Fc/Fc(max) の書き方）は、見た 2 行（a1 の行と seed 74 の最初の版の行）から決めたもので、独立には確かめていない。a1 は shelxl の実行が seed 74 より先で、規則は a1 の行を見てから決めた。このため a1 の表の全行一致は、この規則の確かめに数えない。R1 の規則は seed 74 の手がかりで先に決めていたので、a1 の R1 の一致は独立に効く。

**製品の変更**:

- `stats.py` `compute`: |Fc| = sqrt(max(Fc², 0))（EXTI の無い双晶の R1。以前は `flex.sqrt` が nan）。
- `refine.py` `_extinction_r1`（EXTI のある双晶の R1。seed 74 の nan の元）と `statistics_at_osf`（L.S. 0 の R1。双晶は L.S. 0 を受け付けないので Fc² は負にならないが、同じ式にした）: `np.sqrt(np.maximum(·, 0))`。
- `refine.py` `most_disagreeable`: Fc/Fc(max) の列を sqrt(\|Fc²\|) / Fc(max)（Fc(max) は最大の Fc² の平方根）にした（以前は Fc(max) が nan で、50 行すべての列が nan）。`job.py` と `listing.worst_row` で、Fc² が負の行を ` *` 付きの |Fc²| で書く。
- `dev/compare.py` `fo4sig_r1_agrees`（比べ合わせの道具が R1 を作り直す所）: 同じ式。直す前は nan で、seed 74 の R1(Fo>4σ) の行が「作り直した R1 が takanawa のと合わない」と落ちた。
- ほかの sqrt を洗った: `weighting.fc_groups` は max(Fc², 0)（変えていない）、`fcf.py` の `_shelx_F_calc_maximum` は最大値の平方根（max が負にならない）、`fourier_data` は Fo' を `f0²/Fc²`（Fc² > 0 の反射だけ）、`absolute_structure` は双晶で使わない。いずれも nan にならない。

**単体の試験**: `tests/unit/test_negative_fc_squared.py`（6 件）。`stats.compute` の R1 が有限で式どおり、比べ合わせの道具の作り直しが同じ式、`_extinction_r1`、`most_disagreeable`（Fc/Fc(max) が有限）、星付きの行が shelxl の 2 行と同じ文字列、a1・a2 の精密化で R1 が有限（.res の `REM R1` に nan が無い）。マージの後の CI（Linux・Windows、2026-11-16）で a2 が落ちた: a2 の Fc² が負の反射は macOS で 1 個（約 −1e-4）だけで、Linux と Windows では最後に 0 以上になり、試験の前提（最後に Fc² < 0 の反射がある）が成り立たない（a2 は L.S. 100 で takanawa が収束していない）。前提の確かめは a1（負の反射 18 個、最小 −0.58）だけにし、a2 は R1 が有限であることだけを確かめる。

**調整外（直したあと 1 回だけ shelxl と比べた）**:

| 入力 | 結果 |
|---|---|
| a1（P-1、3 成分、EXTI、Fc² < 0 の反射 18 個、最小 −0.58） | 基準外 0（比べた 101 項目、印字の精度で判定できない su 23 項目）。R1(Fo>4σ) 0.0286、R1(all) 0.0441、wR2 0.0761、GooF 0.604 が一致。50 行の Most Disagreeable の表が shelxl と全行一致（星付きの行を含む。星の規則は見た 2 行から決めたので、この一致は独立の確かめではない）。最後の最大 shift/su は 3e-13 |
| a2（P212121、4 成分、EXTI なし、Fc² < 0 は 1 個、−0.0001） | 基準外 0（105 項目、su 19 項目は判定不能）。R1(Fo>4σ) 0.0291、R1(all) 0.0373 が一致。値は全部基準内。分類は「R1 は有限、値は基準内、takanawa だけ未収束」: L.S. 100 で takanawa の最後の最大 shift/su は 3.9e-4 で、合格の条件（両方が L.S. 100 で収束し、takanawa の shift/su が 1e-4 未満）を満たさない（shelxl は 0.000）。a2 は R1 が有限になることの確かめとして数え、合格の根拠にはしない（下の「a2 の収束」） |

a2 の Fc² が負の反射は 1 個で値も 1e-4 と小さく、候補を区別する力は無い（EXTI の無い経路が nan にならないことの確認）。区別は seed 74 の手がかりと a1（(1) 0.04408、(2) 0.04455、(3) 0.04411 で shelxl は 0.0441。(2) は外れる）による。

**a2 の収束（2026-11-16、takanawa だけ。shelxl は回さない）**: 登録の入力のまま L.S. を 100、200、400 に替え、直した製品（HEAD 7f34133b。a2 には DELU・RIGU・DFIX・SADI が無いので、その後の変更の影響は無い）で 1 回ずつ回した（scratchpad の実行、`job.refine_files`、strict。出力は `out/fix29k/a2ls/`）。

| L.S. | 最後の 4 回の最大 shift/su（古い順） | R1(Fo>4σ) | R1(all) | wR2 |
|---|---|---|---|---|
| 100（登録） | 4.61e-4、4.37e-4、4.14e-4、3.92e-4 | 0.02914 | 0.03734 | 0.07199 |
| 200 | 2.02e-6、1.91e-6、1.81e-6、1.72e-6 | 0.02914 | 0.03734 | 0.07199 |
| 400 | 3.85e-11、3.68e-11、3.49e-11、3.28e-11 | 0.02914 | 0.03734 | 0.07199 |

L.S. 100 は収束の途中で止まっていて、L.S. 200 で 1e-4 を大きく下回る。R1 と wR2 は 3 つとも同じ（5 桁）。L.S. 200 の shelxl との比べは足さない（shelxl の回数は 17 回のまま）。

### B. 鏡面と対称心の近くの負の PART の DFIX

**今まで**: `build.py` は、近くの負の PART の原子（像との距離 0.4 Å 未満）を含む DFIX を、`symmetry == '2'`（二回軸）のときだけ受け付け、鏡面（`m`）と対称心（`-1`）は `takanawa does not support distance_restraints with negative PART atom C2 near symmetry m` と `... -1` で止めていた（同じガード。対称心の近くの DFIX も止めていた）。近くの原子が異方性のとき（像との距離 0.5 Å 未満）は別のエラーで止めるので、近くの原子は等方性。

**shelxl で分かったこと**（`DFIX d .02 C2 C3`、C2 が近くの等方性の原子、像を名指さない）:

| 入力 | L.S. | 結果 |
|---|---|---|
| b1（Pm、鏡面。seed 49 に `DFIX 1.5 .02 C2 C3`。相手は異方性） | 0 | 基準外 0（10 項目、1 項目は判定不能）、restraint 1 = 1 |
| b1 | 100 | 基準外 21（x と z の座標とその su だけ。x は takanawa が +0.001141（0.0160 Å）、z は +0.000627（0.0100 Å）で全原子に共通、`origin_only` が機械で確かめた）。極性の群の原点（I-9）。restraint 3 = 3（DFIX 1 と原点 2）、R1・wR2・GooF・パラメータ数（50）が一致 |
| b2（P2/m、鏡面。`DFIX 1.46 .02 C2 C3`。相手は異方性） | 100 | 基準外 0（90 項目、su 18 項目は判定不能）、restraint 1 = 1 |
| b3（P-1、対称心。`DFIX 1.46 .02 C2 C3`。相手は異方性） | 0 | 基準外 0（10 項目）、restraint 1 = 1 |
| b3 | 100 | 基準外 0（92 項目、su 16 項目は判定不能）、restraint 1 = 1 |

b1 は seed 49 の DFIX 無しの版（登録の 96 の入力）と同じ型（極性の原点だけ）。合否の規則（全部が基準内、b1 は I-9 の型だけ）に合うので、広げる。

**製品の変更**: `shelx/build.py`: DFIX の `symmetry == '2'` の条件を外した（1 行）。受け付ける近くの対称は、前から `symmetry in ('2', 'm', '-1')` で、それ以外は別のエラー。DFIX 以外の restraint、`EQIV` の像を名指す DFIX、自由変数の目標、負の目標、DANG、EADP・EXYZ は今までどおり止める。

**単体の試験**: `tests/unit/test_build.py`（二回軸・鏡面・対称心の 3 つ × 10 形）。固定の正の DFIX は 3 つとも受け付け、ほかは 3 つとも止める。

**調整外**: bu1（P4/m、鏡面 z = 0、近くの原子は酸素 O2、ほかは等方性、`DFIX 1.43 .02 O2 C3`）と bu2（P21/c、原点の対称心、近くの原子は C2、相手は異方性、`DFIX 1.45 .02 C2 C3`）はどちらも L.S. 100 で基準外 0（bu1 は 40 項目、su 18 項目が判定不能。bu2 は 92 項目、su 16 項目が判定不能）。restraint 1 = 1、最後の最大 shift/su は 1e-13 台。

### C. 同じ座標の 2 原子と結合表

**shelxl で分かったこと**（seed 8 の入力から作った 3 つの形。.lst の `Covalent radii and connectivity table` と `Summary of restraints` の ISOR の rms sigma）:

| 形 | C5 と O6 の行 | C3 の行 | ISOR の rms sigma |
|---|---|---|---|
| (i) EXYZ と EADP の混合席（保存した seed 8、L.S. 100） | `C5 - C3`、`O6 - C3`（互いを書かない） | `C3 - C4 O6 C5 C2` | 0.0400（C5 を末端と数える） |
| (ii) EXYZ・EADP なし、同じ座標、PART 0（L.S. 0） | `C5 - C3`、`O6 - C3` | `C3 - C4 O6 C5 C2` | 0.0400 |
| (iii) (ii) に PART 1（C5）、PART 2（O6）（L.S. 0） | `C5^a - C3`、`O6^b - C3` | `C3 - C4 O6^b C5^a C2` | 0.0400 |

(ii) も結ばないので、直し方は「座標が同じ（距離が 0）の組を外す」（EXYZ の相手だけではない）。(iii) の対照は予想どおり結ばない。結ばない距離の境目（0 より大きい短い距離）は探していない。

**製品の変更**: `shelx/connectivity.py`: 自動の結合で、距離が `SAME_SITE`（1e-7 Å）以下の組を作らない（1 つの条件）。BIND で明示した組は今までどおり編集する（同じ座標の BIND は確かめていない）。

**takanawa の直した後の結合表と shelxl の表**: (i)(ii)(iii) とも、C5 と O6 の行は shelxl と同じ。ISOR の rms sigma は 0.0400 で同じ（直す前は 0.0200）。C3 の行だけが違う: (ii)(iii) は shelxl が O6 を C5 の前に書き、takanawa は C5 を前に書く（C3 から C5 と O6 までの距離が同じ。距離が同じときの順は元から未確認で、`Warning: connectivity equal-distance order not verified` が出る）。(i) は shelxl が `O6 C5` の 2 つを書き、takanawa は C5 だけを書く（`bond_listing.display_neighbours` が EXYZ の群の原子を 1 つにまとめる。`bond-listing.md` の `t_exyz_same_site` の観察で入れた規則）。seed 8 の形では shelxl はまとめない。この表示の差は直す前からあり、この直しとは関係しない（値には効かない）。下の「持ち主の判断が要る点」。

**単体の試験**: `tests/unit/test_connectivity.py`（EXYZ・EADP あり、なし、PART 1・2 の 3 形で、相手が隣に入らず、C3 は両方を隣に持ち、ISOR の末端と SIMU の末端の判定が末端になる。0.3 Å 離れると結ぶ）。直す前（`SAME_SITE` を負にすると）plain と exyz の 2 件が落ちることを確かめた（parts は PART の規則で直す前も結ばない対照）。

**調整外**:

| 入力 | 結果 |
|---|---|
| cu1（P222、EXYZ・EADP の混合席（固定の占有率 10.5）、`ISOR .02 .04 O6`、`RIGU .004 .008 C3 C5`） | 基準外 0（224 項目、su 2 項目が判定不能）、restraint 9 = 9。直す前の takanawa の ISOR の rms sigma は 0.0200、直した後は 0.0400（shelxl と同じ） |
| cu2（P41212、EXYZ・EADP の混合席（自由変数の占有率）、`SIMU .01 .02 2 C3 C4 C5 O6`） | 値は全部合う（R1、wR2、GooF、パラメータ 101、restraint 24 = 24、座標と U の値）。SIMU の rms sigma は shelxl と同じ 0.0200（直す前は 0.0132）、rms deviation も 0.0074 で同じ。基準外 15 項目は U の su だけ（C3 の U11・U22、C5 と O6 の U11・U22・U33・U23・U13・U12、FVAR 2 の su）。takanawa が shelxl より 1.4〜8.9% 大きい（最大は C5 と O6 の U11。C5 U11 は shelxl 0.01029、takanawa 0.011204。C3 U11 は 0.01184 と 0.012039、FVAR 2 は 0.07867 と 0.081686。数は `out/fix29k/runs/cu2-100.json` の `ok` が偽の 15 行） |

cu2 の su の差は、restraint の組も残差も同じなので、SIMU の行が EADP の群の 2 原子（C5 と O6）の間にあるときの su の型（I-36、seed 2 の EADP と SIMU。そこでは 1.4〜1.5%）と見る。この直し（結合表）の差ではない。I-36 より大きい（混合席の 2 原子がどちらも名指されるため）。確かめる対照（EADP を外す）は、takanawa が EXYZ の相手の U を EADP で結ばない入力を受け付けないので回せなかった（shelxl の対照は 2 回回したが使えなかった）。

### D. 同じ座標の 2 原子を名指す restraint（持ち主の決定 2、2026-11-16）

**止める場所**: `shelx/build.py` の `_restraints_on_one_site`。`_distances_within_shared_sites`（EXYZ の距離）と同じ形で `model.unsupported` に入れる（strict の実行で、行の評価の前に止まる）。build の中にした理由: 同じ座標かどうかは、特殊位置への射影を済ませた座標と像で決まる（評価と同じ式、`restraints.distance_and_gradient`）。policy は cctbx を使わず、書いた座標しか見ない。

**止める形**: 2 原子の距離（像を含む。評価と同じ式）が `connectivity.SAME_SITE`（1e-7 Å）以下のとき。
- DELU・RIGU: 名指しの 2 原子（DELU・RIGU が使う、非水素で非等方性の原子）。名指さない DELU・RIGU、または 3 番目の原子を通る 1,3 の組は、コンパイルした組で見る。
- DFIX・DANG・SADI・SAME: コンパイルした組。SADI と SAME は 2 組以上の群（1 組だけの群は行を作らない）。
- EXYZ の組（DFIX・DANG・SADI・SAME）は、前からの `_distances_within_shared_sites` のエラーに任せ、二重には出さない。

**文言**（ほかのエラーと同じ形。行は restraint の行）: `takanawa does not support DELU with C1 and C2 on one site (line 11)`

**直す前と後の挙動**（takanawa だけ。scratchpad の probe。4 原子の P1 の格子、C2 を C1 の席に、C3 を両方から 1.5 Å に置いた）:

| 入力 | 直す前の評価 | 直した後 |
|---|---|---|
| `DELU .02 .04 C1 C2`（1,2 の組。結ばれないので行が出ない） | 行が出ず、例外も無い（黙って落ちていた） | 止める（DELU） |
| `DELU .02 .04 C1 C2 C3`（C3 を通る 1,3 の組） | ValueError `DELU pair has zero separation` | 止める（DELU） |
| `RIGU .004 .008 C1 C2 C3` | ValueError `RIGU pair C1-C2 has zero separation` | 止める（RIGU） |
| `DELU .02 .04`、`RIGU .004 .008`（名指さない、全原子） | ValueError（上と同じ） | 止める（同じ組の名前） |
| `DFIX 1.5 .02 C1 C2`、`DANG 2.5 .02 C1 C2` | ValueError `Distance restraint has coincident selected atom images` | 止める（DFIX、DANG） |
| `SADI .02 C1 C2 C3 C4`（2 組、1 組が同じ座標） | 同上 | 止める（SADI） |
| `SAME C3 > C4`（1,3 の組 C1-C2 が同じ座標） | 同上 | 止める（SAME） |
| `SADI .02 C1 C2`（1 組だけ） | 行が無く、例外も無い | 止めない（既存の試験の形） |
| `SIMU .01 .02 2 C1 C2 C3`、`ISOR .02 .04 C1 C2` | 例外なし | 止めない |
| `FLAT .1 C1 C2 C3 C4` | 例外なし | 止めない |
| `CHIV 0 .1 C3`（C3 の隣の C1、C2 が同じ座標、C4 は別） | 例外なし（体積が 0。割らない） | 止めない |
| `EXYZ C1 C2`、`EADP C1 C2`、`DFIX 1.5 .02 C1 C2` | EXYZ のエラー（前から） | 同じ（二重には出さない） |
| `EXYZ C1 C2`、`EADP C1 C2`、`DELU .02 .04 C1 C2` | （未確認。同じ形の plain の DELU は上の 1 行目） | 止める（EXYZ の DELU に前からのエラーは無い） |

直した後の評価の経路は変えていない（止めるかどうかだけ変えた）。strict の実行（`job.refine_files(..., strict=True)`）は `policy.Refused` で `takanawa does not support DELU with C1 and C2 on one site (line 11)` を返すことを確かめた。

**shelxl の扱い**: 確かめていない。持ち主の決定 2 は、shelxl の出力を確かめないまま止めるだけにする、というもの。

**単体の試験**: `tests/unit/test_same_site_restraints.py`（18 件）。名指しの 7 形（DELU 1,2、DELU 1,3、RIGU、DFIX、DANG、SADI、SAME）で文言と行を確かめ、名指さない DELU・RIGU の 2 形、止めない 7 形（離れた組の DFIX と DELU、1 組の SADI、SIMU、ISOR、FLAT、CHIV）、EXYZ の DFIX（前からの文言だけで二重にならない）と EXYZ の DELU（止める）。

**登録の入力への影響**: 生成器の restraint の行（`scripts/dev/differential_stage34.py` の `restraint_line` と計画）を読んだところ、登録の 96 入力は、EXYZ の C5 と O6 を一緒に名指す DELU・RIGU・DFIX・DANG・SADI・SAME を含まない。cu1 の RIGU は、登録の後に直した入力（`C3 C5`）なので止めない。登録の結果は変わらない見込みで、全体と slow の試験で確かめる（下の「試験」）。

### 登録の seed の回し直し（直したあと）

製品を直したあとの takanawa を、同じ入力で比べた（これらは直しの調整に使ったので、合格の根拠には数えない）。

| 入力 | 結果 |
|---|---|
| seed 8（L.S. 100、保存した shelxl） | **基準外 0**（以前は 2: C5 と O6 の U13）。比べた 195 項目、su 33 項目は判定不能。最後の最大 shift/su は 2e-13 |
| seed 8（L.S. 1、保存した shelxl） | 基準外 5（R1(Fo>4σ) 0.0976 と 0.0943、R1(all) 0.2069 と 0.2035、wR2 0.2853 と 0.2793、GooF 0.967 と 0.953、Restrained GooF 0.966 と 0.952）。以前と同じ（I-28、最初の周期の規則）。この直しで変わらない |
| seed 49 の DFIX の版 | b1（上）。L.S. 0 は基準外 0、L.S. 100 は I-9 だけ |
| seed 74 の最初の版（shelxl を 1 回回し直した。保存した .res は takanawa のもので上書きされていた） | **基準外 0**（以前は 2: R1 の nan）。R1(Fo>4σ) 0.0331、R1(all) 0.0446 が一致、wR2 0.0797 と 0.0796（印字の境目、基準内）、BASF 3 つ、EXTI、座標と U が一致。最後の最大 shift/su は 9.3e-5（収束） |

### 効く所（結合表の変更）

結合表（`Connectivity`）から「同じ座標の組」を外したことが効く所を、コードを読み、seed 7〜13（登録の EXYZ の入力）と seed 8 の入力に restraint を足して takanawa だけで確かめた（直す前は `SAME_SITE` を負にして回した）。

| 使う所 | 効くか | 確かめ |
|---|---|---|
| ISOR の第 2 の σ（`isor_end`） | 効く（C5 が末端になる） | shelxl と一致（seed 8、cu1） |
| SIMU の末端の判定（`terminal`） | 効く（σ が 0.0100 から 0.0200 に、C3 C5 O6 の例） | cu2 で rms sigma が shelxl と一致。su は I-36 の型の差 |
| DELU・RIGU の組（`pairs`） | 組の作り方は変わるが、同じ座標の 2 原子を両方名指すと、直す前は 1,2 の組、直した後は C3 を介した 1,3 の組が距離 0 で、どちらも `ValueError: ... pair has zero separation` で止まる。片方だけ名指す形（`DELU .01 .02 C3 C5`、`RIGU .004 .008 C3 C5`）は変わらない | shelxl は片方だけの形で一致（cu1）。止まる形で shelxl がどうするかは確かめていない。直した後は止める（下の D） |
| DANG・FLAT・CHIV の中間の原子（`pairs`、`neighbours`） | seed 8 の入力に `DANG 2.5 .08 C3 O6`、`FLAT .1 C2 C3 C5 O6`、`CHIV 0 .1 C3` を足して、restraint の数と rms sigma が直す前と同じ（CHIV の中心 C3 の隣は C4 C5 O6 C2 のまま） | shelxl とは比べていない |
| .lst の結合表と BOND の表 | `display_neighbours` が前から距離 0 の辺を表示から外していたので、直したことで変わる行は無い。C3 の行の差は上のとおり前からある | (i)〜(iii) |
| riding H の親の隣の数え方（`HeavyAtoms`） | 変えていない（旧い結合表。`spec §6.5` どおり別の表）。同じ座標の組はこちらには残る。EXYZ の群の原子が親の riding H はエラー。差が出うるのは、AFIX 93（m = 9）の X が EXYZ の相手のときの「X の置換基の数」だけと見るが、確かめていない | - |
| `rms.py`、`job.py` の表の順の警告、SAME・SADI の表示 | 結合表の隣を使う。コードを読んだだけで、同じ座標の組が隣に入っていたときと入らないときの差は確かめていない | - |

登録の 96 入力のうち、同じ座標の 2 原子を含むのは EXYZ の入力（seed 7〜13）だけ。L.S. 1 の入力で .res と restraint の rms sigma を比べると、変わったのは seed 8（ISOR の rms sigma 0.0200 から 0.0400）だけで、7、9〜13 の .res は直す前と同じ。

### 試験

製品を変えたのでコミット 3eb25812（A・B・C の製品の変更と試験を入れたもの）で全部を回した。この後は文書だけを変えた。

| 試験 | コマンド | 結果 |
|---|---|---|
| 単体 | `PYTHONPATH=src:scripts/dev env/bin/python -m pytest -q tests/unit` | passed 2876（全部、失敗 0。直しの前は 2834。足したのは `test_negative_fc_squared.py` 6、`test_build.py` 31、`test_connectivity.py` 4） |
| 全体 | `PYTHONPATH=src SHELXL_MEM=2g env/bin/python -m pytest -q` | **passed 4660、failed 0**、skipped 18、xfailed 2、deselected 603（slow）。1 時間 0 分 39 秒 |
| slow の全部 | `PYTHONPATH=src SHELXL_MEM=2g env/bin/python -m pytest -q -m slow` | **passed 587、failed 0**、xfailed 16。20 分 58 秒。警告 2 つは Q ピークの既知の表（`KNOWN`）の「差が無くなった」の警告で、この直しとは関係しない |
| 新しい shelxl の試験 | `tests/shelxl/test_differential_stage34_fixes.py`（13 件）と `test_differential_stage34.py` の seed 8（`8: (100,)`） | 全体の中で通った |

既存の試験で、この直しで結果が変わったものは無い（許容を緩めた試験も無い）。seed 8 は、直す前は L.S. 100 で基準外 2 だったので、差分の試験の合格の一覧に足した。skipped 18 は、理由を取っていない（`-rs` を付けていない。データが無いときの skip と見る）。

同じ座標の 2 原子を名指す restraint のエラー（2133be88）を入れた後、文書の直しまで含めたコミット 29af46ee で、もう一度全部を回した: 単体 **passed 2894、failed 0**（足したのは `test_same_site_restraints.py` 18）、全体 **passed 4678、failed 0**、skipped 18、xfailed 2、deselected 603（1 時間 0 分 59 秒）、slow の全部 **passed 587、failed 0**、xfailed 16（20 分 58 秒。警告は前と同じ Q ピークの 2 つ）。

## レビュー（2026-11-15、Opus）への対応（2026-11-16）

- 4-1（a2）: 分類を「R1 は有限、値は基準内、takanawa だけ未収束」に分け直した（A の表と「a2 の収束」）。`AGREE` の a2 に注を付けた（`tests/shelxl/test_differential_stage34_fixes.py`。試験は R1 が有限になることの確かめとして残す）。L.S. 200 では takanawa が収束する。
- 4-2（星付きの行）: 規則は「見た 2 行から決めた（独立には確かめていない）」と書き直した（A の節、確かめていないこと、spec の文案）。
- 低の指摘: 直さず、下の「確かめていないこと」に書いた。`connectivity.py` の `SAME_SITE` のコメントは、`in angstrom` と読めるように直した（ASCII）。
- §6.5 の文案の DELU・RIGU の末端は、shelxl と比べていない旨を分けて書いた（下の spec の文案）。
- 持ち主の決定 1〜3 は、下の「持ち主の決定」に書いた。決定 2 は製品を変えた（D）。

## 確かめていないこと

- 同じ座標より少し離れた 2 原子（0.3 Å など）を結ぶかどうかの shelxl の境目。製品は 1e-7 Å 以下だけを外し、0.3 Å の組は結ぶ（単体の試験にあるのは今までの規則）。
- Most Disagreeable の星が Fc² < 0 のときだけ付くか（見たのは 2 行。その 2 行から決めた規則で、独立には確かめていない）、Fc² が負の行の Error/esd と Fo²/K の値（桁に出ない大きさ）。
- 負の Fc² の反射の .fcf（LIST 4 の Fc²）の書式、差フーリエの係数。比べ合わせの試験が無い（差フーリエは双晶で shelxl と数 % 違うので警告が出る）。
- BASF が負のときの wR2・GooF・重み。takanawa は Fc² を符号つきで使い、shelxl の印字（wR2 の 4 桁）と合う。符号の影響は印字の桁に出ないので、|Fc²| を使う形と区別していない。
- DELU・RIGU が、同じ座標の 2 原子（EXYZ か否か）を両方名指すときの shelxl の扱い。takanawa は止める（持ち主の決定 2。上の D）。
- 同じ座標の 2 原子を結ぶ BIND。
- 非中心対称の鏡面と対称心の近くの DFIX を、極性の群 Pm（b1）と、P2/m、P-1、P4/m、P21/c の 5 入力だけで確かめた。二回軸の近くの異方性の原子（像との距離 0.5 Å 以上は一般の位置）は前のとおり。
- 結合表の C3 の行の、同じ座標の相手の並びと、EXYZ の群をまとめる規則（下）。
- 違う桁で書いた同じ席（0.3333 と 0.33333 など）は、1e-5〜1e-3 Å 離れて今までどおり結ばれる。黙って違う経路になりうる（前からの動き）。shelxl の境目は確かめていない。警告を出すかは残りの課題（低）。
- CONN の配位数で数を切るとき、距離 0 の相手が前は 1 枠を取っていた（例: `CONN 1 C5` で O6 が選ばれていた）。直した後は本当の隣が入る。shelxl とは比べていない。
- riding H の旧い結合表（`HeavyAtoms`、`shelx/hydrogens.py:45-93`）には、同じ座標の組がまだ残る。EXYZ でない PART 0 の同じ席の原子を AFIX の親にすると、距離 0 の隣で H の方向が作れない（0 で割る）おそれ。今回の変更とは関係なく前からある。確かめていない（残りの課題。takanawa だけで 1 回確かめ、だめならエラーで止める。AFIX 93 の件と一緒に）。
- Fc² がすべて 0 以下のときの Fc(max) の 0 割り（`refine.py:1400`、`fc_max = sqrt(max(Fc², 0))` が 0 のとき `fc / fc_max`）。numpy の値の割り算なので例外ではなく inf か nan になる（コードを読んだだけで、動かしてはいない）。前からある。実際に起きることはほぼ無いので直さない。
- §6.5 の DELU・RIGU の末端は shelxl と比べていない（ISOR と SIMU だけ比べた）。下の spec の文案で分けて書いた。

## 持ち主の決定（2026-11-16、レビューの後）

持ち主の決定の番号は 1 = cu2 の su（I-36）、2 = DELU・RIGU、3 = 結合表の行。下の項目の順は前の版のまま（1 = 結合表の行、2 = DELU・RIGU、3 = cu2 の su）。

1. **EXYZ の群を結合表の行でまとめる規則（`bond_listing.display_neighbours`）**: seed 8 の形（EXYZ・EADP、占有率 21 と −21）で、shelxl の C3 の行は C5 と O6 を両方書く（`C3 - C4 O6 C5 C2`）。takanawa は C5 だけを書く。`bond-listing.md` の `t_exyz_same_site`（C1 と N99）では shelxl は 1 つにまとめた。どちらの観察も 1 入力だけで、違いの原因は分かっていない（占有率の書き方か、元素か）。値には効かず、.lst の結合表の 1 行と BOND の表の中心の行（EXYZ の群の 2 つ目を飛ばす）に出る。**持ち主の決定 3（2026-11-16）: 記録だけ（おすすめ）。直さない。** 見たければ、占有率を替えた EXYZ の入力数個を shelxl で比べる（回数は 5 回ほど。今回は回さない）。
2. **同じ座標の 2 原子を両方名指す DELU・RIGU**: 直す前の takanawa は `ValueError`（スタックの文言）で止まった。shelxl の扱いは確かめていない。**持ち主の決定 2（2026-11-16）: 原子名つきのエラーにする（おすすめ）。直した（上の D）。** 場所は build（policy ではない。D の理由）。shelxl の出力は確かめないまま止めるだけにする。
3. **cu2 の su の差（I-36 の型）**: EADP の群の 2 原子に SIMU を付けると、混合席では su が最大 8.9% 違う（seed 2 は 1.4〜1.5%）。D-113 で記録して受け入れたものと同じ型だが、大きさが違う。**持ち主の決定 1（2026-11-16）: I-36 に大きさを書き足す（おすすめ）。記録して受け入れる。** spec はオーケストレーターが直す（下の spec の文案の I-36）。

## spec の文案

（`docs/spec.md` は触っていない。次の 3 つを、持ち主かオーケストレーターが入れる。）

**§5 の TWIN, BASF の行（一般の双晶の BASF の文の後ろに足す）**:

> 精密化の途中で BASF が範囲（各 0〜1、合計 1 以下）の外に出るのは、反転双晶と同じくそのまま続ける。外に出た値を書いた .res をそのまま次の入力にすると、初めの値の検査でエラー（反転双晶と同じ）。BASF が負のとき、弱い反射で混ぜた強度 Fc² が負になりうる。その反射の |Fc| は sqrt(max(Fc², 0)) とし、R1 はこの |Fc| で出す（反転双晶も同じ。shelxl の R1 と合う）。wR2・GooF・重みは Fc² を符号つきのまま使う。Most Disagreeable の表は、その反射の行を ` *`（h の欄の先頭の 2 桁）で始め、Fc² を |Fc²|、Fc/Fc(max) を sqrt(|Fc²|)/Fc(max) で書く（shelxl の行。見た 2 行から決めた。独立には確かめていない）。

**§6.2 の特殊位置の近くの負の PART の行（「restraint は対称の像を名指さない、目標が固定で正の DFIX だけ」を直す）**:

> restraint は、対称の像を名指さない、目標が固定で正の DFIX だけ。近くの site symmetry が二回軸でも鏡面でも対称心でも受け付ける（二回軸は step 22b、鏡面と対称心は step 29 で、近くの原子が等方性、相手が等方性か異方性の 5 入力を shelxl と比べて基準内。極性の群 Pm は I-9 の型の差だけ）。

**§6.5 の結合表（「末端の原子」の行の後ろに足す）**:

> - 同じ座標に置いた 2 原子（EXYZ の混合席でも、EXYZ なしで同じ座標に書いた原子でも、PART の違いにもよらない）は結ばない。shelxl の結合表はその 2 原子を互いの行に書かず、ISOR の末端の判定（出次数 0 か 1。shelxl の rms sigma で確かめた、seed 8 と cu1）と SIMU の末端の判定（shelxl の rms sigma で確かめた、cu2）は、相手を隣に数えない（C5 と O6 が同じ席で C3 だけに結ばれるとき、どちらも出次数 1 の末端）。DELU・RIGU も同じ結合表を使う（shelxl とは比べていない）。第三の原子（C3）の行には両方が出る。距離が 1e-7 Å 以下を同じ座標とする。0 でない短い距離で結ぶかどうかは確かめていない。同じ座標の 2 原子を DELU・RIGU が名指すとき、また DFIX・DANG・SADI・SAME が結ぶとき（EXYZ の組は、前からの EXYZ の距離のエラーに任せる）はエラーで、原子名と行を書く（shelxl の扱いは確かめていない）。SIMU・ISOR・FLAT・CHIV は同じ座標があっても止めない。HFIX・riding H の旧い結合表は変えていない。

**I-36 への書き足し（持ち主の決定 1、2026-11-16）**:

> 混合席（EXYZ と EADP で 2 原子が同じ座標）の 2 原子を両方名指す SIMU（cu2、P41212、自由変数の占有率）では、その 2 原子の U と FVAR の su が shelxl より 1.4〜8.9% 大きい（最大は C5 と O6 の U11。C5 U11 は shelxl 0.01029、takanawa 0.011204。値、restraint の数、rms sigma は合う）。EADP の群の 2 原子だけの型（1.4〜1.5%）より大きいのは、混合席の 2 原子がどちらも名指されるためと見込むが、確かめていない。記録して受け入れる。

**EADP・EXYZ の行（step 21）の「次はエラー」の一覧の書き直し**: 「EXYZ の群の 2 原子の間の DFIX・DANG・SADI・SAME」を「同じ座標の 2 原子を名指す DELU・RIGU・DFIX・DANG・SADI・SAME（EXYZ の有無によらない。§6.5）」に替える。

## 再現

`PYTHONPATH=src:scripts/dev env/bin/python scripts/dev/differential_stage34_fixes.py` に、`--list`（入力の表）、`--check 名前…`（takanawa だけ）、`--run 名前…`（shelxl と takanawa の比べ。`--cycles` で L.S. を選ぶ）、`--classify 名前…`（I-9 の型か）、`--rerun [s8-1 s8-100 s74-100]`（登録の seed の回し直し。s74 は入力が `out/diff29/runs-defect/` にある）、`--cform i ii iii`（結合表の 3 つの形）、`--control 名前 ラベル --drop "行"…`（対照）。出力は `out/fix29k/`。
