# CCDC 2530724・2530726 の .res を通す（cif-inputs）

2026-12-21 に調べ（ブランチ `inv/cif-inputs`、`feat/same-parts` の 750bda2 から。確かめのために `src/` を仮に変えた `trial:` のコミットは main に入れない）、2026-12-22 に製品に入れた（`feat/cif-inputs`）。同日、レビューの指摘（比べていない形を黙って通している所）を直した第 2 版で、AFIX の m ごと、PART 0 の群、BIND、SWAT と restraint の目標の自由変数を比べ（§2.1、§2.4）、比べていない形は名指しで止めるようにした。SHELXL 2025/1、`-t1`、`SHELXL_MEM` は大きい入力で 12g、小さい合成で 2g。

入力は 2 つの CIF にあった .res（ACTA だけ外した）と .hkl。どちらも Zn の結晶スポンジ（C2、ゲストの乱れ、多くの restraint）で、パラメータは数千、反射は 10 万前後。CCDC のデータから出した値（原子の数、restraint の数、R 値、座標、距離など）は書かない。規則は、数原子の合成の入力を shelxl と takanawa に回して確かめたもの。合成の入力は `tests/shelxl/test_cif_inputs.py` に作り方ごとある（CCDC のデータは使わない）。

## 1. takanawa が止まっていた所と、どう直したか

L.S. 0 が最後まで通るまで、止まった検査を 1 つずつ仮に外した。行番号は 750bda2 のもの。

| # | 入力 | 場所 | 文 | 入力の形 | 検査がある理由 | どう直したか |
|---|---|---|---|---|---|---|
| 1 | 2530724、2530726 | `shelx/hydrogens.py:164`（`found`）、`:188`（`wrong = len(nb) not in need`）、`:193`（BAD AFIX を出す）。数える元は `HeavyAtoms.neighbours`（`:76`–`:94`）と `shelx/bonds.py` の `prune`（`:77`–`:125`） | `BAD AFIX  23  CONNECTIVITY OR PART NUMBERS: <親> BONDS TO <相手 3 つ>` | AFIX 23（CH2）。親は PART 0。H は PART n と PART m（n≠m、どちらも 0 でない）に 2 つずつ、親の相手は PART 0 の C が 1 つと PART n の C と PART m の C。どれも結合は 1.5 Å 前後。対称像の相手を含む | `hfix.md` §3 と `bonds.py` の docstring（CH2 は結合が 2 つ）。PART の違う相手も数えていた。spec §5 の PART の行は「riding の H の相手を決める」と書くだけで、数え方の規則は無い | PART n（≠ 0）の H の群は、親の結合のうち PART 0 と PART n の原子へのものだけを数える（`HeavyAtoms.neighbours(…, part)`、`prune` は群ごと）。`BAD AFIX` の文の相手は PART で選ばず全部（第 2 版: `BAD CONNECTIVITY…` は数えた相手だけ）。PART 0 の H の群で相手が 2 つ以上の PART にあるときは、PART 0 と一番小さい PART の相手を数える（第 2 版。最初の版は「まだ確かめていない」で止めていた）。AFIX の m ごと、BIND は §2.1 |
| 2 | 2530726 | `shelx/policy.py:565`（`_check_swat`）から `_check_correction` の `:611`、`:637`、`:645` | `SWAT with SAME is not verified yet`（SAME の行ごと）、`SWAT with AFIX 13 and AFIX/HFIX 33/83/147/163 is not verified yet`、`SWAT with free variables is not verified yet` | SWAT g U。FVAR が複数（PART の占有率）。SAME が多数。AFIX 13 と AFIX 33 が同じ入力にある | D-104、`swat.md`（確かめた形だけ受け付ける、D-13）。EXTI は同じ検査に `plain_path=True` を渡して外した（`sponge-combinations.md` C）が、SWAT は渡していない | `plain_path=not is_hklf5(ins)`（HKLF 4 のデータ）。SAME、占有率の自由変数（PART）、AFIX 13 と 33 の併用は受け付ける。SUMP、EXYZ、表にない AFIX・HFIX、AFIX 13 と 83・147・163 の併用は止めたまま（§2.4） |
| 3 | 2530726 | `restraints.py:537`、`:552`–`:555`（ISOR の特殊位置） | `Unverified ISOR special position for <原子>` | ISOR の原子 1 つ。等方性、二回軸の上、PART 7、sof 0.25 | D-97、`special-restraints.md`（二回軸・鏡面・対称心の PART 0 と、二回軸の PART 1 だけ確かめた） | 等方性の原子は（行が無いので）どの特殊位置・どの PART でも通す。異方性は、二回軸なら正の PART の番号に依らず通す。鏡面・対称心・四回軸の PART n と負の PART は名前を挙げて止める。SIMU・DELU・RIGU は変えない |
| 4 | 2530726 | `reflections.py:315`（`d_max, d_min = options.shel`）、`shelx/insfile.py:814` | `** IndexError: index 0 out-of-bounds in add.reduceat [0, 0) **`（マージの前に反射が 0 になる） | `SHEL 0.7 999`（小さい限界が先） | spec §5 の SHEL の行（解像度で外す）。限界を (低分解能, 高分解能) の順と決めていた | 2 つの限界はどちらの順でもよい（`insfile` が大きい方を低分解能の限界として持つ）。SHEL・OMIT・消滅則で反射が 0 になったら、HKLF 4 も 5 も `** NO REFLECTION DATA **` で止まる（§2.3） |

- #1 は 2 つの入力の両方にある（形は同じ）。2530726 では #3 の次に出る（#3 は model を作る途中の restraint の検査、#1 は H の検査）。#1 を仮に直すと 2530724 は L.S. 0 を最後まで通り、2530726 は #2、#3 を外したあとで #4 に当たる。#4 を直すと最後まで通る。
- 止まる所はこの 4 つで全部。上の 4 つを外した状態で、2530726 は L.S. 0、3、6、2530724 は L.S. 0、1、3 まで回った。そのあとのサイクルで新しく止まる所は無かった。
- 2530724 は policy の検査（`takanawa.shelx.policy`）は通る。2530726 の policy が出すのは #2（3 種類）だけだった。
- 2530726 の `BIND 1 5`、`BIND 1 6`、`FREE`、負の PART（多数の原子）、AFIX 13・23・33・43、SIMU・RIGU・ISOR・DFIX・SAME は、ほかに止めるものが無かった。`BIND m n` が 2 本以上のときの分け方は `feat/same-parts` で直した（`same.md`）。この入力の restraint の数は、L.S. 0 でも途中のサイクルでも shelxl と一致した。
- 仮に直した #1 の途中に、`prune` が別の PART の相手の結合まで外して smtbx が `InvalidConstraint: ... bad connectivity` を出す形があった（別の PART の H だけが親に付く入力。「親の PART の違う相手を外す」直し方をしたとき）。直し方への注意（§5）で、製品の `prune` は別の PART の結合に触らない。

## 2. shelxl の規則

### 2.1 riding の H の相手と PART（#1）

合成の鎖（P-1、`C1 – C2 – C3(CH2) – C4A – C5A`、`C3 – C4B – C5B`、C3 は PART 0、C4A と C5A は PART 1、C4B と C5B は PART 2、H は座標 0 の AFIX 23）で、L.S. 0 の H の位置と統計量（R1・wR2・GooF）を shelxl と takanawa で比べた。2026-12-22 の第 2 版で、AFIX の m ごと（下の表）、PART 0 の群、HFIX、`BIND m n` に広げた。親の相手は、数原子の合成（親 P の PART 0、周りに PART 0・1・2 の原子 1〜4 個、各原子に後続の原子 1 つ。`tests/shelxl/test_cif_inputs.py` の `rig`）で確かめた。

1. **H の群が PART n（n≠0）にあるとき、親の相手として数えるのは PART 0 と PART n の原子だけ**。ほかの PART の相手は、距離が同じでも数えない。親が PART 0 で、PART 1 と PART 2 に H の群が 1 つずつあれば、それぞれが自分の PART の相手と PART 0 の相手を使う。H の位置は shelxl と 0.0000 Å（5 桁）で一致、R1・wR2・GooF も一致した。H の群が PART 1 だけにあって、PART 2 の C が別に H を持つ形も通る。**m ごとの確かめは下の表**（m = 1、2、3、4、8、9、13、14、16。PART の番号は (1, 2) と (2, 1)）。
2. 数えた相手が多すぎ・少なすぎれば shelxl は止まる。**文言の相手の一覧は、`BAD AFIX`（m = 1、2、4、9、15、16）では PART で選ばず、親の結合を距離の順にすべて並べる**（`C3 BONDS TO CX C2 C4A^a C4B^b`。H の群は PART 1 で、C4B は PART 2）。ほかの PART の相手は、数える相手より 0.3 Å 以上遠く（1.95 Å で、数える相手は 1.52 Å）ても名前に出る。距離が近ければ（1.40 Å）先頭に出る。**`BAD CONNECTIVITY OR GEOMETRY FOR AFIX`（m = 3、8）は、数えた相手だけを並べる**（`C3 BONDS TO C4A^a C2`。PART 1 の群、PART 2 の群、PART 0 の群のどれでも。最初の版は両方とも全部並べていたので、m = 3、8 の文が違っていた）。m = 13、14 は `NOT BONDED TO SUITABLE ATOM FOR AFIX` で相手の一覧が無い。
3. **H の群が PART 0 で、親が PART 0、相手が 2 つ以上の（0 でない）PART にあるとき、shelxl は BAD AFIX にしない。PART 0 の相手と、相手の PART の番号が一番小さい PART の相手を使う**。相手の距離（近い方ではなく）、ファイルの順（後ろにあっても）、PART の番号の大きさ（1 に限らず、2 と 3 なら 2）のどれとも関係なく、小さい番号の PART が選ばれる。**相手の PART に負のものがあるとき**: 正の PART が 1 つでもあれば、正の PART の一番小さいものだけを使い、負の PART の相手は数えない（PART −1 と 2 なら PART 2、1 と −2 なら PART 1。番号の絶対値の小さい方ではない。CH2、=CH2、CH3 で一致）。正の PART が無ければ（−1 と −2）、全部の結合を数える（CH2 に 3 つで BAD AFIX、CH3 に 2 つで BAD CONNECTIVITY）。PART n の群は、n の符号に依らず（−1 と 2、2 と −1、1 と −2、−1 と −2）、PART 0 と n の相手を数える。**どの m でも成り立った**（下の表: m = 1、2、3、4、8、9、13、14、16 の AFIX と、HFIX 13、23、33、43、93、163。HFIX 83 の H の位置は D-46 で比べないが、相手の数え方は同じ）。数えた相手が足りなければ（PART 0 の相手の無い CH2 など）、全部の PART の相手を数えれば足りる形でも shelxl は止まる。文言は 2 のとおり（負の PART の原子にも `^a`、`^b` が付く: PART −1 は `^a`。最初の版は付けていなかった）。HFIX 23 で H を作るときも H は PART 0、sof は親と同じ（11）になる。
4. H の PART と sof は、入力の H の行のとおり（`21`、`-21`、`10.5` も）。takanawa も同じ。
5. **`BIND m n`（PART の番号 2 つ）は、H の群が数える相手に、結ばれた PART の相手を足す**。`BIND 1 2` があれば、PART 1 の群は PART 0・1・2 の相手を数える（PART 2 の群も同じ）。PART 0 の群は、一番小さい PART（の相手）に結ばれた PART の相手を足す。(a) 親の相手が PART 1 と PART 2 の 1 つずつ（PART 0 の相手が無い）の CH2 は `BIND 1 2` があれば通り（2 つの群が同じ 2 つの相手を使い、H の位置は同じ）、無ければ BAD AFIX。(b) PART 0 の相手 + PART 1 + PART 2 の CH2 は `BIND 1 2` があれば 3 つで BAD AFIX。CH（AFIX 13）と芳香族の CH（43）も PART 2 の相手を数える。(c) **結びは三番目の PART を通って伝わらない**（`BIND 1 2` と `BIND 2 3` で PART 1 の群は PART 3 の相手を数えない。`BIND 1 3` なら数える）。(d) 親に相手のいない PART への BIND は何も変えない。(e) 符号: `BIND 1 2` は PART −1・−2 の群を結ばず、`BIND -1 -2` は PART −1・−2 を結び、`BIND -1 2` はどれも結ばない（H の相手の数え方。結合表の印字（`bond-table.md`）とは別の規則）。**この版の前、takanawa は PART の BIND を H の相手に使わず、(a) を BAD AFIX で止め、(b) を通した**（どちらも誤り）。

**m ごとの確かめ**（L.S. 0 と 6 または 12。H の位置・統計量・su が基準の内。△: 基準の外が R1(all) か GooF の最後の 1 桁だけ）。AFIX の n は 3（AFIX 13 = m 1。AFIX 133 は m 13、143 は m 14）。

| AFIX | PART n の群（2 つ、(1,2) と (2,1)） | PART 0 の群（相手が PART 1 と 2、(1,2) と (2,1)、番号の小さい方が遠い形を含む） | HFIX | 相手が足りない形の文 |
|---|---|---|---|---|
| 13（枝の付け根の CH） | 一致（△ R1(all) 1 桁 1 回） | 一致 | 一致 | `BAD AFIX  13` 同じ |
| 23（CH2） | 一致 | 一致 | 一致 | `BAD AFIX  23` 同じ |
| 43（芳香族 CH） | 一致 | 一致 | 一致 | `BAD AFIX  43` 同じ |
| 93（=CH2） | 一致（△ GooF 1 桁） | 一致（相手の PART 0 の原子が最近接でも、PART の小さい方の原子が使われる） | 一致 | — |
| 33（CH3） | 一致 | 一致 | 一致 | `BAD CONNECTIVITY…` 同じ（数えた相手だけ） |
| 133（CH3、座標つき） | 一致 | 一致 | — | 座標が無いと `NOT BONDED…` |
| 83（OH、座標つき） | 一致（△ wR2 1 桁） | 一致 | 位置は比べない（D-46） | `BAD CONNECTIVITY…`（座標が無いとき） |
| 143（OH、座標つき） | 一致 | 一致 | — | — |
| 163（アセチレンの CH） | 一致 | 一致 | 一致 | `BAD AFIX 163` 同じ |
| 137、147（ねじれ角を精密化、n = 7） | **一致しない** | **一致しない** | — | — |
| 混合: PART 1 が CH3（33）、PART 2 が CH2（23）と、PART の入れ替え | 一致 | — | — | — |
| 混合: CH3（137）+ CH2（23）と、その入れ替え | 4 つの配置（PART の番号 (1,2)、(2,1)）のうち 2 つが一致しない | — | — | — |

- **137・147（n = 7）は一致しなかった**。PART 1 と PART 2 の 2 つの群は、shelxl のパラメータが 1 つ少ない（ねじれ角が 1 つ。2 つの群のねじれ角は 1 つの親について 1 つのパラメータとして数えるらしい）。PART 0 の群 1 つだけでも、PART 0 の群と PART 1・PART 2 の相手の組で収束後（L.S. 12、40）の位置と R1 が違う形があった（PART 番号 (1,2) の CH3 で R1 の差 1e-4、(2,1) の far で R1 0.0628 と 0.0606、OH でも O の座標が 6e-6 違う）。CH3 137（PART 1）+ CH2 23（PART 2）は L.S. 25、40 でも位置が 0.02 Å 違う（takanawa の値は収束で安定、shelxl も別の安定した値）。137 を PART 1 と PART 2 に 1 つずつ置いた形（真のねじれ角 −40° と −30°、出発は 8° ずれ）は、takanawa は −39.5° と −30.6° に着き、shelxl は L.S. 12 と 40 で −36.9°・−32.0° と −37.3°・−31.8° に着く（2 つのねじれ角の差が出発の 10° でも真の差でもなく、共通のずれでもない）。同じ配置の PART 0 の 1 つの群（相手が 1 つの PART）、親の相手が 1 つの PART だけの形は一致する。原因は調べていない（2 つの 137 のパラメータの数の差は、ねじれ角が親ごとに 1 つという見方と合うが、確かめていない）。**製品は、n = 7、8 の群が、親が 2 つ以上の PART の原子に結合するとき、名指しで止める**。
- 座標つきの AFIX 83、137、147 が、親に 2 つの結合（PART の有無に依らない）を持つ形は、**shelxl は止まらず、takanawa は `BAD CONNECTIVITY…`/`NOT BONDED…` で止まる**（今までの検査。座標が 0 の H では shelxl も同じ文で止まる）。PART に関わらない既存の差で、止まるので黙って通らない。残る疑問に書いた。
- shelxl は、数えない相手がある群で、`** Warning: Bond(s) to C4A^a ignored in idealizing H-atoms attached to C3 **` を出す（AFIX 93 で PART 0 の原子が近いとき）。takanawa は出さない（.lst と端末の警告の行。表示だけ）。

**製品の扱い**（`shelx/hydrogens.py`、`shelx/bonds.py`）:

- 1 と 3 と 5 は `bonds.allowed_parts(part, 親の相手の PART, links)` が決める（PART n なら {0, n}、PART 0 で 2 つ以上の PART に結合していれば {0, 正の PART の一番小さいもの}（正の PART が無ければ全部）、それに BIND の相手を足す。`links` は `BIND m n`（正の数 2 つ）の組）。`HeavyAtoms.neighbours(親, m, part)` が使い、`check_riding_groups` の数え方、`build` の rigid 群の参照、`_canonical_order`、OH の位置、CH3 の回転の探索（`torsion.py`）が同じ値を使う。`part` を渡さなければ全部の結合。
- smtbx は、群の H の conformer の番号に従って、conformer 0 の相手と同じ conformer の相手を数える（H の conformer が 0 なら全部）。PART n の群はそのまま合う。**PART 0 の群は、H の conformer を一番小さい PART にして**（`model.riding_conformers`、`bonds.indices_for_riding`）、同じ数え方にする。BIND が相手を足す群は、足した PART が親の相手の PART の全部を含めば conformer 0（全部を数える）、含まなければ smtbx で表せないので止める。
- `prune` は群ごとに（上の規則の PART で選んだ）結合を数え、**どの群も数えない結合だけ**を表から消す。群が数えない PART の結合には触らない（`remove_bond` は両方の原子から結合を外すので、別の PART の C の群が使う結合を消してしまう）。ほかの PART の相手が 0.3 Å 以上遠い形（1.90 Å）が、PART を渡さない `prune` を落とす（最初の版の試験は結合がどれも 1.52 Å で、PART を渡さなくても通った）。
- 2 は `BAD AFIX` の文の相手の一覧（`HeavyAtoms.listed`）を、数える相手に、数えない PART の結合を全部足して距離の順に並べたものにした。`BAD CONNECTIVITY OR GEOMETRY FOR AFIX` は数えた相手だけ。
- **止める形**（`policy.Refused`、`hydrogens._counting`）: 親が 2 つ以上の PART の原子に結合する（BIND が PART を足す場合もある）とき、(i) AFIX が表の（m = 1、2、3、4、8、9、13、14、16、n = 3）以外の群（n = 7、8 の 137、147 や、m = 15、n = 0、1、2、4 など）は、PART n の群なら止め、PART 0 の群は「全部で数えた相手」と「規則 3 で数えた相手」が違うときに止める。同じとき（遠い金属が乱れた Cp の環の C など、数える相手が変わらない形）は今までどおり通す。(ii) 親の相手の PART か群が負の PART で、かつ関係する BIND がある形、(iii) BIND が足した PART が親の相手の PART の全部を含まない形、(iv) 親の相手に PART n と PART −n（同じ番号）が両方ある形（比べていない）。

### 2.1.1 PART 0 の群の以前の版との違い

今までの版（第 1 版を含む）は、PART 0 の群が数が合えば全部の PART の相手で H を置いた。変わる形（`packaging/changes.md` の Corrected）: 親が PART 1 と PART 2 の相手 1 つずつ（PART 0 の相手なし）の AFIX 43 の H は、今までは 2 つの間に置き、shelxl は BAD AFIX。PART 0 の相手 + PART 1 + PART 2 の CH（13）、CH2（23）は、今までは 3 つで BAD AFIX か通る形だったが、shelxl は PART 0 と一番小さい PART の 2 つを数える。同じ形で、`AFIX 93`（相手が PART 1 と 2）の H は、今までは近い方の PART の相手に付いたが、shelxl は番号の小さい PART の相手に付ける。

### 2.2 ISOR と特殊位置（#3）

二回軸の上に、等方性・異方性の原子を PART 0、1、2、3、7 に置いた合成（C2、sof 0.5 と 0.25）で、ISOR を 1 原子ずつ付けて L.S. 0 と L.S. 5 を比べた。

- **等方性の原子の ISOR は restraint を作らない**（行は 0）。PART、特殊位置か否かに依らない。takanawa も 0 行。実装のとき、鏡面と対称心（P-1 の 8 つの中心のうち 4 つ）の等方性の原子（PART 7、1、2、3）でも、L.S. 5 の restraint の数・統計量・パラメータが shelxl と一致することを確かめた。
- 異方性の原子は 6 行（U23 と U12 の 0 も数える）。PART 1、2、3、7 のどれでも、shelxl と takanawa（ISOR の特殊位置の検査を外した形）で restraint の数・統計量・パラメータが L.S. 5 で一致した。基準の外は極性方向（y）の su の 3 % 前後 2 項目だけ（I-9 の範囲）。
- 製品: 等方性の原子は検査の前で通す。異方性の原子は、PART 0 の二回軸・対称心・鏡面・四回軸、または二回軸の**正の** PART（番号に依らない）を通す。鏡面・対称心・四回軸の PART n は確かめていないので、今までどおり原子の名前を挙げて止める。負の PART は、特殊位置の上では build が先に止める（`takanawa does not support a negative PART atom exactly on a special position`）ので、ここには来ないが、来ても止まるようにした。

### 2.3 SHEL の限界の順と、反射が 0 になる形（#4）

`SHEL a b` の 2 つの数は、順を入れ替えても同じ（`SHEL 999 0.9` と `SHEL 0.9 999`、`SHEL 4 1.0` と `SHEL 1.0 4` で、shelxl の `Data: n unique, m suppressed` が同じ）。小さい方が高分解能の限界、大きい方が低分解能の限界。takanawa は `(d_max, d_min)` の順だけ読み、逆に書くと反射が 0 になった。

- 数が 1 つ（`SHEL 0.9`）は、どちらも `** WRONG NUMBER OF NUMERICAL PARAMETERS **`。
- **反射が 0 になる形は、shelxl は `** NO REFLECTION DATA **` で止まる**。2 つが同じ（`SHEL 0.9 0.9`）、限界の間に反射が無い（どちらの順でも）、`OMIT 0 1` のように OMIT の 2θ の限界が全部を外す、`OMIT h k l` が唯一の反射のクラスを外す、消滅則が全部を外す、の 5 つで同じ（HKLF 4）。HKLF 5 でも同じ（限界、OMIT の限界、OMIT h k l、消滅則）。takanawa は `IndexError`（HKLF 4）、`ValueError`・`RuntimeError`（HKLF 5）で落ちていた。
- 製品: `insfile` が 2 つの限界を（大きい方、小さい方）で持つ。`reflections.prepare` と `hklf5.prepare` は、限界・OMIT・消滅則を全部かけたあとに 0 なら、空のファイルと同じ `NoData` を出す。どちらも name.fcf は古いまま、name.res は空。
- 残る差（表示だけ）: shelxl は、反射を読んだあとなので、`NO REFLECTION DATA` の前に `Reflections outside SHEL resolution limits rejected`・`Reflections read, of which n rejected`・指数の範囲・`Systematic absence violations` の行を .lst に書く。takanawa は書かない（`NO REFLECTION DATA` の行だけ）。HKLF 5 では、shelxl の標準出力に `MERG code changed to 0 …` の行が先にあるが takanawa には無い（空のファイルの HKLF 5 と同じ。.lst には出る）。記録して先へ進む。

### 2.4 SWAT と SAME・自由変数・AFIX 13 と 33（#2）

1. 合成の鎖（P-1）に SWAT を付け、データにも溶媒の項（A² を掛ける）を入れて、L.S. 10 で g と U を精密化した。次の 5 入力すべてで、R1・wR2・GooF・パラメータ数・restraint の数、g と U とその su、FVAR とその su が shelxl と一致し、基準の外は 0 項目: (a) SWAT だけ、(b) PART と占有率の自由変数、(c) (b) に SAME、(d) AFIX 13 の CH と、隣の C に付く AFIX 33 の CH3、(e) (b)(c)(d) をすべて。
2. 実際の入力（2530726）に SWAT の初期値を変えて（真の値の 3 分の 2 前後から）L.S. 6 まで回した比べでも、SWAT の g と U の su と値、FVAR は基準の中だった。SWAT の項目で外れたものは無い。
3. したがって、この組（SAME・複数の FVAR・AFIX 13 と 33）に対して SWAT の経路は EXTI の経路（`plain_path`）と同じに扱ってよい。

**製品の `plain_path` が外す検査を 1 つずつ見た**（`policy._check_correction`。SWAT は `plain_path=not is_hklf5(ins)`）:

| EXTI の `plain_path` が外すもの | SWAT | 理由 |
|---|---|---|
| SAME | 外した（受け付ける） | (c)(e) と 2530726 で比べた |
| 占有率の自由変数（FVAR の 2 番以降）| 外した（受け付ける） | (b)(c)(e) と 2530726。座標と U の自由変数は今までどおり止める |
| AFIX 13 と 33 の併用 | 外した（受け付ける） | (d)(e) と 2530726 |
| SUMP | **止めたまま** | SUMP の番号の数え方に SWAT の g と U が入る（`swat.md`）。比べていない |
| EXYZ | **止めたまま** | 比べていない |
| 表にない AFIX・HFIX の形（`AFIX 93`、原子名が 2 つの `HFIX 43` など） | **止めたまま**（`not_plain` の `codes`） | SWAT で比べたのは `swat.md` の表の形だけ |
| AFIX 13 と 83・147・163 の併用 | **止めたまま**（`pairs`） | 比べていない |

**restraint の目標の自由変数と使われない FVAR（第 2 版）**。SWAT のあるチェーン（`variant="two"`、SAME なし）に、`DFIX 31 0.02 C4A C5A C4B C5B`（FVAR 3 = 1.50 が距離）、`DANG 41 0.04 C3 C5A C3 C5B`（FVAR 3 と 4）、何も使わない FVAR 3 を足して L.S. 10 で比べた。3 入力とも g・U・su を含めて基準の外は 0（SWAT なしでも同じ）。`policy` はこの 3 つを止めていない（目標の自由変数は restraint の側の検査、使われない FVAR は `plain_path` で通る）ので、今まで比べずに通していた形を、比べて通す形にした。`CHIV 31 0.1 C6`（目標が自由変数）は SWAT の有無に依らず `Unverified CHIV free-variable target` で止まる（変えない）。`SUMP` は止めたまま（番号に g と U が入る）。

SWAT と EXTI の同時、SWAT と HKLF 5・双晶、`XNPD`・`CGLS`、一部だけ固定の U と座標、L.S. 0 の osf が 1 の形は、今までどおり止まる。

### 2.5 共有結合半径と結合表（2530724 の restraint の数）

L.S. 0（`MORE 3` で全行を出した）の restraint の数を命令ごとに比べると、一致しないのは RIGU だけで、takanawa が少なかった（ほかの命令と Summary の列は一致）。RIGU の行を（成分、原子の組）で突き合わせると、shelxl だけにある行は、Zn と配位原子（N・O・C）の組 1,2 と、Zn を通る 1,3 の組。**組ごとに、shelxl は結合とし takanawa はしない**ものがある。

- shelxl は `.lst` に「Covalent radii and connectivity table」として、その入力の元素の共有結合半径を印字する。takanawa の半径は cctbx（Cordero et al. 2008）の値で、印字される値と違う元素がある。結合の基準は半径の和 + 0.5 Å（`bond-table.md`）なので、基準の近くにある Zn と O・N・C の接触が、shelxl では結合、takanawa では結合でなくなることがある。
- shelxl の印字の半径に差し替える仮の直しで、RIGU の組が shelxl と全部一致し（行の突き合わせで差 0）、restraint の数が全部の命令で一致した。
- 規則 D-81（`|ΔZ| ≥ 8` の組は zz を数えない）は、Zn と N・O・C の組、S と C の組（1,2 と 1,3）でも shelxl に合った（突き合わせで、zz の過不足は無い）。
- 影響は RIGU だけではない。結合表は DELU・SIMU（結合の組）、SAME・SADI の 1,2・1,3 の組、BOND・CONN の表、`.lst` の結合表、riding の H の相手の数え方に使われる。今の入力では、RIGU のほかの命令の数は一致していたが、金属の接触（配位の長い結合）がある入力では、DELU・SAME・結合表も同じ形で違いうる。
- **製品は変えない**（D-22 で、半径の差から出る結合表の差は受け入れると決めてある。shelxl の内部の表の値は、AGENTS.md の約束事で、文書にもコードにも写さない）。配位の長い結合のある入力では、RIGU の行の数（とその su、Restrained GooF の第 3 位）が shelxl と違いうる、と記録する。

### 2.6 そのほか

- **shelxl の `-b`**: 全行列の精密化でパラメータが `-b` の既定（3000）を超えると、shelxl は `** ARRAYS TOO SMALL - INCREASE -b **` で L.S. 1 以上を始めない。2530724 はパラメータが数千あり、`-b7000` で回った。takanawa は `-b` を受け付けて無視するので、takanawa 側は何もしなくてよい。`takanawa.dev.compare` と `takanawa.dev.shelxl.run` は `-b` を渡せない（比べ合わせの道具）。
- **restraint の数のサイクル間の 1**: shelxl の restraint の数は、polar な空間群で L.S. 1 から 1 増え（原点の固定、I-9）、2530724 ではさらにサイクルの途中で 1 変わることがあった（動いた原子の結合が変わる。`hfix.md` の「連結が変わる BAD AFIX」と同じ類）。最後のサイクルでは takanawa と一致した。
- **FVAR の第 5 位**: 2530726 の L.S. 0 の .res で、占有率に使う自由変数の 1 つが入力と第 5 位で 1 違った（入力の 5 桁の値を、takanawa が 4 桁に丸めた値で書く。その占有率を使う原子の占有率も同じ丸め）。一般位置の原子が基準なので特殊位置の丸めではない。原因は未調査で、Fc への影響は 1e-5 の桁。L.S. 1 以上では精密化で動くので比べに出ない。
- **統計量の最後の桁**: どちらの入力も、wR2・GooF・Restrained GooF が shelxl と最後の桁 1 つ違うことがある。R1 と restraint の数は一致する。LIST 6 の Fo²（と σ）が全反射で同じ比だけ違うので、最終の統計量に使う 1 回の尺度（D-133）が shelxl とごくわずか（1 万分の 1 以下）違うことに由来すると見える。SWAT の有無、restraint の有無には依らず、原因は未調査（`ls0-and-sigma0.md` と同じ類。受け入れる範囲の記録）。
- **精密化の比べで残った差**（上の直しをすべて入れた L.S. 3 の比べ。値は書かない）: 極性方向以外も含む su の数 %（I-9・I-22 の類）、CH3 の H の名前の並び（`AFIX 137` の群。`hfix.md` の既知の差）、収束していない道での H の位置（数 mÅ）。どれもこの 2 つの入力で新しく出た類ではない。

## 3. 速さと記憶

ほかの作業が動いていたので、速さの結論は出さない。時間とメモリの実測は作業の報告（git の外）に書いた。takanawa の最大の常駐メモリは大きい方の入力でも数 GB。shelxl は L.S. 0 が数秒、L.S. 1 以上は大きい方で 1 サイクル数分（`-t1`）。

## 4. 各入力の比べ

**調べのとき**（4 つの直しと半径の差し替えを入れた形。L.S. 0〜3）:

| 入力 | L.S. | R1 | wR2・GooF・Restrained GooF | restraint の数 | パラメータ | 外れた項目 |
|---|---|---|---|---|---|---|
| 2530726 | 0、3、6 | 一致 | 最後の桁 1 つ違う | 一致 | 一致 | 統計量の最後の桁だけ |
| 2530724 | 0、1、3 | 一致 | 最後の桁 1 つ違う | 半径を直す前は RIGU が少ない。直すと一致 | 一致 | su の数 %、H の位置、CH3 の H の名前、収束していない道の差 |

**製品**（何も外さず、`x.ins`（ACTA だけ外したもの）を L.S. 0 で回し、shelxl の前の出力と比べた）: 2 つとも最後まで通る。統計量・restraint の数・パラメータの数は調べのときの takanawa の出力と同じ（.res は日時の行以外が同じ、.lst も同じ）。shelxl との差も調べのときと同じ: 2530726 は restraint の数まで一致（`BIND` の鎖の規則も入った形）、2530724 は RIGU の行が少ない（§2.5。半径の差を受け入れた形）で、wR2・GooF・Restrained GooF は最後の桁 1 つ違う。riding の H の位置は shelxl との差が 1e-4 Å 未満（2 つの入力の全 H）、重い原子は 0。

**合成の入力**（`tests/shelxl/test_cif_inputs.py`、2 つの CCDC の入力は使わない）:

| 直し | 入力 | 結果 |
|---|---|---|
| A | 鎖（P-1）に `SHEL 1.0 999`、`SHEL 999 1.0`、`SHEL 3.0 1.5`、`SHEL 1.5 3.0`、L.S. 0 | 基準の外は 0、反射数が一致 |
| A | 反射が 0 になる 5 つの形（HKLF 4）と 4 つの形（HKLF 5） | `** NO REFLECTION DATA **`、name.fcf は古いまま、name.res は空、shelxl と同じ |
| B | 二回軸（C2）に、PART 0・1・7 と PART 1・2・3 の等方性の原子と異方性の原子、L.S. 5 | restraint の数・統計量・パラメータが一致。基準の外は極性方向の su だけ（2 項目まで） |
| B | 鏡面（Pm）と対称心（P-1）に等方性の原子（PART 7・1・2・3）、L.S. 5 | restraint の数・統計量が一致。基準の外は Pm の極性方向（x、z）の su だけ |
| C | 鎖に SWAT（5 入力: §2.4 の (a)〜(e)）、L.S. 10 | 基準の外は 0（g と U と su を含む） |
| D | PART 0 の親に PART (1, 2)、(1, 3)、(−1, −2)、順を入れ替えた形、PART 1 だけの形、L.S. 0 と 6 | 基準の外は 0（H の位置を含む） |
| D | 相手が多すぎる形の BAD AFIX の文（ほかの PART の相手が 1.40、1.52、1.95 Å） | shelxl と同じ（`C3 BONDS TO CX C2 C4A^a C4B^b`、1.40 Å では `C4B^b` が先頭） |
| D | PART 0 の群で相手が 2 つの PART にある形（AFIX 23 と HFIX 23） | 基準の外は 0（L.S. 0 と 6。PART 0 と一番小さい PART の相手を数える。第 2 版） |
| D | 相手の結合が 1.90 Å（0.3 Å 以上遠い）の PART 2 の群、L.S. 0 と 6 | 基準の外は 0。PART を渡さない `prune` は smtbx が `bad connectivity` で止まる |
| E | AFIX の m = 1、2、3、4、8、9、13、14、16（n = 3）、PART n の群（(1,2)、(2,1)）、L.S. 0 と 6 | 基準の外は 0（R1(all) 1 桁を除く、§2.1 の表） |
| E | 同じ m の PART 0 の群、L.S. 0 と 6、HFIX（13、23、33、43、93、163） | 基準の外は 0 |
| E | 相手が足りない形の文（13、23、43、163、33） | 同じ（BAD CONNECTIVITY は数えた相手だけ） |
| E | `BIND 1 2` ほか（CH2、CH、43、93 の通る形 4、伝わらない・相手のいない PART 3、止まる形 6） | 通る形は基準の外が 0、止まる形は文が同じ |
| E | 137・147、BIND が足りないほど PART を足す形、負の PART の BIND | shelxl は止まらない。takanawa は名指しで止める |
| C | SWAT と DFIX 31・DANG 41 の目標が自由変数、使われない FVAR、L.S. 10 | 基準の外は 0（g と U と su を含む） |

## 5. 直す所の一覧（済み）

| # | 直す所 | 変えたファイル | 規則 | 状態 |
|---|---|---|---|---|
| A | SHEL の限界の順、反射が 0 になるときの文言 | `shelx/insfile.py`、`reflections.py`、`hklf5.py` | 小さい方を d_min、大きい方を d_max。0 反射は `NO REFLECTION DATA` | 済み |
| B | ISOR の特殊位置の検査を広げる | `restraints.py` | 等方性の原子は通す（0 行）。異方性は二回軸なら正の PART の番号に依らない | 済み |
| C | SWAT を EXTI と同じ `plain_path` に | `shelx/policy.py` | `plain_path=not is_hklf5(ins)`、SUMP・EXYZ・表にない AFIX/HFIX・13 と 83/147/163 の併用は止めたまま | 済み |
| D | PART を見た riding の H の相手の数え方（第 2 版: PART 0 の群、BIND、AFIX の m ごと、止める形） | `shelx/hydrogens.py`、`shelx/bonds.py`、`shelx/build.py`、`shelx/model.py`、`torsion.py` | §2.1 の 1〜5 | 済み |
| F | SWAT と restraint の目標の自由変数・使われない FVAR | — （`policy` は変えない。試験を足した） | §2.4 | 済み |
| E | 結合表の共有結合半径 | — | D-22 で差を受け入れる | 変えない（§2.5） |

D の注意（直し方）: `prune` は群ごとに数え、どの群も数えない結合だけを消す。別の PART の C が自分の群で使う結合は、ほかの PART の群が数えなくても残す。

## 6. 残る疑問

- LIST 6 の Fo² が全反射で同じ比だけ違う原因（D-133 の尺度の細部）。
- shelxl が H の群を PART 0 に置いたとき、相手に PART の番号が一番小さいものを選ぶ理由（番号 1 の特別扱いではなく、番号の小ささ）。規則は m = 1、2、3、4、8、9、13、14、16（n = 3）で確かめた（§2.1）。
- **ねじれ角を精密化する群（AFIX 137、147）**: 親が 2 つ以上の PART の原子に結合するとき、shelxl のパラメータの数、収束後の位置、R1 が takanawa と違う形がある（§2.1）。原因は調べていない（名指しで止めた）。
- **座標つきの AFIX 83、137、147 で親の結合が 2 つ**: shelxl は止まらず、takanawa は `BAD CONNECTIVITY OR GEOMETRY FOR AFIX` か `NOT BONDED TO SUITABLE ATOM FOR AFIX` で止まる（PART と無関係な既存の差。shelxl が H のどの相手を使うか比べていない）。
- 親が 3 つ以上の PART に結合し、BIND が足す PART が親の相手の PART の一部だけの形（例: PART 1・2・3 に結合し `BIND 1 2`）は、shelxl は通すが smtbx の conformer で表せないので止める。負の PART の BIND（`BIND -1 -2`）も同じ。
- shelxl の `Bond(s) to … ignored in idealizing H-atoms attached to …` の警告（数えない相手がある群）を takanawa が書かない（表示だけ）。
- 2530724 の CH3 の H の名前の並びと収束した後の su の差（I-9・I-22）。収束まで回していない。
- 反射が 0 になって止まるときの .lst の行（§2.3）の、shelxl との差（表示だけ）。
