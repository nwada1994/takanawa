# CCDC 2530724・2530726 の .res を通す（cif-inputs）

2026-12-21 に調べ（ブランチ `inv/cif-inputs`、`feat/same-parts` の 750bda2 から。確かめのために `src/` を仮に変えた `trial:` のコミットは main に入れない）、2026-12-22 に製品に入れた（`feat/cif-inputs`）。同日、レビューの指摘（比べていない形を黙って通している所）を直した第 2 版で、AFIX の m ごと、PART 0 の群、BIND、SWAT と restraint の目標の自由変数を比べ（§2.1、§2.4）、比べていない形は名指しで止めるようにした。2 回目のレビューの指摘を直した第 3 版で、「数えない相手があるか」で止める形を決め直し（§2.1.2）、n = 4、7、8 の群、2 つの群が別々に数える PART 0 の相手（§2.1.3）、X の置換基の PART（§2.1.4）を比べた。4 回目のレビューの指摘を直した第 5 版で、X の置換基の選び方（P と X の一直線に近い置換基、特殊位置の X、X が対称の写し。§2.1.4）と、PART n の群が PART −n の相手を数えないこと（§2.1）を比べた。5 回目のレビューの指摘を直した第 6 版で、n の違い（0、1、2、7、8）と座標 0 の AFIX 37・38 の回る群（§2.1.4）を、6 回目の指摘を直した第 7 版で、サイクルの途中で置換基が全部一直線になる形（§2.1.4）、座標が一部だけの n = 4、7、8 の群の拒否（`hfix.md` §3）、HFIX 13n・14n で X が親自身の写しの形（§2.1.4）を調べた。SHELXL 2025/1、`-t1`、`SHELXL_MEM` は大きい入力で 12g、小さい合成で 2g。

入力は 2 つの CIF にあった .res（ACTA だけ外した）と .hkl。どちらも Zn の結晶スポンジ（C2、ゲストの乱れ、多くの restraint）で、パラメータは数千、反射は 10 万前後。CCDC のデータから出した値（原子の数、restraint の数、R 値、座標、距離など）は書かない。規則は、数原子の合成の入力を shelxl と takanawa に回して確かめたもの。合成の入力は `tests/shelxl/test_cif_inputs.py` に作り方ごとある（CCDC のデータは使わない）。

## 1. takanawa が止まっていた所と、どう直したか

L.S. 0 が最後まで通るまで、止まった検査を 1 つずつ仮に外した。行番号は 750bda2 のもの。

| # | 入力 | 場所 | 文 | 入力の形 | 検査がある理由 | どう直したか |
|---|---|---|---|---|---|---|
| 1 | 2530724、2530726 | `shelx/hydrogens.py:164`（`found`）、`:188`（`wrong = len(nb) not in need`）、`:193`（BAD AFIX を出す）。数える元は `HeavyAtoms.neighbours`（`:76`–`:94`）と `shelx/bonds.py` の `prune`（`:77`–`:125`） | `BAD AFIX  23  CONNECTIVITY OR PART NUMBERS: <親> BONDS TO <相手 3 つ>` | AFIX 23（CH2）。親は PART 0。H は PART n と PART m（n≠m、どちらも 0 でない）に 2 つずつ、親の相手は PART 0 の C と PART n の C と PART m の C。結合はふつうの C–C。対称像の相手を含む | `hfix.md` §3 と `bonds.py` の docstring（CH2 は結合が 2 つ）。PART の違う相手も数えていた。spec §5 の PART の行は「riding の H の相手を決める」と書くだけで、数え方の規則は無い | PART n（≠ 0）の H の群は、親の結合のうち PART 0 と PART n の原子へのものだけを数える（`HeavyAtoms.neighbours(…, part)`、`prune` は群ごと）。`BAD AFIX` の文の相手は PART で選ばず全部（第 2 版: `BAD CONNECTIVITY…` は数えた相手だけ）。PART 0 の H の群で相手が 2 つ以上の PART にあるときは、PART 0 と一番小さい PART の相手を数える（第 2 版。最初の版は「まだ確かめていない」で止めていた）。AFIX の m ごと、BIND は §2.1 |
| 2 | 2530726 | `shelx/policy.py:565`（`_check_swat`）から `_check_correction` の `:611`、`:637`、`:645` | `SWAT with SAME is not verified yet`（SAME の行ごと）、`SWAT with AFIX 13 and AFIX/HFIX 33/83/147/163 is not verified yet`、`SWAT with free variables is not verified yet` | SWAT g U。FVAR が複数（PART の占有率）。SAME が多数。AFIX 13 と AFIX 33 が同じ入力にある | D-104、`swat.md`（確かめた形だけ受け付ける、D-13）。EXTI は同じ検査に `plain_path=True` を渡して外した（`sponge-combinations.md` C）が、SWAT は渡していない | `plain_path=not is_hklf5(ins)`（HKLF 4 のデータ）。SAME、占有率の自由変数（PART）、AFIX 13 と 33 の併用は受け付ける。SUMP、EXYZ、表にない AFIX・HFIX、AFIX 13 と 83・147・163 の併用は止めたまま（§2.4） |
| 3 | 2530726 | `restraints.py:537`、`:552`–`:555`（ISOR の特殊位置） | `Unverified ISOR special position for <原子>` | ISOR の原子。等方性で二回軸の上、PART n（0 でない）、占有率が 1 より小さい | D-97、`special-restraints.md`（二回軸・鏡面・対称心の PART 0 と、二回軸の PART 1 だけ確かめた） | 等方性の原子は（行が無いので）どの特殊位置・どの PART でも通す。異方性は、二回軸なら正の PART の番号に依らず通す。鏡面・対称心・四回軸の PART n と負の PART は名前を挙げて止める。SIMU・DELU・RIGU は変えない |
| 4 | 2530726 | `reflections.py:315`（`d_max, d_min = options.shel`）、`shelx/insfile.py:814` | `** IndexError: index 0 out-of-bounds in add.reduceat [0, 0) **`（マージの前に反射が 0 になる） | `SHEL` の 2 つの限界が小さい方（高分解能の限界）から先に書いてある | spec §5 の SHEL の行（解像度で外す）。限界を (低分解能, 高分解能) の順と決めていた | 2 つの限界はどちらの順でもよい（`insfile` が大きい方を低分解能の限界として持つ）。SHEL・OMIT・消滅則で反射が 0 になったら、HKLF 4 も 5 も `** NO REFLECTION DATA **` で止まる（§2.3） |

- #1 は 2 つの入力の両方にある（形は同じ）。2530726 では #3 の次に出る（#3 は model を作る途中の restraint の検査、#1 は H の検査）。#1 を仮に直すと 2530724 は L.S. 0 を最後まで通り、2530726 は #2、#3 を外したあとで #4 に当たる。#4 を直すと最後まで通る。
- 止まる所はこの 4 つで全部。上の 4 つを外した状態で、2530726 は L.S. 0、3、6、2530724 は L.S. 0、1、3 まで回った。そのあとのサイクルで新しく止まる所は無かった。
- 2530724 は policy の検査（`takanawa.shelx.policy`）は通る。2530726 の policy が出すのは #2（3 種類）だけだった。
- 2530726 の `BIND`（PART の番号の組が何本か）、`FREE`、負の PART（多数の原子）、AFIX 13・23・33・43、SIMU・RIGU・ISOR・DFIX・SAME は、ほかに止めるものが無かった。`BIND m n` が 2 本以上のときの分け方は `feat/same-parts` で直した（`same.md`）。この入力の restraint の数は、L.S. 0 でも途中のサイクルでも shelxl と一致した。
- 仮に直した #1 の途中に、`prune` が別の PART の相手の結合まで外して smtbx が `InvalidConstraint: ... bad connectivity` を出す形があった（別の PART の H だけが親に付く入力。「親の PART の違う相手を外す」直し方をしたとき）。直し方への注意（§5）で、製品の `prune` は別の PART の結合に触らない。

## 2. shelxl の規則

### 2.1 riding の H の相手と PART（#1）

合成の鎖（P-1、`C1 – C2 – C3(CH2) – C4A – C5A`、`C3 – C4B – C5B`、C3 は PART 0、C4A と C5A は PART 1、C4B と C5B は PART 2、H は座標 0 の AFIX 23）で、L.S. 0 の H の位置と統計量（R1・wR2・GooF）を shelxl と takanawa で比べた。2026-12-22 の第 2 版で、AFIX の m ごと（下の表）、PART 0 の群、HFIX、`BIND m n` に広げた。親の相手は、数原子の合成（親 P の PART 0、周りに PART 0・1・2 の原子 1〜4 個、各原子に後続の原子 1 つ。`tests/shelxl/test_cif_inputs.py` の `rig`）で確かめた。

1. **H の群が PART n（n≠0）にあるとき、親の相手として数えるのは PART 0 と PART n の原子だけ**。ほかの PART の相手は、距離が同じでも数えない。親が PART 0 で、PART 1 と PART 2 に H の群が 1 つずつあれば、それぞれが自分の PART の相手と PART 0 の相手を使う。H の位置は shelxl と 0.0000 Å（5 桁）で一致、R1・wR2・GooF も一致した。H の群が PART 1 だけにあって、PART 2 の C が別に H を持つ形も通る。**PART n の群は、PART −n（同じ番号の負の PART）の相手を数えない（PART −n の群も PART n の相手を数えない）**: 親の相手が C2（PART 0）と C4B（PART −1）で AFIX 23、13 が PART 1 なら shelxl は `BAD AFIX  23`（C4B は数えない。文は両方の相手を並べる）、CH3 は `C3 NOT BONDED TO SUITABLE ATOM FOR AFIX`（親の名前。数える相手が無い）、=CH2（93）は C2 だけ数えて通る。PART 2 と −2、−1 と 1 の群でも同じ（第 5 版。それまで takanawa は `PART n` に `−n` を数えていた）。**m ごとの確かめは下の表**（m = 1、2、3、4、8、9、13、14、16。PART の番号は (1, 2) と (2, 1)）。
2. 数えた相手が多すぎ・少なすぎれば shelxl は止まる。**文言の相手の一覧は、`BAD AFIX`（m = 1、2、4、9、15、16）では PART で選ばず、親の結合を距離の順にすべて並べる**（`C3 BONDS TO CX C2 C4A^a C4B^b`。H の群は PART 1 で、C4B は PART 2）。ほかの PART の相手は、数える相手より 0.3 Å 以上遠く（1.95 Å で、数える相手は 1.52 Å）ても名前に出る。距離が近ければ（1.40 Å）先頭に出る。**`BAD CONNECTIVITY OR GEOMETRY FOR AFIX`（m = 3、8）は、数えた相手だけを並べる**（`C3 BONDS TO C4A^a C2`。PART 1 の群、PART 2 の群、PART 0 の群のどれでも。最初の版は両方とも全部並べていたので、m = 3、8 の文が違っていた）。m = 13、14 は `NOT BONDED TO SUITABLE ATOM FOR AFIX` で相手の一覧が無い。
3. **H の群が PART 0 で、親が PART 0、相手が 2 つ以上の（0 でない）PART にあるとき、shelxl は BAD AFIX にしない。PART 0 の相手と、相手の PART の番号が一番小さい PART の相手を使う**。相手の距離（近い方ではなく）、ファイルの順（後ろにあっても）、PART の番号の大きさ（1 に限らず、2 と 3 なら 2）のどれとも関係なく、小さい番号の PART が選ばれる。**相手の PART に負のものがあるとき**: 正の PART が 1 つでもあれば、正の PART の一番小さいものだけを使い、負の PART の相手は数えない（PART −1 と 2 なら PART 2、1 と −2 なら PART 1。番号の絶対値の小さい方ではない。CH2、=CH2、CH3 で一致）。正の PART が無ければ（−1 と −2）、全部の結合を数える（CH2 に 3 つで BAD AFIX、CH3 に 2 つで BAD CONNECTIVITY）。PART n の群は、n の符号に依らず（−1 と 2、2 と −1、1 と −2、−1 と −2）、PART 0 と n の相手を数える。**どの m でも成り立った**（下の表: m = 1、2、3、4、8、9、13、14、16 の AFIX と、HFIX 13、23、33、43、93、163。HFIX 83 の H の位置は D-46 で比べないが、相手の数え方は同じ）。数えた相手が足りなければ（PART 0 の相手の無い CH2 など）、全部の PART の相手を数えれば足りる形でも shelxl は止まる。文言は 2 のとおり（負の PART の原子にも `^a`、`^b` が付く: PART −1 は `^a`。最初の版は付けていなかった）。HFIX 23 で H を作るときも H は PART 0、sof は親と同じ（11）になる。
4. H の PART と sof は、入力の H の行のとおり（`21`、`-21`、`10.5` も）。takanawa も同じ。
5. **`BIND m n`（PART の番号 2 つ）は、H の群が数える相手に、結ばれた PART の相手を足す**。`BIND 1 2` があれば、PART 1 の群は PART 0・1・2 の相手を数える（PART 2 の群も同じ）。PART 0 の群は、一番小さい PART（の相手）に結ばれた PART の相手を足す。(a) 親の相手が PART 1 と PART 2 の 1 つずつ（PART 0 の相手が無い）の CH2 は `BIND 1 2` があれば通り（2 つの群が同じ 2 つの相手を使い、H の位置は同じ）、無ければ BAD AFIX。(b) PART 0 の相手 + PART 1 + PART 2 の CH2 は `BIND 1 2` があれば 3 つで BAD AFIX。CH（AFIX 13）と芳香族の CH（43）も PART 2 の相手を数える。(c) **結びは三番目の PART を通って伝わらない**（`BIND 1 2` と `BIND 2 3` で PART 1 の群は PART 3 の相手を数えない。`BIND 1 3` なら数える）。(d) 親に相手のいない PART への BIND は何も変えない。(e) 符号: `BIND 1 2` は PART −1・−2 の群を結ばず、`BIND -1 -2` は PART −1・−2 を結び、`BIND -1 2` はどれも結ばない（H の相手の数え方。結合表の印字（`bond-table.md`）とは別の規則）。**この版の前、takanawa は PART の BIND を H の相手に使わず、(a) を BAD AFIX で止め、(b) を通した**（どちらも誤り）。

**m ごとの確かめ**（L.S. 0 と 6 または 12。H の位置・統計量・su が基準の内。△: 基準の外が R1(all) か GooF の最後の 1 桁だけ）。AFIX の n は 3（AFIX 13 = m 1。AFIX 133 は m 13、143 は m 14）。93 の面は、PART 0 の相手（C2）と一番小さい PART の相手（C4A）のうち**近い方の原子**に付く（C2 が 1.38 Å で C4A が 1.45 Å の形、C2 が 1.52 Å で C4A が 1.38 Å の形、PART 0 の群と PART n の群のどれでも一致。shelxl の警告 `Bond(s) to … ignored` は、使わない方の相手の名を挙げる）。

| AFIX | PART n の群（2 つ、(1,2) と (2,1)） | PART 0 の群（相手が PART 1 と 2、(1,2) と (2,1)、番号の小さい方が遠い形を含む） | HFIX | 相手が足りない形の文 |
|---|---|---|---|---|
| 13（枝の付け根の CH） | 一致（△ R1(all) 1 桁 1 回） | 一致 | 一致 | `BAD AFIX  13` 同じ |
| 23（CH2） | 一致 | 一致 | 一致 | `BAD AFIX  23` 同じ |
| 43（芳香族 CH） | 一致 | 一致 | 一致 | `BAD AFIX  43` 同じ |
| 93（=CH2） | 一致（△ GooF 1 桁） | 一致 | 一致 | — |
| 33（CH3） | 一致 | 一致 | 一致 | `BAD CONNECTIVITY…` 同じ（数えた相手だけ） |
| 133（CH3、座標つき） | 一致 | 一致 | — | 座標が無いと `NOT BONDED…` |
| 83（OH、座標つき） | 一致（△ wR2 1 桁） | 一致 | 位置は比べない（D-46） | `BAD CONNECTIVITY…`（座標が無いとき） |
| 143（OH、座標つき） | 一致 | 一致 | — | — |
| 163（アセチレンの CH） | 一致 | 一致 | 一致 | `BAD AFIX 163` 同じ |
| 137、138、147、148（ねじれ角を精密化、n = 7、8） | 数える相手が親の結合で一番近いときだけ一致（§2.1.2） | 同じ（一番近い相手を数える形だけ） | — | — |
| 混合: PART 1 が CH3（33）、PART 2 が CH2（23）と、PART の入れ替え | 一致 | — | — | — |
| 混合: CH3（137）+ CH2（23）と、その入れ替え | CH3 の数える相手が親の結合で一番近いときだけ一致（§2.1.2） | — | — | — |

- **137、147（n = 7、8）の第 2 版までの「一致しない」は、原因が分かった**（§2.1.2）。PART 1 と PART 2 の 2 つの群は shelxl のパラメータが 1 つ少なく（1 つの親のねじれ角を共有する）、1 つの群でも、数えない他の PART の相手のほうが近いか同じ距離だと、shelxl のねじれ角の精密化が takanawa の最小に着かない。
- 座標つきの AFIX 83、137、147 が、親に 2 つの結合（PART の有無に依らない）を持つ形は、**shelxl は止まらず、takanawa は `BAD CONNECTIVITY…`/`NOT BONDED…` で止まる**（今までの検査。座標が 0 の H では shelxl も同じ文で止まる）。PART に関わらない既存の差で、止まるので黙って通らない。残る疑問に書いた。
- shelxl は、AFIX 93 の群が数える相手のうち使わない方について、`** Bond(s) to C4A^a ignored in idealizing H-atoms attached to C3 **`（.lst の警告の行。PART 0 の相手が近くて PART n の相手を使わないとき）か `Bond(s) to C2 ignored …`（PART n の相手が近くて PART 0 の相手を使わないとき）を出す。takanawa は出さない（表示だけ）。

**製品の扱い**（`shelx/hydrogens.py`、`shelx/bonds.py`）:

- 1 と 3 と 5 は `bonds.allowed_parts(part, 親の相手の PART, links)` が決める（PART n なら {0, n}、PART 0 で 2 つ以上の PART に結合していれば {0, 正の PART の一番小さいもの}（正の PART が無ければ全部）、それに BIND の相手を足す。`links` は `BIND m n`（正の数 2 つ）の組）。`HeavyAtoms.neighbours(親, m, part)` が使い、`check_riding_groups` の数え方、`build` の rigid 群の参照、`_canonical_order`、OH の位置、CH3 の回転の探索（`torsion.py`）が同じ値を使う。`part` を渡さなければ全部の結合。
- smtbx は、群の H の conformer の番号に従って、conformer 0 の相手と同じ conformer の相手を数える（H の conformer が 0 なら全部）。PART n の群はそのまま合う。**PART 0 の群は、H の conformer を一番小さい PART にして**（`model.riding_conformers`、`bonds.indices_for_riding`）、同じ数え方にする。BIND が相手を足す群は、足した PART が親の相手の PART の全部を含めば conformer 0（全部を数える）、含まなければ smtbx で表せないので止める。
- `prune` は群ごとに（上の規則の PART で選んだ）結合を数え、**どの群も数えない結合だけ**を表から消す。群が数えない PART の結合には触らない（`remove_bond` は両方の原子から結合を外すので、別の PART の C の群が使う結合を消してしまう）。ほかの PART の相手が 0.3 Å 以上遠い形（1.90 Å）が、PART を渡さない `prune` を落とす（最初の版の試験は結合がどれも 1.52 Å で、PART を渡さなくても通った）。**ただし、PART で絞っても絞らなくても数える結合が同じ群（親の結合を 1 つも外さない群）は、PART で絞らずに全部の結合から数えない結合を消す**。PART 0 の AFIX 23・13 で、要る結合が PART 0 にそろい、1.95 Å の遠い原子が PART 1 と PART −1 の両方にある形は、群の H が conformer 1 に入り、PART −1 の原子（conformer 1）も見えて `InvalidConstraint` になった（PART 1 の原子は絞った中にあって落ちていた）。L.S. 0 で shelxl と一致（m = 1、2）。
- 2 は `BAD AFIX` の文の相手の一覧（`HeavyAtoms.listed`）を、数える相手に、数えない PART の結合を全部足して距離の順に並べたものにした。`BAD CONNECTIVITY OR GEOMETRY FOR AFIX` は数えた相手だけ。
- **止める形**（`policy.Refused`、`hydrogens._counting`、`_conflicts`）: 判定は PART の数ではなく、「**群が数えない相手が 1 つでもあるか**」（`neighbours(親, m)` と、群の PART で数える `neighbours(親, m, part)` が違うか）。`_counting` の最初に 1 回計算する。**数えない相手が無ければ**（PART を見ても親の結合が変わらない: 遠い金属が親の PART 1 と 2 にあり、AFIX 43 の相手が変わらない形など）、親の相手の PART、BIND（正負、一部の PART だけを足すもの）、PART n と PART −n の両方があるかに依らず、今までどおり通す（合成の入力で shelxl と一致: §2.1.3）。数えない相手があるとき: (i) AFIX が比べたもの（m = 1、2、3、4、8、9、13、14、16 の n = 3。n = 4 と、m = 13、14 の n = 7、8 は §2.1.2 の条件つき）以外の群は止める（m = 15、n = 0、1、2 など）。(ii) 親の相手の PART か群が負の PART で、かつ関係する BIND がある形、(iii) BIND が足した PART が親の相手の PART の全部を含まない形（BIND が数える相手を変えるとき）、(iv) 親の相手に PART n と PART −n（同じ番号）が両方ある形（比べていない）。(v) 同じ親の 2 つの群が、PART 0 の相手の結合を別々に数える形（§2.1.3）。

### 2.1.1 PART 0 の群の以前の版との違い

今までの版（第 1 版を含む）は、PART 0 の群が数が合えば全部の PART の相手で H を置いた。変わる形（`packaging/changes.md` の Corrected）: 親が PART 1 と PART 2 の相手 1 つずつ（PART 0 の相手なし）の AFIX 43 の H は、今までは 2 つの間に置き、shelxl は BAD AFIX。PART 0 の相手 + PART 1 + PART 2 の CH（13）、CH2（23）は、今までは 3 つで BAD AFIX か通る形だったが、shelxl は PART 0 と一番小さい PART の 2 つを数える。同じ形で、`AFIX 93`（相手が PART 1 と 2）の H は、今までは近い方の PART の相手に付いたが、shelxl は番号の小さい PART の相手に付ける。

### 2.1.2 「数えない相手があるか」と、n = 4、7、8 の群

第 2 版は「親が 2 つ以上の PART の原子に結合するか」で見ていたので、数えない相手が無い形を止め、親が 1 つの PART にだけ結合する形（PART 2 の CH3（AFIX 137）、PART 1 の CH2（AFIX 23）、親の相手は PART 0 の C2 と PART 1 の C4A）を比べずに通していた。数えない相手があるかで見直し、**数えない相手が 1 つあるだけの形**（親が PART 0 の相手 k0 個（群が要る数）と PART a の相手 1 個に結合し、群は PART b にあって自分の PART の原子が無い）で、n ごとに L.S. 0 と 12（137・147 は 40 も）、PART の番号 (1,2)、(2,1) で比べた。

| AFIX | 結果 |
|---|---|
| 13、23、33、43、83、93、133、143、163（n = 3） | 一致（CH の R1(all) の最後の 1 桁が 1 回、データの種を替えると一致） |
| 14、24、34、44、84、94、134、144、164（n = 4） | 一致（その親でパラメータを精密化する群が 1 つのとき。自分の PART の相手を持つ群、PART 0 の群でも一致） |
| 2 つの群（PART 1 と 2）がどちらも n = 4（CH2、CH3、OH、=CH2、アセチレンの CH、CH、芳香族 CH） | **パラメータが shelxl は 1 つ少ない**（例: 66 と 67、48 と 49。H の位置は L.S. 0 で同じで、L.S. 6 から R1 などが違う）。X–H の距離を同じ親の群で 1 つ共有するらしい |
| 147、148（OH）、数える相手が親の結合で一番近い | 一致（L.S. 0、12、40） |
| 137、138（CH3）、数える相手が一番近い（数えない相手のほうが 0.005 Å 以上遠い） | 一致（数えない相手が 1.525、1.53、1.55、1.7、1.9、2.1、2.4、2.8 Å。CH2（23）と組の形、PART の番号 (1,2)、(2,1)） |
| 137、138（CH3）、数えない相手のほうが近いか同じ距離（数える相手 1.52 Å に対し 1.40、1.45、1.50、1.51、1.515、1.52 Å） | **一致しない**（収束後の R1 が 1e-4 から 2e-4、wR2 が 1e-4、親の座標が 6e-6 から 7e-6、ねじれ角が shelxl −35.5° に takanawa −39.7°。真の値 −40°、L.S. 12 と 40 で同じ） |
| 2 つの群（PART 1 と 2）がどちらも 137 か 147 | **パラメータが shelxl は 1 つ少ない**（48 と 49。ねじれ角を同じ親の群で 1 つ共有するらしい） |

分かったこと（仮説 3 つ。どれも shelxl の側の観察で、smtbx の 1 群 1 パラメータでは再現できない）:

1. **同じ親の 2 つの群は、X–H の距離（n = 4、8）とねじれ角（n = 7、8）を 1 つのパラメータとして共有する**（パラメータの数が 1 つ少ない。n = 3 の群は数が同じ）。同じ親に CH2（n = 3）と 137 を 1 つずつ付ける形は数が同じで、一致する。
2. **ねじれ角の精密化は、数えない他の PART の相手のほうが近いか同じ距離のとき、shelxl が takanawa の最小に着かない**。shelxl の最終構造の L.S. 0 の wR2 は takanawa の最終構造のそれより高く（0.210185 と 0.210096。shelxl の fcf から自分で計算。shelxl 自身が takanawa の構造のほうを良いと言う）、shelxl の精密化が最小の手前で止まる。距離を 1.40 Å から 2.8 Å まで動かすと、数える相手（1.52 Å）より 0.005 Å 以上遠い所から一致する。ねじれ角の微分に、PART に依らず一番近い結合を使っているらしい（観察から推測。PART 0 の群で、数える相手が一番近くない形でも同じ違いがあった）。
3. 147、148 は、数える相手が一番近い形で一致した（数えない相手のほうが近い PART 0 の群の形では、O の座標が 4e-6 から 6e-6 違った）。

**ふつうの乱れたメチル（第 4 版）**: 親が PART 0、その相手が PART 0 の X だけ（数えない相手が無い）で、AFIX 137 の H が PART 1 と PART 2 に 1 組ずつ（座標つき、占有率は自由変数 21 と −21）の形は、早い返り（`_counting` の最初）で通り、前の版でも止まらない。L.S. 0、12、40 で shelxl と比べた（データは 2 つの群のねじれ角が −40° と 20° ＋ 20° の差の形のもの、出発は 8° ずらした）。**収束したねじれ角は shelxl も takanawa も −42.56° と 33.47° で同じ**（出発の 2 つの群の差は 60° で、収束後は 76°。2 つの群が 1 つのねじれ角を共有していれば 60° のままのはずで、そうではない。shelxl の .lst の各サイクルに `tors H3A^a` と `tors H3D^b` の 2 つが出る）。H の位置（0 Å）、R1、wR2、GooF、su は一致し、**違うのは `wR2 = … before cycle … for … data and 31 / 30 parameters` の 2 つめの数だけ**（shelxl は takanawa より 1 つ少ない。147（OH）も同じ、138・148（n = 8）は 2 つ少ない）。5381 データに対して p が 1 つ違うと n − p が 2e-4（相対）違うだけで、GooF（相対 1e-4）と su は印字の桁に出ない。AFIX 34 の 2 組は、H の散乱では X–H の距離が決まらず L.S. 6 から両方とも距離が数 Å まで走り出して比べられない（L.S. 0 は p だけが違う）。**したがって、上の「共有する」は精密化の結果ではなく shelxl の p の数え方（同じ親で n = 4、7、8 の群が増えるごとに 1 つ、n = 8 は 2 つ少ない）の観察で、共有を作る必要は無い**（`SHARED` の停止は、数えない相手がある形でだけ残してある。そこでは R1 などが L.S. 6 から違うが、原因が 2 つ目の仮説と重なって分けられない。第 5 版で、停止の文を「共有する」から「結合を外す形では shelxl との比べが合わなかった」に直した）。**p の数の差は既知の差として残す**（オーケストレーターの決定、第 5 版。takanawa の p は同じ親の 2 組目ごとに shelxl より 1、n = 8 は 2 多い）。**GooF と su への効きの目安**: GooF は n − p の平方根で割る（S = √(Σw(Fo² − Fc²)² / (n − p))）ので、p が Δp 違えば GooF の相対の差はおよそ Δp / 2(n − p)、su（正規行列の対角から S を掛ける）も同じ割合。n − p = 500（データ 650、パラメータ 150 など）で乱れたメチルが 5 つ（Δp = 5）なら 5 / (2 × 500) = 0.5 %、n − p = 5000 なら 0.05 %。印字の桁（GooF 3 桁、su 括弧内の 1〜2 桁）を超えるのは、データが少なく乱れたメチルが多い構造だけ。

**製品**（`hydrogens._not_compared`）: n = 3 の群は今までどおり。**n = 4 の群は、その親でパラメータを精密化する群（n = 4、7、8）がほかに無いとき通す**。**m = 13、14 の n = 7、8 の群は、同じ条件で、数える相手が親の結合で一番近く（数えない相手より 0.01 Å 以上近く）なければ止める**。2 つ以上あるとき（1 つ目の仮説）と、一番近くないとき（2 つ目の仮説）は、名指しで止める（`SHARED`、`NOT_NEAREST` の文）。それ以外の AFIX は `NOT_COMPARED`。

### 2.1.3 数えない相手が無い形と、2 つの群が別々に数える PART 0 の相手

- **数えない相手が無い形**（AFIX 43 の群（PART 0）、親の相手は 1.40 Å の PART 0 の C 2 つと 1.95 Å の他の PART の原子 2 つ。1.95 Å は 1.40 Å より 0.55 Å 遠く、0.3 Å の枠の外）は、他の PART の原子が (1) PART 1 と 2、(2) PART 1 と 2 に `BIND 1 2`、(3) PART 1 と 3 に `BIND 1 2`（BIND が一部の PART だけを足す）、(4) PART 1 と PART −1、(5) PART −1 と −2 に `BIND -1 -2` のどれでも、L.S. 0 で shelxl と一致した（H の位置を含む）。群を今までどおり通す（第 2 版は (3)、(4)、(5) を止めていた）。
- **2 つの群が、PART 0 の相手を別々に数える形**: 同じ親の =CH2（AFIX 93）が PART 1 と PART 2 にあり、親の相手が C2（PART 0）1.42 Å、C4A（PART 1）1.50 Å、C4B（PART 2）1.35 Å のとき、PART 1 の群は C2（近い方）、PART 2 の群は C4B を使う。shelxl は通す。smtbx は、どれかの群が数える結合を表に残し（`prune`）、PART 0 の原子の結合は全部の群から見えるので、PART 2 の群は C2 と C4B の 2 つの結合を見て `InvalidConstraint` で落ちた。**製品は名指しで止める**（`hydrogens._conflicts`: 各群について、同じ親の群が数える結合のうち、その群の conformer から見えるもの（PART 0 の原子と自分の PART の原子。conformer 0 は全部）が、その群が数える結合と同じか見る。違えば、数える結合が違う群の行を挙げて止める）。C2 を誰も数えない形（C2 が 1.50 Å）と、両方が数える形（C2 が 1.30 Å）は一致する（L.S. 0 と 6）。
- **数えない遠い原子が PART 1 と PART −1 の両方にある PART 0 の群**（AFIX 23 と 13、要る結合は PART 0 にそろう）: shelxl は通し、L.S. 0 で一致する。`bonds.prune` を PART で絞らない（§2.1 の製品）ようにして通した（`InvalidConstraint` になっていた）。

### 2.1.4 X の置換基の選び方（CH3 の向き、=CH2 の面、OH の止まり）と、その PART

CH3（AFIX 33、HFIX 33）は X（親 P が結合する原子）の置換基 Z の 1 つに対してねじれ角をずらして置かれ、=CH2（AFIX 93）は X と Z の面に置かれる。smtbx も takanawa も（第 4 版まで）Z は PART に関わらず一番近いものを選んでいたが、shelxl の選び方には PART の規則（下の表）と、Z が P と X の一直線に近いときの規則がある。X（PART 0）に C3A（PART a）と C3B（PART b）の 2 つの置換基がある合成（P3（親、PART 0）– X2、置換基の P3–X2 まわりのねじれ角が 170° と 65°、PART (1,2)、(2,1)、距離 1.50 Å と 1.54 Å を入れ替え）で、L.S. 0 の H の位置を比べた。

| 群 | 結果 |
|---|---|
| CH3（33）、=CH2（93）が PART 0 | 4 配置とも一致（**一番近い置換基。PART の番号が小さい方ではない**）。HFIX 33、93（H は PART 0）も一致 |
| CH3、=CH2 が PART 1、2 | 一番近い置換基が他の PART のときは**一致しない**。shelxl は **PART 0 と群の PART の置換基**のうち一番近いものを使う（**PART の符号は区別する**: PART 1 の群は、近い PART −1 の置換基を使わない。PART −1 の群は近い PART 1 の置換基を使わない。第 3 版までは「符号は問わない」としていたが、PART 1 と −1 の置換基を同時に置いた比べがなかった） |
| `BIND 1 2`、群が PART 1 | PART 2 の置換基も使う（一番近い方に一致）。`BIND 1 3`（置換基のある PART に結ばない）は何も変えない |
| **BIND の符号**（群が PART g、PART g の置換基 C3A が 1.54 Å、PART s の置換基 C3B が 1.50 Å、g = ±1、s = ±2 の 4 組に BIND を 9 通り（なし、1 2、−1 2、1 −2、−1 −2 と、番号を逆に書いたもの）、CH3 で 36 形と =CH2 の一部。L.S. 0） | **BIND m n は、書いた符号のままの PART 同士を結ぶ**。`BIND 1 2` は PART 1 と PART 2 を結ぶ（PART −1 と −2 は結ばない）。`BIND -1 2` は PART −1 と PART 2 を結び、PART 1 と 2 は結ばない。`BIND -1 -2` は PART −1 と −2、`BIND 1 -2` は PART 1 と −2、`BIND -1 1` は PART −1 と 1 を結ぶ。番号の書く順は問わない。**§2.1 の 5(e)（`BIND -1 2` はどれも結ばない）は親の結合の数え方の観察**で、置換基はこの表のとおり（親の結合の数え方は変えていない: 負の番号の BIND は結合が変わる形で名指しの停止のまま） |
| 負の PART（置換基が PART −1、−2、群が PART −1） | 群の PART（−1）の置換基だけ（PART −2 は使わない） |
| X に PART 0 の置換基もあり、PART 0 のほうが近い／遠い | PART 0 の置換基と群の PART の置換基のうち近い方（遠い PART 0 の置換基より、近い他の PART の置換基は使われない） |
| OH（AFIX 83、座標なし）、X の置換基が平面（トランス C3A、シス C3B）で PART 1 と 2、群が PART 1 か 2 | 一致（PART の番号 (1,2)、(2,1)、距離 1.50 と 1.54 Å の入れ替え、L.S. 0）。**候補のねじれ角（X の置換基が 2 つなら平面の 0°、180°）を選ぶ数え方は全部の PART の置換基**で、基準の置換基は群の PART の中で一番近い炭素。基準も数も群の PART だけで決めると一致しない。**この数え方は、X が平面で置換基が 2 つの形だけで決めた**（置換基が 3 つの X、置換基が 1 つの X、別の PART の組み合わせは比べていない）。PART 0 の群と PART の無い形は、近い置換基がトランスのとき shelxl と違う（PART に依らない既知の差。D-46）。OH の H の位置は takanawa 自身の規則で比べないので、座標の無い OH の基準は止まり方（下の「一直線」の表）だけが shelxl と同じ |
| **X が EXYZ の混合サイト**（C1 が PART 1、N1 が PART 2 が 1 つの位置で、それぞれが自分の PART の置換基を持つ。親は PART 0。EXYZ は takanawa が L.S. 1 以上を要るので L.S. 4） | CH3（33）と =CH2（93）が PART 0、1、2 のどれでも一致（PART 1 の群は C1 と C1S、PART 2 の群は N1 と N1S、PART 0 の群は番号の小さい PART の C1 と C1S）。X が 2 つの原子の位置で同じだと、`nearest_substituent` が `ValueError` になっていた（今は H の conformer から見える相手に絞る）。L.S. 1 は EXYZ の混合サイトの 1 サイクルが（H の群が無くても）shelxl と違う（P3 の座標が 5e-5 違う）ので比べない |
| 群の PART に置換基が無く、他の PART だけにある | 座標の無い CH3 は `** H3A^a NOT BONDED TO SUITABLE ATOM FOR AFIX **`（最初の H の名前。親の名前ではない）、座標つきの CH3 は `BAD AFIX  33  CONNECTIVITY OR PART NUMBERS: P3 BONDS TO X2`、=CH2 は `BAD AFIX  93  CONNECTIVITY OR PART NUMBERS: P3 BONDS TO X2`。PART 0 の群は通る。X に置換基が全く無い CH3 も同じ文（PART 0 でも。座標の無い OH も同じ `NOT BONDED…`: 最初の版は通していた）。133、143、83、137、147（座標つき）は置換基が無くても止まらない |

**PART の規則の製品**: `bonds.substituent_parts(part, pairs)`（`part` は読んだままの PART の番号。PART 0 の群は None = 全部、PART g の群は {0, g} と、`BIND` の組（符号のまま）で g に結ばれた PART）を `HeavyAtoms.substituents`（`part` を渡す）、`prune` の `others`（=CH2 の相手を選ぶ数え方）、smtbx の制約（`constraints.py` の `staggered_terminal_tetrahedral_xh3_sites`（CH3）と `terminal_planar_xh2_sites_nearest_substituent`（=CH2）に `substituent_parts` と `part_of_atom` を渡す）が使う。`.lst` の `Conformation determined by` の欄（`hydrogen_listing.conformation`）も同じ規則で相手と置換基を選ぶ（2 つの群 × 8 種 × PART の入れ替え、BIND の符号 36 形で shelxl の欄と同じ。PART 0 の CH3（133）と OH で親が PART n の相手だけに結合する形は、H の名前にもその PART の `^a` が付く）。smtbx の `stagger_on`（置換基を指定する引数）は、この版の cctbx では `for` の後の `raise` が常に実行されるので使えない（`staggered_terminal_tetrahedral_xhn_sites.add_hydrogen_to`）。その代わりに、置換基の候補を渡し直すサブクラスにした。親が PART n の群で、X が PART 0 でない形、置換基の HFIX の初めの向き（HFIX 137 は H が PART 0）、AFIX 83 の座標なしの向きは PART 0 の群で D-46 の差があるので比べていない（上の OH の行）。

**Z が P と X の一直線に近いとき、特殊位置の X、X が対称の写し（第 5 版。規則はこの段落だけ）**

道具: X のまわりに置換基を、X–Z の距離、角 P–X–Z、X–P の軸まわりの方位を変えて置く合成（`tests/shelxl/test_cif_inputs.py` の `orient_ins`。X は C、N、S、Pt、親は C か O）。SHELXL 2025/1、L.S. 0。読むものは、`.lst` の `Conformation determined by`（X と Z の名）、H の方位、止まる文と、そのとき name.fcf が空になったか（読む段階か、組み立ての段階か）。

**「一直線」は、角 X–P–Z（P が頂点）の余弦で決まる**。X–Z の距離と P–X の距離に依らない: 限りは、P–X 1.50、X–Z 1.14 Å で 0.9945（通る）と 0.9951（止まる）、1.46 と 1.14 Å で 0.99499 と 0.99506、1.46 と 1.50 Å で 0.99485 と 0.99527（**0.995**）。0.999 の限り（基準を替える限り、=CH2 の限り）は、(P–X, X–Z) = (1.50, 1.14)、(1.46, 1.50)、(1.80（X が S）, 1.70) の 3 通りのどれでも 0.99900 と 0.99905 の間（**0.999**）。

**共通**: X の置換基は X からの距離の近い順に並べる（距離が 1e-6 Å 内なら同じで、並べた順。写しの等距離の置換基は、前と同じ側）。親 P は含まず、X が特殊位置にあって P の写し P′ が X の置換基になる形（鏡映面の上の iPr の CH、SMe2、Me2O、2 回軸の CMe2、対称心の Pt）は P′ も数える。この形は前の版（公開版も）が P′ を数えず shelxl と違った。今は L.S. 0 で shelxl と一致（`ipr_far`、`ipr_near`、`sme2`、`me2o`、`twofold`、`equal`、`pt_inv`、`pt_inv_near`、`pt_2m`、AFIX 33 と 93）。

**規則 A（「置く」: 座標の無い H の CH3 と OH。HFIX 33、83、座標 0 の AFIX 33、34、83、と n = 0、1、2、7、8 の同じ m（30、31、32、37、38、80、81、82、87、88。止まりは下の「n の違い」）。`orientation.PLACED`）**
- 基準 Z は**一番近いもの（元素を問わない。アセチル、アミド、エステル、イミン、CH(O)(C)(C) で、角 P–X–Z が 165° まで）**。ただし一番近いものの余弦が 0.999 を超えるときは、近い方の 2 つ（a、b）のうちの**炭素の最初のもの**（炭素が無ければ a）。
- **止まる**のは、a と b のうちの炭素の最初のもの（炭素が無ければ a）の余弦が 0.995 を超えるとき: `** BAD CONNECTIVITY OR GEOMETRY FOR AFIX: P3 BONDS TO X2 <止まりを決めた Z> <ほかの Z を近い順に> **`（`X2` は親の相手、あとが X の置換基の全部。止まりを決めたものが先頭）。読む段階（name.fcf は前のまま）。3 つめ以降は見ない。a が炭素でなく一直線で、b が炭素で一直線でないときは**止まらない**（余弦が 0.995 と 0.999 の間なら基準は a、0.999 を超えれば基準は b）。
- 表（X は C、a は 1.30 Å で b は 1.80 Å に置き、a と b の元素と、余弦が 0.995 以下 G、0.995〜0.999 R1、0.999 超 R2 の組。元素 C、N、O、S、Cl の 5 × 5 と、C、N の 4 通り × G、R1、R2 の 3 × 3 を L.S. 0 で）:

| a | b | 結果 |
|---|---|---|
| 炭素 | 何でも | a が R1、R2 なら止まる（b が G の炭素でも）。a が G なら a（b が一直線でも） |
| 炭素でない | 炭素 | a が G: b が G なら a、b が R1、R2 なら**止まる**（b が先頭）。a が R1: b が G なら a（止まらない）、b が R1、R2 なら止まる。a が R2: b が G なら **b**、b が R1、R2 なら止まる |
| 炭素でない | 炭素でない | a が G なら a（b が一直線でも）、R1、R2 なら止まる |

- OH（AFIX 83、HFIX 83）で座標の無いものも止まり方は同じ（H の位置は D-46 で比べない）。**X に置換基が無い OH も `H3A NOT BONDED TO SUITABLE ATOM FOR AFIX`（最初の版の takanawa は通していた）**。座標のある AFIX 83 は止まらない（一直線の置換基でも、置換基が無くても）。

**規則 B（「面」: =CH2（AFIX 93、HFIX 93）と、座標のある AFIX 33、34 の CH3。`orientation.PLANE`）**
- 基準 Z は**余弦が 0.999 以下の一番近いもの（元素を問わない）**。全部が 0.999 を超えれば止まる: 座標のある CH3 は `** BAD AFIX  33  CONNECTIVITY OR PART NUMBERS: P3 BONDS TO X2 **`、=CH2 は `BAD AFIX  93 …`（どちらも `** TERMINATING BECAUSE OF BAD HFIX OR AFIX INSTRUCTIONS **` が続く。組み立ての段階: name.fcf は空）。
- 同じ 12 通りの表（C、N の 2 × 2 と G、R1、R2）で、CH3（座標つき）と =CH2 のどちらも、a が R2 以外なら a、a が R2 なら b（元素は問わない。b も R2 なら止まる）。R1（0.995〜0.999）は止まらない。

**ねじれ角を精密化する群（AFIX 133、143、137、147、138、148）は、一直線の置換基に止まらない**（座標つきで 30 形（AFIX 133 と 137 の 10 形ずつ（出発のねじれ角 6 通りを含む）、147 の 10 形）と座標 0 の 137 で 4 形、H の位置が一致。座標 0 の 133・137 は差フーリエで決まる位置の既知の差 0.002 Å が出るだけで、基準の違いは見えない）。takanawa は同じ関数で基準を選び（H の名前の順に使う）、止めない。**座標のある AFIX 37、38（CH3、m = 3 で n = 7、8）もこの仲間**（下の「n の違い」）。

**X が親から見て対称の写し（対称心、2 回軸、格子の並進。「写し」は操作ではなく位置で決める: X が特殊位置なら恒等でない操作でも写しではない）**: shelxl は次の形を止める。**座標の無い CH3（HFIX 33、AFIX 33、34）と座標の無い OH**: `** H3A NOT BONDED TO SUITABLE ATOM FOR AFIX **`（最初の H の名前。HFIX 83 は `H3`）、読む段階。**座標のある CH3 と =CH2（座標の有無に依らず）**: `** BAD AFIX  33（93）  CONNECTIVITY OR PART NUMBERS: P3 BONDS TO C2_$1 **`（親の相手の写しに結合表の `$n` が付く）。takanawa も同じ文で止める（`_$n` の番号は `bond_listing.assign_operators` が結合表の印字と同じにする）。**座標のある AFIX 133、143、137、147、83 は shelxl が通し、H の位置が takanawa と一致する**（対称心と 2 回軸、置換基が 1 つと 2 つ、AFIX ごと 4 形ずつ）ので通す。**HFIX 13n と 14n は shelxl が落ちる**（終了コード 139、.lst なし。対称心で 130、131、132、133、134、137、138 と 140、141、142、143、144、147、148 の 14 個全部、2 回軸で 133、143、137、147 を確かめた）ので `policy.Refused` で名指しして止める。**X が親自身の写し**（親 C1 が自分の写し C1_$1 に結合する形: 対称心の上のエタンの HFIX 133 と 137、2 回軸の上の H2O2 の O1 に HFIX 147。3 形）も落ちる（終了コード 139、.lst と .res が空。同じ入力の HFIX 33 は `H1A NOT BONDED TO SUITABLE ATOM FOR AFIX` で止まり、takanawa も同じ）ので、「SHELXL fails」は X が親自身の写しの形にも言える（`tests/own_image_synth.py`、`tests/shelxl/test_cif_inputs.py`）。鏡映面と格子の並進（a に 1）で X が写しの形でも、HFIX 133、137、143、147 の 8 形が落ちる（同じ入力の HFIX 33、83 は `NOT BONDED` で止まり、takanawa も同じ）。確かめた形は、対称心 14 形、2 回軸 4 形、鏡映 4 形、並進 4 形、X が親自身の写し 3 形で、Refused は全部の HFIX 13n・14n（n = 0、1、2、3、4、7、8）に同じ文を言う（確かめていない形は、2 回軸・鏡映・並進で 130〜132、134、138、140〜142、144、148）。座標が 0 の AFIX 137・147 は shelxl が通すが、takanawa の座標 0 の AFIX 147 は前から `BAD AFIX 147`（HFIX の形だけを受け付ける）。座標 0 の AFIX 130、133、134、138、143 も shelxl は通す（H の位置は差フーリエで決まり、合成の入力には差フーリエに H の跡が無いので比べない。D-45）。**格子の並進**（P3 が C2 に、C2 の格子の並進の写し（C2 + a）の側から結合する形。座標 0 の AFIX 33、1 形、`out/w/t51.py`）: shelxl は `H3A NOT BONDED TO SUITABLE ATOM FOR AFIX` で止め、takanawa も同じ文（X が同じ原子の恒等は止まらず通る）。

**n の違い（第 6 版）**: 座標の無い CH3（m = 3）と OH（m = 8）は、shelxl が先に n = 3 の群と同じに置くので、n = 0、1、2、7、8 でも止まり方は n = 3 と同じ（AFIX も HFIX も）。**一直線の置換基**（`BAD CONNECTIVITY OR GEOMETRY FOR AFIX: P3 BONDS TO X2 N1`）、**X に置換基が無い形と X が親の写しに結合する形**（`H3A NOT BONDED TO SUITABLE ATOM FOR AFIX`。HFIX 8n は `H3`）を、AFIX と HFIX の 30 と 37（一直線、置換基なし、対称心の写し、2 回軸の写しの 4 形）、80 と 87（同じ 4 形）、31、32、38、81、82、88（一直線の 1 形）で L.S. 0 で比べ、止まる文・名指しの原子・name.fcf の段階が全部一致した（外れ 0）。第 5 版は止まりを n = 3 と 4 だけで見ていて、CH3 は n が違うと smtbx の `InvalidConstraint`（`bad connectivity`）で落ち（e110035 では通っていた。shelxl は止まる）、OH は shelxl が止める形を通していた。**座標のある AFIX 37、38**: shelxl は止まらず（一直線の置換基、置換基なし、対称心と 2 回軸の写し。AFIX 87、88 も同じ）、H の位置は同じ位置の AFIX 137、138 と**全桁同じ**（shelxl の .res で確かめた）。takanawa は staggered の CH3 として止めていた（`BAD AFIX 37`。座標のある置換基が普通の形でも H を 60° の位置に置き直して shelxl と 0.05 Å 違った）ので、AFIX 137、138 と同じ制約（回る CH3）にした。L.S. 0 で shelxl と比べた 8 形（37 と 38 の一直線、置換基なし、対称心の写し、普通の置換基）は H の位置が一致する（1 形で x の 5 桁目が 1 違うだけ）。**座標 0 の AFIX 37、38（HFIX 37、38 も）で止まらない形**（第 6 版の後半）: shelxl は、n = 3 の staggered と同じ位置に置いたあとで torsion を精密化するのではなかった。**(1) 精密化する**: p は n = 3 より 1 つ多い（n = 8 は X–H の距離の分も 2 つ多い。例 29、30、31）。**(2) 置く位置の基準が n = 3 と違う**: n = 3 は最も近い置換基に staggered、n = 7、8 は**止まりを決める置換基（近い方の 2 つのうちの炭素の最初のもの、炭素が無ければ最も近いもの。規則 A の `decides`）に staggered**。最も近いものが炭素でなく 2 番めが炭素の X（X の置換基が 2 つで平面: アセチル、N–C、S–C。180° 違うので H が 60° ずれる）で違いが出る。L.S. 0 の H の torsion を各置換基から測って shelxl と比べた（AFIX 37 と 38）: アセチル（O 1.22 Å、C 1.52 Å）、N–C、S–C、O–C が 90°、O 近く C 2 番め C 3 番め、O–N–C（C が 3 番め: 最も近いものに staggered）、O–N（炭素なし）、N–O、C–O、イソプロピル型、トルエン型、tBu 型の 12 種 × 2 = 24 形で一致（外れ 0）。takanawa は前は n = 3 と同じ staggered の CH3 を置き、smtbx の staggered の制約が回らない（`rotating` は staggered の class では捨てられる）ので torsion を精密化しなかった。**今は止まりを決める置換基に staggered に置いたあと（`orientation.TURNING`）、AFIX 137、138 と同じ制約（回る CH3）に替える**（`hydrogens._turn_from_staggered`）。H の名前の順（`_canonical_order`）も同じ置換基から測る。`.lst` の Idealized hydrogen atom generation の表の `Conformation determined by` は、AFIX 37、38（座標の有無に依らず）で shelxl は AFIX 137 と同じ `X2  H1A`（X と最初の H）を書くので、takanawa も同じにした（前は n = 3 の置換基 `X2  C4`）。L.S. 0 の表の行（座標、AFIX、距離、shift、結合、基準）は 5 形（アセチル型の 37 と 38 と 87、イソプロピル型の 37、tBu 型の 38）で一致する。
**shelxl との比べ（L.S. 1、4、10、25）**: 合成のデータ（H の torsion を staggered から 20° ずらしたもの、雑音なし）で、HFIX 37、38 と座標 0 の AFIX 37、38 を、トルエン型、アセチル型、tBu 型、イソプロピル型、N–C 型、O–C–N 型で比べた（HFIX と AFIX は同じ結果）。p は全部一致。H の位置の差（Å）は、L.S. 1 で 0.027 以下、4 で 0.016 以下、10 で 0.006 以下、25 で 0.002 以下（tBu 型の 37 だけ 0.0020、残りは 0.0008 以下）。重い原子は 0.0006 以下。R1 は L.S. 1 で 0.001 ほど、4 で 0.0006 ほど、10 で 0.0002 ほど違い（takanawa が低い）、25 で一致。**同じ位置から始めた AFIX 137、138（座標つき）も同じ差が出る**（イソプロピル型、トルエン型、アセチル型、tBu 型の 8 形で、AFIX 37、38 と数値が同じ）ので、この差は回る群の途中のサイクルの差（spec §2 は収束後を比べる）で、37、38 のものではない。n = 8 の H の行（x、y、z と su）は途中で 1e-5 の桁（fractional）の差と su の違い（shelxl 0.0002、takanawa 0.00016 ほど）が出る（AFIX 138 と同じ）。.res に書かれる AFIX の行は shelxl も takanawa も `AFIX  37`、`AFIX  38`（座標つき）で、H の座標は上の差のとおり。**.res から始め直した形**（shelxl の L.S. 4 の .res を両方に L.S. 1、4、10 回す。アセチル型の HFIX 37、トルエン型の AFIX 38、tBu 型の HFIX 37）も、p は一致し、差は同じ大きさで小さくなる（H 0.014、0.008、0.002 Å 以下。n = 8 は 1e-5 の桁）。
**OH（AFIX と HFIX 87、88）**: 座標 0 の OH は takanawa の制約が前から回る（AFIX 147、148 と同じ `terminal_tetrahedral_xh_site`）ので、p は shelxl と一致する（アセチル型で L.S. 0 と 4、イソプロピル型で 0、1、4、10、25）。H の位置: アセチル型は L.S. 0 で一致、イソプロピル型は D-46 のとおり L.S. 0 の位置が違う（0.49 Å）ので、そこから回すと途中の位置も違う。アセチル型の 87、88 で L.S. 4 の差（0.032 Å と n = 8 の su の行）は、shelxl の L.S. 0 の位置を座標として AFIX 147、148 に与えた形と数値が同じ（回る群の途中のサイクルの差）。直す所は無かった。

**サイクルの途中**（第 7 版）: takanawa の止まりは入力を読む段階（`hydrogens.check_riding_groups`）だけのもの。制約の作り直し（`refine._setup`。サイクルごと）は、座標 0 で始めた CH3 の置換基の余弦が途中で 0.995 を超えても落ちず、規則 A の基準で続ける。規則 A と規則 B は、A が止まらない形では**同じ基準**を選ぶ（A の基準は最も近いもの、または最も近いものが 0.999 を超えるとき、近い方の 2 つの炭素の最初のもので、その余弦は 0.995 以下。B は近い順で余弦が 0.999 以下の最初のもの。前者の 2 つの場合は後者と同じものを指す）ので、座標のある形で読み直した .res（規則 B）も同じ基準になる。乱数の置換基 4000 組（単体試験）で A が止まらない形の基準と B の基準が同じこと（B は止まらない）を確かめた。限りのすぐ下（0.9945）の形を 0.9955、0.9975、0.9995 へ動かして作り直す単体試験があり、直しを外すと落ちる。
**面（規則 B）で、どの置換基も一直線になったとき**: サイクルの途中で全部の置換基の余弦が 0.999 を超えると、B には基準が無くなる（`orient` は空の並びと stop を返し、読む段階だけがこれを使う）。第 6 版までは制約が `InvalidConstraint`（`bad connectivity`）を出し、使う人に届いた（main では最後まで回った退行。X の置換基が 1 つのニトリル型で、始めの余弦 0.998、データの側が 0.99995 の入力の、座標つきの AFIX 33、34 と AFIX 93）。**今は最も近い置換基で続ける（main と同じ）。例外は X に置換基が 1 つも無いときだけ**（そのときは読む段階が先に止める）。単体試験は、余弦 0.998 で作った AFIX 33・34（座標つき）と 93 を 0.9995 と 0.99995 に動かして作り直す（直しを外すと落ちる）。
**shelxl はこの形で止まる（既知の差。takanawa は止めずに最後まで回す）**: 合成のアセトニトリル型（C1–X2 1.46 Å、X2–N3 1.14 Å。始めの余弦 0.998 か 0.9945、データの側 0.99995）を L.S. 4 か 10 で回した。AFIX 33（座標つき）、AFIX 93、AFIX 33（座標 0）、HFIX 33、HFIX 93 の 5 形は全部、あるサイクルの `Max. shift` の行のあとに `** BAD AFIX  33  CONNECTIVITY OR PART NUMBERS: C1 BONDS TO X2`（HFIX 33 も `AFIX  33`、=CH2 は `93`。読む段階の座標つき CH3 と =CH2 の文と同じ）と `** TERMINATING BECAUSE OF BAD HFIX OR AFIX INSTRUCTIONS **` で止まる。止まったのは、takanawa で同じ入力を回して余弦が 0.999 を超えるサイクルのあと（始め 0.998: 1 サイクル後 0.99882、2 サイクル後 0.99932 で、shelxl は 2 サイクルのあとに止まった。始め 0.9945 の座標 0 の CH3: 3 サイクル後 0.99863、4 サイクル後 0.99923 で、4 サイクルのあと。=CH2 は 4 サイクル後 0.99913 と 0.9989 の差で shelxl は 5 サイクルのあと）。座標 0 で始めた CH3（AFIX 33 の 0 0 0 と HFIX 33）は、余弦が 0.995 を超えても 0.999 まで止まらない: shelxl は各サイクルのあとの置き直しで、H が座標を持った群として規則 B で調べる。`name.res` は止まったサイクルの 1 つ前のサイクルの終わりの状態（FVAR と座標がそのサイクルの表の値。余弦 0.99863、0.99835、0.99890）、`name.fcf` は空。takanawa で同じにするには、サイクルのあとの H の置き直しで規則 B を調べ、止まるときに 1 つ前のサイクルの状態を .res に書き、`_$n` を付けた名前の文を作る必要がある（見込み 1〜2 時間。実際に起きるのは、置換基が 1 つで余弦が 0.999 に近い形（0.5° ほどの動き）に限る）。
**文の差**（記録して先へ進む）: 親が X の置換基の等距離の写しを 4 つ持つ形（2/m の上の Pt など）の stop の文で、同じ距離の写しの並び順が違う（shelxl `P3_$1 Cl1 Cl1_$3 Cl1_$1 Cl1_$2`、takanawa `P3_$1 Cl1 Cl1_$1 Cl1_$2 Cl1_$3`）。結合表の印字も `connectivity equal-distance order not verified` の警告を出している（同じ距離の写しの順は未確認）。

**製品**（`shelx/orientation.py` の `orient`（規則 A と B の 1 つの関数）、`rule_for`）: smtbx の制約（`constraints.py`。`afix_m`、`no_coordinates` を `build` が渡す）、`HeavyAtoms.orientation`（`check_riding_groups` の止まり、`hydroxyl_torsion_site`、`_canonical_order`、`torsion.place`）、`hydrogen_listing.conformation` が全部これを使う。止める文の `_names` は写しに `_$n` を付ける。X の置換基が 1 つで X が写しでなければ、smtbx の元のクラスと H の座標も Jacobian も同じ（`tests/unit/test_riding_parts.py`）。

**比べた数**（いずれも .ins は合成で CCDC のデータは使わない。L.S. 0）: shelxl の出力から規則を読んだ形が約 550（規則 A: 元素 5 × 5 × 3 つの余弦 75、C と N の 36、限りの二分 3 組の距離 18、はじめの仮説を調べた新しい形 31、乱数の置換基 2〜4 個 240（X が C、S、N、Pt、基準が決まる 2 つを動かす形を含む）。規則 B: =CH2 と座標つき CH3 の 36 + 36、乱数 60）。規則を実装したあとに takanawa と shelxl を比べた形が約 350（止まる文・名指しの原子・name.fcf の段階・H の位置の外れは 0）。外れたのは OH（座標なし）の H の位置 6 形（D-46 で比べない）と、座標つき CH3 の H の x が 5 桁目で 1 違う 3 形（5 桁の丸め）。第 6 版（n の違い）で比べたのは、座標 0 の AFIX と HFIX 37、38 の H の位置が 24 形（L.S. 0）と 6 種 × 4 回数（L.S. 1、4、10、25）× 2（37、38）× 2（AFIX、HFIX）、AFIX と HFIX 87、88 の p が 3 種（L.S. 0〜25）、止まる形が 40 形（n = 0、1、2、7、8 の m = 3、8 の AFIX と HFIX）、座標のある AFIX 37、38 が 8 形、HFIX 13n、14n の写しが 14 形（shelxl が落ちる。137 と 147 は第 5 版で 4 形ずつ）、座標 0 の AFIX 130、133、134、138、143 の写し 5 形（H の位置は比べない）。第 7 版で比べたのは、サイクルの途中で置換基が一直線になる形が 5 形（AFIX 33 座標つき、AFIX 33 座標 0、HFIX 33、AFIX 93、HFIX 93。shelxl が止まる。L.S. 4 と 10 の 2 通りは AFIX 33 座標つきと 93 のみ）、X が親自身の写しの形が 5 形（HFIX 133、137、147 は shelxl が落ちる。HFIX 33 は両方が止まる。HFIX 83 は shelxl が通し takanawa が止まる）。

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
| E | BIND が足りないほど PART を足す形、負の PART の BIND | shelxl は止まらない。takanawa は名指しで止める |
| F | 群の PART に原子が無い群（親は PART 0 の相手と、数えない PART a の相手 1 つ）: n = 3 の 9 種、n = 4 の 9 種、147、148、137、138（数えない相手が遠い）、PART の番号 (1,2)、(2,1)、L.S. 0 と 12 | 基準の外は 0（CH と =CH2 の R1(all) の最後の 1 桁を除く） |
| F | PART a に CH2（23）、PART b に 33、34、133、137、138 | 基準の外は 0（137、138 は PART a の相手が遠い形） |
| F | 137、138、147 で数えない相手が近いか同じ距離、2 つの群が 137 か 147 か n = 4 | shelxl は止まらない。takanawa は名指しで止める |
| F | AFIX 43（PART 0）で、他の PART の原子が遠い 5 形（PART 1 と 2、BIND 1 2、PART 1 と 3 に BIND 1 2、PART 1 と −1、PART −1 と −2 に BIND −1 −2） | 基準の外は 0（L.S. 0）。通る |
| F | AFIX 93 の面: PART 0 の相手が近い／遠い形、PART 1・2 の群と PART 0 の群、L.S. 0 と 6 | 基準の外は 0 |
| F | PART 1 と 2 の =CH2 が PART 0 の相手を別々に数える形（4 配置） | 数えない形と両方数える形は基準の外が 0。別々に数える 2 形は shelxl が通り、takanawa は名指しで止める |
| G | CH3（33）と =CH2（93）が PART 0、1、2、X の置換基が PART 1 と 2 で距離 1.50 と 1.54 Å（入れ替え）、L.S. 0 | 基準の外は 0（=CH2 の R1(all) 最後の 1 桁を除く） |
| G | PART 1 の CH3 で BIND 1 2、BIND 1 3、負の PART、PART 0 の置換基が近い／遠い | 基準の外は 0 |
| G | HFIX 33、93 | 基準の外は 0 |
| G | PART 1 と 2 の OH（AFIX 83、座標なし）、X の置換基が平面、8 配置、L.S. 0 | 基準の外は 0 |
| G | 群の PART に置換基が無い CH3、=CH2（PART 1 と 0） | 文と name.fcf の状態が shelxl と同じ（CH3: `H3A^a NOT BONDED TO SUITABLE ATOM FOR AFIX`、=CH2: `BAD AFIX  93`） |
| C | SWAT と DFIX 31・DANG 41 の目標が自由変数、使われない FVAR、L.S. 10 | 基準の外は 0（g と U と su を含む） |

## 5. 直す所の一覧（済み）

| # | 直す所 | 変えたファイル | 規則 | 状態 |
|---|---|---|---|---|
| A | SHEL の限界の順、反射が 0 になるときの文言 | `shelx/insfile.py`、`reflections.py`、`hklf5.py` | 小さい方を d_min、大きい方を d_max。0 反射は `NO REFLECTION DATA` | 済み |
| B | ISOR の特殊位置の検査を広げる | `restraints.py` | 等方性の原子は通す（0 行）。異方性は二回軸なら正の PART の番号に依らない | 済み |
| C | SWAT を EXTI と同じ `plain_path` に | `shelx/policy.py` | `plain_path=not is_hklf5(ins)`、SUMP・EXYZ・表にない AFIX/HFIX・13 と 83/147/163 の併用は止めたまま | 済み |
| D | PART を見た riding の H の相手の数え方（第 2 版: PART 0 の群、BIND、AFIX の m ごと、止める形。第 3 版: 数えない相手があるかで止める、n = 4、7、8、2 つの群の PART 0 の相手、X の置換基の PART） | `shelx/hydrogens.py`、`shelx/bonds.py`、`shelx/build.py`、`shelx/constraints.py`、`shelx/model.py`、`torsion.py` | §2.1 の 1〜5、§2.1.2〜2.1.4 | 済み |
| F | SWAT と restraint の目標の自由変数・使われない FVAR | — （`policy` は変えない。試験を足した） | §2.4 | 済み |
| E | 結合表の共有結合半径 | — | D-22 で差を受け入れる | 変えない（§2.5） |

D の注意（直し方）: `prune` は群ごとに数え、どの群も数えない結合だけを消す。別の PART の C が自分の群で使う結合は、ほかの PART の群が数えなくても残す。

## 6. 残る疑問

- LIST 6 の Fo² が全反射で同じ比だけ違う原因（D-133 の尺度の細部）。
- shelxl が H の群を PART 0 に置いたとき、相手に PART の番号が一番小さいものを選ぶ理由（番号 1 の特別扱いではなく、番号の小ささ）。規則は m = 1、2、3、4、8、9、13、14、16（n = 3）で確かめた（§2.1）。
- **ねじれ角・X–H 距離を精密化する群（n = 4、7、8）**: 数えない他の PART の相手のほうが近いか同じ距離の CH3（137、138）は収束後の位置が違う（§2.1.2。smtbx では再現できないので、名指しで止める）。ねじれ角の精密化が最小の手前で止まる理由（微分に使う相手）は shelxl の内部で、調べない。同じ親の 2 つの群で shelxl の p（`… and 31 / 30 parameters` の 2 つめ）が 1 つ少ないのは、数えない相手が無い形（ふつうの乱れたメチル）では結果に出ない（共有ではない）。p を shelxl に合わせるか、既知の差にするか（takanawa は 31）。
- **HFIX 137、AFIX 137（座標なし）のねじれ角の探索**: X の置換基が別々の PART にあっても、PART 0 の群と PART n の群で H の割り当て（H1、H2、H3 のどれか）は shelxl と同じで、位置の差は数 mÅ から 14 mÅ（ねじれ角の探索の刻みの差。PART に依らない既知の差）。
- **HFIX 83、AFIX 83（座標なし）の位置**: D-46 で比べない（水素結合の探索）。X の置換基が 2 つのとき、近い置換基がトランスだと、PART の無い形でも shelxl と違う（平面の X で R1 が 0.2684 と 0.2659、wR2 が 0.2108 と 0.1386。PART に依らない）。
- **座標つきの AFIX 33、83、133、137、147 で親の結合が 2 つ**（第 5 版で 33 と 133 も同じと分かった。AFIX 33 は座標があれば通るが、座標つきの CH3 が 2 つの結合を持つ形を shelxl は止めない）: shelxl は止まらず、takanawa は `BAD CONNECTIVITY OR GEOMETRY FOR AFIX` か `NOT BONDED TO SUITABLE ATOM FOR AFIX` で止まる（PART と無関係な既存の差。shelxl が H のどの相手を使うか比べていない）。
- 回る群（AFIX 137、138、147、148 と座標 0 の 37、38、87、88）の途中のサイクルの H の位置は shelxl と、L.S. 1 で 0.03 Å 以下、4 で 0.016 Å 以下、10 で 0.006 Å 以下違う（torsion の 1 サイクルの動きの差。収束後は 0.002 Å 以下）。spec §2 は収束後を比べる。
- **`hydroxyl_torsion_site`（座標 0 の OH のねじれ角の候補）は、`orientation` の基準でなく、X の置換基のうち最も近い炭素から測る**（炭素が無いときは最も近いもの）。`orientation` の基準（最も近いもの。炭素でなくてもよい）に替えると、`test_hydroxyl_compare.py` の 14 形が落ちる（カルボニルの環境 13 形（`test_one_acceptor_on_a_staggered_or_planar_position[carbonyl-180.0]` と `test_random_acceptors[0〜11-carbonyl]`）と、COD 2244034 の H2（0.011 Å。許し幅 0.002 Å））ので替えない。止まりの基準（`orientation`）と H の位置の基準は別（OH の位置は D-46 で比べない）。
- **サイクルの途中で、面（=CH2、座標のある CH3）の置換基が全部一直線になる形**: shelxl はサイクルの途中で `BAD AFIX 33`（93）の文で止まり（.res は 1 つ前のサイクルの状態、.fcf は空）、takanawa は最も近い置換基で最後まで回す（§2.1.4。5 形を比べた）。座標 0 の CH3 と HFIX 33 も、サイクルのあとの置き直しでは規則 B（0.999）で調べられる。takanawa が止めるには 1〜2 時間の作り込みが要る（サイクルのあとの規則 B の検査、前のサイクルの状態の .res、`_$n` の名前の文）。
- **X が親自身の写しで座標の無い OH（HFIX 83）**: H2O2 の O1 が 2 回軸の写し O1_$1 に結合し（X = O1_$1 に他の置換基が無い）、HFIX 83 を付けた 1 形で、shelxl は止まらず H を置き（`Conformation determined by O1_$1 H1`）、takanawa は `H1 NOT BONDED TO SUITABLE ATOM FOR AFIX` で止まる。同じ形の CH3（エタンの HFIX 33）は両方が `H1A NOT BONDED …` で止まる。X が別の原子の写しの OH は shelxl も止まる（§2.1.4）。調べていない（1 形だけ）。
- **一部の H だけが 0 0 0 の群**: AFIX 24、28、34、37、38、94、98 は、距離とねじれ角の出発を最初の H（m = 2 は 2 つめ）の座標から取るので、0 0 0 だと原点から始まっていた（X–H が 10.4 Å、AFIX 37 でねじれ角が 0.08 Å）。takanawa は断る（`policy.py`。`hfix.md` §3）。shelxl がどう置くかは比べていない（原点の位置に依る、と `hfix.md` §3 にある）。n = 3 は置き直されるので影響が無く、断らない。
- 親が 3 つ以上の PART に結合し、BIND が足す PART が親の相手の PART の一部だけの形（例: PART 1・2・3 に結合し `BIND 1 2`）は、shelxl は通すが smtbx の conformer で表せないので止める。負の PART の BIND（`BIND -1 -2`）も同じ。
- shelxl の `Bond(s) to … ignored in idealizing H-atoms attached to …` の警告（数えない相手がある群）を takanawa が書かない（表示だけ）。
- 2530724 の CH3 の H の名前の並びと収束した後の su の差（I-9・I-22）。収束まで回していない。
- 反射が 0 になって止まるときの .lst の行（§2.3）の、shelxl との差（表示だけ）。
