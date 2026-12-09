# 段階 3・4 の差分試験（step 29 の残り 5、D57）

基準: main `45759f2c`、spec v1.93、SHELXL 2025/1、ブランチ `stage4/diff-tests`。製品（`src/takanawa/` の `dev/` の外）、spec、plan、decisions は変えない。生成器は `scripts/dev/differential_stage34.py`、試験は `tests/shelxl/test_differential_stage34.py`、入力と出力は git の外の `out/diff29/`。

段階 2 の差分試験（`differential-stage2.md`、step 19-4）を、段階 3・4 の機能（spec §1.2、§5、§13.1 の D-91〜D-112）に広げる。合格の基準、分け方の優先順、集計の表の形は 19-4 に合わせる。

## 事前登録（shelxl を回す前にコミットした）

### 1. 入力と seed の集合

- seed は **0〜95 の 96 入力**。seed ごとに、晶系（三斜〜立方、中心対称と非中心対称）、段階 3・4 の主な機能 1 つ（F1〜F12）、それと両立する 2 つ目の機能（0〜1 個）、段階 2 の restraint（0〜3 個）、ときどき PART／FVAR／SUMP、HFIX、OMIT、SHEL、XNPD、ANIS、TEMP、CONN・BIND、DAMP、HKLF の s、WGHT の a b を組み合わせる。主な機能の形（どの原子に何を付けるか）は spec と前の点検（`silent-input-audit-3.md`）の受け付ける形に合わせた。
- 分子は、前の調査で使った 6 原子の模型（C1〜C5、O6。C3 は結合 3 本。異方性の U）を 1 つか 2 つ（C1〜O12）、対称要素から離して無作為に置いたもの。どの原子も、特殊位置の原子（意図したもの）を除き、ほかの原子と自分の対称像から 2.5 Å（高対称の群の 12 原子は 2.3 Å）以上離す。tetragonal と hexagonal のセルは 18 × 18 × 20 と 18 × 18 × 19 Å、cubic は 18 Å（6 原子、等方性）。
- 反射は「真の」模型から作る: 効き（反転双晶の分率 0.3、一般の双晶の BASF、消衰 0.05、SWAT の g 0.5・U 3.0）を入れ、精密化は座標を約 0.05 Å（分率に直した値）、U を約 8%、効きの値（BASF、EXTI など）を少しずらした入力から始める。SWAT だけは、g と U が少数の低角の反射で決まるので、始めの値を真の値に置く（前の点検と同じ。ずらすと g か U が負になって止まる入力が出た）。ノイズは、ふつうは σ = 0.10 I + 5（段階 2 と同じ）、反転双晶と消衰と一般の双晶は 3% + 2、SWAT は 3% + 2。
- **生成の時点での検査**（下の 9）: (a) 意図しない特殊位置が無い（`build` の特殊位置の判定が、意図した原子だけ）、(b) 結合の距離がもっともらしい（最短 1.267 Å、模型の C3＝C4。特殊位置の鎖は 1.39〜1.60 Å）、(c) takanawa の受け付けの検査（`job.refine_files(strict=True)`）を通る。

### 2. 機能 F1〜F12 の割当

| 機能 | seed | 入力の形 |
|---|---|---|
| F1 EADP（異方性・等方性） | 0〜6 | 2 原子（異方性、等方性）。riding H の親、PART の成分どうし、PART 0 の親に PART 1 の隣 |
| F2 EXYZ＋EADP（混合席） | 7〜13 | C5 と O6 の同じ席。占有率は固定 10.5、自由変数 21 と −21、PART 1・2 の自由変数（SUMP）。EXYZ の 2 つ目の原子は 1 つ目と同じ EADP の群（D-112） |
| F3 係数つき U | 14〜21 | 異方性（対角を 1 つか 2 つの自由変数、残りは 10）、等方性。FVAR が占有率や SUMP と共有 |
| F4 一部だけ固定の Uij | 22〜32 | C4 の U23（ほか 1〜2 欄）が 10 + p |
| F5 一部だけ固定の座標 | 33〜39 | C2 の x、xy、yz、xz、y（10 + p）。非極性の群だけ。二回軸の上の原子（39）。AFIX 23 の H（37）、PART 1 21（38） |
| F6 特殊位置の原子と restraint | 40〜46 | 二回軸（P2）、対称心（P-1）、鏡面（Pm）の上の C1。DELU、RIGU、SIMU、ISOR、FLAT、SAME、CHIV |
| F7 特殊位置の近くの負の PART | 47〜52 | C2 が二回軸（鏡面）から 0.06 Å、PART −1。DFIX、AFIX 23、EXTI、SWAT |
| F8 AFIX の形の当てはめ | 53〜62 | m = 5、6 の n = 6・9。群は対称要素から離して置く。61・62 は m = 10、11（spec はエラーのまま）で、拒否を確かめるだけ |
| F9 反転双晶 | 63〜71 | TWIN／BASF 0.3。非中心対称の群 |
| F10 一般の双晶 | 72〜77 | 行列 `0 1 0 1 0 0 0 0 -1`（n = 2、−4、BASF あり・なし）と `0 -1 0 1 -1 0 0 0 1`（n = 3）。EXTI、SUMP、DAMP |
| F11 EXTI | 78〜85 | 中心対称・非中心対称、立方晶（85）、対称心を SYMM で書く（83） |
| F12 SWAT | 86〜95（と 52。93 は F6 の二回軸の上の原子と重なる。登録の後に、「と 93」の重複を外した表記） | 同上。特殊位置（93）、対称心を SYMM で書く（88、95） |

### 3. seed の表（`--list`、`--table`）

機能の欄の書式は `名前(オプション)`。`misc(...)` は、その他の命令（xnpd、bind、conn、omit_hkl `OMIT 1 0 0`、omit_s `OMIT -3 100`、shel `SHEL 10 1.3`、anis `ANIS C5 O6`、temp `TEMP -100`、damp `DAMP 5 10`、hklf_s `HKLF 4 .5`、wght_ab `WGHT .1 2`）。restraint の `*` は、原子を名指した行（seed の入力に書いてある）、数字の 2 は 2 つ目の分子（C7〜O12）に付けたもの。`part(fix)` は C7 が PART 1 10.5、C8 が PART 2 10.5、`part(dis)` は C7 が PART 1 21、C8 が PART 2 31 と `SUMP 1 .01 1 2 1 3`、`part(one)` は C3 だけ PART 1。短い回は L.S. 0 を受け付けないもの（EXYZ、TWIN）が 1、ほかは 0。

| seed | 空間群 | 機能 | restraint | 短い回 | 反射数 | takanawa の受け付け（L.S. 100 の収束） |
|---:|---|---|---|---:|---:|---|
| 0 | P -1 | eadp | DELU ISOR | 0 | 4768 | 受け付け、収束 |
| 1 | P 1 21/c 1 | eadp(iso=True), hfix, part(one) | DFIX | 0 | 2486 | 受け付け、収束 |
| 2 | P b c a | eadp, misc(xnpd) | SIMU | 0 | 1322 | 受け付け、収束 |
| 3 | P 1 | eadp, misc(bind) | DFIX DANG | 0 | 9536 | 受け付け、収束 |
| 4 | P 21 21 21 | part(dis), eadp(names=('C7', 'C8')), hfix | RIGU | 0 | 2643 | 受け付け、収束 |
| 5 | P 4/m | part(fix), eadp(names=('C7', 'C8')) | SADI ISOR | 0 | 2675 | 受け付け、収束 |
| 6 | P a -3 | eadp(iso=True) | DFIX CHIV | 0 | 770 | 受け付け、収束 |
| 7 | P -1 | exyz(occ=fix) | DFIX2 | 1 | 4768 | 受け付け、収束 |
| 8 | P 1 21/c 1 | exyz(occ=fv) | ISOR | 1 | 2486 | 受け付け、収束 |
| 9 | P b c a | exyz(occ=part) | RIGU2 | 1 | 1322 | 受け付け、収束 |
| 10 | P 2 2 2 | exyz(occ=fix), anisbase | DELU | 1 | 2663 | 受け付け、収束 |
| 11 | P 4/m | exyz(occ=fv) | DANG | 1 | 2675 | 受け付け、収束 |
| 12 | P -3 | exyz(occ=fv), hfix | SIMU2 | 1 | 2817 | 受け付け、収束 |
| 13 | P 21 21 21 | exyz(occ=fix), misc(omit_hkl) | DFIX2 ISOR2 | 1 | 2643 | 受け付け、収束 |
| 14 | P -1 | cu | DELU | 0 | 4768 | 受け付け、収束 |
| 15 | P 1 21/c 1（対称心を SYMM で書く） | cu, cui(name=C2) | ISOR | 0 | 2486 | 受け付け、収束 |
| 16 | P b c a | cu, fvsof(fv=2) | DFIX | 0 | 1322 | 受け付け、収束 |
| 17 | P 1 | cu(kind=aniso2), hfix | SIMU | 0 | 9536 | 受け付け、収束 |
| 18 | P 1 21 1 | cui(name=C2,true=1.0,start=0.9), sump_u | DFIX | 0 | 4970 | 受け付け、収束 |
| 19 | P 41 21 2 | cu, part(fix) | RIGU SIMU FLAT | 0 | 2561 | 受け付け、収束 |
| 20 | P -3 | cu, pfu | ISOR | 0 | 2817 | 受け付け、収束 |
| 21 | P 21 3 | cui(name=C2) | DFIX DANG | 0 | 1539 | 受け付け、収束 |
| 22 | P -1 | pfu, cui(name=C2) | DELU | 0 | 4768 | 受け付け、収束 |
| 23 | P 1 21/c 1 | pfu, eadp(names=('C2', 'C3')) | DFIX | 0 | 2486 | 受け付け、収束 |
| 24 | P b c a | pfu, fvsof | SIMU* | 0 | 1322 | 受け付け、収束 |
| 25 | P 1 | pfu, part(fix) | DFIX* DANG | 0 | 9536 | 受け付け、収束 |
| 26 | P 1 21 1 | pfu(fixed=('U13', 'U12')) | DFIX ISOR* | 0 | 4970 | 受け付け、収束 |
| 27 | P 4/m | pfu, part(dis) | RIGU | 0 | 2675 | 受け付け、収束 |
| 28 | P -3 | pfu, hfix | DELU* | 0 | 2817 | 受け付け、未収束 |
| 29 | P 2 2 2 | pfu | DELU RIGU* | 0 | 2663 | 受け付け、収束 |
| 30 | P 21 21 21 | pfu | SIMU* ISOR* | 0 | 2643 | 受け付け、収束 |
| 31 | P 6/m | pfu(fixed=('U22',)) | DFIX SADI | 0 | 1478 | 受け付け、収束 |
| 32 | P 41 21 2 | pfu(fixed=('U23', 'U13')) | FLAT DANG | 0 | 2561 | 受け付け、収束 |
| 33 | P -1 | pfx | - | 0 | 4768 | 受け付け、収束 |
| 34 | P 1 21/c 1 | pfx(fixed=xy) | DFIX* | 0 | 2486 | 受け付け、収束 |
| 35 | P b c a | pfx(fixed=yz) | DELU* | 0 | 1322 | 受け付け、収束 |
| 36 | P 21 21 21 | pfx(fixed=xz), eadp(names=('C2', 'C3')) | - | 0 | 2643 | 受け付け、収束 |
| 37 | P 4/m | pfx, afix_h | - | 0 | 2675 | 受け付け、収束 |
| 38 | P -3 | pfx(fixed=y), part_one_fv | - | 0 | 2817 | 受け付け、収束 |
| 39 | P 2 2 2 | sp(element=axis), pfx_axis | - | 0 | 2663 | 受け付け、収束 |
| 40 | P 1 2 1 | sp(element=axis) | DELU | 0 | 4984 | 受け付け、収束 |
| 41 | P 1 2 1 | sp(element=axis) | RIGU* ISOR* | 0 | 4984 | 受け付け、収束 |
| 42 | P 1 2 1 | sp(element=axis) | SIMU* SAMEV | 0 | 4984 | 受け付け、収束 |
| 43 | P 1 2 1 | sp(element=axis) | FLAT CHIV* | 0 | 4984 | 受け付け、収束 |
| 44 | P -1 | sp(element=inversion) | ISOR* DELU | 0 | 4768 | 受け付け、収束 |
| 45 | P 1 m 1 | sp(element=mirror) | ISOR* SADI | 0 | 5245 | 受け付け、収束 |
| 46 | P 1 2 1 | sp(element=axis), hfix | RIGU | 0 | 4984 | 受け付け、収束 |
| 47 | P 1 2 1 | np | DFIX* | 0 | 4984 | 受け付け、収束 |
| 48 | P 1 2 1 | np, hfix | - | 0 | 4984 | 受け付け、収束 |
| 49 | P 1 m 1 | np(element=near_mirror) | - | 0 | 5245 | 受け付け、収束 |
| 50 | P 1 2 1 | np(sof=10.5) | - | 0 | 4984 | 受け付け、収束 |
| 51 | P 1 2 1 | np, exti | - | 0 | 2032 | 受け付け、収束 |
| 52 | P 1 2 1 | np, swat | - | 0 | 3834 | 受け付け、収束 |
| 53 | P -1 | afix(m=5,n=6) | - | 0 | 4768 | 受け付け、収束 |
| 54 | P 1 21/c 1 | afix(m=6,n=6) | - | 0 | 2486 | 受け付け、収束 |
| 55 | P b c a | afix(m=6,n=9) | - | 0 | 1322 | 受け付け、収束 |
| 56 | P 1 | afix(m=5,n=9) | - | 0 | 9536 | 受け付け、収束 |
| 57 | P 21 21 21 | afix(m=6,n=6,hydrogen=True) | - | 0 | 2643 | 受け付け、収束 |
| 58 | P 4/m | afix(m=6,n=9,d=1.4) | - | 0 | 2675 | 受け付け、収束 |
| 59 | P -3 | afix(m=5,n=6) | - | 0 | 2817 | 受け付け、収束 |
| 60 | P 41 21 2 | afix(m=6,n=6) | - | 0 | 2561 | 受け付け、収束 |
| 61 | P -1 | afix(m=10,n=6) | - | 0 | 4768 | refused: takanawa does not fit this AFIX 106 group yet (C31, C32, C33, C34, C35 |
| 62 | P -1 | afix(m=11,n=6) | - | 0 | 4768 | refused: takanawa does not fit this AFIX 116 group yet (C31, C32, C33, C34, C35 |
| 63 | P 1 | itwin | DFIX | 1 | 7376 | 受け付け、未収束 |
| 64 | P 1 21 1 | itwin, part(fix) | RIGU DELU | 1 | 3822 | 受け付け、収束 |
| 65 | P 21 21 21 | itwin, misc(shel) | DELU SIMU | 1 | 2043 | 受け付け、収束 |
| 66 | P 41 21 2 | itwin, misc(omit_s) | ISOR | 1 | 1968 | 受け付け、収束 |
| 67 | P 3 | itwin, misc(omit_hkl), misc(conn) | SADI | 1 | 4300 | 受け付け、収束 |
| 68 | P 21 3 | itwin, anisbase, misc(anis), hfix, misc(temp) | DFIX | 1 | 1187 | 受け付け、収束 |
| 69 | P 1 21 1 | itwin, misc(bind), misc(damp) | DANG | 1 | 3822 | 受け付け、収束 |
| 70 | P 1 | itwin, hfix, sump_basf | FLAT | 1 | 7376 | 受け付け、収束 |
| 71 | P 3 | itwin, misc(hklf_s) | DFIX ISOR | 1 | 4300 | 受け付け、収束 |
| 72 | P 21 21 21 | gtwin(form=A2) | - | 1 | 1178 | 受け付け、収束 |
| 73 | P 21 21 21 | gtwin(form=A2s,basf=False) | - | 1 | 1178 | 受け付け、収束 |
| 74 | P 21 21 21 | gtwin(form=A4), exti(start=0.02,true=0.03) | - | 1 | 909 | 受け付け、収束 |
| 75 | P -1 | gtwin(form=B3) | - | 1 | 1333 | 受け付け、収束 |
| 76 | P -1 | gtwin(form=B3), sump_gtwin | - | 1 | 1333 | 受け付け、収束 |
| 77 | P 21 21 21 | gtwin(form=A2), misc(damp) | - | 1 | 1178 | 受け付け、収束 |
| 78 | P -1 | exti, part(one) | DFIX | 0 | 3688 | 受け付け、収束 |
| 79 | P 1 21/c 1 | exti, anisbase, misc(anis) | DELU | 0 | 1911 | 受け付け、収束 |
| 80 | P 1 | exti, misc(omit_s) | DFIX | 0 | 3688 | 受け付け、未収束 |
| 81 | P b c a | exti, misc(shel) | SIMU | 0 | 1021 | 受け付け、収束 |
| 82 | P 21 21 21 | exti, misc(hklf_s) | RIGU | 0 | 1197 | 受け付け、収束 |
| 83 | P -1（対称心を SYMM で書く） | exti | DELU | 0 | 3688 | 受け付け、収束 |
| 84 | P 4/m | exti, misc(wght_ab) | SIMU | 0 | 2064 | 受け付け、収束 |
| 85 | P a -3 | exti | DFIX | 0 | 594 | 受け付け、収束 |
| 86 | P -1 | swat, part(one) | DFIX | 0 | 3688 | 受け付け、収束 |
| 87 | P 1 | swat, anisbase, misc(anis) | DELU | 0 | 7376 | 受け付け、収束 |
| 88 | P 1 21/c 1（対称心を SYMM で書く） | swat, misc(omit_s) | DFIX | 0 | 1911 | 受け付け、収束 |
| 89 | P b c a | swat, misc(shel) | SIMU | 0 | 1021 | 受け付け、収束 |
| 90 | P 21 21 21 | swat, misc(hklf_s) | DANG | 0 | 2043 | 受け付け、収束 |
| 91 | P 4/m | swat, misc(wght_ab) | SADI | 0 | 2064 | 受け付け、収束 |
| 92 | P 1 21 1 | swat, eadp | DELU ISOR | 0 | 3822 | 受け付け、収束 |
| 93 | P 1 2 1 | sp(element=axis), swat | DELU | 0 | 3834 | 受け付け、収束 |
| 94 | P -3 | swat, hfix | DFIX | 0 | 2150 | 受け付け、収束 |
| 95 | P -1（対称心を SYMM で書く） | swat | DELU | 0 | 3688 | 受け付け、収束 |

### 4. 「確かめていないこと」の組の割当

`silent-input-audit-3.md` の「確かめていないこと」の組を、`--pairs` が数えて割り当てた seed（どちらの特徴も入力にある seed。すべての組に 1 つ以上ある）。

| 組 | seed |
|---|---|
| pfu × cu | 20 |
| pfu × cui | 22 |
| pfu × eadp | 23 |
| pfu × fvsof | 24 |
| pfu × part | 25 27 |
| pfu × DELU | 22 28 29 |
| pfu × DFIX | 23 25 26 31 |
| pfu × SIMU | 24 30 |
| pfu × ISOR | 20 26 30 |
| pfu × sump | 27 |
| pfu × hfix | 28 |
| eadp × SIMU | 2 12 |
| eadp × DFIX | 1 3 6 7 13 23 |
| eadp × sump | 4 9 |
| eadp × part | 1 4 5 9 |
| hfix × part | 1 4 |
| hfix × sump | 4 70 |
| hfix × fvsof | 12 |
| part × DFIX | 1 25 78 86 |
| part × DANG | 25 |
| part × SADI | 5 |
| part × FLAT | 19 |
| part × SIMU | 19 |
| part × ISOR | 5 |
| part × DELU | 64 |
| part × RIGU | 4 9 19 27 64 |
| ls0 × pfx | 33 34 35 36 37 38 |
| ls0 × cu | 14 15 16 17 19 20 |
| itwin × part | 64 |
| itwin × shel | 65 |
| itwin × omit_hkl | 67 |
| itwin × omit_s | 66 |
| itwin × conn | 67 |
| itwin × bind | 69 |
| itwin × anis | 68 |
| itwin × temp | 68 |
| exti × part | 78 |
| exti × anis | 79 |
| exti × omit_s | 80 |
| exti × shel | 81 |
| exti × hklf_s | 82 |
| exti × wght_ab | 84 |
| swat × part | 86 |
| swat × anis | 87 |
| swat × omit_s | 88 |
| swat × shel | 89 |
| swat × hklf_s | 90 |
| swat × wght_ab | 91 |

ほかに、立方晶（収束する例）は seed 6、21、85。AFIX を書いた入力（座標つき）は 37（AFIX 23 の H）と 53〜60（形の当てはめ）、対称心を LATT −1 と SYMM で書いた入力は 15、83、88、95。

### 5. 合格の基準（19-4 の「結論」と同じ）

短い回と L.S. 100 の**両方**で、§2 の比べ（`takanawa.dev.compare`）の失敗が 0、restraint の数が同じ、比べた項目が 1 以上、L.S. 100 で両方が収束（`probe_dfix_final.converged`: takanawa の最後の shift/su が 1e-4 未満、shelxl の表示が 0.001 以下）。CGLS は使わない。短い回の比べは、統計量（R1、wR2、GooF、反射数、パラメータ数、restraint の数）だけ。

### 6. 分け方（優先順）

合格、既知の差（spec §13.1 の I-xx と D-22。ID と記述が合うことを書く）、新しい差（結果に響く。対照で最小の組を探す）、表示だけの差（短い回の R1 の末尾の桁など）、未収束（両方か片方）、範囲内の入力を takanawa が止めた（ガードが狭い）／生成器の不備、実行エラー。登録の後に生成器を変えてよいのは、入力が不正だった（生成器の不備）ときだけ。どの seed をなぜ直したかをここに書き、その seed だけ回し直す。差を消すために入力を変えない。

### 7. 短い回（L.S. 0 を受け付けない機能）

EXYZ（shelxl が L.S. 0 から戻らない）と TWIN（takanawa が L.S. 0 を受け付けない）の seed は、L.S. 0 の代わりに **L.S. 1** で回す（F2: 7〜13、F9: 63〜71、F10: 72〜77）。L.S. 1 の比べは統計量だけで、合否の数え方は L.S. 0 と同じ。

### 8. 範囲外として確かめるだけの seed

seed 61（AFIX 106、m = 10）と 62（AFIX 116、m = 11）は、spec §6.4 で m = 10、11 は「エラーのまま」。takanawa が `takanawa does not fit this AFIX 106 group yet` のように止めることだけを確かめ、shelxl は回さない（範囲外のエラーを合格と数えない）。

### 9. 登録の前の調整（takanawa だけで行った。shelxl は回していない）

生成器は、受け付けと収束を見るために takanawa だけで何度か回した（`--check`）。直したのは次の生成器の不備で、いずれも入力が不正だった（shelxl との差を見て直したものは無い）。

- 分子の置き方の検査が、格子の並進で重なる像を数えていなかった（原子が 0.7 Å まで近づく入力が出た）。像の距離を並進つきで数えるようにした。入力の反射は、模型が変わったら作り直す（模型の写しと一緒に保存）。
- 正方・六方の 12 原子はセルに入らなかった（対称の像が 2.3 Å 以内に来る）ので、セルを 18 × 18 × 20、18 × 18 × 19 Å にした。六方の seed 31 は 6 原子。
- seed 5: PART 2 の C8 に HFIX 23（`BAD AFIX 23 CONNECTIVITY OR PART NUMBERS: C8^b BONDS TO C9`、C8 は PART 1 の C7 と結ばないので隣が 1 つ）。HFIX を PART の隣に置く形は、seed 1 の `HFIX 23 C2` に C3 を PART 1 にした形（PART 0 の親に PART 1 の隣）に移した。
- seed 37: AFIX 23 の H の座標を、固定の欄の符号（10 + p）のまま計算した（`multiple atoms with partly fixed coordinates`）。p の値で計算するようにした。
- seed 49（鏡面の近くの負の PART）に DFIX を付けたら `takanawa does not support distance_restraints with negative PART atom C2 near symmetry m`。build.py は、近くの対称が二回軸のときだけ DFIX を受け付ける。spec の §6.2 の文は対称の種類を分けていない（ガードが spec の文より狭い。下の「takanawa が止めた範囲内の入力」）。seed 49 の restraint は外した。
- SWAT の seed 90、91 が `SWAT: g would become −0.0069 in cycle 1, below 0`（spec で エラー と書いた入力）。低角の反射が少なく g と U が決まらなかったので、真の g を 0.5 にし、始めの値を真の値に置き、反射のノイズを 3% + 2 にした。
- takanawa が L.S. 100 で収束しなかった入力が 3 つ（seed 28: P−3、pfu、HFIX、DELU。seed 63: P1、反転双晶、DFIX。seed 80: P1、EXTI、OMIT、DFIX）。そのまま登録する（未収束として数える）。
- 試験の外で shelxl を回したのは、道具の動作の確かめで段階 2 の seed 3（L.S. 100）を 1 回だけ。この作業の 300 回の上限に数える。

### 10. shelxl の回数の予算

96 入力のうち 61、62 を除く 94 入力 × 2 サイクル数 = 188 回、道具の確かめ 1 回、対照と回し直しに 100 回ほど（合計 300 回までの上限）。回数は `out/diff29/shelxl_runs.txt` に 1 行ずつ残す。

## 結果

回し方: 0〜95 の 96 入力のうち、61・62 を除く 94 入力を、短い回と L.S. 100 で shelxl（`-t1`、`SHELXL_MEM=2g`、鍵つき）と takanawa に回した（188 回）。数字は `PYTHONPATH=src:scripts/dev env/bin/python scripts/dev/differential_stage34.py --summary` と、`out/diff29/runs/` の JSON から。

### 登録の後に直したもの

- **seed 74（生成器の不備）**: 一般の双晶 n = −4 に EXTI を足す機能が、双晶のデータを消衰だけのデータに置き換えていた（データに双晶が無いのに TWIN／BASF を精密化する入力）。双晶の混ぜた強度に消衰を掛けるデータに直し、seed 74 だけ回し直した（2 回）。最初の入力は `out/diff29/runs-defect/` に残した。その入力で観測した takanawa の R1 の nan は、下の「新しい差」の 4（登録の外）に書く。
- **restraint の数の判定（判定の道具の不備）**: 登録の後の判定は、`run_case` の JSON の `n_restraints`（比べた後に読んだ takanawa の `tk.refinement.n_restraints`）を shelxl の数と比べていた。SWAT の 10 入力（86〜95、L.S. 100）でこの数が takanawa 0〜3、shelxl 1〜12 になり、旧い判定なら 86〜95 の 10 入力が候補になった（短い回は候補なし）。原因は、`compare._parameters` の後で `tk.refinement.n_restraints` が変わること（seed 89 で、比べの前に 12、後に 0。原因の詳細は未確認）。.res の REM 行（`using N restraints`）は、188 組（94 入力 × 2）のすべてで shelxl と takanawa が同じで、.res の数は前から正しかった。判定は比べの行 `restraints`（shelxl の .lst の数と、比べの前に読んだ takanawa の数。全入力の全サイクルで一致）で行い、保存した JSON から判定し直した（shelxl は回し直していない）。JSON の `n_restraints` の欄は SWAT で誤るので、`--summary` の欄は比べの行の値に替えた（JSON は直していない）。
- **短い回（L.S. 1）**: 下の「既知の差 I-28」。登録の判定は変えず、補足の回を足した。

### 集計（96 入力）

| 分類 | 登録の 96 | 登録の外 | seed |
|---|---:|---:|---|
| 合格（短い回と L.S. 100 の両方） | 45 | | 表のとおり |
| 既知の差 I-9（極性の群の原点） | 21 | | 3、17、18、25、26、40〜43、45〜52、56、87、92、93（49 は登録の入力（DFIX を外した版）の結果） |
| 既知の差 I-28（L.S. 1 の最初の周期） | 19 | | 7、9〜13（F2）、64〜68、70〜77（F9・F10）。うち 64、67、70、71 は L.S. 100 で I-9 も出る |
| 既知の差 D-22（結合半径） | 1 | | 5 |
| 新しい差 | 3 | 1 | 2、8、69。登録の外は 74 の最初の版（R1 の nan。範囲内の入力、下の 4） |
| 表示だけの差 | 2 | | 15、82 |
| 未収束（両方） | 3 | | 28、63、80（両方が L.S. 100 で収束しない。63 は短い回も I-28） |
| 範囲外（spec どおり拒否。shelxl は回していない） | 2 | | 61、62 |
| 範囲内の入力を takanawa が止めた | 0 | 1 | 登録の外は 49 の DFIX の版（下の「takanawa が止めた範囲内の入力」） |
| shelxl の実行エラー | 0 | | |
| 合計 | 96 | 2 | |

重なる分類は、新しい差があればそれに、未収束（両方）があればそれに、そうでなければ既知の差に数えた（新しい差を既知の差に埋めない）。既知の差 I-9 は、この表の 21 と、I-28 と重なる 4 入力（64、67、70、71。I-28 の行に入れた）を合わせた 25（下の「既知の差」の I-9 は 25）。

**機能ごと**（主な機能の seed。合格は両方、L.S. 100 だけは短い回が既知の差か表示だけの差の入力を含む）:

| 機能 | 入力数 | 合格 | L.S. 100 で合格 | そのほか |
|---|---:|---:|---:|---|
| F1 EADP | 7 | 4 | 4 | 新 1（seed 2）、I-9 1（3）、D-22 1（5） |
| F2 EXYZ＋EADP | 7 | 0 | 6 | I-28 6、新しい差 1（8、EXYZ の ISOR の σ） |
| F3 係数つき U | 8 | 5 | 6 | I-9 2（17、18）、表示 1（15） |
| F4 一部だけ固定の Uij | 11 | 8 | 8 | I-9 2（25、26）、未収束（両方）1（28） |
| F5 一部だけ固定の座標 | 7 | 7 | 7 | |
| F6 特殊位置の原子と restraint | 7 | 1 | 1 | I-9 6（二回軸 5、鏡面 1。すべて極性の群） |
| F7 特殊位置の近くの負の PART | 6 | 0 | 0 | I-9 6（すべて極性の群 P2、Pm） |
| F8 AFIX の形の当てはめ | 10 | 7 | 7 | I-9 1（56、P1）、範囲外 2（m = 10、11） |
| F9 反転双晶 | 9 | 0 | 3 | I-28 7、新 1（69）、未収束（両方）1（63） |
| F10 一般の双晶 | 6 | 0 | 6 | I-28 6 |
| F11 EXTI | 8 | 6 | 7 | 表示 1（82）、未収束（両方）1（80） |
| F12 SWAT | 10 | 7 | 7 | I-9 3（87、92、93） |

L.S. 100 で合格は 62 入力、短い回で合格は 70 入力。

### seed ごとの表

数は shelxl/takanawa（restraint の数。短い回と L.S. 100 の順）、失敗は §2 の比べの失敗（比較器の件数。未収束の入力の値は最終値の差に数えない）、収束は L.S. 100 の双方（takanawa の最後の shift/su が 1e-4 未満、shelxl の表示が 0.001 以下）。

| seed | 空間群 | 機能 | restraint | 数 短 / 100 | 収束 | 失敗 短 / 100 | 分類 |
|---:|---|---|---|---|---|---:|---|
| 0 | P -1 | eadp | DELU ISOR | 7/7 / 7/7 | 双方収束 | 0 / 0 | 合格 |
| 1 | P 1 21/c 1 | eadp(iso=True), hfix, part(one) | DFIX | 1/1 / 1/1 | 双方収束 | 0 / 0 | 合格 |
| 2 | P b c a | eadp, misc(xnpd) | SIMU | 12/12 / 12/12 | 双方収束 | 0 / 4 | 新しい差 |
| 3 | P 1 | eadp, misc(bind) | DFIX DANG | 2/2 / 5/5 | 双方収束 | 0 / 72 | 既知の差：I-9 |
| 4 | P 21 21 21 | part(dis), eadp(names=('C7', 'C8')), hfix | RIGU | 4/4 / 4/4 | 双方収束 | 0 / 0 | 合格 |
| 5 | P 4/m | part(fix), eadp(names=('C7', 'C8')) | SADI ISOR | 7/7 / 7/7 | 双方収束 | 0 / 10 | 既知の差：D-22 |
| 6 | P a -3 | eadp(iso=True) | DFIX CHIV | 2/2 / 2/2 | 双方収束 | 0 / 0 | 合格 |
| 7 | P -1 | exyz(occ=fix) | DFIX2 | 1/1 / 1/1 | 双方収束 | 5 / 0 | 既知の差：I-28 |
| 8 | P 1 21/c 1 | exyz(occ=fv) | ISOR | 6/6 / 6/6 | 双方収束 | 5 / 2 | 新しい差：EXYZ の ISOR の σ（短い回は I-28） |
| 9 | P b c a | exyz(occ=part) | RIGU2 | 4/4 / 4/4 | 双方収束 | 5 / 0 | 既知の差：I-28 |
| 10 | P 2 2 2 | exyz(occ=fix), anisbase | DELU | 1/1 / 1/1 | 双方収束 | 5 / 0 | 既知の差：I-28 |
| 11 | P 4/m | exyz(occ=fv) | DANG | 1/1 / 1/1 | 双方収束 | 5 / 0 | 既知の差：I-28 |
| 12 | P -3 | exyz(occ=fv), hfix | SIMU2 | 12/12 / 12/12 | 双方収束 | 5 / 0 | 既知の差：I-28 |
| 13 | P 21 21 21 | exyz(occ=fix), misc(omit_hkl) | DFIX2 ISOR2 | 7/7 / 7/7 | 双方収束 | 5 / 0 | 既知の差：I-28 |
| 14 | P -1 | cu | DELU | 1/1 / 1/1 | 双方収束 | 0 / 0 | 合格 |
| 15 | P 1 21/c 1（対称心を SYMM で書く） | cu, cui(name=C2) | ISOR | 6/6 / 6/6 | 双方収束 | 1 / 0 | 表示だけの差 |
| 16 | P b c a | cu, fvsof(fv=2) | DFIX | 1/1 / 1/1 | 双方収束 | 0 / 0 | 合格 |
| 17 | P 1 | cu(kind=aniso2), hfix | SIMU | 12/12 / 15/15 | 双方収束 | 0 / 74 | 既知の差：I-9 |
| 18 | P 1 21 1 | cui(name=C2,true=1.0,start=0.9), sump_u | DFIX | 2/2 / 3/3 | 双方収束 | 0 / 24 | 既知の差：I-9 |
| 19 | P 41 21 2 | cu, part(fix) | RIGU SIMU FLAT | 16/16 / 16/16 | 双方収束 | 0 / 0 | 合格 |
| 20 | P -3 | cu, pfu | ISOR | 6/6 / 6/6 | 双方収束 | 0 / 0 | 合格 |
| 21 | P 21 3 | cui(name=C2) | DFIX DANG | 2/2 / 2/2 | 双方収束 | 0 / 0 | 合格 |
| 22 | P -1 | pfu, cui(name=C2) | DELU | 0/0 / 0/0 | 双方収束 | 0 / 0 | 合格 |
| 23 | P 1 21/c 1 | pfu, eadp(names=('C2', 'C3')) | DFIX | 1/1 / 1/1 | 双方収束 | 0 / 0 | 合格 |
| 24 | P b c a | pfu, fvsof | SIMU* | 18/18 / 18/18 | 双方収束 | 0 / 0 | 合格 |
| 25 | P 1 | pfu, part(fix) | DFIX* DANG | 2/2 / 5/5 | 双方収束 | 0 / 44 | 既知の差：I-9 |
| 26 | P 1 21 1 | pfu(fixed=('U13', 'U12')) | DFIX ISOR* | 7/7 / 8/8 | 双方収束 | 0 / 14 | 既知の差：I-9 |
| 27 | P 4/m | pfu, part(dis) | RIGU | 4/4 / 4/4 | 双方収束 | 0 / 0 | 合格 |
| 28 | P -3 | pfu, hfix | DELU* | 1/1 / 1/1 | なし | 0 / 1 | 未収束（両方） |
| 29 | P 2 2 2 | pfu | DELU RIGU* | 4/4 / 4/4 | 双方収束 | 0 / 0 | 合格 |
| 30 | P 21 21 21 | pfu | SIMU* ISOR* | 18/18 / 18/18 | 双方収束 | 0 / 0 | 合格 |
| 31 | P 6/m | pfu(fixed=('U22',)) | DFIX SADI | 2/2 / 2/2 | 双方収束 | 0 / 0 | 合格 |
| 32 | P 41 21 2 | pfu(fixed=('U23', 'U13')) | FLAT DANG | 2/2 / 2/2 | 双方収束 | 0 / 0 | 合格 |
| 33 | P -1 | pfx | - | 0/0 / 0/0 | 双方収束 | 0 / 0 | 合格 |
| 34 | P 1 21/c 1 | pfx(fixed=xy) | DFIX* | 1/1 / 1/1 | 双方収束 | 0 / 0 | 合格 |
| 35 | P b c a | pfx(fixed=yz) | DELU* | 1/1 / 1/1 | 双方収束 | 0 / 0 | 合格 |
| 36 | P 21 21 21 | pfx(fixed=xz), eadp(names=('C2', 'C3')) | - | 0/0 / 0/0 | 双方収束 | 0 / 0 | 合格 |
| 37 | P 4/m | pfx, afix_h | - | 0/0 / 0/0 | 双方収束 | 0 / 0 | 合格 |
| 38 | P -3 | pfx(fixed=y), part_one_fv | - | 0/0 / 0/0 | 双方収束 | 0 / 0 | 合格 |
| 39 | P 2 2 2 | sp(element=axis), pfx_axis | - | 0/0 / 0/0 | 双方収束 | 0 / 0 | 合格 |
| 40 | P 1 2 1 | sp(element=axis) | DELU | 1/1 / 2/2 | 双方収束 | 0 / 12 | 既知の差：I-9 |
| 41 | P 1 2 1 | sp(element=axis) | RIGU* ISOR* | 15/15 / 16/16 | 双方収束 | 0 / 11 | 既知の差：I-9 |
| 42 | P 1 2 1 | sp(element=axis) | SIMU* SAMEV | 15/15 / 16/16 | 双方収束 | 0 / 10 | 既知の差：I-9 |
| 43 | P 1 2 1 | sp(element=axis) | FLAT CHIV* | 1/1 / 2/2 | 双方収束 | 0 / 12 | 既知の差：I-9 |
| 44 | P -1 | sp(element=inversion) | ISOR* DELU | 7/7 / 7/7 | 双方収束 | 0 / 0 | 合格 |
| 45 | P 1 m 1 | sp(element=mirror) | ISOR* SADI | 7/7 / 9/9 | 双方収束 | 0 / 23 | 既知の差：I-9 |
| 46 | P 1 2 1 | sp(element=axis), hfix | RIGU | 3/3 / 4/4 | 双方収束 | 0 / 13 | 既知の差：I-9 |
| 47 | P 1 2 1 | np | DFIX* | 1/1 / 2/2 | 双方収束 | 0 / 11 | 既知の差：I-9 |
| 48 | P 1 2 1 | np, hfix | - | 0/0 / 1/1 | 双方収束 | 0 / 14 | 既知の差：I-9 |
| 49 | P 1 m 1 | np(element=near_mirror) | - | 0/0 / 2/2 | 双方収束 | 0 / 21 | 既知の差：I-9 |
| 50 | P 1 2 1 | np(sof=10.5) | - | 0/0 / 1/1 | 双方収束 | 0 / 10 | 既知の差：I-9 |
| 51 | P 1 2 1 | np, exti | - | 0/0 / 1/1 | 双方収束 | 0 / 11 | 既知の差：I-9 |
| 52 | P 1 2 1 | np, swat | - | 0/0 / 1/1 | 双方収束 | 0 / 9 | 既知の差：I-9 |
| 53 | P -1 | afix(m=5,n=6) | - | 0/0 / 0/0 | 双方収束 | 0 / 0 | 合格 |
| 54 | P 1 21/c 1 | afix(m=6,n=6) | - | 0/0 / 0/0 | 双方収束 | 0 / 0 | 合格 |
| 55 | P b c a | afix(m=6,n=9) | - | 0/0 / 0/0 | 双方収束 | 0 / 0 | 合格 |
| 56 | P 1 | afix(m=5,n=9) | - | 0/0 / 3/3 | 双方収束 | 0 / 66 | 既知の差：I-9 |
| 57 | P 21 21 21 | afix(m=6,n=6,hydrogen=True) | - | 0/0 / 0/0 | 双方収束 | 0 / 0 | 合格 |
| 58 | P 4/m | afix(m=6,n=9,d=1.4) | - | 0/0 / 0/0 | 双方収束 | 0 / 0 | 合格 |
| 59 | P -3 | afix(m=5,n=6) | - | 0/0 / 0/0 | 双方収束 | 0 / 0 | 合格 |
| 60 | P 41 21 2 | afix(m=6,n=6) | - | 0/0 / 0/0 | 双方収束 | 0 / 0 | 合格 |
| 61 | P -1 | afix(m=10,n=6) | - | - / - | - | - / - | 範囲外（spec どおり拒否） |
| 62 | P -1 | afix(m=11,n=6) | - | - / - | - | - / - | 範囲外（spec どおり拒否） |
| 63 | P 1 | itwin | DFIX | 4/4 / 4/4 | なし | 5 / 195 | 未収束（両方） |
| 64 | P 1 21 1 | itwin, part(fix) | RIGU DELU | 5/5 / 5/5 | 双方収束 | 5 / 15 | 既知の差：I-28（100 では I-9） |
| 65 | P 21 21 21 | itwin, misc(shel) | DELU SIMU | 13/13 / 13/13 | 双方収束 | 5 / 0 | 既知の差：I-28 |
| 66 | P 41 21 2 | itwin, misc(omit_s) | ISOR | 6/6 / 6/6 | 双方収束 | 5 / 0 | 既知の差：I-28 |
| 67 | P 3 | itwin, misc(omit_hkl), misc(conn) | SADI | 2/2 / 2/2 | 双方収束 | 5 / 15 | 既知の差：I-28（100 では I-9） |
| 68 | P 21 3 | itwin, anisbase, misc(anis), hfix, misc(temp) | DFIX | 1/1 / 1/1 | 双方収束 | 5 / 0 | 既知の差：I-28 |
| 69 | P 1 21 1 | itwin, misc(bind), misc(damp) | DANG | 2/2 / 2/2 | 双方収束 | 5 / 32 | 新しい差 |
| 70 | P 1 | itwin, hfix, sump_basf | FLAT | 5/5 / 5/5 | 双方収束 | 5 / 56 | 既知の差：I-28（100 では I-9） |
| 71 | P 3 | itwin, misc(hklf_s) | DFIX ISOR | 8/8 / 8/8 | 双方収束 | 5 / 18 | 既知の差：I-28（100 では I-9） |
| 72 | P 21 21 21 | gtwin(form=A2) | - | 0/0 / 0/0 | 双方収束 | 5 / 0 | 既知の差：I-28 |
| 73 | P 21 21 21 | gtwin(form=A2s,basf=False) | - | 0/0 / 0/0 | 双方収束 | 5 / 0 | 既知の差：I-28 |
| 74 | P 21 21 21 | gtwin(form=A4), exti(start=0.02,true=0.03) | - | 0/0 / 0/0 | 双方収束 | 5 / 0 | 既知の差：I-28 |
| 75 | P -1 | gtwin(form=B3) | - | 0/0 / 0/0 | 双方収束 | 5 / 0 | 既知の差：I-28 |
| 76 | P -1 | gtwin(form=B3), sump_gtwin | - | 1/1 / 1/1 | 双方収束 | 5 / 0 | 既知の差：I-28 |
| 77 | P 21 21 21 | gtwin(form=A2), misc(damp) | - | 0/0 / 0/0 | 双方収束 | 5 / 0 | 既知の差：I-28 |
| 78 | P -1 | exti, part(one) | DFIX | 1/1 / 1/1 | 双方収束 | 0 / 0 | 合格 |
| 79 | P 1 21/c 1 | exti, anisbase, misc(anis) | DELU | 1/1 / 1/1 | 双方収束 | 0 / 0 | 合格 |
| 80 | P 1 | exti, misc(omit_s) | DFIX | 1/1 / 4/4 | なし | 0 / 170 | 未収束（両方） |
| 81 | P b c a | exti, misc(shel) | SIMU | 12/12 / 12/12 | 双方収束 | 0 / 0 | 合格 |
| 82 | P 21 21 21 | exti, misc(hklf_s) | RIGU | 3/3 / 3/3 | 双方収束 | 1 / 0 | 表示だけの差 |
| 83 | P -1（対称心を SYMM で書く） | exti | DELU | 1/1 / 1/1 | 双方収束 | 0 / 0 | 合格 |
| 84 | P 4/m | exti, misc(wght_ab) | SIMU | 12/12 / 12/12 | 双方収束 | 0 / 0 | 合格 |
| 85 | P a -3 | exti | DFIX | 1/1 / 1/1 | 双方収束 | 0 / 0 | 合格 |
| 86 | P -1 | swat, part(one) | DFIX | 1/1 / 1/1 | 双方収束 | 0 / 0 | 合格 |
| 87 | P 1 | swat, anisbase, misc(anis) | DELU | 1/1 / 4/4 | 双方収束 | 0 / 58 | 既知の差：I-9 |
| 88 | P 1 21/c 1（対称心を SYMM で書く） | swat, misc(omit_s) | DFIX | 1/1 / 1/1 | 双方収束 | 0 / 0 | 合格 |
| 89 | P b c a | swat, misc(shel) | SIMU | 12/12 / 12/12 | 双方収束 | 0 / 0 | 合格 |
| 90 | P 21 21 21 | swat, misc(hklf_s) | DANG | 1/1 / 1/1 | 双方収束 | 0 / 0 | 合格 |
| 91 | P 4/m | swat, misc(wght_ab) | SADI | 1/1 / 1/1 | 双方収束 | 0 / 0 | 合格 |
| 92 | P 1 21 1 | swat, eadp | DELU ISOR | 7/7 / 8/8 | 双方収束 | 0 / 21 | 既知の差：I-9 |
| 93 | P 1 2 1 | sp(element=axis), swat | DELU | 1/1 / 2/2 | 双方収束 | 0 / 10 | 既知の差：I-9 |
| 94 | P -3 | swat, hfix | DFIX | 1/1 / 1/1 | 双方収束 | 0 / 0 | 合格 |
| 95 | P -1（対称心を SYMM で書く） | swat | DELU | 1/1 / 1/1 | 双方収束 | 0 / 0 | 合格 |

### 組の結果（「4. 確かめていないことの組」の seed の結果）

| 組 | seed（分類。「100 合格」は L.S. 100 だけ合格） |
|---|---|
| pfu × cu | 20（合格） |
| pfu × cui | 22（合格） |
| pfu × eadp | 23（合格） |
| pfu × fvsof | 24（合格） |
| pfu × part | 25（I-9）、27（合格） |
| pfu × DELU | 22（合格）、28（未収束（両方））、29（合格） |
| pfu × DFIX | 23（合格）、25（I-9）、26（I-9）、31（合格） |
| pfu × SIMU | 24（合格）、30（合格） |
| pfu × ISOR | 20（合格）、26（I-9）、30（合格） |
| pfu × sump | 27（合格） |
| pfu × hfix | 28（未収束（両方））、104（合格。同じ入力にあるだけ）、108（合格。HFIX の親に一部だけ固定の U を置いた効き合う形。`differential-stage34b.md`） |
| eadp × SIMU | 2（新）、12（I-28、100 合格） |
| eadp × DFIX | 1（合格）、3（I-9）、6（合格）、7（I-28、100 合格）、13（I-28、100 合格）、23（合格） |
| eadp × sump | 4（合格）、9（I-28、100 合格） |
| eadp × part | 1（合格）、4（合格）、5（D-22）、9（I-28、100 合格） |
| hfix × part | 1（合格）、4（合格） |
| hfix × sump | 4（合格）、70（I-28） |
| hfix × fvsof | 12（I-28、100 合格） |
| part × DFIX | 1（合格）、25（I-9）、78（合格）、86（合格） |
| part × DANG | 25（I-9） |
| part × SADI | 5（D-22）、107（合格。同じ入力にあるだけ）、109（合格。SADI が PART 1 と PART 2 の結合を名指す効き合う形） |
| part × FLAT | 19（合格） |
| part × SIMU | 19（合格） |
| part × ISOR | 5（D-22）、107（合格。同じ入力にあるだけ）、109（合格。ISOR が PART の原子を名指す効き合う形） |
| part × DELU | 64（I-28） |
| part × RIGU | 4（合格）、9（I-28、100 合格）、19（合格）、27（合格）、64（I-28） |
| ls0 × pfx | 33（合格）、34（合格）、35（合格）、36（合格）、37（合格）、38（合格） |
| ls0 × cu | 14（合格）、15（表示、100 合格）、16（合格）、17（I-9）、19（合格）、20（合格） |
| itwin × part | 64（I-28） |
| itwin × shel | 65（I-28、100 合格） |
| itwin × omit_hkl | 67（I-28） |
| itwin × omit_s | 66（I-28、100 合格） |
| itwin × conn | 67（I-28） |
| itwin × bind | 69（新）、106（L.S. 100 合格、短い回は I-28。DAMP なし。もともと効き合わない組） |
| itwin × anis | 68（I-28、100 合格） |
| itwin × temp | 68（I-28、100 合格） |
| exti × part | 78（合格） |
| exti × anis | 79（合格） |
| exti × omit_s | 80（未収束（両方））、105（合格。もともと効き合わない組） |
| exti × shel | 81（合格） |
| exti × hklf_s | 82（表示、100 合格） |
| exti × wght_ab | 84（合格） |
| swat × part | 86（合格） |
| swat × anis | 87（I-9） |
| swat × omit_s | 88（合格） |
| swat × shel | 89（合格） |
| swat × hklf_s | 90（合格） |
| swat × wght_ab | 91（合格） |

48 組のうち 37 組には、L.S. 100 で合格する seed がある。ない 11 組は、pfu × hfix（seed 28、両方が収束しない）、part × DANG（25、I-9）、part × SADI・ISOR（5、D-22）、part × DELU と itwin × part（64、I-9 と I-28）、itwin × omit_hkl・conn（67、I-9 と I-28）、itwin × bind（69、新しい差）、exti × omit_s（80、両方が収束しない）、swat × anis（87、I-9）。どれも、その組を持つ seed が既知の差、未収束、新しい差 2 の入力で、その組の値が合わないと分かったものではない。eadp × SIMU は seed 12 が L.S. 100 で合格、seed 2 が新しい差。**追加の入力（`differential-stage34b.md`）で、この 11 組のうち 5 組（pfu × hfix: 104・108、part × SADI: 107・109、part × ISOR: 107・109、itwin × bind: 106、exti × omit_s: 105）に、L.S. 100 で合格する seed が加わった（106 の短い回 L.S. 1 は既知の差 I-28）。104〜107 は同じ入力に両方があるだけで、効き合う形ではない（レビューの指摘）。効き合う形は 108、109 で足した。これで 48 組のうち 42 組に、L.S. 100 で合格する seed がある。**

### 既知の差

**I-9（極性の群の原点の固定）**: 25 入力（上の表の「既知の差：I-9」21 と、I-28 と重なる 64、67、70、71）。失敗はすべて、極性の方向の座標と、その su と riding H の位置だけ（P1 は x・y・z、P2・P21 は y、Pm は x・z、P3 は z。生成器の `origin_only` が機械で確かめる。riding H の位置は同じ並進による）。座標の差は、原子ごとに同じ値の共通の並進（軸ごとの原子間のばらつきは、.res の 6 桁の丸めの大きさの分率 1.5e-6 以下）で、大きさは 0.0004〜0.0165 Å（seed 49 の Pm が 0.0165、64 の P21 が 0.0101、46 の P2 が 0.0096、43 の P2 が 0.0091、25 の P1 が 0.0090。ほかは 0.008 Å 未満）。su は takanawa／shelxl が 0.735〜1.122（多くは 0.88〜1.00）。spec の I-9 は共通の並進を 0.0001〜0.0005 Å、su を 1〜35% 小さいと書く。共通の並進はこの合成入力ではそれより大きい（ただし原子の相対位置は変わらない）。su は 1 つの入力（seed 56、P1）で takanawa が 12% 大きい。ほかの値（U、占有率、FVAR、EXTI、SWAT、BASF、R、GooF）は合っている。入力の種類と I-9 の大きさの関係（EADP、特殊位置、負の PART、双晶と組み合わせた入力）は上の表のとおりで、機能による違いは見えない。大きさの見立て（確かめていない）: 始めの座標を約 0.05 Å ずつずらしたので、原点の重みの違いが始めの重心のずれの差として残ったのかもしれない。実データは収束した値から始めるので、その大きさは小さいはず。spec の I-9 の数字を直すかは持ち主が決める。

**I-28（L.S. 1 の最初の周期）**: F2（EXYZ）・F9・F10（TWIN）の seed は L.S. 0 を受け付けない（§7）ので、短い回を L.S. 1 にしたが、**L.S. 1 は shelxl と takanawa で合わない**（R1、wR2、GooF が 3〜4 桁目で違う。seed 8 は wR2 0.2853 と 0.2793、GooF 0.967 と 0.953。登録の入力では最初の周期の最大 shift/su が takanawa 6.8〜15、shelxl 8.3〜283。L.S. 1 の 22 入力の `out/diff29/runs/NNN-1.json` の値で、前の版の「takanawa 10〜15、shelxl 66〜500」は json と合わなかったので直した）。補足として、始めを真の模型にし、尺度を takanawa が 6 周期で行き着く値に置いた入力（`--exact`、`NNN-1o`）でも、22 入力のうち一致は 3（seed 70、76、77）で、ほかは R1、wR2 が 1e-4〜5e-4、GooF が 1e-3〜2e-3 違う（takanawa が低い向きが多い）。EXYZ も TWIN も無い対照 2 入力（seed 33 の一部だけ固定の座標、53 の AFIX 56。L.S. 1、同じ始め方）でも同じ向きと大きさで違う（wR2 0.2987 と 0.2986、R1(Fo>4σ) 0.0952 と 0.0948）ので、機能の差ではなく、最初の周期の shift の規則の差（I-28、第 1 サイクルは D-10 のまま）。F2・F9・F10 の合否は L.S. 100 で見る。この 3 機能の初期値の統計量（L.S. 0）は、shelxl が EXYZ で戻らず、takanawa が TWIN を受け付けないので、確かめられない。短い回の失敗は、どの入力でも統計量（R1、wR2、GooF、Restrained GooF）だけで、`final_class` が機械で確かめる。

**D-22（結合半径）**: seed 5（P4/m、PART 1・2 と EADP C7 C8、SADI、ISOR C5）だけ。失敗は C5 の U と su（C5 U22 は 0.04308 と 0.04356、許容 0.0003）。対照: ISOR を外すと 0、SADI・PART・EADP のどれを外しても残る、ISOR の原子を C4 にしても残る（14 件）、`BIND C4 C5` を足すと 0。模型の C4···C5 は 2.0216 Å で、結合半径の和の境目（takanawa 2.02、shelxl 2.04 Å）の間にある。ISOR の σ で見ると、shelxl は全サイクルで ISOR の rms sigma が 0.0200（C5 を非末端と数えた）で、その結合表は `C4 - C3 C5`、`C5 - C3 C4` と書く（C4 と結ぶ）。takanawa は C5 を末端（σ 0.04）と数え、C4 と結ばない。だから、shelxl が結ぶ距離を takanawa が結ばない型の差として既知の D-22 に置く。（前の版でこの節に入れていた seed 8 は、shelxl の σ が全サイクルで 0.04（末端）で、この型では説明できないため、下の「新しい差」の 2 に移した。）

### 表示だけの差

seed 15（P21/c、係数つき U の異方性と等方性）と seed 82（P212121、EXTI と HKLF 4 .5）: L.S. 0 の R1(Fo>4σ) の末尾 1 桁（1.0061 と 1.0062、1.9819 と 1.982）。R1 が 1 を超える（始めの尺度が合っていない L.S. 0）入力で、L.S. 100 は合格。

### 新しい差

**1. EADP の原子を名指す SIMU（seed 2）。su だけ、1.4〜1.5%**

- 入力: `out/diff29/inputs/002/start-100.ins`（Pbca、`EADP C1 C2`、`SIMU .01 .02 2 C1 C2 C3`、`XNPD .001`、12 原子、異方性。反射は同じ場所の `t.hkl`。再現は `--seeds 2 --cycles 100`）。
- 最小の組: **EADP C1 C2 と、その 2 原子を含む SIMU**。対照（`--control 2 --label … --cycles 100`）: SIMU を外すと 0、EADP を外すと 0（restraint 12 のまま）、XNPD を外しても 4 件、SIMU と XNPD を外すと 0、`BIND C4 C5` を足しても 4 件（D-22 ではない）。
- takanawa と shelxl の値: C1 と C2 の U22 su 0.00344 と 0.003487（+1.4%）、U33 su 0.00353 と 0.003582（+1.5%）。U の値と、restraint の数（12）、ほかの項目（189 項目）は合っている。
- 関わりそうな機能: EADP の群の 2 原子の間の SIMU の組（ΔU が恒等的に 0）。原因は調べていない。
- 対照の範囲: 対照は「EADP＋SIMU」までを支える。EADP の群の 2 原子の間の SIMU の組とまでは分けていない（C1 を外した SIMU の対照が無い）。直し方の案 (c) は、この狭い見立てに頼る。対照は 5 つで、1 つの差の族の上限 4 を 1 つ超えた（対照の shelxl は各 1 回。下の回数）。
- 直し方の案: (a) 記録だけ（su だけ、1.4%、§2 の基準 1% を超える）。(b) shelxl の SIMU の組の数え方と重みを調べる（shelxl を 6 回ほど）。(c) EADP の群の原子を名指す SIMU をエラーにする（policy に数行。小）。**おすすめは (a)**。
- 持ち主の決定が要るのは、su の 1.4% を受け入れるか。

**2. EXYZ の同じ席の相手が ISOR の末端の判定に効く（seed 8）。C5 と O6 の U13 の値（σ の差が原因）**

- 入力: `out/diff29/inputs/008/start-100.ins`（P 1 21/c 1、`EXYZ C5 O6`、`EADP C5 O6`、`ISOR .02 .04 C5`、12 原子。反射は同じ場所の `t.hkl`。再現は `--seeds 8 --cycles 100`）。前の版で分類していた D-22 は取り下げる（下の確かめ）。
- 失敗: C5 U13 と O6 U13 の 2 項目（195 項目を比べ、ほかは合う）。shelxl −0.00473、takanawa −0.00437（差 0.00036、許容 0.00015）。U22（差 0.00019）と U33（差 0.00017）は許容の内。
- ISOR の σ（確かめた）: shelxl の .lst の `Summary of restraints` の rms sigma の ISOR は、全サイクル（L.S. 100 の 1〜101、L.S. 1 の 1〜2）で 0.0400（6 restraint）。C5 を結合 1 本の末端と数えた（σ = s2）。takanawa の rms sigma は全サイクルで 0.0200（σ = s1）。
- 結合: shelxl の表は `C5 - C3`、`O6 - C3` で、C5 と O6 は結ばない。takanawa の表も同じ（距離 0 の辺は表示から外す。`bond_listing.display_neighbours`）。しかし takanawa の内部の隣は C5 に 2 つ（C3 と、距離 0.0000 Å の O6）あり、ISOR の末端の判定（`connectivity.isor_end`、出次数が 0 か 1）は 2 本と数えて σ = s1 にする。spec §6.6 は ISOR の末端を「構造全体での有効な出次数が 0 か 1」と書き、shelxl の表と合う（0 Å の相手は数えない）。つまり takanawa の内部の数えは spec の文と違う。
- 確かめ（takanawa だけ。shelxl は回していない。保存した shelxl の .lst と .res と比べた）: ISOR を `ISOR .04 .04 C5`（σ を shelxl の 0.04 に合わせた入力。`out/diff29/seed8/t100s.ins`）にすると、比べの 195 項目が全部合う（失敗 0）。登録の入力（`.02`）は失敗 2。
- 対照（shelxl。既存）: ISOR を外すと 0。ISOR を C3 に替えると 0。ISOR を C5 と O6 の両方に付けると 21 件（C5 と O6 の U、C3 の U33 を含む。O6 にも同じ型の σ の差が出る）。`BIND C4 C5` を足すと 0（C5 が両方で非末端になり、両方が 0.02 になる）。
- 関わりそうな機能: EXYZ（同じ席の相手）と、ISOR の末端の判定。SIMU・DELU・RIGU も同じ末端の判定（`terminal`、出次数が 1）を使うので、同じ数え方が効くかは確かめていない（下の「確かめていないこと」）。
- 直し方の案（製品は変えていない。どれにするかは持ち主が決める）: (a) 記録だけ（EXYZ の同じ席の相手と ISOR の組を、新しい差として書く）。(b) 製品の結合の数えから、距離 0 の同じ席の相手を除く（`isor_end` と `terminal`）。spec §6.6 の文に合わせる直しで、小さい。
- D-22 との違い: shelxl の σ は全サイクルで 0.04 のままなので、shelxl が精密化の途中で結合を作り直すという見立ては、この差には当たらない（D-22 の型は seed 5）。

**3. DAMP と極性の群（seed 69）。U の su、1.3〜2.4% 小さい**

- 入力: `out/diff29/inputs/069/start-100.ins`（P21、`TWIN`／`BASF 0.2`、`BIND C4 C5`、`DAMP 5 10`、`DANG 2.5 .08 C1 C3`、12 原子。再現は `--seeds 69 --cycles 100`）。
- 最小の組: **DAMP 5 10 と極性の群（P21）**。対照: DAMP を外すと失敗は y の座標とその su（I-9）だけの 21 件、DANG を外しても BIND を外しても TWIN と BASF を外しても残る。DAMP 5 10 を非極性の P-1（seed 0、restraint 7）と P222（seed 29、restraint 4）に足すと 0 件。
- takanawa と shelxl の値: C3 U22 su 0.00417 と 0.004114（−1.3%）、C3 U23 su 0.00366 と 0.003586（−2.0%）、C4 U23 su 0.00316 と 0.0031（−1.9%）、C9 U23 su 0.00359 と 0.003503（−2.4%）、C10 U23 も同じ向き。ほかに C4 と C10 の z の su が 0.00032 と 0.000311、0.00033 と 0.000321（−2.8%、印字の桁の端）。U と座標の値は合っている。
- 関わりそうな機能: 極性の群の原点固定（I-9）と DAMP の共分散（I-22）の組。分類の候補として I-22 と同じ種類かもしれない（DAMP を最後の su に入れると、原点の向きに集中して変わる。確かめていない）。対照は 4＋2 で、族の上限 4 を超えた。
- 直し方の案: (a) 記録だけ（su だけ）。(b) I-9 と同じく shelxl の原点の向きの扱いを調べる（別の仕事）。**おすすめは (a)**（I-9 が決まるまで）。
- 持ち主の決定が要るのは、極性の群の DAMP の su の差を I-9 に含めて受け入れるか。
- **追加の入力（`differential-stage34b.md`）**: DAMP の無い非極性の itwin × bind の入力 seed 106（P212121、`BIND C4 C5`、`ISOR .02 .04 C5`）は、L.S. 100 で合格した（BASF と su を含む全項目。短い回 L.S. 1 は既知の差 I-28）。69 の差が DAMP と極性の群の組に由来することと合う傍証だが、群と模型も違うので、対照ではない。

**4.（登録の外）BASF が途中で範囲の外に出ると takanawa の R1 が nan（seed 74 の最初の版）。範囲内の入力として新しい差に数える**

- 入力: seed 74 の最初の版（`out/diff29/runs-defect/074-100/`、`074-t.hkl`）。データに双晶が無いのに、`TWIN 0 1 0 1 0 0 0 0 -1 -4`（n = −4）、`BASF 0.24 0.16 0.08`、`EXTI 0.02` を精密化する入力。登録の 74 は、同じ .ins でデータを直したもの（双方合格）。
- 初めの値は範囲の内: BASF は各 0〜1、合計 0.48 ≤ 1（spec §5 の一般の双晶の項）。
- 値: 精密化は双方とも BASF が負の点に行き着き（takanawa −0.15066、−0.09143、0.14932、EXTI 0.031262。wR2 0.0797 と 0.0796）、.res の `REM R1` は takanawa が `nan`、shelxl は 0.0331（Fo>4σ）と 0.0446（全データ）。BASF が負なので Fc² が負になる反射があり、takanawa は |Fc| を sqrt で出して nan になる（`refine.py:748` の `invalid value encountered in sqrt`）。値の差は R1 の印字だけ。
- spec の扱い: §5 の反転双晶の行（TWIN, BASF）は「精密化の途中で範囲の外に出るのはそのまま」と書く。一般の双晶の項（D-105）は、初めの値を 0〜1・合計 1 以下と書くが、途中で範囲の外に出る場合の扱いは書いていない（「そのまま」の文は無い）。だから、この入力は範囲内の入力で、R1 が nan になるのは新しい差として数える。
- 集計: 登録の外の新しい差 1（登録の 96 の数えには入れない）。
- 直し方の案: (a) 記録だけ。ただし、途中で BASF が範囲の外に出る一般の双晶の扱いを、持ち主が spec で決める。(b) Fc² が負の反射の |Fc| の出し方を shelxl に合わせる（shelxl の R1 の式を数回で確かめる。小）。どちらにするかは持ち主が決める。

### takanawa が止めた範囲内の入力

- **seed 49**（Pm、鏡面から 0.06 Å の負の PART の原子 C2 と `DFIX 1.5 .02 C2 C3`）: `takanawa does not support distance_restraints with negative PART atom C2 near symmetry m`。`build.py` は、近くの対称が二回軸のときだけ DFIX を受け付ける。spec §6.2 の文は対称の種類を分けずに「目標が固定で正の DFIX だけ」と書く。ガードが spec の文より狭い。登録した seed 49 は、この DFIX を外した入力（restraint 無し。結果は I-9 だけ）。直し方の案: (a) spec の文に「二回軸の近くだけ」と書く（小）。(b) 鏡面の DFIX を shelxl と比べて受け付ける（shelxl を数回）。**おすすめは (a)**。
- 集計: 登録の外の 1（DFIX を付けた版）。登録の seed 49 は I-9 に数えた。鏡面の近くの DFIX は、登録の入力では覆われていない（F7 は極性の群だけ）。

### 生成器の不備（登録の前に takanawa だけで直した分は「9」、登録の後は上の「登録の後に直したもの」）

登録の後は seed 74 の 1 つだけ。

### 確かめていないこと

- F2・F9・F10 の始めの統計量（L.S. 0）: 上の I-28 のとおり比べられない。この 3 機能は L.S. 100 の最終値だけで比べた。
- F6・F7（特殊位置の原子、特殊位置の近くの負の PART）の合格は、非極性の P-1（対称心）の 1 入力（seed 44）だけ。二回軸と鏡面は極性の群（P2、Pm）で、極性の方向の座標と su は I-9 のため比べられない（それ以外の値は合っている）。非極性の群の二回軸（P222、P2/m。spec は 2/m をエラーにする）の特殊位置の restraint は入れていない。**→ 追加の 8 入力（seed 96〜103、非極性の P222、P2/c、Pnma、P21/m、P21/c の二回軸・鏡面・対称心の上の原子と近くの負の PART、DFIX・riding CH2 を含む）がすべて合格した（座標・su を含む全項目。`differential-stage34b.md`）。**
- 立方晶は 4 入力（6、21、68、85）が収束し、合格か L.S. 100 で合格（68 は反転双晶の P213）。
- 未収束（両方）の 3 入力（28、63、80）: L.S. 100 の最後の最大 shift/su は、takanawa と shelxl が同じ程度に大きい（28: 0.1977 と 0.198、63: 0.648 と 0.682、80: 1.418 と 1.508。どちらも基準の 0.001 を大きく超える）。どの入力も、片方だけが収束しないのではない。seed 28（P−3、DELU）は L.S. 100 の失敗が R1(Fo>4sig) の 1 件だけで、値は合う。63 と 80 は P1 で DFIX を含む。原因は調べていない。**→ 28 と 80 の組（pfu × hfix、exti × omit_s）は、別の群（P21/c、Pbca）、小さい始めのずらし（0.03 Å）、2.3 Å 以上離した模型の seed 104、105 では両方が収束して合格した（`differential-stage34b.md`）。28・80 の元の入力が収束しない原因は、これでも調べていない。**
- F8 の m = 10、11 は拒否だけ。n = 9 の m = 5（seed 56、P1）は I-9 の座標以外は合っている。
- 組の表の「part × restraint」は、PART を含む選択を名指す DELU・FLAT・CHIV は入れていない（spec が PART を含む選択をエラーにする）。
- shelxl の振る舞いの原因は調べていない（上の新しい差の 2、3、D-22 の seed 5 など）。
- 覆えていない組: F6・F7 の非極性の群（P222 の二回軸など。F6 の非極性は P-1 の 1 つだけ）、pfu × hfix（seed 28）、exti × omit_s（80）、itwin × bind（69）、part × SADI・ISOR（5）。案: 非極性の群の F7・F6 と、この組を持つ入力を数個、別に登録して足す（持ち主が決める）。**→ 持ち主が足すと決め（2026-11-16、decisions D108 の 4）、12 入力（seed 96〜107）を別に登録して回した。F6・F7 の非極性の群 8 入力と 4 つの組（pfu × hfix: 104、exti × omit_s: 105、itwin × bind: 106、part × SADI・ISOR: 107）はすべて合格した（106 の短い回 L.S. 1 は既知の差 I-28）。`differential-stage34b.md`。その 12 入力のレビューで、4 つの組は同じ入力に両方があるだけで効き合う形ではないと分かり、持ち主の決定（2026-11-16 11:40 ごろ）で、効き合う 2 入力（108: HFIX の親に一部だけ固定の U、109: SADI・ISOR が PART 1・2 の原子を名指す）を足した。2 入力とも合格した。**
- 模型の C4···C5 は 2.016 Å（MOTIF。D-22 の境目。takanawa 2.02、shelxl 2.04 Å）。seed 5 の始めは 2.0216 Å、seed 8 は 2.053 Å。境目の近くでは、どの seed でも C4・C5 の末端の判定が揺れ、D-22 が出やすく、ほかの差を隠しやすい。すべての段階の後の差分の試験では、結合していない組を 2.2 Å 以上離す模型にする案を書く（今回の登録は変えない）。**→ 追加の 12 入力は、結合していない組を 2.3 Å 以上離した模型（C4···C5 は 2.40 Å）で作った。seed 5 と同じ群・同じ restraint の seed 107（P4/m、PART 1・2、EADP C7 C8、SADI、ISOR C5）は、D-22 の差が出ずに合格した（模型の位置は違うので、対照ではなく傍証）。**
- 新しい差 2（EXYZ の同じ席の相手）の型が、ほかの EXYZ の入力（seed 7、9〜13）や、DELU・RIGU・SIMU の末端（`terminal`）で同じに出るかは確かめていない。seed 10（DELU）などは L.S. 100 で合う。
- L.S. 0 の始めの R1(all) が 0.43〜0.78 と大きい状態での比べである（尺度の食い違いが大きい）。段階 2 と同じやり方で、記録だけ。
- 1 つの差の族の対照の上限（4）を超えた所: seed 2 は 5、seed 5 は 6、seed 69 は 4＋2。どれも対照の shelxl は各 1 回（下の回数に入れた）。

### shelxl を回した回数

試験の外で **257 回**（上限 300）: 登録の前の道具の確かめ 1（段階 2 の seed 3）、188（94 入力 × 2）、seed 74 の回し直し 2、補足の L.S. 1（始めを真の模型にして 0.8 の尺度 21、takanawa の尺度 22、対照 2）、対照 21（seed 2 が 5、seed 5 が 6、seed 8 が 4、seed 69 が 4、DAMP が 2）。`out/diff29/shelxl_runs.txt` に 256 行（道具の確かめ 1 回は数えていない）。この直し（登録の後の判定と文書の直し）では shelxl を回していない。seed 8 の確かめは保存した .lst と .res と takanawa だけで行った。試験の中の shelxl は数えない。試験の中の shelxl は数えない。

### 試験

製品を変えていない（`src/takanawa/` は無変更）。この直しで回したのは次の 2 つの試験である。単体の試験は製品を変えていないので、この直しでは回していない（前の版の結果は passed 2834、failed 0）。

| 試験 | コマンド | 結果 |
|---|---|---|
| 新しい試験 | `PYTHONPATH=src:scripts/dev SHELXL_MEM=2g env/bin/python -m pytest -q tests/shelxl/test_differential_stage34.py` | passed 25、failed 0（78 秒。全部 30 秒未満なので slow は付けない） |
| 段階 2 の差分試験 | `PYTHONPATH=src:scripts/dev SHELXL_MEM=2g env/bin/python -m pytest -q tests/shelxl/test_differential_stage2.py` | passed 26、failed 0（80 秒） |

新しい試験は、合格した seed から F1・F2・F3・F4・F5・F6・F8・F9・F10・F11・F12 を 1 入力ずつ（F1 は 2 入力）、L.S. 0 と L.S. 100（F2・F9・F10 は L.S. 100 だけ）で回す 21 件と、F7（seed 47、P2）を確かめる 1 件、m = 10・11 の拒否、計画と再現性の確かめ。F7 は、共通の並進の広がりが 5e-6 未満（seed 47 は 9.5e-7）、y の su の比（takanawa／shelxl）が 0.7〜1.05（実測 0.909〜1.015）、ほかの行が ok（印字の精度で比べられない 7 行を除く）、失敗は y と su だけ、を確かめる（以前は y の差を `round(…, 4)` で丸めて 1 種類かを見ていた）。`src/takanawa/dev/` は変えていないので、全体の試験と slow の全部は回していない。

## 再現

`PYTHONPATH=src:scripts/dev env/bin/python scripts/dev/differential_stage34.py` に、`--list`（seed の表）、`--table`（上の表）、`--pairs`（組の割当）、`--check [--seeds ...]`（takanawa だけの受け付けの検査）、`--seeds 0 1 --cycles 0 100`（shelxl と takanawa の比べ）、`--exact --seeds 7 8`（始めを真の模型にした L.S. 1）、`--summary`（集計）、`--control SEED --label 名前 --drop 命令 ... [--replace 旧 新]`（対照）。
