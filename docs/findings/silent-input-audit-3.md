# 段階 3・4 の「黙って違う」経路の点検（step 29 の残り、3 回目）

基準: main `f8bc61aa`、spec v1.91、SHELXL 2025/1。製品（`src/takanawa/`）、spec、plan、decisions は変更していない。再現器は `scripts/dev/probe_silent_input_3.py`、入力と結果は git 管理外の `out/silent-input-audit-3/`（各入力のディレクトリに `result.json`、`takanawa/`、`shelxl/`）。

## まとめ

結果が黙って違う **2 系統**（R31、R32）、shelxl が止める入力を通す **0 系統（候補 1。E31、入力に欠陥があり確定しない）**、出力だけが黙って違う **0 系統（候補 1。O31、同じ欠陥）**。ほかは、確かめた形のガードが spec の文のとおりに働いていて、shelxl と比べた組み合わせも合った（下の「害の無いもの」の表）。

- 対象は **34 件（33 命令と原子行）、89 引数枠**（数え方は棚卸しの注）。takanawa だけで **657 入力**（うち 120 は特徴 16 個の全対の受け付け表）、shelxl と比べたのは **37 入力・40 回**（上限の 40 回を使い切った）。
- spec が「エラーのまま」「エラー」と書いた形 236 入力のうち、**230 入力はそのとおり止まった**。受け付けた 6 入力はどれも害が無い（「害の無いもの」の表の下の注）。
- 受け付けると書いた形 92 入力のうち 4 入力が止まったが、どれも明示のエラー（SWAT の初めの値が合成データから遠くて U が負になる 2、係数つき U の欄が上限・下限に当たる 1、極性の空間群の一部だけ固定の座標 1）。
- spec の文と実装が食い違うところが 4 つ（D31〜D34）。D31〜D33 は止まるか shelxl と同じ値になる（文か文言の直しだけ）。D34 は MERG 3 の暫定に印が無いこと。
- 前の 2 回の点検の系統は、A01・A02・R01〜R15・O01〜O04・O21 のうち、今も残るものが 5 つ（「既知」の表）。

数え方: 系統は、入力の経路ごとに 1 つ。「確かめた」は、記載した入力の形だけについて。全入力の同等性の証明ではない。

## 命令と引数の棚卸し

略号: `P` = `src/takanawa/shelx/policy.py`、`I` = `shelx/insfile.py`、`B` = `shelx/build.py`、`R` = `refine.py`、`J` = `job.py`、`Q` = `restraints.py`、`S` = `shelx/shared.py`、`L` = `linear_constraints.py`。「ガード」は、確かめた形の外をエラーにする場所。

| 命令・欄 | 引数枠 | 読むところ | ガード（spec の文との照合） | 使う・出すところ |
|---|---|---|---|---|
| TWIN | 行列 9 数（1 枠）、n | 記録だけ。`J:327`、`J:334` で読む | `P:171`（反転）、`P:180`（確かめた 2 組）、`P:203`（組み合わせ全部）、`J:231`（SYMM で書いた対称心）、`R:559`。spec §5 の文と一致（`tw_` 63 + `twa_` 17 入力） | `twin.py:7`、`R:470`（番号）、`write_res.py:300`、`listing.py:92`、`fcf.py` |
| BASF | 数の列（1 枠） | `J:329` | `P:203` の数・範囲 | 同上 |
| EXTI | x（1 枠） | `J:241`、`J:307` | `P:316`→`P:351`（EXTI と SWAT が共用）。spec の文と一致（`ex_` 45 入力） | `extinction.py:17`、`weighting.py:227`、`write_res.py:228`、`listing.py:85` |
| SWAT | g、U（2 枠） | `J:317` | `P:323`→`P:351`。一致（`sw_` 38 入力） | `swat.py`、`R:351`、`normal_eqns.py:46`、`fcf.py:300` |
| 係数つき U（原子行の 6 欄） | 欄ごと | `I:40`（Coded） | `P:559`、`B:343〜422`、`R:516`、`R:541〜564`、`R:1164`。一致（`cu_` 36 入力） | `L:69`（u_transform） |
| 一部だけ固定の座標 | 欄ごと | `I:40` | `P:578`（全体に掛ける）、`B:361〜398`。一致（`pf_` 27 入力） | `L:126`（site_transform） |
| EADP、EXYZ | 名前の列（各 1 枠） | `S:84` | `P:676`、`B:137〜181`、`R:948`。一致（`ee_` 43 入力）。**EXYZ だけで EADP が無い群は止めない（R31）** | `S:84`、`R:948` |
| 特殊位置の restraint | DELU・RIGU・SIMU・ISOR・FLAT・SAME・CHIV の名前の列 | `Q` | `Q:135〜171`（CHIV）、`Q:242〜271`（DELU）、`Q:333〜352`（RIGU）、`Q:474〜506`（SIMU・ISOR）、`Q:585〜637`（FLAT）。一致（`sp_` 56 + `sp2_` 5 入力） | 各 compile |
| 特殊位置の近くの負の PART | PART n、sof | `I:778` | `B:539〜582`。一致（`np_` 10 入力） | `B` |
| AFIX の形の当てはめ | mn、d、sof、U | `I:821` | `P:41`、`P:723`、`P:747`。一致（`af_` 45 + `e3_` 20 入力。m = 12・m > 16・n = 5・7・8 は `B` と `hfix.py` の明示のエラー） | `B` の `rigid_rotatable_expandable_group` |
| HKLF | N、s、行列（1 枠）、sm、m | `I:746` | `P:528〜558`（N、m、行列）。`I:287` の `int()` は 4.5 を 4 に切る（shelxl も同じ。H42） | `reflections.py:39`、`build.py:451` |
| WGHT | a〜f（6 枠） | `I:743` | `P:540`（c〜f が既定でない）。`R:454` の許容（1e-6）は `P` の許容（1e-4）より狭い（D32） | `weighting.py` |
| L.S.、CGLS | cycle、nrf、nextra（各 3 枠） | `I:768` | `P:430`（負）、`P:543`（nrf、nextra）。一致 | `R` |
| OMIT | s、2θ、h k l（3 枠） | `I:752` | `P:134`（原子名）、`P:535`（s > 0）。**第 1 数が整数でない 3 数は hkl として切り捨てる（R32）** | `reflections.py` |
| MERG | n（1 枠） | `I:762` | `P:533`（2、3 以外）。`int()` は 2.7 を 2 に切る（shelxl も同じ。H42）。MERG 3 は spec で [暫定] だが警告は出ない（D34） | `reflections.py` |
| SFAC（長い形） | 係数 | `I:717` | `P:530`。一致 | `B:257` |
| LIST | code、倍率 | `I` | `P:108〜120`。一致（倍率は警告） | `fcf.py` |
| TWST、ABIN、SPEC、MOVE | （読まない） | `P:27` の NOT_YET | 一致。綴り（`TWSTX`、`twst`、`TWST_1`、`EXTINCTION`）も同じ扱い | — |
| `+filename` | ファイル名 | `lexer` | `P:92`。一致 | — |
| SUMP | c、σ、係数と番号の列 | `Q:691〜702` | 一致。係数つき U の FVAR が SUMP の項に入る形は止めない（H37、shelxl と一致） | `R:470〜516` |
| FVAR、占有率の自由変数 | 値の列 | `I:736` | `R:481〜516`、`R:564` | `R` |
| DFIX、DANG の自由変数の目標 | 目標 | `Q` | `R:481`（SUMP の項との共有）。U の自由変数との共有は止めない（H37、shelxl と一致） | `Q` |

注: 命令は TWIN、BASF、EXTI、SWAT、EADP、EXYZ、AFIX、PART、HKLF、WGHT、L.S.、CGLS、OMIT、MERG、SFAC、LIST、TWST、ABIN、SPEC、MOVE、`+filename`、SUMP、FVAR、DELU、RIGU、SIMU、ISOR、FLAT、SAME、CHIV、DFIX、DANG、HFIX の 33 個と原子行。引数枠は、行列 9 数と可変長の名前列・数列を各 1 枠、原子行は x y z sof U の 10 欄として数え、合計 89。

## 結果が黙って違う

| ID・形 | spec の扱い | takanawa の実際 | shelxl の実測 | 根拠・場所 | 直し方の案（選ばない） |
|---|---|---|---|---|---|
| R31 EXYZ だけで EADP が無い群（2 原子が同じ座標を共有し、U は別々） | §5 の EADP・EXYZ の行は、確かめていない形を列挙してエラーにしている（`findings/eadp-exyz.md:77` は、この形を「U が縮退し shelxl は終わらないことがある」と記録しただけ）。この形は列挙に無く、止まらない | 両方の原子の U（異方性 6 個ずつ）を独立に精密化して収束。パラメータ 53。固定の占有率 10.5 と 10.5、または自由変数 21 と −21 | 終了する。パラメータ 53 だが、**2 つ目の原子（O6）の U は 6 個とも入力のまま**（0.04000、0.04500、…）で、1 つ目の原子の U は動く。wR2 は takanawa 0.0950、shelxl 0.1118（占有率が固定）／0.1062（自由変数）、GooF 0.675 対 0.810／0.764、U の差は最大 0.017。§2 の基準外は 120 項目中 82 と 81。Fc² の差は σ の最大 2.8 倍、位相が 1° を超える反射が 40 と 29。EADP を足すと両方とも基準外 0 | `x_exyz_fix`、`x_exyz_fv`、対照 `x_exyz_fix_eadp`、`x_exyz_fv_eadp`。`P:676`（`_check_shared`）に「EXYZ の群の全原子が 1 つの EADP の群に入るか」の検査が無い。`S:84` | (a) EXYZ を書いた群のどれかの原子が、同じ群の EADP に入っていなければエラーにする（`P:676` に数行と試験。小）。(b) shelxl が 2 つ目の原子の U を動かさない規則を調べて合わせる（shelxl を数十回。大）。(c) 記録だけ（なし） |
| R32 `OMIT` の 3 数で第 1 数が整数でない（`OMIT 1.5 0 0`） | §5 は「OMIT h k l」を済、「OMIT s > 0」をエラーにする。h k l に整数でない数を書く形は無い | `I:752〜757` が 3 数を `int()` で切り捨てて `(1, 0, 0)` の反射を除く。除いた反射は 1 つ（データ 4087）。警告なし | 反射は 2 つ減る（データ 4086）。(1, 0, 0) の除外とは読んでいない（s と 2θ の形に読んだように見えるが、原因は調べていない） | `x_omit_15`。§2 の基準外は R1(Fo>4sig)、R1(all)、reflections、reflections Fo>4sig の 4 項目（原子の値は 1e-5 以内で合う） | (a) `OMIT` の 3 数に整数でない数があればエラーにする（`I:752` か `P:535` に数行。小）。(b) shelxl の読み方を調べる（数回。小〜中）。(c) 記録だけ（なし） |

## shelxl が止める入力を通す

確定した系統は無い。次の 1 つは候補で、入力に欠陥があったため確定していない。

| ID・形 | takanawa | shelxl | 状態 |
|---|---|---|---|
| E31（候補）AFIX 66 の環の原子が、同じ環の別の原子の対称像と完全に重なる入力 | 受け付けて精密化する。警告なし | `** GROUP STARTING WITH C11 CANNOT BE FITTED **` で止まる | 最初の再現の環を P-1 の対称心 (½, ½, ½) に置いたため、環の原子 C11 の反転像が C14 と、C12 が C15 と、C13 が C16 と重なっていた（`flawed_ring_af_66`）。環を傾けて 0.01 Å の雑音を足すと shelxl は当てはめた（`af_66`、2 回目）。完全な重なりが原因とは切り分けていない。環を対称心から離した入力で shelxl に聞き直す価値はあるが、shelxl の回数を使い切ったので、持ち主の判断を待つ |

## 出力だけが黙って違う

確定した系統は無い。次の 1 つは候補で、E31 と同じ欠陥がある。

| ID・形 | 観測 | 状態 |
|---|---|---|
| O31（候補）AFIX 66 の環の原子の su | L.S. 60 で収束した環（0.2 Å の雑音）で、位置と U の値は §2 の基準で合うが、x・y・z の su が takanawa で約 5% 大きく、U の su が 11〜19% 大きい（`flawed_ring_x_af66_noise02_ls60`。60 項目中 24 項目が su だけ基準外） | 環が対称心に置かれていて、原子と像が重なる入力だったため、su の大きい差は条件の悪さによるかもしれない。確定しない。`findings/afix-shapes.md` の 5 員環の差（持ち主が 2026-11-10 に深追いしないと決めた）と同じ種類かもしれない |

## 害の無いもの・明示的に止まるもの

shelxl と比べたもの（収束後の §2 の基準で比べた。極性の空間群（P2）の y 方向の値と su の差は、特殊位置も EXTI・TWIN も無い対照 `x_ex_general`、`x_tw_p2_general` にも同じ形で出るので、I-9 の既知で、組み合わせの差ではない）:

| ID | 形 | takanawa と shelxl | 根拠 |
|---|---|---|---|
| H31 | 反転双晶 + 二回軸上の原子（+ 二回軸上の原子を含む DFIX） | BASF 0.32556 で同じ。restraint 1／2 で同じ。基準外は I-9 の y のみ | `x_tw_p2_special`、`x_tw_special_dfix`、対照 `x_tw_p2_general` |
| H32 | 反転双晶 + 異方性の P1、+ P2 の HFIX 23 | BASF 0.31591、0.38606 で同じ。基準外は、原点が浮く群（P1、P2）の座標の su だけ（I-9） | `x_tw_p1_aniso`、`x_tw_p2_hfix` |
| H33 | EXTI + 二回軸上の原子（+ DELU） | EXTI 0.051748 対 0.051746 など。基準外は I-9 の y のみ | `x_ex_special`、`x_ex_special_delu`、対照 `x_ex_general` |
| H34 | SWAT + 二回軸上の原子 + DELU | SWAT 0.100556 1.2898 対 0.100553 1.2897。restraint 2 で同じ | `x_sw_special_delu` |
| H35 | 係数つき U の親に riding H（HFIX 23。異方性・等方性の親） | 基準外 0 | `x_cu_riding`、`x_cu_riding_iso` |
| H36 | 係数つき U の原子に ISOR、DELU、SIMU | restraint 12、1、12 で同じ。基準外 0 | `x_cu_isor`、`x_cu_delu`、`x_cu_simu` |
| H37 | 係数つき U の FVAR が SUMP の項、DFIX の自由変数の目標、別の原子の占有率と共有 | 基準外 0 | `x_cu_sump`、`x_cu_dfix_fv`、`x_cu_occ` |
| H38 | EADP + DELU + ISOR（restraint 13）。EADP + 同じ群の親に riding H（異方性・等方性） | 基準外 0 | `x_ee_restr`、`x_ee_riding`、`x_ee_riding_iso` |
| H39 | EXYZ + EADP の混合サイト（固定の占有率、自由変数の占有率） | 基準外 0 | `x_exyz_fix_eadp`、`x_exyz_fv_eadp` |
| H40 | ANIS が係数つき等方性 U を自由な異方性にする。EADP の 2 原子に ANIS | 基準外 0（係数を捨てる点も同じ） | `an_cu`、`an_eadp` |
| H41 | HKLF の恒等行列 + sm 0.5 | 基準外 0（sm を σ に掛ける点も同じ） | `x_hklf_sm` |
| H42 | `MERG 2.7`、`HKLF 4.5`（整数への切り捨て） | 基準外 0（shelxl も切り捨てて 2、4 と読む） | `x_merg_27`、`x_hklf_45`。spec の §4.2 は整数の欄を決めていない |
| H43 | 完全に固定の座標が、2/m の位置から 0.014 Å の隣（`10.001 10.0 10.0`） | 座標は固定のまま（どちらも `10.001000`）。基準外 1 項目（C1 U11 の差 0.00019、su の 0.06 倍） | `e3_fixed_off_site` |
| H44 | 二回軸から 0.15 Å の一般位置の原子（sof 11） | どちらも一般位置のまま（sof は 11 のまま）。U が両方で発散する悪条件の入力なので、値は比べない | `x_sp_near015`。I-8 の「0.2 Å」の別の観測 |

shelxl を使わず、spec が「エラー」と書いた形が止まることを確かめたもの:

| ID | 形 | 結果 |
|---|---|---|
| H1 | 段階 4 の「エラーのまま」の形: TWST、ABIN、LIST の 4・6 以外、MERG 0・1・4・5、OMIT s > 0 と原子名、WGHT c〜f、SFAC の長い形、`+filename`、HKLF 5・3・−4、変換行列（置換・負・倍率・不完全）、m ≠ 0 | 期待がエラーの 33 入力のうち 31 入力が止まる（残る 2 は H42 の切り捨て）。綴りの違い（`TWSTX`、`twst`、`TWST_1`、`ABINX`、`SPEC`、`MOVE` など）の期待がエラーの 14 入力もすべて止まる。恒等行列と s は通る（spec のとおり） |
| H2 | TWIN の「エラー」の形: 反転以外の行列、n、BASF の数・範囲・行数、TWIN なしの BASF、対称心（LATT と SYMM のどちらで書いても）、L.S. 0、MERG 3、TWIN と EXTI（BASF 固定）・SWAT・EXYZ・SAME・CHIV・XNPD・CGLS、座標・U の自由変数、一部だけ固定の aniso U と座標、SUMP の形、FMAP の他の形、一般の双晶の a ≠ b・γ・対称・行列・restraint・自由変数の占有率・FMAP・SWAT・BASF の和 | 期待がエラーの 29 入力（反転）と 11 入力（一般）が、すべて止まる |
| H3 | EXTI の「エラー」の形: 数 2 個・語・2 行、L.S. 0 で osf が単精度で 1.0、自由変数、SUMP・SAME・XNPD・EXYZ・CGLS、SWAT、係数つき U、一部だけ固定の U、AFIX・HFIX 93 と複数の名前の HFIX、FMAP 2 以外 | 期待がエラーの 15 入力がすべて止まる |
| H4 | SWAT の「エラー」の形: g が範囲外、U ≤ 0、3 数、指数つきの数、2 行、語、EXTI との併用、L.S. 0 の osf、自由変数、SUMP・SAME・EXYZ・XNPD・CGLS、FMAP 2 以外 | 期待がエラーの 18 入力がすべて止まる |
| H5 | 係数つき U・EADP・EXYZ の「エラー」の形: 特殊位置の係数つき U と固定の欄（5 形）、負の符号の U の共有（3 形）、EADP の混在・LAST・$C・数・特殊位置・riding U・AFIX の H、EXYZ の P1・L.S. 0・固定の座標・DFIX と SAME・親の AFIX・対称等価・特殊位置・EXTI・TWIN | 期待がエラーの 7 入力（係数つき U）と 18 入力（EADP・EXYZ）がすべて止まる |
| H6 | 特殊位置の restraint の「エラー」の形: 二回軸の向き違い（P2 の a 軸）、2/m、2 つの特殊位置の原子、鏡面の DELU・RIGU・SIMU・FLAT、FLAT の先頭以外、CHIV の中心、PART つき DELU、原子名の無い DELU | 期待がエラーの 19 入力と、2 つの特殊位置の 4 入力（残る 1 は `sp2_isor`）が止まる。名前の無い RIGU・SIMU・ISOR も同じ |
| H7 | 特殊位置の近くの負の PART の「エラー」の形、一部だけ固定の座標の「エラー」の形（2 原子、restraint の組、HFIX、SUMP、係数つき U、自由変数の占有率、EADP 3 原子、EXTI・SWAT・TWIN との併用、m = −1 の座標） | 期待がエラーの 4 入力（負の PART）と 15 入力（一部だけ固定の座標）がすべて止まる |
| H8 | AFIX の形の当てはめの「エラー」の形: m = 7、10、11、12、m > 16、n = 6 の明示の d、restraint・PART・異方性・自由変数の占有率・係数つき U・H 2 個・原子の順・原子の数・座標 0・EXTI・SWAT・EADP・HFIX・CONN との併用。m = 0 の n = 5・7・8 に当たる mn（55、57、58、65、67、68、…）は `NotImplementedError` か「outside a rigid group」で止まる | 期待がエラーの 22 入力（`af_`）と 14 入力（`e3_`）が止まる（残る 3 は下の注）。対称心から離した環では AFIX 66 + AFIX 43 の H 1 個も通る（`af_66_one_h`） |
| H9 | 組み合わせの受け付け表（下の表） | 120 対のうち 94 対を受け付け、26 対が止まる。止まる対はどれも spec の「エラー」の文と合う |

注（受け付けたが期待がエラーだった 6 入力）: `s4_merg27`、`s4_hklf_4p5`（H42、shelxl も切り捨て）、`sp2_isor`（二回軸上の 2 原子の ISOR。spec は特殊位置の ISOR を原子ごとに受け付ける）、`af_66_sof_half`（spec は「固定の占有率」を受け付ける。値は shelxl と比べていない）、`e3_fixed_off_site`（H43）、`e3_afix_frag`（FRAG ... FEND の中に命令が無い形。spec の D-64 のとおり）。

## 組み合わせの受け付け表（takanawa だけ、値は比べていない）

16 個の特徴を 2 つずつ 1 つの P-1 の入力に重ねた。○ は受け付けて精密化、× は止まる。特徴: cu = 係数つきの異方性 U、cui = 係数つきの等方性 U、pfu = 一部だけ固定の Uij、pfx = 一部だけ固定の座標、eadp = EADP 2 原子、fvsof = 自由変数の占有率、part = PART 1、delu・dfix・simu・isor = 各 restraint、sump = SUMP、hfix = HFIX 23、ls0 = L.S. 0、exti、swat。

| |cu|cui|pfu|pfx|eadp|fvsof|part|delu|dfix|simu|isor|sump|hfix|ls0|exti|swat|
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| cu |-|○|○|×|○|○|○|○|○|○|○|○|○|○|×|×|
| cui |○|-|○|×|×|○|○|○|○|○|○|○|○|○|×|×|
| pfu |○|○|-|×|○|○|○|○|○|○|○|○|○|○|×|×|
| pfx |×|×|×|-|×|×|×|×|×|×|×|×|×|○|×|×|
| eadp |○|×|○|×|-|○|○|○|○|○|○|○|○|○|○|○|
| fvsof |○|○|○|×|○|-|○|○|○|○|○|○|○|○|×|×|
| part |○|○|○|×|○|○|-|○|○|○|○|○|○|○|○|○|
| delu |○|○|○|×|○|○|○|-|○|○|○|○|○|○|○|○|
| dfix |○|○|○|×|○|○|○|○|-|○|○|○|○|○|○|○|
| simu |○|○|○|×|○|○|○|○|○|-|○|○|○|○|○|○|
| isor |○|○|○|×|○|○|○|○|○|○|-|○|○|○|○|○|
| sump |○|○|○|×|○|○|○|○|○|○|○|-|○|○|×|×|
| hfix |○|○|○|×|○|○|○|○|○|○|○|○|-|○|○|○|
| ls0 |○|○|○|○|○|○|○|○|○|○|○|○|○|-|○|○|
| exti |×|×|×|×|○|×|○|○|○|○|○|×|○|○|-|×|
| swat |×|×|×|×|○|×|○|○|○|○|○|×|○|○|×|-|

受け付けた対のうち shelxl と比べたのは、cu × {delu、dfix（自由変数の目標）、simu、isor、sump、hfix、fvsof}、eadp × {delu + isor、hfix}、exti × eadp・delu、swat × eadp・delu（特殊位置つき）。残りの受け付けた対は、値を比べていない（「確かめていないこと」）。

## 前の点検の系統の今（既知）

| ID | 今の状態（この点検の `k_*` 入力） |
|---|---|
| R04 座標のある H の AFIX 30〜32・130〜132 | 今もエラー（`takanawa does not idealise ...`）。shelxl の理想化は入れていない（I-11、D-88） |
| R10 負の L.S. | 今もエラー。CGLS の負は、同じ入力で `Warning: CGLS ...` の後に止まる（`k_r10_cgls_neg`）。絶対値への実装は未 |
| O01 LIST の倍率 | 今も警告（`takanawa ignores the multiplier of LIST 4`）。倍率は使わない |
| O03 負の PLAN | 今も警告。分子の表と図は作らない |
| A01・O21 DFIX・DANG の負の σ | 今もエラー（`Negative DFIX/DANG sigma is not supported`）。shelxl の読み替えは入れていない（D-82） |
| O04、R03、R11、R12、R15 | エラーか、修正の形のまま（`k_o04_*`、`k_r11_*`、`k_r12_*`、`k_r15_*`。R03 は `sof -25` を受け付ける） |
| A02 RIGU の ΔZ ≥ 8 | 直っている（D-81）。今回は RIGU の組を作る入力が合成の構造に無く、`k_a02_rigu_dz` は 0 行 |

## spec の文と実装の食い違い

| ID | 内容 | 挙動 | 直し方の案 |
|---|---|---|---|
| D31 | §5 の HKLF の行は「sm は変換行列の後にしか書けず、変換行列の形は止めるので使えない」と書く。実装は、恒等行列 9 個（`HKLF 4 1 1 0 0 0 1 0 0 0 1 .5`）と sm を受け付けて σ に掛ける | shelxl と同じ値（H41） | 文を直す（「恒等行列の後の sm は使える」）。小 |
| D32 | §5・§2 は WGHT の f が 1/3 から 1e-4 以内を既定とみなす（`P:540`）。精密化は 1e-6 より外を `NotImplementedError: WGHT with c, d, e or f other than defaults` で止める（`R:454`）。1e-6〜1e-4 の間（`WGHT .03 .5 0 0 0 .33339`）は、policy を通って精密化で止まる | 止まる（黙って違うのではない） | 許容を 1e-6 にそろえるか、文を直す。小 |
| D33 | `HKLF 4 0`（s = 0）は `** ZeroDivisionError: division by zero **`、`HKLF 4 -1` は smtbx の内部エラーで止まる。policy の文言ではなく例外の文 | 止まる。shelxl の振る舞いは比べていない | policy で s ≤ 0 を止める文言にする。小 |
| D34 | MERG 3 は spec で [暫定]（「shelxl と比べて確かめる」）だが、受け付けても警告が出ない（`s4_merg3`、`ex_merg3_nc`、`sw_merg3_nc`） | 出力に印が無い | 警告を足すか、確かめる。小〜中 |

## 確かめていないこと

- **AFIX 66 の環の shelxl との比べは、入力に欠陥があって使えない。** 環の中心を P-1 の対称心 (½, ½, ½) に置いたため、環の原子と別の原子の対称像が重なった。`flawed_ring_*`（8 回）の結果は E31・O31 の候補としてだけ残し、AFIX 66 が shelxl と合う根拠には使わない。環を対称心から離した入力（takanawa だけは `af_*`、`x_af66_*` の今の版で動かした）を shelxl で比べ直すには、数回（3 回ほど）の追加が要る。
- 受け付けた組み合わせの値は、40 回の範囲だけ比べた。表の ○ のうち、pfu × {cu、cui、eadp、fvsof、part、delu、dfix、simu、isor、sump、hfix}、eadp × {simu、dfix、sump、part}、hfix × {part、sump、fvsof}、part × {ほかの restraint}、ls0 × {pfx、cu など}、twin（反転）× {PART、SHEL、OMIT、CONN、BIND、ANIS、TEMP}、exti・swat × {PART、ANIS、OMIT、SHEL、HKLF の s、WGHT の a b}、`tw_symm`・`ex_symm_inversion`（LATT −1 と SYMM で書いた対称心）の値は未確認。
- MERG 3 の入力（Friedel 対の平均）は、非中心対称の合成データに Friedel 対が入っていないため、EXTI・SWAT・TWIN との組を意味のある形で試せなかった。
- 一般の双晶（`twa_*`）は受け付けと止まる形だけで、値は比べていない（段階 4 の step 28b で比べた 2 組のみ）。
- .lst の節は、takanawa が書かない節が多い（spec §9.3 の「出力」の段階で step L-6 に残っている）ので、行の形の比べはしていない。.res は、37 入力の行の形（数を # に置き換えたもの）が shelxl と同じ、.fcf は Fc² の差が σ の 0.05 倍未満、位相の差が 1° 未満で合った（EXYZ だけの 2 入力を除く）。
- 係数つき U と partly fixed の経路の D-110（第 2 サイクルからの振動の抑え）との組み合わせは、収束した値だけ比べた。
- shelxl のふるまいの原因（R31 の「2 つ目の原子の U を動かさない」理由、R32 の読み方）は調べていない（この作業の外）。
- 1 つの系統に 30 分を超えて使った所は無い。

## shelxl の実行回数

**40 回**（37 入力。`out/silent-input-audit-3/shelxl_runs.txt`）。鍵付き、`-t1`、`SHELXL_MEM=2g`。内訳: 反転双晶 5（H31・H32）、EXTI 3（H33）、SWAT 1（H34）、係数つき U 8（H35〜H37）、EADP・EXYZ 7（H38、H39、R31）、ANIS 2（H40）、HKLF・MERG・OMIT の読み 4（H41、H42、R32）、一部だけ固定・近い特殊位置 2（H43、H44）、AFIX 66 の環 8（欠陥のある入力。E31・O31 の候補）。

## 試験

製品を変えていないので、単体の試験だけ回した: `PYTHONPATH=src env/bin/python -m pytest -q tests/unit` で **2799 passed**（63.9 秒）。

## 再現

`PYTHONPATH=src env/bin/python scripts/dev/probe_silent_input_3.py [--shelxl] [--prefix 接頭辞 | 入力名 ...]`。`--list` で 657 入力の名前と期待、`--report 入力名` で takanawa と shelxl の主な値の差、`--section2 入力名` で保存した shelxl の出力と takanawa の §2 の比べ。入力名の接頭辞: `s4_`（段階 4 の形）、`tw_`・`twa_`（TWIN）、`ex_`・`sw_`（EXTI・SWAT）、`cu_`（係数つき U）、`ee_`（EADP・EXYZ）、`sp_`・`sp2_`（特殊位置の restraint）、`np_`（負の PART）、`pf_`（一部だけ固定の座標）、`af_`・`e3_`（AFIX）、`an_`（ANIS）、`spell_`（綴り）、`k_`（既知の系統）、`pr_`（対の表）、`x_`（shelxl との比べ）。

## 直し（decisions D106）

持ち主の決定（2026-11-15、D106）に従って、R32・D32・D33・D34 を直し、E31・O31 の AFIX 66 を対称心から離した入力で shelxl と比べ直した。製品の変更は下の 4 つだけ。spec・plan・decisions は変えていない（spec の文案は最後の節）。

### 直し

| ID | 直し | 場所 | 試験（`tests/unit`） |
|---|---|---|---|
| R32 | `OMIT` の 3 数（h k l）に整数でない数があれば、policy がエラーにする（`takanawa does not support OMIT with h k l that are not integers yet`）。insfile の `int()` は、エラーで止まるまでの間は変えていない | `src/takanawa/shelx/policy.py`（`check`） | `test_policy.py`: `test_omit_hkl_that_are_not_integers_are_refused`（`OMIT 1.5 0 0`、`OMIT 0 2.5 0`、`OMIT 0 0 -0.5`）、`test_omit_integer_hkl_is_fine` |
| D32 | 精密化の f の許容を、受け付けの検査と同じ `WGHT_F_TOLERANCE`（1e-4）にそろえた。1/3 から 1e-4 以内の f は既定として計算する。精密化の重みは smtbx の `mainstream_shelx_weighting(a, b)` で、f を受け取らない（1/3 のまま） | `src/takanawa/refine.py`（`Refinement.__init__`） | `test_wght.py`: `test_f_within_the_tolerance_of_one_third_is_refined_with_one_third`（f = 0.33339、0.33326 は wR2 が既定と一致し、0.3335 は `NotImplementedError`） |
| D33 | `HKLF` の s ≤ 0 は policy がエラーにする（`takanawa does not support HKLF with s <= 0`）。s = 0 は `ZeroDivisionError`、s < 0 は smtbx の内部エラーで止まっていた | policy.py（`_check_settings`） | `test_policy.py`: `test_hklf_scale_must_be_positive`（`HKLF 4 0`、`HKLF 4 -1` はエラー。`HKLF 4 .5`、`HKLF 4 2` は通る） |
| D34 | MERG 3 は受け付け、`Warning: MERG 3 is not verified against shelxl` を出す。出し方は policy の警告と同じで、標準出力と .lst に出る（[暫定] の項目の警告は、ほかにも `not verified` の形で出している） | policy.py（`_check_settings`） | `test_policy.py`: `test_merg_3_is_accepted_with_an_unverified_warning`、`test_merg_2_is_not_warned` |

### AFIX 66 の聞き直し（E31・O31）

前の点検の環（`flawed_ring_*`）は、環の中心を P-1 の対称心 (½, ½, ½) に置いていた。今回の入力は、既定の `ring_atoms` の中心 (3, 4, 5) Å（分率 (0.214, 0.267, 0.312)）に置いた環で、どの原子も、ほかの原子の対称像（P-1 の反転と、セルの ±1 の平行移動の像）から 8 Å 以上離れ、最も近い対称心から 5.5 Å ある（0.2 Å の雑音の環でも 8.2 Å と 5.4 Å）。中心は 1 Å の条件を満たすので直していない。確かめは `out/fix29c/ring_check.py`（git の外）。

回す前の入力の表（この表は shelxl を回す前にコミットした）:

| 入力（`probe_silent_input_3.py` の名前） | 環 | 雑音（seed） | L.S. | 比べるもの |
|---|---|---|---|---|
| `x_af66_ideal_ls10` | 6 員環（d = 1.39 Å）、P-1、セル 14 × 15 × 16 Å | 0.01 Å（3） | 10 | §2 の基準（`takanawa.dev.compare`）。shelxl が止まるか |
| `x_af66_noise02_ls60` | 同じ環の中心 | 0.2 Å（11。O31 と同じ大きさ） | 60 | §2 の基準。su の差（O31） |

shelxl は `-t1`、`SHELXL_MEM=2g`、鍵つき。この作業で新しく回すのは全部で 4 回まで（前の点検の 40 回とは別に数える）。

shelxl は 2 回回した（この作業の新しい分。`out/silent-input-audit-3/shelxl_runs.txt` の 2 行）。両方とも止まらず、環は収束した。比べは `--section2` と同じ §2 の基準（`takanawa.dev.compare`）で、60 行。

| 入力 | takanawa | shelxl | §2 の基準 | su |
|---|---|---|---|---|
| `x_af66_ideal_ls10`（L.S. 10、雑音 0.01 Å） | 収束。GooF 0.789、wR2 0.1231、R1(all) 0.0955 | 収束。同じ値（印字の桁で一致） | 基準外 0。合う 40、解決できない 20（x・y・z の su の 18 行、C16 の U の su、最後の shift/su の 1 行。どれも 5 桁の印字の内で一致） | U の su の 6 個は、すべて 0.2% 以内で一致 |
| `x_af66_noise02_ls60`（L.S. 60、雑音 0.2 Å） | 収束。GooF 0.789、wR2 0.1231 | 収束。同じ値 | 基準外 0。合う 40、解決できない 20（同じ行） | 同上 |
| 参考: `flawed_ring_x_af66_noise02_ls60`（前の点検。環を対称心 (½, ½, ½) に置いた入力。`out/fix29c/flawed_copy/` に写して比べ直した） | 収束 | 収束 | 基準外 24（すべて su） | x・y・z の su は 3〜8% 大きく、U の su は 11〜19% 大きい（前の点検の O31 と同じ） |

**E31（shelxl が止まり takanawa は受け付ける）**: 環を対称心から離した 2 入力では、shelxl は `GROUP STARTING WITH C11 CANNOT BE FITTED` で止まらなかった。前の点検で止まったのは、環を対称心に置き、原子が対称像と完全に重なった入力（`flawed_ring_af_66`）。ここで回した、対称心から離した 2 入力は止まらなかった。止まりの原因が重なりだけかは確かめていない（重なりだけを変えた対照は回していない）。

**O31（AFIX 66 の環の su の差）**: 対称心から離すと、U の su の差（前の点検で 11〜19%）は出ない（0.2% 以内）。x・y・z の su は、5 桁の印字では、前の点検の 3〜8% の差を見分けられない（su が約 5e-5 で、印字の 1e-5 が約 20%）。したがって、x・y・z の su に差が残るかは、この入力では決まらない。原因は調べない。差が残るとして大きさを `afix-shapes.md` の 5 員環と並べるのは、差の有無が決まらないので行わない。

**(iii) の P2₁/c は回していない。** U の su の差は対称心から離すと出ず、x・y・z の su は P-1 の入力では印字の桁の内なので、別の空間群で増やしても見分けられるかは確かめていない。shelxl の回数を 2 回に抑えた。

## spec の文案（§5 の OMIT・HKLF・WGHT・MERG の行）

spec は触っていない。持ち主が入れる文案。§ と D の番号は書いていない（持ち主が入れる）。下の表は、今の行を置き換える。ほかの行は変えない。

| 命令 | 扱い | 状態 |
|---|---|---|
| HKLF 4 s | s で Fo² と σ を倍率（s ≤ 0 はエラー）。sm は恒等行列（9 個）の後に書けば σ にだけ掛ける。変換行列の形（恒等でない行列）はエラー | [済] |
| OMIT s 2θ（s ≤ 0）、OMIT h k l（3 数とも整数） | OMIT s 2θ は、2θ より大きい角の反射を除く。OMIT h k l は、その類の代表（(l, k, h) が最大）の反射を除く | [済] |
| OMIT h k l（整数でない数を含む） | エラー | エラーのまま |
| OMIT s（s > 0） | エラー | エラーのまま |
| OMIT 原子名 | エラー | エラーのまま |
| WGHT c d e（既定以外）、f（1/3 から 1e-4 より離れたもの） | エラー | エラーのまま |
| WGHT f（1/3 から 1e-4 以内） | 既定とみなし、1/3 として計算する（shelxl も既定とみなす） | [済] |
| MERG 3 | Friedel 対も平均する。受け付けて、Warning: MERG 3 is not verified against shelxl を出す | [暫定]（shelxl と比べて確かめる） |

## 持ち主に聞くこと

1. **E31 の扱い**（重なる入力を takanawa がどうするか）。選択肢:
   - A. AFIX のグループの原子が、同じグループのほかの原子の対称像から 0.5 Å 以内にあれば、エラーにする（明示の文言。実際の構造では起きない）。
   - B. 同じ判定を 1 Å 以内にする（より安全だが、稀な配置の正しい入力を止めるかもしれない）。
   - C. 今のまま（記録だけ）。shelxl が止める入力を takanawa が受け付けるのは残る。
   - D. shelxl の判定を数回の shelxl で調べて合わせる（持ち主の許可が要る）。
   - **おすすめは A**。shelxl の止まりは完全な重なりで起き（前の点検の 1 例）、A は黙って違う結果を防ぐ。正しい構造では、同じグループの原子が 0.5 Å 以内に別の原子の対称像として来ることは考えにくいので、正しい入力には効かないと考える（確かめてはいない）。閾値の 0.5 Å も持ち主が決める。
2. **x・y・z の su の残る差**（前の点検の 3〜8%）は、5 桁の印字では見分けられない。記録だけにして追わないのを勧める（2026-11-10 の決め）。
3. **非 strict の経路**（開発用の `job.run(strict=False)` と probe）は、OMIT の h k l を今も切り捨てて動く。製品の `takanawa` コマンド（strict）は policy で止まる。開発用の経路も止めるかは持ち主が決める。

## 試験（直しの後）

製品は、コミット `59528751`（WGHT の f）までの状態で試験した。その後のコミットは docs と、再現器 `scripts/dev/probe_silent_input_3.py` の 1 入力の追加だけで、試験の対象（`tests/`）には入らない。

| 試験 | コマンド | 結果 |
|---|---|---|
| 単体 | `PYTHONPATH=src env/bin/python -m pytest -q tests/unit`（66 秒） | passed 2813、failed 0（前の 2799 に、この作業の試験 14 を足した） |
| 全体（slow を除く） | `PYTHONPATH=src SHELXL_MEM=2g env/bin/python -m pytest -q`（63 分） | passed 4558、skipped 18、xfailed 2、failed 0。deselected 603（slow） |
| slow | `PYTHONPATH=src SHELXL_MEM=2g env/bin/python -m pytest -q -m slow`（27 分） | passed 587、xfailed 16、failed 0 |

全体の試験は、別の作業者（`stage4/exyz-shared`）の全体の試験と同じ時間に走った。shelxl の鍵は 2 本で、両方の試験が取り合ったが、失敗は無かった。全体と slow は同時に回していない。

shelxl を試験の外で新しく回したのは **2 回**（`x_af66_ideal_ls10`、`x_af66_noise02_ls60`。上限 4 回のうち）。試験の中の shelxl は数えていない。

## E31 の直し（持ち主の決定、step 29 の残り 4）

**持ち主の決定（2026-11-15 20:2x ごろ）**: 選択肢「0.5 Å 以内ならエラー（おすすめ）」。形を当てはめる AFIX の群（m = 5、6、10、11 の n = 6・9）の原子が、同じ群のほかの原子の対称像（恒等以外の対称操作。並進を含め最も近い像）から 0.5 Å 未満にあれば、エラーにする。上の「持ち主に聞くこと」の 1 は、この決定で閉じた。

**製品の変更**（コミット `ebdd0ec3`）:
- 置いた場所: `src/takanawa/shelx/build.py` の形の当てはめの直前（`cs = crystal_symmetry(ins)` の空間群を使う）と、`src/takanawa/shelx/afix_shapes.py`（`overlapping_pair`、`SHELXL_FITTED_M`、`MIN_IMAGE_DISTANCE`）。policy.py には置かなかった。理由は三つ。(1) 対称の数え方には cctbx の空間群が要る。policy.py の冒頭には「cctbx に依らない」とあり（`write_res` の import で cctbx は読まれるが、群の計算は policy に持ち込まない）、そこへ置かなかった。(2) 群は `crystal_symmetry(ins)` で作る。精密化が使う群と同じで、SYMM と LATT の読みを二重に持たない。(3) 当てはめは build にあり、拒否は `model.unsupported` に入れる。build の既存の拒否（特殊位置の AFIX 原子など）と同じ経路で `policy.Refused` になる。
- 文言（既存の形に合わせた）: `takanawa does not support AFIX 66 with C4 within 0.5 A of a symmetry image of C1 (line 9): shelxl cannot fit such a group`。組は、後ろの原子 a と前の原子 b の、最初に見つかった 1 組。
- 検査: 群の原子の組 (a, b)（a ≠ b）ごとに、b の恒等以外の対称操作（中心と格子の並進を含む。`all_ops()`）の像と a の距離を `unit_cell().mod_short_distance` で求め、0.5 Å 未満ならエラー。恒等（回転が単位行列で並進が整数）は数えない。入力の座標で、当てはめの前に見る。
- 製品での見え方: policy は重なる環を通す（`policy.check` の errors は空）。build で止まる。m = 10・11 は policy が先に `takanawa does not fit this AFIX 106 group yet` で止めるので、製品では重なりの文言は出ない（同じ入力に対する build の文言は試験で確かめた）。

**a = b（原子が自分の像の近く）**: 変えていない。今の挙動:
- 自分の像が 0 Å（原子が反転中心の上）: `takanawa does not support a fitted AFIX atom on a special position yet (C4)` で止まる（既存の build の拒否）。
- 自分の像が 0.3 Å（反転中心から 0.15 Å）: 止まらずに通る。cctbx の特殊位置の判定が 0.2 Å（`MIN_DISTANCE_SYM_EQUIV`）のためで、0.2 Å 以上 0.5 Å 未満の自分の像は今も通る。shelxl がどう判定するかは確かめていない。残る差として記録する。

**確かめたこと**（試験の外で shelxl は回していない。確かめは build と policy の出力だけ）:
- 完全に重なる 6 員環（反転中心 (½, ½, ½) = (7, 7.5, 8) Å）は、3 組（C1–C4、C2–C5、C3–C6）がどれも 0 Å で重なる。止まるのは最初の 1 組。
- 境目: C4 を C1 の反転像から 0.49 Å 離すと止まり、0.51 Å では止まらない（試験に入れた）。
- 中心の並進（I 格子、`LATT -2`）の像も数える（C4 = C1 + (½, ½, ½) で止まる。`LATT -1`（P1）では止まらない）。
- m = 5 は、反転中心を 2 原子の中点に置いた五員環（C2 が C1 の像に重なる）で止まる。m = 10、11 は 10 原子の反転対称な環で止まる（build の文言を確かめた）。
- 再現器 `scripts/dev/probe_silent_input_3.py` には重なる環の入力は無い（今の再現器は環の中心を (3, 4, 5) Å に置く）。重なる環の試験は単体の試験に置いた。

**試験**:
- 足した試験（`tests/unit/test_afix_shapes.py`、9 件）: 重なりの拒否 5 件（m = 5 の n = 6、m = 6 の n = 6・9、m = 10、11 の n = 6。文言の全文を比べる）、境目 2 件（0.49 Å で拒否、0.51 Å で通す）、反転中心から離した環の通過 1 件、中心の並進の拒否と P1 の通過 1 件。確かめた変異: 閾値を 0 にすると、拒否の 7 件が落ちる。
- 変えた既存の試験: なし。新しいエラーで落ちた既存の試験: 単体は 0 件。全体と slow は下の表。

| 試験 | コマンド | 結果 |
|---|---|---|
| 単体 | `PYTHONPATH=src env/bin/python -m pytest -q tests/unit` | passed 2834、failed 0（この直しの 9 件を含む） |
| 全体（slow を除く） | `PYTHONPATH=src SHELXL_MEM=2g env/bin/python -m pytest -q` | passed 4579、skipped 18、xfailed 2、failed 0。deselected 603（slow）。exit 0、57 分 |
| slow | `PYTHONPATH=src SHELXL_MEM=2g env/bin/python -m pytest -q -m slow` | passed 587、xfailed 16、failed 0。deselected 4599。exit 0、21 分 |

- 実在の入力の確認（`tests/data` の COD 60 件と 2333601・2506278、計 62 件。走査は `out/afix29e/scan.log`、git の外）: 形の当てはめの群（m = 5・6・10・11、n = 6・9、座標あり）は 2 個だけで、どちらも 2023025 の AFIX 66 の PART a と b（各 6 原子）。重なりは無く、最も近い像の距離は 4.97 Å と 4.94 Å。62 件のうち 3 件（2022954、2023004、2023025）は build が別の理由（SAME の disorder、AFIX の結合、DELU の PART の選び方）で止まったので、2023025 の 2 群は `overlapping_pair` を直接当てて確かめた。止まった 3 件を除く 59 件では、拒否は 1 件も出なかった。

**spec の文案**（§ と D の番号は書かない。持ち主が入れる）。§6.4 の「n = 6, 9（m = 0, 5, 6, 7, 10, 11）」の行に足す 1 文:

> m = 5、6、10、11 の n = 6・9 の群で、群の原子が同じ群のほかの原子の対称像（恒等以外の対称操作。並進を含め最も近い像）から 0.5 Å 未満にあると、エラーにする。
