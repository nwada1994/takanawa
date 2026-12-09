# 黙って違う入力経路の点検（段階 2、13-0b）

2026-10-26。基準は main `475f31e`、spec v1.32 §1・§3〜5・D-13/D-56、decisions D55/D57。
製品・spec・plan・decisions は変更していない。

## 1. まとめ

**結果の差 15 系統**（数値モデル・サイクルの差 10、SHELXL が拒否する入力を別のモデルとして通すもの 5。R14 は 1 系統の中に 2 原因を書いた）、
**出力だけの差 4 系統**を確認した。同じ経路にある複数命令・引数は 1 系統と数える。
全入力の同等性の証明ではなく、受け入れ経路の棚卸しと限定した再現である。

対象は **50 命令、134 引数枠**。lexer の全 82 命令から NOT_YET 20、OUT_OF_SCOPE 11、ACTA 1 を除く。
REM、END、FRAG/FEND、WARN 10 命令も含む。134 は再現器の `ARGUMENTS` の枠数で、
可変長の名前/FVAR 列/WARN の出力引数は各 1 枠、CELL/HKLF/GRID 等の数値成分は個々に数える。
命令を変えた対照は **36 命令**、コード追跡だけは **14 命令**。別に原子、字句、HKL、CLI を調べた。
**127 入力**を takanawa、うち **80 入力**を SHELXL 2025/1 と逐次比較した。
各「比べた」は記載した形式の対照であり、その命令の全組合せを検証した意味ではない。

### 結果が黙って違う（重い順）

略記: `B/I/P` = `src/takanawa/shelx/` の `build.py/insfile.py/policy.py`、
`J` = `src/takanawa/job.py`。
`pkg/` = `~/claude/takanawa/env/lib/python3.14/site-packages/`。
再現名は全て `scripts/dev/probe_silent_input.py` のケース名。

| ID・命令/引数 | spec §5 の扱い | takanawa の実際 | SHELXL の実測 | 分類・根拠 | 直す案 |
|---|---|---|---|---|---|
| R01 DFIX/DANG、自由変数を使う目標 d | 暫定→段階2 | 21.5 を **21.5 Å の定数**にする。FVAR の微分なし | FVAR 2 を精密化。両命令とも最終 GooF は tak 2.438 / shelxl .754 | 結果。`pkg/iotbx/shelx/parsers.py:675`、`dfix_fvar`, `dang_fvar` | **この d を暫定エラーにする推奨**。14-1 で目標/FVAR の微分を実装 |
| R02 DFIX/DANG、負の d | 同上 | 負の値を通常の bond proxy の目標へ | 距離約1.45 Åの `DFIX -1.0 C1 C2` は不活性で restraint 0、takは1。DANGの負値はshelxlでは1だが、takの負の目標と結果が違う（GooF .754/.764） | 結果。`parsers.py:675`、`dfix_negative`, `dang_negative`。tak の base 対 negative の原子値最大差 .00284、fcf差あり | **負の d を暫定エラーにする推奨**。14-1。DANGをDFIXのanti-bumpと同一と推測しない |
| R03 原子sofの±25等、10で割った半整数境界 | §4.2は偶数丸めと記載 | ties-to-even。-25 は m=-2,p=-5 | `FVAR .8 .6 1.1`、sof=-25 の正常なLS0で、m=-3,p=5に相当するsof=.5。takは2。GooF 5.494/2.482。fv3のない+25はshelxlが未設定FVで停止、takは通る | 結果。`I:36/:174`、`coded_half_valid`, `coded_half25` | **境界値を暫定エラー、または符号化を直す推奨**。段階3前の小修正。spec変更はオーケストレーターへ |
| R04 AFIX n=0/1/2、座標のあるHの初期理想化 | n=1/2済、n=0暫定・I-11 | 130/131/132 のHは歪んだ入力位置のまま。n=0にnote、n=1/2は通知なし | 3形式ともLS0で137と同じ理想位置へ。H3Cの分率差最大.003578（約.05 Å）。n=1では差が固定される | 結果。`B:137/:165`, `model.py:166`, `hydrogens.py:305`、`h_base`, `h_n0/1/2` | **既存座標のこの形式を暫定エラー、または初期理想化を実装する推奨**。I-11、段階3。n=0だけの注意に閉じない |
| R05 SIMU/DELU/RIGU/ISOR、$元素 | 暫定→段階2 | iotbxはelementsに集めた後使わない。他の名前が無いと全原子になる | $OはO6だけ。ISORは restraint 36/6、SIMU30/0、DELU8/0、RIGU24/0 | 結果。`parsers.py:655/:666/:739`、`isor_element/named`, `simu_element`, `delu_element`, `rigu_element`。ISORの原子値差1e-5、fcf差あり | **元素指定を暫定エラーにする推奨**。13-1で展開、16-1/2/3で適用 |
| R06 ADP restraint、残基番号/class/*＋名前省略 | 同上 | 空i_seqs→None→全構造。class/*は残基数だけ全構造を重複適用 | 2残基のISOR_1は36/12、ISOR_XとISOR_*は72/36。明示したISOR_1 C1 C2は12/12 | 結果。`parsers.py:668/:739`、`isor_residue/named`, `isor_class`, `isor_star`。4命令共通分岐、実測はISOR | **この省略形式を暫定エラーにする推奨**。13-1で残基の実リストへ展開 |
| R07 DELU/RIGU、PARTを使う結合表 | 同上 | ADP用builderはconformer/sym_exclを受けず、異なる正のPARTも結ぶ | C1をPART1、C2をPART2とするとDELUは1/0、RIGUは3/0 | 結果。`B:209`, `pkg/iotbx/builders.py:173`, `pkg/smtbx/refinement/restraints/adp_restraints.py:55/:118`、`delu_part`, `rigu_part`。takはPARTなしと原子値・fcf同一 | **組合せを暫定エラー、または13-2を先に実装する推奨**。D-22の半径差とは別 |
| R08 ADP restraint、原子_$n | EQIV暫定→段階2 | 原子番号だけ渡し操作を捨てる | DELU C1 C2_$1（$1は+a並進）は1/0。対称指定なしは両者1 | 結果。`parsers.py:730/:755`、`delu_atom_sym`, `delu_atom`。takは両入力の原子値・fcf同一。ISORの並進は本来同じなので差の証拠にはしない | **参照を暫定エラーにする推奨**。13-1で操作保持、16系で適用 |
| R09 残基をまたぐ範囲 | §4.2で可 | 1残基内だけを検索し端だけ残す | ISOR C1_1 > C4_2 は12/24。4原子の明示は両者24 | 結果。`I:818`, `B:236`、`isor_cross_range/explicit`。原子値差1e-5、fcf差あり | **13-1で直す推奨**。間の原子の残基番号も保持。直るまでは交差範囲をエラー |
| R10 L.S.、負のnls | サイクル数、済 | range(-6)で0回。n_cycles==0にも入らずLS0のOSF保存と違う | -6は6回、lstにcycle1〜6。GooF .759/.754 | 結果。`I:717`, `J:208`, `refine.py:648`、`ls_negative` | **小修正で絶対値へ合わせ、確認まで負値をエラーにする推奨**。段階2入口。CGLSは同じ代入だが負値の実測なし |
| R11 EQIV、未定義・重複 | 暫定→段階2 | 未定義はget→None→恒等。重複はsetdefaultで最初だけ | どちらも入力エラー。takは通常DFIXと同じ原子値・fcf | 入力拒否を欠き結果へ進む。`parsers.py:601/:688`, `pkg/iotbx/builders.py:191`、`eqiv_undefined/duplicate` | **13-1で検査する推奨**。後方の定義を参照するeqiv_forwardは両者受理なので、一律の前方参照禁止は実測に反する |
| R12 SADI、奇数個の原子名 | 暫定→段階2 | len(atoms)//2で末尾を捨てる | 5原子は奇数個エラー。takは4原子と原子値・fcf同一 | 入力拒否を欠き結果へ進む。`parsers.py:703`、`sadi_even/odd` | **13-1で偶数検査する推奨**。14-2の定義変更を待たなくてよい |
| R13 命令に許されない範囲・後退範囲 | 後退は13-1で確認 | 命令別の検査より先に展開する | 試したSADIの>/ <、ISORの<は拒否。ISORの正方向は可 | 入力拒否を欠き結果へ進む。`B:237`, `I:826`、`range_reverse/chain`, `last`, `cross_range`, `isor_reverse` | **13-1で展開前の命令別文法検査をする推奨** |
| R14 原子トークンの読み方、2 原因: (a) `C2_1_$1`、(b) `C2_$1_1` | 原子名解決は段階2 | (a) `regex.match` は末尾を要求せず、`C2_1` だけを読んで `_$1` を捨てる（対称操作が消え、proxy は `rt_mx_ji=None`）。(b) 正規表現が全体に一致し、対称操作 1 と残基 1 の両方を読む（proxy に `x+1,y,z`） | (a) `** UNKNOWN ELEMENT 1 IN DFIX INSTRUCTION **`、(b) `** WRONG NUMBER OF NUMERICAL PARAMETERS **`。どちらも拒否 | 入力拒否を欠き結果へ進む。(a) は部分読み（`pkg/iotbx/shelx/lexer.py:75/:196`）、(b) は構文の受理（同じ箇所）。`sym_res_first`, `sym_op_first`。正しい複合表記の一般則は未確定（§4） | **13-1で、(a) は全体一致にして残りを拒否し、(b) は全体一致でも通るので `_$n_r` の並びを拒否する構文検査を加える推奨**。直したあとの確認は、`sym_res_first` と `sym_op_first` の両方が拒否されること（上の shelxl と同じ拒否） |
| R15 原子 sof の符号化 15（m = 2、p = −5、初めの占有率 p × FV2 = −5 × 0.6 = −3） | §4.2 の丸め（R03 と同じ規則。偶数丸めでも 0 から遠い方への丸めでも m = 2） | 負の占有率を検査せず精密化を終え、res を書く。C1 の座標が −11.37、3.76、−4.64 へ飛び（2 サイクル目の最大のずれ 289.9 Å）、最終 GooF 4.078 で終わる | `** NEGATIVE OCCUPANCY FOR ATOM C1 **`（標準出力と .lst）で拒否。精密化せず、t.res は空 | 入力拒否を欠き結果へ進む。`I:31`（Coded の m・p）、`I:65`（value）、`B:62`（占有率に使う）、`coded_half15` | **step 13-0c で、初めの占有率が負の原子をエラーにする推奨**（D58） |

R01等で最後にNPD警告が出ても、捨てた引数や違う意味は告知しないので、対応した警告とは数えない。
R11〜R15は正しい入力同士の数値差とは別の入力検査欠落である。

### 出力だけが黙って違う

| ID・命令/引数 | spec §5 | takanawaの実際 | SHELXLの実測 | 分類・根拠 | 直す案 |
|---|---|---|---|---|---|
| O01 LIST4/6、第2数値（倍率） | 4/6済、倍率の記載なし | codeだけ見て残りを捨て、倍率1のfcf | LIST4 99はmultiplier=99。LIST6 99の最初のFo²/Fcは53365.13/233.64、takは539.04/23.48。原子値は同じ | 出力のみ。`J:360`, `fcf.py:275`、`list`, `list_extra`, `list6_extra` | **倍率未対応の警告を推奨**／倍率出力の小修正。時期は持ち主へ |
| O02 HKLFとENDの間のLIST | §4.1で適用しない | ignoredとnoteに出すのに、fcfは全recordsのLISTから選ぶ | HKLF4;LIST4;END はshelxl LIST6、tak LIST4。原子値同じ。END後のLISTは両者無視 | 出力のみ。`J:360`、`list_after_hklf/end` | **小修正でafter_hklfを除く推奨** |
| O03 PLAN、負のnpeaks | 済、Q一覧は暫定 | abs(npeaks)個のQだけ、追加出力の警告なし | PLAN -3はMoleculeの表・紙面図も作る | 出力のみ。`fourier.py:464`, `listing.py`、`plan_negative` | **追加表/図が未対応という警告を推奨**／実装。出力範囲は持ち主へ |
| O04 FMAP等、未知語・余計な数値 | 読む、済 | 数値だけ抽出しFMAP2 garbage、FMAP2 0 53 99が普通のFMAP2になる | 前者は原子名不可、後者は数値個数エラー | 出力指定の検査欠落。`P:136`, `fourier.py:430`、`fmap_badword/extra`。PLAN/GRIDも同じ数値抽出、SHELXL実測はFMAPのみ | **数値と個数の検査を小修正する推奨**。PLAN/GRIDの許容数は先に調べる |

### 既知の項目（深掘りしない）

- FLATが正規方程式に入らなかった。現在はエラー、15-2で作り直す。
- SIMUのdmax無視は `restraints-survey.md`、16-2で作り直す。
- SADIの定義差は同findings、14-2で作り直す。
- RIGUの定義差は同findings、16-3で作り直す。
- 残基0の `_0` 明示参照が消える件は13-1の担当。別ブランチは見ていない。
- restraint の重みQ/n、数え方、Restrained GooFと表の差はD55/D56の既知の段階2作業。

### 害の無いもの、明示的に止まるもの

以下はその経路・対照だけの判定で、命令全体の認定ではない。

| 対象 | 観測・根拠 |
|---|---|
| classの一部の残基に名前が無い | dfix_class_missingは該当残基だけ restraint 1、両者同じ。`parsers.py:671`のskipはこの用途では妥当。無いclass自体はKeyErrorで明示停止 |
| RESIもないDFIX_* | starは両者 restraint 0。takanawaだけの脱落と判定しない |
| EQIVの定義が後 | eqiv_forwardは両者受理。マニュアルの記述から禁止を推測しない |
| ISORの正方向範囲・LAST | isor_range/explicitは両者24、isor_lastも24。C1 > C2 C4 は両者18（C1,C2,C4）。ANIS/HFIXの連鎖規則を流用しない |
| セル境界の自動ADP対 | *_boundary_ls0はC1=.98,C2=.08の1.4 Å対でDELU/RIGU/SIMUとも両者0。6cycleも0。非恒等操作を除くコードだけから不具合とは断定しない |
| SIMUの異PART間 | simu_partは両者6。R07はDELU/RIGUであり、SIMUへPARTの結合除外を加えてはならない |
| ISORの並進 | isor_atom_sym/atomはtak同じ。並進でUは変わらず、これだけでは操作無視の害を立証しない |
| ADP restraint のσ=0 | isor/simu/delu/rigu_zeroはZeroDivisionErrorと空resで明示停止。対応不足だが黙った結果差ではない。16系でzero=offを実装 |
| sofの10の倍数 | +10は固定0、±20は係数0のFV。±20はゼロ除算等で明示停止（coded_fv_zero/fv_minus_zero）。黙って続く問題とは分ける |
| m=-1 | coded_minus_oneとcoded_fixed_zeroは各エンジン内で原子値・fcf同一。sof=-11は固定0と整合。非収束のエンジン間最終値を合格扱いにせず、他パラメータへ一般化しない。I-3は残す |
| WARNの10命令 | warn_*で全てignoresの警告と元行保持。対応する表/出力を作らず文言と一致。TIME/HOPE/MOLEも警告あり |
| CGLS | cglsでfull-matrixと警告し、takのL.S.と同じ結果。DAMPもfull-matrixの意味となる。途中経路の一致は範囲外 |
| PLAN d1/d2 | plan_d1は制限を追わない警告。plan_d2（d1=0,d2=9）はwater選別を要求しておらず、独立の結果差とは数えない |
| SIZE・DISP μ・ZERR su | specで意図して計算しない。SIZEは実行し原子値不変、resに保持。他2つはコード追跡。CIFは作らない |
| HKLF単位行列とsm | policyは**単位行列なら受理**しs/smも使う。specの「行列の形を止めるのでsmは使えない」は実装より厳しい記述。非単位行列は拒否（hkl_identity/sm/scale） |
| HKL終端・バッチ・整数欄 | hkl_terminatorは終端後を読まない、hkl_batchはnrf=0で不変。整数欄と同じ整数の小数点付き欄はSHELXLでも同じ。C++はF8.0で、specのF8.2表記と区別 |
| 空の継続行 | WGHT .03 = の次に空行、その次に字下げした.5を置くと、両者b=0。空行で継続が終わり.5はコメント。I-6への限定した回答 |
| D指数 | 原子/FVARの_floatはD→Eを行う（numeric_d）。LIST/FMAP/GRID/PLAN/RESI等にはfloat直呼びもあり、Dで明示エラーになる場所がある。黙った差とは別 |
| WGHT f近傍 | policyは1e-4、Refinementは1e-6許容で、明示.3333を後段で拒否し得る。これも明示停止で、黙った差ではない。既定1/3は正常に使用 |

## 2. 命令・引数の棚卸し

既定値は実装が補う値。可変長リストは1枠、数値成分は個々の枠とする（`--inventory`）。
拒否される部分形式も受理の境界として記載する。WARNの出力引数は各命令内の既定値を実装せず全体を無視する。

| 命令 | 引数・既定値、読んだ後の行き先 | 確認 |
|---|---|---|
| TITL | rest全文→title→write_res/FCF/REM。!と=も題名 | たどった I:646、lexer:152 |
| CELL | λ,a,b,c,α,β,γの7数必須→uctbx、λ→DISP/HKL/Fourier | たどった I:649/B:44 |
| LATT | N=1、符号で反転、絶対値で中心格子→sgtbx、FCFの演算子 | たどった B:44。非中心対称fixtureでも使用したが単独対照ではない |
| SYMM | operation可変列、空白/末尾カンマを除きrt_mx→Fc/結合表。FCFは別に再構成 | たどった B:49、fcf:122 |
| SFAC | 元素リスト、複数行追加、$除去→atom番号→標準元素→it1992。長形式は拒否 | たどった I:661/B:74 |
| DISP | 元素,fp,fdp,μ、ちょうど4語。標準元素へ正規化→scatterer。μは意図的未使用。欠落はSasakiとnote | たどった I:667/model:141 |
| UNIT | contents列→最初のatom/LSで個数/重複検査、F000と内容警告。Fcの振幅に使わない | たどった I:581、fcf:224、J:84 |
| ZERR | Zと6su→保存、suを使わないのは明記済み。Zも精密化に使わず行を保持 | たどった I:655 |
| FVAR | osf=1とfv2…、複数行追加→Coded.value→occupancy affine constraint→res。LS0は入力OSF保存の枝（1.0は既知差） | 比べた numeric_d/fvar_negative/R01/R03。I:681、B:118、refine:663 |
| TEMP | 20°C、空なら保持、最初の数だけ。atom前のみ→reparametrisation→X–H温度補正 | 比べた h_temp。I:683、refine:273、constraints:124 |
| WGHT | a=.1,b=c=d=e=0,f=1/3、0〜6数。weighting→Refinement→smtbx重み、次の提案→res。c〜f非既定は拒否 | 比べた wght_default/lexical/continuation_blank。I:688、refine:204 |
| L.S. | nls=0,nrf=0,nextra=0、後2枠の非ゼロは拒否。nls→J→range | 比べた ls_negative/ls_none。I:713、R10 |
| CGLS | 同じ3枠と既定、full-matrix警告→同経路 | 比べた cgls。P:107 |
| DAMP | damp=.7,limse=15、0〜2数→対角1+damp/1000とshift/su制限 | 比べた damp_zero。I:719、refine:370 |
| HKLF | N,s=1,行列9成分,sm=1,m=0。4のみ。3〜10数/14以上/m≠0/非単位行列は拒否。単位行列は可。s→Fo²/σ、sm→σ | 比べた hkl_scale/identity/sm。P:201、reflections:175 |
| OMIT | s=-2,2θ=180の1/2数、またはh,k,lの3数。s>0と原子名形式は拒否→分解能/clip/代表指数class除去、未一致は警告 | 比べた omit_s、hkl形式は追跡。I:697/reflections:175 |
| MERG | n=2、2/3のみ→anomalous_flagとmerge。3は非中心対称でもFriedel平均 | 比べた merg3/merg_noncentric2/3/3_long。reflections:204。候補を後記 |
| SHEL | lowres,highres、2数必須。行が無ければ制限なし→dのmask（省略相当999/0は通常経路では使わない） | 比べた shel。I:710/reflections:195 |
| PART | n=0,sofなし、状態保持、sofはAFIX/atomより優先→conformer/sym_excl。負で特殊位置にsnapは明示拒否。ADPの別表はR07 | 比べた delu/rigu/simu_part、sof優先は追跡。I:723、B:307 |
| RESI | classなし,number=0、最初の2語を両順序で読む→label/重複検査/scope。alias第3語は捨てるが今回の使用形は両者エラーで未確定 | 比べた res_base/resi_alias/alias_used/R06/R09。I:541/:727 |
| AFIX | mn=0,d=形の既定（0/負はNone）,sof/U=元値。n5は中断rigid再開。riding/rotating/rigid、n1/2のflags、n0素通し。m12/>16/形をfitするrigidは拒否 | 比べた h_*。I:761/B:137/model:162。n5入れ子は追跡のみ |
| HFIX | mn必須,U=形による(-1.2/-1.5),d=形による,名前必須→範囲/元素/残基解決→H名とAFIX/0座標生成→通常AFIX。未一致は警告 | たどった hfix:182/:287/:414、I:497。今回のH対照は手書きAFIXでHFIX生成の再比較ではない |
| ANIS | n=全後続または数/名前リスト→isoからCIF Uijへ。前のatomも指定可。$Hは拒否、未一致は警告 | たどった hfix:204/:287、I:450/:505/:748、B:86 |
| FRAG | code=17,a=b=c=1,角=90。codeで識別し内部atomを保存。残りセルは使わないが、適用するm>16は拒否するので計算差なし。noteあり | たどった I:611/:643、P:263 |
| FEND | 引数なし、fragment状態を終える | たどった I:611 |
| EQIV | $code,operation→iotbxで全行収集→距離proxyの操作。R08/R11/R14 | 比べた eqiv*、sym_*。B:227 |
| DFIX | d,σ=.02,偶数の原子対→residue補足→iotbx bond行→manager→正規方程式。R01/R02/R11 | 比べた dfix*/star。B:202、parsers:673 |
| DANG | d,σ=.04,原子対→同じbond型、既定だけ違う | 比べた dang*、R01/R02 |
| SADI | σ=.02,原子対→bond_similarity→manager。定義差既知、奇数切捨てR12、範囲R13 | 比べた sadi*/range*/cross_*/last。parsers:695 |
| SIMU | s=.04,st=2s,dmax=2.0,名前。実際はdmaxを捨てcovalent pairだけ。R05/R06/R08 | 比べた simu*、dmaxは再調査なし。parsers:730、adp_restraints:6 |
| DELU | s1=.01,s2=s1,名前→1,2/1,3のpair→1/s²のproxy。PART/操作は脱落。第3数も受けて捨てる（SHELXLの許容は未確認） | 比べた delu*。adp_restraints:47 |
| RIGU | s1=.004,s2=s1,名前→別のpair表→3行。定義差既知。第3数も捨てる | 比べた rigu*。adp_restraints:110 |
| ISOR | s=.1,st=2s,名前→terminal判定→anisotropic非Hの6成分。第3数も捨てる | 比べた isor*。adp_restraints:173、R05/R06/R09 |
| LIST | 無いとcode6、空のLISTは拒否、倍率1。4/6以外拒否、書出しはcodeだけ | 比べた list*。J:356、O01/O02 |
| FMAP | code2,axis自動,nl53、負codeで正負ピーク。code≠2は警告してmapなし。axis/nlはGRID併用のみ、無しなら警告し自動 | 比べた fmap*。P:136/fourier:435、O04 |
| PLAN | npeaks20（0/空も20）,d1/d2をtuple保持するが使わない。d1≠0なら警告。abs(npeaks)がQ数、符号の追加表はO03 | 比べた plan_*。fourier:464 |
| GRID | sl,sa,sd,dl,da,dd、6数、各/100→explicit_grid。FMAPのaxis/nlと併用。不成立は警告し自動、FMAPなしは警告し無視 | たどった P:155/fourier:435/grids:58。新規GRID対照なし |
| SIZE | dx,dy,dzの3数、行をresへ。CIFだけなので黙って使わないことが仕様 | 比べた size。I:_NUMBER_COUNTS/write_res |
| REM | 全文コメント→res、!/=も処理しない | 比べた lexical。lexer:152 |
| END | 引数なし→AFTER_END、以後のatom/設定を読まない | たどった lexer:199、list_after_endは境界対照 |
| MORE | 全出力引数→ignores警告、行保持、出力量は実装しない | 比べた warn_more |
| BOND | 全出力引数→警告/保持、距離表なし | 比べた warn_bond |
| CONF | 全出力引数→警告/保持、torsion表なし | 比べた warn_conf |
| HTAB | 全出力引数→警告/保持、水素結合表なし | 比べた warn_htab |
| MPLA | 全出力引数→警告/保持、平面表なし | 比べた warn_mpla |
| RTAB | 全出力引数→警告/保持、任意幾何表なし | 比べた warn_rtab |
| WPDB | 全出力引数→警告/保持、PDBなし | 比べた warn_wpdb |
| TIME | 全引数→廃止命令の警告/保持、効果なし | 比べた warn_time |
| HOPE | 全引数→同上 | 比べた warn_hope |
| MOLE | 全引数→同上 | 比べた warn_mole |

### 原子・字句・HKL・CLI

| 入力群 | 消費先と検査 | 確認 |
|---|---|---|
| 原子name/sfac | 4字以内、実数sfacも整数性/範囲を検査、残基/PARTと合わせ重複拒否。HKLF前Qもatom。FRAG内、HKLF/END後は除外→scatterer→writer | たどった lexer:136/I:327/B:74/write_res:43 |
| x,y,z | Coded.value→全部freeならgrad_site、fixed/zeroなら固定。混在/fvはpolicy拒否。特殊位置はcctbx投影 | たどった I:31/P:218/B:95。半整数境界はR03、I-8/I-16は残す |
| sof | 省略11、多重度補正、PART>AFIX>atom、free/fvのgradとaffine constraint。負の係数はfv−1 | coded系（R03・R15）とh_overridesを比べた。B:118/:307/write_res:48。全優先順位の組合せは追跡 |
| U/Uij | 省略.05、1個/6個。11,22,33,23,13,12→CIF/U*。fv/部分固定は拒否。AFIX Uはisoへ、ANIS前なら変換に使用→Fc/BLAS-3 | たどった I:347/B:86/refine:_setup/adp.py |
| U=-T | .5<T<5、直前の-TでないatomのUeq。負の親は明示エラー。各cycle更新、smtbxの固有微分とは区別 | h_overridesで-1.2を比べた。I:78/:371/refine:50/:220/:244 |
| 数字 | Fortran正規表現、D/E、括弧suは別数、nan/inf不可。指数overflowの有限性は一様でない | Dはnumeric_d、他は追跡。I:167/:195/lexer:89。整数枠の丸めは未網羅 |
| 行/コメント | LF/CRLF、空行、字下げ、REM、!/=、glued mnemonic、大文字小文字。原文保持→writerがatom/WGHT/FVAR/AFIX等を置換 | lexical/continuation_blankを比べた、glued/CRLFは追跡。lexer:138/:160/:180/write_res:191 |
| AFIX入れ子 | n5でopen_rigid再開、ridingを飛ばしてpivot、次のAFIXでsof/U override更新。空群削除時はindex付直し | たどった I:428/:761、B:137、model:add_group_constraints。新規SHELXL比較なし |
| restraint の名前 | 通常/明示番号はBで確認、class/*はiotbx。通常の未一致・複数PARTはstrictで拒否。元素/操作/範囲/0残基は上記差 | 比べた。B:169/:202→iotbx lexer/parser→builders→manager |
| HKL書式 | 拡張readerは3I4,2F8.0,I4,F8.4、制御文字を空白にし短い行を補う。000でbreak、空はエラー。製品はindices/data/sigmaだけ使用 | 整数欄/終端/バッチを比べた。pkg/iotbx/shelx/hklf.h:61/:75、hklf.py:123、reflections:152 |
| 反射加工 | s/sm、σ絶対値/ゼロ→.1、分解能/OMIT、系統消滅、代表指数、平均、負強度clip→observations→Fc/勾配/重み→正規行列 | スケール/分解能を比べた。reflections:175/refine:273/normal_eqns:49。σ0は既存findingsを参照 |
| CLI | 最後のname、-a/-b/-c受理のみ、-g/-m範囲外として受理のみ、-tはimport前BLAS環境変数とavailable_threads。未知flagエラー | たどった cli:22/:57/J:280/:365。6flagは134枠に含めない。全対照-t1 |
| res/lst/fcf/fin | strict policy→モデル後unsupported→run→res。例外はstars/空res。notes表示。finは開始時削除/cycle後確認。fcf最終LS、Fourier専用Fo補正、writerはcoded値を保持 | たどった J:116/:292/:356/:365、write_res/fcf/fourier_data/listing。O01/O02実測、finは追跡 |

## 3. 再現と証拠

```sh
PYTHONPATH=src ~/claude/takanawa/env/bin/python scripts/dev/probe_silent_input.py --inventory
# 全127入力のtakanawa対照。既存の結果JSONを置き換える。
PYTHONPATH=src ~/claude/takanawa/env/bin/python scripts/dev/probe_silent_input.py
# 両エンジンの必要なケースを明示して再生成する例
PYTHONPATH=src ~/claude/takanawa/env/bin/python scripts/dev/probe_silent_input.py \
  base dfix dfix_negative dfix_fvar dang_negative dang_fvar \
  isor_element isor_named isor_residue isor_residue_named isor_class isor_star \
  delu_part rigu_part delu_atom delu_atom_sym isor_cross_range isor_cross_explicit \
  coded_half_valid ls_negative eqiv_undefined eqiv_duplicate sadi_even sadi_odd \
  list list_extra list6_extra list_after_hklf plan_negative fmap_badword fmap_extra \
  h_base h_n0 h_n1 h_n2 --shelxl
PYTHONPATH=src ~/claude/takanawa/env/bin/python scripts/dev/probe_silent_input.py --report
```

- 入力とnoisy HKLを同じものにして両エンジンへ複製する。公開の合成fixture
  `tests/shelxl/probe.py`と再現器自身から作り、CCDCデータは使っていない。
- 出力は `out/silent-audit/<case>/{takanawa,shelxl}/` のins/hkl/res/lst/fcf/stdout.txtとresult.json。
  SHELXLはプロジェクトの鍵を取って-t1、2g、自分は同時1本。裏へ回すシェルの実行はしない。
- 再利用はせず、caseのresult.jsonを先に失効、古いt.*を削除して実行。終了コードと終了印を検査し、
  非空resと最終GooFが揃うときだけrefinementとする。拒否を精密化成功と解釈しない。
- --reportは現在の定義のins/HKL SHA256を確認し、古いケースはstaleとして除外。
  今回の集計は127件、SHELXL80件、missing/staleとも0。audit-report.jsonに同じtak内での原子値差とfcf hash比較。比べは両方が完了したrefinementで、原子の集合、配列の長さ、FCFの有無を検査し、欠けるものは`comparable: false`と理由を書く（差ゼロにしない）。
  max_atom_value_differenceは座標/sof/Uの混じる診断値で、受入誤差の尺度ではない。
- 初期のbuild補助snapshotはSADIのsym_ops=Noneを列挙してTypeErrorになったケースがある。
  CLIは別に実行しており正常なres/lstが保存されている。再現器は修正済み。補助snapshotの失敗を製品の拒否と混同しない。
- 最初のSHELXL用atom行が80字を超えていたので、その結果は使わず継続行へ直して全対照を再実行した。
  以後は行長を実行前に検査する。
- 各項目の仮説は最大3個。例はEQIVの未定義/重複/前方定義、範囲の正常/後退/残基交差、
  符号化のm=-1/係数0/半整数。同一実装の複数命令での確認を、新たな調整規則の探索には使っていない。

公開の [SHELXL instructions](https://shelx.uni-goettingen.de/shelxl_html.php) も参照した（2026-10-26）。
EQIVの前方定義やRESI aliasでは、記述から実際の受理を推測しないよう実測と区別した。
バイナリ解析、コードの流用、内部数表の採取はしていない。参照したpkgコードにも
SHELXLのコードから取ったとの表示は見当たらず、そのようなコードに依拠して実装してはいない。

## 4. 未確定・上限に達したもの

- **MERG3＋強い異常分散**: P1、合成のf″(O)=3、同じdataでMERG2はGooF両者.483。
  MERG3は6cycleで.824/.827、30cycleで.805/.806。SHELXLの最後のmax shift/suは.095なので、
  完全収束後の差と断定しない。14件に含めず、段階4のMERGまたは19-4の差分試験へ。
- **RESI alias**: 第3語を_residue_ofが捨てるのは確実。ただし試した使用形はSHELXLもNo match、
  無し/未使用aliasは同じ。正しい循環鎖の使用例を得て13-1/段階3で再確認する。
- **ADPの第3数**: SIMUのdmaxは既知。他のDELU/RIGU/ISORも第3数を受けて捨てるが、
  SHELXLで無害な拡張かエラーか未実測。各16系でarityを確認する。
- **複合した原子接尾辞の許可文法**: R14は部分読みによる受理の証拠。正式な全順序、^PART、
  相対残基との組合せは13-1へ。 `_0` の別ブランチは読んでいない。
- **特殊位置**: min_distance_sym_equivとSPEC delの差、固定座標/Uijと自動投影、負PARTの操作範囲は
  既存I-8/I-12/I-16と `special-positions.md` のまま。m=-1も全パラメータで検証したわけではない。
- **HFIX/AFIX**: 種類全てやn5入れ子の組合せを新規数値比較していない。今回は合成CH3の
  n0/1/2,d,U/sof,TEMP。PART0のHのI-4、D-51の既知差は解決扱いにしない。
- **文法の端**: 小数を整数枠に書く場合の丸め、overflow、誤った複数CELL/LATT/RESI、
  重複/非標準SYMMのFCF再構成、全D指数、長いTITL/名前は未網羅。HKLの全制御文字・指数・追加波長欄も未比較。
- **全体**: lstの説明文はコピーしない。今回の比較はGUI行/数/生成有無/FCF/原子値中心で、
  127入力だけで§2の最終一致や全COD/CCDC回帰を保証しない。
- **R01（自由変数を使う DFIX・DANG の目標）**: 5 < |d| < 15 の対照は無い。公開の SHELXL instructions（2026-10-26 に要約ツールで確認）は、DFIX の目標の値を 0 から 15 の間とする。単位、15 を含むか、自由変数を使う目標に及ぶかは書かれていない。原文の引用は未確認。SHELX-97 Manual は未確認。原子の `Coded` の判定をそのまま流用しない。
- **R03（sof の ±25 など）**: ±25 の差は観測で支えられる。±15、±35、±45 を含む丸めの一般則は、step 13-0c で確かめる。
- **R04（AFIX 130・131・132 の H）**: 観測は AFIX 130・131・132（m = 13）だけ。ほかの m に広げる根拠は無い（D58 の「確かめた形に限る」）。
- **R07（DELU・RIGU の PART）**: 合成の入力は、別々の正の PART の間の誤った組があることを示すには十分だが、実際の乱れ全般の検証ではない。D58 の「実際に作られた組だけをエラー」はこれに沿う。
- **R10（負の L.S.）**: 保存済みの .lst には 6 サイクルのあと最後の構造因子の計算もある（この入力では最後の計算は省かれていない）。負の値一般を絶対値に置き換えてよいという証明ではない。

## 5. 判断と修正順の提案

製品変更はしていない。次はオーケストレーターが以下を選び、必要なspec/decisionを記録する。

1. **R01〜R10の確認済みの形式を、作り直すまで限定してエラーにする（推奨）**／該当実装を先に完成。
   命令全体の一括禁止は範囲が変わるので持ち主へ。D-13の限定ガードと、暫定機能全体の停止を区別する。
2. **R11〜R14は13-1の名前/文法検査で直す（推奨）**。R05/R06/R09の展開も13-1、
   R07は13-2、R01/R02は14-1、R08は16系の適用側で完成させる。
3. **R03/R10/O02/O04は小さな独立修正を早めに（推奨）**。R03はspecの偶数丸めと衝突するので、
   SHELXL同等化のD26の手順でオーケストレーターへ。R04はI-11を明示した段階3作業。
4. **O01/O03は当面警告（推奨）**／機能を実装。出力だけなのでD-13は警告で満たせる。
   倍率や歴史的な紙面図をいつ作るかは持ち主の出力範囲の判断が要る。
5. **MERG3とaliasは候補のまま残す（推奨）**／追加調査を発注。今の証拠で禁止/許容を作らず、
   19-4と段階3/4終了時の点検へ引き継ぐ。

持ち主の決定 D58（2026-10-26）の要点: R01・R02・R04・R10 は、作り直すまで shelxl で確かめた形だけをエラーにし（命令全体は止めない）、作り直すステップでエラーを外す。R07 は、iotbx が作った DELU・RIGU の restraint に別々の正の PART の原子の組が実際に出てきたときだけエラーにし、16-1・16-3 で作り直す（SIMU は今のままでよい）。O01・O03 は当面警告にし、作るかどうかは段階 4 の後に決める。R03・O02・O04・R15 は step 13-0c、R05・R06・R08・R09・R11〜R14 は step 13-1 で直す。文書では restraint と constraint を英語のまま書く。

## 6. 検証・コミット

- 指定の `PYTHONPATH=src ~/claude/takanawa/env/bin/python -m pytest -q -p no:cacheprovider tests/unit tests/test_probe_silent_input.py`:
  **1103 passed in 29.13s**（tests/unit の 1070 と、比べの単体試験 33 件）。製品コード・既存の試験は変更していない。
- 比べの検査を加えたあと、保存済みの出力で `--report` を回し直した。127件、SHELXL 80件、missing/stale 0 は変わらず、11 組はすべて comparable で、原子値差と fcf の一致も前と同じだった。findings の表の数値は変えていない。
- 再現器の全127定義について物理行が80字以下であること、50命令/134枠の一覧が
  lexer/policyの受理集合と一致すること、全127保存入力のSHA256、SHELXL80件、missing/stale=0を再確認した。
  新しい外部依存やデータを実行ファイルへ追加していない。
- 追加・変更したファイルは本findings、`scripts/dev/probe_silent_input.py`、`tests/test_probe_silent_input.py` だけ。
  SHELXL出力・合成出力はoutの下でgit対象外。mainの作業ツリーには書いていない。
- 作業コミット: `e46e9c2`（再現器）、`7a5896d`（80字対策）、`d3170e0`（結合表/符号化）、
  `e37be2f`（非中心対称/倍率）、`0c0567f`（棚卸しと結論）、`86cdd2f`（検証記録）。レビューの指摘への対応は `e6b0742`（比べの検査と単体試験）と、その後の findings のコミット。
  全コミットに指定のCo-Authored-Byを付け、stage2/silent-auditへpushする。マージは行わない。
