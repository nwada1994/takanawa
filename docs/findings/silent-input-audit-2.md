# restraint の黙って違う入力経路の再点検（19-3a）

基準: `c6bdb3c`、spec v1.60、SHELXL 2025/1。製品は変更しない。再現器は `scripts/dev/probe_silent_input_2.py`、出力は git 管理外の `out/silent-input-audit-2/`。

## まとめ

結果が黙って違う **2 系統**（A01 は今回の発見、A02 は D72 の既知の差）、shelxl が止める入力を通す **0 系統**、出力だけが黙って違う **1 系統**（O21）。害の無いもの・明示的に止まるものは、下表に12群と追加の対照を記す。各系統は観測した形式に限る。

対象は **25 命令・62 引数枠**。可変長の原子列・係数列・BIND/FREE の2原子は各1枠、数値成分は別々に数え、命令に付く接尾辞と範囲・対称・元素指定は名前列の構文として別に追跡した。新プローブ **95 入力**と、1回目の再現器による **20 入力**を、それぞれ takanawa と SHELXL の両方で回した（各115回。重複する構造や同じ命令の対照を含むので115種類の独立した構造ではない）。結果JSONの入力ハッシュを新プローブ全95件で照合した。双方の出力は別ディレクトリ、shelxl は鍵付き `-t1`・2g。試験は unit 1968 passed。通常の全体試験は shelxl の同時実行を避けるため 17 passed の時点でこちらから中断した。

## 命令と引数の棚卸し

略号: `I` = `src/takanawa/shelx/insfile.py`、`R` = `src/takanawa/shelx/restraints.py`、`C` = `src/takanawa/shelx/connectivity.py`、`N` = `src/takanawa/restraints.py`。共通の流れは `R:160` で HKLF より前を読む → `R:234` の名前解決 → `shelx/build.py:293` の compile → `refine.py:225` の評価・正規方程式 → `job.py:271`・`listing.py:161` の表。数値の可変長列・名前の可変長列は各 1 枠と数える。

| 命令 | 引数枠と使用先 |
|---|---|
| DFIX、DANG | 各 d・σ・原子対の3枠。`R:66` の既定値、`N:628` の target と符号化自由変数、`N:842` の距離と anti-bump（DFIX の負のみ）。15 以上は自由変数の式 |
| SADI | σ・原子対の2枠。`N:757` の群、`N:664` の共通対と同一σの結合、`N:797` の評価 |
| SAME | s1・s2・原子群の3枠。`R:66` と `N:706` の残基・群・結合表、`N:757` から SADI と同じ行。`etc.` は入力ではなく出力の省略印（`listing.py:190`） |
| CHIV | 目標・σ・中心原子列の3枠。`N:111` で結合表から隣接原子、`N:182` で体積 |
| FLAT | σ・原子列の2枠。`N:492`、`N:530` の平面 |
| DELU | s1・s2・原子列の3枠。`N:208` の1,2・1,3、`N:368` の射影。重なりは別命令ならエラー |
| SIMU | s・st・dmax・原子列の4枠。`N:389` の距離と結合表の末端、`N:448` の6成分 |
| ISOR | s・st・原子列の3枠。`N:389` で等方性を除く、末端とσを選ぶ。0・負の検査も同所 |
| RIGU | s1・s2・原子列の3枠。`N:282` の結合表と最小σ、`N:312` の局所軸と成分。基準時点では ΔZ ≥ 8 の zz 除外は未実装（D72、別作業中） |
| SUMP | 目標・σ・係数と自由変数番号の列の3枠。`N:552` と `N:584`、`refine.py:343` の自由変数 |
| XNPD | 主値の下限1枠。`R:93`、`refine.py:398`、`adp.py:131`。restraint の行ではない |
| BUMP | σ・選択列の2枠。`shelx/policy.py:27` 等で拒否（D71） |
| DEFS | sd・sf・su・ss・maxsof の5枠。`R:27` の前方状態を各行に保持。maxsof 非1は `policy.py:97` でエラー |
| CONN | 配位数上限・半径・名前の3枠。`C:41`、`C:123`、`C:297` の結合表 |
| BIND、FREE | 各2原子（BIND は PART 番号2個も可）を1枠。`C:41` と結合表 |
| EQIV | 番号・操作の2枠。`R:160` で定義を集め、`R:207`・`R:234` で `原子_$n` の像に使う。未定義・重複はエラー |
| RESI、PART | RESI の class・番号・alias 3枠、PART の番号・sof 2枠。`I` で原子状態、`R:155`・`C` の互換性、占有率は `shelx/build.py:53` |
| MORE | 値1枠。`job.py:285` と `listing.py:161` の表閾値、他の効果は警告 |
| L.S.、CGLS | 各 cycle・nrf・nextra の3枠。`I:726` と `refine.py`。負 cycle、未対応の後2枠は `policy.py` でエラー。CGLS は full matrix と警告 |
| BLOC | 引数列1枠。`policy.py:27` で範囲外エラー |
| DAMP | damp・limse 2枠。`I:732` → `refine.py` の対角と shift 制限 |

選択構文 `_n`・`_class`・`_*`、`>`・`<`・`LAST`、`$元素`、`_$n` は独立命令ではなく名前列の構文。`R:207`、`R:234`、`I:830` で解決し、各 compile に AtomRef として渡す。`_*` は残基0を含まない。特殊位置・対称像・PART は各 compile の確認済み範囲に応じて明示的に拒否する。

`.res` の restraint 数と REM は `shelx/write_res.py:123`、個数と Restrained GooF は `refine.py:255` と `refine.py:979`。表を出さない判定は `job.py:285` と `job.py:315`、実際の行と Summary は `listing.py:161`。

## 1 回目の R・O の現在

元の観測の形についての状態で、派生形すべての正しさを保証するものではない。ステップは `docs/plan.md` と D58 の記録に基づく。

| ID | 状態・根拠 |
|---|---|
| R01 | 修正。DFIX/DANG の目標は `N:86` の自由変数式、`N:628`、`N:842`。step 14-1 |
| R02 | 1回目に試した正のσの形は修正。DFIX の負の目標は anti-bump、DANG は通常の目標。負のσとの組合せには新たに A01 が残る。`N:628`・`N:842`、step 14-1 |
| R03 | 修正。半整数は0から遠い方に丸める。`I:31`、`tests/unit/test_insfile.py:126` |
| R04 | 元の観測形はエラー。座標のある AFIX 130〜132 等は `policy.py:333`、I-11 は未決 |
| R05 | 修正。`$元素` を `R:234` で選択し自前の ADP 行へ渡す |
| R06 | 修正。接尾辞付き・名前省略を残基単位で展開。`R:234` |
| R07 | 安全側に変更。DELU の PART 選択は `N:223` でエラー、RIGU は `C` の結合表を使用。SIMU は別 PART も距離で選ぶ |
| R08 | 明示的エラー。ADP の明示対称参照を `N:220`・`N:297`・`N:417` で拒否。距離 restraint の EQIV は保持 |
| R09 | 修正。残基をまたぐ範囲をファイル順に展開。`I:830`、`R:234` |
| R10 | 元の形はエラー。負の L.S./CGLS は `policy.py:167`、絶対値への実装は未 |
| R11 | 修正。EQIV 重複と未定義をエラー、前方参照は許す。`R:160`・`R:234` |
| R12 | 修正。SADI 奇数選択を `R:145` でエラー |
| R13 | 修正。命令に許されない範囲を `R` の選択器でエラー |
| R14 | 元の2形式をエラー。`R:207` の選択器と構文検査 |
| R15 | 元の入力時の負占有率はエラー。`shelx/build.py:53`・`tests/unit/test_policy.py:510`。精密化途中の負もエラー（D63） |
| O01 | 警告。LIST 倍率を使わないと `policy.py:106` |
| O02 | 修正。HKLF 後の LIST を使わない `job.py:495`、`tests/unit/test_job.py:669` |
| O03 | 警告。負の PLAN の分子表・図は未実装 |
| O04 | 元の FMAP の2形式をエラー。`shelx/policy.py` と `tests/unit/test_policy.py`。PLAN/GRID への一般化は別途確かめる |

## 結果が黙って違う

| ID・命令/引数 | spec の扱い | takanawa の実際 | shelxl の実測 | 分類・根拠 | 直す案 |
|---|---|---|---|---|---|
| A01 DFIX/DANG、負の d と負の σ | §6.7 は負の DFIX を下限、σ = 0 はエラー | `DFIX -1.0 -.02 C1 C2` で距離1.45 Åの下限は不活性、0行。警告なし | 同入力は通常の距離目標 1.0 Å として DANG の1行、Restrained GooF .752。正のσの対照は両者0行 | 結果。`N:628` はσを abs にして捨て、負の d だけで anti-bump を決める。`antibump_inactive_negative_sigma`・`antibump_inactive_positive_sigma`。6サイクルの .res の原子欄最大差 .00049、FVAR 1 は .83781 / .83768。`dang_negative_target_negative_sigma` は逆に tak 1 / shelxl 0行、正σでは両者1行 | DFIX・DANG で負の d と負の σ の組合せを暫定エラーにする |
| A02 RIGU、原子番号差 ≥ 8 の組の zz | 基準 v1.60 は RIGU の全3成分、D72 で zz を作らないと決定済み | C1–S2（ΔZ = 10）に3行、.res も3 restraint。表を書かない警告はあるが、計算の差は知らせない | 同じ `rigu_delta_z_10` は2行、.res も2 restraint。対照の DELU は両者1行 | 結果。`N:312`、`rigu_delta_z_10`、`delu_delta_z_10`。D72 と `findings/rigu.md` の既知の差、別 worktree で修正中 | D72 の規則を組み込み、調整外の構造で比べる |

## shelxl が止める入力を通す

この点検で確定した系統は現時点ではない。

## 出力だけが黙って違う

| ID・命令/引数 | spec の扱い | takanawa の実際 | shelxl の実測 | 分類・根拠 | 直す案 |
|---|---|---|---|---|---|
| O21 DFIX/DANG、正の目標と負のσ | 表と Summary は shelxl に合わせる（§9.3） | 命令名そのままの列と行。σは絶対値、警告なし | DFIX は DANG、DANG は DFIX の列と行。両者1 restraint、σ .0200 | 出力。`N:628` で符号が失われる。`dfix_negative_sigma`・`dang_sigma_negative` と正σの対照。6サイクルの正目標 DFIX は .res 原子欄最大差 .00001 | σ の符号を表示種別まで保持し、確認した形の表・Summary を合わせる |

表を省略するときの警告は、計算の差まで告知するものとは数えない（A02）。負の d では分類の違いが計算にも及ぶので A01 に数える。

## 害の無いもの・明示的に止まるもの

| ID・命令/引数 | spec の扱い | takanawa の実際 | shelxl の実測 | 分類・根拠 | 直す案 |
|---|---|---|---|---|---|
| H01 DELU と RIGU、同一対 | 両方適用、DELU/RIGU 表は警告して省略 | 1+3=4行、2つの表の警告 | 4行 | 限定した対照で一致。`delu`・`rigu`・`delu_rigu` | 追加修正なし |
| H02 SIMU と ISOR、同一原子 | 両方適用 | 6+12=18行 | 18行 | 限定した対照で一致。`simu`・`isor`・`simu_isor` | 追加修正なし |
| H03 DFIX と負の DFIX、同一対 | DFIX の負は anti-bump、BUMP はエラー | 2行、`dfix_bump` は明示エラー | 負の DFIX との組合せは2行、BUMP との組合せは1行 | `dfix_antibump`・`dfix_bump`。BUMP 自体は D71 | BUMP は現状維持 |
| H04 同じ組を重ねる | 種類別の選択規則、未確認 DELU 重複はエラー | 異σ SADI は2行、SIMU は6、ISOR は12、RIGU は3。DELU は重複エラー | それぞれ2、6、12、3、1行 | `sadi_repeat`・`simu_overlap`・`isor_overlap`・`rigu_overlap`・`delu_overlap`。SIMU/ISOR の Summary のσも一致 | DELU は確認範囲を広げるまでエラー維持 |
| H05 余分な数・語 | 不正入力エラー | DFIX の3個目の数、余計な名前を拒否 | いずれも拒否 | `dfix_extra_num`・`dfix_extra_word` | 追加修正なし |
| H06 ISOR 0・負、SIMU/RIGU 0 | ISOR の0は除外、ISOR 負・SIMU 0・RIGU 0 はエラー | 0のISORは0行、他は明示エラー | 同じ順に0・6・6・3行 | `isor_zero`・`isor_negative`・`simu_zero`・`rigu_zero`。D68・D69 の意図した差 | 追加修正なし |
| H07 CONN/BIND/FREE と DELU | 結合表を使う | CONN 0 と FREE は0行、BIND は1行。表省略警告 | 0・0・1行 | `conn_delu`・`free_delu`・`bind_delu` | 追加修正なし |
| H08 特殊位置・PART | 確認されていない ADP はエラー | 特殊位置の ISOR/RIGU と負の PART の DELU をエラー | それぞれ12・0・0行で終了 | `special_isor`・`special_rigu`・`part_negative_delu`。特殊位置 DFIX は両者1行 | エラー維持 |
| H09 等方性・H/D・自由変数占有率 | 適用できる行だけを生成 | 等方性との ISOR/SIMU は6行、H/D の ISOR は0、H/D の DFIX は1。自由変数占有率の DFIX/ISOR は1/12 | 同数 | `iso_isor`・`iso_simu`・`hd_isor`・`hd_dfix`・`fv_dfix`・`fv_isor`。LS0 の限定観測 | 追加修正なし |
| H10 残基をまたぐ範囲と対称像 | 解決して使う | 範囲 ISOR は24行、DFIX の並進像は1行 | 同数 | `cross_isor`・`cross_isor_explicit`・`symmetry`。原子の等方性やほかの対称操作には一般化しない | 追加修正なし |
| H11 表と Summary、MORE 2 | 対応する種類は書く | DFIX・SADI・ISOR 混合の行と Summary は同じ文字列（14行） | 同じ | `mixed_more2`。`job.py:285`、`listing.py:161` | 追加修正なし |
| H12 FLAT と CHIV | 未確認の CHIV 配位数はエラー | 明示エラー | FLAT 2行、CHIV は不正の警告 | `flat_chiv`。有効な CHIV との組合せを確かめたものではない | 有効な配位の組合せを別途確かめる |

追加の確認: `simu_dmax_low` / `simu_dmax_high` は両者 0 / 6 行、`simu_many_pairs` は両者12行で表を省略する警告が出た。`isor_terminal` は12行と Summary のσが一致。`sadi_zero` / `sadi_negative`、`same_zero` は明示エラー。`flat_zero` / `chiv_zero` は両者1行。`dfix_bad_atom_number` の末尾の8は余計な数ではなく両者ともσ 8 として使う。`dfix_threshold`・`sump_rounding`・`more_unverified` は表を省いて理由を警告した。`bloc` はエラー、`cgls` は full matrix の警告、`damp` は正常に処理した。

`same_sadi_valid` は両者7行（SAME の表は警告して省略）、有効な `flat_chiv_valid` は両者2行。`isor_element`・`isor_last`・`isor_class`・`isor_star` の実測は保存出力を参照。6サイクルの混合・重複7入力では、最終の restraint 数と GooF の表示は一致、.res の原子値の最大差は 0〜0.00001。途中の表の値は一部違うが、途中の精密化の一致は spec §2 の対象外。これだけで収束や su の合格と判定しない。

## 確かめていないこと

- 115入力は合成構造の限定した観測で、入力の全組合せの証明ではない。実データでの収束・su の合否判定は今回していない。6サイクルの数値差だけで収束とみなさない。
- 負のσの符号が自由変数目標や負の目標の全範囲・混在群・精密化の全過程にどう効くかは未確定。A01 の例と、正目標の出力 O21 は実測した。
- RIGU の ΔZ の境界と三斜セルの調整外検証は D72 の別作業に委ねる。基準 c6bdb3c にその修正は含まれていない。局所軸の未確認の極近傍も検証していない。
- 特殊位置、EQIV の全操作、正負の PART と残基・元素・H/D を全命令に組み合わせてはいない。SAME の etc. の複雑な群、複数の未対応表の順、FLAT の同点・巨大値と丸め境界の全例は既存試験とコード追跡にとどまる。
- DFIX σ = 0 の shelxl は終了した .res に restraint 数を残したが GooF を取れず、正常な精密化と判定していない。PLAN/GRID の余分な語・数の一般則も未検証。

## オーケストレーターの対応（2026-11-02）

- A01 と O21 は同じ原因で説明できる: shelxl は、σ が負の DFIX を DANG として、σ が負の DANG を DFIX として読む（表の種類が入れ替わり、負の目標では DFIX の下限（anti-bump）と DANG の通常の目標が入れ替わる）。上の 4 形（`antibump_inactive_negative_sigma`、`dang_negative_target_negative_sigma`、`dfix_negative_sigma`、`dang_sigma_negative`）はすべてこの読み方と合う。ほかの形（自由変数の目標、混ざった群）は確かめていない。
- decisions D58 の扱い（作り直すまで、shelxl で確かめた形に限ってエラー）に従い、DFIX・DANG の負の σ をエラーにした（`src/takanawa/restraints.py` の `compile_distances`、`tests/unit/test_distance_restraints.py::test_negative_sigma_is_an_error`）。読み替えを入れるかは、後のステップで決める。
- エラーにするのは、名前を解決して**展開された** DFIX・DANG の負の σ（明示の σ と、`DEFS` の負の既定から受けた σ。残基の接尾辞 `_X`・`_1`・`_*`、自由変数の目標、EQIV の像を含む）。展開先の無い残基の接尾辞（残基 0 だけの構造の `DFIX_* 1.6 -.02 C1 C2`）は、既存の「当てはまらない残基は飛ばす」規則どおり、エラーにならず 0 本。`DEFS -.02` の後でも明示の正の σ は受け付け、DFIX より後の `DEFS -.02` は前の DFIX に効かない（レビューで確かめ、`test_explicit_or_earlier_positive_sigma_is_accepted_next_to_negative_defs` に残した）。
- ほかの命令の負の σ の今の扱い（レビューの確かめ。新しい「黙って違う」問題とはしない。根拠はそれぞれの findings）:

| 命令 | 今の扱い | 場所（`src/takanawa/restraints.py`） |
|---|---|---|
| SADI | エラー | `compile_sadi` |
| SAME | s1・s2 ともエラー | `compile_same` |
| SIMU・ISOR | s・st ともエラー | SIMU・ISOR の compile |
| RIGU | エラー | `compile_rigu` |
| DELU | `max(abs(σ), .001)` | `compile_delu` |
| CHIV・FLAT・SUMP | `max(σ, .0001)` | 各 compile |
| DEFS | 符号を保って後の命令へ渡し、各命令の規則を当てる | `src/takanawa/shelx/restraints.py` |

- A02 は main の D-81（fe745af、spec v1.61）で直った（`compile_rigu` の `skip_zz`、`rigu_delta_z_10` で True）。上の観測の表は基準のコミットの時点のもの。
