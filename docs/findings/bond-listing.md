# L-3 結合表の調査

## 調整外の入力（結果を見る前に選定）

COD 1566848、2023204 の CIF から ACTA を除き BOND を追加した入力、および合成 P-1 の独立 seed 201・202 を調整外とする。調整外の結果は診断・実装の調整には使わない。結果が基準外なら、調整用入力に同じ形を作って調べる。

## 使用する部品

実装前に cctbx、smtbx、iotbx を検索した。`crystal.calculate_distances` と `calculate_angles` は座標とセルの共分散を受け取る。`iotbx.cif.geometry` に呼び出し例があり、`smtbx.refinement.least_squares` は constraint の Jacobian を通した共分散を返せる。適用できる条件の検証が必要。

## 調整用の初期観測

既存の `probe_bond_table` の base、parts、conn_radius、bind_eqiv と、bind_eqiv の番号を `$5` にした合成入力を SHELXL 2025/1、L.S. 0、`-t1`、2g で実行した。結合表は距離の昇順、非結合原子は `no bonds found`。PART は `^a` 等を付ける。明示 EQIV の `$5` は結合表と凡例で `$5` のままで、凡例の式は `-x, -y, -z` のようにコンマの後に空白がある。SFAC に C H O があり O の原子が無い入力でも 3 元素の半径が出る。既存 L-0 の観測では BOND が無くても結合表を出す。これらは SHELXL の出力のみの観測で、takanawa の適合性は未比較。

BOND の引数を同じ合成入力で変えた観測では、`BOND 1`、`BOND 2`、`BOND 1 2` は通常の表と同じ行を出し、`BOND C1` は表を出さなかった。後者は §9.3 の「BOND があるとき表を書く」と一致しないので、行を省かない方針で扱いを検討する。`BOND $H` では、H は距離の順で重原子の間に挿入されず、重原子の近傍の後ろに追加された。H 自身を中心とする塊はなかった。

8 サイクルの調整用合成入力では、smtbx の最終共分散に Jacobian と `su_scale` を適用し、cctbx の距離の共分散計算に ZERR を加えた。C1–C2 は 1.449198 Å、su 0.001462 Å（SHELXL の印字 1.4492、0.0015）、C2–C3 は 1.451773 Å、su 0.001466 Å（SHELXL の印字 1.4518、0.0015）。共分散とセル誤差の他の形は未検証。

`t_exyz_same_site`（P2₁/c、EXYZ・EADP、40 サイクル）の調整用比較では、同じ座標の C1・N99 の間の 0 Å の対は結合表に書かれず、O4 から同じ位置への近傍は C1 の 1 行にまとまった。一方、結合表の N99 の行は残る。BOND の表では重複する中心 N99 の塊は出なかった。表示だけで 0 Å と同じ位置への重複を除くと、BOND の距離・角度表はこの入力では全行一致した。対称操作は逆方向の操作から番号を確保すると、凡例と参照番号もこの例で一致した。他の対称群での規則は未確認。

`t_riding_eadp`（riding H、40 サイクル）では、結合表の近傍順は精密化前に作った順のまま、数値は最終座標のものを使っていた。riding H が入る距離と角度には su が出なかった。H の等距離の順と角度の丸めには差が残り、H3B の角度が SHELXL 108.14°、takanawa 108.15°（印字の丸め境目）だった。

固定座標の調整用 2 入力（C1 のみ固定、C1・C2 とも固定）は、距離・角度表が全行一致した。双方が固定でも ZERR による C1–C2 の su は 0.0001 Å と印字された。逆心上の C1 と一般位置 C2 の合成データから生成した収束入力では、C2–C1–C2 の 180° に su はなく、表は全行一致した。入力と一致しない反射を使った非収束の特殊位置の試行は、収束後の精度の比較には数えない。

AFIX 56 と 59 の五員環では、内部の距離と角度は ZERR や、59 の可変倍率があるときにも su を印字しなかった。等距離の近傍の順は実装と 3 中心で異なった。これらの行は省かず、等距離の候補と中心を警告で名指しする。

多数の長い名前を置いた調整用入力では、結合表の中心の行は 116 桁まで折り返さずに出た。BOND の行は、近傍が 8 個を超えても距離の行を出すが、各行の角度は先頭 7 個まで、末尾の名前の凡例も先頭 7 個までだった。各近傍名の欄は 9 文字。近い等距離の組には順序差があり、中心と候補を警告で名指しする。

PART・RESI 番号・明示 EQIV・格子並進の調整用 5 入力の BOND 表は、角度・距離の丸め境目の 0.0001 Å を除き一致した。LS 0 で不一致だった R1 はこの表の比較から除いた。

PART を持つ原子の対称像は、`C1^a_$1` の順で表示された（PART の文字が対称番号より前）。

自由な H の試行では精密化中の移動が大きく、8 サイクル後の両プログラムは未収束であるため、su の精度比較には使わない。BOND の相手の選択は初期の H の位置によると観測した。初期には C2 の近傍でない H が最終座標では近づいた例で、SHELXL は C2–H を加えなかった。

`BOND $H` の調整用で、H が 2 原子の間にあると両方の塊に H が出た。一方、重原子と近い H が並進の対称像だけにある入力では、その対称像は BOND に加わらず、対称凡例も作られなかった。確認した範囲では入力された H の像だけを表示する。

BOND 無しの main（d4af942）比較は合成 3 入力（通常、PART、EXYZ）で実施。日時・メモリを除き、.res と .fcf は 3/3 一致、.lst は追加した結合表・凡例を除いて 3/3 一致した。

## 調整外の結果

先に選んだ合成 seed 201・202 と COD 1566848・2023204 を実行した。調整外の出力は原因の診断や直しに使っていない。合成 seed 201 は距離行 14・角度を含む値 20、seed 202 は距離行 15・値 23 で、行名・行数と、印字の分解能を考慮した値に基準外 0。COD 2023204 は距離行 28・値 47 で同じく基準外 0。COD 1566848 は SHELXL 47 行、takanawa 44 行で行数が一致せず、先頭から対応した 44 行について名前の不一致と値の基準外は 0。いずれも su の 1% を印字から判定できる欄は 0。両プログラムは最終計算に到達したが、各入力の収束の厳密な判定は未完。行数差の理由は未調査。

未使用の `SFAC T` は従来モデルを構築できたが、cctbx の共有結合半径表は T のラベルを受け付けないため、表示処理だけが止まった。T の表示半径は同位体 H の半径を使う。T 原子を実際に置くと、今回の変更以前からモデル構築で cctbx が停止する（この作業ではモデル構築を変更していない）。この回帰の発見時に最初の全体試験を中断し、修正後の版で回し直す。

## 仕様の文案（古い。直し後の文案は末尾の「仕様の文案（D-102、直し後）」）

- §5 の BOND: `BOND` と `BOND $H` で .lst に距離・角度の表を書く。表の対象と不確かな行の警告は §9.3。CONF・HTAB・MPLA・RTAB・WPDB は従来どおり警告して続ける。
- §9.3 の 7: 初期の結合表の順を保ち、最終座標から距離と角度を計算する。重原子の後に初期像の H を加えるのは `BOND $H` のとき。L.S. 0 では su を書かず、精密化後は制約 Jacobian を通した完全共分散と ZERR のセル誤差を用いる。確認した riding H と同一 AFIX 剛体内の幾何量、対称性で 180° に決まる角度には su を書かない。角度と末尾の名前は 7 欄まで。重なった位置の表示は上記観測に従う。未確認の選択や同距離の順は対象を警告で名指す。
- §9.3 の 8: BOND の有無にかかわらず、Cordero の共有結合半径と、初期座標の重原子の結合表を出す。SFAC の各元素の半径を出し、H は結合表に入れない。半径の差に伴う SHELXL との差は受け入れる（D-22）。
- §9.3 の 9: 対称像の操作番号と式を、結合表の後に凡例として書く。観測した EQIV の番号は維持する。生成操作の順序や特殊な重なりは追加検証が必要。
- D-102（仮）: L-3 の結合表・対称凡例・BOND の表は省かず出し、不確かな形は対象を警告で名指す。残る差と未検証の条件は `findings/bond-listing.md` に記録する。

上の文案は採用を意味しない。未調整 COD 1566848 の 3 行差、表示 su の 1% を判定できる入力、全体試験の結果を確認する前に完了とはしない。

共分散行列を取得できない場合は、計算できなかった su の組を原子名で個別に警告し、幾何の値と行は出す。三斜・単斜・斜方以外で ZERR に非ゼロの値があるときは、セルの共分散を確認していないため対象の su を名指しする。これを直すため、2 回目の全体試験は 7% の時点で中断し、修正後にやり直す。

追加の調整用観測: EXYZ のない同じ位置の 2 原子は、PART が同じ場合も異なる場合も、第三の原子からの近傍と BOND の中心の両方に表示された。0 Å の直接の対は表示されなかった。同位置の近傍を 1 つにまとめる扱いは EXYZ 群だけに限る。未使用 EQIV のみでは凡例は出ないが、別の自動生成操作が使われた場合は未使用 EQIV も凡例に出た。

C–C を 2.030 Å に置いた合成入力では、SHELXL の C 半径 0.770 Å と Cordero の 0.760 Å の境目により SHELXL のみに結合が出た（D-22）。別の 100 反射・30 サイクルの調整用入力では双方とも収束し、10 距離行・16 個の距離と角度は印字分解能を考慮して基準外 0、su の 1% を判定できる 14 欄も基準外 0。距離には最大 0.0003 Å の差があり、小さい差として記録する。

2333601 の restraint を外した 10 サイクルは収束せず（SHELXL の最大 shift/su は 1 を大きく超える）、373 対 372 距離行、対応した値 679 のうち 604 と su 534 のうち 237 が基準外で、収束した比較には数えない。この観測をきっかけに角度の大きな su を合成入力で再現した。cctbx の `geometry.angle.variance` は座標の寄与を度²、セルの寄与をラジアン²で返すため、数値微分で確かめた上でセルの寄与を度²に換算する。大きいセル誤差で再比較したところ、判定できる su は 1% 以内。SHELXL は角度 su を 9.99、距離 su を 9.9990 で表示上限とした（それぞれ大きな ZERR の調整用入力）。

セル誤差の換算と、EXYZ 群に限定した重複処理の後で、事前指定の調整外 4 入力を同じ条件で再実行した。合成 2 件と COD 2023204 の結果は上と同じで、COD 1566848 も 47 対 44 行の差が残る。調整外の詳細を診断や修正には使っていない。

調整外 4 入力の最終サイクルの最大 shift/su は、SHELXL／takanawa の順に seed 201 が 0.000／0.000、seed 202 が 0.000／0.000、COD 1566848 が 0.001／0.000、COD 2023204 が 0.000／0.000（絶対値、印字値）で、どちらも収束している。

調整外の合否は 4 入力中 3 入力が基準内、1 入力が基準外。基準外の COD 1566848 は行数が一致せず、原因は未調査である。

全体試験（修正前）は 3841 passed、13 failed、18 skipped、2 xfailed、528 deselected。13 件は HFIX の比較試験が、等距離の順の不確かさを知らせる新しい出力警告を、HFIX の SHELXL 警告に含めて完全一致させていた。警告自体は残し、HFIX 専用の比較から表示警告を除く。多数の等距離の組は、先頭 3 件と残り件数を理由ごとに 1 行にまとめる。

警告集約と試験の比較対象の修正後、失敗した HFIX の 13 ケースを含む関連試験は 38 passed。全体試験を再実行する。

修正後の全体試験（`PYTHONPATH=src SHELXL_MEM=2g ~/claude/takanawa/env/bin/python -m pytest -q`）は終了コード 0、3855 passed、0 failed、18 skipped、2 xfailed、528 deselected、5 warnings（2329.17 秒）。

## 調整外 1566848 の 3 行の内訳（訂正）

両 .lst の BOND の節を並べて確認したところ、結合表は両方とも同じ 44 行だった。先の 47 行という数は、比較スクリプトが SHELXL の BOND の節の後まで読み続け、別の節の 3 行を誤って数えたもの。対象原子の組の不足はなく、半径差（D-22）による行も 0 行。両プログラムの結合表は同じで、SHELXL／Cordero の半径は C 0.770／0.760、H 0.320／0.310、N 0.700／0.710、O 0.660／0.660、S 1.030／1.050 Å。

| 誤計数した SHELXL の行 | 実際の節と意味 | takanawa の BOND の節 |
|---|---|---|
| `C7-H7 0.930 2.440 119.96 3.014 O3` | 水素結合 C7–H7···O3、H···O 2.440 Å、恒等像 | 対応する BOND 行なし |
| `C9-H9 0.930 2.337 115.98 2.869 O2` | 水素結合 C9–H9···O2、H···O 2.337 Å、恒等像 | 対応する BOND 行なし |
| `GRID -2.273 -2 -2 2.273 2 2` | フーリエ格子の設定であり原子の組ではない | 対応する BOND 行なし |

前の 2 行には H が含まれ、入力に PART はない。これらは BOND の結合の不足ではないため、共有結合半径の和による判定は該当しない。比較スクリプトを後続の節で止めて既存の .lst を再集計すると、1566848 は 44 対 44 行、値 76 個に基準外 0、名前・形・su の有無の不一致 0。調整外は 4 入力中 4 入力が基準内となる。上の「47 対 44」「基準外 1」の記述を訂正する。この確認は指定された 3 行の切り分けであり、調整外の構造を用いた製品の診断や変更は行っていない。

## main 取り込み後の負の PART の比較

main（1caa8f0）を衝突なしで取り込み、step 22b の結合規則を反映した。重原子の表示は共通の結合グラフを使う。`BOND $H` の H の選択も、異符号でも PART の絶対値が同じなら恒等像を結ぶように修正し、絶対値が異なる例とともに単体試験で確かめた。H の非恒等像は従来どおり表示しない。

22b の調整用 `probe_negative_part_compare.py` の seed 3、二回軸近傍、等方性の入力に BOND を加え、同じ DISP、40 サイクル、`-t1`、2g で比較した。両者とも収束し、PART −1 の N1 の行は `no bonds found` で一致。結合表の原子の組と対称操作は一致、BOND は双方 9 距離行・10 値で、対称操作番号を対応させると値・su の有無に基準外 0。距離の最大表示差は 0.0001 Å。su の 1% を印字から判定できる欄は 0。

操作番号そのものには差があり、SHELXL の `$1 -x+1,-y+1,-z+1` と `$2 x,-y+1,z` が takanawa ではそれぞれ `$2` と `$1`。SHELXL の凡例には表示される結合に使われない `$4 x-1,y,z` と `$5 -x+1,y,-z` もある。番号と凡例の一般則は未解明で、この比較は名前・凡例の完全一致には数えない。複数の非恒等操作を使うときは影響する中心と相手を警告で名指す。先の異方性版は 22b の既存ガードで停止するため、比較には等方性版を使った。関連試験は 100 passed。

main 取り込みと上記修正後、コミット・push の後に全体試験を nohup で実行し、終了まで待った。終了コード 0、3907 passed、0 failed、18 skipped、2 xfailed、527 deselected、5 warnings、2371.10 秒。警告は `test_stop_read.py` の 5 ケースで生じた `refine.py` の除算の RuntimeWarning。

main の取り込み（step L-3 の仕上げ）: main（0f448b3）を取り込むマージのコミット 850edb0 を作り、push した。衝突は tests/unit/test_policy.py だけで、両方の試験を残した（BOND の出力の試験を先に、続けて main の EXTI の試験）。src/ の job.py と shelx/policy.py は衝突せず自動で統合され、直しは加えていない。

取り込み後（push 後）の全体試験（`PYTHONPATH=src SHELXL_MEM=2g ~/claude/takanawa/env/bin/python -m pytest -q`）は 3949 passed、0 failed、18 skipped、2 xfailed、527 deselected、5 warnings（3205.45 秒）。警告は前の記録と同じ test_stop_read.py の 5 ケースで生じた refine.py の除算の RuntimeWarning。同時に走った別の試験と shelxl を分け合ったため、前回の 2371 秒より長い。

## レビューの指摘の直し（2026-11-12）

`stage3/bond-listing` の e9202b6 に対する Fable 5.2 のレビュー（必須 4、おすすめ 8）を直した。作業は Sonnet 5.5。調整用の入力は合成（`scripts/dev/probe_bond_listing_fix.py` の `CASES`）と、tests/data/cod の調整用の実データ（2243994、2244034、2244206）。調整外の 4 入力（COD 1566848・2023204、合成 seed 201・202）は診断にも直しにも使わず、直したあとに 1 回だけ回した（下）。

### main の取り込み

main（7baf9d9、step 22c の一部だけ固定の座標、spec v1.81）を取り込んだ（b30a9bd）。衝突は `tests/unit/test_policy.py` の末尾だけで、BOND の出力の試験と 22c の試験を両方残した。22c の側のコードは変えていない。`tests/unit/` は通った。

### 1. 節の順（必須 1）

調整用の入力（`base` を 8 サイクル）に `FMAP 2`（GRID 無し）と `BOND`（`FMAP 2` と `GRID`、`FMAP 2` だけの形も）を足して比べた。shelxl は `Bond lengths and angles` → `FMAP and GRID set by program` → `R1 = … after merging` の順で、takanawa は逆だった。直した（`job._bond_tables` を `_final` の FMAP の塊の前に置いた）。空行は shelxl が、Most Disagreeable Reflections の表の後に 3 つ、BOND の塊の最後の空行に 1 つ足して 2 つ、`FMAP and GRID` の見出しの前に置く（BOND が無ければ表の後の 2 つ）。takanawa も同じにした。試験: `tests/shelxl/test_bond_listing_shelxl.py::test_bond_tables_come_before_the_fmap_lines`（FMAP 無し、`FMAP 2`、`FMAP 2` と `GRID`）と、`tests/unit/test_bond_listing.py` の単体試験。

### 2. su を書かない条件（必須 2）

riding 系の H の行を shelxl と比べた（`probe_bond_listing_fix.py` の `rid`、`rid2`、`rid3`、`rid4` と、それぞれの .res の AFIX の n を替えた入力）。いずれも 40 サイクル、`BOND $H`、収束した最終の値（shelxl の最大 shift/su は 0.000）。

| 形 | X–H の距離の su | H を含む角度の su |
|---|---|---|
| AFIX 23・33・43・93・163（n = 3、m ≠ 0）、137・147（n = 7） | 無し | 無し |
| AFIX 24・34・44・94・164（n = 4）、138・148（n = 8）。結合長を精密化する | 有り（Jacobian を通した分散。0.0121、0.0257、0.0151、0.0291 など） | 無し |
| AFIX 3（m = 0、n = 3） | 無し | 無し |
| AFIX 7（m = 0、n = 7） | 無し | 無し |
| AFIX 4、8（m = 0。結合長を精密化する） | 有り | 無し |

takanawa は旧版で `kind == 'riding_h'` の全部で su を落とし（n = 4・8 の距離の su を黙って落とす）、m = 0 の riding と rotating は Jacobian を通した su を書いていた（shelxl は無し）。直した規則は `bond_listing.bond_lines` の `riding_rule`（直し 2 で `su_rule` に広げた。「直し 2」を見る）: riding・rotating の群の原子を含む行は、その群の親（pivot）との距離と、親を中心にした角度だけを確かめた形とする（距離の su は群が結合長を精密化するときだけ書く。角度の su は書かない）。親以外との距離・角度（H を含むのに親を中心にしない角度など）は su を書かず、`su: riding atom not at its parent, not verified` と行を名指す。su の差は印字の最後の桁（H8 の 0.0291 と 0.0290 など、0.3%）まで。

実構造の `BOND $H`: tests/data/cod の調整用の 3 構造を、deposit の AFIX・HFIX のまま 15 サイクルで比べた（restraint はそのまま、ACTA を除く）。

| 構造 | AFIX | 距離行 | 値 | 基準外 |
|---|---|---|---|---|
| 2243994 | 13、23、43、137、147、自由な H | 92 | 200（su 無し 80） | 0 |
| 2244034 | 13、23、43、147、自由な O–H | 103 | 213（su 無し 79） | 0 |
| 2244206 | 13、23、137 | 71 | 157（su 無し 62） | 0 |

全部、行の名前・並び・su の有無が一致した。AFIX 13 も含む。2333601（restraint を外して 10 サイクル）は、いまの製品が 22b の負の PART の guard（`non-unit fixed occupancy with negative PART atom <H> near symmetry 2`）で止めるため、回せなかった（以前の比べは収束しておらず、数えない）。

AFIX 56・59 の剛体の環に置換基の原子が 1 つ結合する入力（`rigid_ext`、`rigid_ext59`）で、環の外の原子との距離と角度は su つきで shelxl と一致した（環の中の行は su 無し）。等距離の並びの差は旧来どおり警告している。

### 3. H の恒等でない像（必須 3）

`BOND $H` で、H が特殊位置にある親の対称像として r1 + r2 + 0.5 Å の中にあるときの shelxl の行を、二回軸の上の水の O（`h_axis`、C 1 2/c 1）、鏡面の上の O（`h_mirror`、P 1 21/m 1）、反転中心の上の O（`h_inversion`、P -1）で調べた。shelxl はどれも H の像の行（`H1_$n`）も、H–O–H の角度も書かず、入力の H だけを書く。並進の像だけが近い H（旧来の調整用）も書かない。takanawa の旧来の挙動（恒等の像だけ）と一致した。このうち並進、二回軸・鏡面・反転中心で親の位置を保つ対称操作は確かめた形とし、ほかの操作（三回軸、らせん・映進で親の位置を保たないもの）で像が近いときは `hydrogen image not listed (not verified)` に中心と H と操作を名指す。ついでに: 重原子の間に結合が 1 つも無い入力では、shelxl は `BOND $H` でも見出しも H だけの塊も書かない（`h_only`）。takanawa も書かないようにした。

### 4. 採点（必須 4）

採点を `scripts/dev/bond_listing_score.py` に移し、§2 のとおりにした。値は shelxl の su の 0.05 倍＋印字の最後の桁 1 つ以内、su の無い欄は最後の桁 1 つ以内（値を比べる）、su の有無は一致、su は 1%＋印字の最後の桁 1 つ以内（1% が最後の桁より小さくて 1% を判定できないものも、丸めを超えて違えば不合格。判定できるものは `su_judgeable` に数える）。節は空行 2 つ、警告の行、次の節で止める（旧版は FMAP の GRID の行などを数えた）。単体試験: `tests/unit/test_bond_listing_score.py`。

既存の .lst を走らせ直さずに採点し直した（`out/bond-listing/rescore.log`）:

| 入力 | 行（shelxl／takanawa） | 値 | 基準外 | su の判定できる欄 |
|---|---|---|---|---|
| seed 201 | 14／14 | 20 | 0 | 0 |
| seed 202 | 15／15 | 23 | 0 | 0 |
| COD 1566848 | 44／44 | 76 | 0 | 0 |
| COD 2023204 | 28／28 | 47 | 0 | 0 |
| 2333601（restraint 無し 10 サイクル。収束していない） | 372／372 | 679 | 値 603、su 307（収束した比べに数えない） | 534 |

旧い「373 対 372」は、旧い抜き出しが FMAP の `GRID -0.685 …` の行を距離の行（`I23^b`、`GRID`）として 1 行多く数えた誤りで、GRID の誤計数だった（修正後は 372 対 372。未収束とは関係なく、行の数は初期座標で決まる）。1566848 の「47 対 44」も同種の誤りで、44 対 44。レビューが目で照らした 2023204 の C8–C9（1.4932／1.4933）の 0.0001 Å は印字の最後の桁 1 つ以内。

su の偏り: 調整用の入力 65 件（収束していない `special` と 2333601 を除く）の、su が 0.003 Å（距離）か 0.15°（角度）以上の欄 710 個で、takanawa の su は shelxl より平均 0.1% 小さい（小さい 44、大きい 8、印字で同じ 658）。調整外 4 入力では、同じ欄 120 個で平均 0.3% 小さい（小さい 10、大きい 0）。1% の中で、向きは小さい側。shelxl 自身も向きで違う（C1–C2 0.0026、C2–C1 0.0027）。

`(0.0000)` の表示: 両方の原子の座標を固定して ZERR を 0.0001 にした入力（`tiny_su`）で、shelxl も `1.4500 (0.0000)` と書く。takanawa と一致した。

### 5. 警告を理由ごとに分けた

`bond_lines` は (行, 理由) の `notes` を返し、`job` が理由ごとに 1 行にする（先頭 3 件と残りの数）。理由: 共分散の失敗（エラーの文ごと）、セルの共分散を確かめていない、riding の原子が親でない、su の計算の失敗、値の計算の失敗（`0.0` を書いた行。別の理由として必ず名指す）、H の像。

### 6. 操作番号

`out/bond-listing` の中の shelxl の .lst のうち、凡例のある 50 本（調整用だけ。調整外のディレクトリは除く）で、番号の振り方の規則を比べた（`scripts/dev/probe_bond_listing_opnumbers.py`）。凡例が全部一致する本数は、旧規則（逆向きの辺を先に、i の順）が 33 本、レビューの案（相手の番号の順だけ）が 30 本、次の規則が 46 本。残り 4 本は shelxl の凡例にだけある使われない操作が増える入力で（使われている番号は一致）、使われている番号の凡例と行まで一致するのは 44 本（残り 6 本は等距離の並びの差で、警告している）:

1. 原子の組 (a, b)（a ≤ b。操作は a に当てる）を a の番号、a = b の組は同じ a の他の組より後、b の番号の順に並べ、同じ組の操作は空間群の操作の順（回転部分）、次に並進で番号を振る。
2. 残りの操作（b に当てるもの）を、表の順に振る。

shelxl の凡例にだけある使われない操作は、HTAB の EQIV（takanawa は HTAB を使わない）と、負の PART の入力で出る。操作番号の警告（`symmetry operator numbering not verified`）は、生成した操作があり、次のどれかのときだけ出す（持ち主の決定 A、2026-11-12）: 同じ距離の組が結合表にある（番号は表の順に従う）、HTAB が EQIV を名指す（`HTAB N2 Br1_$1`）、負の PART がある。それ以外（ふつうの P2₁/c の分子など）では出さない。生成した操作が 1 つだけでも、等距離の組があれば出る。番号は 1 通りに決まるので、2 つ以上の条件を足すかは持ち主に確かめる。

### 7. おすすめ 7〜12

- 等距離の判定幅を 5e-5 Å にした（`TIE_WIDTH`）。
- 距離の違う H の並び: 2244034 の O8（H8A 0.8756、H8B 0.8202）で shelxl は距離ではなく原子の並びの順に書く。takanawa も並びの順にした（旧版は距離の昇順で、H8B が先だった）。合成（`h_order`、H4A が長い）でも一致。警告は無し。
- 単斜・斜方の ZERR: 単斜の α・β・γ の誤差を 1 つずつ 0.2° にした入力（`zerr_mono_a`、`_b`、`_c`）、斜方（`zerr_orth_a`、`_b`、`_c`）、三斜で、shelxl は対称性で 90° に決まる角の誤差も入力のとおり使う（takanawa と一致、距離の su は最後の桁 1 つ以内）。警告は不要。正方・三方・六方・立方で ZERR が 0 でないときの警告（セルの共分散を確かめていない）は残す。
- BOND の塊を try で囲み、例外が出ても `R1 = … after merging` と `Highest peak` を書く。SFAC の元素で cctbx の半径の表に無いラベルは `0.000` で書き、`has no radius for the SFAC label (0.000 written)` と名指す（T は H の半径）。D の原子があって restraint の無い入力は、今も走る（`d_atom`、D は H と同じに結合表に入らず、`BOND $H` の H として書く。shelxl と一致。D の半径は shelxl 0.320、Cordero 0.310）。
- 結合表の見出しの TITL を 119 文字まで空白で埋め、前に空行 3 つを置いた（shelxl に合わせた。旧来の他の見出し（`Final Structure Factor Calculation for`）は埋めていない。ここでは触れない）。
- 試験の `108.14` → `108.15` の置き換えを H3B の行だけにした。

### 8. `BOND C1`（持ち主の決定、2026-11-12）

原子名を付けた BOND だけがある入力は、距離と角度の表を書かず警告する。shelxl の観察: `BOND C1`・`BOND C1_0` は表なし。`BOND C1 C2` は C2 の塊 1 つだけ（C2 の近い原子のうち C1 だけ。C1 の塊は無い）。takanawa はどちらも表を書かない。plain の BOND（`BOND`、`BOND $H`、`BOND 1`、`BOND 2`、`BOND 1 2`）が 1 つでもあれば、`BOND C1` が加わっても表は書かれる（shelxl も同じ）。`BOND $H C1` は表を書き（shelxl も同じ）、名前の行は警告で名指す。試験: `tests/unit/test_bond_listing.py`。警告の文言（直し 2、持ち主の決定 B）は、名前が 1 つだけなら「shelxl は表を書かない」、名前が 2 つ以上なら「shelxl は塊を 1 つ書き、takanawa は書かない」と名指す。

### 9. 調整外 4 入力（直した製品で 1 回）

結果を見る前に決めた 4 入力（COD 1566848・2023204、合成 seed 201・202）を、直した製品（be49665 の前の 5241b14）と新しい採点で 1 回だけ回した（`scripts/dev/probe_bond_listing_holdout.py`、`out/bond-listing/holdout-final/`、ログ `holdout-final.log`）。そのあと、重原子の結合が無い入力の「節を書かない」直しを入れた（4 入力には結合があり、影響しない）。

| 入力 | 行（shelxl／takanawa） | 値 | 基準外（値／su／su の有無／名前・形） | su の判定できる欄 | 結合表と凡例 |
|---|---|---|---|---|---|
| seed 201 | 14／14 | 20 | 0／0／0／0 | 0 | 一致 |
| seed 202 | 15／15 | 23 | 0／0／0／0 | 0 | 一致 |
| COD 1566848 | 44／44 | 76 | 0／0／0／0 | 0 | 一致 |
| COD 2023204 | 28／28 | 47 | 0／0／0／0 | 0 | 一致 |

4 入力中 4 入力が基準内。最終サイクルの最大 shift/su（shelxl／takanawa）は 0.000／0.000（seed 201）、0.000／0.000（seed 202）、−0.001／0.000（1566848）、0.000／0.000（2023204）で、どちらも収束している。基準外は無く、調整外の結果を診断に使っていない。

### 調整用の入力の走らせ直し（直し後の製品）

`scripts/dev/probe_bond_listing_rescore.py` で、out/bond-listing の調整用の入力 69 件を takanawa だけ走らせ直し（shelxl の .lst はそのまま）、BOND の表を §2 の採点で、結合表と凡例を比べた（ログ `out/bond-listing/rescore-tuning-final.log`）。BOND のある 64 件中 54 件が合格。残り 10 件は既知: 等距離の並び（警告している。剛体の環 4 件、`coincident_parts`、`width`）6 件、共有結合半径の差（D-22）の `radius_boundary`、収束していない `special`（合わせたデータの `special_matched` は合格）、22b の guard で止まる 2333601、原子名を付けた `BOND C1 C2`（shelxl が塊を 1 つ書く。書かない）。結合表の行が一致するのは 60 件、使われている番号の凡例が一致するのは 68 件。

### 全体の試験

`PYTHONPATH=src SHELXL_MEM=2g ~/claude/takanawa/env/bin/python -m pytest -q`（be49665 で、c14b636 までの文書の変更の前）は 4088 passed、0 failed、18 skipped、2 xfailed、527 deselected、5 warnings（2589.86 秒）。警告は `test_stop_read.py` の 5 ケースで生じた `refine.py` の除算の RuntimeWarning（前から）。

### 仕様の文案（D-102、直し後）

- §5 の表（212 行）: `BOND` の行を分ける。`BOND`（`BOND $H`、`BOND 1`、`BOND 2`、`BOND 1 2` を含む）は .lst に距離と角度の表を書く（§9.3 の 7）。原子名を付けた BOND だけがある入力（`BOND C1` など）は shelxl に合わせて表を書かず、警告する（`BOND C1 C2` のように 2 つの名前では shelxl が塊を 1 つ書くが、書かない）。CONF・HTAB・MPLA・RTAB・WPDB は従来どおり警告を出して続ける（.lst の表は作らない）。
- §9.3 の 7: BOND の表は `Final Structure Factor Calculation` の後、`FMAP and GRID set by program` の前に書く（Most Disagreeable Reflections の表の後に空行 3 つ、`FMAP and GRID` の前は 2 つ。すべての重原子の間に結合が無いときは、見出しも H の塊も書かない）。原子ごとの塊は `<原子> - Distance Angles` の行で始まり、空行で終わる。近い原子は結合表の順（重原子）で、`BOND $H` のときは続けて H を原子の並びの順（距離の順ではない）に書く。H は入力にある H だけを書き、二回軸・鏡面・反転中心の上の親に対する像や並進の像は書かない（shelxl も書かない。これ以外の操作の像が近いときは警告で名指す）。PART は絶対値で比べる。距離は小数 4 桁、角度は 2 桁、su は括弧に書く（距離の su の上限 9.9990、角度 9.99。0.00005 未満は `(0.0000)`）。角度の欄と末尾の名前は先頭 7 つまで。su は、精密化の最後の完全な分散共分散の行列と ZERR のセルの誤差から計算する（三斜・単斜・斜方のみ。ZERR は対称性で 90° に決まる角の誤差も入力のとおり使う。ほかの晶系で ZERR が 0 でないときは対象の su を警告で名指す）。su を書かない行: L.S. 0 の全部、角度が 0° か 180° の組、分散が 0 の組、AFIX の剛体（56・59 など）の内部（同じ操作の行。操作が違う行は su を書かず警告で名指す）、AFIX n = 1・2 の群と placed の群の原子を含む行（su を書かず警告で名指す）、riding・rotating の群の原子を含む行（親との距離は、結合長を精密化する n = 4・8 のときだけ su を書く。親を中心にした角度は書かない。親でない相手との行は su を書かず警告で名指す）。距離は shelxl と最大 0.0003 Å（印字の最後の桁）、su は takanawa が 0.1〜0.3% ほど小さい側に偏る（1% の中）。
- §9.3 の 8: BOND の有無にかかわらず、`Covalent radii and connectivity table for` の見出し（TITL を 119 文字まで空白で埋める。前に空行 3 つ）、SFAC の各元素の Cordero の共有結合半径（T は H の半径、表に無いラベルは 0.000 を書き警告）、初期座標の重原子の結合表を書く。H・D は結合表に入れない。近い原子は距離の昇順。等距離の組（差が 5e-5 Å 未満）の順は警告で名指す。
- §9.3 の 9: 対称像の操作番号と式を、結合表の後に `Operators for generating equivalent atoms` の凡例で書く。番号は、原子の組の下位の番号（組の 2 つの原子のうち番号の小さい方）に当てる操作を、その番号、次に上位の番号の順（自身との組は後）、同じ組では空間群の操作の順に振り、残りを表の順に振る（50 本の shelxl の凡例で確かめた）。明示した EQIV の番号は維持する。shelxl の凡例にだけある使われない操作（HTAB の EQIV、負の PART の入力）は書かない。生成した操作があり、同じ距離の組が結合表にある、HTAB が EQIV を名指す、負の PART がある、のどれかのときは警告する（直し 2、持ち主の決定 A）。
- D-102（1 行）: L-3 の結合表・対称凡例・BOND の表は省かず、確かめた形は shelxl の規則で書き、確かめていない形（親でない riding の行、特殊位置でない H の像、同距離の並び、shelxl だけにある凡例の操作、AFIX n = 1・2 と placed の群の原子、剛体の群で操作が違う行）は対象を警告で名指す。原子名だけの BOND は表を書かず警告する。残る差は `findings/bond-listing.md`。

## 直し 2（2026-11-12、レビューのおすすめ 1〜4、持ち主の決定 A・B）

`stage3/bond-listing` の b32a3c9 に対する見直し（必須 0、おすすめ 1〜4、意見）の直し。

### 決定 A: 操作番号の警告の条件

`bond_listing.operator_order_warnings(graph, operators, equal_distances)` は、生成した操作があり、次のどれかのときだけ名指す: 同じ距離の組が結合表にある（`job.py` は等距離の警告と同じ条件 `bool(uncertain_order)` を渡す）、HTAB が EQIV を名指す（`HTAB N2 Br1_$1`）、負の PART がある。等距離の組の条件は、生成した操作が 2 つ以上のときだけ効く（操作が 1 つなら番号は表の順によらず $1 なので。オーケストレーターが足した、持ち主の決定 A の「必要なときだけ」の範囲）。HTAB の EQIV と負の PART の条件は、shelxl の凡例にだけある操作が番号をずらしうるので、操作が 1 つでも効く。

試験（`tests/unit/test_bond_listing.py`）: `test_operator_numbers_are_named_only_where_they_can_differ`、`test_equal_distances_with_a_single_generated_operation_name_nothing`、`test_an_htab_with_an_eqiv_or_a_negative_part_names_the_operators_too`。

### 決定 B: `BOND C1 C2` の警告

名前が 1 つの BOND は前と同じ文言（shelxl は表を書かない）。名前が 2 つ以上の BOND には「shelxl writes one block for two atom names, which takanawa does not」を足した（表だけの入力と、plain の BOND と並んだ入力の両方）。前は 2 つの名前の単体の試験が無かった。試験: `test_bond_with_two_atom_names_writes_no_block_and_says_shelxl_writes_one`、`test_bond_with_two_atom_names_beside_a_plain_bond_is_named`。

### おすすめ 1: BOND の無い入力の標準出力

結合表は BOND の有無にかかわらず書くので、BOND の無い入力でも標準出力に次が出る。(a) `connectivity equal-distance order not verified`（等距離の組があるとき）。(b) `symmetry operator numbering not verified`（決定 A の条件のとき）。takanawa だけで確かめた: セル縁をまたぐ 2 原子（生成した操作 2 つ、等距離なし）は、HTAB が EQIV を名指すときだけ (b) を出し（`C1: C2_$2; C2: C1_$1`）、無いときは出さない。BOND の無い P2₁/c で反転と二回らせんの像が両方結合する分子は、条件のうえでは (b) が出なくなった（この形の入力は走らせていない）。

### おすすめ 2: 採点の穴

- `bond_listing_score.score`: 片方だけに表があると `table_missing` で不合格（`passes` False）。両方に表が無いと合格（`passes` True）。`assert_scores` の KeyError は起きない。
- `probe_bond_listing_rescore.py` は `score` を常に通す（前は SHELXL に表があるときだけ）。`--existing` を付けると takanawa を走らせ直さず、既存の takanawa/t.lst を採点する。
- `END`（使われていない正規表現）を消し、`su_bias` を `__main__` の前へ移した。

既存の .lst の採点し直し（`PYTHONPATH=src env/bin/python scripts/dev/probe_bond_listing_rescore.py --existing out/bond-listing`、ログ `out/bond-listing/rescore-existing.log`。takanawa は走らせ直していない）:

| 集計 | 入力 | 合格 |
|---|---|---|
| 全部 | 69 | 59 |
| SHELXL と takanawa の両方に表が有る | 62 | 54 |
| SHELXL に表が有り、takanawa に無い（`fix/bn_d` = `BOND C1 C2`、`tuning_real` = 2333601 の guard） | 2 | 0 |
| SHELXL にも takanawa にも表が無い（`bn_h`、`fmap_only`、`h_only`、`neither`、`no_bonds`） | 5 | 5 |
| SHELXL に表が無く、takanawa に有る（余分な表） | 0 | — |

- 両方に表が有る 62 件の不合格 8 件は前からの既知（等距離の並び 6、`radius_boundary` 1、収束していない `special` 1）。
- `rescore-tuning-final.log` と比べると、変わったのは表が無い 5 件だけ（前は採点せず、今は両方に表が無いので合格）。行数、`same_rows`（60）、`same_used_legend`（68）は同じ。
- 余分な表は 0 件なので、その入力の形は無い。

### おすすめ 3: 確かめていない形を名指す

`bond_lines` の su の規則は `su_rule` になった（前の `riding_rule`）。

- AFIX n = 1・2（`fixed` の群）と `placed` の群の原子を含む行は、su を書かず `su: AFIX n = 1 or 2, or placed atom, not verified` で行を名指す。値と行は出す。
- 剛体の群の原子だけの行で、操作が違う行（例: AFIX 66 の環の C1–C1_$1）は、su を書かず `su: rigid group atoms in different symmetry operations, not verified` で名指す。同じ操作の行は前と同じく su を書かない。

確かめた形は残した: riding・rotating の規則（前と同じ）。`10 + x` で座標を固定した原子（AFIX の群ではない。23 行目の形。`su/both_fixed`、`su/one_fixed` は su を書いたまま合格）。環の外の原子との行（`rigid_ext`、su を書いたまま）。

採点し直した入力への影響は無い: `out/bond-listing` の BOND のある SHELXL の .ins（90 件）の AFIX は 0、3、4、7、8、13、23、24、33、34、43、44、56、59、93、94、137、138、147、148、164 だけで、n = 1・2 は無い。剛体（56・59）の 4 入力の takanawa の .lst の BOND の節に、操作の付いた行（`_$`）は無い。

試験: `test_atoms_of_an_afix_n_1_or_2_group_or_a_placed_group_are_named_without_su`、`test_rigid_group_rows_in_one_operation_have_no_su_and_rows_in_two_are_named`。

### おすすめ 4: 操作番号の一致の数

`assign_operators` の docstring を、本文（§6）と揃えた:「50 本の SHELXL の凡例のうち、46 本が全部一致し、使われている番号まで 44 本」（前は「49 本」）。振る舞いは変えていない。

### 持ち主に確かめる点

- （済）決定 A で生成した操作が 1 つだけの入力は、等距離の組があっても操作番号の警告を出さないようにした（上の決定 A）。
- 等距離の組は重原子の組（`order_warnings`）だけを見る。BOND $H の H の行は原子の並びの順に書くので、H の組に等距離の順の問題は無い。
- `BOND C1 C2` は shelxl が塊を 1 つ書き、takanawa は書かない（決定 B。前と同じ）。

### 試験

`tests/unit/` の全部: 2482 passed、0 failed（58.76 秒）。`tests/shelxl/test_bond_listing_shelxl.py`、`test_bond_listing_forms_shelxl.py`、`test_hfix.py`: 297 passed、0 failed、8 skipped（`test_hfix.py` の既存の `pytest.skip`、441・443 行）、585.77 秒。全体の試験（`pytest -q`）は、この直しの後には回していない。
