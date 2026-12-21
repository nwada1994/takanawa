# 特殊位置を含む restraint（step 22a）

2026-11-09、SHELXL 2025/1、鍵付き、逐次、`-t1`、2 GB。smtbx の `refinement/constraints/__init__.py` と cctbx の `sgtbx` に、site symmetry による座標・ADP constraint と独立変数への Jacobian があることを確認した。

`probe_special_restraints_observe.py` は直交セル 14 15 16 Å、LATT 1 と `SYMM -x,y,-z`、C1 を二回軸上、C2 を C1 に結合させた合成データの L.S. 0、MORE 3 を観察する。反射は対称性を含む入力から生成する。UNIT の警告がある。C1 は C2 とその像 C2_$1 に結合する。SHELXL は ISOR C1 に 6 行を数え、U23 と U12 のゼロも表に表示した。ISOR の σ は .1。SIMU C1 C2 C3 は C1–C2 と C2–C3 の各 6 行で、σ はそれぞれ .04、.08。DELU は C1–C2、C1–C3、C2–C3 の 3 行、RIGU は同じ組に各 3 行。原子名のない RIGU は 12 行、SIMU は 12 行。CHIV C1 は C2 と C2_$1 の 2 配位として警告し 0 行。SAME のこの入力は対応列がなく 0 行なので判定に使えない。FLAT C1 C2 C3 C4 は 1 行。

`probe_special_restraints_compare.py` は製品を変更せず、`out/special-restraints/candidate` に複写したコードの DELU・RIGU・SIMU・ISOR・FLAT の特殊位置拒否のみ外し、上記入力の L.S. 100 で比較した。7 条件とも双方収束し、行数は一致した。比較器の基準外は DELU の R1(all) 1 件（SHELXL .1009、takanawa .1008）、他は 0 件。ISOR の Restrained GooF は .827 / .8275123 で、3 桁の丸め境界をまたぐ。これらは途中の観測であり、表の完全な照合、別の対称性、調整外、微分や回帰をまだ確かめていないため、いずれの形も受け入れたとは判定しない。比較の入力と出力は `out/special-restraints/`（git 外）。


## 最終の受付範囲

下の「二回軸」は座標操作 `-x,y,-z`、「鏡面」は `x,-y,z`、「四回軸」は z 軸まわりの 4 操作を指す。回転操作の異なる方向を一般化したものではない。通常の制限（σ、残基、明示の対称参照など）も引き続き適用する。

| 命令 | 特殊位置を含むとき受け付ける形 | エラーのままの主な形 |
|---|---|---|
| ISOR | 等方性の原子（行が無い）はどの特殊位置・PART でも。異方性の原子は PART 0 の二回軸・対称心・鏡面・四回軸、または二回軸の正の PART（番号に依らない。`cif-inputs.md`） | 異方性の原子の、鏡面・対称心・四回軸の PART n、負の PART、その他の site symmetry |
| SIMU | 特殊位置が 1 個、二回軸か対称心、選択は PART 0 の異方性原子；二回軸の PART 1 の特殊原子と PART 0 の異方性原子の 2 原子；二回軸の異方性特殊原子と一般位置の等方性原子の PART 0 の 2 原子 | 複数の特殊原子、その他の site symmetry・PART・等方性の混在 |
| RIGU | 異方性の特殊原子が 1 個で二回軸か対称心、選択中の原子は H を含めてすべて PART 0、非水素原子は異方性（名前なし選択も含む） | その他の特殊位置、複数の特殊原子、PART、等方性原子の混在 |
| DELU | 異なる PART 0 の異方性原子 2 個の選択で、一方だけ二回軸か対称心 | 3 原子以上、複数の特殊原子、その他の特殊位置・PART・明示の対称参照 |
| FLAT | 異なる PART 0 の 4 原子で、先頭のみ二回軸上、または全原子が同一の鏡面上 | その他の特殊位置の配置、PART、明示の対称参照 |
| SAME | 3 原子ずつの 2 列が互いに異なる 6 原子で、一方の先頭 1 原子のみ二回軸上、PART 0 | それ以外の特殊位置の対応、重複原子、PART・明示の対称参照 |
| CHIV | 一般位置の PART 0 の中心、入力座標の 3 相手のうち 1 原子のみ二回軸上（恒等操作） | 特殊位置の中心、その他の特殊位置の相手、像を相手にする形、PART |

上記の表は、特殊位置に関して実装が認める条件であり、選択後に従来の結合表や既存の制限で行が作られない場合もある。三回軸、四回軸の ISOR 以外の命令、軸方向の異なる二回軸などは、この作業の検証外としてエラーのままにした。

## 追加の観測と ISOR の限定実装

対称心、鏡面、四回軸の合成入力で ISOR C1 は各 6 行、双方収束し比較器の基準外 0 件。二回軸、対称心、鏡面、四回軸の独立変数への有限差分も一致した。調整外 COD 1569852 の NI1（対称心）と 2022833 の BR1（二回軸）に ISOR .02 .02 を加えた場合、いずれも 6 行、双方収束、基準外 0 件。2023244 の C2 は監査付き比較器が U13 のパラメータ名を SHELXL の一覧で確認できず保留し、合格に数えない。

上の 4 種の操作に限って PART 0 の ISOR を受け付ける（2026-12-22 に、等方性の原子はどの特殊位置・PART でも、異方性の原子は二回軸の正の PART でも受け付けに広げた。`cif-inputs.md` §2.2）。SIMU とそのほかの site symmetry・PART は引き続き拒否し、原子名をエラーに記す。二回軸・鏡面・対称心について L.S. 0 の 6 成分の値・σ と L.S. 100 の統計・独立パラメータを比べる試験 6 件が通った。四回軸はプローブの収束比較と有限差分で確かめた。一般位置入力 5 件は、base 774c35b と .res・.fcf・.lst が変動するメモリ行を除いて一致。候補コードでの DELU・RIGU の調整外 COD 1569852、2243923 は各 1 組ずつ、双方収束、行数一致、基準外 0 件。ただしこれらだけでは受付には不十分で、製品では引き続き拒否する。

`probe_special_restraints_chiv.py` の二回軸上 C1 に、C2 とその像、および軸上 C3 が結合する入力は、SHELXL の CHIV が 1 行、表示は `CHIV C1 C2_$1 C2 C3`、体積は印字 .0001。重複する原子名の像の順序と独立変数への微分、収束比較は未確認であり、製品では中心を拒否したまま。合成入力には UNIT 警告がある。調整外 COD の FLAT は 2022795 が双方収束、1 行、比較基準外 0 件。1569883 は SHELXL の最終 shift/su .003 で不収束として合否から除く。SIMU の調整外 COD は距離上限 3 Å の 1569852・2243923 の各 6 行、双方収束、比較基準外 0 件。いずれも候補コードによる調査で、表の照合等は未完了。

## 限定して追加した形

- SIMU: 選択中の特殊位置が 1 個、操作が二回軸 `-x,y,-z` または対称心、すべての選択原子が PART 0 の異方性の形。二回軸の名前あり・名前なしそれぞれ L.S. 0 / 100 の 4 比較が通り、有限差分を二回軸と対称心で確認。上記の調整外 1569852 も 6 行で基準外 0。
- RIGU: 選択中の異方性の特殊位置が 1 個で同じ二回軸または対称心、選択原子は PART 0。二回軸の名前あり・名前なしの L.S. 0 / 100 の 4 比較が通り、軸上の ADP constraint に沿う有限差分が一致。調整外 1569852 の NI1–O1 は 2 行で基準外 0。
- FLAT: 4 原子、先頭のみ二回軸上、または 4 原子すべて同じ鏡面上の形。二回軸と鏡面の L.S. 0 / 100 の 4 比較が通る。鏡面上の 1 行は値と独立変数への微分が恒等的に 0。調整外 2022795 は鏡面の例。
- SAME: 3 原子ずつの対応で、先頭の一方のみ二回軸上の形。参照列・対象列双方で L.S. 0 / 100 の 4 比較と独立変数への有限差分が通る。
- CHIV: 一般位置の中心の 3 相手が入力座標にあり、その 1 原子のみ二回軸上の形。有限差分と L.S. 0 / 100 の 2 比較が通る。中心が特殊位置の形は拒否のまま。

これ以外の特殊位置の形は従来どおりエラー。各自動比較には UNIT 警告のある合成入力を使用。表・Summary の行の完全照合は別途必要。

DELU は選択が異方性・PART 0 の 2 原子だけ、特殊位置がそのうち 1 個で二回軸または対称心の形を受け付ける。種 54 の合成入力で各 1 行、双方収束、比較器の基準外 0。調整外 1569852 の NI1–O1 も 1 行、基準外 0。二回軸と対称心の L.S. 0 / 100 の 4 試験が通り、二回軸で独立 U の有限差分を確認した。3 原子以上の選択は、先の種 14 の R1(all) の最終桁の差を含め、拒否のまま。

二回軸上の C1 を PART 1 とし、C2 を PART 0 にした合成入力で、ISOR C1 と SIMU C1 C2 はいずれも 6 行、双方収束、比較器の基準外 0。L.S. 0 / 100 の自動試験 4 件が通る。ISOR はこの軸上 PART 1、SIMU は同じ PART 1 の特殊位置原子と PART 0 の異方性原子の 2 原子選択を受け付ける。ほかの PART の形はエラーのまま。

`probe_special_restraints_tables.py` は保存済み SHELXL 入力を製品に渡し、最初のサイクルの行と Summary を比較した。SIMU・FLAT・DELU・SAME・CHIV は行と Summary 一致。ISOR はゼロ近傍の U22・U12 の符号差、RIGU は 4 桁目の σ の差があるが、それぞれ既存 L-1 の警告で行や成分を示す。Summary は全 7 種で一致。これは代表 7 入力の観測であり、すべての受け付け形の表を確かめたという意味ではない。

## spec 文案（未反映）

- §6.2・§6.7: 特殊位置を含む restraint は、上記の各命令の確認済みの site symmetry・選択・PART の形を受け付け、残りは命令と原子を名指してエラーにする。行の微分には site symmetry の Jacobian を適用する。
- D-97: 特殊位置を含む DELU・RIGU・SIMU・ISOR・FLAT・SAME・CHIV は、SHELXL との比較で確認した形を段階 3 で受け付け、未確認の形は引き続きエラーにする。

混在 SIMU の追加観測: C1 を二回軸上の異方性原子、C2 を一般位置の等方性原子にした合成入力は 6 行、双方収束、比較器の基準外 0。L.S. 0 / 100 の自動試験 2 件が通り、この 2 原子・PART 0 の形を追加した。他の混在は拒否のまま。

最終コードで特定の未確認の組をさらに絞り、RIGU は特殊位置を含む選択中の非水素原子に等方性原子があれば拒否、SAME は 6 個の異なる原子であることを要求する。未検証の対称参照・PART のエラーにも命令と原子名を追記した。全体試験の最終結果は末尾に記す。


## 製品コードでの最終照合（2026-11-09）

L.S. 100 の合成入力の受け付け形は 17 入力（ISOR 5、SIMU 4、RIGU 2、DELU 2、FLAT 1、SAME 2、CHIV 1）。内訳は ISOR が `compare/isor`、`symmetries/inversion`・`mirror`・`fourfold`、`part/isor`、SIMU が `compare/simu`・`simu_all`、`part/simu`、`mixed/special`、RIGU が `compare/rigu`・`rigu_all`、DELU が `delu-comparison/axis`・`inversion`、FLAT が `compare/flat`、SAME が `same-compare/reference`・`target`、CHIV が `chiv-neighbour/special`。鏡面の FLAT の SHELXL 出力は保存されていないため、この 17 には鏡面の FLAT は入らない。鏡面上の FLAT は単体の試験（`test_flat_on_a_common_mirror_is_counted_and_zero`）でだけ確かめ、SHELXL との比べ合わせはない。

製品コード（commit 178b115）で、保存済みの SHELXL 出力を再利用し、takanawa だけを今の製品コードで回した（`scripts/dev/probe_special_restraints_product_synthetic.py`、結果は `out/special-restraints/product-synthetic/summary.json`、git 外）。17 入力すべて両側収束、比較器の §2 基準外 0、restraint 数は SHELXL と一致。Restrained GooF の SHELXL との差は最大でも .0005 未満で、§2 の基準内。ISOR 二回軸の .827 / .8275123 は印字境界をまたぐが §2 の揺れの範囲内。二回軸・対称心の SIMU と RIGU は、対称心の形を下記の調整外 COD でも確かめた。有限差分の結果と、候補コードで回した以前の L.S. 100 の観測は途中の観測であり、この節の合格数には含めない。

調整外は COD 1569852、2022833、2022795 の 3 構造・6 入力。保存済み SHELXL 出力と同じ入力を現行の製品コードで再実行した（`probe_special_restraints_product.py`）。ISOR 2、DELU・RIGU・SIMU 各 1、FLAT 1 の全 6 入力が両側収束し、restraint 数一致、Restrained GooF は基準内、比較器の基準外は計 0。COD 2243923 の候補コードによる DELU・RIGU・SIMU 3 入力は数値比較が 0 件の基準外だったが、その FE1 の対称操作を製品は受け付けず、命令と FE1 を名指しして拒否するため、合格数に含めない。1569883 FLAT は SHELXL 未収束、2023244 ISOR は独立パラメータ名を照合できないため合格に含めない。

第 1 サイクルの表・Summary を製品コードで再照合した（`probe_special_restraints_all_tables.py`、合成 17（上記の内訳と同じ）・調整外 6 の計 23 入力、commit 178b115 で再実行し、前回の結果と同一）。表は 14 入力で完全一致、9 入力で差があり、いずれも対象行・成分を警告する（同じ理由の 4 行目以降は既存の規則どおり残数を示す）。Summary は 22 入力で一致。四回軸 ISOR の 1 入力は初期 ADP が site symmetry と矛盾し、SHELXL の U11/U22/U33 は .0067/.0067/−.0133、製品は .0050/.0050/−.0100、Summary の rms deviation は .0067 / .0050。初期 ADP の射影に由来する表と Summary の差の可能性を原子と成分を挙げて警告する。ほかの差はゼロの符号や既存の RIGU σ の丸めで、従来の警告が対象行を示す。収束後の四回軸入力は基準内。結果は `out/special-restraints/all-tables/summary.json`（git 外）。表照合は第 1 サイクルであり、全サイクルの完全一致を主張しない。

main 774c35b との比較は、特殊位置 restraint のない代表 5 入力（無 restraint、ISOR、SIMU、DELU、FLAT）で、変動する時刻・メモリ等の行を除く .res・.fcf・.lst がバイト一致。四回軸の警告のため、当初の許可ファイル外の `src/takanawa/job.py` を変更した。未検証の FLAT PART などのエラーには命令と原子名を付けた。

【178b115 より前の結果】通常の全体試験（`PYTHONPATH=src ~/claude/takanawa/env/bin/python -m pytest -q`、not slow）は **3771 passed、0 failed、18 skipped、528 deselected、2 xfailed、5 warnings**、50 分 37 秒、終了コード 0。ログは `out/special-restraints/full-pytest-verified.log`（git 外）。

## レビュー指摘の直し（step 22a、commit 178b115）

四回軸の判定は、ISOR の受け付けと同じ回転行列の集合 `FOURFOLD_Z_ROTATIONS` で行うように変えた。このため、site symmetry が 4 操作の 2/m・222・mm2 の位置では、四回軸の ISOR の警告を出さない。四回軸 ISOR の警告は既存の試験 `test_fourfold_isor_warns_about_values_and_summary` で引き続き確かめた。

FLAT の二回軸上の有限差分は、作った restraint の行（`r.model.flat_restraints[0].atoms`）まで通して確かめる試験を足した（`test_twofold_special_flat_independent_derivatives`）。境界の入力は、いずれもエラーの文言に命令と原子名が入ることを単体の試験で確かめた: 二回軸上の C1 と C2 を含む SIMU（SIMU C1）、二回軸上の C1 を PART 2 にした ISOR（ISOR C1。のちに受け付けに変えた。今は鏡面の C1 を PART 2 にした ISOR）、二回軸上の C1 と C2_$1 を含む FLAT（Unverified FLAT）、特殊位置の原子を含み参照と対象で原子が重なる SAME（SAME at a special position ... C1）、三回軸上の C1 の ISOR（ISOR C1）、PART 1 の H1 を含む RIGU（RIGU C1 H1）。いずれも受け付けず、判定の変更は要らなかった。

RIGU の PART の条件は変えず、説明を実装に合わせた（上の表）。H を含む選択の全部の原子が PART 0 であることを求めるので、PART 1 の H を選んだ `RIGU C1 H1` は拒否する。
