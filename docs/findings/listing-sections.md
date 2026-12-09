# 出力の初めの調べ（L-0、2026-11-03）

## 結論と限界

SHELXL 2025/1 と現在の takanawa を同じ入力で並べた。観測した出力を下の **34 種の塊**に分けると、同じ 5、形が違う・一部だけ 10、無い 19 である。これは入力や見出しではなく、本表の行を単位に数えた数である。値の一致を保証する数ではない。未実行の命令やエラー経路もあり、この数は SHELXL の全可能な節の総数ではない。表の `?` は書式をまだ調べていない意味であり、実装の仕様にはしない。

重要な結果: (1) 以前の表の省略は実際に MORE 0〜3 の各例で起きた。SHELXL は書く。(2) DFIX、DANG の rms 行は 0 サイクルでも出た。(3) `Highest difference peak` の行は .res の REM に出たが、この差フーリエの .lst では出なかった。(4) 非中心・Friedel 対のある例では classical と Parsons が出たが、MERG 4 では両行が出なかった。(5) BOND の通常行の順は connectivity と一致する一方、H の扱いに差がある。要件 4、5、8 は下記の決定に従って SHELXL の条件に合わせる。

合計 **28 回**の SHELXL 呼び出し（うち 1 回は EQIV 重複で入力エラー、27 回は完走）。CCDC は 2333601 のみ、ACTA と AFIX を除き L.S. 0 としたので元の構造の精密化の検証ではない。残基・PART は合成例、対称結合は CCDC と合成の EQIV の両方で見た。名前の全組み合わせの欄切り、短い接触の警告、Parsons の選択の完全な規則、全 MORE・全命令・各表の全欄幅は未解決。説明文は冒頭の語だけ示す。CCDC の入力・出力の中身は転載しない。

### 再現

```sh
PYTHONPATH=src:scripts/dev ~/claude/takanawa/env/bin/python scripts/dev/probe_listing_survey.py
PYTHONPATH=src:scripts/dev ~/claude/takanawa/env/bin/python scripts/dev/probe_listing_survey.py symbond noncentro_bond ls0_more3 list4_only ccdc
PYTHONPATH=src:scripts/dev ~/claude/takanawa/env/bin/python scripts/dev/probe_listing_synthetic.py
```

最初のコマンドはすべての実データ例を含む。2 行目は追加した 5 例だけを再実行する場合の指定例である。単独の DFIX・DANG と PLAN の controls は `dfix_only dang_only plan0 plan_negative` を指定して再実行できる。SHELXL は順番に `takanawa.dev.shelxl.run` の鍵、`-t1`、2g を使う。結果は `out/listing-survey/<例>/<program>/`、`status.json` の refined と非空 .res で完走を確認。標準出力に結合した launcher の進捗は SHELXL 本体の出力に数えない。COD は 1573263 と 2244206。`list4` の ACTA は takanawa が設計どおり拒否するため比較は `list4_only` を使う。EQIV 重複の `eqiv` は成功例に数えない。実験は収束判定ではない。

## 節と行の一覧

以下、場所は 初=入力・反射処理、周=各サイクル、終=最終構造因子以後、末=終了。標=標準出力にも出る（部分的な場合は明記）、無= .lst のみ。`同` は観測した形が同じ、`差` は一部または見出し・配置が違う、`無` はその塊が無い。空行で節を区切るのが基本だが、表内部にも空行がある。書式は観測に基づく代表行で、長い値・欠測値・全 MORE の幅は未確定。`%s` の題名は固定幅に空白を埋める箇所がある。説明文の段落だけは製品に写さない。

| # | 見出し／代表書式、終わり | 条件・場所・標準出力 | 値と現状 |
|---|---|---|---|
| 1 | 開始の `+` 枠、版・開始時刻 | 初、標 | **差**。takanawa の名前と版を名乗り、枠の形を合わせる |
| 2 | `Command line parameters:`、`-a sets` 等 | 初、標 | **無**。パラメータ行は値、後続は説明段落 |
| 3 | `Running %2d threads on %2d processors` | 初、標 | **同**。実行環境 |
| 4 | TITL〜HKLF の入力行、`V = ... F(000) = ... Mu = ... Cell Wt = ... Rho = ...` | 初、無 | **無**。入力の写しとセル・元素・波長からの値。取り込みの範囲要検討 |
| 5 | `Covalent radii and connectivity table for`、元素 ` %-4s %7.3f`、` <name> - <names>` | 初、無、空行で終わる | **無**。`shelx/connectivity.py` にグラフ・半径はあるが表示の順は要調査 |
| 6 | `Operators for generating equivalent atoms:`、` $%d   %s` | 初、無、空行 | **無**。同じ操作に番号を共有し、表から参照 |
| 7 | `Summary of restraints for`、`Distance, sigma and atom pairs for DFIX and DANG` 等 | restraint と MORE に依存、初、無 | **無**。展開された種類・組・σ。詳細は MORE 3 で観測 |
| 8 | `h k l ... Why rejected (first 50 of each listed)`、反射・理由 | 除外があるとき初、無 | **無**。反射処理で理由別に保存が必要 |
| 9 | `Reflections read, of which ... rejected`、指数範囲、2θ、systematic absence、inconsistent equivalents | 初、標は `Systematic absence violations: %4d    Bad equivalents: %4d` | **差**。統計を反射処理で保持 |
| 10 | `Unique reflections`、`R(int) ... R(sigma) ... Friedel opposites ...`、`Maximum memory for data reduction` | 初、標は `Data:` 行 | **差**。値の一部はある。Friedel 行は書く。memory は測れる値を使い、測れなければ 0 |
| 11 | `Reflection statistics for all twin components combined`、found/possible、point/Laue、Friedel pairs | 初、無 | **無**。分解能範囲・対称性・網羅率の計算が必要 |
| 12 | `Default effective X-H and X-D distances for T`、AFIX と距離 | 初、無 | **無**。温度依存の距離表。続く `Note that these distances` は説明段落 |
| 13 | `Unit-cell contents from UNIT instruction and atom list resp.`、元素別の 2 値 | MORE 3 で初、無 | **差**。takanawa は不一致の警告を持つが表は無い |
| 14 | `Idealized hydrogen atom generation before cycle`、名前・xyz・AFIX・距離・shift・結合先 | HFIX/AFIX と MORE に依存、周・終、無 | **無**。H 生成情報と配置前後の座標が必要 |
| 15 | `Least-squares cycle %3d ... Maximum vector length ... Memory required` | 周、無 | **無**。サイクル番号はあるが SHELXL のメモリ量は無い |
| 16 | `wR2 = %7.4f before cycle %3d for %7d data and %6d / %6d parameters` | 周・終、標 | **同**。途中と最終の値は別に扱う |
| 17 | `Disagreeable restraints before cycle %4d`、`Observed Target Error Sigma Restraint`、数値は概ね各 `%10.4f`・名前 | restraint があれば周と終、無、Summary へ続く | **差**。対応 restraint で表はあるが不確かなサイクルは省く。行に予備の印欄はない |
| 18 | `Summary of restraints applied in cycle %4d`、種類・Number・rms sigma・rms deviation | restraint があれば、MORE 0 は最終のみ、無 | **差**。種類別値はあるが同じ理由で省く |
| 19 | `GooF = S = %9.3f;     Restrained GooF = %10.3f for %7d restraints` | 周・終、標 | **同**。現在の restraint 集計 |
| 20 | `Weight =` からの式 | 周・終、無 | **無**。命令の値を含む式の行として書く |
| 21 | `N      value        esd    shift/esd  parameter`、パラメータ行 | 周、MORE で行数が変わる、無 | **無**。独立パラメータ・共分散・shift が必要 |
| 22 | `Mean shift/esd =...`、`Max. shift =...` | 周、標。標準出力の前者だけ時刻付き | **同**。OSF の shift/su は未保有 |
| 23 | `Largest correlation matrix elements` または `No correlation matrix elements larger than` | 周、無 | **無**。共分散から相関と選別が必要 |
| 24 | `ATOM           x ... sof ... Ueq`、原子ごと値と su の 2 行 | 最終構造因子の前、無 | **無**。精密化座標・変位・共分散と riding H の su が必要 |
| 25 | `Final Structure Factor Calculation for`、`Total number of l.s. parameters = %5d ... Memory required ...` | 終、無 | **差**。題名だけあり、総数・メモリ行は無い |
| 26 | `wR2 = %6.4f, GooF = S = %5.3f...`、`R1 = %6.4f for %d Fo > 4sig(Fo)...` | 終、標 | **同**。最終値。入力差・DISP で数値は変わる |
| 27 | `Flack x = %8.3f(%d) by classical fit...`、次行 `... from %d selected quotients (Parsons' method)` | Friedel 対を持つ非中心の例、終、標は Parsons 行も `Flack x =` で始まる | **無**。元の対と計算強度・su が必要。su の桁数は可変 |
| 28 | `R.m.s. bond length deviation (from DFIX values) %7.4f (A)`、`R.m.s. bond angle deviation (estimated from DANG) %5.2f (deg.)` | DFIX と DANG の例、終、標 | **無**。実効行と幾何が必要。単独の DFIX と単独の DANG の例でもそれぞれ対応する行だけを観測 |
| 29 | `Occupancy sum of asymmetric unit`、H 以外と H/D | 終、無 | **無**。占有率から集計 |
| 30 | `Principal mean square atomic displacements U`、`%9.4f` ×3 と原子、NPD／分割候補 | 終、数の要約と警告は標 | **差**。主値と NPD 数はあるが見出し・split 座標・EXTI/SWAT 助言がない |
| 31 | `Analysis of variance for reflections employed in refinement`、Fc 比・分解能の 10 区分、Number/GooF/K/R1 | 終、無 | **無**。反射ごとの観測・計算・重みと区分集計 |
| 32 | `Recommended weighting scheme:  WGHT`、`[Weight parameters refined to ... but appear excessive]` | 終、無 | **無**。.res には提案 WGHT がある。過大警告の判定は未解明 |
| 33 | `Most Disagreeable Reflections (* if suppressed or used for Rfree).`、列ヘッダ、行 `%6d%4d%4d%14.2f%14.2f%11.2f%12.3f%11.2f` | 終、無 | **差**。行はあるが見出しが短い。`Error/esd is calculated` の段落は写さない |
| 34 | 終盤の派生表・Fourier・時間・終了枠（下表に内訳） | 条件ごと、末、標は一部 | **差**。多数の派生表は無い。終了行と peak はあるが枠・他の表は無い |

34 の内訳は、上の合計では重複して数えない。次は実装単位として分けた追加の目録で、先の 34 分類に含む。

| 見出し・代表形式 | 条件・場所・標準出力・takanawa の現状／必要な値 |
|---|---|
| `Bond lengths and angles`、` <atom> -           Distance        Angles` | BOND、終、無、**無**。近傍・距離・角度、共分散、セル su |
| `Selected torsion angles` | CONF、終、無、**無**。連結と torsion・su。終わりは空行 |
| `Hydrogen bonds with`、`D-H ... d(D-H) ...` | HTAB、終、無、**無**。対称像・距離・角度・su |
| `Dihedral angle TORS`、`Least-squares planes` | RTAB/MPLA、終、無、**無**。平面・torsion と共分散 |
| `R1 = %7.4f for %6d unique reflections after merging for Fourier` | 終、標、**同**。反射と Fourier 用の補正 |
| `FMAP and GRID set by program`、`Electron density synthesis with coefficients Fo-Fc` | FMAP 2、終、無、**無**。格子・Fourier の方式と係数 |
| `Highest peak %7.2f  at%8.4f%8.4f%8.4f ...` と `Deepest hole` | 差 Fourier、終、標、**同**。既存 Fourier と最近接原子 |
| `Fourier peaks appended to .res file`、Q 原子・最近接距離 | PLAN 正、終、無、**無**。候補・近傍。PLAN 0 でもこの例は 20 個の Q を出した |
| `Molecule %2d`、scale と文字で描いた分子図 | PLAN -5、終、無、**無**。分子・Q の配置と描画。takanawa は未対応の警告 |
| `Shortest distances between peaks (including symmetry equivalents)` | PLAN 正、終、無、**無**。Q 対の対称像・距離 |
| `Time profile in seconds`、`%10.2f: <処理名>` | 末、無、**無**。各処理の実測時間。測れなければ 0 |
| `Please cite:` から | 末、標、**無**。引用の案内は写さない |
| `+ ... finished at ... Total elapsed time ... +` | 末、標、**差**。終了行はあるが枠が無い |

標準出力にはこれらのほか `Read instructions and data`、`Systematic absence violations: ... Bad equivalents: ...` があり現在無い。`Data:` 等は標準出力と .lst で同じ行とは限らない。`Friedel opposites merged` は SHELXL と同じ条件で書く。`Please cite:`、冒頭コマンド引数の説明、`Note that these distances`、`Error/esd is calculated` は写さない説明の段落として最初の語だけ記した。

## 持ち主の .lst の要件

| 項目 | SHELXL の観測と条件 | takanawa の今／必要なもの |
|---|---|---|
| 1 ファイル | 完走例で同じディレクトリの .lst と非空 .res。出力には入力の写しが入る | 両ファイルを書いた。文字コードは latin-1 書きで一般の非 ASCII が UTF-8 になる保証はない。入力写しを作る際、job 外のファイルを混ぜない設計と検査が必要 |
| 2 最後が最終 | wR2/GooF は最終構造因子の仮想サイクルと最終統計が最後。表も最終表がある | 基本の統計は最終計算を出すが、表が最終サイクルで省かれうる。行ごとに位置と意味を検査 |
| 3 統計 | R1、wR2、GooF、総パラメータ行あり。DFIX+DANG は MORE 0〜3 と L.S. 0 で両 rms 行あり。単独の DFIX・DANG は各対応行だけ | R1/wR2/GooF あり。総数・rms 行なし。DANG の角度推定式、単独・退化・他種混在は要検証 |
| 4 Fourier | FMAP 2/PLAN 10 では Highest peak、Deepest hole は .lst と標準出力。`Highest difference peak` は .res の REM、.lst 本文では見なかった | peak/hole は書く。3 行目は .lst に足さない。PLAN 0 や FMAP なしも要確認 |
| 5 絶対構造 | 2244206 は .lst に classical の次に数値で始まる Parsons 行。標準出力では Parsons 行も `Flack x =` が付く。MERG 4 では merged 行だけで両 Flack 行は無い | 両計算と出力は無い。入力写しも無い。SHELXL が書かないときは両行を書かず、merged 行は同じ条件で書く。TWIN/BASF は現在拒否 |
| 6 警告 | 合成 NPD は `** NON POSITIVE DEFINITE **`、分割候補は `may be split into` の座標、数の警告。合成例で EXTI/SWAT 助言と `appear excessive` も出た | NPD 印と個数はある。分割候補座標、EXTI/SWAT 助言、過大重み警告は無い。閾値と出力先を調べる。短い接触は作ったが目的の警告は出ず条件未解決 |
| 7 BOND | BOND で各原子の塊、L.S. 0 は括弧無し。`BOND $H` は H を表に入れる。距離 4 桁、角度 2 桁、su は括弧付きで値と空白区切り | 命令を無視して警告。セル su と全共分散、制約 Jacobian を含む距離・角度 su、名前・順が必要 |
| 8 半径・結合表 | BOND 無しでも先に出る。近傍順は BOND と共通の原子に関して比較した 204 塊で一致。無結合も `no bonds found` | グラフと半径はあるが表は無い。`BOND $H` の距離表は H を含むのに観測した connectivity 表は H を除く。共通の相手の順を一致させ、H の有無は SHELXL に従う |
| 9 対称凡例 | 対称像・EQIV のある例で connectivity の直後、BOND より前に凡例。CCDC の複数対称像で番号を観測 | 凡例は無い。グラフ・restraint・BOND で同一の operation→番号表を共有し、全参照を検証 |

BOND は例では `C2` の相手が C3、C1、Cl1 の距離の昇順で、角度は後から出た相手と、それ以前の相手との角を順に並べる。すべての組・同点での順は未確定。近傍の名前は 9 文字で切る例を確認した。合成の `H3A_9999^a` は近傍行で `H3A_9999^`、角度の凡例には完全名で出る。精密化後の `bond_h`（L.S. 2）の C3 の塊では C2・C4 の距離には su がある一方、riding H の H3 の距離・角度には su がない。精密化後も su を書かない幾何量の条件はさらに確認する。距離は小数 4 桁、角度は小数 2 桁で各約 14 桁を使うが、長い su と他の欄での切断は未測定。合成例で `_1`、`^a`、`^b`、EQIV 表示で `_$1`、CCDC で複数の番号を見た。三つを同時に持つ長い名前の切れ方は未測定。`BOND $H` で共通する相手を比較し、H を除く connectivity と照合したので、上の一致は H の存在を無視した一致である。

警告の実験では、人工的に異方性主値を大きくした例で split 1、異常 U を作る例で NPD 2 を出し、いずれも EXTI/SWAT 助言が出た。両者が助言の原因とはまだ言えない。近接原子を作った例では `appear excessive` が出たが、短接触の警告は出なかった。`[Weight parameters refined to ... but appear excessive]` は .lst のみで `**` に囲まれない。既存 [npd.md](npd.md) に判定・書式の追加観測がある。

## Flack と Parsons の設計案

[Parsons, Flack & Wagner (2013), §4.2](https://journals.iucr.org/b/issues/2013/03/00/gp5062/index.html) は Friedel 対の観測強度から `Qobs=(I+−I−)/(I++I−)`、モデルから単一構造の `Qsingle` を作り、原点を通る重み付き回帰の傾き `b=1−2x` とする、精密化後の推定を説明する。したがって候補実装は対を非中心点群で併合して対を組み、観測強度とその不確かさを保持し、モデルの異常分散を含む両強度で Qsingle を作って回帰し、共分散から x の su を出す。classical は反転双晶の両モデル強度を混合し、全強度に対するフィットを別に持つ。モデルの重み・切断・誤差尺度・変数間共分散を SHELXL と比べる必要があり、この一般式だけで同じ数値になるとは言えない。

2244206 の selected 数は対の総数より小さい。論文は外れ値の扱いも述べるが、その議論を SHELXL の selected の具体的な閾値と同一視しない。選択・σ 伝播・外れ値・Friedel 欠損・異常分散なし・双晶・su について独立の小入力と未調整 COD を用意し、数・値・su を段階的に照合する。SHELXL が絶対構造行を書かない条件では書かず、merged 行を同じ条件で書く。

## 表の不確かな行の印

MORE 3 の `Disagreeable restraints` は Observed、Target、Error、Sigma、Restraint の固定欄で、各行の末尾には原子名があり、専用の印欄は観測しなかった。空白を削って印を足すことも GUI の読み方を壊しうる。既存 [restraints-survey.md](restraints-survey.md) §4 の ShelXle 読み取りは最終表の `Disagreeable restraints` から `Summary of restraints applied` までを読む。

決定: 表の行は SHELXL と同じ形のまま、不確かなサイクル・理由・行を示す `**` の警告を Summary の後に 1 回だけ出し、標準出力にも出す。ShelXle の実パーサで確認する。MORE 0 の途中は Summary が元々無いため、ShelXle の読み方を崩さない表の外の位置を実装時に確かめる。未確認の MORE の値に対する表のしきい値は SHELXL で確かめてから実装する。

## 設計と段階

- `listing.py` は純粋な書式関数、`job.py` は同一イベントの標準出力／.lst の送り先と順序を担当する。サイクル用と最終用の immutable な表示データを分け、最終表が最後になることを保つ。入力写しは取り込み境界と encoding を明示する。
- `shelx/connectivity.py` の結合参照と `shelx/bonds.py` の既存機能を再利用し、対称操作の番号と表示名・距離順の view を共有する。幾何値と su はセル・完全共分散・制約 Jacobian から別の幾何層で作る。計算に必要な中間情報を `job.py` の表示コードから変更しない。
- 段階 3 は `refine.py`、`shelx/build.py` の constraint・共分散の保持と、`write_res.py` の書き戻しで衝突する。段階 3 の案（`stage3/constraints-survey` の `docs/findings/constraints-survey.md`、412b88d）では 20-1 が一次変換と共分散、21 が EADP・EXYZ、24 が自由変数・部分固定の座標を担当する。L-2 は最終値・独立パラメータ数と .res 書き戻しを整合させ、L-3 はそれらの段階から最終座標、constraint を通した完全共分散・Jacobian と表示名を受け取り幾何・表示を担当する。EXYZ や自由変数の座標を含む BOND で .lst の座標・共分散・名前と .res の書き戻し・再読を照合する。出力側は受け渡しの接口とフィクスチャを先に切り、数値計算と .res の constraint 対応は段階 3 と調整する。Flack は未併合の Friedel 対と異常分散の通路が反射・精密化双方に及ぶため独立の設計レビューが必要。ACTA を通す変更はしない。

| 順 | 内容 | 依存・大きさ | 照合入力 |
|---|---|---|---|
| L-1 | §9.3 表と Summary を省かず、不確かな行は表外にサイクル・理由・行を示す警告を 1 回、標準出力にも出す。未確認 MORE のしきい値と MORE 0 途中の警告位置を確認 | 現在の DisplayRow・GUI 読み取り、中 | MORE 0〜3、丸め境界、同点、RIGU、L.S. 0 と複数サイクル |
| L-2 | ファイル・最終値・入力写し・総パラメータ・標準出力を含む rms・peak、持たない値の行（実測または 0、警告なし） | L-1、段階 3 の最終値と .res の接口、中 | COD 中心・非中心、DFIX/DANG 単独と混合、FMAP 2/PLAN 0・10、値と欄幅 |
| L-3 | connectivity・対称凡例・BOND の名前と距離角度、精密化後も riding H など su を書かない幾何量の条件 | L-2、段階 3 の 20-1・21・24 の座標・共分散・表示名と .res の接口、大 | BOND、BOND $H、L.S. 0/2、RESI/PART/EQIV、EXYZ・自由変数座標、特殊位置、未調整構造 |
| L-4 | NPD・split・EXTI/SWAT・短接触・過大重みの警告 | L-2、判定の調査、中 | 合成 NPD/split/近接、過大 WGHT、実構造、出力先 |
| L-5 | classical Flack と Parsons、出力しない条件と Friedel merged 行 | Friedel 対・異常分散・選択規則の調査、段階 3 との接口、大 | 非中心 COD、別の未調整 COD、MERG 4、対欠損、弱い異常分散 |
| L-6 | 残る初期・各サイクル・最終・時間・出力命令の表、起動枠と値の行 | L-2〜5、持たない値の方針は L-2、大（複数に分割） | MORE 0〜3、CONF/HTAB/MPLA/RTAB、LIST 4/6、FMAP/PLAN、中心・非中心 |

L-6 の今の状態（L-1〜L-5 の後に数え直したもの）と分け方の案（2026-11-16、step L-6-0）: [listing-sections-2.md](listing-sections-2.md)。

## 決まったこと

2026-11-03 の決定。仕様・決定記録の更新はオーケストレーターが行う。

| 対象 | 決定 |
|---|---|
| 持たない値の行 | takanawa で測れる値は実測し、測れない値は欄の幅どおりに 0 を書く。警告は出さない（持ち主） |
| 不確かな restraint 行 | 表は同じ形のまま、Summary の後にサイクル・理由・行を示す `**` の警告を 1 回だけ出し、標準出力にも出す。MORE 0 の途中の位置は実装時に ShelXle の読み方を確かめる（持ち主） |
| 要件 4 | `Highest peak`・`Deepest hole` の 2 行を出し、代わりの形である `Highest difference peak` は .lst に足さない（オーケストレーター） |
| 要件 5 | SHELXL が Flack・Parsons の行を書かないときは書かず、`Friedel opposites merged` を同じ条件で書く（オーケストレーター） |
| 要件 8 | 近傍の共通の相手の順を一致させ、H の有無は SHELXL に従う。`BOND $H` の距離表には入り、connectivity 表には入らない（オーケストレーター） |
| 説明の段落 | `Weight =` の式など命令の値が入った行は書く。`Please cite` など引用の案内と起動引数の説明は写さず、`Friedel opposites merged` は書く（オーケストレーター） |
| 未確認 MORE | 表のしきい値は SHELXL で確かめてから実装する（オーケストレーター） |
| 起動の行 | takanawa の名前と版を名乗り、枠の形を SHELXL に合わせる（オーケストレーター） |

## 未解決の調査

選択 quotient の閾値、classical の su、BOND の名前と接尾辞の全組み合わせの切断・角度の折返し・同距離時順・全 su、DFIX/DANG の無効・退化行や混在時の rms 条件、短接触と EXTI/SWAT と過大重みの閾値、PLAN 負値の描画規則、TWIN/BASF、CGLS、未確認 MORE、全警告と各表の全欄の正確な幅。全節を保証するには命令を増やした追加観測が必要。未確認の条件と書式は実装時に確かめる。
