# 結合表の調査と実装（step 13-2）

（2026-12-28: riding の H と CONN、BIND、FREE の併用は通るようにした。`cif-inputs.md` §2.7。以下の「受け付けない」「HFIX は旧経路」は当時の記録。）

2026-10-27、`stage2/bond-table`、main `89be88e` から。
前半は初回と続行時の観測の履歴。現状と検証結果は末尾の「再開後の最終確認」を優先する。
spec・plan・decisions は編集しない。

**結論**: 検証した対応範囲では合格。通常の全体試験は2757 passed、18 skipped、
1 xfailed。制御命令のない25構造の10サイクル精密化はmainと100成果物が完全一致
（`.res` の作成時刻だけ除外）。HFIXは旧経路のまま。合成入力の意図した未対応1件と
未検証構文は明示エラーを保つ。すべての構文の受理まで完了したという意味ではない。

## 出どころと再現

AGENTS.md、spec v1.34、plan、decisions D55〜D58、
`restraints-survey.md`、`restraint-names.md`、`hfix.md` §3 と
`hfix-merge.md`、既存コードと前段スクリプトを読んだ。
公開資料は [SHELXL 命令マニュアル](https://shelx.uni-goettingen.de/shelxl_html.php)
の CONN・BIND・FREE・PART・BOND（2026-10-27 閲覧）。
マニュアルは既定半径の文献を挙げていない。限定した文献検索でも
SHELXL の表の出典は特定できなかった。出所を推測して採用しない。
試作は従来と同じ cctbx の半径を使用する。インストール済み
`cctbx/eltbx/covalent_radii.h` の文献は Cordero et al.,
Dalton Trans. (2008), 2832–2838, DOI 10.1039/b801115j。
`smtbx/utils.py` の connectivity_table と `cctbx/crystal/pair_tables.h` の
add_covalent_pairs も読んだ。これらの読んだ箇所に SHELXL のコードに由来する
記述はない。バイナリの解析・コードの流用・内部数表を集める実験は行わない。
新しい依存はない。

作業ディレクトリはこの worktree の `out/bond-table/`（git 外）。
スクリプト `scripts/dev/probe_bond_table.py` は shelxl を逐次で
1 本だけ、`takanawa.dev.shelxl.run` の鍵、`-t1`、`mem='2g'` で回す。
完了記録は終了コード0、stdout/lst 両方の終了印、入力2本と出力3本の
SHA-256 に結び付ける。`--reuse` はすべて検査する。入力を書き換える前に
完了記録を消す。試験・実験は終わるまで待つ形で実行する。

```sh
PYTHONPATH=src ~/claude/takanawa/env/bin/python scripts/dev/probe_bond_table.py --reuse
PYTHONPATH=src ~/claude/takanawa/env/bin/python scripts/dev/probe_bond_table.py --deposited --output out/bond-table/deposited --reuse
```

## 仮説の区切りと初回観測

各項目は3系統まで。下記以外へ仮説を増やさない。

| 項目 | 仮説 | 観測と状態 |
|---|---|---|
| 既定結合 | H1 重原子半径和+.5、H2 Hも入る、H3 CONN上限で方向別に刈る | Hを加えても表・DELU不変。CONN 1 C3 は C3→C4 だけ残り、C4/C5/C2→C3 は残る |
| CONNの位置 | H1 原子前だけ、H2 HKLF前全体で最後優先、H3 HKLF後も適用 | 原子後のCONN 0も有効、後のCONN 12で戻る。HKLF後は無効。H2と整合。マニュアルの前置要求とは違う |
| CONNの形 | H1 名前なしで全体、H2 名前必須、H3 元素/残基/範囲 | CONN/CONN 0/CONN 1/CONN 12 は数または名前の個数エラー。$Cと現在残基/明示残基/番号/classを確認。範囲は未確認 |
| BIND/FREEの順 | H1 BIND優先、H2 FREE優先、H3 行順 | BIND→FREEで消え、FREE→BINDで増える。CONN 0はどちらの順でもBINDを消す |
| PARTの連結 | H1 明示BINDがPARTを越える、H2 BIND m n、H3 負のm nも同様 | 正のBIND 1 2は結合を許す。BIND C2 C3、タグ付きBINDは違うPART間に結合を作らない。BIND -1 -2とBIND 1 2はいずれも負PART間の結合を増やさない。一般化は保留 |
| 対称操作 | H1 自動表は逆向きも生成、H2 明示EQIV編集は通常原子側だけ、H3 負PARTは非0 PARTの対称像を除外 | 自動並進結合は逆向きもあり。FREE C1 C2_$1はC1側だけ消す。BINDのEQIVが前/後どちらでも通常原子側だけ増える。負PARTの自己反転像は除外 |
| 未一致名 | H1 一律停止、H2 一律無視、H3 命令別 | BIND/FREEは空resで停止。CONNは警告2行を出し精密化継続 |
| HFIX/ridingの結合 | H1 編集を使わない、H2 編集を使うが遠い結合を除外、H3 PART選択も含む | FREE/CONN 0でAFIX 137が停止。7.1455 ÅのBINDを足してもAFIXは成功。短いBINDとI-4の対照は未確認 |
| 派生対 | H1 1,2だけ、H2 1,2と追加1,3、H3 1,4も入る | 下表はH2と整合。1,4の独立検証は未確認 |

初回の合成入力は前段 `survey.micro()`（P−1、C6個、同一HKL）のL.S.0。
MORE 3のDELU/SIMU全行を独立に数えた。`.lst` の結合表を別に読み、
名前・残基・表示PART・生成対称操作を原子番号とxyzへ戻した。
比較の正解を製品のResolverで作っていない。

| 入力（すべて調整用） | 1,2 | 追加1,3 | 追加1,4（試作） | 末端（孤立含む） | DELU | SIMU |
|---|---:|---:|---:|---|---:|---:|
| 基準 | 5 | 3 | 2 | C1,C6 | 8 | 24 |
| FREE C1 C2 | 4 | 2 | 0 | C1,C2,C6 | 6 | 24 |
| BIND C1 C6 | 6 | 4 | 3 | C6 | 10 | 24 |
| CONN 0 C3 | 2 | 0 | 0 | 全6原子 | 2 | 24 |
| CONN 1 C3 | 5（片向きあり） | 2 | 2 | C1,C3,C6 | 7 | 24 |

`graph.log` の上記と対称操作4例は、表の向き付きの組・操作が試作と全件一致。
1,4列は試作の値であり、SHELXLと独立に一致を確認したとは主張しない。
SIMUの末端σは表の出次数0/1と整合する（FREE後のC2−C3、CONN 1後のC3の組）。

## 試作の入口と現在の制限

新しい `shelx/connectivity.py` の `build(ins, structure)` → `Connectivity`。
`neighbours(i)` は操作付き `AtomRef`、`pairs(1/2/3)` は短い経路を除いた
1,2/1,3/1,4の端の対。`selected` は中間原子も絞り、`identity_only` は
端の相対操作を恒等に絞る。`terminal(i)` は向き付きの出次数0/1。
CONNの半径・bmax、BIND/FREEの行順、PARTと正のPART間のBINDを表現する。
明示EQIVの編集は通常原子側の行だけを変更し、逆側を勝手に再生成しない。

未一致CONN、未検証構文、特殊位置で同じ像を表す操作の正規化は未完。
HFIXも仮のiotbx restraintも切り替えていない。policyのCONN/BIND/FREE拒否を維持。
この時点では通常入力の計算経路に変更はない。

## 続行の観測と修正（初回の記述を置き換える）

上の初回表の「末端（孤立含む）」と、CONN 0がBINDを消すという推測、
正のBINDが負PARTには効かないという推測は誤りだった。
全81入力の表・SIMU全行を読む段階で訂正した。仮説の系統は各項目3つ以内。

- **末端**: H1「0/1本」、H2「ちょうど1本」、H3「SIMUの選択内の次数」。
  `conn_element` で全部をCONN 0にすると全組のσは .004になりH1を反証。
  `selected_chain`、全構造のSIMU、FREE後のC2からH2と整合し、構造全体の表を使う。
  末端は基準C1、FREE後C2、BIND後C6、CONN 0 C3後C1/C2/C4/C5、CONN 1 C3後C1/C3。
- **1,3/1,4のPART**: H1「位相的な全経路」、H2「両端の適合も必要」、H3「中間も全部同じPART」。
  `part_bridge` の異なるPARTをPART 0で結ぶ1,3はDELUに入らず、H1を反証。
  `path14_parts` は異なるPARTを含む3辺の経路でもBUMPから1,4接触を除外し、H3を反証。
  端の適合は必要だが中間のPARTを1つに絞らない。
- **ADPの対称経路**: H1「合成した端の操作が恒等なら可」、H2「各辺が恒等」、
  H3「中間の選択によらない」。`sym_bridge` は+1と−1の並進が打ち消す1,3でもDELUに入らない。
  `selected_endpoints` は中間を選ばないと0本、`selected_chain` は3本。H2と整合。
  一般の対称像付き1,3表と、DELU/RIGUの生成に使う表を分ける。
- **重なるSIMU**: H1「加算」、H2「後勝ち」、H3「小さいσを1回」。
  `simu_overlap_{weak_last,strong_last,equal}` はすべて6行で、両順とも小さいσを採りH3。
  調整外2333601/2506278の元命令もこの重複除去で全組とSIMUのσが一致した。
  この重複除去は比較用の独立計算に入れた。製品のiotbxの数値は直していない。
- **BINDとCONN 0**: `conn_bind`/`bind_conn` は順によらず、C1→C3が印字され、C3の行は無い。
  その辺はDELUに入らず、SIMUの末端計算でもC1の2本目として数えない。
  初回はDELUの数だけから、印字表も2本だと誤って推測していた。
- **BINDのPART番号**: H1「符号付き番号」、H2「正の番号が絶対値を指す」、H3「符号混在は禁止」。
  正の`BIND 1 2`はPART -1/-2、+1/-2の印字表も結ぶ（H2）。`BIND -1 -2`は結ばない。
  ただし負のPARTを含む異なる非0 PART間の辺はDELU/RIGUが使わず、SIMUの末端は印字表を使う。
  正のPART同士のBINDはDELUにも効く。3つのPART組の対照で確認。
- **CONNの半径の状態**: 0単独は既定半径を保ち、小さい半径を指定した後の0/省略も
  その小さい半径を保つ。`conn_radius_{zero,small,omitted_after_small,zero_after_small}`。
- **範囲**: `CONN 0 C2 > C4`は対象3原子の結合を消す。`residue_range` (`CONN 0 C2_1 > C5_0`) は、SHELXL が
  `Unknown atom` を出して始まりの原子だけに当てる。takanawa も同じに読み、結合表と ADP の対が一致する
  (2026-12-27 までは明示エラー。CONN の名前の読み方は `restraint-names.md`)。
- **I-4**: PART 0の親とH、共通の隣1個、PART 1/2の隣各1個のAFIX 43。
  `i4_positive` はPART 1、番号を入れ替えた `i4_reordered` は新しいPART 1、
  −1/+2にした `i4_signed` は+2を使った。「符号付き最小」や「ファイル順先頭」ではない。
  今回は最小の正のPARTの選択と整合する範囲までで区切った。負のPARTだけの場合へ一般化しない。

## 現在の入口と製品への接続

`Connectivity.neighbours(i)` は印字表に対応する向き付きの辺、`pairs(1/2/3)` は端の組。
セルの並進を消さず、対称操作を合成する。特殊位置の安定化群で同じサイトへ戻る経路は
同じノードと見なし、ゼロ長の自己1,3を作らない。
`pairs(..., identity_only=True)` は全辺が恒等操作の経路、`for_adp=True` はCONN 0の
原子と、上記の負PARTの異符号辺をDELU/RIGU用に除く。
`terminal(i)` はSIMUの末端（CONN 0への印字だけのBINDを数えず、1本のもの）。
`selected` は中間原子も絞る。

`ShelxModel.bond_table()` を新しい入口にした。原子を動かした後は作り直す。
**HFIXのHeavyAtoms、model.connectivity_table、bonds.pruneは替えていない**。
COD18構造・151親の隣（原子番号と操作）は現行のHeavyAtomsと完全一致したが、
I-4と、BINDで強制した2.4/7.1455 Åの辺をAFIX 137が無視する挙動を既存幾何へ
安全に入れるには別の検証が要るため。HFIX/riding/配置用AFIXとCONN/BIND/FREEの併用は
明示的なunsupportedにする。

policyの命令一律拒否を外し、buildで実際の経路を点検する。
DFIX/DANG等の明示距離だけの入力、結合表の変更に依存する数値経路を使わない入力では
CONN/BIND/FREEを受け付け、入力の行をそのままresへ書く。
DELU/RIGU/SIMUを併用するときは各命令のproxyの組の多重集合と新表を照合する。
SIMUはdmaxと末端σも点検し、重なるSIMUはiotbxが二重に重みを入れるため拒否。
不一致は既存の `iotbx restraint resolution mismatch` としてunsupportedへ入る。
制御命令のない入力は従来のproxy生成順・数値経路を保つ。

まだ受け付けない形: HFIX/riding/配置AFIXとの併用、実際にiotbxの対/末端σが異なる
ADPとの併用、重なるSIMUとの併用、CONNの負/非整数bmax・負r・対称像・数字なし/名前なし、
BIND/FREEの両方がEQIVの形、CONNの残基横断 `_0` の形（CONN は 0.6.0 で SHELXL と同じく通るようになった。`restraint-names.md`）。
後3種の不正な形以外に、SHELXLが受理するのに意図して拒否する形も含む。
従来の異なる正PARTのDELU/RIGUの見張りも維持したので、BINDで許したその組合せも
仮のiotbxの間は製品で拒否する。

合成81入力の検証は、正常・期待した入力拒否80件が一致、残基横断 `_0` 1件が
上の意図した未対応。`verify-synthetic-final.log` と各summary.json。
調整外6構造は印字表の辺・操作・末端が全件一致。
元のADPの組とSIMUのσは2333601 RIGU60/SIMU240、2506278 RIGU126/SIMU294で一致。
全原子DELU/SIMUを加えた対照も、下記の単体試験と一緒に最終確認する。

全体試験とmainとの精密化parityは、この記録の後に実行して結果を追記する。

## 再開後の最終確認（2026-10-27 09:30から）

### 引き継ぎの監査

`git log -p main..HEAD`、本書、スクリプト、製品・試験の差分、`out/bond-table/`
の各入力・完了記録・出力・summaryを読んだ。前任の `db1e365` と `7fefc2e` に
実装・単体68件・SHELXL比較93件・mainとのparity準備用スクリプトが入っていた。
SHELXLの合成81入力、調整外6構造の元命令と全原子ADPの各6入力、
COD18構造・151親の隣の比較は実行済み。全体試験とmainとの精密化parityは未実行。
この再開ではSHELXLの既存実験をやり直していない。

### 比較の補強

`listing_paths` は、保存済みの印字結合表から独立に1〜3辺の経路をたどる。
製品の `Connectivity.pairs`、`pair_key`、`_node` を正解の生成に使わず、
特殊位置の同じサイトへの戻りを座標で除き、セル並進を保持し、端のPARTを点検する。
93入力の検証のうち正常82入力で、1,2・追加1,3・追加1,4の全組と操作を製品と照合した。
残りは期待したSHELXLの拒否10入力と、下記の意図した未対応1入力。
1,4がSHELXLの実際の除外に使われることは、既存の `path14`・`path14_broken`・
`path14_parts` のBUMP有無でも別に検証している。
この1,3・1,4の組は、SHELXLが直接出した表ではなく、印字された隣の表を比べのスクリプトが
経路として歩いた結果である。SHELXLの生成規則（どの経路を1,3・1,4として数えるか）を
独立に確かめたのではなく、印字表と経路の定義を比べ合わせたものとして読む。

`--reuse-only` を加えた。入力2本・出力3本のSHA-256、要求入力、終了コード0が
合わなければ、出力を変えず例外にし、SHELXLを起動しない。
今回の比較試験には `TAKANAWA_BOND_TABLE_CACHE=out/bond-table` を指定した。
指定しないCI等では従来どおり一時ディレクトリで新しく比較する。
保存出力が改変・欠落した場合と、独立の派生表に差がある場合に落ちる単体6件を追加。
**対象試験161 passed（8.02秒）**（既存unit68＋SHELXL比較93、slow4件も含む）。
追加の比較補助の単体は **6 passed（0.55秒）**。

### 訂正済みの比較表

1,2は無向の組（片向きの印字辺も1本）、1,3と1,4は短い経路で結ばれる組を除く。
末端はHを除き有効な出次数が**ちょうど1**の原子数。孤立原子は含めない。
表のDELU・SIMUは印字されるスカラー行数で、SIMUは組数の6倍。

| 入力 | 調整用 | 1,2 | 追加1,3 | 追加1,4 | 末端 | DELU | SIMU | 組・操作・SIMU σ |
|---|---|---:|---:|---:|---:|---:|---:|---|
| 基準 | はい | 5 | 3 | 2 | 1 | 8 | 24 | 一致 |
| FREE C1 C2 | はい | 4 | 2 | 0 | 1 | 6 | 24 | 一致 |
| BIND C1 C6 | はい | 6 | 4 | 3 | 1 | 10 | 24 | 一致 |
| CONN 0 C3 | はい | 2 | 0 | 0 | 4 | 2 | 24 | 一致 |
| CONN 1 C3 | はい | 5 | 2 | 2 | 2 | 7 | 24 | 一致 |
| COD1569231 全原子ADP | いいえ | 24 | 30 | 14 | 10 | 54 | 144 | 一致 |
| COD1569852 全原子ADP | いいえ | 48 | 84 | 100 | 3 | 97 | 204 | 一致 |
| COD2022795 全原子ADP | いいえ | 18 | 31 | 19 | 8 | 36 | 66 | 一致 |
| COD2023082 全原子ADP | いいえ | 70 | 102 | 104 | 6 | 172 | 420 | 一致 |
| CCDC2333601 全原子ADP | いいえ | 186 | 284 | 338 | 36 | 446 | 966 | 一致 |
| CCDC2506278 全原子ADP | いいえ | 315 | 537 | 703 | 16 | 764 | 1626 | 一致 |

元命令でも同じ結合表・派生表・末端。COD4件の元命令にはADPがなく0本。
CCDC2333601はRIGU60/SIMU240、2506278はRIGU126/SIMU294で、全組とSIMUのσが一致。
DELU/RIGUの成分ごとのσ・数値定義・微分はこの比較の対象ではない。
COD1569852・2022795は特殊位置のため、印字の有向辺89/33本を単純に2で割った数と
無向の1,2の48/18本は異なる。半径の境目による不一致は今回の対象には無かった。

合成81入力は、正常71件・SHELXLが期待どおり拒否した10件。
正常71件のうち残基横断 `_0` の1件は既定の名前解決と同じく意図した未対応で、
黙って部分適用せずエラー。残り70件は印字表・派生表・ADP全組・末端σが一致。
この未対応をSHELXLとの一致として合格に数えない。

### 製品の範囲とspecへの提案

§5・§6.5に、`ShelxModel.bond_table()`、有向辺、対称操作つき派生表、上の訂正済み
CONN/BIND/FREE・末端・PARTの観測を記すことを提案する。spec・plan・decisionsは未編集。
HFIXは替えない。I-4は今回の3例に限る観測とし、負PARTだけの場合へ一般化しない。
CONN/BIND/FREEは、結合表を使わない経路と、仮のiotbxの対・末端σが新表と一致する
経路だけ受け付ける。HFIX/riding/配置AFIX併用と、実際に食い違うADPは明示エラー。
受理した元の行はコメントを含め `.res` に保存する。

再開時の接続点点検で、`model.apply_non_riding_afix` の `kind == 'rotating'`
（AFIX 7/8）も旧 `connectivity_table` で回転軸を決めるのに、前任の見張りが
`riding_h` と `placed` だけを拒否していたことを発見。CONN/BIND/FREE併用を
AFIX 7/8でも明示エラーにした。CONN 0・FREE・BIND × 7/8 の単体6件を追加。
制御命令が無い入力の処理は変わらない。途中の全体試験はSIGINTで止め、
この修正をコミットしてから最初から回し直す。

残基横断 `_0`、未検証のCONN構文、両端EQIVは既存の拒否を保ち、一般化しない案を推奨。
受け入れ基準や範囲の変更は提案していない。これらも今回の必須の受理範囲とするなら、
オーケストレーターの判断が要る。HFIX切替は今回の指示どおり見送り、別途検証を推奨。

### 全体試験とmainとのparity

比較用mainは `517df87`。作業開始元 `89be88e` と `src/` に差は無い。
`out/bond-table/main-source/src` に `git archive main src` で保存した。
入力は `probe_bond_table_parity.py --prepare` でCOD19構造と調整外6構造を作った。
元々エラーのFLAT/SAMEとACTAを両方の経路から外し、同じDISP・L.S.10を使う。
保存したmainの追跡対象39ファイルを `git show 517df87:<path>` とバイト単位で照合した。
一覧・SHA-256は `out/bond-table/main-source/source.json`。

main・ブランチそれぞれで全25構造を10サイクル回し終わり、比較した結果:

| 入力群 | 構造数 | 成果物の完全一致 | 入力のSHA-256一致 |
|---|---:|---:|---:|
| COD（通常18＋1572657） | 19 | 76/76 | 38/38 |
| 調整外（COD4＋CCDC2） | 6 | 24/24 | 12/12 |

成果物は統計量・su・FVARの `state.json`、`.res`、`.fcf`、最終 `.lst`。
`.res` の作成時刻の行だけを正規化し、残りはバイト単位で比較した。
精密化入力にCONN/BIND/FREEはない。HFIXの計算経路も替えていない。

再現（`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1` を付けて実行した）:

```sh
PYTHONPATH=out/bond-table/main-source/src ~/claude/takanawa/env/bin/python scripts/dev/probe_bond_table_parity.py out/bond-table/parity-inputs/cod out/bond-table/parity-main-cod
PYTHONPATH=src ~/claude/takanawa/env/bin/python scripts/dev/probe_bond_table_parity.py out/bond-table/parity-inputs/cod out/bond-table/parity-branch-cod
PYTHONPATH=src ~/claude/takanawa/env/bin/python scripts/dev/probe_bond_table_parity.py out/bond-table/parity-branch-cod out/bond-table/parity-main-cod --compare
```

調整外は上の入力・出力の `cod` を `holdout` に替える。
ログは `parity-{main,branch}-{cod,holdout}.log`、`parity-cod.log`、`parity-holdout.log`。
全件の判定は `parity-branch-{cod,holdout}/{parity,input-parity}.json`。

通常の全体試験（製品コード `0e7e36c`、`TAKANAWA_BOND_TABLE_CACHE=out/bond-table`）:

```sh
TAKANAWA_BOND_TABLE_CACHE=out/bond-table PYTHONPATH=src ~/claude/takanawa/env/bin/python -m pytest -q -p no:cacheprovider
```

**2757 passed、18 skipped、516 deselected、1 xfailed、6 warnings、1948.77秒**。
mainの2589 passedに対し、単体80件＋通常のSHELXL比較89件−policy旧試験1件で168件増加。
skipとxfailはmainと同数。warningsは既存 `test_stop_read.py` のfree原子入力6件の
`refine.py:615` の除算RuntimeWarning。`out/bond-table/full-final.log`。
slowのCCDC比較4件は通常では除外されるが、上の対象161件の実行で保存出力を使い確認済み。

### レビューの指摘の修正（2026-10-27、stage2/bond-table）

Codexのレビューの指摘3件を直した。製品の仮のiotbx経路の見張り（`build.py` の `_connectivity_proxy_mismatch`）と比べのスクリプトが対象。

- **ISOR**: 末端のσ（st）を新しい表の末端の判定で選び、proxyの重み 1/σ² と照合する。`FREE C1 C2` と `ISOR .1 .2 C2`、`CONN 0 C3` と `ISOR .1 .2 C2` は止める（iotbxは旧い表で末端を判定し、重み100のまま）。
- **DELU・RIGU**: 組ごとに、新しい表での種類（1,2はs1、1,3はs2）から決まるσで重みを照合する。`BIND C1 C3` と `DELU .01 .02` は、C1–C3が1,2になったため止める（重み2500、正しくは10000）。RIGUも同じ。SIMUは組ごとの末端のσを既に照合していた（既存の単体試験あり）。
- **比べのスクリプト**: DELUのσを印字の2列目と比べる。RIGUの印字のσは成分と距離で変わるため、入力のσとは比べない（RIGUのσは製品側のproxyの重みで照合する）。正常に終わった `.res` は空でないことと、原子の名前が入力と同じ順で並ぶことを必須にした。

単体試験を足した: 上の3件（ISOR 4件、DELU・RIGU 4件）と、比べのスクリプトの `.res` の不合格（空、原子の欠け）3件。
通常の入力（CONN・BIND・FREEの無いもの）と既存の試験は変えていない。

2回目の指摘（ISOR の孤立した原子、`build.py` の ISOR の見張り）: ISOR の 2 つめの σ は、有効な出次数が 0 か 1 の原子（孤立を含む、H 以外）に使う。SIMU・DELU・RIGU の末端（ちょうど 1）とは規則が違う。shelxl で確かめた（`CONN 0 C2` と `ISOR .1 .2 C2` で rms sigma .2000、`out/isor-iso/t.lst`）。見張りは `isor_end()` で判定し、`terminal()` は変えていない。iotbx は孤立した C2 に重み 100（σ .1）を付けるので止める。もともと孤立した C4（`FREE C1 C2` と `ISOR .1 .2 C4`）は重み 25（σ .2）で、shelxl と同じなので通す。

保存出力での回し直し（`--reuse --verify`、shelxlは回さない）:

- 合成81入力（正常71）: 表・DELU・SIMUの数は前の表と変わらない。合格。
- 深い6構造: 1,2・1,3・1,4・末端の数は前の表と変わらない。合格。
- 比べのスクリプトのRIGUの扱いは、上の理由で前と同じ（σを比べない）。
