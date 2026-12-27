# restraint 命令と原子名の解決（13-1）

2026-10-26、`stage2/restraint-names`、main `ee90dec` から。
前半は e3a8829 までの観測・停止理由を保存した記録。続行の判断と修正・追加試験は末尾に追記する。全体の合否は末尾を正とする。

## 再現と出どころ

```sh
PYTHONPATH=src ~/claude/takanawa/env/bin/python scripts/dev/probe_restraint_names.py --reuse
PYTHONPATH=src ~/claude/takanawa/env/bin/python scripts/dev/probe_restraint_names.py res_num res_class res_all res_next_attached res_crossrange reverse eqiv part0 part_pair part_tag missing missing_range riding_h both_parts both_tagged negative_parts negative_tagged eqiv_tag_a_after eqiv_tag_b_before eqiv_tag_b_after eqiv_parts eqiv_negative eqiv_part0 parts_unbalanced parts_mixed_sign relative_number relative_class relative_alias --reuse --verify
PYTHONPATH=src ~/claude/takanawa/env/bin/python scripts/dev/probe_restraint_names.py --deposited --reuse
```

全出力はこの worktree の `out/restraint-names/` 以下（git 外）。`verify-synthetic.log`、`verification-synthetic.json`、`verify-deposited.log`、`verification-deposited.json`、追加境界入力の `extra.log` と各ケースの `result.json` に結果がある。SHELXL 2025/1 を `takanawa.dev.shelxl.run` の鍵、`-t1`、2g、逐次で実行した。自分の同時起動は1本。`--reuse` は入力2本と出力3本のハッシュ、終了コード0の完了記録、両出力の終了印を照合する。観測を再利用する機能であり、不一致を合格にはしない。

初めに `AGENTS.md`、spec v1.32、plan、decisions D55/D56、`restraints-survey.md`、既存調べのスクリプトと保存済み `.lst` を読んだ。公開資料は [SHELXL 命令マニュアル](https://shelx.uni-goettingen.de/shelxl_html.php) の DEFS、DANG、DELU、SAME、SIMU、ISOR、RIGU、XNPD、RESI、EQIV、PART（2026-10-26 閲覧）。下記の実行結果は独立の観測。SHELXL のバイナリ解析、コード流用、内部数表の採取、新しい依存の追加はしていない。cctbx の実装ソースを新たに根拠として読んではいない。

## e3a8829 時点の入口と実装の範囲

新しい `src/takanawa/shelx/restraints.py`:

- `read_instructions(ins)` → `tuple[RestraintInstruction, ...]`。元の `record`、レコードの `position`、先行原子数 `atom_position`、現在残基、命令の `suffix`、明示した `numbers`、原子指定の `tokens`、直前の `defaults`、先行 EQIV の `operations` を保持。SAME の位置を消さない。HKLF 後と FRAG の中は読まない。
- `instruction.parameters` は省略を埋めた数値。`Defaults(sd, sf, su, ss, maxsof)` は不変のスナップショットで、DEFS の省略値は直前の状態を引き継ぐ。SUMP の数値列は係数・自由変数番号を含むまま保持する。
- `Resolver(ins).resolve(instruction)` または `resolve_instructions(ins)` → 残基ごとの `ResolvedInstruction`。各指定の一致先を `selections` に保持し、`atoms` から並びを取る。
- `AtomRef(index, operation, part, symmetry)`。`index` は `InsFile.atoms` の0始まりの番号、`operation` は分率座標の xyz 文字列、`part` は符号付きの入力 PART、`symmetry` は元の EQIV 番号。後段で `sgtbx.rt_mx(ref.operation)` に変換できる。
- DFIX/DANG/SADI だけに `resolved.pairs` を用意した。隣り合う指定を2つずつ取り、PART 0 または同じ**符号付き**PART の組を返す。SADI の命令・残基ごとの群は保ったままで、距離群の併合や全組合せの残差はまだ作らない。FLAT/CHIV/ADP/SAME は原子選択まで、BUMP/SUMP/XNPD に架空の原子対を作らない。

`build._check_restraint_atoms` を削除し、`_iotbx_restraints` はこの解決器から原子の並びを受け取る。iotbx には元の明示した数値だけを渡す。重複 PART は iotbx が一意に扱えないので引き続き `unsupported` にし、その命令を渡さない。**DEFS も policy のエラーを維持**した。FLAT など従来の拒否も変えていない。`insfile.expand_ranges/named_atoms` は他の用途を変えないため残したが、製品の restraint 経路はそれらを使わない。

これは途中の実装であり、下の不一致を含む。13-2/14-1 が採用する前に修正・再検証が必要。

## 名前と数の照合

### 調整用の指定入力

表の「組」は DFIX の原子対、FLAT は `原子数−3` の表示本数。代表行しか出ない FLAT で全四面体を照合した主張ではない。

| 入力 | 命令数 | SHELXL の組／本数 | 現実装との照合 |
|---|---:|---:|---|
| res_num | 1 | 1対 | 一致 |
| res_class | 1（残基展開後2） | 2対 | 一致 |
| res_all | 1（残基展開後2） | 2対 | 一致 |
| res_next_attached | 1 | 1対 | 一致 |
| res_crossrange | 1 | 5原子、FLAT 2本 | 一致 |
| reverse | 1 | `< NOT ALLOWED HERE` | 拒否が一致 |
| eqiv | 1 | 1対 | 番号・操作とも一致 |
| part0 | 1 | 2対 | 一致 |
| part_pair | 1 | 2対 | 一致 |
| part_tag | 1 | 1対 | 一致 |
| missing | 1 | 未一致エラー | 拒否が一致 |
| missing_range | 1 | 未一致エラー | 拒否が一致 |
| riding_h | 1 | 1対 | 一致（原子参照だけ。微分は対象外） |

合成では .lst の `Disagreeable restraints` の名前から、原子番号・EQIV 操作へ戻して多重集合を比較した。SHELXL の表を製品の解決器に通して正解を作るのではなく、表の明示ラベルを原子表に直接照合した。

### 調整外4構造

4構造を見る前に調整用入力から解決器を作った。調整外の結果に合わせた規則の再調整はない。σ を小さくした L.S.0（SAME は除去）で距離対と Summary を照合した。ADP の実際の対の生成には13-2の結合表が要るため、各 ADP 命令を1本ずつ同じ接尾辞・原子指定の ISOR に置き換えた追加入力で、異方性原子の選択集合と6成分の数を独立に露出させた。距離による SIMU の除外や RIGU の1,3対を新実装で検証した意味ではない。

| 入力（すべて調整外） | 命令数（残基展開後） | DFIX/DANG の対 | その他の名前・数 | 一致 |
|---|---:|---:|---|---|
| COD 1569231 | 2（4） | 10 / 0 | class A | はい |
| COD 1569852 | 7（7） | 5 / 2 | 省略σ、EQIV | はい |
| CCDC 2506278 | 8（11） | 22 / 20 | ADP 6命令、選択原子の合計104（命令間の重複を含む） | はい |
| CCDC 2333601（SAMEを除く） | 43（43） | 21 / 17 | SADI の2距離、FLAT 5/4/4原子→4本、ADP 15命令・選択原子合計80 | はい |

2333601 の距離の原子対は SADI を含め40対（DFIX/DANGだけなら38）。Summary は SADI 1、FLAT 4、RIGU 60、SIMU 240、ISOR 78、計421。2506278 は RIGU 126、SIMU 294、ISOR 48、距離42と合わせ510。これらの ADP の表示本数は SHELXL の観測であり、このステップが native に生成した本数ではない。

## 未解決だった項目の仮説と観測

各項目とも仮説の系統は3つまでで区切った。

| 項目 | 仮説と結果 | 現在の扱い |
|---|---|---|
| 相対残基 | H1 異なる原子名なら番号指定で使える → `relative_number` は odd entries。H2 class展開なら使える → `relative_class` は0本。H3 alias付きなら使える → `relative_alias` も0本 | マニュアルの正の例は未再現。調べ打切り。DFIX の実測だけを暫定的に記述したが、他の命令へ一般化した現コードは未検証。`_-` は前の survey の拒否観測のみで、新規実行していない |
| 両端が重複 | H1 直積 → 4対でなく2対。H2 同じPART（または0） → 2対、片側の2を3へ替えた `parts_unbalanced` は1対。H3 ファイル順のzip → 不均衡例で2対になるので不支持 | 符号付きPARTの一致でペアを展開 |
| 負のPART | H1 負なら参照不可 → `negative_parts` の2対で反証。H2 絶対値同士を組にする → 一方の端だけ符号を替えた `parts_mixed_sign` が1対なので反証。H3 符号付きPART同士 → 鏡映した負の組2対・混在1対と整合 | 選択タグ `^a` は−1も選ぶが、組の適合は符号を含む。特殊位置や自動結合の規則を変更する根拠にはしない |
| EQIV＋PART | H1 タグなしでも全PARTへ展開 → `eqiv_parts`、`eqiv_part0` とも最初の1対だけで反証。H2 タグで選べ、前後どちらの書式も使える → a/bと双方の書式で1対ずつ。H3 負PARTの明示対称参照は禁止 → `eqiv_negative` の1対で反証 | 明示EQIVは最初の一致を選び、タグを先に適用。負のPARTの結合生成制限とは分ける |
| 後ろ向き範囲 | H1 restraint 全般で使える → DFIX/DANG/SADI/CHIV/DELU/SIMU/RIGU/ISORの8命令で反証。H2 SAMEだけ使える → `reverse_same` がC6,C5,C4と後続C1,C2,C3から3本を生成 | SAMEだけ `<` を認める。SAMEの対応距離生成は後段 |

DEFS の `defs_order` は先行DFIX .02→DEFS後 .03、DANG .06、SADI .03、FLAT .2、DELU .005、SIMU .06/.12。`defs_partial` の2本目を `DEFS .05` にすると、sf/su/ss は .2/.005/.06 のままで、DFIXだけ .05 になった。ISORとRIGUの独立した既定値も確認した。

4番目の値 ss は SIMU の通常σで、既定の末端σはその2倍。5番目 maxsof は自由な占有率の上限で、固定／自由変数に結びついた占有率は対象外というマニュアルの定義を保持した。`defs_maxsof` で自由な C1 の sof=.8 に maxsof=.4 を与えると、L.S.1 の .res で sof=.4 になった。固定／自由変数の例外までは実験していない。製品の占有率処理はこの変更に含めず、DEFS は引き続き拒否する。

## 止めた理由と判断の選択肢（e3a8829 時点）

追加した `range_h` は H を挟んでも5個の非H→FLAT 2本で一致した。その後に次の3点が分かった。

1. **class の未一致**: `class_missing` の `DFIX_LIG 3 .0001 C1 XX` は SHELXL がエラーを出さず0本・非空の.resで終了した。新解決器は `No match for XX in DFIX` を出す。spec §5 と今回の指示の「名指す原子が無いときはエラー」を一律に適用すると SHELXL と異なる。既存 builder は class の検査を飛ばしていたので、新経路のままではこの入力の終了挙動も変わる。
2. **EQIV付きの範囲**: `range_eqiv` の `FLAT .0001 C1_$1 > C5_$1` は SHELXL が0本を生成した。現コードは5参照を返すので2本相当になり、不一致。単一原子の EQIV の結果を範囲へ一般化できない。未解決項目に含まれていなかったため、ここから新たな仮説を広げていない。
3. **重複PARTと範囲**: `range_parts` の `FLAT .0001 C1 > C4` は PARTごとに4原子の面を2つ生成した。現コードは範囲端の多重一致と途中の原子を重ねて数え、7参照を返す。原子を重複せず選ぶ修正と、PARTごとの並びを保持する設計の確認が要る。新しい仮説で追う前に、1の判断を求めて停止した。

1についての選択肢:

- **おすすめ**: オーケストレーターがD26のSHELXL同等化として、class指定の未一致を一律エラーの例外にできるか判断する。例外の正確な単位（命令全体／残基／部分リスト）を最大3仮説の追加実験で確かめ、specを直してから実装を再開する。番号指定・接尾辞なしの既存エラーは維持する。
- 仕様の一律エラーを保つ: class指定だけSHELXLと異なることを明記し、合否の例外を持ち主に認めてもらう必要がある。作業者の判断では採用しない。

2・3は観測に合わせた修正・追加試験が必要で、合格扱いにはしない。相対残基も未再現のままで、現コードのclass指定を無条件に0本へする処理を一般則として承認した意味ではない。

## 試験と引き継ぎ（e3a8829 時点）

- 新規 `tests/unit/test_restraint_names.py`: 中間表現、DEFS、残基、範囲、EQIV、PART、未一致、HKLF/FRAG境界など。classの未一致の単体期待値は現specを表すもので、SHELXL一致を保証していない（上記の矛盾）。
- 新規 `tests/shelxl/test_restraint_names.py`: 一致を確認済みの合成36入力と調整外COD2入力。調整外4構造とADP全リストの検査はslow。SHELXLなしではskip、CCDCデータなしでは該当slow試験をskip。**採取済みの観測はスクリプトで検証したが、この新しいpytest入口自体はcollectだけ**。
- `PYTHONPATH=src ~/claude/takanawa/env/bin/python -m pytest -q -p no:cacheprovider tests/unit/test_restraint_names.py tests/unit/test_build.py tests/regression/test_builder_parity.py`: **87 passed in 9.99s**。CCDC2構造のbuilder parityを含む。原子・constraint・評価統計量は従来経路と一致。
- `PYTHONPATH=src ~/claude/takanawa/env/bin/python -m pytest -q -p no:cacheprovider tests/unit`: **1141 passed in 25.79s**（既存1068＋73）。
- `git diff --check`: 通過。
- 通常の全体試験（約19分）とCODの収束後比較は、上の不一致で止めたため**未実行**。精密化の結果が全面的に不変とはまだ判定できない。全体の合否は保留。

次の担当は、1の仕様判断→2・3と相対残基の暫定処理の整理→未実行のSHELXL試験→全体試験・COD精密化比較の順に進める。14-1以降がこのブランチを合格済みの土台として使ってはいけない。

## 続行（2026-10-26）: オーケストレーターの判断と修正

オーケストレーターから、停止理由の3点ともSHELXLに合わせる指示を受けて再開した。spec/plan/decisionsは作業者では変更しない。調整外4構造の規則への再調整もない。

### class / `_*` の欠けた原子（仮説は指定の3個）

`class_missing_pairs` は同じ LIG の残基1・2に `DFIX_LIG 3 .0001 C1 C2 C2 C3` を適用し、残基2だけ C3 を XX に替えた。`all_missing_pairs` は同じ入力の接尾辞だけ `_*` に替えた。

| 仮説 | 予測 | 2入力の観測 | 判定 |
|---|---|---|---|
| (a) 該当残基の命令全体を飛ばす | 残基1の2対だけ | C1_1–C2_1、C2_1–C3_1 の2対 | 支持 |
| (b) 欠けた原子を含む組だけを飛ばす | 残基2の C1–C2 も残り3対 | 2対 | 反証 |
| (c) class 全体を飛ばす | 0対 | 2対 | 反証 |

2入力と `class_missing` の.lstに未一致に関する注記は無い（入力のエコーを除く）。takanawaも注記を加えない。数字の命令接尾辞・原子の明示残基番号・接尾辞なしの未一致は引き続きエラー。範囲端の未一致もこの区別を適用する。

### EQIV 付き範囲（追加3入力、各入力の命令は順に記載）

| 入力 | 命令数 | 範囲 | 観測 |
|---|---:|---|---|
| 既存 range_eqiv | 1 | FLAT C1_$1 > C5_$1 | 0本 |
| range_eqiv_both | 2 | RIGU、ISOR の C1_$1 > C5_$1 | 合計0本、選択0原子 |
| range_eqiv_left | 2 | SIMU、ISOR の C1_$1 > C5 | 最初のSIMUで範囲の誤用エラー（ISOR先行の同じ入力でも同種エラーを確認） |
| range_eqiv_right | 2 | DELU、ISOR の C1 > C5_$1 | DELU 0本、ISORは C1 の6成分だけ |

実装では両端EQIVの範囲を空、始端だけならエラー、終端だけなら始端だけの選択とする。単独のEQIV参照は従来どおり。異なるEQIV番号どうしやSAMEの逆順EQIV範囲は新たに観測していない。

### PART ごとの並び

範囲の端の一致を符号付きPARTの互換性で組み合わせ、各区間の非Hを選ぶ。`ordered_atoms`には範囲内のファイル順も保持し、論理名の選択肢をまとめた順序と区別する。同じ論理名（残基番号・原子名）の選択肢をまとめ、同じ原子を重複して追加しない。`ResolvedInstruction.atom_groups` は PART 0 を共有する符号付きPARTごとの原子の並びを返す。`atoms` は各指定の選択肢、距離の `pairs` は従来どおり論理指定2個ずつから互換な対を作る。FLAT等の後段は `atom_groups` を使う。

`range_parts` は C1^a/C2^a/C3/C4 と C1^b/C2^b/C3/C4 の2群になり、SHELXLの表の全4原子・2本と一致した。平面の代表行だけを比較する5原子以上のFLATとは区別して検証する。PARTが負の場合とタグ付き範囲は単体試験でも順と重複の有無を確認した。追加の `range_parts_order` はPART 1のC1/C2/C3/C4とPART 2のC1/C3/C2/C4がSHELXLの表と全原子・順序とも一致した。明示指定と範囲を同じ命令に混ぜたときも、その部分ごとの順を保つ。

### 相対残基の範囲の限定

2原子だけの `DFIX_suffix d [s] A B_+` のclass/`*`指定だけを0本にする（classとalias付き`*`の実測）。番号指定の2原子DFIXの `_+`/`_-` は既観測のodd entries、接尾辞なしは既観測の誤用エラーとする。classの `_-`、他の命令、3原子以上、範囲・PART/EQIVタグ等を組み合わせた未観測の相対指定はエラー。マニュアルの正の例を再現できていない制限は残す。

### 続行の試験（途中）

- 単体＋build＋builder parity: **97 passed in 10.06s**。
- 新しい境界8入力の照合: すべて一致（SHELXL実行後の出力をハッシュ確認して検証）。
- pytestのSHELXL入口、通常全体、slow、COD精密化比較はこのコミット後に実行する。

## 最終の合否と照合一覧

**13-1 の作業者の合否は合格。** 全52合成入力と調整外4構造が一致し、通常全体・指定slow・CODの比較が通った。精密化の結果は main `2430080` と同じ（このmainは分岐元から文書だけが変わっており、製品コードの差は無い）。レビューとマージはオーケストレーターが行う。基準や既知の差を緩めてはいない。

以下の「組」は距離対、FLATの原子群、ADPの選択集合を区別して記す。ADPの結合対の生成・微分・数値定義は13-2以降。5原子以上のFLATの表は代表4原子しか載らないため、全四面体の照合とは扱わない。DEFSの行は restraint 命令数に含めない。

| 入力 | 調整に使用 | restraint 命令数 | 解決した組・選択／SHELXLの表示 | 一致 |
|---|---|---:|---|---|
| res_num | はい | 1 | 距離1対 | はい |
| res_class | はい | 1 | 距離2対 | はい |
| res_all | はい | 1 | 距離2対 | はい |
| res_next_attached | はい | 1 | 距離1対 | はい |
| res_crossrange | はい | 1 | FLAT 5原子→2本 | はい |
| reverse | はい | 1 | 拒否: < NOT ALLOWED HERE | はい |
| eqiv | はい | 1 | 距離1対 | はい |
| part0 | はい | 1 | 距離2対 | はい |
| part_pair | はい | 1 | 距離2対 | はい |
| part_tag | はい | 1 | 距離1対 | はい |
| missing | はい | 1 | 拒否: No match for XX in DFIX | はい |
| missing_range | はい | 1 | 拒否: No match for XX in FLAT | はい |
| riding_h | はい | 1 | 距離1対 | はい |
| relative_number | はい | 1 | 拒否: ODD NUMBER OF ENTRIES FOR DFIX_1 | はい |
| relative_class | はい | 1 | 0 | はい |
| relative_alias | はい | 1 | 0 | はい |
| both_parts | はい | 1 | 距離2対 | はい |
| both_tagged | はい | 1 | 0 | はい |
| negative_parts | はい | 1 | 距離2対 | はい |
| negative_tagged | はい | 1 | 距離1対 | はい |
| eqiv_part_after | はい | 1 | 0 | はい |
| eqiv_part_before | はい | 1 | 0 | はい |
| eqiv_tag_a_after | はい | 1 | 距離1対 | はい |
| eqiv_tag_b_before | はい | 1 | 距離1対 | はい |
| eqiv_tag_b_after | はい | 1 | 距離1対 | はい |
| eqiv_negative | はい | 1 | 距離1対 | はい |
| parts_unbalanced | はい | 1 | 距離1対 | はい |
| parts_mixed_sign | はい | 1 | 距離1対 | はい |
| eqiv_part0 | はい | 1 | 距離1対 | はい |
| eqiv_parts | はい | 1 | 距離1対 | はい |
| reverse_dfix | はい | 1 | 拒否: < NOT ALLOWED HERE | はい |
| reverse_dang | はい | 1 | 拒否: < NOT ALLOWED HERE | はい |
| reverse_sadi | はい | 1 | 拒否: < NOT ALLOWED HERE | はい |
| reverse_chiv | はい | 1 | 拒否: < NOT ALLOWED HERE | はい |
| reverse_delu | はい | 1 | 拒否: < NOT ALLOWED HERE | はい |
| reverse_simu | はい | 1 | 拒否: < NOT ALLOWED HERE | はい |
| reverse_rigu | はい | 1 | 拒否: < NOT ALLOWED HERE | はい |
| reverse_isor | はい | 1 | 拒否: < NOT ALLOWED HERE | はい |
| reverse_same | はい | 1 | SAME逆順3原子→3本 | はい |
| range_h | はい | 1 | FLAT 5原子→2本 | はい |
| range_eqiv | はい | 1 | 0 | はい |
| range_parts | はい | 1 | FLAT 4/4原子→2本 | はい |
| range_parts_order | はい | 1 | FLAT 4/4原子→2本、成分ごとの順序も一致 | はい |
| class_missing | はい | 1 | 0 | はい |
| class_missing_pairs | はい | 1 | 距離2対 | はい |
| all_missing_pairs | はい | 1 | 距離2対 | はい |
| range_eqiv_both | はい | 2 | 0 | はい |
| range_eqiv_left | はい | 2 | 拒否: INCORRECT USE OF > OR < SYMBOLS IN SIMU INSTRUCTION | はい |
| range_eqiv_right | はい | 2 | DELU 1原子選択、ISOR 1原子選択 | はい |
| defs_maxsof | はい | 0 | 0（DEFS 1行、自由sof 0.8→0.4） | はい |
| defs_order | はい | 9 | 距離5対、FLAT 5原子→2本、DELU 5原子選択、SIMU 5原子選択、ISOR 1原子選択、RIGU 5原子選択 | はい |
| defs_partial | はい | 4 | 距離1対、FLAT 5原子→2本、DELU 5原子選択、SIMU 5原子選択 | はい |
| COD 1569231 | いいえ | 2（展開後4） | DFIX 10対 | はい |
| COD 1569852 | いいえ | 7 | DFIX 5対、DANG 2対 | はい |
| CCDC 2506278 | いいえ | 8（展開後11） | DFIX 22対、DANG 20対、ADP 6命令・104原子選択 | はい |
| CCDC 2333601（SAME除去） | いいえ | 43 | DFIX 21対、DANG 17対、SADI 2距離、FLAT 5/4/4原子→4本、ADP 15命令・80原子選択 | はい |

### 最終試験

| 試験 | 結果 |
|---|---|
| SHELXL の名前解決入口（実走） | 最終全体試験の中で54件合格（追加の順序入力前の単独実行は53 passed） |
| 通常全体 `pytest -q -p no:cacheprovider` | **2079 passed、18 skipped、512 deselected、2 xfailed**、6 warnings（1128.08秒） |
| `-m slow tests/shelxl/test_restraint_names.py tests/regression` | **3 passed、60 deselected**（57.08秒） |
| COD `-m slow tests/shelxl/test_cod.py`（本ブランチ） | **19 passed**（63.46秒） |
| 同じCOD試験（main 2430080のソース） | **19 passed**（63.47秒） |
| 最終のunit/build/builder parity | **98 passed**（9.95秒）。これらとSHELXL namesは最終全体試験でも合格 |
| CODのmainとの直接比較 | 19構造×4＝**76点すべて一致**。最終統計量・FVAR・suのJSON、FCF、最終一覧はbyte一致、RESは作成時刻1行だけを除いて一致 |
| 全52合成入力、調整外4構造の保存観測を最終コードで再検証 | 全件一致（入力・出力ハッシュと完了印を照合） |
| `git diff --check` | 通過 |

通常全体は94c47a0で一度実行し、最後の順序保持の境界修正d144a13で全体と指定slowを再実行した。slowで出た非致命的split-site警告を扱う照合コードの3行は2208c2aで修正済み。順序保持の修正前にも関連150件を再実行して合格し、修正後は単体/build/builder parityの98件が通った。CODのmainとの直接比較もd144a13のコードで作り直して76点すべて一致した。全体のwarningsは既存の `refine.py` の0割のRuntimeWarning。最初のSHELXL入口は照合コードの警告判定で4件失敗、最初の全体はテストファイル名衝突で収集失敗、最初のslowは同じ警告判定で1件失敗し、いずれも修正・再実行で通した。単体ファイルは名前衝突回避のため `tests/unit/test_restraint_resolution.py` に改名した。

SHELXLの `read_listing.errors` は非致命的な警告・助言も含む。完了印・非空RES・表示された本数を必須にしたうえで、UNIT、EXTI/SWATの助言と、数値付きのsplit/NPD警告だけを既知の非致命的メッセージとして区別する。それ以外のエラーは一致扱いにしない。0本のEQIV範囲も入力拒否と区別する。

生成物と実行ログは `out/restraint-names/`（git外）。`pytest-full-final.log`、`pytest-slow-final.log`、`pytest-final-targeted.log`、`pytest-cod-{branch,main}.log`、`snapshot-parity.log`、`snapshot-branch/parity.json`、`verification-{synthetic,deposited}.json`。SHELXLの実走pytestは一時ディレクトリに新規生成した入力で行い、保存観測だけを再利用して通したものではない。

### main との直接比較の再現

`test_cod.py` はslowの印が付いているので、この通常のCOD入力19件を実行するときも `-m slow` を指定する。改変した restraint 入力ではない。

```sh
mkdir -p out/restraint-names/main-source
git archive 2430080 src | tar -x -C out/restraint-names/main-source
PYTHONPATH=src ~/claude/takanawa/env/bin/python -m pytest -q -p no:cacheprovider -m slow --basetemp=out/restraint-names/cod-branch tests/shelxl/test_cod.py
PYTHONPATH=out/restraint-names/main-source/src ~/claude/takanawa/env/bin/python -m pytest -q -p no:cacheprovider -m slow --basetemp=out/restraint-names/cod-main tests/shelxl/test_cod.py
PYTHONPATH=src ~/claude/takanawa/env/bin/python scripts/dev/probe_restraint_names_parity.py out/restraint-names/cod-branch out/restraint-names/snapshot-branch
PYTHONPATH=out/restraint-names/main-source/src ~/claude/takanawa/env/bin/python scripts/dev/probe_restraint_names_parity.py out/restraint-names/cod-branch out/restraint-names/snapshot-main
PYTHONPATH=src ~/claude/takanawa/env/bin/python scripts/dev/probe_restraint_names_parity.py out/restraint-names/snapshot-branch out/restraint-names/snapshot-main --compare
```

最後のsnapshotはCOD比較で保存したDISP付きの同一入力を両方のソースで10サイクル精密化する。SHELXLの追加実行はせず、最終統計量・su・出力を比較する。ソースの選択はPYTHONPATHで行い、mainの作業ツリーは変更しない。

## オーケストレーターへ: spec の文案と残る制限

§4.2（範囲・名前）への追記案:

> restraint の原子名は現在残基、番号、class、`*`、EQIV、PARTタグを解決する。範囲は残基をまたぐファイル順で、途中のHを省き、SAMEだけ後ろ向きの `<` を認める。同じ名前が複数のPARTにある場合は原子を重ねず、PART 0を共有する符号付きPARTごとの順を保つ。距離対はPART 0または同じ符号付きPARTの間に作る。`^a`等のタグはPARTの絶対値を選ぶ。明示EQIVはタグ適用後の最初の一致だけを選ぶ。範囲の両端がEQIV付きならその範囲は空、始端だけならエラー、終端だけなら始端だけを残す。

§5（未一致）への置き換え案:

> 名指す原子が無いときはエラー。ただしclassまたは`*`指定の命令で、その残基に暗黙に名指した原子が欠けるときは、その残基の命令全体を省き、注記しない。明示した残基番号の未一致はこの例外に含めない。

§4.2/§5（相対残基の制限）への追記案:

> 相対残基の指定は観測した2原子DFIXの形だけを扱う。class/`*`の `A B_+` は0本、番号指定の `A B_+`/`A B_-` はエラー、接尾辞なしの相対指定もエラー。ほかの相対指定は未対応のエラーとし、一般の残基番号の加減として読み替えない。

DEFSはIRの行順の状態として読めるが、製品は引き続きエラー。複数PARTの名前もiotbxに渡せないため製品は引き続きエラーで、`atom_groups`による展開は後段のnative実装に向けた入口。FLAT等の段階2の拒否方針も維持した。未検証の特殊位置・自動結合、ADPの対生成や数値定義まで合格にした意味ではない。持ち主に新たに決めてほしい点は無い。

## 続行で作成したコミット

- `4fcfb80` class未一致、EQIV範囲、PART群、相対残基の限定。
- `c8bba4f` 全保存入力のpytest入口、SADI/SAMEの照合、非致命的助言の区別。
- `94c47a0` 単体テスト名の衝突の回避。
- `2208c2a` 調整外データのsplit/NPD警告の区別。
- `de9b764` CODのmainとの数値・出力の直接比較を再現するスクリプト。
- `d144a13` PARTごとのファイル順を独立に保持し、追加の順序入力と最終照合一覧を記録。

この結果の記録も別コミットにして `origin/stage2/restraint-names` にpushする。spec、plan、decisions、mainは変更しない。SHELXL出力・CCDCデータをgitに追加しない。

## レビュー指摘の修正（続行中）

追加プローブは `probe_restraint_names.py` の `element_*`、`distance_*`、
`eqiv_redefined`、`implicit_*`/`explicit_*`。SHELXLは逐次、既存の鍵・`-t1`・2gで実行。
`out/restraint-names/review-probes.log`、`review-adp.log`、`review-current.log` に記録。

- 元素指定の3仮説（直積／展開した並びの隣接対／その他）: DFIX/DANG/SADIの
  `$C $O`、`$C O1`、`$O` はすべて `$C/$O NOT ALLOWED HERE`。拒否が正しい。
- 距離範囲の3仮説（PARTごとのファイル順／論理名順／拒否）: 3命令とも、順の異なる
  PARTの `C1 > C4` と普通の `C1 > C4` を `> NOT ALLOWED HERE` で拒否。
- EQIV再定義の3仮説（拒否／後の定義／最初の定義）: `eqiv_redefined` は
  `EQIV $CODE ALREADY DEFINED` で拒否。
- 原子省略ADPの3仮説（現在残基の非H／全体の非H／Hも含む）:
  接尾辞 `_2` は残基2だけ、接尾辞なしは残基0の位置でもRESI 2内でも全体の非H。
  異方性Hを入れてISORの6成分とSIMU/DELU/RIGUの原子対で除外を確認。
  同じ集合を明示した対照入力と本数・原子集合が一致した。

現時点の追加疑問: `current_distance_before/middle/after` はRESI 3の前・途中・末尾に
置いた無接尾辞DFIXがすべてC3の未一致。`zero_cross`（DFIX_3 C3 C1_0）はodd entries、
`zero_cross_class` は0本。指摘1と既存の「現在残基」の仕様に矛盾する可能性があるため、
オーケストレーターに確認中。アダプターが残基0と解決した参照を取り違える不具合は
独立に修正する。ここは合格の主張ではない。

見張りの最初の単体試験で、iotbxの字句器は `name_residue_$n` の対称接尾辞を黙って
落とすことも検出した。iotbxへは受け付ける順の `name_$n_residue` で渡す。通常の
非恒等操作、並進、両原子の操作、SADIで検証する。最初の対象試験はこの4件が落ち、
この修正後は **145 passed (10.43s)**。数値エンジンの変更はしていない。

DEFSの検査は保存出力を再読し、.lstのSigma列（DFIX/DANG/SADI/FLAT/DELU/SIMU）と
命令ごとの `parameters` を比較する。SIMUのmicro入力ではC1だけが末端なので2倍σも
比較する。ISOR/RIGUはDEFSの影響を受けず、RIGUは幾何依存の係数もあるため、この
DEFS効果の比較から除く。`defs_maxsof`は.resのC1の実際のsof=.4とmaxsofを比較。
`review-defs.log`の3入力がすべて一致した。

### ADP見張りの範囲

名前の受け渡しの検査と、段階16で作り直すADPの数値定義・結合表は区別する。
命令ごとにproxyの原子が解決集合の部分集合であることと、**現エンジンで組を作れる**
選択原子の被覆を調べる。ISORは選択した非Hの異方性原子すべて。SIMUはcctbxの
共有結合候補の**最初の**操作が恒等で、両端が選択内であるもの。DELU/RIGUは候補に
恒等操作があればよい。1,3経路の中間原子も選択内に要るため、被覆集合は1,2候補で足りる。
この判定には公開cctbx/smtbxのローカルソース（`iotbx/shelx/parsers.py`、
`iotbx/builders.py`、`smtbx/refinement/restraints/adp_restraints.py`）を読んだ。
これらにSHELXLコード由来という記載はない。

最初はSIMUも「候補のどこかに恒等操作がある」としていたが、調整外2333601の
`SIMU C34 C33 C32`でC34を要求して誤検出した。C33–C34候補は非恒等・恒等の順で、
現smtbxは最初の操作の直後にループを抜けるためこの対を作れない。SHELXLではこの対を
作ることも保存.lstで確認した。現エンジンの既知の数値経路の制限として記録し、
**このステップで対を追加したり、数値を変えたりはしない**。操作の順が異なる候補の
被覆テストも追加した。この検査はSHELXLのADP対・数・σの一致を保証しない。
ADPの対の選び間違いが選択原子の被覆を保つ場合も検出できない。明示したADP対称参照は
iotbxが操作を捨てるためunsupportedで止める。

距離は命令ごとにi_seqsと相対rt_mxを方向反転まで正規化して多重集合で照合する。
SADIは1命令/展開残基の距離群全体を1proxyとして比較し、群の分割も検出する。
本数だけが同じ原子・操作の取り違え、SADIの群分割、ADPの余分な原子・可能な原子の
脱落を、アダプターの出力を改変する単体試験で検査する。

保存入力の事前照合は、既存52＋新規40入力の**92入力が一致**（`review-verification.json`）。
現時点で既定残基と明示 `_0` の5診断入力は未解決として別扱いであり、この数に含めない。
通常全体の最初の実行は、検査器のEQIV拒否後の再読バグを直すため中断（61 passed）。

追加したADP被覆境界テストは、最初の入力で現在残基が2なのにC1/C2を無接尾辞で
書いていたため失敗した。テストの指定だけを `C1_0 C2_0 C3_2` に直した。
単体全体は **1204 passed (25.65s)**。途中の全体試験はこの確認のため再度中断
（190 passed、製品の失敗は未検出）し、このテスト修正を保存してから再開する。

COD19構造の修正版の10サイクルsnapshotはmainと**76/76成果物が同一**。
`review-snapshot.log`、`review-parity.log`、`snapshot-review-branch/parity.json`。
追加した `input-parity.json` で.ins/.hklの**38/38ファイルのSHA-256も一致**。
mainは現在475f31e（以前の2430080から文書のみの差）で、製品コードの差は無い。

### 追加入力の照合表とspecの追記案

下表は `review-verification.json` の92入力のうち新規40入力。
`implicit_*_inside` は末尾のRESI 2内へ実際に命令を置いている。
`explicit_*` は対照入力であり、全原子か残基2の集合を明示する。

| 入力（名前の共通部分） | 入力数 | SHELXLの結果／解決との一致 |
|---|---:|---|
| element_{dfix,dang,sadi}_{even,odd,single} | 9 | 元素指定を拒否、一致 |
| distance_{parts,range}_{dfix,dang,sadi} | 6 | 前向き範囲を拒否、一致 |
| eqiv_redefined | 1 | 再定義を拒否、一致 |
| implicit_isor_{suffix,zero,inside} | 3 | 12/36/36成分、選択集合一致、Hなし |
| explicit_isor_{suffix,zero,inside} | 3 | 12/36/12成分、選択集合一致、Hなし |
| implicit_simu_{suffix,zero,inside} | 3 | 6/36/36成分、全原子対一致 |
| explicit_simu_{suffix,zero,inside} | 3 | 6/36/6成分、全原子対一致 |
| implicit_delu_{suffix,zero,inside} | 3 | 1/12/12対、全原子対一致 |
| explicit_delu_{suffix,zero,inside} | 3 | 1/12/1対、全原子対一致 |
| implicit_rigu_{suffix,zero,inside} | 3 | 3/36/36成分、全原子対一致 |
| explicit_rigu_{suffix,zero,inside} | 3 | 3/36/3成分、全原子対一致 |

調整外4構造は `review-holdouts.log`。COD 1569231（DFIX10対）、COD 1569852
（DFIX5/DANG2対）、CCDC2506278（DFIX22/DANG20対、ADP6命令104選択）、
CCDC2333601（DFIX21/DANG17対、SADI2距離、ADP15命令80選択）が一致。
ADPのSHELXLとの対照はISORへの投影による原子選択であり、数値定義の照合ではない。
既存のFLATの拒否、DEFSの拒否、重複PART名のiotbx経路の拒否も維持する。

未解決5入力は同じスクリプトの `zero_cross`、`zero_cross_class`、
`current_distance_{before,middle,after}`。SHELXLの出力を保存しているが、
`--verify`で解決器に一致するとは主張しない。前者2入力はアダプターだけの単体試験では
1対になる一方、SHELXLではodd entries/0本。後者3入力もSHELXLは残基0での未一致を
示す一方、現解決器は現在残基3を選ぶ。レビュー指摘1の修正と、この入力言語の意味の
違いは独立の問題である。オーケストレーターへの質問はこの追加範囲の扱いだけ。

§4.2の追記案（確定したもの）:

> DFIX・DANG・SADIでは元素指定と前向き・後ろ向きの範囲を認めずエラーにする。
> EQIVの番号を再定義したときはエラーにする。原子のないDELU・SIMU・RIGU・ISORは、
> 残基接尾辞があればその残基、接尾辞がなければ置かれたRESIにかかわらず構造全体の
> H/D以外の原子を選ぶ。距離命令の既定残基と入力の明示_0は追加判断を待つ。

§5の追記案:

> 仮のiotbx経路でも解決した距離対・対称操作・SADI群を変えずに渡し、生成proxyと
> 一致しなければ未対応として停止する。ADPは選択外原子の混入と現エンジンで可能な
> 原子の被覆を確認する。ADPの明示対称参照は操作が失われるため未対応として停止する。

spec/plan/decisionsは変更していない。入力の_0と無接尾辞の新しい差を修正する範囲は、
オーケストレーターの判断待ち。推奨は、今回の受け渡し修正をレビューした上で、
既定残基と_0の意味を限定した追加調査で決めること。現状を完全合格としてマージしない。

### 修正後の通常全体試験

`PYTHONPATH=src ~/claude/takanawa/env/bin/python -m pytest -q -p no:cacheprovider`
は **2171 passed、18 skipped、512 deselected、2 xfailed、6 warnings (1159.07s)**。
`out/restraint-names/review-full.log`。既存の6件のRuntimeWarning（refine.pyの0割）以外に
新しい警告はない。SHELXLの合成92入力＋COD調整外2構造の実走、単体1204件、
builder parityもこの全体試験に含む。追加5診断入力はこの成功数に含めていない。

## レビュー修正の最終状態

**合否は保留（未合格）**。指摘1〜8の受け渡し・拒否・見張り・検査器の修正は完了し、
指定試験はすべて通ったが、新たに露出した入力の既定残基・明示_0の5診断が未解決。
これを成功数から外しているため、全入力のSHELXL一致を満たしたとは主張しない。
オーケストレーターに、追加調査の範囲の確認を送った。返答はまだ受け取っていない。
仕様を変えず、未解決のまま完全合格としてマージしない。

| 修正後の検査 | 結果 | 記録 |
|---|---|---|
| 通常全体 | 2171 passed、18 skipped、512 deselected、2 xfailed、既存6 warnings | review-full.log |
| 単体全体 | 1204 passed | review-all-unit.log |
| 指定slow（名前解決＋regression） | 3 passed、100 deselected、58.11s | review-slow.log |
| CODのSHELXL比較 | 19 passed、62.78s | review-cod.log、cod-review/ |
| mainとのCOD精密化の直接比較 | 19構造×4成果物＝76/76一致 | review-parity.log |
| 両ソースへ渡した.ins/.hkl | 38/38ファイルのSHA-256一致 | snapshot-review-branch/input-parity.json |
| 名前解決の照合 | 既存52＋追加40合成入力、調整外4構造が一致 | review-verification.json、review-holdouts.log |
| 追加の既定残基/_0診断 | 5入力は未解決 | review-current.log |

COD19構造では、最終統計量・FVAR・su・RES・FCF・最終一覧がmainと変わらない。
追加合成入力の残基限定ADPでは、mainの全体選択を残基内へ直すためproxyは変わる。
残基0の受け渡しも、解決器が選んだ対をiotbxが失う不具合を直した。ただし入力言語の
_0と無接尾辞の未解決差は別問題であり、これが残るため全体は保留。

作成コミット: 5668aea（受け渡し・見張り）、d7dd886（iotbx対称接尾辞の順・検査器）、
2512f01（ADP被覆の範囲）、1f9138b（境界テストの残基指定）、ca0a825（照合表と全体試験）。
最後の結果記録もコミットし、すべてorigin/stage2/restraint-namesへpushする。

## 4本目: 既定残基・明示 `_0` と点検 R05〜R14（2026-10-26）

オーケストレーターの追加指示とD58により続行。以下は前節の保留を解く追加観測。
spec/plan/decisionsは変更しない。restraint/constraintの表記はD58に従う。

### 問A（仮説は3個）

`probe_restraint_names.py` の `scope_{before,inside}_{local,zero,mixed}` は、
残基0にC1/C2、残基3にC3/C4を置き、RESI 3の直前／中でDFIXを指定した。
`fourth-controls.log` に記録。SHELXLは鍵・`-t1`・2g・逐次実行。

| 仮説 | 対照と観測 | 判定 |
|---|---|---|
| A1 置かれたRESIの残基 | 中でもC3/C4は未一致、C1/C2は1対 | 反証 |
| A2 接尾辞なしは残基0 | 前・中ともC1/C2だけ1対、C3/C4とC3/C1は未一致 | 支持 |
| A3 現在残基、見つからなければ0 | 中のC3/C4と混在対も受理するはずだが拒否 | 反証 |

`scope_inside_dang` は残基0のC1/C2を1対、`scope_inside_sadi` は
残基0のC1/C2と明示C2_3を含む2距離（表示1本）。ともに現在残基3ではない。
追加 `scope_adp_{isor,simu,delu,rigu}_{zero,local}` も、RESI 3内でC1/C2を
12/6/1/3本、C3/C4を未一致とした（`fourth-adp-scope.log`）。
解決器の既定残基を0へ修正。命令のsource位置の現在残基はIRに引き続き保持する。
無原子ADPの全体選択は前回の観測どおりで、名前付きリストと区別する。

### 問B（仮説は3個、命令接尾辞も対照）

| 仮説 | 観測 | 判定 |
|---|---|---|
| B1 `_0` は常に絶対残基0で、必ず残る | 無接尾辞DFIXでは成立するが、DFIX_3では0の項目が消え、classでは残基3を選ぶ | 一般則として反証 |
| B2 `_0` は一律拒否 | 無接尾辞のC1_0/C2_0は受理・1対 | 反証 |
| B3 命令接尾辞により異なる処理 | 下表の対照で、数字付きの省略とclassの残基内解決を区別 | 支持（確認したDFIXの形だけ） |

ケースは同スクリプトの `zero_control_*`。最初の5入力は `fourth-controls.log`、
次の4入力は `fourth-zero-suffix.log`、最後の4入力は `fourth-zero-filter.log`。

| 入力（数値引数は省略） | SHELXLの結果 |
|---|---|
| DFIX C1_0 C2_0 / C1_0 C2 | どちらも残基0の1対 |
| DFIX C3_3 C1 / C3_3 C1_0 | どちらも残基3–0の同じ1対 |
| DFIX_3 C3 C4 | 残基3の1対 |
| DFIX_3 C3_0 C4_0 / C3 C4_0 | 残基0に無い名前として未一致 |
| DFIX_3 C3 XX | 未一致（通常の欠けた名前との対照） |
| DFIX_3 C1_0 C2_0 | 0本 |
| DFIX_3 C3 C4 C1_0 C2_0 | 残基3の1対だけ |
| DFIX_DOD C3 C4_0 | 残基3の1対 |
| DFIX_DOD C1_0 C2_0 / C3 C4 C1_0 C2_0 | ともに0本（残基3にC1/C2が無いため命令全体を飛ばす） |

解決規則: 無接尾辞では `_0` は絶対残基0。非ゼロの数字接尾辞を付けたDFIXでは
末尾にまとまった `_0` の名前が残基0に実在するか検査した後、その末尾の項目を除いて
隣接対を作る。先頭・途中の `_0` に一般化しない（下の5本目・再開の追加対照で訂正）。末尾の組も
観測した形だけに限る（下の「見直しの指摘 P2」）。class付きDFIXの
`_0` は展開先残基内の名前と扱い、未一致なら従来のclassと同じくその残基の命令全体を
飛ばす。他の命令、`*`、PART/EQIV/元素/範囲との組合せは未観測なのでエラーにした。
これを相対残基の一般則や内部の実装の推定とはしない。

保留の5入力: `current_distance_{before,middle,after}` はC3未一致、
`zero_cross` は数字付きDFIXの項目が1個になりodd entries、`zero_cross_class` は
残基3にC1が無く0本。解決器とSHELXLが一致する。

### R07と点検の再確認

`build._iotbx_restraints` で、各命令が実際に追加したproxyだけを調べる。
DELU/RIGUの両端のPARTが正で互いに異なるときだけunsupportedにする。
SIMU、片側PART 0、同じPART、負のPART、proxyを作らない離れた原子は止めない。
単体試験は3命令×5種類のPARTで、近い対と対を作れない配置の両方を確認した。

`probe_restraint_names_audit.py` は隣の `silent-audit` を読み取るだけで、入力の
SHA-256と保存済みSHELXL入力の実体・完了記録を照合し、当ブランチのbuilderと
`job.run`を実行する。SHELXLは新規に回さない。結果は `fourth-audit.log` と
`audit-verification.json`、製品の出力は `out/restraint-names/audit/`。
32入力は19件の固定EXPECTED・成分本数一致、10件の両者拒否、3件の意図した未対応エラー。
以下のADPの「同じ原子」は固定EXPECTEDとの照合であり、保存SHELXL表からの独立確認では
ない。保存表の組まで比べられる範囲は、末尾の5本目のP3で区別して記録する。

| ID | 点検入力 | SHELXL | 当ブランチ |
|---|---|---|---|
| R05 | isor_element/named、simu_element、delu_element、rigu_element | O6だけ、ISOR 6、他0 | 同じ原子・本数 |
| R06 | isor_residue/residue_named、isor_class、isor_star、star | 12/12/36/36/0 | 同じ原子・本数 |
| R07 | delu_part、rigu_part（対照simu_part、delu_atom） | 0/0（6/1） | D58の未対応エラー（対照は同じ組・本数） |
| R08 | delu_atom_sym | 0本 | 対称操作を失うiotbx経路なので未対応エラー（維持） |
| R09 | isor_cross_range/cross_explicit | 4原子、24本 | 同じ4原子、24本（既に修正済み） |
| R11 | eqiv_undefined/duplicate/forward | 未定義・再定義は拒否、後ろの定義は1対 | 同じ。EQIVをHKLF前の全入力から収集 |
| R12 | sadi_even/odd | 2距離の群1本／奇数拒否 | 同じ。解決の時点でも偶数検査 |
| R13 | range_reverse、range_chain、last、cross_range、isor_reverse | 命令に許されない範囲として拒否 | 展開前の文法検査で拒否 |
| R13対照 | isor_range、isor_last、isor_chain | 24/24/18 | 同じ原子・本数 |
| R14a/b | sym_res_first、sym_op_first | 両方拒否（UNKNOWN ELEMENT / WRONG NUMBER） | 両方BAD ATOM SELECTORで拒否 |

`range` と `isor_atom_sym` は点検の保存SHELXL入力が無いので上の32入力に数えない。
前向きSADIの拒否は前回の `distance_range_sadi` のSHELXL出力でも確認している。
R14の複合接尾辞は入力として拒否する。アダプターが内部でiotbxへ送る複合接尾辞は、
解決済みの参照の受け渡し専用で、利用者の入力を受理する意味ではない。

### specの追記案（作業者は編集しない）

§4.2:

> restraintの命令接尾辞が無い場合、名前の既定残基は、命令の置かれたRESIに
> 関係なく0とする（DFIX/DANG/SADIと名前付きADPで確認）。命令接尾辞の番号・class・
> `*`と、原子名の明示した非ゼロの残基番号は保持する。`*`の展開には残基0を含めない。
> 原子の無いADPの無接尾辞命令は
> 構造全体の非H/Dを選ぶ。明示 `_0` は無接尾辞なら残基0、非ゼロの数字付きDFIXなら観測した組（下の「見直しの指摘 P2」）だけ存在検査後に
> 末尾の項目を除く（先頭・途中は未対応エラー）、class付きDFIXなら展開先残基内で解決する。
> 未観測の組合せはエラーにする。
> DFIX/DANG/SADIの元素・範囲指定、SAME以外の後ろ向き範囲、奇数個の距離原子、
> 原子名の残基番号とEQIV番号の複合接尾辞は拒否する。EQIVは後ろの定義も参照できるが、
> 未定義の参照と番号の再定義は拒否する。

§5:

> 仮のiotbx経路で、DELU/RIGUが実際に生成したproxyに、異なる正のPARTの原子の組が
> 含まれる場合だけ、16-1/16-3で作り直すまで未対応として停止する。SIMUは対象外。
> ADPの明示対称参照は操作を失うため、引き続き未対応として停止する。

### 検証結果（再開後の最終結果を含む）

**合格**。調整外4構造とCOD19構造の精密化結果はmainと変わらず、R07の誤検出も無い。
保留5入力を含む合成132入力は同じ組・本数または同じ拒否。
点検32入力のうち、19件は固定EXPECTED・成分本数一致（保存表の組の確認範囲は末尾のP3）、10件は両者拒否、3件はD58等による
意図した未対応エラー（R07の2件とR08の1件）。未解決の差や、新たに持ち主の判断を
求める点は無い。specの更新案は上記（class付きDFIXのEQIVについては下記追記も参照）。

| 検証 | 最終結果 | ログ等（out/restraint-names/） |
|---|---|---|
| 通常全体（外部実行失敗後の再実行） | 2238 passed、18 skipped、1 xfailed、512 deselected、6 warnings、終了コード0 (1231.19s) | fifth-full-retry.log |
| 指定slow（restraint namesとregression） | 3 passed、140 deselected、終了コード0 (58.39s) | fifth-slow.log |
| 単体対象＋builder parity | 172 passed (11.68s) | fourth-targeted.log |
| 合成入力（保留5入力を含む） | 132/132一致 | fourth-verification.log |
| 点検入力の組・本数・拒否とjob.run | 32/32が上記の扱いどおり | fourth-audit.log、audit-verification.json |
| 調整外4構造の距離対・ADP選択 | 前回と一致、ADP選択104/80原子、R07の誤停止なし | fourth-holdouts.log |
| 調整外4構造のmainとの10サイクル比較 | 16/16成果物一致、入力8/8ファイルのSHA-256一致 | fifth-holdout-parity.log、snapshot-fourth-holdout-branch/{parity,input-parity}.json |
| COD19構造のSHELXL比較 | 19 passed (63.85s) | fourth-cod.log |
| COD19構造のmainとの10サイクル比較 | 76/76成果物一致、入力38/38ファイルのSHA-256一致 | fourth-parity.log、snapshot-fourth-branch/{parity,input-parity}.json |

通常全体の初回はSHELXLの出力が無い1件で終了コード1になったが、同じ試験の単独
再実行と通常全体の再実行はともに成功した（詳細は末尾）。試験・製品を変更して
通したものではない。strict XPASSは解消している。6 warningsは前回と同じ数値警告。
この再開で変更したのは本findingsだけ。spec・plan・decisionsは変更していない。

### `*`の追加対照とR14の受理側対照

通常全体の途中、点検の `star`（RESIの無いDFIX_*）を追加照合すると、SHELXL 0本に
対してブランチが残基0に1対を作った。通常全体を中断し（製品の試験失敗は未検出）、
R06の同じ展開経路として対照を追加した。仮説は「0も含む」「非ゼロ残基だけ」
「名前付きと原子省略で違う」の3個。`scope_star_{zero,local,implicit,empty}` は
残基0と3の混在入力のDFIX_* C1 C2 → 0本、C3 C4 → 1本、ISOR_* → 残基3の4原子・24本、
RESIの無いISOR_* → 0本。後2仮説のうち「非ゼロ残基だけ」を支持し、他は反証。
`fourth-star.log`。restraintの `*` 展開から0を外し、HFIX/ANISなどが使う
`insfile.residues_of` 自体は変えない。上の点検表にも `star` を加えた。

`scope_eqiv_3` は `DFIX_3 9 .0001 C3 C4_$1` を受理し1対。一方、
`scope_eqiv_dod` は同じ入力のclass指定を `BAD DFIX_DOD C4_$1` で拒否した。
数字付き命令のEQIVは受け付けたまま、class付きDFIXのEQIV参照は未対応エラーにした。
`fourth-eqiv-scope.log` と `fourth-verification.log`。
SHELXLが.lstへ印字する複合ラベルは、入力の複合接尾辞と区別し、照合器の
`listing_label=True` の場合だけ読める。製品の利用者の入力には使わない。

修正後、全132合成入力（旧92＋保留5＋新35）が同じ組・本数または同じ拒否。
点検32入力は `job.run` の完了／空の.resによる停止まで確認した。
単体対象＋builder parityは **172 passed (11.68s)**。
§4.2/§5には、class付きDFIXの明示EQIV参照を、受理の確認ができるまでエラーにする
ことも追記する。これ以外の新たな持ち主の判断は求めていない。

### 通常全体のstrict XPASS

最初の実装後の通常全体は **2237 passed、18 skipped、1 xfailed、strict XPASS 1件、
6 warnings (1580.94s)**。`fourth-full.log`。製品の試験失敗は無く、
`test_a_dfix_for_a_residue_before_its_atoms_stops_as_shelxl` の旧xfailが成功したため
終了コード1になった。この入力は `RESI 1; DFIX C1 C2` で残基0に原子が無い。
従来のxfail理由は「その位置では後の原子を探さない」と解釈していたが、問Aの対照で
既定残基0の問題と分かった。xfailを外して試験名・説明を直し、未一致・空の.res・
古い.fcfの保持を両者に明示的に検査する。再実行は完了し、上の「検証結果」に記録した。

### 再開後の調整外4構造の比較（2026-10-26）

f5f3b59から再開。main 9e761d4の製品コードは、保存したmain-sourceの元の
2430080から変更が無いことを `git diff 2430080 main -- src` で確認した。
main側を同一入力から10サイクル再実行し、調整外のCOD 1569231・1569852、
CCDC 2333601・2506278で **16/16成果物が一致、入力8/8ファイルのSHA-256も一致**。
最終統計量・FVAR・su（state.json）、RES、FCF、最終一覧を比較し、RESの作成時刻
だけを除いた。R07による誤停止も無い。

```sh
PYTHONPATH=out/restraint-names/main-source/src ~/claude/takanawa/env/bin/python scripts/dev/probe_restraint_names_parity.py out/restraint-names/holdout-fourth-inputs out/restraint-names/snapshot-fourth-holdout-main
PYTHONPATH=src ~/claude/takanawa/env/bin/python scripts/dev/probe_restraint_names_parity.py out/restraint-names/snapshot-fourth-holdout-branch out/restraint-names/snapshot-fourth-holdout-main --compare
```

再実行ログは `fifth-holdout-snapshot-main.log` と `fifth-holdout-parity.log`。
照合のJSONは `snapshot-fourth-holdout-branch/{parity,input-parity}.json`。
前のCOD19構造の結果も `fourth-cod.log` の **19 passed (63.85s)**、
`fourth-parity.log` の **76/76成果物一致** と
`snapshot-fourth-branch/input-parity.json` の **入力38/38ファイル一致**を確認した。
この記録を05abfc8でコミットしてから、通常全体と指定slowを再実行した。
保存したmain-sourceの追跡対象38ファイルも、2430080の各ファイルとバイト単位で
一致することを確認した。

### 再開後の通常全体の実行と外部実行失敗

`fifth-full.log` は **2237 passed、18 skipped、1 xfailed、1 failed、
512 deselected、6 warnings (1853.07s)**、終了コード1。
失敗は `test_two_acceptors[2.1-1.9]` がSHELXLの `x.lst` を読もうとして起こした
FileNotFoundErrorだけ。実行先のSHELXL側には `.lst` が無く、`.res` は実行前の
`old\n`、`.fcf` も実行前のままだった。数値を比較する前の外部実行失敗で、
この記録からVMや起動スクリプト側の詳しい原因までは特定できない。
同じ試験を変更なしで単独再実行すると **1 passed (2.87s)**、終了コード0。
`fifth-hydroxyl-retry.log`。失敗をskipやxfailへ変更していない。
通常のrestraint namesの134件と、書き直した旧xfailはすべて成功し、strict XPASSは無い。
通常全体で終了コード0になることも確かめるため、この記録を247b517でコミット後に
もう一度通常全体を実行し、続いて指定slowを実行した。

通常全体の再実行は **2238 passed、18 skipped、1 xfailed、512 deselected、
6 warnings (1231.19s)**、終了コード0。`fifth-full-retry.log`。
前のSHELXLの外部実行失敗は再発せず、strict XPASSも無い。6 warningsは前回と同じ
不正な原子行の停止順序の試験で出る `refine.py` の数値警告。
実行コマンドは `SHELXL_MEM=2g PYTHONPATH=src ~/claude/takanawa/env/bin/python -m pytest -q -p no:cacheprovider`。

指定slowは **3 passed、140 deselected (58.39s)**、終了コード0。
`fifth-slow.log`。対象は調整外4構造の組・ADP選択のSHELXL比較1件と、
CCDC2構造のrestraint対象を固定した1サイクルの回帰2件。
bb87ed7をコミット・pushしてから、次のコマンドを実行した。

```sh
SHELXL_MEM=2g PYTHONPATH=src ~/claude/takanawa/env/bin/python -m pytest -q -p no:cacheprovider -m slow tests/shelxl/test_restraint_names.py tests/regression
```


## 5本目のWIPからの再開: 数の位置と `_0` の規則を限定（2026-10-26）

`b3fef2f`（mainのstep 13-0c取り込み）の後、`3d2206d` と `a90e581` に
残っていた変更から再開した。WIPは置き換えず、その上に修正を積む。
参照した保存ログは `sixth-controls.log`、`sixth-chiv.log`、`sixth-sump.log`。
後2本の修正済み入力と出力も、`run_case --reuse` の入力・ハッシュ・完了検査を
通して再照合した。古い `sixth-verification.log` は入力変更途中の失敗記録であり、
最終の照合結果として使わない。再開後の結果は `seventh-*` を正とする。

### P1: 数を位置によらず分けて受け渡す

`read_instructions` は全引数を走査し、数は元の順序で `numbers` に、原子指定は
`tokens` に分ける。`build._iotbx_restraint_lines` は先頭の語を切り取らず、
解決した `numbers` と原子参照だけを渡す。残基0・classのDFIX/DANGについて、
前・間・後ろの全配置で同じ原子対・目標1.6・sigma .0001のproxyを確認した。
classの命令が黙って0本になる経路を回帰試験で捕まえる。

仮説は命令ごとにH1「位置によらず同じ値」、H2「拒否」、H3「別の読み方」の3個。
`probe_restraint_names.py` の `numeric_<命令>_{first,middle,last}` と
`numeric_{dfix,dang}_class_{first,middle,last}`、計45入力。

| 命令 | 観測（前・間・後ろで共通） | 仮説 |
|---|---|---|
| DFIX / DANG | C1–C2、目標1.6、sigma .0001。classでは2残基に各1対 | H1支持、H2/H3反証 |
| SADI | C1–C2とC3–C4の距離群、sigma .0001 | H1支持、H2/H3反証 |
| FLAT | C1/C2/C3/C4、1本、sigma .0001 | H1支持、H2/H3反証 |
| CHIV | C3を中心にC2/C4/C5、目標8、sigma .0001、1本 | H1支持、H2/H3反証 |
| SIMU | C1–C2の6成分、表示sigma .0002 | H1支持、H2/H3反証 |
| DELU | C1–C2、1本、表示sigma .0010 | H1支持、H2/H3反証 |
| RIGU | C1–C2のzz/xz/yz、表示sigma .0017/.0030/.0053 | H1支持、H2/H3反証 |
| ISOR | C1/C2の各6成分、表示sigma .0002/.0001 | H1支持、H2/H3反証 |
| SAME | 後続C1/C2/C3と指定C4/C5/C6、3距離群、sigma .0001/.0001/.0002 | H1支持、H2/H3反証 |
| BUMP / XNPD / SUMP | 原子名付きは全配置で ATOM NAMES NOT ALLOWED | H2支持、H1/H3反証 |

CHIVの最初のC2は結合が2本で命令が無視されたため、採否の根拠にしない。
3結合のC3へ替えた保存出力では有効な表が出る。CHIVの原子が1個なので「間」と
「後ろ」の入力は同じ。数を前後に置く2つの異なる入力を比較した。
SUMPの最初の失敗記録では、中間表現にSUMP命令が無い入力を照合していた。FVARとSUMPのある
修正済み入力を検査し、原子名付きの3形すべての拒否を確認した。
再開後の `seventh-chiv-sump.log` は6件一致。
数だけのSUMP/BUMP/XNPDの中間表現・将来段階の扱いは維持する。

### P2: 非末尾 `_0` を推測して組み直さない

仮説はH1「各 `_0` を除く」、H2「最初の `_0` で打ち切る」、H3「拒否」の3個。
`zero_position_*` の4入力（数値はすべて2.1 .0001）の結果:

| 入力の原子列（DFIX_3） | SHELXL | H1/H2/H3 |
|---|---|---|
| C1_0 C3 C4 | WRONG NUMBER OF ATOM NAMES | H1/H2反証、H3と整合 |
| C3 C1_0 C4 C2_0 | ODD NUMBER OF ENTRIES | H1反証、H2/H3と整合 |
| C1_0 C2_0 C3 C4 | C3_3–C4_3の1対 | H2/H3反証、H1と整合 |
| C1_0 XX | XX未一致で拒否 | H2反証、欠けた名前も検査する |

4入力を一律に説明する仮説は無い。先頭・途中の `_0` に新しい規則は導入せず、
4入力とも `Non-trailing _0 in numeric DFIX is not supported` で止める。
SHELXLが受理する `middle_pair` も未対応であり、「同じ拒否」とは数えない。
末尾にまとまる形のうち観測した組（(非ゼロ, `_0`) = (2,2)、(0,2)、(1,1)）だけ、残基0で存在を
検査して末尾の項目を除く。`zero_cross`（(1,1)）は対が奇数になるため ODD NUMBER OF ENTRIES。
総数が奇数の `_0` を含む形は、下の「見直しの指摘 P2」のとおり WRONG NUMBER OF ATOM NAMES。
class等の既存の限定も維持する。
`seventh-verification.log` / `verification-synthetic.json` は旧132＋追加49＝181件中、
177件一致・4件はこの意図した未対応（guarded）を別に記録する。

### P3: 点検の原子の組を保存表とも照合

`probe_restraint_names_audit.py` は従来の入力ハッシュ・本数・固定EXPECTEDとの比較に
加え、保存 `.lst` の表に出たラベルを独立に原子番号へ戻し、製品proxyと比較する。
`eqiv_forward`（DFIX、恒等EQIV）と `sadi_even`（SADI）は全表の組が一致。
原子のすり替えを同数で通さない単体試験も追加した。

残る成功17入力のADP/0本のケースは、保存表に原子の行が無い。本数と固定EXPECTEDの
製品選択は比較できるが、SHELXLの原子選択そのものを確認できたとは主張しない。
JSONに `no printed identities` を記録する。点検全体の結果は19件一致、10件拒否、
3件は従来どおりR07/R08の未対応。`seventh-audit.log` と `audit-verification.json`。
調整外構造のADP選択は、以前と同じく命令をISORに置き換えた表で別に検証する。

### specの追記案（§4.2、§5）

§4.2の既定残基・EQIV等の4本目の案に加え、次を記す:

> DFIX/DANG/SADI/FLAT/CHIV/SIMU/DELU/RIGU/ISOR/SAMEの数値引数は、原子名の
> 前・間・後ろの位置によらず、数だけを元の順に取り出して解釈する。
> 非ゼロの数字接尾辞付きDFIXの明示 `_0` は、項目の総数が偶数で、`_0` 以外の項目数と
> 末尾の `_0` の項目数の組が (2,2) か (0,2) の形だけ、残基0の名前の存在を検査してから
> 末尾の `_0` の項目を除く（(2,2) は1対、(0,2) は0本）。(1,1) は ODD NUMBER OF ENTRIES、
> 総数が奇数の `_0` を含む形は WRONG NUMBER OF ATOM NAMES、他の組は未対応エラーにする。
> 先頭・途中の `_0` は未対応エラーにする。

§5には4本目のR07/R08等の案に加え、次を記す:

> BUMP/XNPD/SUMPは数値だけの命令であり、原子名付きはshelxlと同じく拒否する。

仕様・段階・許容を変える提案は無く、新たに持ち主の判断を求める点は無い。
`spec.md`、`plan.md`、`decisions.md` は編集しない。

### 最終試験

対象単体とbuilder parity: **216 passed (11.56s)**、`seventh-targeted.log`。
通常全体は **2572 passed、18 skipped、1 xfailed、512 deselected、6 warnings
(1283.81s)**、終了コード0。`seventh-full.log`。6 warningsは前回と同じ
不正な原子行の停止順序の試験の数値警告。外部SHELXLの起動失敗もstrict XPASSも無い。

mainは今回の取り込み元 `aaf4465` を `main-source-seventh/src` に保存し、追跡対象38
ファイルをgitの各blobとバイト比較した。10サイクルを同一入力から両者で再実行し、
COD19構造の76/76成果物、調整外4構造の16/16成果物が完全一致した。
統計量・FVAR・suのstate.json、RES、FCF、最終一覧を比べ、RESの作成時刻だけ除く。
入力もCOD38/38ファイル、調整外8/8ファイルのSHA-256が一致。
`seventh-{snapshot-main,snapshot-branch,parity}.log`、
`seventh-holdout-{snapshot-main,snapshot-branch,parity}.log`、
`snapshot-seventh-{branch,holdout-branch}/{parity,input-parity}.json`。

調整外4構造の距離対とADP選択も入力・出力のハッシュを確認して再照合し、一致。
ADP選択は2506278の6命令104原子、2333601の15命令80原子（命令間の重複を含む）。
`seventh-holdouts.log` と `verification-deposited.json`。
COD35構造とCCDC2構造の元のRESをbuilderと解決器へ通し、新しいエラー、proxyの
見張り、異なる正のPARTの見張りで止まるものは0。
`seventh-deposited-guards.{log,json}`。ACTAのある元RESの精密化を許した意味ではない。

実行コマンド（このworktreeの中、Pythonはメインのenv）:

```sh
SHELXL_MEM=2g PYTHONPATH=src ~/claude/takanawa/env/bin/python -m pytest -q -p no:cacheprovider
SHELXL_MEM=2g PYTHONPATH=src ~/claude/takanawa/env/bin/python scripts/dev/probe_restraint_names.py --reuse --verify
PYTHONPATH=src ~/claude/takanawa/env/bin/python scripts/dev/probe_restraint_names_audit.py
SHELXL_MEM=2g PYTHONPATH=src ~/claude/takanawa/env/bin/python scripts/dev/probe_restraint_names.py --deposited --reuse
PYTHONPATH=out/restraint-names/main-source-seventh/src ~/claude/takanawa/env/bin/python scripts/dev/probe_restraint_names_parity.py out/restraint-names/cod-fourth out/restraint-names/snapshot-seventh-main
PYTHONPATH=src ~/claude/takanawa/env/bin/python scripts/dev/probe_restraint_names_parity.py out/restraint-names/cod-fourth out/restraint-names/snapshot-seventh-branch
PYTHONPATH=src ~/claude/takanawa/env/bin/python scripts/dev/probe_restraint_names_parity.py out/restraint-names/snapshot-seventh-branch out/restraint-names/snapshot-seventh-main --compare
```

調整外parityは同じ3コマンドで入力を `holdout-fourth-inputs`、出力を
`snapshot-seventh-holdout-{main,branch}` に替えて実行した。
`dd961a7` をコミット・push後に指定slowとCODのSHELXL照合を逐次で実行した。

| 検証 | 結果 | ログ（out/restraint-names/） |
|---|---|---|
| 通常全体 | 2572 passed、18 skipped、1 xfailed、512 deselected、6 warnings、終了コード0 (1283.81s) | seventh-full.log |
| 指定slow | 3 passed、189 deselected、終了コード0 (58.40s) | seventh-slow.log |
| 対象単体＋builder parity | 216 passed (11.56s) | seventh-targeted.log |
| 合成181入力（旧132＋追加49） | 177一致、非末尾 `_0` の4入力だけ意図した未対応エラー | seventh-verification.log |
| 点検32入力 | 19件の本数・固定EXPECTED一致、10件拒否、従来の3件未対応。保存表の組の一致はDFIX/SADIの2件だけ | seventh-audit.log |
| 調整外4構造の距離対・ADP選択 | 全件一致、ADPは104/80原子 | seventh-holdouts.log |
| COD35＋CCDC2の元RES | 新しいエラー・見張りによる停止0 | seventh-deposited-guards.log |
| COD19構造のSHELXL比較 | 19 passed、終了コード0 (63.95s) | seventh-cod.log |
| COD19構造のmainとのparity | 76/76成果物・入力38/38ファイル一致 | seventh-parity.log |
| 調整外4構造のmainとのparity | 16/16成果物・入力8/8ファイル一致 | seventh-holdout-parity.log |

```sh
SHELXL_MEM=2g PYTHONPATH=src ~/claude/takanawa/env/bin/python -m pytest -q -p no:cacheprovider -m slow tests/shelxl/test_restraint_names.py tests/regression
SHELXL_MEM=2g PYTHONPATH=src ~/claude/takanawa/env/bin/python -m pytest -q -p no:cacheprovider -m slow tests/shelxl/test_cod.py --basetemp out/restraint-names/cod-seventh
```

**合格**。P1〜P3を修正・検証し、精密化結果はmain `aaf4465` と変わらない。
非末尾 `_0` はSHELXLと同じ規則を確定できなかったため、指示された範囲の限定として
4入力とも明示的に停止する。うちSHELXLが受理する1入力も未対応であり、完全な構文互換を
主張しない。旧132入力・調整外4構造・点検入力で新たな誤停止は無い。
レビュー必須の指摘に未解決の実装問題は無く、新たな持ち主の判断も求めていない。
WIP `a90e581` は残したまま、その上の `68f959c` に修正、`dd961a7` に全体とparityの
結果を記録してpushした。最終の本記録も追加コミットでpushする。

## 見直しの指摘 P2: 末尾 `_0` の組を観測した形に限定（2026-10-26）

Codexの見直しの指摘（P2）: 残基3にC3・C4、残基0にC1・C2があるとき、
`DFIX_3 2.1 .0001 C3 C4 C1_0` は1対になり、`DFIX_3 2.1 .0001 C1_0` はエラーにならず
命令ごと消えていた。どちらも観測していない形だった。

### 観測（新しい3入力）

仮説は2個。H1「末尾の `_0` を数によらず除く」（奇数の総数も通る）、H2「`_0` を含む総数が
奇数なら WRONG NUMBER OF ATOM NAMES、偶数なら `_0` 以外の数の偶奇で判定」。
入力は `probe_restraint_names.py` の `zero_control_trailing_one`、`zero_control_only_one`、
`zero_control_trailing_three`（残基3にC3・C4、残基0にC1・C2、数値は 2.1 .0001）。

| 入力（DFIX_3 の後） | （`_0` 以外, 末尾の `_0`）の数 | SHELXL | 判定 |
|---|---|---|---|
| C3 C4 C1_0 | (2, 1) | WRONG NUMBER OF ATOM NAMES | H1反証、H2と整合 |
| C1_0 | (0, 1) | WRONG NUMBER OF ATOM NAMES | H1反証、H2と整合 |
| C3 C4 C1_0 C2_0 C1_0 | (2, 3) | WRONG NUMBER OF ATOM NAMES | H1反証、H2と整合 |

既存の観測と合わせると、`_0` を含む総数が奇数の4入力（先頭の `C1_0 C3 C4` を含む）はすべて
WRONG NUMBER OF ATOM NAMES。既存の (2,2) → 1対、(0,2) → 0本、(1,1) → ODD NUMBER OF ENTRIES は
変わらない。偶数の組として観測したのは (2,2)、(0,2)、(1,1) だけ。3入力とも総数が奇数なので、
偶数で末尾の `_0` が3個以上の形（(2,4) など）は観測していない。

### 解決の規則（修正後）

- `_0` を含む数字付きDFIXで総数が奇数なら `WRONG NUMBER OF ATOM NAMES`（SHELXLと同文）。
- 観測した組だけを通す: (2,2) は残基0の名前を検査して末尾2項目を除き1対、(0,2) は0本、
  (1,1) は `ODD NUMBER OF ENTRIES FOR DFIX_3`。
- 他の偶数の組（(2,4)、(4,2)、(0,4)、(1,3)、(3,1) など）は
  `Unverified _0 placement in numeric DFIX is not supported`。
- 先頭・途中の `_0` は従来どおり `Non-trailing _0 in numeric DFIX is not supported`。
- `_0` を含まない奇数の総数は従来どおり `ODD NUMBER OF ENTRIES`。今回は観測していないので変えない。

`resolve` は `ZERO_TAIL_SHAPES = {(0,2), (2,2), (1,1)}` と総数の偶奇で判定する。残基0の名前の
存在は従来どおり `_select` が検査する（形の検査の後）。

### 数の順（アダプターの回帰試験）

`DFIX C1 1.6D0 C2 +1E-4` のような指数の表記と符号の付いた数は、原子名の位置によらず数として
分けて iotbx へ渡る。`test_restraint_adapter.py` の
`test_exponent_and_signed_numbers_are_numbers_at_any_position`（4配置）で確かめた。
数は元の順に読み、先が目標距離、後が sigma になる（`C1 C2 +1E-4 1.6D0` は目標 0.0001）。
試験は目標を先に置く形だけを使う。

### 試験

- 単体: `tests/unit/test_restraint_resolution.py` に10件（観測した組の受理と拒否、未観測の組の拒否、
  残基0の名前の検査）、`test_restraint_adapter.py` に4件。両ファイルは 221 passed (0.77 s)。
- `probe_restraint_names.py --reuse --verify`: 184入力のうち180件が一致、4件は意図した非末尾の
  未対応（guarded）。`out/restraint-names/eighth-verification.log`。
- 通常全体: 1回の実行が10分の上限を超えるため、次の6区切りに分けて前景で実行した。
  合計は 2589 passed、18 skipped、1 xfailed、512 deselected（収集 2608件と一致）。
  ログは `out/restraint-names/eighth-full-{A,B1,B2,C,D,E}.log`。

| 区切り | 結果 |
|---|---|
| `tests/shelxl/test_restraint_names.py` | 186 passed、1 deselected（198.61 s） |
| `tests/shelxl/test_hfix.py` | 265 passed、8 skipped（324.88 s） |
| `tests/shelxl/test_anis.py`、`test_hfix_cod.py`、`test_hydroxyl_compare.py` | 218 passed、18 deselected（262.28 s） |
| `tests/shelxl` の残り19ファイル | 333 passed、10 skipped、1 xfailed、258 deselected、6 warnings（445.55 s） |
| `tests/unit` | 1496 passed（26.28 s） |
| `tests/regression` と `tests/test_*.py` の8ファイル | 91 passed、2 deselected（25.22 s） |

- 指定slow: `-m slow tests/shelxl/test_restraint_names.py` は 1 passed、186 deselected（40.28 s）。
  `out/restraint-names/eighth-slow.log`。
- COD19構造: main aaf4465 から作った `snapshot-seventh-main` と比べ、76/76成果物・38/38入力が一致。
  `out/restraint-names/eighth-cod-parity.log`。
- 調整外4構造（CCDC 2333601・2506278、COD 1569231・1569852）: 同じく16/16成果物・8/8入力が一致。
  `out/restraint-names/eighth-holdout-parity.log`。

実行コマンド（このworktreeの中、Pythonはメインのenv）:

```sh
SHELXL_MEM=2g PYTHONPATH=src ~/claude/takanawa/env/bin/python scripts/dev/probe_restraint_names.py zero_control_trailing_one zero_control_only_one zero_control_trailing_three
SHELXL_MEM=2g PYTHONPATH=src ~/claude/takanawa/env/bin/python scripts/dev/probe_restraint_names.py --reuse --verify
# 通常全体: 上の表の区切りごとに、-m pytest -q -p no:cacheprovider <区切り> を前景で実行する
SHELXL_MEM=2g PYTHONPATH=src ~/claude/takanawa/env/bin/python -m pytest -q -p no:cacheprovider -m slow tests/shelxl/test_restraint_names.py
PYTHONPATH=src ~/claude/takanawa/env/bin/python scripts/dev/probe_restraint_names_parity.py out/restraint-names/cod-fourth out/restraint-names/snapshot-eighth-branch
PYTHONPATH=src ~/claude/takanawa/env/bin/python scripts/dev/probe_restraint_names_parity.py out/restraint-names/snapshot-eighth-branch out/restraint-names/snapshot-seventh-main --compare
PYTHONPATH=src ~/claude/takanawa/env/bin/python scripts/dev/probe_restraint_names_parity.py out/restraint-names/holdout-fourth-inputs out/restraint-names/snapshot-eighth-holdout-branch
PYTHONPATH=src ~/claude/takanawa/env/bin/python scripts/dev/probe_restraint_names_parity.py out/restraint-names/snapshot-eighth-holdout-branch out/restraint-names/snapshot-seventh-holdout-main --compare
```

### specの追記案（§4.2の `_0` の文を改める）

> 非ゼロの数字接尾辞付きDFIXの明示 `_0` は、項目の総数が偶数で、`_0` 以外の項目数と末尾の `_0` の項目数の組が (2,2) か (0,2) の形だけ、残基0の名前の存在を検査してから末尾の `_0` の項目を除く（(2,2) は1対、(0,2) は0本）。(1,1) は ODD NUMBER OF ENTRIES、総数が奇数の `_0` を含む形は WRONG NUMBER OF ATOM NAMES、他の組は未対応エラーにする。先頭・途中の `_0` は未対応エラーにする。

これは5本目の§4.2の文（末尾にまとまる形だけ）を狭める。spec への反映はオーケストレーター側で行う。
`spec.md`、`plan.md`、`decisions.md` は編集しない。

### 合格

**合格**。観測は3入力。残る規則は観測した組と奇数の総数に限り、未観測の偶数の組は未対応エラーにする。
精密化結果は main aaf4465 と変わらない（COD19、調整外4構造。参照は `snapshot-seventh-main` と `snapshot-seventh-holdout-main`）。
新たに持ち主の判断を求める点は無い。ただし `_0` の文は前の案より狭くなったので、spec の反映時に伝える。

コミット: 447c988（観測の入力の追加）、be84b5b（規則と試験）、この節を含む記録のコミット。

## 受け付けて警告する形（2026-12-27、issue #11、D-163 と D-167 の 1）

COD 1564731（Pbca）を元にした小さい入力を SHELXL 2025/1 で回し（L.S. 1〜10）、restraint の本数、`.lst` の表、座標、画面の警告を比べた（入力と結果は git の外の `out/names/`）。公開 CIF の 1545758（SIMU の無い原子名）と 1568967（SADI の同じ原子の組）の値は SHELXL 2014/7 のもので、2025/1 はどちらの形でも止まる。無い名前と同じ原子の組は「受け付けて警告」ではなく、止まる形だった。

### SHELXL が止まる形（takanawa も止まる）

- class・`*` の無い行の、無い原子名（DFIX、DANG、SADI、FLAT、CHIV、DELU、SIMU、RIGU、ISOR。範囲の端、残基番号つき、EQIV つきも）。
- 組の 2 つが同じ原子: `DUPLICATE ATOMS C1 IN SADI INSTRUCTION`（DANG は `IN DFIX`、対称像は `C1_$2`、PART は `C2DA^a`）。`C1 C1_$1`（$1 が恒等）は重複と言わない。自分の対称像との組は正しい形。
- 名前の無い DFIX・DANG: `WRONG NUMBER OF ATOM NAMES`。
- 接尾辞 `_0` の行の、残基番号を書かない名前: `No match for … in DFIX_0`（SAME は `CANNOT RESOLVE SAME_0`）。残基 0 に原子があっても同じ。EADP、EXYZ も同じ。残基番号を書いた名前は働く。
- DFIX の `_0` の行に `_0` の名前が 1 つだけ: `WRONG NUMBER OF ATOM NAMES`。
- SFAC に無い元素の `$El`: `UNKNOWN ELEMENT`。
- CHIV の `$El`（class・`*`、残基番号つきも）: `$C NOT ALLOWED HERE`。無い名前より先。SFAC に無い元素は `UNKNOWN ELEMENT`。
- 名前の数が奇数の行。DFIX、DANG はどの接尾辞でも `WRONG NUMBER OF ATOM NAMES`（無い名前より先）。class・`*` の SADI は `BAD SADI_LIG`（無い名前より先、存在しない class も）。ほかの SADI は、無い名前があれば `No match`、無ければ `ODD NUMBER OF ENTRIES`。`$El` はこれらより先に `NOT ALLOWED HERE`。
- class の残基がある行の `SADI_LIG C1 C1`: `DUPLICATE ATOMS C1_1`。
- `LAST` だけの指定: `INCORRECT USE OF > OR < SYMBOLS`。takanawa は受け付ける（この作業の対象外）。

### SHELXL が黙って通す形

| 形 | SHELXL の扱い |
|---|---|
| class・`*` の行で、ある残基に名前が無い | DFIX、DANG、FLAT、DELU、SIMU、RIGU、ISOR はその残基を丸ごと飛ばす。SADI はその名前を含む組だけ、CHIV はその名前だけ飛ばす |
| class・`*` の行の `$El`（残基番号つきも） | その行は何もしない（同じ行の名前も） |
| DELU、SIMU、RIGU、ISOR の名前なし | 接尾辞なしと `_0` は全原子。`_n` は残基 n、残基 n に H と D の他の原子が無ければ全原子。class・`*` はその残基 |
| 上の 4 命令の `$El` | 接尾辞なしは全残基、数字の接尾辞は残基 0。残基番号を書けばその残基。原子が 1 つも当たらず他に名前も無ければ、名前なしと同じ（全原子） |
| CHIV の名前なし | 0 本 |
| `_0` の行の `_0` の名前 | 落とす（DFIX・SADI は 0 本、SIMU・ISOR は全原子） |
| 同じ組の重なり | DFIX、DANG、FLAT、CHIV は回数分。SIMU、ISOR、RIGU、DELU は 1 回（σ は小さい方）。SADI は σ が同じときだけ 1 回（σ が違えば別の群で、それぞれ数える） |
| class・`*` の行の、残基番号を書いた名前（`_0` も） | 番号を使わず、展開している残基の原子にする。SAME は使う（下の節） |

### takanawa の警告

`restraint_warnings.py`。入力の 1 行に 1 つまで、同じ文の行は行番号をまとめる。画面と `.lst` に ` ** Warning: … (line N) **`。

- class・`*` の行で飛ばした残基・組・名前（名前を挙げる。PART の `^a` は書いたとおり）。無い class。
- class・`*` の行の、使わない残基番号（`the residue number of C1_1 is not used on a line with a class or *, as by SHELXL`。EADP、EXYZ、BIND、FREE、CONF、RTAB、MPLA、HTAB の行も。class の残基が 1 つでその番号なら言わない）。番号を使わないとどの残基にも 2 原子が無い EADP、EXYZ には、何も constrain しないことを足す（`EADP_LIG C1_1 C1_2` は SHELXL もパラメータの数が行なしと同じ）。
- 番号を書いた class・`*` の行が `DUPLICATE ATOMS` で止まるときは、SHELXL と同じ文のあとに、番号は使われないという 1 行（`DFIX_LIG 1.5 C1_1 C1_2`。0.5.0 は 2 残基の原子を restrain した）。
- class・`*` の行の CONN（上の節。`connectivity.py` が出す）。
- DFIX、DANG、SADI の、PART が違って組にならない 2 名（一部だけでも）。
- 原子が等方なので何もしない DELU、RIGU、ISOR（理由を付ける）。
- 何も restraint しない行（1 組の SADI、原子 3 個の FLAT、組の無い DELU・RIGU・SIMU など）。
- 全原子に掛かった `_n` の行、原子の無い `$El`。
- 同じ行が 2 つ、DFIX・DANG の同じ組、SADI の 1 行の中の同じ組、CHIV の同じ中心、同じ FLAT の面。
- 名前なしの SIMU は警告でなく 1 行: ` SIMU without atom names (line N): K pairs of M atoms restrained`（組が無ければ警告）。

### 警告と解決の分担

飛ばした残基・名前・組は `Resolver.expand` が `ResolvedInstruction` に記録し（`left_out`、`lacking`、`elements_without_atoms`、`as_without_names`、`all_residues`、`unpaired`）、警告はそれを読むだけにする。`Resolver.resolve` は `left_out` でないものを返す。警告の側で名前を引き直すと、解決が見ない名前（`SIMU_LIG C9 C1_5` の `C1_5`、`DFIX_LIG 1.5 C1 C2_+` の `C2_+`）で止まる。

### SIMU が名前で指した H 原子

SHELXL は、名前、`$H`、範囲の始点で指した H と D を SIMU に入れる。範囲の終点の H は入れない（`SIMU C4 > H1` は H1 を含まない。SAME と同じ）。名前の無い SIMU は H を入れない。COD 1564731（riding の H、U を自由にした形も）で、本数と座標・U が一致した（差は最後の桁）。対称心と 2 回軸の特殊位置の C と、そのそばの等方の H を含む合成の入力も一致した（特殊位置の確認は、等方の H を除いた原子で行う）。`.lst` の restraint の表は、H があると行の順が SHELXL と違うことがある（`SIMU restraint table order may differ` の警告が出る）。

### class・`*` の行の残基番号

class か `*` の接尾辞がある行で、原子名に書いた残基番号（`C1_1`、無い番号の `C1_7`、`_0`、範囲の端の番号）は、SHELXL では下の「使わない」命令では使われない。名前は、行を展開している残基の原子になる。番号の接尾辞の行と接尾辞なしの行では、どの命令も書いた番号に従う（無ければ `No match`）。この文書の前の方と spec の「明示した番号はその残基」「class の行でも無ければエラー」は、class・`*` の行については誤りで、番号が違いを作る入力を SHELXL で比べていなかった（0.5.0 は番号に従い、黙って別の原子を restrain していた）。

調べ方（`out/names/c/`、`out/names/d/`、git の外）: class LIG の残基 3 個（各 C1〜C5、O1）と残基 0 の C1 の合成の入力で、番号を書いた行と書かない行の restraint の表（`Summary of restraints`）、`.res`、結合表、幾何の表を比べた。`*` の行でも、「使わない」の命令（下の表の上の 4 行）を 1 本ずつ（DFIX、SADI、DELU、EADP は前の回、ほかは残基 2 個と残基 0 の入力の `out/names/d/probe3.py` で）比べ、class の行と同じだった。

| 命令 | 番号 | SHELXL で見たもの |
|---|---|---|
| DFIX、DANG、SADI、FLAT、CHIV、DELU、SIMU、RIGU、ISOR | 使わない | 表と `.res` が番号なしと同じ（無い番号、`_0`、FLAT と ISOR の範囲も） |
| EADP、EXYZ | 使わない | `.res` が同じ |
| BIND、FREE | 使わない | 結合表が同じ（無い番号も） |
| CONF、RTAB、MPLA、HTAB | 使わない | 表が同じ（HTAB はメッセージの原子の組） |
| SAME | 使う | `C1_2` は残基 2 の C1（本数と表が番号なしと違う）。`C1_7` は `No match for C1_7 in SAME_2` |
| CONN、HFIX、ANIS | 使う | `CONN_LIG 1 C3_2`、`HFIX_LIG 13 C3_1`、`ANIS_LIG C1_2` はその残基だけ（CONN は class に無い残基の番号でも使う）。無い番号は `Unknown atom` |

takanawa は「使わない」の命令を同じにした（`shelx/restraints.py` の `UNNUMBERED_COMMANDS`）。FLAT の番号つきの行は以前は未検証のエラー、DFIX 以外の class の行の `_0` は未対応のエラーで、どちらも通るようになった。SAME、CONN、HFIX、ANIS は変えていない（もともと番号に従う）。直したあと、同じ入力で takanawa の restraint の本数と `.res` が SHELXL と一致し（L.S. 20 で差は 1e-5。L.S. 2 で止めた入力は 4e-4 で、番号の有無によらず同じ）、CONF、RTAB、MPLA の表の値の差は 0.0001 以内。番号が同じ原子を 2 回指すことになる行（`SADI_LIG C1_1 C2_1 C1 C2` など）は、同じ原子の組を 2 回書いた行として警告も出る（SADI は 1 回、DFIX は 2 回数える）。

SAME の `_0` は、残基 0 に同じ名前があれば番号なしと同じ結果、無ければ `No match for O1_0 in SAME_2` だった。takanawa は `Explicit _0 … is not supported` のまま。

#### 番号を書かない名前（CONN は restraint と違う）

接尾辞が class か `*` の行で、番号を書かない名前がどの残基の原子になるかは、命令で違う。

- **restraint、EADP、EXYZ、BIND、FREE、CONF、RTAB、MPLA**: 展開する残基ごと。
- **CONN**: 残基ごとに展開しない。接尾辞の無い行も同じ（下の節）。0.5.0 は残基ごと（接尾辞の無い行は行のある残基）に当てていた。
- **ANIS**: SHELXL も takanawa も最初の残基だけ。`ANIS_LIG C1_0` は、残基 0 に C1 があっても SHELXL は `Unknown atom C1_0`。
- **HFIX**: SHELXL も takanawa も全残基。
- **HTAB**: D と A の両方を持つ残基が 1 つならその残基の行、2 つ以上なら行は無い（下の節）。

### `*` に残基 0 が入るか

残基 0 に同じ名前の原子がある合成の入力（`tests/shelxl/test_conn_class.py`、`out/names/d/probe2.py`）。

| 命令 | `*` と残基 0 |
|---|---|
| CONN | 入る（`CONN_* 0 C3` は、残基 0 の C3 がファイルで先なら残基 0 の C3 だけ） |
| HFIX、ANIS | 入る（`HFIX_* 137 C4` は残基 0 の C4 にも H を置く。`ANIS_* C3` は残基 0 の C3 がファイルで先ならその原子。takanawa も同じ、`out/names/d/probe4.py`、`probe5.py`） |
| restraint（前の節の対照）、HTAB、RTAB、CONF、MPLA、BIND、FREE、EADP、EXYZ | 入らない |

HTAB、RTAB、CONF、MPLA は 0.5.0 まで残基 0 も取っていた（`geometry_listing.Names.residues`）。直した。`policy` が行の原子を調べる所（`_named_atoms`）も、`*` の残基 0 と、使わない残基番号を外した。

### CONN の行（接尾辞なし、番号、class、`*`）

SHELXL 2025/1、L.S. 0、`-t1`。合成の入力の結合表を、行の無い入力と比べた。class・`*` の行は class LIG の残基 2 個と 3 個（鎖 C1〜C4、C3 に O1、C4 に C5。一部はファイルの順を番号の順と変え、残基 0 や別の class の残基を置いた。`out/names/d/probe.py`、`cmp.py`）。接尾辞なしと番号の行は、残基の無い構造、H と D のある構造、PART のある構造、残基 2 個の構造（`out/names/e/probe.py`、`tk.py`、約 140 入力。`tests/shelxl/test_conn_lines.py`）。**どの接尾辞でも読み方は 1 つで、違うのは名前を探す残基だけ。** bmax だけの形と `bmax r` の形は同じ。

| 行の接尾辞 | 番号を書かない名前を探す残基 |
|---|---|
| なし、`*` | 全残基（残基 0 も） |
| `_n`（n > 0） | 残基 n |
| `_0` | 無い（残基 0 に同じ名前があっても `Unknown atom C3_0`） |
| class | class の残基 |

- **番号を書かない名前**は、上の残基の中で**ファイル順で最初のその名前の原子** 1 つ。名前ごとに別に決まる（`CONN_LIG 0 C3 C4` で残基 1 に C3 が無ければ、C3_2 と C4_1）。残基番号の順ではなく、残基が 2 か所に分かれていても原子の順。どれにも無ければ `no match` の警告（SHELXL は `Unknown atom C3_LIG in CONN instruction`）で続ける。
- **接尾辞の無い行は、行のある残基を見ない。** 残基 2 の中に置いた `CONN 0 C3` は、残基 1 の C3 がファイルで先なら C3_1。先頭に置いた行で残基 0 に C3 が無ければ、ほかの残基の最初の C3（restraint は残基 0 を探して `No match`）。0.5.0 は行のある残基を探していた（`findings/bond-table.md` の「現在残基」の入力は、C3 が 1 つの残基にしか無く、この違いは出なかった）。
- **番号を書いた名前**はその残基の原子（行の残基に無い番号でも）。`_0`、`_+`、`_-` は何も指さない（`no match` で続ける）。
- **H と D の原子は名前で見つからない**（`CONN 0 H1` は `Unknown atom H1`。`C1 > H2` は C1 だけ、`H1 > C3` は `BADLY PLACED`）。`$H` は警告が無い（結合表に H は無いので、何も変わらない）。
- **`LAST`** はファイルの最後の原子（行の残基も `_0` も見ない）。それが H なら何も起きず、警告も無い。`C1 > LAST` はそこまでの H 以外の全原子。
- **`$El`** は上の残基の、その元素の全原子。`$C_2` は残基 2。
- **範囲 `A > B`** は、A の最初の原子から B の最初の原子までの、ファイル順の H 以外の全原子（残基をまたぎ、間の別の class の残基と残基 0 の原子も、PART の違う同じ名前の原子も入る）。B が A より前なら A だけ（`BAD ATOM RANGE` にしない）。B が無ければ A だけ、A が無ければ `BADLY PLACED > ON CONN INSTRUCTION`。
- **範囲のあとの名前**は、`>` が無くても、範囲が届いた原子からそこまでを足す（`C1 > C2 C5` は C1〜C5）。届いた原子より前の名前は何も足さず、起点も動かない（`C2 > C3 C1 C4` は C2、C3、C4）。`A > B > C` も同じ扱い。無い名前は飛ばし、起点はその前のまま。`> >` は `>` と同じ。
- **止まる形**: `> C3`、`XX > C3`、`$C > C3` は `BADLY PLACED > ON CONN INSTRUCTION`、末尾の `>` は `MISPLACED < OR >`、`<` は `< NOT ALLOWED HERE`、`>` のあとの `$El` と `C1 $C > C3` は `BADLY PLACED $C ON CONN INSTRUCTION`。`$C C1 > C2` は通る。

takanawa は CONN の行をすべてこの決まりにした（`shelx/connectivity.py` の `_conn_names`。restraint の解決は通らない）。上の形の結合表と、止まるときの文、`Unknown atom` の名前は SHELXL と一致する（SHELXL は CONN 0 の原子の行を書かず、takanawa は `no bonds found` と書く。以前からの表示の差）。行番号つきで警告するのは、見つからない名前（H・D ならその理由も）、番号を書かない名前が複数の残基にある行（接尾辞の無い行は、取った原子が行のある残基のものなら言わない）、範囲が後ろ向きの名前を持つ行、`>` の無い名前が範囲を延ばして間の原子が入る行。

0.5.0 は、範囲のあとの名前を単独の原子として扱い（`C1 > C2 C5` は C1、C2、C5）、後ろ向きの範囲などで止まり、`_0` は残基 0 の原子を取り、H を名前で指せた（`CONN 1 0.5 H1` は H の半径を変えた）。

### class・`*` の行の HTAB

SHELXL 2025/1、L.S. 0 と 1、残基ごとに O1-H1…O2 を置いた合成の入力（`out/names/e/htab.py`、`tests/shelxl/test_htab_class.py`）。

- **D と A の両方を持つ残基**を数える。1 つならその残基の行（片方の原子を欠く残基は飛ばす）。0 なら行も見出しも無い。
- **2 つ以上なら行は無く**、` ** No suitable H-bond found for D...A = x A **` の 1 行。名前はファイル順で最初の残基（番号の順ではない）。行の数はいくつでもよく、水素結合が良くても同じ。
- その距離は、残基 2 個なら、**最後の残基の A と、H 原子を持つ最後の残基の D の H** の距離（どの残基の D にも H が無ければ、最後の残基の D と A）。受容体が O の入力では、片方の残基だけ H がある形、残基内の原子の順 6 通りを含めて合った。受容体に C を書いた形（`HTAB_LIG O1 C1`、6 通りの順のうち 5 つ）では、最初の残基の D の H と最後の残基の A の距離だった（水素結合にならない組なので追っていない）。**3 個以上では規則が見つからない**（0.00(18)、8.00(7)、154(3) A などで、名指した原子の組の距離ではない）。
- class・`*` の行は、番号の行と接尾辞の無い行のあとに出る（行の順ではない）。
- class・`*` の行に `_$n` の名前があると、SHELXL は残基が 1 つでも ` ** BAD RTAB_LIG O2_$1 **` で止まる（番号の行の `_$n` は通る）。takanawa は行を書く（未対応の違い）。

takanawa は同じにした（`geometry_listing.specified_row`）。3 個以上の残基の距離は 2 個と同じ取り方で書くので、SHELXL の値と違う。残基が 2 つ以上のときは、行番号つきで「どの残基の行も書かない。`HTAB_n` を残基ごとに書く」と警告する。0.5.0 は最初の残基（番号の順）の行を書いていた。残基が 1 つだけ原子を持つ形で、その残基が最初でないと、0.5.0 は `atom not found` で行を書かなかった。

### 速さ

H 以外の原子の一覧を残基ごとに 1 回だけ作る（`Resolver.heavy_by_residue`）。残基 1000・原子 1 万の作った入力（`out/names/b/bench.py`）で、名前の無い `SIMU_*` などの解決が 1 行 0.97 秒から 0.006 秒になった。

### 残る違い

- class・`*` の行の HTAB の `_$n`（SHELXL は止まる）と、3 残基以上の距離（上の節）。
- SAME の class の行の `_0` は、takanawa は未対応のエラー。
- 番号の接尾辞の行で `_0` の名前を持つ SADI・DELU・SIMU・RIGU・ISOR は、takanawa は未対応のエラー。
- `LAST` だけの指定を takanawa は受け付ける。

確かめ: `tests/unit/test_restraint_warnings.py`、`test_restraint_residue_numbers.py`、`test_connectivity.py`、`test_geometry_listing.py`、`tests/shelxl/test_restraint_lines.py`、`test_conn_class.py`、`test_conn_lines.py`、`test_htab_class.py`。COD の試験の構造と無作為の構造の 116 入力で、`.res`、`.lst`、`.fcf`、画面は元の版と同じ（時刻とメモリの行を除く。増えたのは警告と SIMU の行）。
