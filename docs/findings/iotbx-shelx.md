# iotbx.shelx で見つけた問題（cctbx-base 2026.9、master と同一）

モデルを組み立てる層を自前にするかどうか（`docs/plan.md`）の判断材料。

## lexer（`iotbx/shelx/lexer.py`）

- 既知の命令の一覧に無いもの（NEUT, ABIN, XNPD, ANSC, ANSR, LONE, BEDE など）は**原子として**解釈され、「wrong number of parameters for scatterer」で止まる。
- HKLF で読み終わる（END 以降の Q ピークは読まない。これは問題ない）。
- 行番号は返すが、元の行の文字列は残さない。.res を書き戻すには元の行が要る。

## parser・builder

- **RESI**: `RESI class number` を受け付けない（最初の引数を残基番号とみなす）。マニュアルではどちらの順でもよい。しかもエラーを組み立てるところで `%i` に文字列を渡して TypeError になる。旧経路（`takanawa.shelx.build_iotbx._commands`）は lexer の後ろで引数を並べ替えて回避していた。新しい経路（`insfile`）はどちらの順も読む。
- **占有率と自由変数**: 3 原子以上で入れ替わる（`occupancy-chain.md`）。
- **AFIX**: m=0 の基や剛体基を読み飛ばす（`afix.md`）。AFIX 行に sof や U を書くと止まる（`AFIX 43 0.95 11` → 「too many arguments」、`AFIX 43 0.95 11 -1.5` → ValueError）。引数の数の場合分けがずれているため。
- **DISP**: 読まない。f'/f'' は 0 のまま。
- **特殊位置**: builder の `min_distance_sym_equiv=0.5` が大きすぎる（`special-positions.md`）。
- **何もせず読み飛ばす命令**: SAME, EADP, EXYZ, SUMP, CHIV（parser にあるが `pass`）, DEFS, CONN, BIND, FREE, EXTI（値は読むが使わない）, SHEL（読んだ値をローカル変数に入れて捨てる）, MERG（値は辞書に入るが使われない）, OMIT h k l（同じ）, ABIN, SWAT, BLOC, DAMP, SPEC, MOVE, HFIX, FRAG など。takanawa は notes に「not applied」と出す。
- **restraint**: DFIX/DANG/SADI/FLAT/SIMU/DELU/RIGU/ISOR は扱うが、
  - 原子の範囲 `>`/`<` は `LAST` 以外は未対応（「XXX need better way」のコメントあり）。範囲の記号は黙って捨てられ、`SIMU_JRCS C1 > C24` は C1 と C24 の 2 原子だけの SIMU になる。takanawa は iotbx に渡す前に範囲を展開する（間の H 以外の原子、ファイルの順。マニュアルの SAME の項）。CCDC 2333601 の `SAME` の範囲指定（`A > B`）も SAME ごと無視される。
  - SIMU の dmax（3 つ目の数値）は読むが使わない。SIMU/DELU の既定値も DEFS を見ない。
  - DFIX の目標値に自由変数（`DFIX 21.5 …`）を使う形は未対応。
  - 残基の接尾辞のない原子名を、常に残基 0 として探す。マニュアルでは「そのときの残基」を指す（`RESI 5 LIG` のあとの `DFIX 1.43 O1 C1` は残基 5 の原子）。見つからない原子を含む restraint は、何も言わずに捨てる。takanawa は、iotbx に渡すときに今の残基を命令名に付け（`DFIX_5`）、見つからない原子や PART で重複する原子を notes に出す。
- **FRAG…FEND**: 中の原子を本物の原子として読む（名前が重なると「二重定義」で止まる）。
- **WGHT**: c, d, e が 0 以外や f ≠ 1/3 は NotImplementedError。
- **HKLF**: HKLF 4/5 の行列と倍率は読む。HKLF 5 と BASF は twinning の builder に渡る。

## iotbx.cif

- CRLF の CIF では、テキストフィールドの中に `\r` が残る。そのまま HKLF の reader に渡すと「No data in SHELX hklf file」になる。takanawa は取り出すときに LF にそろえる。

## smtbx 側（参考）

- `smtbx.refinement.model.least_squares()` が温度を渡さない（`riding-hydrogens.md`）。
- `terminal_planar_xh2_sites` の置換基の選び方（`riding-hydrogens.md`）。
- lstbx の `iterations.max_shift_over_su` は、独立パラメータの shift/su にヤコビ行列を掛けた量で、単位がそろっていない（U の constraint を通ると数百倍になる）。takanawa は `max_ls_shift_over_su`（最小二乗のパラメータの shift/su）を表示する。
