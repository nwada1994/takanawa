# step 29s: main で落ちる slow の試験 9 点

持ち主の決定 2026-11-15（decisions D104）で足した小さいステップ。step 29 の 3 つ目で slow の試験（`-m slow`）の全部を回したら、9 点（試験は 5 つ）が落ちた。9 点とも main（振動の抑えの入る前の 7038846a）でも同じに落ちる（`convergence-29.md` 9.9）。
ブランチ `stage4/slow-tests`（main 0cee53cf から）。

## 0. 結論

- 9 点とも、**製品の誤り（意図しない後退）ではなく**、後から入れた「止める」規則（spec のエラー）に試験の入力が追いついていなかった。製品（`src/takanawa/` の製品の部分）は変えていない。
- 直したのは試験の入力と、試験が使う開発用の道具（`src/takanawa/dev/regression.py` の `fix_restrained`）の 1 か所。許容は緩めていない。
- 5 つの試験のうち、4 つは試験の目的が保てる入力に替え、1 つ（1569883 の Q ピークの 4 点）は「拒むこと（エラーの文と、.res・.fcf が空であること）を確かめる試験」に替えた（1569883 は拒むのが spec の決まり）。
- slow の全部（下の 3）で落ちるものは 0。持ち主の判断が要る点は無い。
- shelxl を試験の外で新しく回した回数は 0（落ちるようになったコミットは、takanawa だけを前のコミットの木で動かして探した。下の 5）。

## 1. 落ちるようになったコミットと理由

どれも takanawa だけ（shelxl は回さない）を、そのコミットの前後の木で同じ入力に動かして確かめた（スクリプトは scratchpad の `bis/probe.py`、コミットしない）。

| 試験 | 落ちるようになったコミット | 理由 | spec | 分け方 |
|---|---|---|---|---|
| `test_qpeaks_compare.py` 1569883 の 4 点 | e728f4ed（2026-11-10、`AFIX 137 with negative PART atom H6B near symmetry m`）、e6004431（riding U）、9fbbdcd0（non-unit fixed occupancy）。前（e728f4ed^）は .res が 7834 バイト、後は空 | 1569883 の H6B は鏡面の近くの負の PART の riding の水素（AFIX 137、U は riding）。step 22b は、近くの原子を含む riding を二回軸の AFIX 23 だけ受け付ける | §6.2、D-99 | 試験が古い（拒むのが決まり） |
| `test_fixed_restrained.py::test_converged_where_unrestrained[2506278]` | 570d2607（2026-11-01、step 18-1d）。前（570d2607^）は通り、後は `FVAR 2 is the occupancy of O6W, refined, and of O1W, not refined; not verified` | 試験の道具 `fix_restrained` は restraint に関わる原子（O1W）だけ固定し、同じ FVAR を占有率に使う O6W は精密化のまま残す。takanawa は、占有率を精密化する原子としない原子が同じ FVAR を使う形をエラーにする | §6.6、D-76 | 試験の道具が古い |
| `test_listing_basics_compare.py::test_ccdc_2333601_agrees_except_the_four_known_rms_pairs` | e6004431（2026-11-10、`riding U with negative PART atom <原子名> near symmetry 2`。前の e6004431^ は .res が 32543 バイト）、さらに 9fbbdcd0（`non-unit fixed occupancy with negative PART atom <原子名> near symmetry 2`） | PART -1 の環のある C の 2 つの水素は占有率が 1 未満の固定値、U は riding（`-1.2`）、AFIX は試験が外している。その一方は二回軸の近く。step 22b の受け付ける形は、占有率が固定の `11`・`10.5`・省略で、riding は二回軸の AFIX 23 だけ | §6.2、D-99 | 試験が古い |
| `test_npd_cod.py::test_an_atom_split_in_two_without_need_runs_through` の 2244034（CL1、0.7）と 1573263（CL1、0.4） | 0c11f435（2026-10-29、step D-72）。前（0c11f435^）は 2 つとも 10 サイクル通り、後は止まる。1573263 は第 1 サイクルの `Atom Cl1Q^b has occupancy -0.0222021583`、2244034 は main で第 9 サイクル（−0.00048）、振動の抑えのあとは第 10 サイクル（−0.0066） | 分割の占有率は自由変数 0.5 とその補数。分割が要らない入力なので、精密化は 2 つ目の占有率を 0 に向かわせ、0 を越える。精密化の途中で占有率が負になったら止めるのが D-72 | §4.2、D-72 | 試験が古い |
| `test_restraint_names.py::test_holdout_pairs_and_all_adp_selection_lists` | 1dc8f062（2026-11-01、SIMU・ISOR の σ の検査。前は通り、後は `Unverified SIMU parameters`）。のちの e973b742（RIGU の native 行。`RIGU sigma must be at least .001`）でも同じ | 試験は原子名の解決を shelxl の listing と比べるために、restraint の σ を `.000001` にそろえる（`probe_restraint_names.tightened`）。σ の検査は model を作る（`build.build`）ときに働く。合成の入力の試験（`test_resolved_pairs_or_rejection_match_shelxl`）は検査を外してあるが、実データの入力の試験には外し忘れていた | §6.7（σ の下限） | 試験が古い |

## 2. 直し方と理由（A: 試験が古い、B と C は無し）

### 2.1 1569883（Q ピークの 4 点）

takanawa は 1569883 を拒む（`takanawa does not support AFIX 137 with negative PART atom H6B near symmetry m` と、`... riding U with negative PART atom H6B near symmetry m`）ので .res と .fcf は空で、Q ピークの一覧は無い。拒むのは spec の決まり（§6.2）で、EXTI・SWAT の findings（`exti.md`、`swat.md`）にも「22b が拒む形は拒んだまま」と書いてある。比べる意味が無い。
直し: `tests/shelxl/test_qpeaks_compare.py` に `REFUSED`（拒むメッセージ）と `COMPARED`（それを除いた入力）を足し、takanawa の .res と一覧を使う 4 つ（`test_list_on_shelxls_grid`、`test_list_on_takanawas_grid`、`test_grid_is_shelxls_for_the_second_set`、`test_the_lines_are_shelxls_in_form_and_place`）は `COMPARED` だけにした。
新しく足した `test_the_refused_input_gets_the_error_and_no_output[1569883]` は、takanawa の標準出力と .lst に 2 つのメッセージがあること、.res と .fcf が空であること、shelxl は同じ入力で Q ピークを 20 個以上出すことを見る。shelxl の出力だけを読む `test_list_from_shelxls_fcf[1569883]` は残し、通る。

### 2.2 fixed_restrained の 2506278

試験の目的は「restraint に関わる原子を固定し、restraint を外すと、shelxl の収束したモデルは takanawa のデータの項でも収束している（第 1 サイクルの shift が su の 0.05 未満）」。
直し: `fix_restrained`（`src/takanawa/dev/regression.py`。開発用で製品の経路ではない）で、固定した原子と同じ FVAR を占有率に使う原子（`fv`・`fv_minus_1`）も、群と同じ繰り返しの中で一緒に固定する（2506278 は 3 原子増えた）。基準は変えていない（第 1 サイクルの最大 shift/su は 0.05 未満）。
2333601 の同じ試験（通っていた）は変わらない（固定 118 原子、最大 shift/su は 0.05 未満）。

### 2.3 2333601 の listing

試験の目的は、2333601（ACTA と AFIX を外し MORE 3、L.S. 0）の listing の行を shelxl と比べ、既知の 4 組（PART -1 の 6 原子の環を含む DFIX・DANG の rms。`listing-basics.md` 3.3、未解決）のほかが一致すること。
直し（**選び方を、試験を回す前に決めた**）: takanawa が拒む 2 つの水素（PART -1 の環のある C の水素。占有率が 1 未満の固定値、U は riding）を、両方のプログラムの入力から取る。ほかの原子（PART -1 の環と DFIX・DANG の行）は変えない。占有率や U を書き換えるのは、モデルを変える範囲が広いので採らなかった。
結果: 既知の 4 組（DFIX・DANG の rms、標準出力と .lst）だけが違い、ほかの行は一致した（結果を見て選び直していない）。

### 2.4 NPD の分割

試験の目的は、わざと誤ったモデル（要らない分割）を 10 サイクル回して takanawa が止まらず、NPD の原子を自分の表で示すこと。占有率が 0 を割ると止まるのは D-72 の決まりで、この試験の目的ではない。
直し（**選び方を、試験を回す前に決めた**）: 落ちる 2 つ（2244034 の CL1、1573263 の CL1）は、2 つの部分の占有率を自由変数でなく固定の 0.5 ずつ（sof `10.5` と `10.5`）にする（`npd_scenarios.split_atom(..., free_variable=None)`）。固定なので、どのサイクルでも負にならない。通っている 2243787 の BR1 は自由変数のままにして、自由変数の形を残す。
結果: 3 点とも通った（結果を見て選び直していない）。

### 2.5 restraint_names

直し: `tests/shelxl/test_restraint_names.py::test_holdout_pairs_and_all_adp_selection_lists` に、合成の試験と同じ 3 つの `monkeypatch`（`compile_delu`、`compile_similar_adp`、`compile_rigu` を空にする）を足した。この試験は原子名の解決だけを見るので、σ の数値の検査は関係ない。通る。

## 3. 試験の結果

- **slow の全部**（`PYTHONPATH=src SHELXL_MEM=2g env/bin/python -m pytest -q -m slow`、直したあとの木 890e38a3）: **587 passed、16 xfailed、failed 0**（21 分 5 秒）。603 点で、前の 606 点から 1569883 の比べの 4 点を引き、拒むことを確かめる試験を 1 点足した。16 xfailed は前と同じ（`test_eadp_exyz_shelxl.py` の 2023004 が 1、`test_suggestion.py` が 15。どれも理由が書いてある）。前は 581 passed、16 xfailed、9 failed。
- 直した試験だけ（5 つの試験、直すごと）: `test_fixed_restrained.py` 2 passed（23 秒）、`test_restraint_names.py::test_holdout_pairs_and_all_adp_selection_lists` 1 passed（42 秒）、`test_qpeaks_compare.py -k "1569883 or refused"` 2 passed、`test_listing_basics_compare.py::test_ccdc_2333601_agrees_except_the_four_known_rms_pairs` 1 passed（19 秒）、`test_npd_cod.py -k split_in_two` 3 passed（9 秒）。
- 単体（`tests/unit`）: **2799 passed**（60 秒）。
- 全体（`PYTHONPATH=src SHELXL_MEM=2g env/bin/python -m pytest -q`、既定は `-m 'not slow'`）: **4544 passed、18 skipped、2 xfailed、603 deselected（slow）、失敗 0**（57 分 19 秒）。`src/takanawa/dev/regression.py` を変えたので回した。

## 4. 確かめていないこと

- 1569883 を shelxl と takanawa で比べる試験は無くなった。1569883 の Q ピークの一覧を takanawa が出すのは、22b の形を広げたときの課題（広げるかは持ち主の判断。step 22b の確かめた形の外）。
- 2333601 の listing は、その 2 つの水素を取った入力で比べた。取る前の入力は takanawa が受け付けないので、取る前の rms の比べは、これ以上できない。
- NPD の分割は、自由変数の形が 2243787 の 1 入力だけになった。自由変数の分割で 0 を割る入力は、takanawa が止まるのが決まり（D-72）で、shelxl は続ける（`convergence-29.md` 9.9）ので、その形を shelxl と比べる試験は無い。
- `fix_restrained` の変更の単体の試験は足していない（slow の試験の `test_converged_where_unrestrained[2506278]` が見る）。

## 5. shelxl を新しく回した回数

0 回（試験の中の実行は数えない）。落ちるようになったコミットを探すのに、takanawa だけを前後のコミットの木で動かした。

## 6. spec の文案

足すことは無い。
