# BLAS-3 の製品経路（step 11）

2026-10-25。main e7ac0d8 と比較。spec D-54、decisions D51。

## 実装

`src/takanawa/normal_eqns.py` は 2048 反射に固定した設計行列を作り、
`D_w.T @ D_w` を numpy の BLAS-3 で積算する。各反射の微分は
`one_h_linearisation.linearise(h)` に疎な constraint のヤコビ行列を掛けたもの。
ヤコビ行列は一度だけ取得し、全反射の設計行列は保持しない。

目的関数だけの smtbx のパスを先に通す。このパスは微分の BLAS-2 加算をしない。
初期のスケールの予備計算、前回のスケールでの重み、Fc、目的関数・chi-squared、
既存の restraint manager の式・正規化・残差・式数は従来のまま。
正規行列と右辺にデータ項を足し、原点固定、D-50 の正則化の順に適用する。
解法、DAMP、limse、`_OnceInverted`、共分散、su の倍率、NPD の処理は変更しない。

縮約は全反射の十分統計量を足した後に一度だけ行う。I-28 の階数 1 の項を保ち、
完全な OSF ガウス・ニュートンへは変えない。各ブロックに別のスケールを当てない。

右辺の二つのベクトルの差には相殺がある。最初は両ベクトルも numpy の積で作ったが、
COD の参照試験で右辺の差が最大約 5.7e-12（右辺の最大値に対する比）となった。
ベクトルの O(RP) 加算は smtbx と同じ順序の flex の演算にし、
O(RP²) の行列を BLAS-3 にすることで、基準を広げずに参照試験が通った。
Fc の目的関数計算を再利用するため、微分を作るパスで Fc はもう一度計算する。
この重複をなくす独自の目的関数・重み・restraint 管理は導入していない。

## 試験と再現

- `tests/test_blas3_product.py`: smtbx の BLAS-2 クラスを明示した独立参照と製品を照合。
  COD 2022948（特殊位置、異常分散）、2243994（riding H、非中心対称）、
  2023249（ANIS、自由変数）で riding U と WGHT b の両方式を組合せ。
  DFIX を足す例、負の異方性 U、ゼロ占有率による識別不能な列も含む。
  反射数 100、2047、2048、2049、4095、4096、4097 の境界を通す。
  正規行列・右辺・共分散・limse 適用後の shift を相対 1e-12 で照合
  （絶対値が 1 未満なら絶対 1e-12）。limse は実際に効いたことを assert する。
  26 passed（8.12 秒）。
  製品が作らない補正は、COD 2022948 で `build_up` が `NotImplementedError` を出すことを 4 件で確かめた
  （非空の f_mask、dummy 以外の消衰、双晶の成分を merohedral の法則と HKLF 5 の batch 分率で。
  dummy の消衰は通す）。guard を外すと 4 件とも落ちる。
- 既存の D-50 の「正則化で普通の入力は変わらない」試験は、正則化だけを外した
  同じ BLAS-3 経路との**厳密一致**に変更。以前は正則化の差に加え、
  累積エンジンの差まで厳密一致で比べていたため通常全体で 1 件落ちた
  （3 サイクル後の R1 の差 1.5e-15）。許容値を広げた変更ではない。
  BLAS-2 との照合は上の別試験が担当する。削除した試験はない。
  smtbx の素のエンジンとの 3 サイクルの比べ（旧試験）は、`tests/unit/test_singular_normal_matrix.py`
  に別の試験 `test_an_ordinary_refinement_matches_the_unmodified_engine` として戻した。
  丸めが違うので、統計量・su・座標・サイクルごとの値を相対 1e-9 で比べる。
  比べた 119 個の値の最大の相対差は 9.4e-13（cycle 2 の最大の原子移動）、最大の絶対差は 5.4e-13（goof）。
  修正後の関連試験は 47 passed（9.83 秒）。
- `scripts/dev/probe_blas3_design.py` の従来の測定を、製品変更後も BLAS-2 の参照として
  使えるよう、比較元のクラスを明示した。
- `scripts/dev/probe_blas3_product.py`: 別 checkout の `src` を PYTHONPATH に渡し、
  製品の `cli.main` を別プロセスで実行。各呼出しは同じ入口・同じ入力。
  数回の関数境界の計時だけを加え、反射ループには計時処理を足さない。
  時間の内訳は包含時間（cycle に normal_build・solve・covariance が含まれる）。
  `wall` は Python の起動・import・出力までの親プロセスでの実測。
  bench はその後、計時用のラッパーなしで `python -m takanawa` も実行し、
  `command_wall` と、その子だけの `wait4` の高水位 `command_rss_gib` を記録する。
  内訳とコマンド全体は別の実行なので、各時刻の負荷による揺れを含む。

```sh
git worktree add --detach out/blas3/main e7ac0d8
PYTHONPATH=src ~/claude/takanawa/env/bin/python scripts/dev/probe_blas3_product.py compare --cycles 10 --output out/blas3/compare10
PYTHONPATH=src ~/claude/takanawa/env/bin/python scripts/dev/probe_blas3_product.py bench --output out/blas3/bench
```

比較は ACTA と未対応命令を除き、CIF の DISP を明示する。同じテキストを両経路へ渡す。
比較の差分では時計と経過時間だけを除外し、数値と警告、入力 echo は残す。
入力・出力・JSON・差分・ps は `out/blas3/` に保存し、git には入れない。

## スレッドと今後

`-t` は import 前の `OMP_NUM_THREADS` と `OPENBLAS_NUM_THREADS` の指定を保つ。
OpenMP 版 OpenBLAS には前者が必要。微分の反射ループは逐次実行で、行列積が BLAS の
指定数で実行される。smtbx の `build_normal_equations.available_threads` は
Fc の目的関数だけのパスには今も有効なので削除しない。
spec §3 の文言は「smtbx の Fc・目的関数の予備計算と numpy の BLAS のスレッド数」
へ直すのが正確。仕様ファイルは作業者では変更していない。

依存追加、C++ 拡張、multiprocessing、基準・KNOWN の変更はない。
EXTI・双晶は製品では従来どおり未対応。D-44 の反射ごとの指数の切りと I-28 の
SHELXL 側の縮み方は step 12、EXTI の微分 I-30 は段階 4 に残す。
`data_normal_equations` は、非空の `f_mask`、dummy 以外の消衰、双晶の成分（HKLF 5 の batch 分率を
含む）があると `NotImplementedError` を出す。入力の段階で止めているので製品では起きず、
段階 4 で入力の制限を外すときに黙って誤らないための守り。

## 全体試験

環境は macOS、メインの env の Python 3.14、cctbx-base 2026.9、NumPy 2.5.4。
`PYTHONPATH=src OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 SHELXL_MEM=2g` を指定した。
各 SHELXL の起動は既存の `takanawa.dev.shelxl.run` の鍵を通す。
一部の既存試験が `mem="4g"` を明示する指定は変えていないため、
その起動では `SHELXL_MEM=2g` より試験の明示指定が優先される。
該当する `tests/shelxl/test_compare.py` の 2 件は、最後に起動の上限だけを
2g に固定する一時プラグインで再実行し、2 passed（3.59 秒）。
3 回の起動すべてが `-t1`・2g だったことを
`out/blas3/shelxl-2g-repeat.json` に記録した。製品・試験ファイルの変更はない。

| 試験 | 結果 | 秒 |
|---|---|---:|
| 通常全体（`-q -p no:cacheprovider`、4 回に分けた合計） | 1864 passed、18 skipped、511 deselected、2 xfailed | 1033.8 |
| slow 全体（`-q -p no:cacheprovider -m slow`、guard の追加より前） | 495 passed、1879 deselected、16 xfailed | 801.76 |
| 上記の既存 4g 指定 2 件を 2g で再実行 | 2 passed | 3.59 |

通常全体の警告 6 件は、入力を読む順の試験で、今回変更していない
`most_disagreeable` がゼロ除算するもの。KNOWN を外すべきという警告は出ていない。
slow に警告はない。通常と slow の SHELXL との比較に新しい失敗はなく、
HFIX、Q 一覧、v110・v105 の極値の KNOWN の上限は変えていない。
通常全体は、tests/unit、test_hfix.py、ほかの shelxl の一部、残りの shelxl・regression・blas3 の
4 回に分けて実行した（秒は合計）。slow 全体は guard の追加より前の実行で、再実行していない。
製品では EXTI・TWIN・BASF・HKLF 5 を入力の policy が LS の前に拒むので、guard は製品の数値を変えない。

22 例の参照試験を同条件でもう一度実行し、実際の最大差を
`out/blas3/numerical.json` に保存した。相対差は参照配列の最大絶対値に対する比。

| 量 | 最大絶対差 | 最大相対差 |
|---|---:|---:|
| 正規行列（原点固定・D-50 の後） | 2.161e-7 | 6.152e-15 |
| 右辺 | 2.075e-12 | 1.203e-13 |
| DAMP・limse 適用後の shift | 7.703e-16 | 5.535e-13 |
| 共分散 | 1.630e-9 | 5.515e-13 |

## main との製品出力の比較

COD 35 構造（`extra/` を含む）と 2333601、L.S. 10、両方 `-t1`。
CCDC 2333601 は既存の 437 個の restraint も含めた。
日時と経過時間を除いた一致は `.res` 34/36、`.lst` 27/36、`.fcf` 36/36。
精密化した原子の座標・U・占有率・FVAR、統計量、WGHT の提案、
Most Disagreeable の全ての数値行、FCF は全 36 構造で印字どおり同じ。

異なる行を以下に全て列挙する。非ゼロの値の末尾 1 桁が変わった例はない。
`0` と `-0` の違いは印字の符号だけで、内部の値を比べてはいない。
詳細な前後の行は `out/blas3/compare10/<COD>/res.diff`・`lst.diff` と
`comparison.json` に残した。生成日時を最初の集計から除き忘れたため、
計算済みの出力を再比較して除外した（精密化をやり直したものではない）。

| 構造 | ファイル・行の種類 | main → BLAS-3、桁の差 |
|---|---|---|
| 1569783 | .res Q2 | `(0.3126,0,0)` → `(0.5000,-0.1874,0)`、対称・格子等価 |
| 同上 | .res Q6 | `(-0.1381,0.2500,-0.2500)` → `(0.1381,0.2500,0.2500)`、対称等価 |
| 同上 | .lst cycle 10 Maximum | `U11 Ag1` → `U11 F1`、値は両方 `-0.000` |
| 1570560 | .lst cycle 10 Maximum / Max. dU | `Al1` → `Fe1`、値は全て `0.000` |
| 1570811 | .lst cycle 10 Max. dU | `0.000 C1` → `-0.000 Ti1`、ゼロの符号と名前 |
| 2022811 | .res Q1 / .lst Highest peak | y の `-0.0000` → `0.0000`、ゼロの符号 |
| 2022948 | .lst cycle 10 Max. shift | `C1` → `N1`、値は両方 `0.000` |
| 2244157 | .lst Deepest hole | z の `-0.0000` → `0.0000`、ゼロの符号 |
| 1569852 | .lst Highest peak | z の `0.0000` → `1.0000`、格子並進で同じ点 |
| 1569883 | .lst cycle 9 Maximum | `U22 Br2` → `tors H13A`、値は両方 `-0.000` |
| 同上 | .lst cycle 9 Max. shift / Max. dU | `H13C` → `H13A`、`-0.000 C11` → `0.000 C6` |
| 同上 | .lst cycle 10 Maximum | `-0.000 z Br2` → `0.000 z Br2`、ゼロの符号 |
| 同上 | .lst cycle 10 Max. shift / Max. dU | `H6C^a` → `H13C`、`0.000 C4` → `-0.000 N3` |
| 2022820 | .lst cycle 10 Maximum | `U11 Zn1` → `U33 K4`、値は両方 `0.000` |

表の `0.000`・`-0.000` は印字の値で、内部の shift や dU が厳密に 0 とは限らない。
表示が 0 に丸まる小さな shift の間で、最大の原子名が変わった。
そのため、名前の変化は印字の桁では数値の差として見えない。

1569783 の Q2・Q6 は全空間群操作と格子並進を適用して比べ、
印字座標での最小距離が両方 0 Å と確認した。
ただし、同じ点であることは、GUI での表示の位置まで同じという意味ではない。
`fourier.py` は入力の原子に最も近いコピーを選ぶ処理を保っているので、
今回の差から Q が分子から遠くに出るとは言えないが、その表示位置は確かめていない。
1569852 の Highest peak（格子並進の写し）も同じ注意がいる。
Q の残る不一致の原因の調べを再開したものではなく、今回の出力差の分類である。

## 製品の L.S. 1 の時間とメモリ

Apple M1（物理・論理 8 コア）、16 GiB、macOS 27.0.1。
2506278 は 89240 反射・2442 パラメータ・643 restraint で実行した。
各条件 1 回の内訳用実行と、その後の 1 回のラッパーなし製品コマンド。
JSON は `out/blas3/bench/benchmark.json`、各実行の標準出力と `ps.txt` も同じ下にある。

時間は秒。コマンド全体と RSS はラッパーなしの `python -m takanawa x -tN`。
他の内訳は計時用実行の包含時間で、サイクルに組み立て・解法・共分散が含まれる。
目的関数のみの欄は、初期と最終の統計量評価での呼出しを合計したもの
（normal_build 内部の Fc 予備計算とは重複しない）。

| 2506278 | t | コマンド全体 | サイクル | 組み立て | 解法 | 共分散 | 目的関数のみ | ピーク RSS GiB |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| main | 1 | 111.717 | 74.002 | 66.890 | 0.5335 | 6.267 | 19.223 | 0.523 |
| BLAS-3 | 1 | 62.828 | 25.114 | 18.011 | 0.5360 | 6.255 | 19.382 | 0.752 |
| main | 8 | 101.563 | 78.842 | 71.671 | 0.5449 | 6.310 | 4.232 | 0.758 |
| BLAS-3 | 8 | 37.879 | 15.356 | 8.196 | 0.5324 | 6.312 | 4.220 | **0.847** |

新経路の設計行列生成＋積＋縮約だけは t1 16.069 秒、t8 7.773 秒。
組み立てにはこれに加え smtbx の Fc・重み・restraint、原点固定、D-50 が入る。
t8 のサイクルは約 5.13 倍、製品コマンド全体は約 2.68 倍速い。
目的関数評価、共分散、出力・差フーリエなどの時間は残る。
全反射の設計行列や、参照用の BLAS-2 正規行列を製品測定で保持していない。

P が大きいときのメモリ（P = 5000 は例の大きさで、実測していない）。ブロックの設計行列は
2048 × P × 8 byte（P = 5000 で約 78 MiB）と小さく、効くのは P × P の配列である。
全正規行列（約 191 MiB）と、`np.outer` の一時配列 2 本（各約 191 MiB）とその和（約 191 MiB）
が、rank-one 項の計算で同時にある。最後の packed 化では、全正規行列、`np.triu_indices` の
添字 2 本（計約 191 MiB）、packed の値（約 95 MiB）が同時にある。さらに smtbx の packed の
正規行列（約 95 MiB）が加わり、分散共分散（packed、約 95 MiB）も作られる。
2442 パラメータの RSS 0.847 GiB（2506278、t8）は、この P × P の項と、反射（89240）のデータ、
smtbx の他の配列、Python と cctbx の分が混ざった値で、内訳は測っていない。
そのため、P = 5000 の大きさを 0.847 GiB から比例で当てはめることはできない
（P × P の項だけで、2442 のときの約 4.2 倍）。コードは直していない。
今後の改善の候補は、外積の項を上三角の packed へ直接足すこと（P × P の一時配列を作らない）、
添字の配列を作らないこと、正規行列をブロックごとに packed へ積むこと。

小構造は各セルが main → BLAS-3。値は秒。

| 構造 | t | コマンド全体 | サイクル | 組み立て |
|---|---:|---:|---:|---:|
| 2022948 | 1 | 0.8172 → 0.8440 | 0.01998 → 0.02992 | 0.006800 → 0.016821 |
| 2022948 | 8 | 0.7395 → 0.7399 | 0.01531 → 0.02774 | 0.002150 → 0.014443 |
| 2243994 | 1 | 1.0571 → 1.0686 | 0.09799 → 0.11458 | 0.055585 → 0.071422 |
| 2243994 | 8 | 0.9311 → 0.9883 | 0.05630 → 0.09707 | 0.013060 → 0.054366 |
| 2023249 | 1 | 1.6879 → 1.6738 | 0.39015 → 0.30075 | 0.262127 → 0.172608 |
| 2023249 | 8 | 1.3381 → 1.4113 | 0.18510 → 0.25289 | 0.057306 → 0.125054 |

小構造の解法・共分散は両経路でほぼ同じ。
2022948 は解法 0.000028 秒・共分散 0.000298 秒、
2243994 は 0.00067 秒・0.00825 秒、2023249 は 0.0049 秒・0.0582 秒。
8 スレッドでの小構造のサイクルの増加は 12、41、68 ms。
反射ループは逐次で、目的関数の後に構造因子を再計算する費用もある。
全構造で同じ経路にする D51 の範囲内。multiprocessing は試していない。

16 条件すべてで公開 API の `openblas_get_num_threads()` は指定した 1/8 と一致した。
`openblas_get_config()` は `OpenBLAS 0.3.34 NO_AFFINITY USE_OPENMP VORTEX MAX_THREADS=128`。
2506278 を含む測定 8 組の main と新経路の FCF も、印字どおり一致した。
ラッパーなしの全実行で .res・.fcf が空でなく、最終計算（cycle 2）と終了行まで出たことを確認。
別途、NumPy を先に import しない `runpy.run_module("takanawa", run_name="__main__")`
の実行で、開始時の `OMP_NUM_THREADS=7`・`OPENBLAS_NUM_THREADS=5` を
CLI の `-t1` / `-t8` が上書きし、終了時の OpenBLAS の実スレッド数が 1 / 8 に
なることも確認した（`out/blas3/threads/t1/threads.json`・`t8/threads.json`）。

### 同時実行と測定の限界

試験と比較・測定は順番に行い、同時に他の pytest や SHELXL は走っていない。
一方、各実行前の全 `ps -Ao pid,pcpu,rss,comm` を集計すると、
Spotlight (`corespotlightd`) が 2506278 main-t1 の開始前に 114.4%、
2022948 main-t1 / BLAS-3-t1 の開始前に 111.5% / 109.7% だった。
Activity Monitor は最大 25.1%、homed は 12.0%。
2506278 の t8 の両測定の開始前には、測定プロセス以外に 5% 以上のプロセスは無かった。
測定中の手動の ps でも他の pytest / SHELXL は無かった。
専有環境の反復測定ではなく、Spotlight や OS の処理による揺れを含む。
小構造のコマンド全体の数 ms の差から速度の優劣を一般化しない。

BLAS-2 の参照クラスを明示するよう直した旧測定スクリプトも、
2022948、t1、repeat 1、2048 反射で正常終了した
（`out/blas3/probe-reference-smoke.json`）。

spec §12 には、probe の時間と区別して上の製品のサイクル・コマンド全体の
時間を追記できる。spec §3 のスレッドの文言と併せ、更新はオーケストレーターへ。
