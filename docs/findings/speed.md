# 速さの調べ（step P-0、2026-11-25）

持ち主（2026-11-24、decisions D120）: 「おっそいな〜」「これは高速化が課題やな」。製品（`src/takanawa/`）は変えずに、時間のかかる所を測り、直し方の案を 3 つ出し、試作で確かめた。測りと試作のスクリプトは `scripts/dev/probe_speed_*.py`、作業用の出力は `out/p0/`（git の外）。

## 要約

- 2506278（89240 反射、2442 パラメータ、L.S. 10）の `-t1` 324 秒、`-t8` 205 秒（shelxl は 179 秒、61.8 秒）。時間のほとんどは次の 6 つで、合わせて `-t1` の 96%、`-t8` の 94%（カッコの中は全体に対する割合）。

  | 何 | `-t1` | `-t8` | `-t` で速くなるか |
  |---|---:|---:|---|
  | 正規行列の積（BLAS-3、OpenBLAS の dsyrk） | 128.6 秒（40%） | 37.4 秒（18%） | 伸びる（3.4 倍） |
  | 正規行列の逆行列（su のため。scitbx の自前の C++） | 75.2 秒（23%） | 75.6 秒（37%） | 伸びない（直列） |
  | 反射ごとの Fc と微分の繰り返し（Python のループ） | 47.2 秒（14%） | 47.6 秒（23%） | 伸びない（直列） |
  | smtbx の Fc だけの計算（19 回） | 38.7 秒（12%） | 8.7 秒（4%） | 伸びる（4.4 倍） |
  | cctbx の Fc の直接和（Fourier と .fcf。13 回） | 17 秒（5%） | 17 秒（8%） | 伸びない（OpenMP が無い） |
  | Cholesky 分解（解法、scitbx の自前の C++） | 5.3 秒（2%） | 5.4 秒（3%） | 伸びない（直列） |

- `-t8` が `-t1` の 1.6 倍にしかならないのは、直列の部分（逆行列、反射のループ、Fc の直接和、Cholesky）が `-t1` で 158 秒（49%）あるため。`-t4` と `-t8` はほぼ同じ（208.7、205.0 秒）で、M1 の効率コア 4 つは効かない。
- .lst の Time profile に載らない部分（2506278 で `-t1` 66.7 秒、`-t8` 44.0 秒。2023249 で 2.3 秒）の正体は、**精密化の後の仕事**: 最後の構造で正規行列をもう 1 回作って（25 秒）逆行列を 2 回作る（そのうち 1 回は同じ行列の 2 回目）こと、Fc だけの計算のやり直し（`evaluate`、18 秒）、.fcf と Fourier のための Fc の直接和（約 10 秒）、サイクルごとの Jacobian の密行列の作り直し（3 秒。2023249 では 1.3 秒で全体の 17%）。
- 案は 3 つ。試作は `scripts/dev/probe_speed_proto.py`（製品の関数を実行中に差し替える）で、7 入力 × `-t1`、`-t8` の出力を元の run と比べた。
  - **案 1（小）**: 逆行列を LAPACK の dpotri に、同じ計算の繰り返しをやめる、密行列の Jacobian をやめる。和の順は変えない。ただし逆行列は LAPACK の別の計算で、相対 1e-15 の桁で変わり、shift の縮めと収束の判定の境目では道筋が変わりうる。2506278 で `-t1` 323 → 243 秒、`-t8` 204 → 120 秒（−25%、−41%）。2023249 で `-t1` 7.8 → 5.3 秒、`-t8` 6.7 → 4.2 秒。**14 の run の全部で .res、.lst、.fcf、標準出力が 0 行の違い**。
  - 案 2（中）: 反射のブロックを fork したプロセスに分ける（POSIX のみ。`-t` の値だけ）。案 1 の上で 2506278 の `-t8` 123 → 85.7 秒（密行列をやめる前の値）。和の順が変わる。
  - 案 3（中）: BLAS-3 を Apple の Accelerate（AMX）に（macOS のみ）。案 1 の上で 2506278 の `-t1` 246 → 171 秒（同上）。和の順が変わる。
  - 案 1 + 2 + 3: 2506278 は `-t1` **168 秒**（shelxl 179 秒）、`-t8` **76.9 秒**（shelxl 61.8 秒）。.res と .fcf は 14 の run の全部で同じ。.lst は 2 入力で違う。2244034 の `-t1` の 40 行（収束した後のサイクルの `-0.000`、`Max. dU` と `Maximum` の原子名。今の `-t1` と `-t8` の間にもある種類の揺れ）は案 3（Accelerate の dsyrk）だけで起きた。2022948 の `-t1` の 2 行（`Deepest hole` の x = 0.0000 と 1.0000。周期の同じ点）も案 3 だけで起きた。2244034 の `-t8` の 6 行は、fork と Accelerate を重ねた run で起きた。（数え方は P-3 の節で訂正した: 厳密に数えると、`-` と `+` の合計で 40 行は 10、2 行は 2、6 行は 6。本数はその半分）
- おすすめは**案 1（P-2）**。出力が変わらず（試作の全部で 0 行の違い）、手間が小さく、2506278 の `-t8` を 4 割、`-t1` を 2 割半減らす。案 2 と案 3 は、その後に shelxl との差をどこまで詰めたいかで決める。

## 測った条件

- 機械: Apple M1（性能コア 4 + 効率コア 4、8 論理）、16 GB、macOS（Darwin 27.2.0）。Python 3.14.8（GIL あり）、numpy 2.5.4（OpenBLAS 0.3.34、OpenMP 版）、scipy 1.18.1、cctbx-base 2026.9（conda）。
- takanawa: main 32e2f9ef の env 版（`PYTHONPATH=src env/bin/python -m takanawa.cli name -tN`）。実行ファイルは `bin/takanawa_applesilicon/takanawa`（34517fb7）で、起動の比べだけに使った。
- 負荷: 測りの間は、takanawa と shelxl を同時に回さず、ほかの重い処理は無かった（`top -l 2` の CPU の idle が 92〜96%。1 分間の load average は小〜中の入力で 1.9〜2.3、2506278 で 1.7〜2.7 で、各 run の値は `out/p0/*.jsonl` の `load_before` に残した。ただし small2（2023249 と 2244034 の `-t2`・`-t4`）の `load_before` は 2.9〜4.9 で、直前の fork 8 の run の名残（同時に走っていたものは無い）。shelxl の直後の測り（起動の比べ）は load average が 9 から下がる途中）。cProfile の 2506278 `-t1` と、`phases` の 1 回目は、別の 1 スレッドの run が同時に走っていた（cProfile は 341 秒で、静かな run の 324 秒より長い）。`phases` の `-t1` は静かな機械で測り直した値を使い、cProfile の表は割合の目安にだけ使う。
- 回数: 小〜中の 6 入力は `-t1` と `-t8` を 3 回ずつ（ばらつきは壁時計で ±0.05 秒、2023249 の `-t8` だけ 7.23〜7.65 秒）。2506278 は `-t1`、`-t2`、`-t4`、`-t8` を 1 回ずつ。cProfile は 2023249 の `-t1`、2506278 の `-t1` と `-t8` を 1 回ずつ。
- 時間の言葉: **wall** はプロセス全体（Python の起動と import を含む）、**elapsed** は name.lst の `Total elapsed time`（`job.run` の中）、**起動** は wall − elapsed、**Time profile** は takanawa が書く 6 つの測った行（spec §9.3、D-89）。「載らない部分」は elapsed − その 6 行の和。
- 入力（`probe_speed_prepare.py` が COD の CIF の .res から ACTA を除いて作る）:

  | 入力 | 原子 | 反射（一意） | パラメータ | L.S. |
  |---|---:|---:|---:|---:|
  | 2243923 | 16 | 1051 | 67 | 10 |
  | 2022948 | 17 | 1411 | 88 | 5 |
  | 2244034 | 64 | 4420 | 344 | 20 |
  | 1571068 | 60 | 5028 | 326 | 4 |
  | 2243787 | 55 | 6797 | 280 | 5 |
  | 2023249 | 105 | 7726 | 515 | 20 |
  | 2506278 | 435 | 89240 | 2442 | 10 |

- スクリプト（どれも製品の外）: `probe_speed_run.py`（壁時計と Time profile）、`probe_speed_tables.py`（表）、`probe_speed_phases.py`（関数に計時を付け、`data_normal_equations` の中も区切る）、`probe_speed_pstats.py`（cProfile の表示）、`probe_speed_importtime.py`、`probe_speed_shelxl.py`、`probe_speed_blas.py`（BLAS と LAPACK の速さ）、`probe_speed_kernel.py`（GIL、解法、fork の試験）、`probe_speed_proto.py` と `probe_speed_compare.py`（試作と出力の比べ）。

## 全体の内訳

takanawa（env 版）の全体の時間と Time profile の行。秒。`載らない` は elapsed − 6 行の和。

| 入力 | -t | 回数 | wall（中央値、最小〜最大） | 起動 | elapsed | 読み+指示 | 反射の読み | SF+微分 | 解法 | Fourier | 載らない |
|---|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 2243923 | 1 | 3 | 0.85 (0.85-0.86) | 0.48 | 0.37 | 0.04 | 0.03 | 0.01 | 0.09 | 0.00 | 0.20 |
| 2243923 | 8 | 3 | 0.84 (0.84-0.88) | 0.48 | 0.36 | 0.04 | 0.03 | 0.01 | 0.09 | 0.00 | 0.19 |
| 2022948 | 1 | 3 | 1.04 (1.04-1.06) | 0.50 | 0.54 | 0.03 | 0.03 | 0.01 | 0.09 | 0.18 | 0.20 |
| 2022948 | 8 | 3 | 1.03 (1.01-1.08) | 0.49 | 0.52 | 0.03 | 0.03 | 0.01 | 0.08 | 0.18 | 0.19 |
| 2244034 | 1 | 3 | 3.88 (3.88-3.89) | 0.49 | 3.40 | 0.11 | 0.03 | 0.13 | 1.73 | 0.11 | 1.29 |
| 2244034 | 8 | 3 | 3.57 (3.55-3.66) | 0.49 | 3.08 | 0.11 | 0.03 | 0.13 | 1.44 | 0.11 | 1.24 |
| 1571068 | 1 | 3 | 2.12 (2.11-2.14) | 0.48 | 1.64 | 0.06 | 0.03 | 0.02 | 0.49 | 0.25 | 0.79 |
| 1571068 | 8 | 3 | 1.86 (1.86-1.95) | 0.49 | 1.37 | 0.06 | 0.03 | 0.02 | 0.38 | 0.25 | 0.63 |
| 2243787 | 1 | 3 | 2.29 (2.21-2.33) | 0.57 | 1.72 | 0.12 | 0.10 | 0.03 | 0.56 | 0.20 | 0.71 |
| 2243787 | 8 | 3 | 2.00 (2.00-2.09) | 0.49 | 1.51 | 0.12 | 0.10 | 0.03 | 0.46 | 0.20 | 0.60 |
| 2023249 | 1 | 3 | 8.30 (8.29-8.31) | 0.49 | 7.81 | 0.18 | 0.09 | 0.23 | 4.72 | 0.24 | 2.34 |
| 2023249 | 2 | 3 | 7.54 (7.51-7.56) | 0.49 | 7.04 | | | | 4.05 | | 2.2 |
| 2023249 | 4 | 3 | 7.15 (7.14-7.19) | 0.49 | 6.65 | | | | 3.72 | | 2.2 |
| 2023249 | 8 | 3 | 7.28 (7.23-7.65) | 0.52 | 6.72 | 0.18 | 0.09 | 0.23 | 3.82 | 0.24 | 2.17 |
| 2506278 | 1 | 1 | 323.95 | 0.52 | 323.43 | 1.91 | 0.63 | 0.43 | 247.88 | 5.85 | 66.73 |
| 2506278 | 2 | 1 | 246.84 | 0.54 | 246.30 | 1.94 | 0.65 | 0.43 | 185.05 | 5.88 | 52.35 |
| 2506278 | 4 | 1 | 208.70 | 0.52 | 208.18 | 1.93 | 0.62 | 0.44 | 154.28 | 5.88 | 45.03 |
| 2506278 | 8 | 1 | 205.03 | 0.55 | 204.48 | 1.91 | 0.62 | 0.44 | 151.61 | 5.89 | 44.01 |

- 「解法」の行は、takanawa では**サイクルの全部**（`Solve l.s. equations` = 各サイクルの Fc の計算、反射のループ、正規行列の組み立て、restraint、Cholesky、逆行列、shift の適用。refine.py の `solver.do`）。「SF+微分」の行は各サイクルの `_setup`（reparametrisation と least squares の object の作成）だけ。shelxl の行の意味とは違う（spec §9.3 に書いてある）。
- 2244034 の 3.4 秒のうち、載らない部分が 1.3 秒（38%）、2023249 の 7.8 秒のうち 2.3 秒（30%）、2506278 の 323 秒のうち 67 秒（21%）。小さい構造ほど割合が大きい。
- 起動（wall − elapsed）は 0.48〜0.57 秒（env 版）。0.4〜0.5 秒が import（下の「起動と import」）。
- 出力の比べ（env 版同士）: 同じ入力の `-t1` と `-t8` で、.res と .fcf は全入力で同じ。.lst は、コマンドラインと `Running n threads` の行以外は 2244034 を除いて同じ。2244034（L.S. 20）は、収束した後のサイクル（shift と dU が `0.000` と表示される）の `Max. dU = 0.000 for C18` と `C21`（名指す原子）、`-0.000` と `0.000` の符号など、.lst の 46 行が違う。（数え方は P-3 の節で訂正した: 厳密に数えると、`-` と `+` の合計で 46 行は 14。スレッドを名指す 2 本（合計 4 行）を除くと 10。本数はその半分）つまり**製品はすでに、収束した後のサイクルでは `-t` で .lst の揺れが出る**。

## shelxl と並べた表

shelxl は `/usr/local/bin/shelxl`（apple/container の VM の中の SHELXL 2025/1、`SHELXL_MEM=2g`）。**wall は VM の起動の約 1 秒を含む**。shelxl の Time profile は 1 秒刻みで、小さい構造では使えない。shelxl は同じ入力（ACTA を除いた .ins と .hkl）で、takanawa と shelxl を同時に回さずに、1 回ずつ（shelxl は合わせて 9 回。2506278 の `-t1` は 2026-11-24 の値）。

| 入力 | 反射 | パラメータ | L.S. | shelxl `-t1` wall | takanawa `-t1` wall | 比 | shelxl `-t8` wall | takanawa `-t8` wall | 比 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2243923 | 1051 | 67 | 10 | 1.29 | 0.85 | 0.7 | — | 0.84 | |
| 2022948 | 1411 | 88 | 5 | 1.08 | 1.04 | 1.0 | — | 1.03 | |
| 2243787 | 6797 | 280 | 5 | 1.23 | 2.29 | 1.9 | — | 2.00 | |
| 1571068 | 5028 | 326 | 4 | 1.20 | 2.12 | 1.8 | — | 1.86 | |
| 2244034 | 4420 | 344 | 20 | 1.57 | 3.88 | 2.5 | 1.43 | 3.57 | 2.5 |
| 2023249 | 7726 | 515 | 20 | 2.66 | 8.30 | 3.1 | 1.92 | 7.28 | 3.8 |
| 2506278 | 89240 | 2442 | 10 | 179 | 323.95 | 1.8 | 61.8 | 205.03 | 3.3 |

2506278 の内訳（秒、`-t8`）。shelxl は Time profile の行、takanawa は関数に計時を付けた試験（下の「サイクルの中と、最後の部分」）で、どちらも最後の組み立てなどを含む合計。行の意味は同じではない。

| | shelxl | takanawa |
|---|---:|---:|
| 全体（elapsed） | 61.0（wall 61.8） | 204.5 |
| 反射の読み、入力、model | 約 1 | 約 4.5 |
| 組み立て（shelxl: `Structure factors and derivatives` 1 + `Sum l.s. matrices` 46） ／ takanawa: 反射のループ 47.6 + BLAS-3 37.4 + Fc だけの計算 8.7 | 47 | 約 94 |
| 解法（shelxl: `Solve l.s. equations` 12） ／ takanawa: Cholesky 5.4 + 逆行列 75.6（12 回） | 12 | 約 81 |
| 精密化の後の Fc の直接和（Fourier、.fcf、R1） | `Other dependent quantities, CIF, tables` 1 | 約 17 |
| その他 | 0〜1 | 約 8 |

（`-t1` の shelxl は 2026-11-24 に、サイクルの部分 168 秒、全体 179 秒。takanawa の `-t1` はサイクルの部分 248 秒。）

- 小さい構造では、shelxl の約 1〜1.6 秒の大半が VM の起動（約 1 秒）で、takanawa は import の約 0.5 秒と、数秒の run の Python のループ、最後の仕事が見える（takanawa の `-t1` は 2243923 で shelxl より短く、2022948 で同じ、1571068 以上で 1.8〜3.1 倍）。
- 2506278 では shelxl は `Sum l.s. matrices` に 46 秒、`Solve l.s. equations` に 12 秒（`-t8`）で、**サイクルの外の時間はほとんど無い**。takanawa は正規行列の組み立て、逆行列、精密化の後の仕事のどれも shelxl より大きい。
- shelxl の `-t8` の伸びは 2.9 倍（179 → 61.8）、takanawa は 1.6 倍（324 → 205）。
- shelxl の速さの理由は調べていない（バイナリの解析はしない）。時間の行（`Sum l.s. matrices` と `Solve l.s. equations` の 2 行がほとんど）から言えることだけを書いた。

## cProfile の上位

`python -m cProfile -o` で回した（`probe_speed_pstats.py` で表示）。cProfile は C++ の中（smtbx、cctbx、scitbx）を 1 つの呼び出しとしてしか見ないので、`data_normal_equations` の中は下の「サイクルの中」（計時を付けた試験）で分けた。

2023249 `-t1`（累積 8.77 秒。import を含む）:

| 累積 秒 | 自分 秒 | 回数 | 関数 |
|---:|---:|---:|---|
| 8.24 | 0.00 | 1 | `job.run` |
| 7.55 | 0.00 | 1 | `job.refine_files` |
| 6.69 | 0.01 | 20 | `Refinement.cycle` |
| 4.86 | 0.00 | 20 | scitbx `normal_eqns_solving.do`（解法の反復） |
| 3.98 | 0.01 | 27 | `StableLeastSquares.build_up` |
| 3.21 | 3.09 | 21 | `normal_eqns.data_normal_equations`（反射のループと BLAS-3） |
| 1.37 | 1.36 | 21 | `Refinement._independent_jacobian`（`as_dense_matrix`） |
| 1.31 | 0.00 | 20 | `Refinement._occupancy_jacobian`（上のほとんど） |
| 1.26 | 1.26 | 22 | smtbx `covariance_matrix`（逆行列） |
| 0.74 | 0.74 | 28 | smtbx `build_normal_eqns`（Fc だけの計算） |
| 0.58 | | 478 | import（`importlib`） |
| 0.44 | 0.00 | 1 | `job._final`（表と su） |
| 0.28 | 0.00 | 1 | `job._difference_map`（Fourier） |
| 0.23 | 0.00 | 1 | `job._fcf_text` |

2506278 `-t1`（累積 341.3 秒）と `-t8`（207.9 秒）:

| 累積 `-t1` | 累積 `-t8` | 回数 | 関数 |
|---:|---:|---:|---|
| 266.1 | 158.0 | 10 | `Refinement.cycle` |
| 184.3 | 87.0 | 11 | `data_normal_equations`（サイクル 10 回 + 最後の共分散 1 回） |
| 79.0 | 75.5 | 12 | smtbx `covariance_matrix`（サイクル 10 回 + 最後に 2 回） |
| 39.6 | 8.5 | 19 | smtbx `build_normal_eqns`（Fc だけの計算） |
| 38.9 | 27.9 | 1 | `job._final` |
| 26.0 | 15.3 | 4 | `Refinement.full_covariance`（最後の正規行列の組み立てと逆行列） |
| 18.1 | 4.1 | 2 | `Refinement.evaluate`（Fc だけの計算を、scale が落ち着くまで） |
| 17.1 | 16.9 | 13 | cctbx `structure_factors_from_scatterers`（直接和。1 スレッド） |
| 10.6 | 10.6 | 3 | `Refinement.fourier_data` |
| 7.7 | 7.6 | 1 | `job._fcf_text` |
| 6.5 | 6.2 | 1 | `Refinement.free_variable_su`（同じ行列の 2 回目の逆行列） |
| 6.4 | 6.3 | 1 | `job._difference_map`（Fourier） |
| 6.2 | 5.9 | 11 | scitbx の Cholesky（`solve`） |
| 3.6 | 3.5 | 11 | `Refinement._independent_jacobian`（`as_dense_matrix`） |
| 3.5 | 3.5 | 1 | `Refinement.r1_after_friedel_merging` |

## サイクルの中と、最後の部分

`probe_speed_phases.py` は、製品の関数を呼ぶ前後に `time.perf_counter` を置き、`data_normal_equations` は同じ内容の複製（反射ごとに区切りを付けたもの）に入れ替える（plain の経路。双晶、EXTI、SWAT、Debye-Waller 補正は元の関数）。2506278（89240 反射、独立パラメータ 2441、全パラメータ 3057）、秒。「包含」の時間（下の行は上の行の中）。`-t1` は静かな再測定（job.run 325.9 秒）。

| 区分 | `-t1` | `-t8` | 呼び出し |
|---|---:|---:|---:|
| **サイクル 10 回**（`Refinement.run`） | 254.6 | 157.0 | |
| ・解法の反復（`solver.do`） | 249.6 | 152.0 | 10 |
| ・・組み立て（`build_up`） | 182.1 | 84.1 | 10 |
| ・・・smtbx の Fc だけの計算 | 38.7（19 回の合計） | 8.7 | |
| ・・・`data_normal_equations` | 176.8（11 回の合計） | 86.1 | 11 |
| ・・・・正規行列の積（BLAS-3） | 128.6 | 37.4 | 11 |
| ・・・・`linearise(h)`（Fc と微分、C++） | 34.0 | 34.4 | 981640 |
| ・・・・Jacobian × 勾配（疎、C++） | 5.2 | 5.2 | |
| ・・・・勾配の numpy の行への写し | 2.5 | 2.6 | |
| ・・・・yo_grad と yc_grad の和（flex、反射ごと） | 5.5 | 5.4 | |
| ・・Cholesky（`solve`） | 5.3 | 5.4 | 10 |
| ・・逆行列（`do_scale_shifts`。su の shift/esd のため） | 62.2 | 62.6 | 10 |
| ・密行列の Jacobian（`_occupancy_jacobian`） | 3.1 | 3.2 | 10 |
| ・サイクルの表（`_make_cycle_tables`） | 0.8 | 0.8 | 10 |
| ・`_setup`（reparametrisation、least squares の object） | 0.6 | 0.6 | 13 |
| **精密化の前** | | | |
| ・読み、model、connectivity（4 回） | 約 4 | 約 4 | |
| **サイクルの後** | | | |
| ・`Refinement.evaluate`（Fc だけの計算を scale が落ち着くまで、2 回） | 17.7 | 4.1 | 2 |
| ・Fourier の差の map（Time profile に載る） | 5.9 | 5.9 | 1 |
| ・`_final`（su、表） | 37.4 | 27.6 | 1 |
| ・・`full_covariance`（正規行列をもう 1 回作る + 逆行列 + 共分散の変換） | 25.1 | 15.2 | 4 |
| ・・`free_variable_su`（同じ行列の逆行列を 2 回目） | 6.2 | 6.3 | 1 |
| ・・`r1_after_friedel_merging`（Fc の直接和） | 3.4 | 3.5 | 1 |
| ・`_fcf_text`（Fc の直接和） | 7.2 | 7.2 | 1 |

- 表の入れ子の注（子の行の和が親より大きくなる理由）: 「smtbx の Fc だけの計算」の 38.7（19 回）は、サイクルの中の 11 回と、サイクルの後の `evaluate` の 8 パス（17.7 秒、`-t1`）の合計。「`data_normal_equations`」の 176.8（11 回）は、サイクルの 10 回と、最後の `full_covariance` の 1 回の合計。だから、この 2 行の和（38.7 + 176.8 = 215.5）は、親の `build_up`（182.1）より大きい。
- **反射のループ**（`linearise` + Jacobian + numpy + 和）は 1 反射あたり 2023249 で 11.9 マイクロ秒、2506278 で約 48.1 マイクロ秒（原子 105 → 435、全パラメータ 659 → 3057、反射 7726 → 89240）。`-t` を増やしても短くならない（`linearise` は GIL を持つ。下の「スレッド」）。
- **逆行列**は P³ で、1 回 2023249（P = 514）で 0.06 秒、2506278（P = 2441）で 6.3〜6.6 秒（107 倍。(2441/514)³ = 107）。scitbx の自前の C++ で 1.6 GFlop/s。Cholesky も P³/3 で 9 GFlop/s。LAPACK（OpenBLAS）の dpotri は同じ Cholesky の因子から 0.099 秒（`-t8`、2506278 の実際の因子）。
- **BLAS-3** は 1 ブロック（2048 反射）で R·P(P+1) flop。OpenBLAS の dsyrk で `-t1` 約 47 GFlop/s（2048 × 2442 で 0.26 秒。M1 の NEON の理論値に近い）、Apple の Accelerate の dsyrk（AMX）で約 250 GFlop/s（0.049 秒）。numpy は `A.T @ A` を dsyrk 相当で計算する（同じ大きさの `A.T @ B` は 2 倍の 0.50 秒、`A.T @ A` は 0.26 秒）。
- **Fc だけの計算**は `build_up` のたびに smtbx が全反射でもう 1 回行う（その後、反射のループで `linearise(h)` が同じ Fc をもう一度計算する。blas3-product.md に書いてある重複）。1 回 2506278 で 2.0 秒（`-t1`）、0.46 秒（`-t8`）。

### Time profile に載らない部分の正体

載らない部分 = elapsed − 6 行の和（2506278 の `-t1` は 323.4 − 256.7 = 66.7 秒、`-t8` は 204.5 − 160.5 = 44.0 秒）。

| 何 | `-t1` 秒 | `-t8` 秒 | 比例するもの |
|---|---:|---:|---|
| `Refinement.evaluate`（Fc だけの計算 × 2 回の合計 8 パス） | 17.7 | 4.1 | 反射数 × 原子 |
| 最後の `full_covariance`: 正規行列をもう 1 回作る（BLAS-3 + ループ）+ 逆行列 + 変換 | 25.1 | 15.2 | R·P² + P³ |
| `free_variable_su`: **同じ行列**の逆行列をもう 1 回 | 6.2 | 6.3 | P³ |
| `_fcf_text`: Fc の直接和（F と F0、反射の対も） | 7.2 | 7.2 | 反射数 × 原子（1 スレッド） |
| `r1_after_friedel_merging`: Fc の直接和 | 3.4 | 3.5 | 同上 |
| `_occupancy_jacobian`: サイクルごとの密行列（2441 × 3057） | 3.1 | 3.2 | P × 全パラメータ |
| サイクルの表、重みの提案、その他 | 約 2 | 約 2 | |
| 合わせて | 約 65 | 約 41 | |

- 2023249（`-t1`、載らない 2.34 秒）: `_occupancy_jacobian` 1.31（**56%**）、`evaluate` 0.21、`_final` 0.41、`_fcf_text` 0.19、Fourier の準備、その他。
- 逆行列の 2 回目（`free_variable_su`）と、Fc の直接和のうち 6 回（Fourier の差の map、.fcf、R1 の三者が、同じ構造の F と F0 を別々に計算する）は、**同じ計算の繰り返し**。
- `_occupancy_jacobian` はサイクルごとに全 Jacobian を密行列にして、占有率の列（多くの構造で 0 列）だけを取る。

## スレッド

### `-t` がどこに効くか（コードで確かめた）

- `src/takanawa/cli.py` の `main` が、numpy と cctbx を import する**前に** `OMP_NUM_THREADS` と `OPENBLAS_NUM_THREADS` を `-t` の値にする。効くのは numpy の BLAS（OpenMP 版 OpenBLAS）、つまり**正規行列の積 `design.T @ design` だけ**。
- `job._set_threads` が smtbx の `build_normal_equations.available_threads` を `-t` の値にする。効くのは smtbx の Fc だけの計算（C++ の `boost::thread` で反射を等分する。`least_squares.h`）だけ。`build_design_matrix.available_threads` は使っていない。
- ほかに `-t` が効く所は無い。
  - **反射のループ**（`linearise(h)`）: boost.python の呼び出しで GIL を持ったまま。6000 反射を 1、2、4、8 本の Python のスレッドで回すと、1 反射あたり 5.9 マイクロ秒で全部同じ（`probe_speed_kernel.py gil`）。スレッドでは速くならない。
  - **逆行列と Cholesky**: scitbx の packed 形式の C++（BLAS を使わない）。直列。
  - **Fc の直接和**（Fourier、.fcf）: cctbx の `structure_factors_direct.h` に `#pragma omp parallel for` があるが、conda の cctbx-base は OpenMP 無しでビルドされている（`omptbx.have_omp_h` が False、`omptbx.env.num_threads` が `OMP_NUM_THREADS=3` でも 1）。直列。
- `-t` を付けないときは、OpenBLAS は全コア（8）、smtbx は `physical_concurrency`（8）で、`-t8` と同じ。

### 実測

2506278（秒、1 回ずつ）。

| `-t` | wall | 比（`-t1` / `-t`） | CPU 時間 / wall | 2023249 wall | 2244034 wall |
|---:|---:|---:|---:|---:|---:|
| 1 | 323.95 | 1.00 | 1.00 | 8.30 | 3.88 |
| 2 | 246.84 | 1.31 | 1.34 | 7.54 | 3.70 |
| 4 | 208.70 | 1.55 | 1.65 | 7.15 | 3.54 |
| 8 | 205.03 | 1.58 | 2.33 | 7.28 | 3.57 |
| shelxl 1 → 8 | 179 → 61.8 | 2.90 | | 2.66 → 1.92 | 1.57 → 1.43 |

`-t1` から `-t8` で、各部分の伸び（2506278）:

| 部分 | `-t1` | `-t8` | 倍率 |
|---|---:|---:|---:|
| BLAS-3（dsyrk） | 128.6 | 37.4 | 3.4 |
| smtbx の Fc だけの計算 | 38.7 | 8.7 | 4.4 |
| 反射のループ | 47.2 | 47.6 | 1.0 |
| 逆行列 | 75.2 | 75.6 | 1.0 |
| Cholesky | 5.3 | 5.4 | 1.0 |
| Fc の直接和 | 17.0 | 16.9 | 1.0 |
| その他 | 14 | 13 | |

- 直列の部分が `-t1` で 158 秒（49%）あり、Amdahl の限界は 2.0 倍。測った 1.58 倍は、並列の部分（167 秒）が 3.7 倍に伸びた計算（158 + 167 / 3.7 = 203 秒）と合う。
- `-t4` と `-t8` はほぼ同じ。M1 の性能コアは 4 つで、BLAS-3 は効率コアでは伸びない。CPU 時間 / wall は `-t8` でも 2.3（8 コアのうち 2.3 コアぶんしか使っていない）。

## 起動と import

`python -X importtime -m takanawa.cli 2243923_ls0 -t1`（L.S. 0 にした 2243923。`probe_speed_importtime.py`）。process の wall 0.66 秒のうち、import（`takanawa.job`）の累積が 0.48 秒、残りの 0.14 秒が仕事。

| 累積 ms | 自分 ms | モジュール |
|---:|---:|---|
| 481 | 1.4 | `takanawa.job`（全部） |
| 228 | 0.7 | `takanawa.cellsummary` → `takanawa.fcf` → `cctbx.miller`（187）→ `cctbx.crystal`（139）→ `scitbx.cubicle_neighbors`（**自分 125**） |
| 127 | 0.5 | `takanawa.adp` |
| 87 | 0.3 | `takanawa.torsion` → `takanawa.shelx.hydrogens` |
| 85 | 0 | `smtbx.refinement.constraints` → `smtbx.refinement.least_squares`（64）→ `cctbx.geometry_restraints`（37） |
| 39 | 0.9 | `numpy` |
| 32 | 13 | `libtbx.load_env` |

- 全体の import 0.5 秒のうち、約 0.13 秒は `scitbx.cubicle_neighbors` の自分の時間（拡張モジュールの読み込み）。自前のコードの import は小さい。
- 最小の入力の全体（秒、5 回、wall）: env 版 0.62〜0.70、実行ファイル（フォルダの形）0.74〜0.83。2243923（L.S. 10）は env 版 0.85、実行ファイル 1.02〜1.10。2022948 は env 版 1.04、実行ファイル 1.19〜1.25。**実行ファイルは env 版より 0.1〜0.2 秒遅い**（起動 0.60〜0.69 秒、env 版 0.49 秒）。
- 実行ファイルの起動の遅れは 0.1〜0.2 秒で、shelxl の VM の起動（約 1 秒）より短い。小さい構造の全体を縮める余地は、import の遅延（`fcf` や `cctbx.crystal` を必要なときまで読まない）で 0.1〜0.2 秒程度と見込むが、試していない。

## BLAS と LAPACK の速さ

`probe_speed_blas.py THREADS 2442 2048`（2048 反射のブロック、P = 2442。静かな機械、秒）。

| 計算 | OpenBLAS（numpy、scipy）`-t1` | `-t8` | Accelerate `-t1`（`VECLIB_MAXIMUM_THREADS`） | `-t8` | scitbx |
|---|---:|---:|---:|---:|---:|
| `design.T @ design`（dsyrk、12.2 GFlop） | 0.262（47 GFlop/s） | 0.072（170） | 0.049（251） | 0.050（246） | |
| Cholesky（dpotrf、4.9 GFlop） | 0.120 | 0.066 | 0.035 | 0.035 | 0.532（9 GFlop/s） |
| Cholesky の因子から逆行列（dpotri、9.7 GFlop） | 0.248 | 0.105 | 0.114 | 0.122 | **6.24**（1.6 GFlop/s） |

- Accelerate の dsyrk は numpy のものと 2.3e-15（相対）で一致、Accelerate と scipy の逆行列は 2e-13（相対、最大値に対して）。
- 逆行列は scitbx が OpenBLAS の LAPACK より 25〜60 倍遅い。

## cctbx と smtbx の部品（D82）

| 部品 | 結果 |
|---|---|
| smtbx `build_normal_equations`（C++、`boost::thread`、`available_threads`、`may_parallelise`） | **使っている**（Fc だけの計算）。並列に伸びる。 |
| smtbx `build_design_matrix`（同じ並列） | 設計行列を作るが、同時に `normal_equations.add_equation`（BLAS-2、反射あたり O(P²)）も呼ぶ。省く指定が無い（`least_squares.h`、blas3-design-matrix.md）。反射ごとの Python のループの代わりにはならない。 |
| smtbx / scitbx の BLAS-3 のクラス（`non_linear_ls_with_separable_scale_factor_BLAS_3`） | `fast_linalg` が要る。conda の cctbx-base に無い（`import fast_linalg` が `ModuleNotFoundError`。D1）。 |
| cctbx の Fc の直接和の OpenMP（`structure_factors_direct.h:155`） | コードはあるが conda のビルドは OpenMP 無し（`omptbx.have_omp_h` が False）。 |
| smtbx の `build_up` の `f_calc`（`least_squares.py:115`。各サイクルで並列に作る） | cctbx の直接和（17 秒、1 スレッド）の一部を置き換えうる。ただし .fcf は Friedel の対と F0 も要るので全部は置き換えられない。値の最後の桁が変わる恐れがある。 |
| cctbx の FFT の Fc（`algorithm="fft"`） | 速いが近似（値が変わる）。 |
| `scitbx.linalg` | packed の Cholesky と逆行列は BLAS を使わない C++（9、1.6 GFlop/s）。LAPACK は SVD と固有値（`lapack_dgesvd`、`lapack_dsyev`）だけで、`dpotrf`、`dpotri` は無い。 |
| numpy / scipy | 同じ OpenBLAS（OpenMP 版）。**scipy 1.18.1 は env にあり、今の実行ファイルにも入っている**（`_internal/scipy/linalg/_flapack*.so`。`takanawa.spec` が明示したものではなく、cctbx の import で入った）。`environment.yml` には無いが、cctbx-base 2026.9 の依存として入る（`env/conda-meta/cctbx-base-*.json` の depends）。製品は今 scipy を import していない。`scipy.linalg.lapack.dpotri` は BSD で、D12 と合う。P-2 で `environment.yml` に明記する。 |
| Apple Accelerate | macOS の system framework（同梱しない）。`ctypes` で `cblas_dsyrk`、`dpotrf_`、`dpotri_` が呼べる。conda-forge には `libblas 3.9.0 *newaccelerate` の osx-arm64 のビルドがある（`micromamba search`、2026-11-25）ので、`environment.yml` の BLAS を替える道もある（この調べでは env を替えていない）。 |
| Python のスレッド | GIL あり。`linearise` が GIL を持つので、スレッドでは並列にならない。 |

## 直し方の案

実測は 2506278 と 2023249 を中心に、`probe_speed_proto.py`（製品の関数を実行中に差し替える。**製品のコードは変えていない**）で、出力は `probe_speed_compare.py`（.res、.lst、.fcf、標準出力を、時刻・時間・メモリの行を除いて比べる）。

### 案 1（小）: 逆行列を LAPACK に、繰り返しをやめる、密行列の Jacobian をやめる

何を変えるか（3 つは別々に直せる）:

1. **逆行列**（`refine.py` の `StableLeastSquares.covariance_matrix` が呼ぶ smtbx の `covariance_matrix` の中の `scitbx.linalg.inverse_of_u_transpose_u`）を、同じ Cholesky の因子（`step_equations().cholesky_factor_packed_u()`）から `scipy.linalg.lapack.dpotri` で作る。解法（scitbx の Cholesky）は替えないので、特異な行列の `cholesky.failure` の扱いも同じ。packed と密行列の変換は `np.triu_indices` の索引（P = 2441 で約 3 M 要素）。
2. **同じ計算の繰り返し**: 最後の逆行列は 2 回作っている（`full_covariance` と `free_variable_su`）。最後の構造の F と F0（Fc の直接和。`dwcut.structure_factors` 経由の 12 回のうち 6 回は同じ計算）も、Fourier の差の map、.fcf、R1 で別々に作っている。最後の構造（モデルの状態）ごとに 1 回にする。
3. **`_occupancy_jacobian`** は占有率の列だけを疎な Jacobian（`jt * 単位ベクトル`）から取る（`free_variable_gradients` と同じ方法）。

見込みの速さ（測った時間の内訳から。括弧の中は試作の実測）:

- 逆行列: 2506278 で 12 回 × 6.3〜6.6 秒 = 75 秒 → 11 回 × 約 0.3 秒（dpotri は `-t1` で 0.25 秒、`-t8` で 0.1 秒。packed と密行列の変換を含む）。`-t1` −72 秒、`-t8` −72 秒。この −72 秒には、2 回目の逆行列（同じ行列）をやめた分を含む。dpotri にしたあとは、2 回目をやめて減るのは約 0.3 秒だけ。
- 繰り返し: Fc の直接和 −8 秒（12 回のうち 6 回。試作の実測）。2 回目の逆行列は上の −72 秒に入っているので、ここには数えない。
- 密行列: −3.2 秒（2023249 では 1.3 秒、全体の 17%）。
- **試作（3 つ全部、2506278）: `-t1` 323.4 → 243.1 秒、`-t8` 204.5 → 120.2 秒。2023249 は `-t1` 7.81 → 5.32 秒、`-t8` 6.72 → 4.22 秒**（下の表に全入力）。逆行列と繰り返しの 2 つ（密行列の前）は `-t1` 246.1 秒、`-t8` 123.0 秒。
- **7 入力 × `-t1`、`-t8` の 14 の run の全部で、.res、.lst、.fcf、標準出力が 0 行の違い**（2244034 は、元の run の `-t1` と `-t8` の間には .lst の違いがあるが、案 1 の run は `-t1` と `-t8` の両方で元の run と 0 行の違い）。

手間: 小。3 つで 1 ステップ（Sonnet）か、逆行列だけを先に 1 つ（Haiku）。scipy は `environment.yml` に明記する。`scipy.linalg` の import の時間を測り、要るときに import する（小さい構造の起動を延ばさない）。smtbx の関数を丸ごと差し替えず、`StableLeastSquares.covariance_matrix` の側で置き換える。

出力が変わる恐れ: 逆行列は同じ Cholesky の因子から作るので、scitbx の値との差は、`sqrt(inv_ii inv_jj)` を基準にして 3.9e-15（P = 514）、7.7e-15（P = 2441）。この逆行列は su のためだけでなく、各サイクルの shift の縮め（`do_scale_shifts`、LIMSE による）と収束の判定（`max_shift_over_su`）にも入る。相対で 1e-15 の桁ほど変わりうるので、LIMSE が効くサイクルや収束の判定の境目では shift と精密化の道筋が変わりうる（今の `-t` の揺れと同じくらいの大きさ）。試作の 14 の run は 0 行の違い。確かめ方: 既存の回帰試験（`-m slow` の全部）と、保存した出力との比べ、shelxl との比べ合わせ。**繰り返しの除去と密行列は、数値が同じ**（同じ関数を同じ引数で 1 回だけ呼ぶ）。和の順は変えない。

### 案 2（中）: 反射のブロックを fork したプロセスに分ける（POSIX のみ）

何を変えるか: `normal_eqns.data_normal_equations` の、反射のブロックのループを、`os.fork` した W 個のプロセス（`-t` の値）に連続したブロックの区間ずつ分ける。各プロセスは自分の区間の設計行列を作り（`linearise`、Jacobian、numpy）、`design.T @ design` を 1 スレッドの BLAS で自分の P × P の行列に足し、共有メモリ（無名の `mmap`）に書く。親は W 個の部分和を区間の順に足す。`yo_grad` と `yc_grad` の和は、反射ごとの flex の足し算をやめ、ブロックごとに `np.add.accumulate`（区間の中は元の順で足す）にする。Windows には fork が無いので直列のまま。

見込みの速さ: 2506278 の `-t8` で、ループ（47.6 秒）と BLAS-3（37.4 秒）の 11 回の組み立ては 1 回 7.8 秒（ループ 4.3 + 積 3.4）→ **3.4〜4.0 秒**（`probe_speed_kernel.py fork`。和に BLAS を使った版で W = 4: 4.4 秒、W = 6: 3.9 秒、W = 8: 3.4 秒、W = 12 と 16: 3.3 秒。元の順の和（試作の形）の W = 8 は 4.0 秒）。**試作（案 1 の上、`-t8`）: 123.0 → 85.7 秒**。.res、.lst、.fcf は 0 行の違い。`-t1` には効かない（案 3 を参照）。小さい構造では fork が重い（2243923 の `-t8` で elapsed 0.36 → 0.41 秒）ので、仕事が小さいときは fork しない。

手間: 中（2〜3 ステップ。fork の部品と単体試験、`-t` の意味（ワーカーの数）、Windows と小さい構造の直列への切り替え、EXTI、SWAT、双晶、Debye-Waller 補正の経路は従来のまま）。

出力が変わる恐れ:

- 浮動小数の和の順が変わる。部分和を足す結びつきが W に依存する。2506278 の 1 回の組み立て（W = 8）で、直列との正規行列の最大の差は相対 2.3e-15、右辺の最大の差は相対 1e-10（区間の中を元の順で足しても同じ。右辺は相殺する差 `yo − k·yc` を含むので、blas3-product.md の 5.7e-12 より大きい）。それでも 2506278 と 2023249 の .res、.lst、.fcf は 0 行の違い。2244034 の `-t8` の .lst の 6 行（収束した後のサイクルの `Max. dU` の原子名と `-0.000`）は、fork と Accelerate を重ねた run で出た（下の表）。案 2 だけ（fork と OpenBLAS）の run は 2506278 にしかなく、小さい入力では測っていない。**ただし結果が `-t` に依存する（今の出力は、収束後のサイクルの .lst の揺れを除いて `-t` で変わらない）**。
- fork は、スレッドを持つプロセス（OpenBLAS のスレッド）から呼ぶと、Python 3.14 が `DeprecationWarning` を出す。ワーカーは 1 スレッドの BLAS（`openblas_set_num_threads(1)`）と C++ だけを使い、試作の fork の run 19 回（6 入力。全部の run 13 回と、組み立てだけの試験 6 回）でハングは無かったが、Python が保証する形ではない。
- メモリ: 親 + 8 ワーカーの RSS の合計 2754 MiB（2.69 GiB。共有ページを重ねて数える。env 版の `-t8` は 0.98 GiB）。
- 共有の領域は W × P² × 8 バイト（P = 2442、W = 8 で約 380 MB）で、P² に比例する。
- 試作は BLAS を 1 スレッドにするのに `libopenblas.0.dylib` を名指しで開く（`probe_speed_proto.py:121`）。Linux ではこの名前が無いので見つからず、黙って素通りする（BLAS は 1 スレッドにならない）。Linux の conda の OpenMP 版 OpenBLAS（libgomp）は、fork の後の子で OpenMP を使うと止まることが知られている。だから「Linux で動くはず」は根拠が弱い（確かめていない）。
- macOS でも、Apple は fork の後の子で Accelerate や GCD を使うことを保証していない（Python が macOS の multiprocessing の既定を spawn にした理由）。案 2 と案 3 を重ねた試作は、まさにこの形。
- fork の `DeprecationWarning` は標準エラー出力に出る（試作では grep で除いた）。製品では出さない工夫（`warnings` の抑制か、fork の前に BLAS のスレッドを止める）が要る。
- 確かめ方: 直列との差（正規行列と右辺、相対）を単体試験にする。保存した出力の .res、.fcf を比べる。

### 案 3（中）: BLAS-3 を Apple の Accelerate（AMX）に

何を変えるか: `normal += design.T @ design` を `cblas_dsyrk` に（上三角だけ足す）。2 通り。

- (a) `ctypes` で Accelerate の `cblas_dsyrk` を呼ぶ。macOS だけ（それ以外は numpy のまま）。20 行ほど。
- (b) `environment.yml` の BLAS を `libblas=*=*newaccelerate` にする（osx-arm64）。numpy と scipy の BLAS と LAPACK が Accelerate になり、`A.T @ A`（dsyrk）は直さずに速くなる。ただし製品の逆行列は scitbx の BLAS を使わない C++ のままなので、dpotri にする案 1 は別に要る。`cli.py` は `VECLIB_MAXIMUM_THREADS` を設定しないので、Accelerate では `-t` が効かなくなる。`environment.yml` は全部のプラットフォームで共通なので、Mac だけの指定には別の書き方が要る。実行ファイルの要る macOS の版が上がるかもしれない（確かめが要る）。D1・D12 とは食い違わない。環境の変更なので、持ち主の了承が要る。この調べでは試していない。

見込みの速さ: dsyrk 1 ブロック（2048 × 2442）の 0.262 秒（OpenBLAS、1 スレッド）→ 0.049 秒（Accelerate、5.4 倍）。8 スレッドでは OpenBLAS 0.072 秒、Accelerate 0.050 秒（AMX は性能コアの組に 1 つで、スレッドを増やしても伸びない。上の「BLAS と LAPACK の速さ」）。**試作（案 1 の上）: `-t1` 246.1 → 171.2 秒**（密行列と合わせて 168.0 秒）。`-t8`（Accelerate のスレッドのみ、fork 無し、`--sparse-occupancy` 付き）は 135.4 秒で、同じ `--sparse-occupancy` の案 1 の `-t8`（120.2 秒）より約 15 秒遅い（比べた OpenBLAS の 123.0 秒は `--sparse-occupancy` 無しの run）。AMX は性能コアの組に 1 つで、スレッドを増やしても伸びない。この試作では和をまとめる numpy の作業のぶん重い。案 2 の上では 85.7 → 80.7 秒（ワーカーが AMX を取り合う）。

手間: 小（a）。

出力が変わる恐れ: BLAS の和の順が変わる（正規行列の相対差 2.3e-15）。2506278 は、Accelerate だけの `-t1`（`--sparse-occupancy` 無し）と `-t8`（`--sparse-occupancy` 有り、fork 無し）で、.res、.lst、.fcf、標準出力が 0 行の違い。ただし 2244034 の `-t1` は .lst の 40 行（収束した後のサイクルの `Max. dU` の原子名と `Maximum` の名指し）、2022948 の `-t1` は .lst の 2 行（`Deepest hole` の x = 0.0000 と 1.0000）が違った。（数え方は P-3 の節で訂正した: 厳密に数えると、`-` と `+` の合計で 40 行は 10、2 行は 2。本数はその半分）どちらも fork の無い `-t1` の run なので、案 3 だけで起きた。Linux と Windows の CI では numpy の BLAS のままなので、プラットフォームによって最後の桁が違いうる（今も Linux と Mac で起こりうる、同じ種類）。

### 案 4（大、試作せず）: Fc と微分を numpy で自前に（反射のループの置き換え）

反射のループ（`-t8` で 47.6 秒、23%）と Fc だけの計算（`-t1` で 38.7 秒）を、numpy でブロックごとにベクトル化する。**decisions D51「全原子の構造因子の自前化はしない」を改める必要があり、特殊位置、異常分散、riding の Jacobian の対応を全部持つ**ので、試作はしていない。見込みは言えない。

### 試作の結果（まとめ）

秒、`job.run` の elapsed（元の run の `Total elapsed time` と同じ範囲）。「案 1」は逆行列 + 繰り返し + 密行列、「全部」は案 1 + 案 3（Accelerate）+ 案 2（fork。`-t8` のみ）。出力は元の run の .res、.lst、.fcf、標準出力との違いの行数（時刻、時間、メモリの行を除く）。

| 入力 | `-t` | 今 | 案 1 | 全部 | 出力の違い（案 1、全部） |
|---|---:|---:|---:|---:|---|
| 2506278 | 1 | 323.4 | 243.1 | **168.0** | 0 行、0 行 |
| 2506278 | 8 | 204.5 | 120.2 | **76.9** | 0 行、0 行 |
| 2023249 | 1 | 7.81 | 5.32 | 4.95 | 0 行、0 行 |
| 2023249 | 8 | 6.72 | 4.22 | 4.05 | 0 行、0 行 |
| 2244034 | 1 | 3.40 | 2.29 | 2.15 | 0 行、.lst の 40 行（合計 48 行。案 3 だけで起きる。収束後のサイクルの `-0.000`、`Max. dU` の原子名） |
| 2244034 | 8 | 3.08 | 2.06 | 1.83 | 0 行、.lst の 6 行（合計 12 行。fork と Accelerate を重ねた run。収束後のサイクルの `Max. dU` の原子名と `-0.000`） |
| 2243787 | 1 | 1.72 | 1.48 | 1.44 | 0 行、0 行 |
| 2243787 | 8 | 1.51 | 1.32 | 1.08 | 0 行、0 行 |
| 1571068 | 1 | 1.64 | 1.40 | 1.36 | 0 行、0 行 |
| 1571068 | 8 | 1.37 | 1.17 | 1.01 | 0 行、0 行 |
| 2022948 | 1 | 0.54 | 0.46 | 0.48 | 0 行、.lst の 2 行（合計 4 行。案 3 だけで起きる。`Deepest hole` の x = 0.0000 と 1.0000。周期で同じ点） |
| 2022948 | 8 | 0.52 | 0.44 | 0.50 | 0 行、0 行 |
| 2243923 | 1 | 0.37 | 0.28 | 0.26 | 0 行、0 行 |
| 2243923 | 8 | 0.36 | 0.28 | 0.41（fork の重さ） | 0 行、0 行 |

2506278 の `-t1`、`-t8` の部分的な組み合わせ（逆行列 + 繰り返しまで。密行列の前）:

| 組み合わせ | `-t1` | `-t8` |
|---|---:|---:|
| 今 | 323.4 | 204.5 |
| 逆行列 + 繰り返し（案 1 の 2 つ） | 246.1 | 123.0 |
| + Accelerate の dsyrk（案 3） | 171.2 | 135.4（fork 無し） |
| + fork 8 | | 85.7 |
| + fork 8 + Accelerate | | 80.7 |
| + 密行列の除去（= 全部） | 168.0 | 76.9 |

- 表の注: `-t8` の 135.4 と 76.9 は `--sparse-occupancy` 付き。123.0、85.7、80.7 は付き無し。同じ条件の案 1 の `-t8` は 120.2 秒で、Accelerate を足すと 135.4 秒と約 15 秒遅い。上の表の 85.7（fork 8、`protoq.log`）は、比べの道具を直す前に取った run で、.lst の 2 行の違いは「経過秒」の行の桁のずれ（中身の違いではない）。ここだけ、以下の「0 行」の書き方と食い違う。
- 案 1 は 14 の run の全部で、.res、.lst、.fcf、標準出力が 0 行の違い。**案 1 の run は 2244034 でも 0 行の違い**（案 1 の `-t1` は元の `-t1` と、案 1 の `-t8` は元の `-t8` と 0 行の違い。`-t` の間の .lst の揺れは案 1 でも残る）。
- 全部（案 2 と案 3 を足した run）は、.res と .fcf が 14 の run の全部で 0 行の違い。.lst の違いは 2 入力だけで、2244034 の `-t1` の 40 行は案 3 だけで起き、`-t8` の 6 行は fork と Accelerate を重ねた run で起きた（収束した後のサイクルの揺れで、env 版の `-t1` と `-t8` の間にすでにある種類）。2022948 の `-t1` の 2 行は案 3 だけで起きた（`Deepest hole` の x = 0.0000 と 1.0000。周期の同じ点）。（数え方は P-3 の節で訂正した: 厳密に数えると、`-` と `+` の合計で 40 行は 10、6 行は 6、2 行は 2。本数はその半分）この 2 つが「印字の揺れの中」かは持ち主に聞く（P-2 の基準）。
- 案 1 の逆行列の差: 同じ Cholesky の因子から `dpotri` と scitbx で作った逆行列は、`sqrt(inv_ii inv_jj)` を基準にして 3.9e-15（2023249、P = 514）、7.7e-15（2506278、P = 2441）。解（step）は LAPACK の `dpotrs` と scitbx で相対 8.8e-14、5.1e-13。
- 2506278 の `-t8` の「全部」の残り（cProfile、79.5 秒）: ワーカーの待ち 42.1（組み立て 11 回、1 回 3.8 秒）、smtbx の Fc だけの計算 8.6、Fc の直接和 8.5、Fourier の差の map 6.3、Cholesky 5.9、最後の表 5.2、`evaluate` 4.2、`_fcf_text` 2.6。次に効くのは、ワーカーの待ち（効率コアに合わせた割り当て）と Fc の直接和（並列化）、Cholesky の LAPACK 化（5.9 → 約 0.5 秒）。

## おすすめ

**案 1 を P-2 にすることをおすすめする。**

- 出力が変わらない。試作の 14 の run の全部で .res、.lst、.fcf、標準出力が 0 行の違い（和の順は変えない。逆行列だけが LAPACK の別の計算で、同じ因子からの差は 7.7e-15 以下）。ただし逆行列は shift の縮めと収束の判定にも入るので、LIMSE が効くサイクルや収束の境では道筋が変わりうる（相対 1e-15 の桁。今の `-t` の揺れと同じくらい）。試作の 14 の run では出なかった。
- 一番大きい 1 つ（逆行列、`-t8` の 37%、`-t1` の 23%）と、無駄な繰り返し（Fc の直接和、2 回目の逆行列、密行列）を、小さい手間で取る。2506278 の `-t8` を 204.5 → 120.2 秒（−41%）、`-t1` を 323.4 → 243.1 秒（−25%）、2023249 を `-t8` で 6.7 → 4.2 秒（−37%）、`-t1` で 7.8 → 5.3 秒（−32%）にする。小さい構造（2000 反射以下）の効きは小さい（0.1〜0.2 秒）。
- 案 2 と案 3 は、案 1 の上でさらに大きく速くなる（合わせて `-t1` 168 秒、`-t8` 76.9 秒。shelxl は 179 秒、61.8 秒）が、和の順が変わり（`-t` で最後の桁が変わりうる、プラットフォームで違いうる）、fork は POSIX 限定で、Accelerate は macOS 限定（環境の BLAS の替えは持ち主の了承）。案 1 の後に、shelxl との差をどこまで詰めたいかで決める。

## 持ち主に決めてほしいこと

1. **P-2 を案 1 にしてよいか**（おすすめ）。3 つ（逆行列、繰り返し、密行列）を 1 ステップにするか、逆行列だけ先にするか（3 つとも別々に直せて、別々に確かめられる）。
2. 案 2（fork。`-t` の意味がワーカーの数になる。結果が `-t` に依存する。Windows は直列のまま）と案 3（Accelerate: (a) ctypes か (b) 環境の BLAS の切り替え）を、案 1 の後に進めるか。(b) は環境の変更で、持ち主の了承が要る。
3. 案 4（Fc の自前化。D51 を改める）は、案 2 と案 3 の後でも shelxl との差が大きいときだけ考える。
4. .lst の違いを「印字の揺れの中」としてよいか。案 3（Accelerate）の `-t1` では、2244034 の 40 行（収束後のサイクルの `Max. dU` の原子名や `Maximum` の名指し）と 2022948 の 2 行（`Deepest hole` の x = 0.0000 と 1.0000）が違う。（数え方は P-3 の節で訂正した: 厳密に数えると、`-` と `+` の合計で 40 行は 10、2 行は 2、6 行は 6。本数はその半分）案 2（fork）と案 3 を重ねた `-t8` では、2244034 の 6 行（収束後の `Max. dU` の原子名と `-0.000`）が違う（案 2 だけの小さい入力の run は無い）。案 1 だけなら、この違いは出ない。

## 分からなかったこと

- shelxl の `-t1` の Time profile の行ごとの内訳（今回は 1 本も回していない。サイクルの部分 168 秒と全体 179 秒は 2026-11-24 の値）。shelxl の速さの理由（バイナリは調べない）。
- Linux と Windows の測り。fork が Linux で動くかは確かめていない（BLAS の名指しの問題と、libgomp の問題があり、「動くはず」は根拠が弱い。上の案 2）。Windows では直列のまま。
- 環境の BLAS を `newaccelerate` に替えたときの全体（`ctypes` の dsyrk と dpotrf、dpotri しか測っていない）。AMX は 8 スレッドでも 1 スレッドと同じ速さで、`-t8` では案 3 の効きが小さい。
- 双晶、EXTI、SWAT、Debye-Waller 補正、restraint の線形な経路（`linear_covariance`）での試作。案 1 の逆行列、繰り返し、密行列は、どの経路も通る共通の部分なので、効くはずだが測っていない。案 2 の `data_normal_equations` の複製は plain の経路だけで、ほかは元の関数に戻す。
- fork のワーカーへの仕事の割り当て（連続した区間の等分）は、効率コアが遅いぶん偏りうる。W = 8 と 12 でほぼ同じ（3.4、3.3 秒）なので小さいが、動的な割り当ては和の順を非決定にする。
- 2506278 より大きい構造（P が大きくなると逆行列が P³、BLAS-3 が R·P²）。
- 案 1 の `fc-cache` は、試作では F と F0 を (原子のパラメータ、miller 指数の先頭 50 個) の鍵で覚えた。試作の `--fc-cache` は同じ object を返すので、呼んだ側がその中を書き換えると、次の呼び出しに書き換えた値が渡る。製品では写しを返すか、`job.py` で 1 回計算して渡す形にする（モデルの状態を表す鍵でもよい）。試作は `held`（強く負の U）のある構造では覚えていない（`probe_speed_proto.py:230`）ので、その構造では効かない。

## P-2（案 1）の結果（step P-2、2026-11-25）

持ち主の決定（2026-11-25、spec D-127、issue takanawa_private#1）: P-0 の案 1 だけを製品に入れた（案 2 の fork と案 3 の Accelerate はしない）。**精密化の値と出力は変えない。** ブランチ `perf/p2-inverse-repeats`（main eba11fe1 から）。測りは P-0 と同じ機械（Apple M1、16 GB、macOS、Python 3.14.8、numpy 2.5.4、OpenBLAS 0.3.34、scipy 1.18.1、cctbx-base 2026.9）と、P-0 の 7 入力（`out/p0/in/`）。作業用の出力は `out/p2/`（git の外）。

### 要約

- **出力は変わらない**。7 入力 × `-t1`・`-t8`（14 の run）で、main の `src` とこのブランチの `src` の .res・.lst・.fcf・標準出力（時刻・日付・経過秒・メモリと Time profile の行を除く）が **0 行の違い**。保存した 40 入力（`out/listing-survey/` の 28 と `out/l6survey/` の 12）の `t.lst`・`t.res`・`t.fcf`・標準出力も 0 行の違い。dpotri を P < 400 の入力にも使うよう強いた run（7 入力のうち小さい 5 入力 × `-t1`・`-t8` の 10 run と、40 入力）も 0 行の違い。速さを測った 43 組（3 回ずつ + 最小の入力 5 回 + 2506278）の出力も 0 行。
- **速さ**（wall、静かな機械、main → このブランチ）: 2506278 は `-t8` 204.75 → **119.47 秒**（−42%）、`-t1` 326.19 → **242.14 秒**（−26%）。2023249 は `-t1` 8.33 → 5.91 秒（−29%）、`-t8` 7.16 → 4.86 秒（−32%）。2244034 は −23%、1571068 と 2243787 は −10〜15%、小さい 2 入力は −0.01〜0.11 秒。P-0 の見込み（2506278 の `-t8` 約 120 秒、`-t1` 約 243 秒、2023249 の `-t1` 約 5.3 秒）のとおり（5.3 は `job.run` の elapsed の値で、wall では約 5.8 秒。実測は elapsed 5.41、wall 5.91 秒）。
- **最小の入力（2243923、L.S. 0）の全体の時間は延びない**: 0.68 → 0.62 秒（5 回ずつの中央値）。この差は起動の揺れの範囲（main 0.61〜0.69、P-2 0.60〜0.75 秒）で、減ったとは言えない。L.S. 0 は逆行列を作らないので scipy を import しない。サイクルのある小さい入力（2243923、L.S. 10）が延びないように、P < 400 は scitbx の逆行列のままにした（dpotri を全部の P に使うと 0.75 → 0.90 秒。下の「scipy の import」）。
- **ピークのメモリ**（レビューの直しの後）: 物理フットプリントのピーク（実際に使うメモリ）は、2506278 では main と同じ（`-t1` で 202 → 201 MiB、`-t8` で 437 → 442 MiB）。P ≥ 400 の小さい構造は scipy の import の分 +10〜17 MiB（2023249 の `-t1` 78 → 88、`-t8` 82 → 99 MiB）。maxrss（RSS のピーク）は main より増える: 2506278 の `-t1` 773 → 970 MiB（+26%）、`-t8` 982 → 1076 MiB（+9.5%）、2023249 の `-t1` 210 → 233、`-t8` 230 → 242 MiB（前の P-2 は 1047、1142、242、252）。増えの大部分は、macOS の malloc が free した大きい領域を `Reusable` として RSS に残すこと（下の「ピークのメモリ」）。
- 試験: 全体（`pytest -q`）**5450 passed、18 skipped、2 xfailed、0 failed**（1 時間 7 分）、slow の全部（`-m slow`）**591 passed、16 xfailed、0 failed**（24 分 37 秒）。

### 変えた所

1. **逆行列**（`src/takanawa/inverse.py`、新しい）。`StableLeastSquares.covariance_matrix`（`refine.py`）が、smtbx の `covariance_matrix(normalised_by_goof=False)` と同じ手順（解いていなければ `solve()`、因子から逆行列、`/= sum_w_yo_sq()`、Jacobian の変換、`covariance_scale()`）を自分でして、逆行列だけ `inverse.KeptInverse` に替えた。smtbx・scitbx のモジュールの属性は書き換えない。
   - `inverse_of_packed_u`: 解法と同じ Cholesky の因子（`step_equations().cholesky_factor_packed_u()`、packed の上三角、行の順）を、行ごとのスライスの写し（`dense[i, i:] = packed[o:o+n-i]`）で列順の密行列に写し、`scipy.linalg.lapack.dpotri(lower=0, overwrite_c=1)` で逆行列を作り、上三角を行ごとに packed の `flex.double` に足す。`np.triu_indices` の index の配列と `lru_cache` は無い（レビューの直し。ピークのメモリを減らす。値は前の形とビットまで同じ）。P = 2441 で 0.115 秒（`-t8`。`-t1` は 0.26 秒。変換を含む。前の形と同じ速さ。scitbx は 6.2 秒）。
   - **`info` が 0 でないとき**（因子の対角に 0。dpotri が逆行列を作れない）は None を返し、scitbx の関数に回す。scitbx はこのとき例外を出さず nan と inf を返すので、答えは今のまま（`test_a_zero_on_the_diagonal_of_the_factor_is_left_to_scitbx`）。特異な正規行列は、その前の Cholesky（scitbx、今のまま）が `cholesky.failure` で止まるので、dpotri には届かず、`full_covariance` と `free_variable_su` が最後のサイクルの行列に戻る分岐も今のまま。DAMP（`covariance_damped`）と restraint・origin・regularize の行は、逆行列の前の正規行列に入る（`build_up`、`_build_covariance_of`）ので、触れていない。`linear_transform` の経路（`np.linalg.inv`）も今のまま。
   - **同じ因子の逆行列は 1 回**: `KeptInverse` が、因子の大きさとバイト列の 128 bit の blake2b（0.04 秒、P = 2441。64k 要素ずつ）を覚え、同じなら前の逆行列の写し（覚える写しは 1 つ、P = 2441 で 23.8 MB）を返す（呼んだ側の `/=` が次に渡らない。因子が 1 ビットでも違えば作り直す。単体試験）。`full_covariance` と `free_variable_su` は同じ least-squares object の同じ因子から逆行列を作るので、最後の 2 回目がなくなる（2023249 で 22 回 → 21 回）。
   - **P < 400 は scitbx のまま**（`LAPACK_MIN_ORDER = 400`）。理由は下の「scipy の import」。
2. **同じ計算の繰り返し**（`fourier_data.py`、`refine.py`、`fourier.py`、`fcf.py`）。
   - `fourier_data.KeptFactors`: 最後の構造の観測された指数での F または F0（Fc の直接和）を、構造の状態ごとに 1 回だけ作り、呼んだ側には**写し**を返す（`Refinement._kept_factors`）。状態の鍵は、原子ごとの散乱の種類・座標・U・占有率・f'・f''・フラグ、セルと空間群、`held`（強く負の U の原子の元の U）、指数の 128 bit のハッシュ（5〜12 ミリ秒、89240 反射・435 原子）。構造が 1 つの値でも違えば作り直す。`held` のある構造も使い回せる（鍵に入れた。単体試験）。使う側は Fourier の差の map（`fourier.difference_map` → `fourier_data()`）、.fcf（`fcf.document` → `fourier_data()`）、R1（`r1_after_friedel_merging` → `fourier_data()`）、L.S. 0 の osf の経路（`fourier.fourier_data_at`）と、EXTI の F（`_fourier_data_at_scale`）。
   - **使わない方を作らない**: 直接和は F（f'' あり）と F0（f'' なし）の 2 つで、これまでは 2 つとも作って片方を捨てる所があった。`fourier_data.structure_factors(..., parts="F"|"F0")` で片方だけを作る（もう一方は None）。F0 だけ: `f0_amplitudes`（Fourier データ。3 回）、`difference_coefficients`（差の map の係数）。F だけ: `fcf.document` の LIST 4 の F、LIST 6 の mates（−h）、双晶の F、EXTI の F。LIST 6 の `reps` は両方要る。
   - 数（`dwcut.structure_factors` の 1 回の run の呼び出し、`scripts/dev/probe_speed_count.py`）: 2506278 は 12 回 15.2 秒 → 5 回 5.1 秒（`-t8`）、2023249 は 12 → 5、2244034 と 2022948 は 8 → 3、2243923 は 8 → 4。
3. **`_occupancy_jacobian`**（`refine.py`）: サイクルごとに全 Jacobian の密行列（2506278 で 2441 × 3057）を作らず、占有率のパラメータの列だけを疎な Jacobian から `jt * 単位ベクトル` で取る（`free_variable_gradients` と同じ方法）。値は前の密行列の列と**ビットまで同じ**（単体試験が 2023249（FVAR 2、占有率あり）と 2243923（占有率なし）で `np.array_equal`）。
4. `environment.yml` に `scipy=1.18` を足した（下の「scipy と実行ファイル」）。

製品の変更は 5 ファイル（`inverse.py` 新、`refine.py`、`fourier_data.py`、`fourier.py`、`fcf.py`）、約 190 行。`job.py` は変えていない（使い回しは `Refinement` の中に置いた）。

### 比べの結果

main は `~/claude/takanawa/src`（eba11fe1）、ブランチは worktree の `src`。比べは `scripts/dev/probe_speed_compare.py`（`compare_binary.normal_lines` で時刻・日付・経過秒・メモリと Time profile の行を除く。経過秒の行の桁幅の違いも除く）。

| 入力 | `-t1` | `-t8` |
|---|---|---|
| 2243923、2022948、2244034、1571068、2243787、2023249、2506278 | .res・.lst・.fcf・標準出力 0 行 | 同左（0 行） |

- 比べた組: 7 入力 × `-t1`・`-t8` の 14 組（`out/p2/cmp/`）、速さを測った 43 組（`out/p2/time/`。同じ回の main とブランチ）、dpotri を強いた 10 組、保存した 40 入力（2 通り）、実行ファイルの 1 組。**違いが出た run は 1 つも無かった**ので、「違いの原因」の調べは要らなかった（逆行列の相対 1e-15 の桁の差が、shift の縮めと収束の判定の境目に当たった入力は、この範囲には無かった）。
- 小さい入力は P < 400 で scitbx の逆行列のまま（2244034 の P = 344、1571068 の P = 326、2243787 の P = 280、2243923 と 2022948）なので、この 5 入力は逆行列の変更を通っていない。そこで、`LAPACK_MIN_ORDER` を 0 にして dpotri を全部の P に使わせた run（`sitecustomize.py` で上書き。`out/p2/force/`）も回した: 5 入力 × `-t1`・`-t8` の 10 run と、保存した 40 入力。どちらも 0 行の違い。dpotri を通る入力は、2023249（P = 514）と 2506278（P = 2441）に加えて、この 40 入力と 5 入力。
- **強いた run のスレッド**: 強いた run（`out/p2/force/sitecustomize.py`）は起動時に `takanawa.inverse` を import するので、numpy と OpenBLAS が `cli.py`（65〜69 行）のスレッドの環境変数より前に読み込まれる。強いた run の `-t1` は、BLAS が全部のコアで動いていた（`-t8` は `-t8` のまま）。値の比べ（0 行）の結論は変わらない。ただし下の閾値の表（`out/p2/ab_def.jsonl` 対 `ab_f.jsonl`、`ab2_def.jsonl` 対 `ab2_f.jsonl`）の `f` の列は、dpotri と scitbx の違いにスレッドの違いが混ざった値である（測り直していない）。
- dpotri の値は、OpenBLAS のスレッドの数で末尾の桁が変わりうる（main の scitbx の逆行列は BLAS を使わず 1 スレッド）。比べは同じ `-t` どうし（main の `-t8` 対 P-2 の `-t8`）なので、この違いは比べの中に入っていて、0 行だった。
- 保存した 40 入力（`scripts/dev/probe_listing_format.py`。shelxl は回さない。R-1 の `negative-part.md` の §5 と同じ。`-t1`、4 並列）: 40 入力すべてで `t.lst`・`t.res`・`t.fcf`（ある入力）・標準出力が main と同じ（時刻・日付・経過秒・メモリの行を除く。`out/l6r/compare_runs.py`）。ccdc（2333601）も同じ。
- **レビューの直しの後の比べ**（61347fba、`out/p2/cmp/`、`out/p2/b40/`）: 7 入力 × `-t1`・`-t8` の 14 組は、main と **0 行**、前の P-2（46f7f74a、`out/p2/cmp_prev/`）の出力とも **0 行**。dpotri を強いた run（5 入力 × `-t1`・`-t8` の 10 組、保存した 40 入力）も main と 0 行・0 入力。保存した 40 入力は main と 0 入力、前の P-2 と 0 入力。実行ファイルは直した `src` で作り直し、2023249 の出力が main と 0 行。
- 実行ファイル（`packaging/takanawa.spec` で作った scratch のフォルダ形）の 2023249（P = 514 で dpotri を使う）の出力も、main と 0 行の違い（レビューの直しの後に作り直した実行ファイルで確かめた）。

### 速さ

秒、**静かな機械**（測り（14:48〜15:02）の直前の `top`（14:43）で takanawa 以外の最大の CPU は 3.6%。測っている間は takanawa のほかに重い処理を走らせなかった。1 分間の load average は測りの中で 1.7〜2.9（直前の自分の run の名残を含む）。run ごとの値は `out/p2/time_*.jsonl` の `load_before`。main とブランチは続けて測ったので、時間のずれによる揺れは入りうる）。小〜中は 3 回ずつ、2506278 は 1 回ずつ。wall は中央値（最小〜最大）。`P-0 の main` は P-0 の表（`findings/speed.md` の「全体の内訳」）の値。

| 入力 | -t | main wall | P-2 wall | 減り | P-0 の main wall | main elapsed → P-2 | 載らない main → P-2 |
|---|---:|---|---|---:|---:|---|---|
| 2243923 | 1 | 0.86 (0.85-0.95) | 0.75 (0.74-0.81) | −13% | 0.85 | 0.37 → 0.26 | 0.20 → 0.09 |
| 2243923 | 8 | 0.85 (0.84-0.85) | 0.74 (0.73-0.81) | −13% | 0.84 | 0.36 → 0.25 | 0.20 → 0.08 |
| 2022948 | 1 | 1.03 (1.03-1.10) | 1.02 (0.95-1.10) | −1% | 1.04 | 0.55 → 0.47 | 0.20 → 0.13 |
| 2022948 | 8 | 1.03 (1.01-1.11) | 0.93 (0.92-1.01) | −10% | 1.03 | 0.52 → 0.43 | 0.18 → 0.11 |
| 2244034 | 1 | 3.95 (3.91-3.99) | 3.06 (3.05-3.07) | −23% | 3.88 | 3.44 → 2.57 | 1.31 → 0.48 |
| 2244034 | 8 | 3.62 (3.57-3.68) | 2.79 (2.73-2.83) | −23% | 3.57 | 3.12 → 2.24 | 1.25 → 0.42 |
| 1571068 | 1 | 2.12 (2.12-2.20) | 1.87 (1.86-1.94) | −12% | 2.12 | 1.63 → 1.38 | 0.78 → 0.57 |
| 1571068 | 8 | 1.86 (1.85-1.94) | 1.59 (1.58-1.67) | −15% | 1.86 | 1.38 → 1.11 | 0.63 → 0.41 |
| 2243787 | 1 | 2.29 (2.21-2.29) | 1.96 (1.96-1.97) | −14% | 2.29 | 1.73 → 1.48 | 0.72 → 0.49 |
| 2243787 | 8 | 2.00 (1.98-2.00) | 1.80 (1.79-1.82) | −10% | 2.00 | 1.51 → 1.27 | 0.61 → 0.38 |
| 2023249 | 1 | 8.33 (8.31-8.35) | 5.91 (5.88-6.05) | −29% | 8.30 | 7.84 → 5.41 | 2.37 → 0.86 |
| 2023249 | 8 | 7.16 (7.16-7.28) | 4.86 (4.82-4.87) | −32% | 7.28 | 6.67 → 4.30 | 2.18 → 0.68 |
| 2506278 | 1 | 326.19 | **242.14** | −26% | 323.95 | 325.67 → 241.60 | 67.21 → 44.49 |
| 2506278 | 8 | 204.75 | **119.47** | −42% | 205.03 | 204.22 → 118.93 | 43.89 → 21.16 |
| 2243923（L.S. 0） | 1 | 0.68 (0.61-0.69) | 0.62 (0.60-0.74) | 揺れの内 | | 0.13 → 0.12 | 0.06 → 0.05 |

- 2022948 の `-t1` の wall が変わらないのは、起動（wall − elapsed）の揺れ（main 0.48、P-2 0.55 秒）が elapsed の減り（0.08 秒）と同じ大きさだから。`-t8` では −10%。
- 2506278 の Time profile（秒）:

  | 行 | `-t1` main → P-2 | `-t8` main → P-2 |
  |---|---:|---:|
  | Read and process instructions | 1.92 → 1.91 | 1.93 → 1.93 |
  | Read intensity data, sort/merge etc. | 0.63 → 0.63 | 0.64 → 0.63 |
  | Structure factors and derivatives | 0.43 → 0.44 | 0.43 → 0.44 |
  | Solve l.s. equations | 249.50 → 190.78 | 151.43 → 91.40 |
  | Fourier summations | 5.98 → 3.35 | 5.90 → 3.37 |
  | 載らない（elapsed − 上の和） | 67.21 → 44.49 | 43.89 → 21.16 |

  「Solve l.s. equations」の減り（`-t1` 58.7 秒、`-t8` 60.0 秒）は、サイクルごとの逆行列（10 回。`-t8` で 62.6 → 1.6 秒、下の各部分の表）。「載らない」の減り（`-t1` 22.7 秒、`-t8` 22.7 秒）は、`_occupancy_jacobian`（3.2 → 0.02）、`_final`（27.6 → 11.9。2 回目の逆行列 6.3 → 0.04、最後の逆行列 6.3 → 約 0.15、R1 の直接和 3.5 → 0.14）、`_fcf_text`（7.2 → 3.1。直接和の繰り返しと F だけ）。「Fourier summations」の減り（2.5 秒）は、差の map の F0 だけにしたことと、F0 の使い回し。
- 2023249 の Time profile（秒）: `-t1` は Solve l.s. equations 4.74 → 3.88、Fourier summations 0.24 → 0.17、載らない 2.37 → 0.86（ほかの行は 0.18、0.09、0.22〜0.23 のまま）。`-t8` は Solve 3.77 → 2.95、Fourier 0.24 → 0.18、載らない 2.18 → 0.68。ほかの入力の行は `out/p2/time_main.jsonl`、`out/p2/time_br.jsonl`（`probe_speed_tables.py` で表になる）。
- 2506278 `-t8` の直接和と逆行列（`probe_speed_count.py`。測りの途中で、持ち主の別の作業（WindowServer、avconferenced）が 0.5〜1 コアほど使っていたので、秒は少し長め。job.run は main 217.9 秒、P-2 123.5 秒）:

  | | main | P-2 |
  |---|---|---|
  | Fc の直接和（`dwcut.structure_factors`） | 12 回、15.17 秒 | 5 回、5.10 秒 |
  | su のための逆行列 | scitbx 12 回、76.44 秒 | dpotri 11 回、1.52 秒（1 回 0.14 秒、変換を含む） |

- 2506278 `-t8` の各部分（`probe_speed_phases.py`、P-2 の run は job.run 118.8 秒。P-0 の値は `findings/speed.md` の「サイクルの中と、最後の部分」）:

  | 区分 | P-0（main） | P-2 |
  |---|---:|---:|
  | サイクル 10 回（`Refinement.run`） | 157.0 | 93.1 |
  | ・逆行列（`do_scale_shifts`） | 62.6 | 1.63 |
  | ・Cholesky（`solve`） | 5.4 | 5.4 |
  | ・組み立て（`build_up`） | 84.1 | 84.2 |
  | ・`_occupancy_jacobian` | 3.2 | 0.02 |
  | `Refinement.evaluate`（2 回） | 4.1 | 4.1 |
  | Fourier の差の map | 5.9 | 3.4 |
  | `_final`（su、表） | 27.6 | 11.9 |
  | ・`full_covariance`（正規行列の作り直し + 逆行列） | 15.2 | 9.0 |
  | ・`free_variable_su` | 6.3 | 0.04 |
  | ・`r1_after_friedel_merging` | 3.5 | 0.14 |
  | `_fcf_text` | 7.2 | 3.1 |
- 実行ファイル（フォルダの形）は作り直していない（`bin/` は触っていない）。

### ピークのメモリ（レビューの直し、2026-11-25）

レビュー（Opus、high）は、2506278 の maxrss が main より増えていると指摘した（`-t1` 741 → 1042 MiB、`-t8` 987 → 1134 MiB、2023249 は約 222 → 246 MiB。`out/p2/time_*.jsonl`）。直した所、測り直し、残りの増えの原因を書く。

**測りの直し**: `probe_speed_run.py` の maxrss は `getrusage(RUSAGE_CHILDREN)` の値で、それまでに待った子プロセスのうちの最大だった（1 回の呼び出しの中の順序に依る）。`os.wait4` で run ごとの値にし、macOS では `/usr/bin/time -l` の `peak memory footprint`（物理フットプリントのピーク）も書くようにした。ただし 2506278 は 1 回の呼び出しの中で最後の、いちばん大きい run だったので、前の数（`-t1` 1042、`-t8` 1134 MiB）は run ごとの値（1047、1142 MiB）とほぼ同じで、P-2 で maxrss が増えたのは本当だった。累積が効いていたのは 2023249 の 2 回目以降の run（前の 221.9、245.7 MiB など）。下の数は全部この測り（`out/p2/time2_*.jsonl`。測りの直前の `top` で takanawa 以外の最大の CPU は 4%、1 分間の load average は 1.8〜2.9）。

**直したこと**（`inverse.py`。値はビットまで同じ。単体試験が前の形と `array_equal`）:

- `np.triu_indices` の index の配列（int64 の 2 本、P = 2441 で計 47.7 MB）と、それを `lru_cache` がプロセスの終わりまで持つことをやめた。packed と密行列の変換は、行ごとのスライスの写し（`dense[i, i:] = packed[o:o+n-i]` と、その逆）にした。
- 因子は flex の行のスライスから密行列に読む（numpy の全体の写し 23.8 MB を作らない）。逆行列は `flex.double`（`reserve` してから行ごとに `extend`）に直接書く（`inverse[indices]` の 23.8 MB と fancy index の一時の配列、`flex.double(numpy)` の写し 23.8 MB が要らない）。因子の hash は 64k 要素ずつ（全体の写しを作らない）。`inverse_of_packed_u` の引数と返す値は `flex.double`。
- 単独の逆行列（P = 2441、別のプロセス、`out/p2/mem/inv_mem.py`）の RSS の増え: 前の形 +171 MiB → 今の形 +92 MiB（scipy の import 21、密行列 48、結果 24）。`KeptInverse` を同じ因子で 2 回呼ぶと 前 +194 → 今 +115（覚える写しの 23 MiB）。比べると scitbx の逆行列は +23 MiB。

**測り直し**（MiB。main は eba11fe1、前の P-2 は 46f7f74a、直した P-2 は 61347fba。2023249 は 3 回ずつの中央値（最小〜最大）、2506278 は 1 回ずつ。前の P-2 は 1 回ずつで、2506278 の run は別の run（メモリだけを測る）と並べたので、その wall は使わない）:

| 入力 | -t | maxrss main | 前の P-2 | 直した P-2 | 物理フットプリント main | 前の P-2 | 直した P-2 |
|---|---:|---|---|---|---|---|---|
| 2506278 | 1 | 773 | 1047 | **970**（+197、+26%） | 202 | 198 | 201 |
| 2506278 | 8 | 982 | 1142 | **1076**（+94、+9.5%） | 437 | 440 | 442 |
| 2023249 | 1 | 210 (205-212) | 242 | 233 (207-233)（+22、+11%） | 78 | 92 | 88 (86-89) |
| 2023249 | 8 | 230 (224-231) | 252 | 242 (236-247)（+12、+5%） | 82 | 93 | 99 (94-99) |

同じ run の wall（秒、main → 直した P-2）: 2506278 `-t1` 327.07 → 242.31、`-t8` 205.06 → 119.20、2023249 `-t1` 8.32 → 6.03、`-t8` 7.21 → 4.86（前に測った 326.19 → 242.14、204.75 → 119.47、8.33 → 5.91、7.16 → 4.86 と同じ）。同じ src の maxrss は run ごとに揺れる（main の `-t1` は 733、741、755、773 MiB の 4 回。直した P-2 は 970、974、985 MiB）。2023249 の物理フットプリントの +10〜17 MiB は scipy の import（`scipy.linalg` の Python のモジュールの heap。import だけで +15〜18 MiB、RSS は +10 MiB）。

**残りの増えは何か**: ピークの物理フットプリント（実際に使っているメモリ）は main と同じ（2506278 の `-t1` で 202 → 201 MiB、`-t8` で 437 → 442 MiB）。増えているのは maxrss（RSS のピーク）だけ。macOS の malloc は、free した大きい領域を手放さずに「再利用可（`Malloc Large (Reusable)`）」として取っておく。この領域は RSS に数えられるが、物理フットプリントには数えられない（OS が足りなくなれば、書き出さずに取り戻す）。2506278 `-t1` の途中の `vmmap -summary`（`out/p2/mem/vms_*.txt`）:

| 時点 | | main | 直した P-2 |
|---|---|---|---|
| 110 秒 | RSS | 642 | 817 |
| | 物理フットプリント（ピーク） | 121（215） | 120（214） |
| | `Malloc Large (Reusable)` | 314、9 領域 | 451、15 領域 |
| 200 秒 | RSS | 674 | 925 |
| | 物理フットプリント（ピーク） | 121（215） | 130（214） |
| | `Malloc Large (Reusable)` | 314、9 領域 | 519、18 領域 |

RSS の差（+175、+251 MiB）は `Reusable` の差（+137、+205 MiB）にほぼ等しい。取っておく領域の数と大きさは、サイクルごとの大きい配列の確保と解放の並びで決まる（同じ大きさが繰り返さない領域は再利用されずに溜まる、と思われるが、規則は確かめていない）。どの変更が足したかを、main に 1 つずつ足して測った（2506278 `-t1`、`/usr/bin/time -l`、`out/p2/mem/tl_*.log`。同じ構成の 2 回の run は 974.0 と 974.3。3〜4 本を並べて回した）:

| 構成 | maxrss | 物理フットプリント |
|---|---|---|
| main | 755 | 209 |
| main + 逆行列（dpotri、`KeptInverse`）だけ | 839 | 208 |
| main + 占有率の列の疎な Jacobian だけ | 872 | 213 |
| main + F・F0 の使い回しだけ | 743 | 217 |
| main + 逆行列 + F・F0 の使い回し（占有率は密行列のまま） | 835 | 217 |
| 全部（直した P-2） | 974 | 196 |
| 全部、`KeptInverse` が写しを覚えない | 930 | 209 |
| 全部、密行列を mmap から取る | 1009 | 210 |
| 全部、密行列を `np.empty` で取る | 1020 | 205 |

- 一番大きいのは疎な Jacobian（サイクルごとの 59.7 MB の密行列が無くなるのに、RSS は +117 MiB。物理フットプリントは変わらない）で、次が逆行列（+83）。F・F0 の使い回しは RSS を減らす（−13）。足し算はほぼ合う（+83 + 117 − 13 = 187、全部は +219）。
- 密行列を mmap や `np.empty` に替えても、写しを覚えなくても、RSS は main の +10% に届かない。`malloc_zone_pressure_relief`（ctypes、macOS 限定）をサイクルごとに呼ぶ試しは、解放が 0 byte で効かなかった。main の +10% に近づくのは、疎な Jacobian をやめた形（+80 MiB、+10.6%）だけで、それは 3.2 秒と、サイクルごとの 59.7 MB の密行列（実際のメモリ）を戻す。
- Linux と Windows の RSS は測っていない（この機械は macOS だけ）。

### scipy の import

- `from scipy.linalg import lapack` は 0.117 秒（0.116〜0.124 秒、3 回。numpy の import の後）。製品の import（`takanawa.job`）は scipy を import しない（`sys.modules` に `scipy` が無いことを確かめた）。`takanawa/inverse.py` の頭にも無く、最初の dpotri のときに import する。
- L.S. 0 の最小の入力（2243923_ls0）は逆行列を作らない（`probe_speed_count.py` で呼び出し 0 回）ので、dpotri を強いても scipy は import されず、全体の時間は同じ（0.60〜0.62 秒、5 回）。サイクルのある小さい入力は逆行列を作る: 2243923（L.S. 10、P = 67、逆行列 11 回）は、dpotri を全部の P に使わせると wall 0.75 → **0.90 秒**（5 回ずつの中央値。+0.15 秒、+20%）。scitbx の逆行列は P = 280 で 0.009 秒、P = 515 で 0.06 秒（P³）なので、小さい P では import の方が高い。そこで **`LAPACK_MIN_ORDER = 400`**: P < 400 は scitbx のまま、P ≥ 400 から dpotri（このとき scipy を import する）。
- 閾値の根拠（6 回ずつの wall の中央値、秒。dpotri を全部の P に使わせた run `f` と、閾値のある run `def`）:

  | 入力 | P | 逆行列の回数 | def（scitbx） | f（dpotri） |
  |---|---:|---:|---:|---:|
  | 2022948 | 88 | 6 | 0.97 | 1.08 |
  | 2243787 | 280 | 7 | 1.98 | 2.03 |
  | 1571068 | 326 | 6 | 1.94 | 1.92 |
  | 2244034 | 344 | 21 | 3.08 | 2.79 |

  サイクルが多い（逆行列の回数が多い）入力は P = 330 付近から dpotri が得になるが、サイクルが少ないと P = 400 近くまで損になる。最小の入力の全体の時間を延ばさないことを優先して 400 にした。2023249（P = 514）と 2506278（P = 2441）は dpotri。
- P ≥ 400 の run が払うのは import の 0.12 秒だけ。2023249（P = 514）の dpotri の合計 0.37 秒（21 回、import を含む）は scitbx の 1.33 秒（22 回）の 4 分の 1。

### scipy と実行ファイル

- `environment.yml` に `scipy=1.18` を足した（今の env は 1.18.1、BSD-3-Clause。cctbx-base 2026.9 の依存として入っていた。conda-forge に linux-64・win-64・osx-arm64 の 1.18.1 py314 がある。CI の ubuntu・windows は `environment.yml` で env を作る）。D12（実行ファイルに入れてよいライセンス）と合う。
- `packaging/takanawa.spec` は**変えなかった**。`scipy/linalg/_flapack*.so` は実行ファイルに**元から入っている**（cctbx の経由。main の `bin/takanawa_applesilicon/_internal/scipy/linalg/` にもある。P-0 の調べ、上の表の numpy / scipy の行）。`inverse.py` の関数の中の import が入れたのではない（PyInstaller がそれを見つけたことは根拠にならない）。確かめ方: `packaging/takanawa.spec` を、`--distpath` と `--workpath` を `out/p2/pyi/` にして PyInstaller に通し（`bin/` は触っていない）、作った実行ファイルで、dpotri を通る 2023249 を回した。出力は env 版と 0 行の違いで、実行ファイルの中の scipy の LAPACK が動く。フォルダの大きさは今の `bin/` と同じ 203 MB。hiddenimports は要らない。

### 試験

- 全体（レビューの直しの前。直しの後は回していない）: `PYTHONPATH=src SHELXL_MEM=2g env/bin/python -m pytest -q`（414584bb）: **5450 passed、18 skipped、2 xfailed、0 failed**、4051 秒（1:07:31）。tests/regression（8）と tests/shelxl（1865）に約 1 時間 5 分、tests/unit と tests/ の直下（3597）に約 2 分半（この 3597 は、別に先に回した run でも 3597 passed、155 秒）。skip 18 と xfail 2 は tests/regression と tests/shelxl の中（unit の run は skip 0）で、データが無いときの `pytest.skip`（`test_swat_compare.py` の「COD にない deposit」など）。理由は 1 つずつは見ていない。
- slow の全部（直しの前）: `-m slow`: **591 passed、16 xfailed、0 failed**、1477 秒（24:37）。警告 2 つ（`2244034` と `cod:2237875` の `Q peak list no longer differs ... take it out of KNOWN`）は、main でも同じ警告が出る（この 2 つの試験を main で回して確かめた）。
- **レビューの直しの後**（製品の最後のコミット 61347fba）: `tests/unit` の全部 **3505 passed**、0 failed（137 秒、`out/p2/test_unit_b.log`）。slow の全部 `PYTHONPATH=src SHELXL_MEM=2g env/bin/python -m pytest -q -m slow`: **591 passed、16 xfailed、0 failed**、1136 秒（18:56。ほかの run を並べなかった）。警告 2 つ（`2244034` と `cod:2237875` の `Q peak list no longer differs`）は直しの前と同じ。全体（67 分）は回していない。
- 新しい単体試験 `tests/unit/test_p2_speed.py`（31 件、約 3 秒。直しの前は 23 件。shelxl も CCDC のデータも要らない。COD の CIF は git に入っている）: dpotri の逆行列が scitbx と合う（P = 5、40、200 の正定値、条件数 1e6・1e9 の特異に近い行列、P = 1、2。`sqrt(inv_ii inv_jj)` に対して 1e-12 未満。実測は 1e-16〜1e-14 で、条件数 1e9 で 1.1e-14）、逆行列が逆行列である、因子の対角の 0（`info` ≠ 0）は scitbx と同じ答え（nan と inf）、小さい行列は dpotri を呼ばない、大きい行列は dpotri、`KeptInverse` が同じ因子で 1 回・写しを返す・1 ビット違えば作り直す、`StableLeastSquares.covariance_matrix` が smtbx の元の関数と相対 1e-12 で合い 1 回だけ逆行列を作る、`_occupancy_jacobian` が密行列の列と**ビットまで同じ**、`KeptFactors` が直接の計算と同じ・写しを返す・座標、U、占有率、f''、指数、`held` の値が違えば作り直す・同じなら作り直さない、`parts` が両方のときの片方と同じ、`Refinement.fourier_data()` を 3 回呼んで直接和 1 回。**レビューの直しで足した試験**: 行ごとの写しが前の `np.triu_indices` の形とビットまで同じ（P = 1、2、3、17、150。`array_equal`）、製品の import と小さい行列の逆行列が scipy を import しない（subprocess で `import takanawa.job` のあとに `'scipy' not in sys.modules`。旧名 `test_a_small_matrix_is_inverted_by_scitbx_without_importing_lapack` は scipy を試していなかったので、名前を中身に合わせ、この試験を足した）、因子の hash が切り方に依らない、EXTI のある入力（2243923 に `EXTI 0.002` を足した .ins、L.S. 0）で `fourier_data()` が前の計算（`structure_factors(..., parts="both")` から作る F と F0、multipliers、`fourier_data.build`）と同じ値で、直接和が 2 回（前は 4 回）、2 回目以降は 0 回、構造を変えると 4 回、`KeptFactors` の鍵が `u_star`（異方性）・`fp`・セル（miller の集合のセルと構造のセル）の違いで作り直す。
- GitHub Actions（ubuntu・windows、shelxl と CCDC のデータ無し）: `workflow_dispatch` でブランチ（レビューの直しの後、61347fba）を回し、**ubuntu（4 分 24 秒）・windows（6 分 37 秒）とも success**（run 45582587573。新しい試験は shelxl と CCDC のデータを使わず、scipy は `environment.yml` から入る）。直しの前（943568dd）も、両方 success（run 45568535007）。

### 分からなかったこと、次に効く所

- 2506278 `-t8`（118.8 秒）の残りは、反射のループ（`linearise` 34.3 + Jacobian 5.3 + numpy 2.6 + 和 5.5 = 47.7 秒、40%）と正規行列の積（BLAS-3、37.5 秒、32%）で 72%。ほかは smtbx の Fc だけの計算 8.5 + `evaluate` 4.1（約 11%）、最後の正規行列の作り直し 8.3 秒（`full_covariance` の中。最後の shift の後の構造なので使い回せない）、Cholesky 5.4 秒、Fc の直接和 5.1 秒、読みと model と connectivity 約 4 秒（`shelx.build` 1.3、`connectivity.build` 2.1、反射の読みと準備 0.6）。反射のループと BLAS-3 は P-0 の案 2（fork）と案 3（Accelerate）の対象で、この step の外。
- Cholesky（`solve`、scitbx、5.4 秒）を LAPACK の dpotrf にすると約 0.5 秒（P-0 の見込み）。ただし解（step）が dpotrs と scitbx で相対 1e-13 の桁（P-0 の測りで 8.8e-14、5.1e-13）で変わり、今回の「出力を変えない」の外なので、していない。
- shelxl との比（P-0 の表の shelxl の値に対して）: 2506278 の `-t8` は 61.8 秒に対して 119.5 秒（1.9 倍。P-0 では 3.3 倍）、`-t1` は 179 秒に対して 242 秒（1.35 倍。P-0 では 1.8 倍）。この step で shelxl を回していない。
- 新しいスクリプト: `scripts/dev/probe_speed_count.py`（1 回の run の直接和と逆行列の呼び出しの数と秒。main と P-2 の `src` で回す）。測りと比べは `probe_speed_run.py`、`probe_speed_compare.py`、`probe_speed_tables.py`、`probe_speed_phases.py`、`probe_listing_format.py` の P-0 のままのもの。

### spec の文案（オーケストレーター用）

§12（非機能）の「速度」の最後の 2 文（「速さの調べ（step P-0 …）…直す順は GitHub の issue takanawa_private#1（P-2）、takanawa_private#3。」）を、次に替える。

> 速さの調べ（step P-0、2026-11-25、`findings/speed.md`、D-127）: 2506278（L.S. 10）は `-t1` で takanawa 324 秒・shelxl 179 秒、`-t8` で 205 秒・62 秒。時間のかかる所（`-t1`）は正規行列の積（BLAS-3、129 秒）、su のための逆行列（75 秒、1 スレッド）、反射ごとの Fc と微分の Python のループ（47 秒、1 スレッド）。**step P-2（2026-11-25、`findings/speed.md`）**: su のための逆行列を、解法と同じ Cholesky の因子から LAPACK の dpotri（scipy）で作り（P ≥ 400。小さい構造は scitbx のまま。scipy の import が 0.12 秒かかり、サイクルのある小さい入力で割に合わない）、最後の逆行列、最後の構造の F と F0 の直接和、サイクルごとの密行列の Jacobian の繰り返しをやめた。2506278 は `-t1` 326 → 242 秒、`-t8` 205 → 119 秒、2023249 は `-t1` 8.3 → 5.9 秒、`-t8` 7.2 → 4.9 秒。出力は変わらない（7 入力 × `-t1`・`-t8` と保存した 40 入力の .res・.lst・.fcf・標準出力が、時刻・時間・メモリの行を除いて同じ）。ピークのメモリ: 物理フットプリント（macOS）は、2506278 では main と同じ（`-t1` で 202 → 201 MiB）。P ≥ 400 の小さい構造は scipy の import の分 +10〜17 MiB（2023249）。.lst の `Memory required`（RSS のピーク）は増える（2506278 の `-t1` で 812192 → 1008880 kB）。maxrss は、macOS の malloc が free した大きい領域を RSS に残すので増える（2506278 の `-t1` で 773 → 970 MiB、`-t8` で 982 → 1076 MiB）。残りは反射のループ（`-t8` で 48 秒）と BLAS-3（37 秒）。直す順は GitHub の issue takanawa_private#3。

§11（配布）の「開発」の行の依存に、scipy を足す。

> 開発: プロジェクト内の micromamba と conda-forge の cctbx-base 2026.9、scipy 1.18（BSD-3-Clause。su のための逆行列の LAPACK。cctbx-base の依存として元から入っていた。実行ファイルには `scipy/linalg/_flapack` が元から入っている（cctbx の経由）。D-127）、Python 3.14（`scripts/bootstrap.sh`）。

§13.1 の D-127 の行に、次を足す（または新しい D-128 にする）。

> step P-2 は済（2026-11-25）。案 1 のとおり、逆行列を dpotri に（P ≥ 400）、最後の逆行列と F・F0 の直接和の繰り返しをやめ、占有率の列を疎な Jacobian から取る。7 入力 × `-t1`・`-t8` と保存した 40 入力で、main と出力が 0 行の違い。2506278 は `-t1` 326 → 242 秒、`-t8` 205 → 119 秒。`environment.yml` に `scipy=1.18` を足した。`takanawa.spec` は変えていない（`_flapack` は元から入っている。cctbx の経由）。使わない方の直接和（F だけ、F0 だけ）を作らないことも一緒にした（値は同じ）。

## P-3: 案 2・案 3 の測り直し（step P-3、2026-11-26）

持ち主の依頼（issue takanawa_private#3）: P-0 の案 2（反射のブロックを fork したプロセスに分ける）と案 3（正規行列の積を Apple の Accelerate に）を、P-2（案 1）と R-4 の後の main（33d26e46）で測り直し、製品に入れるかを決めるための数を揃える。基準は「精密化の値と出力は変えない（.res・.lst・.fcf は前と同じか、印字の揺れの中）」。**製品（`src/takanawa/`）は変えていない。** 試作は実行中の差し替え（`scripts/dev/probe_speed_proto.py`）。ブランチ `perf/p3-remeasure`、作業用の出力は `out/p3/`（git の外）。

### 要約

- **試作を直した**: P-0 の試作は、右辺の和（`yo_grad`、`yc_grad`）を、製品の「反射ごとの flex の足し算」から「ブロックごとの numpy（`np.add.accumulate`）」に替えていた。値は同じ（ビットまで同じ）だが、この和が製品の形より 6 倍遅く（2506278 の `-t1` で 35 秒、製品の形は 5.5 秒）、案 3 の `-t8` が案 1 より遅く見えた（P-0 の 135 秒）のは、これのせいだった。製品のループのとおり flex の和に戻して測り直した。P-0 の形での測りも残した（下の「P-0 の形」）。
- **速さ**（2506278、wall、静かな機械。shelxl は P-0 の値、179 秒と 61.8 秒）:

  | | `-t1` | `-t8` | shelxl との比（`-t1`、`-t8`） |
  |---|---:|---:|---|
  | m 今の main | 239.2 | 118.6 | 1.34、1.92 |
  | 案 3 (a) Accelerate の dsyrk（ctypes） | **136.5**（−43%） | 106.0（−11%） | 0.76、1.71 |
  | 案 2 fork（W = `-t`） | 直列のまま | **72.9**（−39%）。`-t4` は 122.1 → 85.7（−30%） | —、1.18 |
  | 案 2 + 案 3 (a)（fork の子で Accelerate） | | 71.0（−40%） | —、1.15 |
  | 案 3 (b) 環境の BLAS を Accelerate に（製品そのまま） | 139.3（−42%） | 109.2（−8%） | 0.78、1.77 |

  2023249 は `-t8` で 4.86 → fork 3.68（−24%）、`-t1` で 5.88 → Accelerate 5.13（−13%）。小さい入力（1000〜1400 反射）では fork が重く、2243923 で +18%（0.73 → 0.86 秒）。
- **出力**: .res と .fcf は、7 入力の速さを測った run の全部（a、f、fa、b。同じ `-t` の main と比べた）と、保存した 40 入力の全構成で**全部 0 行の違い**。.lst の違いは 3 つの入力（2244034、1571068、2022948）の 1〜7 本（`-` と `+` の合計 2〜14 行）だけで、行の種類は 3 つ（0 に丸めた値の符号、収束後のサイクルの `Max. dU` と `Maximum` の名指し、`Deepest hole` の周期の同じ点）。前の 2 つは、今の main の `-t1` と `-t8` の間にもある種類。保存した 40 入力は、fork（`-t4`、`-t8`）、Accelerate（`-t1`、`-t8`）、fork + Accelerate、環境の BLAS の替えの全部で、main と違う入力が 0 または 1（違うのは npd の .lst の 1 本（合計 2 行）、符号付きの 0 だけ。main の `-t1` と `-t8` の間にもある行）。fork は main の `-t1` と 0 入力。
- **Linux**（GitHub Actions の ubuntu、2 コア）で fork が動いた。止まらず、ワーカーの BLAS は 1 スレッドになり（`libopenblasp-r0.3.34.so`、pthread 版）、出力の違いは main の `-t1` と `-t4` の間と同じ種類と大きさ。
- **おすすめ**: 案 2（fork）を採り、案 3 は fork と重ねない。理由は下の「持ち主に決めてほしいこと」。

### 試作を今の main に合わせた所

1. **P-2 の 3 つ**（`--lapack-inverse`、`--sparse-occupancy`、`--fc-cache`）は製品に入ったので、試作では使うとエラー（`... is in the product since step P-2`）にした。コードも消した。P-0 の `--vector-sums` は `--numpy-sums`（下の 3）に名前を変えた。
2. **`data_normal_equations` の写し**: 製品の `normal_eqns.py` は P-0 の main（32e2f9ef）の後に変わっていない（最後の変更は L-6c の f71c4340）。試作の写し（`--copy`）は plain の経路（Debye-Waller 補正、SWAT、EXTI、双晶が無い入力）で、製品のループの文ごとの写しにした。plain でない入力は製品の関数に戻す。R-4 の原点の行（`origin.py` の `OriginRows.add_to`）は `data_normal_equations` を通らない: `refine.py` の `build_up` が `data_normal_equations` の後に、least-squares object（scitbx）の `add_equation` で足す。確かめ（`probe_speed_normal.py`）: 写しの正規行列と右辺は、2023249（P = 514）と 2506278（P = 2441）の 1 回の組み立てで、製品の関数と**ビットまで同じ**（最大の差 0）。製品の関数を 2 回呼んでも同じ。
3. **P-0 の写しとの違い**: P-0 の写しはブロックごとの numpy の和（`--numpy-sums`。値は製品と同じ）。上の要約のとおり遅いので、既定を製品の形（反射ごとの flex の和）にした。ワーカーも同じ形で、ワーカーの区間の中の和は、`--numpy-sums` の形と同じ値（2023249 の f4、f8 の正規行列と右辺の差が両方の形で同じ 4.66e-10、1.27e-12）。
4. **ワーカーの BLAS を 1 スレッドに**: P-0 は `libopenblas.0.dylib` を名指しで開き、無ければ黙って素通りした。今は、プロセスが読み込んだ OpenBLAS の共有ライブラリを、macOS は dyld の画像の一覧（`_dyld_get_image_name`）、Linux は `/proc/self/maps` から探し、`openblas_set_num_threads(1)` を呼び、`openblas_get_num_threads()` が 1 になったことを確かめる（確かめは、この関数の値を読むこと。ワーカーが見た値は `proto_info.json` の `worker_blas_threads`）。傍証として、2506278 の W = 8 の fork の 1 回の組み立ては、親の `-t1` で 3.60 秒、`-t8` で 3.65 秒で同じだった（`out/p3/chain2.log`。親の 8 スレッドを継いだワーカーなら遅くなるはず、という読み）。**見つからない、または 1 にならなければ例外**（子は異常終了し、親が `RuntimeError`）。親は fork の前にも OpenBLAS が読み込まれていることを確かめる。ワーカーが見た値は `proto_info.json` の `worker_blas_threads`（全部 `[1]`）。`threadpoolctl` は env に無い（CI の ubuntu にも無い）ので使っていない。
5. **差し替え無しの確認**: 2023249 `-t1` の、差し替え無しの試作の run、`--copy` の run、`--syrk accelerate` の run は、製品の `takanawa` コマンド（`PYTHONPATH=src python -m takanawa.cli`）と 0 行の違い（.res、.lst、.fcf、標準出力）。`--fork 4`（`-t4`）も製品の `-t4` と 0 行。
6. 試作の引数を `takanawa` と同じ形（`NAME -tN`）にして、`probe_speed_run.py --cmd` で時間を測れるようにした。ワーカーは `os.wait4` で自分の最大 RSS を親に返し、ワーカーごとの秒（行、和、積）は共有メモリで返す。fork の `DeprecationWarning` は、記録して `proto_info.json` に書く（標準エラーには出さない）。

### 測った条件

- 機械と環境は P-0、P-2 と同じ（Apple M1、性能コア 4 + 効率コア 4、16 GB、macOS、Python 3.14.8、numpy 2.5.4、OpenBLAS 0.3.34（OpenMP 版）、scipy 1.18.1、cctbx-base 2026.9）。環境の BLAS の替え（案 3 (b)）だけ、別の env（`out/p3/env-accel/`。Python 3.14.10、numpy 2.5.5、scipy 1.18.1、`libblas`・`liblapack`・`libcblas` 3.11.0 build 12 の `newaccelerate`）。
- 入力は P-0 の 7 入力（`out/p0/in/` を `out/p3/in/` に写した）。小〜中の 6 入力は 3 回ずつ、2506278 は 1 回ずつ（wall の中央値と最小〜最大）。時間の言葉は P-0 のとおり（wall、elapsed、Time profile の行、載らない部分）。
- **静かな機械**: 測りの間、ほかの重い処理は無かった（測りの run は 1 本ずつ）。各 run の前に `top -l 2` で takanawa 以外の最大の CPU を見て、25% を超えていれば 20 秒ずつ（最大 5 分）待った（待った run は 21 回。多くは 1 回で、直前の run の後始末か、macOS の XProtectRemediator（案 3 (b) の env を作った後、2 つの process が 90〜100% の CPU を数分使った。この間 (b) の最初の run は 140 秒待った））。待った後の最大の他の CPU は 18%（run ごとの値は `out/p3/time_*.jsonl` の `other_cpu`、`load_before`、`waits`）。1 分間の load average は 1.4〜6.4（8 並列の run の直後の run が高い。直前の自分の run の名残）。2506278 の run の前の他の CPU は 2〜8%、load average は 1.4〜3.6（`-t8` の `a` の run だけ 6.4。直前の fork の run の名残）。
- m（今の main）の run は、a、f、fa の run より約 1 時間早く測った（同じ機械、同じ日。2506278 の m は `-t1` 239.2、`-t4` 122.1、`-t8` 118.6 秒で、P-2 の 242、119.5 と同じ）。4000 反射以下の入力の ±数％は測りの揺れの中（例: 2022948 の m `-t8` の 3 回は 0.915〜1.007 秒、中央値 0.99 秒）。
- shelxl はこの作業で回していない。比は P-0 の表の値（2506278 `-t1` 179 秒、`-t8` 61.8 秒。VM の起動の約 1 秒を含む wall）。
- 出力の比べの数え方を直した: P-0、P-2 の `probe_speed_compare.py` は `difflib.unified_diff` で数えたが、これは 200 行を超えるファイルで、よく出る行（空行、サイクルの表の行）を「ごみ」として扱うため、同じ行まで違う行に数える（2244034 の .lst で、実際に違う 7 本（合計 14 行）が、78 行と数えられた）。今は `SequenceMatcher(autojunk=False)` の厳密な数（`probe_speed_compare.exact_diff`）。0 行の結果は変わらない。**この節の数の単位**は違う行の本数（1 本は、違う行の `-` の行 1 つと `+` の行 1 つ）で、カッコに `-` と `+` の合計（`exact_diff` の行数）を添える。P-3 の比べは、どれも `-` と `+` が同数だった。**P-0 の数の訂正**: P-0 の「40 行」「46 行」は difflib で数えた数で、厳密な数（`-` と `+` の合計 10、14）より多い。厳密に数えると、「40 行」は合計 10（本数 5）、「46 行」は合計 14（本数 7。スレッドを名指す 2 本（合計 4）を除くと合計 10、本数 5）、「6 行」は合計 6（本数 3。`out/p0/runs/2244034_t8_r1` と `out/p0/proto/2244034_all_t8` の .lst。difflib の数と同じ）、「2 行」（2022948）は合計 2（本数 1）。以下の数は全部、厳密な数。.lst の違いは標準出力にも出る（標準出力は .lst のうちサイクルの行などの写し）ので、下の表は .lst の本数で書き、標準出力は別に数えない。

### 速さ

秒。wall の中央値（最小〜最大）。「m に対して」は同じ `-t` の m との比（`-t1` の `b` は `-t1` の m）。maxrss と物理フットプリントは親のプロセスだけ（fork の子は下の「メモリ」）。

#### 2506278（89240 反射、P = 2441、L.S. 10。1 回ずつ）

| -t | 構成 | wall | m に対して | elapsed | Solve l.s. | Fourier | 載らない | maxrss MiB | フットプリント MiB | shelxl | 比 |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | m 今の main | 239.21 | — | 238.69 | 188.32 | 3.32 | 44.10 | 975 | 202 | 179 | 1.34 |
| 1 | a Accelerate の dsyrk（ctypes） | 136.52 | −43% | 135.98 | 94.92 | 3.30 | 34.75 | 903 | 205 | 179 | 0.76 |
| 1 | b 環境の BLAS を Accelerate に | 139.31 | −42% | 138.74 | 97.28 | 3.29 | 35.06 | 981 | 211 | 179 | 0.78 |
| 1 | b、`VECLIB_MAXIMUM_THREADS=1` | 138.25 | −42% | 137.69 | 96.23 | 3.30 | 35.03 | 967 | 200 | 179 | 0.77 |
| 4 | m 今の main | 122.12 | — | 121.60 | 93.13 | 3.32 | 22.18 | 998 | 259 | — | — |
| 4 | f fork（W = 4） | 85.69 | −30% | 85.14 | 59.89 | 3.34 | 18.87 | 1137 | 314 | — | — |
| 8 | m 今の main | 118.57 | — | 118.02 | 90.53 | 3.36 | 21.12 | 1113 | 447 | 61.8 | 1.92 |
| 8 | f fork（W = 8） | 72.89 | −39% | 72.27 | 48.85 | 3.35 | 16.96 | 1415 | 556 | 61.8 | 1.18 |
| 8 | a Accelerate の dsyrk（ctypes） | 105.96 | −11% | 105.41 | 79.07 | 3.34 | 19.94 | 1080 | 442 | 61.8 | 1.71 |
| 8 | fa fork + Accelerate | 70.97 | −40% | 70.42 | 47.21 | 3.37 | 16.71 | 1400 | 550 | 61.8 | 1.15 |
| 8 | b 環境の BLAS を Accelerate に | 109.20 | −8% | 108.64 | 81.99 | 3.34 | 20.20 | 1078 | 440 | 61.8 | 1.77 |

#### 2023249（7726 反射、P = 514、L.S. 20。3 回ずつ）

| -t | 構成 | wall（最小〜最大） | m に対して | elapsed | Solve l.s. | 載らない | maxrss MiB | フットプリント MiB |
|---:|---|---|---:|---:|---:|---:|---:|---:|
| 1 | m | 5.88（5.86〜5.96） | — | 5.38 | 3.87 | 0.85 | 230 | 90 |
| 1 | a | 5.13（5.07〜5.15） | −13% | 4.56 | 3.08 | 0.81 | 230 | 90 |
| 1 | b | 5.17（5.14〜5.25） | −12% | 4.63 | 3.10 | 0.83 | 244 | 90 |
| 1 | b、`VECLIB_MAXIMUM_THREADS=1` | 5.14（5.11〜5.15） | −13% | 4.61 | 3.08 | 0.83 | 232 | 86 |
| 4 | m | 4.60（4.59〜4.69） | — | 4.10 | 2.77 | 0.66 | 230 | 91 |
| 4 | f | 3.55（3.46〜3.55） | −23% | 2.96 | 1.66 | 0.63 | 212 | 90 |
| 8 | m | 4.86（4.84〜4.92） | — | 4.33 | 2.98 | 0.67 | 244 | 98 |
| 8 | f | 3.68（3.68〜3.68） | −24% | 3.18 | 1.86 | 0.65 | 252 | 100 |
| 8 | a | 4.59（4.58〜4.71） | −5% | 4.07 | 2.73 | 0.67 | 258 | 101 |
| 8 | fa | 4.23（4.09〜4.28） | −13% | 3.72 | 2.37 | 0.69 | 261 | 101 |
| 8 | b | 4.62（4.61〜4.70） | −5% | 4.09 | 2.71 | 0.68 | 254 | 89 |

#### ほかの 5 入力（wall の中央値、秒。3 回ずつ。カッコの中は同じ `-t` の m に対して）

| 入力 | 反射 | `-t1` m | `-t1` a | `-t8` m | `-t8` f | `-t8` a | `-t8` fa |
|---|---:|---:|---:|---:|---:|---:|---:|
| 2243923 | 1051 | 0.75 | 0.76（+1%） | 0.73 | 0.86（+18%） | 0.75（+3%） | 0.87（+19%） |
| 2022948 | 1411 | 0.96 | 0.96（0%） | 0.99 | 0.99（0%） | 0.93（−6%） | 1.00（+1%） |
| 2244034 | 4420 | 3.07 | 2.83（−8%） | 2.73 | 2.54（−7%） | 2.64（−3%） | 2.56（−6%） |
| 1571068 | 5028 | 1.86 | 1.81（−3%） | 1.67 | 1.47（−12%） | 1.64（−2%） | 1.49（−11%） |
| 2243787 | 6797 | 1.97 | 1.95（−1%） | 1.75 | 1.60（−9%） | 1.74（−1%） | 1.53（−12%） |

- fork は反射が約 4000 から効き始め（4420 で −7%、7726 で −24%、89240 で −39%）、1000〜1400 反射では fork の重さ（1 回の組み立てごとに W 個の fork、5〜12 ミリ秒）で損か同じになる（1051 反射で +18%、1411 反射で 0%）。製品では、仕事が小さいときは直列にする必要がある（しきい値は未決。試作は常に fork する）。
- Accelerate（a）は `-t1` の 2506278 で大きく効く（dsyrk 128.6 秒 → 24.5 秒）が、`-t8` では OpenBLAS の 8 スレッド（37 秒）との差が小さい（AMX は性能コアの組に 1 つ）。2023249 と小さい入力では 0〜13%。
- **fa は f に対して、2506278 で 2.6% 速い（70.97 対 72.89 秒）だけで、2023249 では 15% 遅い（4.23 対 3.68 秒）**。fork の子が Accelerate を使うと、子どうしが AMX を取り合い、2506278 では dsyrk の一番遅いワーカーが 27.7 → 23.8 秒になるだけで、2023249（P = 514）では逆に遅くなる。
- b（環境の BLAS）は a と同じ（2506278 `-t1` で 139.3 と 136.5 秒）。`VECLIB_MAXIMUM_THREADS=1` の有無で変わらない（`-t1` で 138.3 と 139.3 秒）。

#### P-0 の形（ブロックごとの numpy の和）の測り

同じ日に測った（右辺の和が numpy の形。今の表の `f`、`a`、`fa` の前の形）。2506278: `a` `-t1` 166.7、`f` `-t4` 95.4、`f` `-t8` 80.3、`a` `-t8` 134.9、`fa` `-t8` 77.5 秒。2023249: `a` `-t1` 5.59、`f` `-t4` 3.63、`f` `-t8` 3.86、`a` `-t8` 5.08、`fa` `-t8` 4.76 秒。右辺の和を flex に戻すと、2506278 の `f` `-t8` は 80.3 → 72.9 秒、`a` `-t1` は 166.7 → 136.5 秒、`a` `-t8` は 134.9 → 106.0 秒（P-0 で「Accelerate は `-t8` で案 1 より遅い」と書いたのは、この形のせい）。出力はどちらの形でも同じ（2506278 の f `-t8` と a `-t1`、2023249、2244034、2022948、1571068 の 7 組で、前の形の run と 0 行。組み立ての正規行列と右辺はビットまで同じ）。

### 2506278 の内訳

`probe_speed_phases.py`（`--proto` で試作の関数を時間付きで入れる）。秒、包含の時間（下の行は上の行の中）。1 回ずつ。m は P-2 の形の main（`-t8`）。

| 区分 | m `-t8` | f `-t8` | fa `-t8` | a `-t1` |
|---|---:|---:|---:|---:|
| job.run 全体 | 118.45 | 72.44 | 70.01 | 138.25 |
| サイクル 10 回（`Refinement.run`） | 92.77 | 50.81 | 48.75 | 98.48 |
| ・組み立て（`build_up`） | 83.91 | 41.92 | 39.84 | 88.17 |
| ・・`data_normal_equations`（サイクル 10 回 + 最後の 1 回） | 86.04 | 39.56 | 37.31 | 73.60 |
| ・・・ワーカーの行（`linearise`、Jacobian、設計行列の行、flex の和。一番遅いワーカー） | （製品のループ 約 47.7 + 積 37.5） | 10.32 | 12.94 | 47.50（直列） |
| ・・・ワーカーの積（dsyrk。一番遅いワーカー） | | 27.68 | 23.83 | 24.48（直列） |
| ・・・親の待ち（fork から最後の `waitpid`） | | 38.25 | 36.01 | |
| ・・・一番遅い / 一番早いワーカーの合計 | | 38.10 / 33.03 | 35.85 / 28.56 | |
| ・・・親が部分和を足す、外積と packed | | 0.44 + 0.82 | 0.45 + 0.81 | 0 + 0.73 |
| ・・smtbx の Fc だけの計算（19 回） | 8.55 | 8.71 | 8.56 | 38.59 |
| ・Cholesky（`solve`） | 5.34 | 5.34 | 5.40 | 5.35 |
| ・逆行列（`do_scale_shifts`、dpotri） | 1.70 | 1.72 | 1.67 | 3.12 |
| `Refinement.evaluate`（Fc だけの計算 2 回） | 4.06 | 4.11 | 4.04 | 17.66 |
| `_final`（su、表） | 12.11 | 7.82 | 7.60 | 12.53 |
| ・`full_covariance`（最後の正規行列の作り直し + 逆行列） | 9.24 | 4.92 | 4.63 | 9.65 |
| Fc の直接和（`dwcut.structure_factors` 5 回） | 5.08 | 5.16 | 5.11 | 5.12 |
| `_fcf_text`、Fourier の差の map | 3.05、3.36 | 3.14、3.36 | 3.09、3.37 | 3.03、3.40 |
| 読み・model・connectivity（`connectivity.build` 2.1、`shelx.build` 1.3、反射の読みと準備 0.6） | 約 4.2 | 約 4.2 | 約 4.2 | 約 4.2 |

次に効く所（f `-t8`、72.4 秒の中の秒）:

1. **ワーカーの待ち 38.3 秒（53%）**。中身は、積（dsyrk、1 スレッド）27.7 秒と、行 10.3 秒。ワーカーの間に差があり（一番遅い 38.1 秒、一番早い 33.0 秒。一番遅いのは効率コア）、連続したブロックの等分では 11 回の組み立てで約 5 秒を待つ。動的に渡すと和の順が決まらなくなる。固定の組に分けて組ごとに渡せば和の順は決まる（メモリは組の数 × P² × 8 バイト）が、試作していない。
2. smtbx の Fc だけの計算 8.7 秒と `evaluate` 4.1 秒（smtbx のスレッド。`-t8` で並列済み。`-t1` では 38.6 + 17.7 秒）。
3. Cholesky 5.3 秒（scitbx。LAPACK の dpotrf で約 0.5 秒だが、step が 1e-13 の桁で変わる）。
4. Fc の直接和 5.2 秒（1 スレッド。OpenMP 無し）。
5. 最後の正規行列の作り直し（`full_covariance`、4.9 秒）。最後の shift の後の構造なので使い回せない。
6. 読み・model・connectivity 約 4 秒。

a `-t1`（138 秒）の内訳は、反射のループが 47.5 秒（製品と同じ）、dsyrk が 24.5 秒（製品の OpenBLAS では 128.6 秒）、smtbx の Fc だけの計算が 38.6 秒（`-t1` では 1 スレッド。`-t8` の 8.7 秒）。Accelerate の `-t1` は、`-t8` の fork の「行 10.3 + 積 27.7」と比べて、積が AMX で速い代わりに行が直列。

### 出力の比べ

**7 入力**（.res と .fcf は、全部の run で 0 行の違い）。.lst の違いの本数（カッコは `-` と `+` の合計。厳密な数。標準出力は同じ行の写し）。3 回ずつの run は 3 回とも同じ数。「今」は main の `-t1` と `-t8` の間の違い。

| 入力 | a `-t1`（m `-t1` に対して） | f `-t8`（m `-t8` に対して） | a `-t8`（m `-t8`） | fa `-t8`（m `-t8`） | f `-t4`（m `-t4`） | 今の m `-t1` と `-t8` | f `-t4` と f `-t8` |
|---|---:|---:|---:|---:|---:|---:|---:|
| 2243923 | 0 | 0 | 0 | 0 | — | 0 | — |
| 2022948 | 1（2） | 0 | 0 | 0 | — | 0 | 0 |
| 2244034 | 6（12） | 7（14） | 1（2） | 7（14） | — | 2（4） | 3（6） |
| 1571068 | 2（4） | 3（6） | 4（8） | 2（4） | — | 4（8） | 1（2） |
| 2243787 | 0 | 0 | 0 | 0 | — | 0 | — |
| 2023249 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| 2506278 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |

- **`-t` による違い**: f の `-t4`、`-t8` と m の `-t1` を互いに比べた。2506278 と 2023249 は、m の `-t1`、`-t4`、`-t8`、f の `-t4`、`-t8`、fa の `-t8` の全部が互いに 0 行。2244034 は、今の m の `-t1` と `-t8` の間が .lst の 2 本（合計 4 行。原子名 1 組、符号と名指し 1 組）で、f（`-t8`）は m に対して 7 本（合計 14 行）を足す（m の `-t1` に対しても 7 本）。f の W（= `-t`）を 2、3、4、6、8 にした 5 回（各 1 回。`out/p3/time/` の `_f`）の .lst の違いは、2244034 が 3〜6 本（合計 6〜12 行）、1571068 が 0〜2 本（合計 0〜4 行）、2022948 が 0〜1 本（合計 0〜2 行）。W と `-t` の混ざりを分けて読むと、次のとおり。(1) 2244034 は 3 ブロック（2048 反射ずつ。`normal_eqns.BLOCK_SIZE`）で、W = 3、4、6、8 は区間が同じ（ブロック 1 つずつ。空の worker は 0 を足すだけ）。この 4 つの間の違い（3〜6 本）は、和の結びつきが同じなので、`-t`（smtbx と親の BLAS のスレッド）から来ると読める（コードから読んだ推論。`-t` だけを替えた run では確かめていない）。W = 2 は 2 つの worker が 3 ブロックを 1 つと 2 つに分けるので、区間が違う。(2) W が和の結びつきを変えることは、正規行列の差で確かめた（2506278 の `-t1` の組で、直列との最大の差が f4 で 5.8e-8、f8 で 6.0e-8。`out/p3/chain2.log`）。1571068（3 ブロック）と 2022948（1 ブロック）でも、W = 3、4、6、8 の間の違い（1571068 は 0〜2 本、2022948 は W = 3 だけが 1 本）は、同じ読みで `-t` から来る。
- **違いが出る所**: 2244034 は、収束した後のサイクルで shift が 0.000 と印字される表の行。1571068 は、3 原子の最小二乗平面の偏差（0 になるはずの値の符号）。2022948 は、差の map の `Deepest hole` の座標（周期の同じ点）。大きい 2506278 と 2023249 では出ない。
- **行の種類**（行ごとに分けた。`probe_speed_diffs.py`）:

  | 種類 | 何の行か | どこで出たか | 今の main の `-t1` と `-t8` の間にもあるか |
  |---|---|---|---|
  | 符号付きの 0 | 値が 0 に丸められた数の符号（`-0.000` と `0.000`）。収束後のサイクルの表の `OSF` の行の shift、`Mean shift/esd` の行の `Maximum`、最小二乗平面の表の偏差（`-0.0000` と `0.0000`。3 原子の面） | f、fa、a。2244034、1571068 | ある（1571068 の 4 本（合計 8 行）は全部この種類、2244034 にも） |
  | 収束後の `Max. dU` と `Maximum` の名指し | 収束後のサイクルの `Max. shift = 0.000 A for H8A  Max. dU = 0.000 for C24` と `Mean shift/esd = 0.000  Maximum = 0.000 for y H8A` の行。値は 0.000 と印字され、名指す原子やパラメータ（と符号）が違う | f、fa、a。2244034 | ある（2244034 の 2 本（合計 4 行）） |
  | `Deepest hole` の周期の同じ点 | `Deepest hole -0.34 at 0.0000 0.0000 0.7023` が `1.0000 0.0000 0.7023`（x が 0 と 1。同じ点） | a `-t1`、2022948 の 1 本（合計 2 行）だけ（P-0 でも a だけ） | ない（Accelerate の `-t1` だけ） |

  新しい種類は無い。数の大きさ（桁）の違いは、.res と .fcf に出ていない（0 行）ので、.lst の違いは全部、印字の符号と名指しの違いで、数値の桁の違いではない。`probe_speed_diffs` が `other` に分けた行（`=-0.000` が 1 語になる、名指しの語の数が違う）は人が読み、全部が値 0.000 と印字された行の名指しと符号の違いだった（P-3 の時間の記録の全部の組で確かめた）。
- **保存した 40 入力**（`out/listing-survey/` の 28 と `out/l6survey/` の 12。`takanawa t -tN` の形。`-t1` と `-t8` の main、f `-t4`・`-t8`、a `-t1`・`-t8`、fa `-t8`、`--copy`、環境の BLAS の替え `-t1`・`-t8`）:

  | 比べ | 違った入力 | 違う行（本数。カッコは `-` と `+` の合計） |
  |---|---:|---|
  | a `-t1` と m `-t1`、a `-t8` と m `-t8`、fa `-t8` と m `-t8`、`--copy` と m `-t1` | 0 | 0 行 |
  | f `-t8` と m `-t8` | 1（npd） | .lst の 1 本（合計 2 行。符号付きの 0。原子の表（`ATOM x y z sof U11 ...`）の U23 が `0.00000` と `-0.00000`） |
  | f `-t4` と m `-t8` | 1（npd） | 同じ 1 本（合計 2 行） |
  | f `-t4`・`-t8` と m `-t1` | 0 | 0 行 |
  | fa `-t8` と m `-t1` | 1（npd） | 同じ 1 本（合計 2 行） |
  | f `-t4` と f `-t8` | 0 | 0 行 |
  | m `-t8` と m `-t1`（今） | 1（npd） | 同じ 1 本（合計 2 行） |
  | 環境の BLAS の替え `-t1` と m `-t1`、`-t8` と m `-t8` | 1（npd）ずつ | 同じ 1 本（合計 2 行） |

  npd の違いは、どれも m の `-t1` と `-t8` の間にもある同じ行。f は 40 入力の全部で m `-t1` と同じ出力。**fork を通った入力は 25**（plain の経路）、EXTI（exti）、SWAT（swat）、双晶（twin2）の 3 入力は製品の関数に戻った（fork を通っていない）、12 入力は L.S. 0 などで正規行列を作らない。ccdc（2333601）は 12 入力の中。
- **環境の BLAS の替え（b）**: 2506278 と 2023249 の `-t1`、`-t8`、`VECLIB_MAXIMUM_THREADS=1`、全部、同じ `-t` の main の env の run と .res、.lst、.fcf、標準出力が 0 行の違い。
- **Linux**: 下の「Linux」。

### 正規行列と右辺の差

`probe_speed_normal.py`（L.S. 0 で作った object の、1 回目のサイクルの 1 回の組み立て。製品の関数との差。packed の上三角の最大の差と、最大の値に対するその比。2506278 の列は比だけを書く）。P-0 の「2.3e-15」「1e-10」と同じ測り方。

| 構成 | 2023249（P = 514）正規行列 | 右辺 | 2506278（P = 2441）正規行列 | 右辺 |
|---|---|---|---|---|
| f W = 4 | 4.7e-10 / 2.1e6 = 2.2e-16 | 1.3e-12 / 0.89 = 1.4e-12 | 2.4e-15 | 1.0e-10 |
| f W = 8 | 2.2e-16（W = 4 と同じ。ブロックが 4 つだけ） | 1.4e-12 | 2.4e-15 | 1.0e-10 |
| a（Accelerate、直列） | 1.4e-9 = 6.6e-16 | **0（ビットまで同じ）** | 3.3e-15 | **0** |
| fa W = 8 | 6.6e-16 | 1.4e-12 | 2.3e-15 | 1.0e-10 |
| 今の m `-t8` と m `-t1`（BLAS のスレッド数と smtbx のスレッドの違い） | 2.2e-8 = 1.0e-14 | 2.5e-13 = 2.8e-13 | 1.8e-14 | 1.1e-11 |
| `--copy`（直列の写し）、製品の関数をもう 1 回 | 0 | 0 | 0 | 0 |

- **正規行列の差は、今の `-t1` と `-t8` の間の差より小さい**（f、a、fa は 2e-16〜3e-15、今の `-t` の違いは 1e-14〜2e-14）。右辺は f の方が 10 倍大きい（f は区間ごとの部分和を足す結びつきが変わる。今の `-t` の違いは 1e-11）。a は積だけを替えるので、右辺は同じ。製品は、打ち消し合う右辺のベクトルの和を smtbx の順に意図して保っている（`src/takanawa/normal_eqns.py:141-143` のコメント）。fork はこの順を変えるので、右辺の差（相対 1e-10）は今の `-t` の違い（1.1e-11）の約 10 倍になる。候補: ワーカーが反射ごとの行（または右辺の寄与）を共有メモリに書き、親が反射の順に和を取れば、右辺を直列とビットまで同じにできる見込み（P-3 で numpy の和が flex の和と同じ値になることは確かめた。この形は試作していない）。
- 2023249 で W = 4 と 8 の差が同じなのは、7726 反射が 4 ブロック（2048 反射ずつ）で、W = 4 でも 8 でもブロック 1 つずつの区間になるから。

### Linux（GitHub Actions の ubuntu）

`scripts/dev/probe_speed_linux.py` を、ブランチの `.github/workflows/tests.yml` を一時的に変えて（ubuntu だけ、pytest の代わりにこの確かめ）`gh workflow run` で回した（run 45720462376、success。確かめた後、`tests.yml` は main と同じに戻した）。COD の 3 入力（2023249、2244034、1571068。`tests/data/cod/*.cif` から `probe_speed_prepare.py` で作る）を、m の `-t1`、`-t4` と f（W = 4、`-t4`）で回した。ubuntu-latest は 2 コア（Linux 7.0.0-azure、glibc 2.43、Python 3.14.10、numpy 2.5.5）。

- **止まらなかった**（9 run 全部 exit 0）。f の run は、fork した組み立て 21 回（1571068 は 5 回）、**ワーカーの BLAS は 1 スレッド**（`openblas_get_num_threads()` が全ワーカーで 1）。見つかった OpenBLAS は `/home/runner/micromamba/envs/takanawa/lib/libopenblasp-r0.3.34.so`。
- この Linux の conda の OpenBLAS は **pthread 版**（`libopenblasp`）。P-0 が心配した OpenMP 版（libgomp）は、この環境では入らなかった（OpenMP 版の Linux の env は未確認）。macOS の env は OpenMP 版（`libopenblas-0.3.34-openmp`、llvm-openmp）。
- fork の `DeprecationWarning` は **Linux では出なかった**（親が fork の前にマルチスレッドの BLAS を呼ばず、親のスレッドが 1 つのため（理由は推測。確かめていない））。macOS では出る（親に OpenMP のスレッドがある）。
- 出力の違い（.lst の本数。カッコは `-` と `+` の合計。標準出力は同じ行の写しで別に数えない）:

  | 入力 | f `-t4` と m `-t4` | m `-t4` と m `-t1`（今） | f `-t4` と m `-t1` |
  |---|---:|---:|---:|
  | 2023249 | 0 | 0 | 0 |
  | 2244034 | 5 本（合計 10。原子名 1 組、符号と名指し 3 組、符号付きの 0 が 1 組） | 5 本（合計 10。符号と名指し 2 組、符号付きの 0 が 2 組、名指し + 符号 1 組） | 5 本（合計 10） |
  | 1571068 | 1 本（合計 2。符号付きの 0 が 1 組） | 1 本（同） | 2 本（合計 4） |

  .res と .fcf は 3 入力とも全 run で 0 行。行の種類は macOS と同じ 2 種類（符号付きの 0、収束後の `Max. dU` と `Maximum` の名指し）。**Linux の m の `-t1` と `-t4` の間（今）が、f が足す違いと同じ大きさ**。
- 速さは 2 コアなので参考にならない（f は W = 4 を 2 コアで回すので m より遅い。2023249 で m `-t4` 6.8 秒、f 7.7 秒）。Windows には fork が無いので回していない。
- macOS の fork の子で Accelerate を使う形（fa）は Apple の保証の外だが、この測りの fa の run（速さ 19 回 + P-0 の形 19 回、メモリ 2 回、フェーズ 1 回、保存した 40 入力 1 通り、正規行列の確かめ）は全部 exit 0 で、**ハングや異常終了は無かった**。ただし下の「凍結した実行ファイル」の小さい試験で、**子で初めて Accelerate を読み込むと子が異常終了する**ことがあった。試作の fa は、親が fork の前に Accelerate を読み込む。

### メモリ

`probe_speed_memtree.py`（1 秒ごとに `ps` で、3 秒ごとに `footprint` で、プロセスの木を見る。サンプルなので、ピークをそのまま取れていない。たとえば m の `-t8` で、`/usr/bin/time -l` のピーク 447 MiB に対して、サンプルは 230 MiB）と、親の `ru_maxrss`（`/usr/bin/time -l` のフットプリント）、ワーカーの `ru_maxrss`（`wait4`）。MiB。**共有ページ（fork の copy-on-write、無名の共有メモリ）を、`ps` の RSS は親と子の両方で数える**ので、RSS の合計は実際より大きい。

| 入力、`-t` | 構成 | 親の maxrss | 親のフットプリント | ワーカーの maxrss の合計 | プロセスの木の RSS の合計（サンプル） | 木のフットプリントの合計（サンプル。親 + ワーカー） |
|---|---|---:|---:|---:|---:|---:|
| 2506278 `-t8` | m | 1113 | 447 | — | 1083 | 230（サンプル。実際のピークは 447） |
| 2506278 `-t8` | f | 1415 | 556 | 1786（8 つ） | 2595（9 プロセス） | 1149（ワーカー 8 つで 1013、1 つ約 126） |
| 2506278 `-t8` | fa | 1400 | 550 | 1375 | 2137 | 1048（ワーカー 8 つで 919、1 つ約 115） |
| 2506278 `-t4` | f | 1137 | 314 | 882 | | |
| 2023249 `-t8` | m | 244 | 98 | — | 242 | 88 |
| 2023249 `-t8` | f | 252 | 100 | 252 | 326 | （ワーカーが短命でサンプルに入らない） |

- ワーカーの 1 つの実際のメモリは約 126 MiB（2506278。f）。内訳（P = 2441）: 自分の設計行列のブロック 2048 × P × 8 = 40 MB、`design.T @ design` の一時の行列 48 MB、共有メモリの自分の部分和 P² × 8 = 48 MB。fa は dsyrk が共有メモリの部分和に直接足すので、一時の 48 MB が無く、約 115 MiB。式は **W × (2 P² + 2048 P) × 8 バイト**（f。ワーカーの分だけで、ワーカーが書く共有メモリの部分和 W × P² × 8 を含む）。P = 2441、W = 8 で約 1.0 GiB（ワーカー 8 つの木のフットプリントのサンプルの合計 1013 MiB と合う）。**P = 5000 では W = 8 で約 3.6 GiB、P = 10000 では約 13 GiB**（P² に比例）。親の分は入っていない: 親の P² の正規行列（P = 2441 で約 45 MiB）と、親が共有の部分和を読むときに親の空間にも写るページ（W × P² × 8 ≈ 364 MiB、P = 2441、W = 8。ワーカーの部分和と同じ物理ページ）。親の `ru_maxrss` の +302 MiB（m `-t8` 1113 → f 1415）は、その写像で説明できそう（見込み。確かめていない）。16 GB の機械で P が 1 万を超える構造では、W を P から決める（メモリで W を制限する）必要がある。
- 親のフットプリントも fork で増える（447 → 556 MiB、+109 MiB。原因は調べていない）。
- `.lst` の `Memory required`（`job.py` の `ru_maxrss` の親の分だけ）は、fork の子を数えない。製品に入れるときは、足す（`RUSAGE_CHILDREN` など）か、親だけと決める。

### 凍結した実行ファイル（PyInstaller）で

`scripts/dev/probe_speed_frozen.py`（takanawa のコードを使わない小さい試験。numpy だけ）を PyInstaller の onedir で凍結し（`env/bin/pyinstaller --onedir --paths scripts/dev`）、親が BLAS を使った後で 4 つの子を fork し、各子が OpenBLAS を探して 1 スレッドにし、numpy の `A.T @ A` と ctypes 経由の Accelerate の `cblas_dsyrk` を作って比べる。

| 形 | 親が先に Accelerate を読み込む | 子が初めて読み込む（`--load-in-child`） |
|---|---|---|
| スクリプト（`env/bin/python`） | 3 回とも 4 つの子が全部成功 | **3 回とも 4 つの子が全部 `SIGABRT`**（`objc: +[NSString initialize] may have been in progress in another thread when fork() was called ... Crashing instead.`） |
| 凍結した実行ファイル | 3 回とも全部成功 | 3 回とも全部成功 |

- 凍結した実行ファイルでも `os.fork` は動き、OpenBLAS（`_internal/libopenblas.0.dylib`）は dyld の一覧から見つかって 1 スレッドになり、Accelerate の `cblas_dsyrk` は numpy の積と 1.6e-15〜1.9e-15（相対）で合う。
- **子で初めて Accelerate を読み込むと異常終了する**（スクリプトの形）。Objective-C の runtime が、fork した子で `+initialize` を安全に呼べないため（Apple が fork の後の子での使用を保証していないことの実例）。試作の fa は、親が先に読み込む形で、全 run が成功した。製品に入れるなら、fork の前に親が Accelerate を読み込むことと、その形でも保証が無いことを承知で選ぶ必要がある。
- takanawa の実行ファイル全体（`bin/takanawa_applesilicon/`）で fork を試したのではない。**未確認**（`bin/` は触っていない。試験は機構だけ）。

### 案 3 (b): 環境の BLAS を Accelerate に

`out/p3/env-accel/`（`micromamba create -p ... python=3.14 cctbx-base=2026.9 scipy=1.18 libblas=*=*newaccelerate liblapack=*=*newaccelerate libcblas=*=*newaccelerate`。パッケージは main の `.mamba` の cache を使って 1 分ほどで作れた。891 MB。メインの env は変えていない。測った後で消した）。製品はそのまま（`PYTHONPATH=src env-accel/bin/python -m takanawa.cli`）。

- 時間は上の表の `b`: 2506278 `-t1` 239.2 → 139.3 秒（−42%）、`-t8` 118.6 → 109.2 秒（−8%）。2023249 `-t1` 5.88 → 5.17 秒、`-t8` 4.86 → 4.62 秒。案 3 (a) と同じ（136.5、106.0 秒）で、コードを変えない。
- 出力: 2506278 と 2023249 の `-t1`、`-t8`、`VECLIB_MAXIMUM_THREADS=1` の全部が、main の env の同じ `-t` の run と .res、.lst、.fcf、標準出力で **0 行**。保存した 40 入力は `-t1`、`-t8` とも main と 1 入力（npd。.lst の 1 本（合計 2 行）、符号付きの 0。main の `-t1` と `-t8` の間にもある行）。
- `-t` の効き: Accelerate では `OPENBLAS_NUM_THREADS` は効かない。`VECLIB_MAXIMUM_THREADS` は `cli.py` が設定しないが、設定してもしなくても `-t1` の時間は同じ（138.3 と 139.3 秒）。AMX は性能コアの組に 1 つで、スレッドを増やしても伸びない（`-t8` で 8% しか縮まないのは a と同じ理由）。
- 製品への入れ方: `environment.yml` は全プラットフォーム共通なので、Mac だけに `libblas=*=*newaccelerate` を指定するには別の書き方（Mac 用の env のファイル）が要る。実行ファイルの BLAS が Accelerate になる（PyInstaller がどの libblas を同梱するか、`takanawa.spec`、同梱した実行ファイルの出力）は**未確認**。numpy、scipy（dpotri）、cctbx の BLAS を呼ぶ所が全部替わる。この確かめは 2 入力 + 40 入力だけ。
- fork と重ねる（子の BLAS を 1 スレッドにする）には、OpenBLAS が無いので、`limit_blas_threads` が例外を出す。重ねた形は fa と同じ（子が Accelerate）になる。測っていない。

### 製品に入れるときの手間と危うさ

**案 2（fork）**

- 手間: 大（3 ステップ程度）。(1) plain の経路を、ブロックの区間を受け取る関数にして、ワーカーに分ける（`os.fork`、共有メモリの部分和、親が区間の順に足す。ワーカーの BLAS を 1 スレッドに。固定の分け方と W のしきい値）+ 単体試験（直列との差 1e-13 より小さいこと、W = 1、2、3、8、ブロックより多い W）。(2) EXTI、SWAT、双晶（HKLF 5 と merohedral）、Debye-Waller 補正の経路を、同じ関数に載せる（`corrected_observable_grad`、`extinction_gradient`、`swat_gradient`、双晶の混合は反射ごとのループの中にある。`ls`、`correction`、`swat_state` は fork で子に渡るので、`correction.differences(indices[start:end])` もワーカーが呼べるが、経路ごとの確かめが要る。保存した 40 入力のうち EXTI、SWAT、twin2 は今回の試作の外）。(3) `-t` の意味、Windows、小さい入力の直列への切り替え、`.lst` の `Memory required`。
- restraint の線形な経路（`linear_covariance`）は `data_normal_equations` と別の経路（`np.linalg.inv`）で、fork の対象外。
- **`-t` の意味が変わる**: 今は BLAS と smtbx のスレッド数。fork では W（ワーカーの数）で、BLAS は 1 スレッド。`-t` を付けないとき（今は全コア）の W は `os.cpu_count()`（8。効率コアを含む）になり、**結果が機械のコアの数に依る**（今も BLAS のスレッド数と smtbx のスレッドで `-t` に依るが、W は和の結びつきを替える）。固定の数の組（たとえば 8 組）に分けてワーカーに渡せば、W に依らない。試作していない。
- 小さい入力: fork は 1000〜1400 反射で +18% の損。しきい値（ブロック数が W 未満なら fork しない、など）が要る。
- Windows: `os.fork` が無い。直列のまま（`-t` は今のスレッドの意味）。
- `DeprecationWarning`: macOS では「multi-threaded, use of fork() may lead to deadlocks」が出る（親に OpenMP のスレッド）。Linux では出なかった。出さない工夫（`warnings.catch_warnings`。試作はこれで記録した）が要る。
- メモリ: W × (2 P² + 2048 P) × 8 バイト（P = 2441、W = 8 で約 1.0 GiB。親の分、つまり親の P² の正規行列と、親が写す共有の部分和（約 364 MiB）は入っていない）。大きい P では W を制限する。
- PyInstaller: 機構（`os.fork`、OpenBLAS の検出と 1 スレッド化）は動いた。takanawa の実行ファイル全体は未確認。
- Linux の OpenMP 版 OpenBLAS（libgomp）の env では、fork の後の子が OpenMP の並列領域に入ると止まる恐れ（子の BLAS を 1 スレッドにするので入らない設計だが、未確認）。
- Python が fork の使用を保証しているのではない（3.14 は multi-threaded な親からの fork に `DeprecationWarning`）。今回の run（fork を使った run は速さの測り 84、W の試験 16、メモリとフェーズ 6、保存した 40 入力 × 3 構成 120 で、全部 exit 0）でハングは無かった。
- 出力: .res と .fcf は 0 行。.lst に、今の `-t` の間と同じ種類の違い（符号付きの 0、収束後の名指し）が、収束後に shift が 0.000 と印字され続ける入力で出る。
- 子の終わり方: 子は必ず `os._exit` で終える（試作は守っている）。そうしないと、親の .lst と標準出力のまだ書いていないバッファが子の終わりでも書かれ、二重に出る。
- 失敗のとき: 試作は、ワーカーの 1 つが失敗すると、その時点で例外を出し、ほかの子を止めも回収もしない（親は `wait4` の順に待ち、最初の失敗で止まる）。Ctrl-C、SIGTERM、1 つの子の失敗のときに、残りの子を止めて回収する作りが要る（試作していない）。
- 右辺の和の順: 上の「正規行列と右辺の差」のとおり、製品は右辺の和の順を smtbx の順に保っている（`src/takanawa/normal_eqns.py:141-143`）。fork の作りを製品に入れるときは、ワーカーが反射ごとの行（または右辺の寄与）を共有メモリに書き、親が反射の順に和を取る形を検討する（候補。試作していない）。
- `.lst` の `Running N threads` の行: fork では W（worker の数）と親の BLAS・smtbx のスレッドのどちらの意味で書くかを、spec で決める必要がある。

**案 3 (a)（Accelerate の dsyrk、ctypes）**

- 手間: 小。`normal += design.T @ design` の 1 行（全経路が通る所）を、macOS のときだけ `cblas_dsyrk`（上三角）に替える（試作は 20 行ほど）。ほかのプラットフォームは numpy のまま。`cblas_dsyrk` のシグネチャと row-major の指定の単体試験（numpy の積と相対 1e-14 で合う）。
- Accelerate は macOS の system framework で、同梱しない（実行ファイルに入れるものが無い）。凍結した小さい試験で動いた。
- 出力: 正規行列が相対 1e-15 の桁で変わり、右辺は同じ。.lst の違いは 3 種類（上の表）。**プラットフォームで最後の桁が違う**（macOS は Accelerate、Linux と Windows は OpenBLAS。今も Mac と Linux で起こりうる種類）。
- `-t` は効かない（Accelerate のスレッドは `VECLIB_MAXIMUM_THREADS`。AMX は伸びない）。効くのは `-t1` の Mac。
- 危うさ: macOS の版で Accelerate の実装が変わりうる（出力の最後の桁が OS で変わる）。

**案 3 (b)（環境の BLAS）**

- 手間: 小（環境の変更）。Mac だけの env の指定、実行ファイルの確認が要る。製品のコードは変えない。持ち主の了承が要る（環境の変更）。
- 出力: 0 行（2 入力）、40 入力で 1 入力 1 本（合計 2 行）。numpy、scipy、cctbx の全部の BLAS が替わるので、影響が広い。
- Linux・Windows は変わらない（OpenBLAS）。macOS でも `-t` が BLAS に効かなくなる。

### 持ち主に決めてほしいこと

| 案 | 2506278 `-t1` | `-t8` | 2023249 `-t1`、`-t8` | 出力の違い（.res・.fcf は全部 0 行。.lst は違う行の本数、カッコは `-` と `+` の合計） | 動くプラットフォーム | 手間 |
|---|---:|---:|---|---|---|---|
| 案 2 fork（W = `-t`） | 変わらない | 118.6 → **72.9**（−39%）、`-t4` 122.1 → 85.7 | 変わらない、4.86 → 3.68（−24%） | .lst: 2244034 7 本（合計 14 行）、1571068 3 本（合計 6 行）（今の `-t` の違いは 2 本、4 本）。保存した 40 入力は main の `-t1` と 0 入力。符号付きの 0 と収束後の名指し | macOS、Linux（Windows は直列）。Linux で動いた | 大（3 ステップ、メモリ W × P²、`-t` の意味） |
| 案 3 (a) Accelerate の dsyrk | 239.2 → **136.5**（−43%） | 118.6 → 106.0（−11%） | 5.88 → 5.13（−13%）、4.86 → 4.59（−5%） | .lst: 2022948 1 本（合計 2 行。`Deepest hole` の周期）、2244034 6 本（合計 12 行。`-t1`）と 1 本（合計 2 行。`-t8`）、1571068 2 本（合計 4 行）と 4 本（合計 8 行）。40 入力は 0 入力 | macOS だけ | 小 |
| 案 3 (b) 環境の BLAS | 239.2 → 139.3（−42%） | 118.6 → 109.2（−8%） | 5.88 → 5.17、4.86 → 4.62 | 2 入力 0 行。40 入力で 1 入力 1 本（合計 2 行。符号付きの 0） | macOS だけ（環境） | 小（環境の変更、実行ファイルは未確認） |
| 案 2 + 案 3 (a)（fa） | 測っていない（W = 1 は直列で a と同じ作り） | 118.6 → 71.0（−40%） | 4.86 → 4.23（−13%。f の 3.68 より遅い） | f と同じ。.lst: 2244034 7 本（合計 14 行）、1571068 2 本（合計 4 行） | macOS だけ（子で Accelerate は Apple の保証の外。子で初めて読むと異常終了することがある） | 大 |

違いを「印字の揺れの中」としてよいかを聞く点（行の種類ごと。上の「行の種類」の表）:

1. **符号付きの 0**（`-0.000` と `0.000`。収束後のサイクルの表と平面の偏差）: 案 2、案 3 (a)、(b) のどれにも出る。今の `-t1` と `-t8` の間にもある。
2. **収束後の `Max. dU` と `Maximum` の名指し**: 案 2、案 3 (a) に出る。今の `-t` の間にもある。
3. **`Deepest hole` の周期の同じ点**（x が 0.0000 と 1.0000）: 案 3 (a) の `-t1` だけ（2022948）。今の `-t` の間には無い。案 2 には出なかった（7 入力と 40 入力）。(b) にも出なかった（2 入力と 40 入力）。

**おすすめ: 案 2（fork）を採り、案 3 は fork と重ねない。** 理由:

- 案 2 は、既定（`-t` なし = 全コア）の 2506278 を 119 → 73 秒にし、shelxl の 1.92 倍を 1.18 倍にする。2023249 でも −24%。出力は .res・.fcf が全 run で 0 行で、.lst の違いは今の `-t` の違いと同じ 2 種類の印字の揺れ。Linux でも止まらずに動いた。
- 案 3 は fork の上では 3% しか足さず（2506278 `-t8` 72.9 → 71.0 秒）、2023249 では fork より遅くなる。macOS の fork の子で Accelerate を使うのは Apple の保証の外で、子で初めて読むと実際に異常終了した。重ねない。`-t1` の Mac の速さ（239 → 137 秒）が欲しいときだけ、(a) を別に足す（小さい手間。(b) は同じ効きだが環境全体の変更なので勧めない）。
- 案 2 を入れる前に決めること: (i) `-t` の意味（W）と、`-t` なしの既定の W（コア数。結果がコア数に依ってよいか、固定の組に分けて W に依らなくするか。固定の組にしても、今の `-t` の違い（smtbx と OpenBLAS のスレッド）は残る）、(ii) 小さい入力を直列にするしきい値、(iii) EXTI、SWAT、双晶、Debye-Waller の経路も fork に載せるか（載せない経路は直列のまま）、(iv) メモリで W を制限するか。

### 分からなかったこと、次に効く所

- 製品の形での測り。試作は plain の経路だけ（EXTI、SWAT、双晶、Debye-Waller 補正は製品の関数）で、小さい入力でも常に fork する。しきい値を入れた形の測りはしていない。
- 固定の数の組に分けて W に依らない出力にする形、ワーカーへの動的な割り当て（効率コアの待ち 約 5 秒）、`W < ブロック数` のときの組の数。どれも試作していない。
- 実行ファイル全体（`bin/takanawa_applesilicon/`）での fork と Accelerate。機構だけの小さい試験で確かめた。
- Linux の OpenMP 版 OpenBLAS（libgomp）の env、Windows、Intel Mac。
- 2506278 より大きい構造（P が大きいと W × P² のメモリ）。
- shelxl はこの作業で回していない（比は P-0 の値）。
- 案 2 と環境の BLAS の替え（b）を重ねた形。
- 環境の BLAS の替え（b）の `libblas` が cctbx の BLAS を呼ぶ所と scipy の dpotri に及ぼす影響を、細かくは見ていない（2 入力と 40 入力の出力が同じことだけ）。Python の micro 版が違う（3.14.10 と 3.14.8）。
- fork の子の `maxrss` と物理フットプリントは、ワーカーの終わりの `proc_pid_rusage`（`ri_lifetime_max_phys_footprint`）で測り直すとサンプルの穴が無くなる。

### 試験とスクリプト

- 単体試験（製品を変えていないので、全体と slow は回していない）: `PYTHONPATH=src env/bin/python -m pytest -q tests/unit` **3543 passed**、136.71 秒（0 failed）。
- 変えたスクリプト（`scripts/dev/`）: `probe_speed_proto.py`（書き直し。引数が `takanawa` と同じ形、flex の和が既定、`--numpy-sums`、`--copy`、`--info`、ワーカーの BLAS の検出と確認、`proto_info.json`）、`probe_speed_run.py`（`--no-top`、`--wait-quiet`、`--proto-info`。run ごとに takanawa 以外の最大の CPU と待った回数を書く）、`probe_speed_phases.py`（`--proto`、P-2 の関数の時間）、`probe_speed_tables.py`（`--memory`）、`probe_speed_compare.py`（`exact_diff`）。新しいスクリプト: `probe_speed_diffs.py`（違う行の数と種類）、`probe_speed_p3cmp.py`（速さを測った run の出力の比べ）、`probe_speed_b40.py`（保存した 40 入力）、`probe_speed_normal.py`（正規行列と右辺の差）、`probe_speed_memtree.py`（プロセスの木のメモリ）、`probe_speed_linux.py`（Linux の確かめ。CI で回した）、`probe_speed_frozen.py`（凍結した実行ファイルの確かめ）。
- `.github/workflows/tests.yml` は、Linux の確かめのために一時的に変え（ubuntu だけ、pytest の代わりに `probe_speed_linux.py`）、確かめた後に main と同じに戻した（`git diff main -- .github/` が空）。

### spec の文案（オーケストレーター用）

製品の値は変えないので、spec の文案は要らない。§12（非機能）の「速度」の最後（step P-2 の文の後、「直す順は GitHub の issue takanawa_private#3。」の前）に足す 1〜2 文の案:

> **step P-3（2026-11-26、`findings/speed.md`）**: P-0 の案 2（反射のブロックを fork した W 個のプロセスに分ける。POSIX のみ）と案 3（正規行列の積を Apple の Accelerate の dsyrk に。macOS のみ）を、P-2 と R-4 の後の main で測り直した（製品は変えていない）。2506278 は `-t8` で 119 → 73 秒（fork）、`-t1` で 239 → 137 秒（Accelerate）で、shelxl（62 秒、179 秒）に対して 1.18 倍、0.76 倍。.res と .fcf は全部同じ、.lst の違いは、7 入力と保存した 40 入力で最大 7 本（`-` と `+` の合計 14 行）。種類は符号付きの 0（サイクルの表、最小二乗平面の偏差、原子の表の U23）と収束後の名指しで、今の `-t` の間と同じ。Accelerate の `-t1` だけは `Deepest hole` の周期の同じ点（x = 0 と 1）が違う。どれを製品に入れるかは持ち主の決定待ち。

## Linux の機械での SHELXL との比べと、時間の内訳（2026-12-23、0.5.0 の出発点）

Ryzen 5 3500（6 コア）、Ubuntu 26.04、x86_64 の SHELXL 2025/1（仮想マシンなし）、takanawa は main の 72c55e3（単精度が既定。env 版、Python 3.12、OpenBLAS）、どちらも `-t6`。`scripts/dev/time_readme.py` で、ほかの処理が無いことを毎回確かめ、5 回ずつ交互に回した中央値（範囲）。R1 は 5 件とも同じ。

| 入力 | パラメータ | L.S. | takanawa（秒） | SHELXL（秒） |
|---|---:|---:|---:|---:|
| 2243923 | 67 | 10 | 0.61 (0.60-0.61) | 0.22 (0.22-0.22) |
| 2244034 | 344 | 20 | 1.29 (1.28-1.29) | 0.42 (0.42-0.42) |
| 2023249 | 515 | 20 | 2.03 (2.01-2.04) | 0.85 (0.85-0.85) |
| 2333601 | 1529 | 10 | 8.14 (8.10-8.20) | 14.07 (13.87-14.07) |
| 2506278 | 2442 | 10 | 26.35 (26.27-26.48) | 103.43 (102.23-103.43) |

**0.4.0 の配る実行ファイル**（linux_x86_64、6a0043c のビルド。同じ機械、同じ測り方。README の表はこの値）: 2243923 0.61 と 0.22、2244034 1.35（1.34-1.35）と 0.42、2023249 2.10（2.09-2.12）と 0.85、2333601 8.80（8.79-8.85）と 14.07、2506278 28.59（28.53-28.74）と 103.03（takanawa と SHELXL、秒）。R1 は 5 件とも同じ。env 版より 0〜9 % 遅い。違いは Python（3.14 と 3.12）、numpy と OpenBLAS のビルド、main の進み（一般の双晶など）で、どれが効くかは調べていない（0.5.0 で見る）。

内訳（別の 1 回の通し）。**起動** は wall − `Total elapsed time`、**読み込み** は .lst の Time profile の `Read and process instructions` と `Read intensity data`、**サイクル** は `Structure factors and derivatives`・`Sum l.s. matrices`・`Solve l.s. equations`、**ほか** は残り（takanawa では、ほとんどが精密化の後の仕事: 最後の倍精度の行列、逆行列、表、.fcf、差フーリエ、Q ピーク。組み立ての一部も入る）。

| 入力 | プログラム | 起動 | 読み込み | サイクル | ほか | 全体 |
|---|---|---:|---:|---:|---:|---:|
| 2243923 | takanawa | 0.42 | 0.07 | 0.05 | 0.08 | 0.62 |
| | SHELXL | 0.16 | 0.02 | 0.01 | 0.03 | 0.22 |
| 2244034 | takanawa | 0.28 | 0.08 | 0.31 | 0.48 | 1.15 |
| | SHELXL | 0.11 | 0.02 | 0.23 | 0.06 | 0.42 |
| 2023249 | takanawa | 0.27 | 0.18 | 0.58 | 0.81 | 1.84 |
| | SHELXL | 0.16 | 0.05 | 0.55 | 0.09 | 0.85 |
| 2333601 | takanawa | 0.30 | 0.96 | 3.25 | 3.46 | 7.97 |
| | SHELXL | 0.06 | 0.23 | 13.33 | 0.44 | 14.06 |
| 2506278 | takanawa | 0.31 | 1.19 | 15.04 | 9.71 | 26.25 |
| | SHELXL | 0.11 | 0.32 | 101.93 | 1.06 | 103.42 |

- サイクルは、小さい構造では同じくらい、大きい構造では takanawa が 4〜7 倍速い。**「ほか」は、どの大きさでも takanawa が 3〜9 倍遅い**（いちばん大きい差は 2506278 の 9.7 秒と 1.1 秒）。読み込みも 4 倍くらい遅い。
- 「ほか」のうち、takanawa の Time profile に載っているのは `Fourier summations` だけ（2506278 で 1.57 秒、2333601 で 0.76 秒）。残りの 8.1 秒と 2.7 秒の中身は、まだ測っていない。
- 小さい入力では `-t6` より `-t1` が速い（2243923 で takanawa 0.46 秒、SHELXL 0.04 秒）。どちらもスレッドの立ち上げの時間がある。

## CPU だけの正規行列の積はどこまで速くできるか（issue #10、2026-12-27）

main c212a87 を、linux-server（Ryzen 5 3500、6 コア、AVX2/FMA、OpenBLAS 0.3.34 の Zen の核）で、`--gpu` なしの単精度の run について調べた。入力の反射とパラメータは、2506278 が 89240 と 2442、2530724（CCDC）が約 117000 と 6611。

### 要約

- **積（OpenBLAS の `ssyrk`/`sgemm`）は、ほぼ限界に近い。** 6 コアの FMA の最高（実測 707 GFLOPS）に対して、通しの run の中の積は 574〜590 GFLOPS（81〜83 %）。同じ大きさの `ssyrk` を各スレッドがくり返すだけでも 582 GFLOPS（82 %）なので、通しの run の中で失っている分はない。自前の AVX2/FMA の核（6 x 16、パネル詰め）は OpenBLAS より遅く、捨てた。行の 0 は 2.5 %（2506278）と 3.4 %（2333601）だけで、0 の列はない。疎として省ける量はない。
- 余地は積の外にあった。(1) **行の生成**のうち、Jacobian を掛ける繰り返し（行の 54 %）と、GCC がベクトル化できていなかった微分の繰り返し。**出る値は 1 ビットも変わらない。** (2) **ブロックの数**がスレッドの数で割れず、最後に待つ分（2506278 で積と和の時間の 7.6 %）。こちらは積の丸めが変わる（出力は印字の最後の桁だけ）。

### 1 サイクルの内訳（直す前。6 スレッドの秒は、スレッドの合計を 6 で割った値）

| 構造 | スレッド | サイクル全体 | 積と和の全体 | 行の生成と重み | 積 | 足し込み | 待ち | 倍精度の確かめ | 分解と逆行列 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2506278 | 6 | 1.52 | 1.27 | 0.24 | 0.90 | 0.03 | 0.10 | 0.003 | 0.10 |
| 2506278 | 1 | 6.5 | 6.27 | 1.29 | 4.87 | 0.11 | 0 | 0.005 | 0.10 |
| 2530724 | 6 | 12.6 | 10.45 | 1.16 | 8.92 | 0.33 | 0.03 | 0.007 | 1.2 |
| 2530724 | 1 | 56.4 | 54.1 | 5.9 | 47.1 | 0.97 | 0 | 0.021 | 1.2 |

ほかに、最後の su の倍精度の行列が 1 回（`-t6` で 2506278 が 2.5 秒、2530724 が 21.8 秒。倍精度の積は 2530724 で 1 コア 48 GFLOPS、最高の約 76 %）。

### 限界との比べ（単精度、GFLOPS。積の flop は n p (p+1)）

| | 1 コア | 6 コア |
|---|---:|---:|
| FMA だけを回す（この機械の最高） | 124.8 | 707 |
| `ssyrk`（n = 2048、p = 515） | 95.2（76 %） | 513（72 %） |
| `ssyrk`（p = 1529） | 106.9（86 %） | 530（75 %） |
| `ssyrk`（p = 2442） | 110.1（88 %） | 582（82 %） |
| 通しの run の中の積（p = 2442） | 109（87 %） | 590（83 %） |
| 通しの run の中の積（p = 6611、960 のタイル） | 108（87 %） | 574（81 %） |

「本当に要る」積和は上三角の n p (p+1) / 2 個で、`ssyrk` はそれだけを計算する。行の 0 は上のとおりわずか（原子の riding の H の分は、Jacobian で親の列に畳まれているので行に残らない）。

### 試したもの

| 試し | 結果 |
|---|---|
| 自前の AVX2/FMA の核（6 x 16、パネル詰め、上三角だけ） | 1 コアで p = 2442 が 87 GFLOPS、6611（960 のタイル）が 94。OpenBLAS は同じ時に 100 と 95。L1 に乗る大きさの核は最高の 100 % 出るが、行の詰め替えと出力の足し込みで落ちる。行を行の順に読む詰め方は変わらず、出力の行の先読みで 77 → 87。**入れない** |
| 行を転置せずに詰める形、行の生成と積を同じキャッシュで続ける形 | 詰め替えは核の時間の 15 % ほどで、積は行の量 n p に対して n p^2 の計算なので、キャッシュの局所性で得られる分はない。OpenBLAS の中の詰め替えに手は出せない。**作らない** |
| 三角の分け方 | p ≤ 3072 はブロック全体の `ssyrk`（三角だけ）、大きい p はタイルで、対角だけ `ssyrk`。それ以上の余地はない |
| 微分の繰り返しのベクトル化（`#pragma GCC ivdep`） | 行が float で 14.9 → 12.8 us/反射。同じビット。**入れた** |
| Jacobian を掛ける繰り返しを、値 1 の連続する列と行の塊に | 行が float で 12.8 → 9.3 us/反射（倍精度は 22.5 → 17 us、AVX2 の無い x86 は 18.1 → 13 us、M1 は 9.3 → 7.1 us）。同じビット（float と倍精度、AVX2 と無し、2506278 の 2048 反射）。**入れた** |
| ブロックの数を 24 の倍数に（1000 ≤ p ≤ 3072） | 2506278 で 44 → 48（ブロックは 2048 → 1860 反射）、2333601 で 16 → 24。待ちが消える。**入れた**（下の違いが出る） |
| AVX-512 | この機械では動かない。AVX-512 のある機械では OpenBLAS が自分で 16 要素の核を使う（`DYNAMIC_ARCH`）ので、行の生成（`rows.cpp`）の AVX-512 版が残る。`_rows_avx2` と同じ形で、`-mavx512f` の版を `native_rows._load` に足すだけ。試していない |

### 前後（`-t6`、GPU なし、秒。`flock -x`、前後を交互に、中央値。前は main c212a87）

| パラメータ | 構造 | L.S. | 回数 | 前 | 後 | 差 | 主メモリの最大（MiB、前 → 後） |
|---:|---|---:|---:|---:|---:|---:|---|
| 344 | 2244034 | 10 | 5 | 0.76 | 0.76 | 0 % | 135 → 134 |
| 515 | 2023249 | 10 | 5 | 1.03 | 1.02 | -1 % | 163 → 160 |
| 1529 | 2333601 | 10 | 3 | 5.58 | 5.33 | -4.5 % | 492 → 443 |
| 2442 | 2506278 | 10 | 3 | 20.73 | 18.99 | -8.4 % | 915 → 846 |
| 6611 | 2530724 | 4 | 2 | 83.7 | 81.5 | -2.6 % | 1445 → 1451 |

1 サイクル（直した後。上の内訳と同じ測り方、`-t6`）は、2506278 が 1.52 → 1.37 秒（-10 %。行の生成と重み 0.24 → 0.18、待ち 0.10 → 0.01）、2530724 が 12.6 → 12.3 秒（-2 %。行の生成と重み 1.16 → 0.83。積は変わらない）。6611 では積が 7 割を超えるので、行を速くした分はサイクルの 2 % にしかならない。新しい版の出力は `-t1`、`-t2`、`-t6` で同じ（2333601、2506278）。

### 出力の違い

- 行の生成の直し（微分と Jacobian）だけなら、行は 1 ビットも変わらない。
- ブロックの数を変えると float の積の丸めが変わる（p が 1000 以上 3072 以下の構造だけ）。COD の対応する 86 入力は、79 が `.res`、`.lst`、`.fcf`、画面とも同じで、残り 7 は前後とも同じ所で止まる（p はどれも 1000 より小さい）。2333601 は `.res` 9 行、`.lst` 29 行、`.fcf` 1994 行、画面 3 行が、2506278 は `.fcf` 64 行と `.lst` 1 行が違い、どの数も印字の最後の桁の 1〜5（`restraint table ... uncertainty` の警告の行の、値を 8 桁で書く所は除く）。
- 倍精度の run との差（`compare_single.py`、L.S. 1 と 10）は、値で 1.3e-5 su 以下、su の相対差で 2.4e-6 以下、R1、wR2、GooF で 1e-8 以下。直す前（値 1.5e-5 su 以下）と同じ程度。

### 残る余地

- **積そのもの**: 6 コアで最高の 83 %。残りの 17 % は、自前の核で取れる見込みがない（試作は負けた）。
- **最後の su の行列**（倍精度、run に 1 回。2530724 の 10 サイクルの run の約 13 %）: サイクルと同じ float の積と安全策で作れば半分になる見当だが、su の精度の決まりを変えるので、持ち主の判断。カードの道（D-158）と同じ考え方。
- **行の生成の残り**（直した後、float で 9.3 us/反射）: 波（sin、cos、exp）が約 4 割、Jacobian が約 2 割、微分と集めが約 4 割。小さい構造では行が主な時間だが、その構造の run は固定の時間（起動、読み込み、表）が多く、行を速くしても効かない。
- **分解と逆行列**（2530724 で 1 サイクル 1.2 秒、約 1 割）は LAPACK で、ここは調べていない。

### 入れるときに気をつける所

- `rows.cpp` は Windows（MinGW の GCC）にもそのまま効くはずだが、この作業では Windows でビルドしていない（push していないので CI も回っていない）。MSVC なら `TK_NO_ALIAS` は空。macOS の clang は微分の繰り返しをもともとベクトル化していて、Jacobian の塊の分だけ効く。
- ブロックの数の直しは、MKL（Windows）でも float の積の丸めが変わる。MKL の出力は確かめていない。
- AVX2 の無い機械のための `_rows` も同じ源で作り直す。

## 起動と小さい構造（0.5.0、issue #10、2026-12-25〜26）

### 要約

500 パラメータ以下の構造では、1 サイクルの時間は SHELXL と同じくらいで、負けていたのは起動と、サイクルの前後の決まった時間だった（L.S. 10 で、344 パラメータの COD 2244034 が takanawa 0.76 秒・SHELXL 0.23 秒、515 パラメータの COD 2023249 が 1.05 秒・0.46 秒）。ここでは起動（import、1 個のファイルの起動、プロセスの終わり）と、前後の決まった時間のうち 4 つを縮めた。出力（.res、.lst、.fcf、画面）は変わらない。

- **使う時だけ読み込む**（約 10 ms）: libtbx の `load_env` が、環境変数 `LIBTBX_DISPATCHER_NAME` が無いと、スタックを全部たどって（`inspect.stack()`、各フレームのソースを読む）自分のコマンド名を調べる。7 ms。コマンドラインが cctbx を読む前に名前を入れる。HKLF 5 の `hklf5`、ABIN の `abin`、HFIX 137/147 の `torsion` は、ふつうの run では使わないので、読む所での import にした（3 ms）。
- **プロセスの終わり**（44 ms）: `run` が返ってから、Python がモジュールを片付けて（最後のごみ集め、cctbx の型の破棄）プロセスが消えるまでが 52〜56 ms かかった。出力を flush し、`atexit` の関数を呼んだあと、`os._exit` で終わる（`cli.leave`）。
- **ごみ集め**（約 20 ms）: import で 46000 個の物ができ、9 ms の集めと、run の中の 11 ms の世代 2 の集めが、何も見つけない。import の間は止め、終わったら `gc.freeze()` する。
- **1 個のファイルの起動**（名前なし 0.134 → 0.048 秒、Linux、Python 3.12 でのビルド。macOS は 0.137 → 0.056 秒）: PyInstaller の runtime hook が、setuptools が入っていると、起動のたびに `import setuptools`（76 ms）をする。setuptools は cctbx の build の道具が使うだけなので、spec で除く。archive の中のモジュールは圧縮せずに入れる（run が読む 366 個の展開が 33 ms だった）。1 個のファイルは小さくなる（Linux 99.0 → 98.3 MB、macOS 59.1 → 57.1 MB。配るファイルは自分で deflate するので）。
- **cctbx の拡張モジュールを別のスレッドで開く**（Mac で 110 ms、Linux では縮まなかったので Linux ではしない）: import のうち、拡張モジュールの dlopen（読み込み、再配置）を、Python のモジュールを読む main スレッドと重ねる。
- **前後の決まった時間**（15 + 9 ms、515 パラメータ）: WGHT の提案の格子（81 組）を、1200 反射以上では 1 組ずつ評価する（同じ値、2.4 倍速い）。差フーリエの極大 1300 個の洗練を、配列で一度に。
- **U の下限の確かめ**（515 パラメータで 8 ms、344 で 5 ms）: サイクルごとに全部の原子の U の固有値を取っていた。U − (下限 + 1e-6) I の首座小行列式が 3 つとも正なら固有値は要らないので、下限の近くか下の原子だけで固有値を取る。
- **差フーリエの格子の点**（macOS で 19 ms、Linux で 2 ms）: 格子の箱を確かめる固定の 1500 点を numpy.random で作っていて、その import が macOS で 20 ms（Linux 4 ms）だった。同じ PCG64 の列を grids.py で作る（bit まで同じ）。
- 小さい行列でのスレッド: 344 と 515 では `-t6` がどの `-t` よりも速い。変えなかった。
- 大きいページ（`GLIBC_TUNABLES=glibc.malloc.hugetlb=1`）: 大きい構造の `--gpu` は 4〜8 % 速くなるが、2333601 の `--gpu` で主メモリが 5 % を超えて増えるので、**入れなかった**。

### 測った条件

Linux: Ryzen 5 3500（6 コア）、Ubuntu 26.04、Python 3.12 の env 版（`PYTHONPATH=src`）、`-t6`。同じ錠（`~/tmp/tk/machine.lock`）の下で、ほかの処理が無いときに、交互に回した中央値。入力は COD 2244034（344 パラメータ、4420 反射）と 2023249（515 パラメータ、7726 反射）の `.ins` と `.hkl`（L.S. の数だけ書き換えた）。main は 54defdf。macOS: M 系の Mac、Python 3.14。

### import に掛かる時間

`python -c "import takanawa.job"` は 0.257〜0.261 秒（`python -c pass` が 0.009 秒、`import takanawa.cli` が 0.015 秒）。1 つずつ別に測った、段ごとの時間（ms）:

| 段 | 時間 |
|---|---:|
| numpy | 49 |
| `libtbx.load_env`（`import cctbx` が引く）| 25（環境変数を入れると 18）|
| `cctbx.miller`（sgtbx、maptbx、crystal ほかを引く）| 50 |
| `cctbx.xray` | 10 |
| `smtbx.refinement.least_squares`（restraints、geometry_restraints、constraints を引く）| 27 |
| `iotbx.shelx.hklf` | 3.6 |
| takanawa のモジュール全部（上の物を読み込んだあと）| 54 |

takanawa の 54 ms のうち 27 ms は `@dataclass` 59 個（`dataclasses.dataclass` を何もしない物に替えると 201.6 → 174.8 ms）。1 個 0.28 ms（4 つの欄）〜0.5 ms で、docstring があると 0.06 ms 安い。生成する関数は 1 個 0.07 ms。`eq=False`・`repr=False` にすれば半分になるが、`==` が欄ごとから id に変わるので、使い方を 59 個全部調べないと替えられない。**替えていない**。残りの 24 ms は、pyc の読み込み（約 7 ms）、標準ライブラリ（`logging`、`pathlib`、`fractions` と `decimal` など約 8 ms）、クラスの定義。

使わない takanawa のモジュール（ふつうの run が関数を 1 度も呼ばない）は 12 個: `abin`、`hklf5`、`torsion`、`twin`、`swat`、`gpu_rows`、`gpu_solve`、`linear_constraints`、`peaks_listing`、`restraint_summary` ほか。10 個を「読み込まれない」物に替える試し（`sys.modules` に代わりを入れて測った）は、5.0 ms。1 個ずつは 0〜3 ms。このうち `abin`、`hklf5`、`torsion` を、読む所での import にした（`gpu_rows`、`gpu_solve` は `--gpu` の道、`twin` と `swat` は `native_rows` と `refine` の中で使われ、`refine.py` と `native_rows.py` は並んだ作業者の手元で変わっているので、触っていない。`peaks_listing` と `restraint_summary` は PLAN と MORE 2 のある入力で使われ、小さい）。`tests/unit/test_import_light.py` が、`import takanawa.job` と、ふつうの 1 回の run の後で、この 3 つが `sys.modules` に無いことを見る。

**もう一度の調べ（2026-12-26、入れた物は無い）**。`-X importtime`（gc を止め、`LIBTBX_DISPATCHER_NAME` を入れて。self の時間、ms。importtime の分だけ大きめ）の、全体 204 ms の内訳:

| 物 | ms |
|---|---:|
| takanawa のモジュール（`@dataclass` を含む）| 39 |
| numpy | 30 |
| cctbx、scitbx、libtbx、smtbx の Python | 31 |
| 拡張モジュール: `scitbx_array_family_flex` 8.7、`cctbx_geometry_restraints` 8.1、`smtbx_refinement_constraints` 4.1、`cctbx_xray` 3.9、`scitbx_math` 3.4、`cctbx_sgtbx` 3.4、`cctbx_crystal` 3.0、`cctbx_miller` 2.6 ほか | 約 55 |
| 標準ライブラリ（`dataclasses` と `inspect` 7、`pathlib` 3 ほか）と初め | 残り |

ふつうの run が使わないのに読み込む物:

| 物 | ms | どうしたか |
|---|---:|---|
| takanawa の 7 モジュール（`gpu_rows`、`gpu_solve`、`linear_constraints`、`peaks_listing`、`restraint_summary`、`swat`、`twin`）| 全部を代わりの物にして 1.9 | 5 ms 未満。そのまま |
| `logging`（`gpu*.py` だけが使う）| 1.3 | そのまま |
| `fractions`、`decimal`（`fcf.py`）| 1.6 | そのまま |
| `libtbx.test_utils`、`optparse`、`difflib`（`cctbx.maptbx` が引く）| 2.9 | cctbx の中 |

全部を合わせても 5 ms ほどで、**残りは使う物ばかり**なので、目標の 0.16 秒には届かない（`import takanawa.job` はいま 0.251 秒、gc を止めて環境変数を入れると 0.227 秒）。

cctbx の読み込みの順を替えた物は無い（`import takanawa.job` が読み込む cctbx の拡張モジュールの順は、`prefetch.py` の一覧と同じで、`tests/unit/test_prefetch.py` が照らす）。

### ごみ集めと終わり方

`gc.callbacks` で数えた（2023249）: import に世代 0 が 89 回で 4.4 ms、世代 1 が 8 回で 4.3 ms、世代 2 は 0 回。run に世代 0 が 72 回で 3.3 ms、世代 1 が 7 回で 3.1 ms、世代 2 が 1 回で 10.5 ms（import の 46000 個を数える）。import の間は `gc.disable()`、終わったら `gc.freeze()` して `gc.enable()` すると、run の集めは 6.1 ms（世代 2 は 0 回）になる。しきい値は替えない（世代 0 と 1 の 6 ms は、しきい値を上げても数える物の数は同じ）。大きい構造のメモリは増えない（`freeze` は import の物を集めの外に出すだけ）。

プロセスの終わりは、`run` が返ってから 52〜56 ms（344 と 515 パラメータ）。`os._exit` にすると 8〜9 ms。`cli.leave(code)` は、`atexit` の関数（`--gpu` のカードを閉じる `gpu.py` のもの、`logging.shutdown`）を呼び、`sys.stdout` と `sys.stderr` を flush し、C のライブラリの buffer も flush（`fflush(NULL)`、Windows は `_flushall`）してから終わる。数でない終了値（`sys.exit("message")`）、daemon でないスレッドがまだ動いている時、flush が失敗した時（管が閉じている）は、`sys.exit` に任せる（Python の言い方のまま）。確かめた物: 終了コード（使い方 0、悪い行 1、`.ins` が無い 0）、管につながった出力、`atexit`、Ctrl-C（`KeyboardInterrupt` は `leave` の前に出るので、これまでと同じ 130 で、作業者のプロセスも残らない）、`--gpu`（`TAKANAWA_GPU=always` で 344 パラメータを GTX 1080 Ti で。終了コード 0、`nvidia-smi` にプロセスが残らない）。`main()` 自身は変えていない（試験が呼んで先へ進む）。始めの入口が `cli.entry` になった（`packaging/entry.py`、`python -m takanawa`、`pyproject.toml` の `takanawa`）。

### 1 個のファイルの起動

名前なしの起動（使い方を出すだけ）を、0.4.0 の CI のビルド（Python 3.14）で 0.146〜0.157 秒、ここで作った main の 3.12 のビルドで 0.134 秒（ONEFILE）／0.126 秒（folder の `takanawa`、起動の道具なし）とした。**起動の道具（`launcher.c`）の分は 1 ms 未満**（ファイルの確かめは 480 個の `open` と `lseek`）。残りは PyInstaller の bootloader（2 回の `exec`、約 3 ms）と、frozen の Python の初め。

| 物 | 時間 | 直し |
|---|---:|---|
| runtime hook `pyi_rth_setuptools`（`import setuptools`）| 76 ms | spec の `excludes` に `setuptools`、`pkg_resources`、`_distutils_hack`、`wheel` |
| archive の展開（run が読む 366 個、9.1 MB を inflate）| 33 ms | `ZlibArchiveWriter._COMPRESSION_LEVEL = 0`（PyInstaller 6.22 の `PYINSTALLER_ZLIB_COMPRESSION_LEVEL` の物。無ければビルドが止まる）|
| runtime hook `pyi_rth_inspect`、`pyi_rth_pkgutil`、`pyi_rth_multiprocessing`（`inspect`、`zipfile`、`pkgutil`、`multiprocessing`）| 名前なしで 24 ms、run で 4〜7 ms | **そのまま**（run では 5 ms 未満で、`inspect.getsourcefile` と multiprocessing の動きを変える）|

1 個のファイル（Linux）: 名前なしの起動 0.134 → 0.048 秒。run（`-t6`、L.S. 10）: 344 パラメータ 0.881 → 0.729 秒、515 パラメータ 1.195 → 1.025 秒（同じコミットの Python からは 0.686 と 0.967 秒）。まだ Python より 50〜60 ms 遅いのは、PyInstaller の importer（モジュール 366 個ぶんの Python のコード）と、frozen の初め。archive が圧縮されない分、展開した folder は 19 MB 大きい（288 → 307 MB）。macOS: 名前なし 0.137 → 0.056 秒、1 個のファイル 59.1 → 57.1 MB。

**Windows と macOS で同じ形に直せるか**（コードを読んだ）: spec（`excludes`、`ZlibArchiveWriter`）は 4 つの OS で同じ物が動く（Windows の conda の環境にも setuptools があり、`pyi_rth_setuptools` も同じ）。macOS では作って動かした（上）。`launcher.c` の Windows の `is_there` は `GetFileAttributesExW`（ファイルを開かない）で、確かめは軽い。子のプロセスは `CreateProcessW` と `WaitForSingleObject` で、終了コードを渡す（`os._exit` の値がそのまま通る）。`cli.leave` の C の flush は Windows で `ucrtbase` の `_flushall`（`ctypes.CDLL("ucrtbase")`、無ければ飛ばす）。Windows では動かせていない。

### cctbx の拡張モジュールを別のスレッドで開く

import のうち、cctbx・scitbx・smtbx・iotbx の拡張モジュール 42 個（`prefetch.MODULES`）の dlopen（ファイルの mmap、再配置、依存する共有ライブラリ）は、Python のモジュールの読み込みと交互に main スレッドがやっていた。`ctypes.CDLL` は dlopen の間インタプリタの錠を放すので、`cli.entry` から始まった run は、main スレッドが numpy を読み込んでいる間に、スレッドが 42 個を同じ順に開く。あとで main が `import` すると、もう読み込まれていて、初めの関数（`PyInit_...`）だけが走る（型の登録の順は変わらない）。開く時の flag は ctypes の既定（macOS）。スレッドは cctbx の import の前に join する（下。`-t` の worker を fork する時に、ローダの錠を持ったスレッドがいないように）。**Windows ではしない**（DLL の探す場所を import が足すので、試せない）。macOS（Python 3.14）で `takanawa nothing`（import と最小の run）が 0.357 → 0.246 秒、1 個のファイルの run（344 と 515 パラメータ、deposit の L.S.、`-t6`）が 0.914 → 0.802 秒と 1.346 → 1.229 秒。Linux は縮まなかった（スレッドを開く版と開かない版の `python -m takanawa.cli 344 -t6` L.S. 10 が 0.695 秒と 0.678 秒、ほかの処理が混じった測りで、差は誤差の中）ので、macOS だけにした。`tests/unit/test_prefetch.py` が、一覧が `import takanawa.job` の読み込む `_ext` と同じで、環境にあって、run の前にスレッドが無いことを見る。

競合を避ける順（2026-12-27、レビューの指摘）: 拡張モジュールの static な初期化子は、開いた時に Boost.Python の型の表（`converter::registry`）に書く。モジュールの初めの関数（`PyInit_...`）も同じ表に書き、この表に錠は無い。前の版は、スレッドを run の前に join するだけだったので、dlopen が遅い時（再起動の直後など）に 2 つが重なりえた（温まったディスクでは、スレッドは最初の `PyInit` の約 80 ms 前に終わっていて、重なりは見ていない）。いまは、main は numpy だけをスレッドと並べて読み込み、join してから `takanawa.job`（cctbx）を読み込む。`test_prefetch.py` が、スレッドを 1 秒遅らせて、この順を見る。COD 88 件を `-t1` と `-t6` で main と比べ（Linux と Mac、下）、単体試験を既定と slow で回した。

### スレッド（`-t`）

344 と 515 パラメータの `-t1`、`-t2`、`-t3`、`-t6` の、L.S. 4 と 10 の全体の時間（秒、7 回の中央値）。1 サイクル = (L.S. 10 − L.S. 4) / 6。

| | L.S. 4 | L.S. 10 | 1 サイクル (ms) |
|---|---:|---:|---:|
| 2244034 `-t1` | 0.610 | 0.746 | 22.7 |
| `-t2` | 0.578 | 0.720 | 23.7 |
| `-t3` | 0.568 | 0.700 | 22.0 |
| `-t6` | 0.552 | 0.667 | 19.2 |
| 2023249 `-t1` | 0.950 | 1.356 | 67.7 |
| `-t2` | 0.824 | 1.107 | 47.2 |
| `-t3` | 0.778 | 1.043 | 44.2 |
| `-t6` | 0.751 | 0.970 | 36.5 |

どちらの大きさも、`-t6` が最も速い。分けるほうが遅い計算は無かった。結果は D-154 の決まりのとおり、どの `-t` でも同じ。スレッドの立ち上げは 1 回の run に約 150 回（`native_rows.run_blocks` が 17 回に 90 本、`product_tiles.run` が 11 回に 66 本）。立ち上げ 1 本が約 0.1 ms として約 15 ms だが、`run_blocks` と `product_tiles` は並んだ作業者（`feat/use-cores`）が変えている所なので、**触っていない**。

### 前後の決まった時間

515 パラメータ（2023249）の `main()` 0.75 秒の内訳（関数を包んで測った wall、ms）: サイクル 10 回 368（並んだ作業者の物）、`_final` 119（`_geometry_tables` 59 は並んだ作業者の物、`_print_atoms` 34）、`_difference_map` 53、`evaluate` 33（2 回）、`shelx.build.build` 36、`Refinement._setup` 65（13 回）、`_fcf_document` 40、`weighting` 24、`reflections.prepare` 15、`insfile.read` 15（3 回）、`_limit_adps` 14（10 回）、`_input_listing` 8。

| 直した物 | 前 | 後 | どう |
|---|---:|---:|---|
| WGHT の提案（`weighting.suggest_for_with_limit`）| 24 | 9 ms | 81 組の格子を、1200 反射以上では 1 組ずつ（`WHOLE_ARRAY_LIMIT` 1000000 → 100000）。同じ算術で、`test_wght.py` が bit で比べる |
| 差フーリエの `extrema` と `peak_list` | 17.6 | 8.8 ms（`difference_map` 53 → 44 ms）| 極大 1300 個の放物線の頂点を配列で一度に（`_refine_nodes`）。同じ演算を 1 つずつ配列で行うので bit が同じ（`test_fourier_refine_nodes.py`）|

2026-12-26 に足した 2 つ（515 / 344 パラメータ）:

| 直した物 | 前 | 後 | どう |
|---|---:|---:|---|
| サイクルごとの U の下限（`_limit_adps`、10 回の和）| 15.4 / 10.2 ms | 7.3 / 4.9 ms | `adp.raised` は、U − (下限 + 1e-6) I の首座小行列式が 3 つとも 1e-12 より大きければ、固有値を取らずに「上げる物は無い」と答える。丸めで誤って「無い」と言わないことは `test_adp_floor.py` が下限の 1e-13 まで寄せた U で確かめる。固有値を取る道の計算は変えていないので、結果は同じ |
| 格子の試しの点（`grids._test_points`）| macOS 20.6 ms、Linux 4.1 ms | 1.7 ms、2.2 ms | `np.random.default_rng(20261012).random((1500, 3))` の列を、状態と乗数を書き込んだ Python の 4500 回の掛け算で作る。`test_grids.py` が numpy の列と bit で比べる。ふつうの run は numpy.random を読み込まない（`test_import_light.py`）|

調べて**入れなかった**物:
- `.ins` を 1 回の run で 3 回読む（`_input_listing`、`refine_files`、`build`。1 回 5 ms / 3 ms）: はじめの 2 回を 1 回にする分は 515 で 5 ms、344 で 3 ms で、境目なので入れなかった。`build` は読んだ物を書き換えるので、3 回目は使い回せない。
- `reflections.prepare`（15 ms）: まとめ（`shelx_merge`）7 ms、ほかは 1 ms ずつで、大きい所が無い。`r1_after_friedel_merging`（7 ms）は別の scale の Fourier の値をもう一度作る。`extrema`（9 ms）は配列にした後の分。
- 格子の箱の確かめは、対称操作の多い空間群では重い（F d -3 m で 52 ms、P 2(1)/c で 2.5 ms）。はじめの数十点で外れる箱を捨てれば縮むが、344 と 515 には効かない。
- `insfile.Coded.m`・`.p`・`.kind` の cache と `lexer.split_words` の括弧が無い行の近道（25000 回の呼び出し）: `insfile.read` 4.8 → 4.4 ms、`build.build` 32.4 → 31.0 ms。5 ms 未満なので入れなかった。
- `Refinement._setup`（5 ms × 13 回）: smtbx の `reparametrisation` を作り直す所（`add_new_*_parameter` が原子ごとに Python で走る）で、cctbx の中。作り直さずに使い回すのは、サイクルの組み立て（並んだ作業者の所）に関わる。
- `evaluate` の `_scale_fixed_point`（smtbx の `build_up(objective_only=True)` を 2〜3 回）と、`_print_atoms` の `full_covariance`（倍精度の正規行列 25 ms）: 値の決まり（基準）に関わる物で、短くする所が無い。
- `_limit_adps`（原子ごとの Python、1.4 ms × 10）、`shelx.build.build` の `reparametrisation` の 3 回の作成（結合の表が違う）。
- `insfile.read` を 3 回（`_input_listing`、`refine_files`、`build`）読んでいるのを 1 回に: `build` が読んだ物を作り替えるので、使い回せない。

### 大きいページ（Linux、入れなかった）

`GLIBC_TUNABLES=glibc.malloc.hugetlb=1` を付けると、glibc の malloc が大きい塊に透過的な大きいページ（THP）を頼む（この機械の THP は `madvise`）。変数はプロセスの始まりにしか効かないので、入れるなら 1 個のファイルの launcher（`packaging/onefile/launcher.c` の `run`、Linux だけ、`setenv(…, 0)` で使う人の値は変えない）が子に付ける。いまの木の Python から、付けない・付けるを交互に測った（`-t6`、3 回、小さい 3 つは 7 回。秒と、最大の常駐メモリの中央値）:

| 入力 | 時間 | 主メモリ (MB) |
|---|---|---|
| 2244034 | 0.65 → 0.64 | 139 → 142 (+2 %) |
| 2023249 | 0.91 → 0.90 | 162 → 163 |
| 2023249 `--gpu` | 0.93 → 0.92 | 165 → 165 |
| 2333601 | 5.45 → 5.45 | 535 → 539 (+1 %) |
| 2333601 `--gpu`（7 回）| 2.89 → 2.82 | 373 → 393 (**+5.4 %**) |
| 2506278 | 20.50 → 20.30 | 1046 → 1046 |
| 2506278 `--gpu` | 5.84 → 5.62 | 511 → 529 (+3.5 %) |
| 2530724 `--gpu`（2 回）| 32.23 → 29.64 (−8 %) | 1536 → 1602 (+4.3 %) |

出力（.res、.fcf）は同じ。**2333601 の `--gpu` で主メモリが 5 % を超える**（決めた条件の外）ので入れなかった。ほかに、THP の `defrag` が `madvise`（この機械の既定）だと、頼んだ領域のページは確保の時に詰め直しを待つことがあり（測ったのは再起動の直後で、断片化した機械では確かめていない）、THP が `always` の機械では何も変わらない。

### 前後の表（Linux、`-t6`、秒）

2026-12-26、最後の木。Python から、7 回の中央値、同じ錠の下で交互に。main = 54defdf、「前」= a73b4db（12-25 まで。U の下限と格子の点の前）、「今」。SHELXL も同じ時に `-t6`。

| 入力 | L.S. | main | 前 | 今 | SHELXL |
|---|---:|---:|---:|---:|---:|
| 2244034（344）| 4 | 0.637 | 0.551 | 0.551 | 0.223 |
| | 10 | 0.763 | 0.665 | 0.664 | 0.223 |
| | 20 | 0.959 | 0.872 | 0.851 | 0.423 |
| 2023249（515）| 4 | 0.826 | 0.734 | 0.723 | 0.253 |
| | 10 | 1.044 | 0.948 | 0.934 | 0.454 |
| | 20 | 1.392 | 1.293 | 1.277 | 0.854 |

`import takanawa.job` 0.258 → 0.253 秒（`cli.entry` のやり方で 0.233 → 0.230）。大きい構造は遅くならない（L.S. 10、main → 今）: 2333601 は 5.64 → 5.49、`--gpu` 3.11 → 2.96。2506278 は 21.74 → 20.81、`--gpu` 6.15 → 5.92。

1 個のファイル（Linux、Python 3.12 のビルド、L.S. 10）: 344 パラメータ 0.910 → 0.714 秒、515 パラメータ 1.211 → 0.993 秒（Python から 0.664 と 0.933）。名前なしの起動は 0.134 → 0.048 秒（12-25）。大きさは 98.3 MB（macOS 57.1 MB）で、12-25 の版と同じ。

**目標には届いていない**（515 の Python が 0.93 秒で目標 0.80、344 が 0.66 秒で目標 0.50、`import takanawa.job` は 0.25 秒で目標 0.16）。1 個のファイルの名前なし（目標 0.10）は届いた。

### 出力と試験

**出力**: main（54defdf）と、`.res`、`.lst`、`.fcf`、画面（時刻、経過時間、時間の表、メモリを除く）を `scripts/dev/compare_binary.py` で比べた。入力は COD 86 件と CCDC の 2 件（2333601、2506278）。同じでない 7 件は、どちらも同じ理由で止まる入力（takanawa が対応していない入力で、main も同じ文言で止まる）。

| 比べた物（2026-12-26、最後の木）| 場所 | `-t` | 結果 |
|---|---|---|---|
| Python から | Linux | 6 と 1 | 81 件が同じ、7 件は同じ止まり方 |
| 1 個のファイル | Linux | 6 | 同じ（はじめの 1 件に展開の知らせが出るので、その 1 件は回し直して同じ）|
| Python から | Mac | 1 | 81 件が同じ、7 件は同じ止まり方 |
| 1 個のファイル | Mac | 6 | 同じ（同上）|

1 個のファイルの最初の起動（展開）と 2 度目の起動は、2023249 の `.res`、`.fcf`、`.lst` が Python からと同じ（時刻とメモリを除く。Linux 6.6 と 2.1 秒（ほかの試験が動いている時）、Mac 6.0 と 0.9 秒）。`--setup-olex2` と `--remove-olex2`（作り物の Olex2 と HOME で）の画面、書いた `customScripts.py` と `takanawa_olex2.py` は、main の 1 個のファイルと同じ（Linux と Mac）。

**試験**: Mac の `tests/unit` 6069 件（43 skip）。Linux の既定 8776 件（44 skip、2 xfail）、失敗 0。`TAKANAWA_GPU=always` の既定は 8774 件が通り、2 件が失敗した。1 件は新しい試験の書き方（always では始めのカードの試しが numpy.random を読み込む。試験の子に `TAKANAWA_GPU=""` を渡して直した）。もう 1 件 `test_gpu_run.py::test_without_gpu_nothing_of_it_is_...` は、同じ pytest のプロセスで先に走った試験がカードを開くスレッドを残すと失敗する物で、main（54defdf）でも `test_job.py` のあとに回すと同じに失敗する（分け方しだいで出る。直していない）。`-m slow` は 1971 件が通り（19 skip、17 xfail）、失敗 0。

新しい試験: `test_import_light.py`（ふつうの run が `hklf5`、`abin`、`torsion`、numpy.random を読み込まない。`LIBTBX_DISPATCHER_NAME`）、`test_cli_leave.py`、`test_prefetch.py`、`test_fourier_refine_nodes.py`、`test_adp_floor.py`、`test_grids.py` の試しの点、`test_left_out.py` の `entry` の試験の直し。

（12-25 の測りの時の 2 つの事故: Linux の `-t1` の比べで 1 回 SIGSEGV が出たのは、使っている `_rows.so` を別の写しで上書きしていたため。`/tmp`（`usrquota` 付きの tmpfs）を使い切って試験が落ちたので、`--basetemp` と `TMPDIR` は `~/tmp` の下にする。）

### 残りの時間が何か

515 パラメータ（2023249、L.S. 10、`-t6`、Python）の内訳（秒）: Python の起動と import が約 0.23（numpy 0.05、cctbx と smtbx の import 0.11、takanawa 0.05）、`main()` が約 0.70（サイクル 10 回 0.36、`_final` 0.12 のうち幾何の表が 0.06 と原子の表の su が 0.03、差フーリエ 0.04、`.fcf` の文字 0.035、`build` 0.035、`evaluate` 0.03、入力の読み取りと反射の準備 0.04）、終わり 0.01。SHELXL の 0.45 秒に対して、**サイクル（0.36）はもう同じくらい**で、残りは前後の決まった時間の 0.34 と import の 0.23。

次に縮まる所（大きい順、数字は見当）:
- cctbx と smtbx の拡張モジュールと numpy の import（0.15 秒、Linux）。cctbx の中なので替えられない。macOS は拡張モジュールを別のスレッドで開いて 0.11 秒縮んだが、Linux では縮まなかった。
- 毎サイクルの `Refinement._setup`（smtbx の `reparametrisation` の作り直し、13 回で 64 ms、344 で 41 ms）。smtbx 自身の使い方のように 1 度作って使い回せば、30〜50 ms。サイクルの組み立て（`refine.py`）と一緒に、`feat/use-cores` のあとで。
- `build` の中の `reparametrisation` の 3 回（`idealise_riding_hydrogens`、`_conflicting_constraints` ほか、20 ms）。
- `@dataclass` 59 個（27 ms）。`eq=False` と `repr=False` で 8〜12 ms。`==` を使う所を 59 個全部で調べてから。
- 結合とねじれの表（0.06 秒）、`.fcf`（0.035 秒）、原子の表の su の倍精度の正規行列（0.03 秒）、`evaluate` の 2 回の `build_up`（0.03 秒）。
- `.ins` を 1 回だけ読む（5 ms）、差フーリエの極大と Q ピーク（15 ms のうち 5 ms くらい）。
- 67 パラメータのような小さい構造では、`-t6` は `-t1` より 24 ms 遅い（0.358 と 0.334 秒、2243923、L.S. 10）。P が 100 以下ならスレッドを 1 本にする規則が考えられる（結果はどの `-t` でも同じ）。

## GCC の版で配布物が遅くなっていた（2026-12-27、issue #10）

0.5.0 の最初の下書きで、Linux の 1 ファイル版が Python 版より GPU 無しで約 1 割遅かった（2442 パラメータ 20.7 秒と 18.9 秒、1529 パラメータ 5.7 秒と 5.2 秒）。OpenBLAS は同じ物で、違いは `_rows_avx2.so` を組んだコンパイラ: ビルド機は GCC 11、linux-server は GCC 15。

- GCC 14 までは、単精度の原子の波の繰り返し（`tk_rows_single` の `wave` を呼ぶ 2 つ）をベクトル化しない。`-fdump-tree-vect-details` の理由は「重なりを実行時に調べる組が 10 を超える」（`versioning for alias`）。配列は重ならないので `TK_NO_ALIAS`（`GCC ivdep`）を付けた。
- 直した後の 1529 パラメータ: GCC 12 5.21 秒、GCC 14 5.20 秒、GCC 15 5.24 秒。`.res`、`.fcf` は同じ、`.lst` は時刻とメモリの行だけが違う。
- **速さは、配る実行ファイルでも測ること。** どの繰り返しがベクトル化されたかは、ビルドの記録（`VECTOR_REPORT=1`）に出る。
