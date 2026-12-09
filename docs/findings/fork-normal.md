# 反射のブロックを fork したプロセスに分ける（step P-4a、2026-11-28）

持ち主の決定（spec D-128、issue takanawa_private#8）: P-0 の案 2（反射のブロックを fork した W 個のプロセスに分ける。POSIX のみ）だけを製品に入れる。この step（P-4a）は **plain の経路**（Debye-Waller 補正、SWAT、EXTI、双晶（HKLF 5 と merohedral）の無い入力）だけ。ほかの経路は今のまま直列で、P-4b で載せる。ブランチ `perf/p4a-fork`、作業用の出力は `out/p4a/`（git の外）。前の記録は `docs/findings/speed.md` の「P-3」の節（試作と測り）。**2026-11-29 に、レビュー（Opus）の指摘を直した**（`53f782d2`、`9497aece`。シグナルの窓、子の中の例外、警告の抑え方など。下の各節を直した作りに書き直してある。計算の中身（ブロックの区間、和、共有メモリの形）は変えていない）。直しの後の確かめは「直しの後の確かめ」の節。

## 要約

- **製品に入れた**（plain の経路）: 反射のブロックを `-t` の値の数（`-t` なしはコア数）の fork したプロセスに分け、親が部分和を区間の順に足す。新しいモジュール `src/takanawa/fork_blocks.py`、`normal_eqns.data_normal_equations` のループを区間を受け取るクロージャにして、`job.run` が W を渡す。直列の条件（`no-fork`、`one-worker`、`not-plain`、`few-blocks`、`small`（反射 × パラメータ < 30 万）、`memory`（物理メモリの 1/2）、`blas`、`fork`、`failed`（子の中で例外））に当たれば、今までのループのまま、**ビットまで同じ**結果になる。子は `os._exit` で終え、子の中の例外は親が直列でやり直して本当の例外を上げ（`-t1` と同じ ` ** ValueError: … **`）、Ctrl-C・SIGTERM・シグナルで死んだ子では残りの子を `SIGKILL` で止めて回収してから親で例外を上げる。fork の輪の間は SIGINT・SIGTERM を「覚えるだけ」にして、全部の子が一覧に入ってから上げる。`DeprecationWarning` は module 読み込みの 1 つの filter で抑える。
- **速さ**（静かな機械、M1 8 コア）: 2506278 は `-t8` で 120.5 → **73.5 秒**（−39%）、`-t4` で 122.1 → 86.2 秒、`-t` なし（W = 8）で 119.8 → 74.2 秒。shelxl（P-0 の 61.8 秒）に対して 1.95 倍 → **1.19 倍**。`-t1` は直列で 239.9 → 240.6 秒（変わらない）。2023249 は `-t8` で 4.89 → 3.67 秒（−25%）。**小さい入力は直列のまま**（2243923、2022948 は main の 0.98〜1.02 倍。P-3 の試作は 2243923 で +18% の損だった）。P-3 の試作と同じ速さ。
- **出力**: 7 入力 × `-t1`・`-t4`・`-t8`（と 2506278、2023249 の `-t` なし）で、**.res と .fcf は全部 0 行の違い**。`-t1` は全部 0 行。.lst の違いは 1571068 と 2244034 だけで、受け付けた種類（符号付きの 0、収束後の `Max. dU`・`Maximum` の名指し）だけ。保存した 40 入力は、f `-t1` と f `-t8` のどちらも**main と違う入力が 0**（fork を通ったのは 17 入力、直列は 11、組み立て無しが 12）。
- **メモリ**: `-t8` の 2506278 で、親の maxrss が 1091 → 1347 MiB、ワーカー 8 つで物理フットプリント約 1 GiB（式 W × (2P² + 2048P) × 8 と合う）。
- **実行ファイル**（PyInstaller、`packaging/takanawa.spec`）でも fork が通り（`-t4` でワーカー 84 個 = 21 回 × 4）、env 版と出力が 0 行の違い（直した版でも同じ）。**Linux**（ubuntu の Actions）で fork の単体試験が回って通った（windows は skip）。
- 試験: 単体（直した版 `9497aece`）**3600 passed、0 skipped**（`test_fork_blocks.py` は 57 本。裏で回すと SIGINT の試験が skip）、Actions は ubuntu **3700 passed / 1876 skipped**、windows **3645 / 1931**（main の run 45740356320 は 3643 / 1876 と 3642 / 1877）。既定の全体 **5543 passed、19 skipped、2 xfailed、0 failed**（62 分）と slow（`-m slow`）**592 passed、16 xfailed、0 failed**（19 分 12 秒）は最初の版（`04ede2d1`）の値で、直しの後は回していない（直しは fork のプロセスの扱いだけで、計算の値は変わらない）。比べ方を直した試験は 2 本（下の「試験」）。
- **持ち主に決めてほしいこと**: `Memory required`（親だけにするか）。おすすめは今のまま（親だけ）。下の「`-t`、`.lst` の行、`Memory required`」。ほかに、container で `-t` なしのコア数を `os.process_cpu_count()` にするか（変えていない。「分からなかったこと」の（c））。


## 何を変えたか

### モジュールと関数

- **新しいモジュール `src/takanawa/fork_blocks.py`**（cctbx に依らない。numpy と標準ライブラリだけ）:
  - `blocks(work, n, starts, reflections, block_size, plain)`: 呼び出し側（`normal_eqns.data_normal_equations`）の入口。`work(starts, normal)` は「ブロックの先頭の番号 `starts` の区間の設計行列を作り、`normal += design.T @ design` と右辺の部分和 `(yo, yc, yc2, yoyc)` を返す」関数（製品のループそのもの）。`plan` が W ≥ 2 と言えば `compute` に渡し、そうでなければ（`compute` が `Fallback` を上げたときも）この関数が直列で `work(全部の starts, zeros)` を呼ぶ。直列の結果は今までのループと**ビットまで同じ**。
  - `plan(reflections, parameters, blocks, block_size, plain)`: W（`Plan(workers, reason)`）を決める。直列の理由は `reason`（下の「直列の条件」）。親はここ（と `compute` の始め）で OpenBLAS の (setter, getter) を解決する。
  - `compute(work, n, runs)`: `runs`（W 個の、連続したブロックの区間）を W 個の子（`os.fork`）に渡し、親が部分和を区間の順に足す。子の中の例外（終了状態 1）は `Fallback("failed")`、BLAS が 1 スレッドにならなければ `Fallback("blas")`、シグナルで死んだ子は `RuntimeError`。
  - `configure(workers, flush)`: W（`-t` の値、`-t` なしはコア数。`job.run` が呼ぶ）と、fork の前に呼ぶ関数（`Listing.flush`: .lst と標準出力のバッファ）。`configure()` で直列の状態に戻る（`job.run` が終わりに呼ぶ）。W の既定は 1（`Refinement` を直接使う利用者と単体試験は fork しない）。
  - 記録: `COUNTS`（`Counter`。fork した組み立ての数 `forked` と、直列になった理由ごとの数）、`LAST`（直近の判断: W、理由、反射の数、パラメータの数、ブロックの数、ワーカーの BLAS のスレッド数・秒・ピークのメモリ、親が見つけた OpenBLAS のライブラリのパス `blas_libraries`）。試験と `scripts/dev/probe_fork_run.py` が読む。
- **`src/takanawa/normal_eqns.py`**: `data_normal_equations` の反射のブロックのループを、区間を受け取るクロージャ `accumulate(starts, normal)` に移した（本体は 1 文字も替えていない。EXTI、SWAT、双晶、Debye-Waller の経路も同じクロージャの中にあり、P-4b は `plain` の条件を広げるだけ）。`plain` は「Debye-Waller 補正、SWAT、`shelx_extinction_correction`、merohedral の成分のどれも無い」。
- **`src/takanawa/job.py`**: `run` が `fork_blocks.configure(threads or os.cpu_count() or 1, flush=(out.flush,))` を呼び、終わりに `configure()`（W = 1、flush 無し）に戻す。`Listing.flush()` を足した。`-t` の smtbx のスレッド数、`.lst` の `Command line parameters` と `Running N threads on M processors` の行（N は今のとおり smtbx の `available_threads`）は変えていない。`cli.py` は変えていない（`OMP_NUM_THREADS`、`OPENBLAS_NUM_THREADS` は親の BLAS のスレッド数で、今のまま）。

### 直列の条件（どれかに当たれば、今のコードのまま直列）

直列への切り替えは黙って行う（値は正しい）。理由は `fork_blocks.COUNTS`・`LAST["reason"]` で読める。判断はこの順:

| 理由 | 条件 |
|---|---|
| `no-fork` | `os.fork` が無い（Windows） |
| `one-worker` | W = 1（`-t1`、または `-t` なしでコアが 1 つ） |
| `not-plain` | Debye-Waller 補正、SWAT、EXTI、merohedral の双晶のどれかがある（P-4b で載せる。HKLF 5 の双晶は `_refuse_unsupported_corrections` が今も止める） |
| `few-blocks` | ブロック（`BLOCK_SIZE` = 2048 反射）が 2 つ未満 |
| `small` | 反射の数 × パラメータの数 < `MIN_WORK` = 300000 |
| `memory` | W を下げても（下の式）、メモリが `MEMORY_FRACTION` = 0.5 に収まる W が 2 未満。物理メモリが分からないときも |
| `blas` | 子の BLAS を 1 スレッドにできない: OpenBLAS のライブラリが見つからない（`openblas_set_num_threads` と `openblas_get_num_threads` の両方を持つものが 1 つも無い）、または子が 1 スレッドにできなかった（`openblas_get_num_threads()` が 1 を返さない。親はこれを一度知ると、その後は試さない） |
| `fork` | `os.fork` が `OSError` を返した（作った子は回収して、直列でやり直す） |
| `failed` | 子が例外で終わった（終了状態 1）。残りの子を回収し、親が直列でやり直す。同じ例外が親で上がる（`-t1` と同じ出力）か、上がらなければその直列の結果を使う（正しい値） |

- W は、`-t` の値を、ブロックの数に減らし（空の子を作らない）、メモリの式で足りるところまで下げる。
- **しきい値 `MIN_WORK` の根拠**（`scripts/dev/probe_fork_threshold.py`。保存した 40 入力のうち組み立てのある plain の 25 入力（大きさは 5 通り）と COD の 6 入力。`-t8` で 1 つの入力を、直列と fork（`MIN_WORK` = 0 で強制）で 2 回ずつ回し、`fork_blocks.blocks` 1 回の時間（反射ごとの行、積、fork の全部を含む）の、その入力の組み立ての全部の平均。下の表）: ブロックが 1 つの入力は fork しない（`few-blocks`）。**反射 × パラメータが 17 万（2661 反射、P = 64、ブロック 2 つ、W = 2）では 1 回が直列 15.7 ms、fork 20.5 ms（+30%、5 ms の損）、45 万（4816 反射、P = 93、ブロック 3 つ）では 30.0 ms と 21.1 ms（−30%）**。損得の境は 20 万〜45 万の間で、30 万にした。境の近くでは損も得も 5 ms 以内（1 回あたり）で、どの値でも大きな違いは出ない。P-3 の試作は、2243923（1051 反射、P = 66）で fork が +18% の損だった（全体で 0.73 → 0.86 秒）。製品の形では、この入力（2243923、2022948）は直列のままで、`-t8` の wall が main の 0.98〜1.02 倍（下の表）。

  | 反射 | P | ブロック | W | 反射 × P | 入力（保存した 40 入力の名前など） | 直列（ms） | fork（ms） | fork / 直列 |
  |---:|---:|---:|---:|---:|---|---:|---:|---:|
  | 1051 | 66 | 1 | — | 6.9 万 | 2243923 | 7.6 | 7.3 | 0.96 |
  | 1100 | 76 | 1 | — | 8.4 万 | disorder_eadp ほか | 6.7 | 6.6 | 0.98 |
  | 1411 | 87 | 1 | — | 12.3 万 | 2022948 | 12.8 | 12.8 | 1.00 |
  | 1686 | 73 | 1 | — | 12.3 万 | exyz_site | 10.5 | 9.9 | 0.94 |
  | 2661 | 64 | 2 | 2 | 17.0 万 | names ほか 4 | 15.7 | 20.5 | **1.30** |
  | 4816 | 93 | 3 | 3 | 44.8 万 | bond ほか 13 | 30.0 | 21.1 | 0.70 |
  | 3786 | 220 | 2 | 2 | 83.3 万 | noncentro ほか 2 | 42.1 | 33.0 | 0.78 |
  | 4420 | 343 | 3 | 3 | 152 万 | 2244034 | 48.5 | 37.4 | 0.77 |
  | 5028 | 325 | 3 | 3 | 163 万 | 1571068 | 70.9 | 43.9 | 0.62 |
  | 6797 | 279 | 4 | 4 | 190 万 | 2243787 | 74.3 | 37.8 | 0.51 |
  | 7726 | 514 | 4 | 4 | 397 万 | 2023249 | 116.7 | 57.7 | 0.49 |

- **メモリの式**（`memory_needed`）: W × (2P² + 2048P) × 8 バイト（子。各自の設計行列のブロック 2048 × P、`design.T @ design` の一時の P × P、共有メモリの自分の部分和 P × P）+ W × P² × 8（親がその部分和を写す分。子の P² と同じ物理ページだが、安全のため二重に数える）+ P² × 8（親の正規行列）。P-3 の測り（2506278、P = 2441、W = 8）は、子 8 つの物理フットプリントの合計が約 1.0 GiB で、式（子の分だけ）は 1.08 GB。**上限は物理メモリ（`os.sysconf("SC_PHYS_PAGES") * os.sysconf("SC_PAGE_SIZE")`。Linux の container では cgroup の上限が小さければそれ）の 1/2**: 16 GB の機械で 8 GB。親の今のメモリと、ほかのプロセス、OS の分を残すため。P = 2441、W = 8 の式は約 1.5 GB（上限の 19%）、P = 5000 で約 5.6 GB（W = 8 のまま）、P = 10000 では W = 8 が 21.3 GB、W = 4 が 11.1 GB、W = 3 が 8.49 GB（上限 8 GiB = 8.59 GB に収まる）なので W = 3 に下がる（16 GB の機械。`plan` で確かめた）。
- 子の BLAS を 1 スレッドにする所は、P-3 の試作の検出（macOS は dyld の画像の一覧、Linux は `/proc/self/maps` から名前に openblas を含むライブラリ）と確かめをそのまま使う。**検出と `dlopen` は親だけがやる**（`plan` と `compute` の始めに `_find_thread_functions` が (setter, getter) を解決して `fork_blocks._functions` に置く。子はそれを呼ぶだけで、dyld の像の一覧も `/proc/self/maps` も読まず、`ctypes.CDLL` も開かない。単体試験は、子の中でこれらが呼ばれたら失敗にする）。見つけたライブラリのパスは `LAST["blas_libraries"]`。親の BLAS のスレッド数は替えない（`-t` の値のまま。dpotri など親の仕事は今のまま）。

### 子の終わり方、失敗、割り込み

保証（直した作りのとおり）: **子は必ず親の一覧に入る（一覧に無い子はできない）。失敗・Ctrl-C・SIGTERM のときは、一覧の子が全部 `SIGKILL` され、回収され、共有メモリが閉じられ、SIGINT・SIGTERM の handler が元に戻ってから、親で例外が上がる。** 子が親のコードを進むことも、子が標準エラーに traceback を出すこともない。

- **子の終わり**: 子は必ず `os._exit` で終える（`try/finally`。例外でも標準出力と .lst のバッファを二重に書かない）。fork の前に親の `sys.stdout`、`sys.stderr`、.lst を flush する。子は SIGINT を無視し（Ctrl-C は親が受けて子を止める）、SIGTERM は既定。子は始めに元の信号マスクに戻す。**子は例外の traceback を標準エラーに出さない**（下の「子の中の例外」。`-t1` の出力と同じにするため）。
- **fork の輪の間のシグナル（主スレッドのとき）**: `pthread_sigmask(SIG_BLOCK)` は呼んだスレッドだけを止める。親には OpenMP・OpenBLAS のスレッドがあるので、プロセス宛ての SIGINT・SIGTERM はほかのスレッドで受けられ、Python 3.13 以降は Python の handler が `os.fork()` の戻りの直後（`pids.append` の前）に主スレッドで動きうる。そこで handler が例外を上げると、その子は一覧に入らず、殺されない。そこで、**fork の輪の間は SIGINT・SIGTERM の Python の handler を「受けたことを覚えるだけ」の関数に替え**（`_Handlers.note`）、全部の pid が一覧に入ってから、SIGTERM の handler は `SystemExit(143)` を上げるもの、SIGINT は元の handler に替える（`release`）。受けたシグナルがあれば、そこで上げる（`raise_noted`: SIGTERM は `SystemExit(143)`、SIGINT は `KeyboardInterrupt`。元の SIGINT が `SIG_IGN` なら無視のまま）。上がった例外は、`compute` の `except` が一覧の子を全部殺して回収してから親の呼び出し側へ通す。`pthread_sigmask` は残してある（子が元のマスクに戻す）。主スレッドでないときは handler を替えられないので（`signal.signal` が `ValueError`）、何も替えず、`pthread_sigmask` だけの今までの形。
- **子の側の守り**: fork の前に `parent = os.getpid()` を取り、fork が戻ってから子の `try` に入るまでに例外が起きても、親側の `finally`・`except` の頭（と fork の輪の `finally`）で `os.getpid() != parent` なら `os._exit(1)` する（子が親のコードを進まない）。
- **handler を戻す所**: `signal.signal(sig, 元)` は、替える前に溜まったシグナルを処理し、その handler が上げる例外（`_raise_terminated` の `SystemExit`）がそこで上がって、handler がまだ戻っていないことがある。そこで `_Handlers.put_back` は、SIGINT・SIGTERM の両方について、例外が上がったらもう一度戻し（1 つにつき 4 回まで）、最初の例外を覚えておき、**全部戻してから上げ直す**。1 の「覚えるだけ」の handler と SIGTERM の handler の替えも同じ形で戻す（`compute` の `finally`）。
- **殺すのと回収**: 先に全部の子に `SIGKILL` を送り、回収（`waitpid`）は別の輪にする。2 回目の Ctrl-C で残るのは回収だけ（子は SIGKILL を受けて死にかけている）。
- **子の中の例外（終了状態 1）**: 残りの子を殺して回収した後、`compute` が `Fallback("failed")` を上げ、`blocks` が**親で直列でやり直す**。同じ例外が親で上がれば、それが本当の例外（` ** ValueError: … ** ` と、`-t1` と同じ行になる。以前は ` ** RuntimeError: a worker process … **` と標準エラーの traceback だった）。やり直しで例外が出なければ、その直列の結果を使う（正しい値）。子の traceback は標準エラーに出さない（`-t1` と出力を同じにするため。子だけで起きて親では起きない失敗は、`COUNTS["failed"]` と `LAST["reason"]` にだけ残る）。
- **シグナルで死んだ子**（終了状態が負、1・3 以外。OOM killer など）は今のまま `RuntimeError`（`job.run` が ` ** RuntimeError: ... **` の行にする）。子が BLAS を 1 スレッドにできないとき（終了状態 3）は、残りを回収して直列でやり直す（`Fallback("blas")`）。`os.fork` が `OSError` のときも同じ（`Fallback("fork")`）。
- **Ctrl-C と SIGTERM**: Ctrl-C は `KeyboardInterrupt`、SIGTERM は `SystemExit(143)`。ゾンビと残った子が無いことは単体試験で確かめた（`os.waitpid(-1, os.WNOHANG)` が `ChildProcessError`、子の pid に `os.kill(pid, 0)` が `ProcessLookupError`）。**SIGTERM のとき、fork していない間（読み込み、fork の無い計算）の main は handler が無いので即死するが、fork の間は `SystemExit(143)` になり、`job.run` の `finally` が終わりの枠を書く**（終了コードはどちらも 143。実機で確かめた: 2023249 の `-t4` でワーカーが 4 つ見えたときに SIGTERM を送ると、終了コード 143、.lst に `Total elapsed time` の枠、ワーカーは 0。fork の前（0.3 秒）に送ると、シグナルで死に（シェルでは 143）、.lst は空。SIGINT を同じ時に送ると、`KeyboardInterrupt` の traceback、.lst に枠、ワーカーは 0）。

### `DeprecationWarning`

macOS の Python 3.14 は、スレッドのある親からの `os.fork()` に `DeprecationWarning`（This process is multi-threaded, use of fork() may lead to deadlocks）を出す（ubuntu の CI でも、対照の fork が警告を出した）。ワーカーは親のスレッドのロックを取らない（BLAS のスレッド数を替えて 1 スレッドで呼ぶだけ）ので、警告は役に立たない。

- **最初の版**は `warnings.catch_warnings()` で `os.fork()` の呼び出しだけを無視にした。`catch_warnings` は抜けるときに filters の版を上げ、**全部の `__warningregistry__`（module ごとの「場所ごとに 1 回」の記録）が消える**。fork は組み立て（サイクル）ごとに 1 回あるので、別の場所の「1 回だけ」の警告がサイクルごとに出直しうる。
- **今の版**は、`fork_blocks` を読み込むときに一度だけ `warnings.filterwarnings("ignore", category=DeprecationWarning, message=r".*use of fork\(\) may lead to deadlocks", module=r"takanawa\.fork_blocks")` を入れ、`os.fork()` の所では何もしない（`catch_warnings` を使わない）。警告は `os.fork()` を呼んだ frame の module 名（`takanawa.fork_blocks`）で出るので、その module のその文だけが対象。
- 試験: (1) 別のプロセス（`-W always::DeprecationWarning`、スレッドのある親）で `compute` が警告を 1 つも出さず、対照として、同じプロセスの `__main__` からの fork は警告を出す（実際の警告の文と module の名で効くこと）。(2) 3 回の `compute` の後でも、別の警告（既定の動作）の「1 回」が消えない（`catch_warnings` の版に戻すとこの試験が落ちる。確かめた）。pytest は `DeprecationWarning` を `always` にするので、`pyproject.toml` の `filterwarnings` に同じ ignore を足した（足さないと、試験の概要に fork の警告が毎回出る）。
- **実行ファイル**: PyInstaller の PYZ の中の module 名は `takanawa.fork_blocks`（`pyi-archive_viewer` の一覧）で、同じ名で効く。直した版の実行ファイルの `-t4` は標準エラーが空だった。ただし既定の filter も `__main__` 以外の `DeprecationWarning` を無視するので、空であることは filter の効きの証拠にはならない。`PYTHONWARNINGS=always::DeprecationWarning` を付けた実行でも空だったが、実行ファイルがこの環境変数を見るかは確かめていない（対照にならない）。filter が実行ファイルで効くことは、module 名の一致で確かめた形。

### `-t`、`.lst` の行、`Memory required`

- W は `-t` の値、`-t` なしは `os.cpu_count()`。`-t` なしの `.lst` の `Running N threads on M processors` の N は今のまま（smtbx の `available_threads`）。W は `.lst` に書かない。
- **`Memory required`**（`.lst` の `Maximum memory for data reduction` の u と `Memory required` の b）は、今は親の `ru_maxrss`（`job.peak_memory_kb`）。shelxl の行は shelxl が確保する作業領域の量で、takanawa の値は「測れる最大常駐メモリ」（`listing-basics.md` §4、D-89 で shelxl の確保量とは別のもの）。fork の子は親の `ru_maxrss` に入らない。案: (a) **今のまま（親だけ）**: 行の意味（このプロセスの最大常駐メモリ）が変わらない。子の分は一時的で、親の値は fork で +300 MiB ほど増える（共有メモリの写像、下の「メモリ」）。(b) 親 + 子の最大の `ru_maxrss` の W 倍（`RUSAGE_CHILDREN` は子の最大値だけ）: 共有ページを二重に数えるので実際より大きい。(c) プロセスの木の物理フットプリントの合計: 測れるのは macOS だけ。**おすすめは (a)**。変えるなら持ち主の了承が要るので、この step では変えていない。


## 出力の比べ

main は `~/claude/takanawa/src`（43ee4355）、ブランチは worktree の `src`。同じ `-t` の main と比べた（`scripts/dev/probe_fork_cmp.py`。入力のフォルダは `out/p4a/in/`、速さを測った run の出力）。数は `-` と `+` の合計（`probe_speed_compare.exact_diff`）で、**本数はその半分**。時刻・時間・メモリの行は比べる前に除く。違う行は種類に分ける: `sign0`（符号付きの 0）、`maxname`（収束後の `Max. dU`・`Maximum` の名指し）、`period`（`Deepest hole` の周期の同じ点）。この 3 種類が D-128 で受け付けた種類。

### 7 入力 × `-t1`・`-t4`・`-t8`、`-t` なし

3 回ずつ回した入力（2506278 以外）の 3 回の出力は、ビットまで同じ（同じ `-t` なら毎回同じ。fork の結果は run ごとに揺れない）。

| 入力（反射、P） | f `-t1` と m `-t1` | f `-t4` と m `-t4` | f `-t8` と m `-t8` | f `-t0` と m `-t0` | 参考: m `-t8` と m `-t1`（今の `-t` の違い） |
|---|---|---|---|---|---|
| 2243923（1051、66） | 0 行 | 0 行 | 0 行 | | 0 行 |
| 2022948（1411、87） | 0 行 | 0 行 | 0 行 | | 0 行 |
| 2243787（6797、279） | 0 行 | 0 行 | 0 行 | | 0 行 |
| 2023249（7726、514） | 0 行 | 0 行 | 0 行 | 0 行 | 0 行 |
| 1571068（5028、325） | 0 行 | .lst 2 本（4 行。sign0 2） | .lst 3 本（6 行。sign0 3） | | .lst 4 本（8 行。sign0 4） |
| 2244034（4420、343） | 0 行 | .lst 6 本（12 行。maxname 4、sign0 2） | .lst 7 本（14 行。maxname 3、sign0 4） | | .lst 2 本（4 行。maxname 2） |
| 2506278（89240、2441） | 0 行 | 0 行 | 0 行 | 0 行 | 0 行 |

- **.res と .fcf は、全部の run で 0 行**（7 入力 × 4 通りの `-t`、3 回ずつ）。
- **`-t1` は直列なので、全部 0 行**（`-t1` の run は、ビットまで同じ）。
- .lst の違いは、**受け付けた種類（sign0、maxname）だけ**。受け付けた種類の外（`other`）は 0 本。`period` も無かった。標準出力の違いは .lst と同じ行の写し（2244034 の `-t4` で 4 本、`-t8` で 4 本）で、別に数えない。違う行の本数は P-3 の試作（2244034 が 7 本、1571068 が 3 本、`-t8`）と同じ。
- **今の main の `-t` の間にも同じ種類の違いがある**: m の `-t8` と `-t1` の間で 1571068 が 4 本、2244034 が 2 本、m の `-t4` と `-t1` の間で 2244034 が 3 本、m の `-t8` と `-t4` の間で 1571068 が 4 本、2244034 が 4 本。f の違い（1571068 が 2〜3 本、2244034 が 6〜7 本）はその大きさの中（2244034 は今の `-t` の違いの 2 倍ほど）。
- 2244034 の例（f `-t8` と m `-t8`。.lst 7 本のうち）: `Max. dU = 0.000 for C24` と `Max. dU =-0.000 for C8`、`Maximum = -0.000 for OSF` と `Maximum = 0.000 for z O2`（収束後に shift が 0.000 と印字され続けるサイクルで、最大の項の名指しが変わる）、OSF の行の `0.000` と `-0.000`。

### 保存した 40 入力（`-t8` と `-t1`）

`scripts/dev/probe_fork_b40.py`（`out/listing-survey/`、`out/l6survey/` の `t.ins`、`t.hkl`。shelxl は回さない）。40 入力の全部が exit 0 で、標準エラーに何も出なかった。

| 比べ | main と違う入力の数 | 違う行 |
|---|---|---|
| f `-t1` と m `-t1` | **0** | 0 |
| f `-t8` と m `-t8` | **0** | 0 |
| m `-t8` と m `-t1`（今の `-t` の違い） | 1（npd） | .lst 1 本（2 行）。sign0（原子の表の `-0.000` と `0.000`） |
| f `-t8` と m `-t1` | 1（npd） | 同じ 1 本 |

- f `-t8` の 40 入力の経路（`fork_info.json`）: **fork を通った入力 17**、直列になった入力: `few-blocks` 3、`small` 5、`not-plain` 3（EXTI・SWAT・双晶の入力）、組み立てが無い入力（L.S. 0 など）12。`one-worker` は f `-t1` の 28 入力（残りの 12 は組み立て無し）。`no-fork`・`memory`・`blas`・`fork` は 0。
- fork を通った 17 入力は、小さい構造（ブロック 2〜3 つ）で、f `-t8` が m `-t8` と全部同じ出力だった（結びつきが変わっても印字の桁には出ない）。受け付けた種類の外の違いは無い。

## 速さ

静かな機械（Apple M1、性能コア 4 + 効率コア 4、16 GB。`probe_speed_run.py --wait-quiet 10`、1 本ずつ。ほかの重い処理を並べていない。測りの間の他のプロセスの CPU は最大でも数 %）。wall の中央値（秒）。小〜中は 3 回（カッコは最小〜最大）、2506278 は 1 回。m は main の `src`（43ee4355）、f はブランチ。m と f の run は 1 つの `-t` で交互ではなく、f は m の後にまとめて回した（機械の状態は `other_cpu` に記録）。理由: 最初の f の測りが無効だった（ドライバが numpy を先に import し、親の BLAS が `-t` によらず全コアで動いた。`-t1` の 2506278 が 149 秒に見えて気付いた。無効な記録は `out/p4a/time_driver_numpy_first.jsonl`）ので、ドライバを直して f を全部回し直し、f だけを m の後にまとめて回した（m の run は最初の script のもの。f の run の方が 20 分ほど後。出力ファイルの時刻で確かめた）。2506278 の m の `-t4`・`-t8`・`-t0` は、回し直したのではなく、最初の script が f の `-t1` で止まったので、f の回し直しの script（`out/p4a/time_f.sh`）で初めて回した（`time.jsonl` に各 1 回、m の `-t1` だけ最初の script の記録）。この 3 つの `-t` だけは、`time_f.sh` で m と f を交互に 1 回ずつ回した（`m -t4 → f -t4 → m -t8 → …`）。

### 2506278（89240 反射、P = 2441、L.S. 10。1 回ずつ）

| `-t` | m | f | f / m | P-3 の試作（f） | shelxl（P-0）との比（f） |
|---|---:|---:|---:|---:|---:|
| 1 | 239.9 | 240.6 | 1.003（直列） | 直列 | 1.34（179 秒） |
| 4 | 122.1 | **86.2** | 0.706 | 85.7 | — |
| 8 | 120.5 | **73.5** | **0.610** | 72.9 | **1.19**（61.8 秒） |
| なし（W = 8） | 119.8 | **74.2** | 0.620 | — | 1.20 |

- 製品は試作と同じ速さ（`-t8` 73.5 対 72.9、`-t4` 86.2 対 85.7）。しきい値、メモリの計算、BLAS の検出、`fork_blocks.configure` の分の遅れは見えない。最後の版（シグナルの扱いを足した後）でも `-t8` は 73.1 秒。
- m の `-t8` は P-3 の 118.6 秒より 2 秒遅い（120.5 秒）。機械の違い（測りの日）の範囲。
- `.lst` の Time profile の「Solve l.s. equations」は `-t8` で 92.2 → 49.5 秒。残りの時間（su のための逆行列、最後の構造、Fourier、読み込み）は変わらない。

### 2023249（7726 反射、P = 514、L.S. 20。3 回ずつ）

| `-t` | m | f | f / m | P-3 の試作（f） |
|---|---:|---:|---:|---:|
| 1 | 5.91（5.91–5.98） | 5.99（5.90–6.00） | 1.01（直列） | 直列 |
| 4 | 4.61（4.60–4.73） | **3.57**（3.57–3.57） | 0.77 | — |
| 8 | 4.89（4.88–4.93） | **3.67**（3.66–3.68） | **0.75** | 3.68（m 4.86） |
| なし（W = 8） | 4.83（4.82–4.91） | **3.67**（3.67–3.68） | 0.76 | — |

### ほかの 5 入力（`-t` 別、3 回の中央値。f / m）

| 入力（反射、P） | fork の経路 | `-t1` | `-t4` | `-t8` | P-3 の試作（`-t8`） |
|---|---|---:|---:|---:|---|
| 2243923（1051、66） | 直列（`few-blocks`） | 1.00 | 1.01 | 0.98 | m 0.73 → f 0.86（+18%） |
| 2022948（1411、87） | 直列（`few-blocks`） | 1.02 | 1.02 | 0.99 | |
| 2244034（4420、343） | fork（W = 3） | 1.01 | 0.94 | 0.92 | |
| 1571068（5028、325） | fork（W = 3） | 1.00 | 0.93 | 0.93 | |
| 2243787（6797、279） | fork（W = 4） | 1.00 | 0.88 | 0.88 | |

- **小さい入力は遅くならない**（2243923 と 2022948 は直列のまま、wall は m の 0.98〜1.02 倍で、機械の揺れの中）。P-3 の試作で +18% だった 2243923 は +0〜1%。
- `-t1` は全部 1.00 ± 0.02（直列）。

shelxl との比（P-0 の値 179 秒と 61.8 秒。このステップでは shelxl を回していない）: 2506278 は `-t8` で main の 1.95 倍（P-3 の測りで 1.92 倍）→ **1.19 倍**、`-t` なしで 1.20 倍、`-t1` は 1.34 倍のまま。

## メモリ

`probe_speed_memtree.py --foot-every 1`（1 秒ごとに `ps` の RSS と `footprint` の物理フットプリントをプロセスの木で取る。サンプルなのでピークを取りこぼす: m の `-t8` は、`/usr/bin/time -l` のピークが 437 MiB で、サンプルは 222 MiB）、親の `ru_maxrss` と物理フットプリント（`probe_speed_run.py`。親だけ）、ワーカーの `ru_maxrss`（ワーカーが自分で測って共有メモリに書く。`fork_blocks.LAST["worker_peak_mib"]`）。MiB。ワーカーの `ru_maxrss` は、fork で親から受け継いだ copy-on-write のページのうち触ったものを含む。

| 入力 `-t` | 構成 | 親の maxrss | 親の物理フットプリント | ワーカーの maxrss（1 つ） | 木の物理フットプリントの合計（サンプル） | 木の RSS の合計 |
|---|---|---:|---:|---:|---:|---:|
| 2506278 `-t8` | m | 1091 | 437 | — | （222。ピークは 437） | 1073 |
| 2506278 `-t8` | f | 1347 | 553 | 222〜244（8 つ） | **1142**（9 プロセス。ワーカー 8 つで 1025） | 2589 |
| 2506278 `-t4` | m | 1006 | 257 | — | | |
| 2506278 `-t4` | f | 1111 | 320 | 186〜206（4 つ） | 643（5 プロセス。ワーカー 4 つで 508） | 1665 |
| 2506278 `-t1` | m / f（同じ直列） | 947 / 966 | 196 / 217 | — | | |
| 2023249 `-t8` | m | 246 | 98 | — | | 239 |
| 2023249 `-t8` | f（W = 4） | 234〜242 | 90〜96 | 34〜36（4 つ） | （ワーカーが短命でサンプルに入らない） | |
| 2244034 `-t8` | m | 175 | 64 | — | | |
| 2244034 `-t8` | f（W = 3） | 139〜150 | 61〜62 | 23〜29（3 つ） | | |

- 2506278 の `-t8`: 親の maxrss は +256 MiB（1091 → 1347）、親の物理フットプリントは +116 MiB（437 → 553）。ワーカー 8 つの物理フットプリントの合計 1025 MiB は、式 W × (2P² + 2048P) × 8 = 1.08 GB と合う。式（親の写像を二重に数える）の全体は 1.51 GB で、測った木の合計 1.14 GiB（約 1.2 GB）より 25% 大きい（安全側）。上限 8 GB（16 GB の 1/2）の 19%。
- **`Memory required`（親の `ru_maxrss`）は、`-t8` で 2506278 が 1091 → 1347 MiB（`.lst` の kB で約 1.12 → 1.38 百万）に増える**。小さい入力は変わらないか減る（2244034 は 175 → 139〜150 MiB。fork すると親が設計行列のブロックを作らないので減ると思う。確かめていない）。

## 実行ファイル（PyInstaller）

`packaging/takanawa.spec` を、`--distpath out/p4a/pyi/dist --workpath out/p4a/pyi/work` で env の pyinstaller に通した（`bin/` と `packaging/` は触っていない。30 秒、203 MB）。`takanawa_applesilicon/takanawa 2023249 -t4` を回した。

- **出力は env 版（ブランチ）の同じ `-t` の run と 0 行の違い**（`-t4` と `-t1` の両方。.res、.lst、.fcf、標準出力）。
- **fork を通ったことの記録**: 実行ファイルには `fork_info.json` を書く道が無いので（entry は `packaging/entry.py`。製品に記録用の口は足さない）、`scripts/dev/probe_fork_frozen.py` で、3 ms ごとに `ps` を取って実行ファイルの子孫のプロセスを数えた。`-t4`: 同時に最大 4 つ、違う pid が 86（組み立て 21 回 × ワーカー 4 = 84 と、実行ファイルの起動の子 2 つ）、標準エラー無し。`-t1`: 最大 2、違う pid 2（起動の子だけ）。つまり実行ファイルでも、ワーカーの BLAS を 1 スレッドにする所（OpenBLAS は `_internal/libopenblas.0.dylib`）が動いて、全部の組み立てが fork を通った（ワーカーの BLAS が 1 スレッドにならなければ直列にやり直す作りなので、ワーカーが 84 個見えたことは 1 スレッドにできたことを意味する）。
- 速さ: `-t4` 3.7 秒、`-t1` 6.1 秒（env 版は 3.57 と 5.99 秒）。最初の 1 回は 35 秒かかった（作った直後の実行ファイルの macOS の検査。2 回目以降は 3.7 秒）。
- 作った `out/p4a/pyi/dist`、`work` は消した。

## Linux と Windows（GitHub Actions）

GitHub Actions の `tests.yml` を `workflow_dispatch` でブランチに回した（`.github/` は触っていない）。比べる基準は main の run 45740356320（ubuntu-latest 3643 passed / 1876 skipped、windows-latest 3642 / 1877）。

| run | 版 | ubuntu passed / skipped | main との差 | windows passed / skipped | main との差 |
|---|---|---|---|---|---|
| 46148352391 | 最初の版（`ff5f1ce9`。39 本の版） | 3682 / 1876 | +39 passed、skip ±0 | 3645 / 1913 | +3 passed、+36 skipped |
| 46153230302 | `d5ba8b28`（`04ede2d1` を含む。41 本の版） | 3684 / 1876 | **+41 passed、skip ±0** | 3645 / 1915 | **+3 passed、+38 skipped** |
| **46163186323** | **直した版 `9497aece`（57 本）** | **3700 / 1876** | **+57 passed、skip ±0** | **3645 / 1931** | **+3 passed、+54 skipped** |

- 3 つの run はどれも ubuntu・windows の両方が success。`out/p4a/ci1.log` は最初の run 46148352391 のログ、`out/p4a/fix/ci2.log` は今回の run のログ。
- **ubuntu で fork の単体試験が全部回った**: skip が main と同じ 1876（±0）で、passed が新しい試験の本数だけ増えた（41 本の版で +41、直した版で +57）。SIGINT・SIGTERM の試験も skip されていない。windows は、`os.fork` が要らない試験（`no-fork` の試験など、57 本のうち 3 本）だけ通り、残りの 54 本が skip（41 本の版では 3 本 passed、38 本 skip）。
- Linux の env の OpenBLAS は P-3 と同じ pthread 版（`libopenblasp-r0.3.34.so`）。Windows は直列（`no-fork`）で、`job.run` の `fork_blocks.configure` と `Listing.flush` が通るだけ。


## 試験

- 単体 `PYTHONPATH=src env/bin/python -m pytest -q tests/unit`（直した版 `9497aece`。前台）: **3600 passed、0 skipped**（138 秒）。直す前（`04ede2d1`）は 3584 passed、`test_fork_blocks.py` の新しい試験は 41 本から **57 本**（+16）。裏（`nohup ... &`）で回すと、裏で起こしたプロセスは SIGINT を無視する状態で始まるので、SIGINT の試験（`signal.getsignal(SIGINT)` が Python の既定でないと skip する 2 本）が skip される（前台と ubuntu の CI では回る）。P-3 の時点は 3543 passed。
- 既定の全体（shelxl の比べを含む。`SHELXL_MEM=2g`、最初の版 `04ede2d1` の値）: **5543 passed、19 skipped、608 deselected、2 xfailed、5 warnings、0 failed**、62 分 14 秒。警告 5 は `tests/shelxl/test_stop_read.py` の `refine.py:1573` の `RuntimeWarning`（この step と関係のない所）。
- slow の全部（`-m slow`、同じく `04ede2d1` の値）: **592 passed、5564 deselected、16 xfailed、1 warning、0 failed**、19 分 12 秒。警告 1 は `test_qpeaks_compare.py::test_list_on_takanawas_grid[2244034]` の「Q peak list no longer differs ... take it out of KNOWN」（平らな尾根の Q ピークは地図の 0.001 e/Å^3 の変化で動く）。**main の `src`（43ee4355）でも同じ警告が出る**（この 1 本だけ回して確かめた）ので、この step の変更とは関係ない。
- **直しの後は、既定の全体と slow を回していない**（直しは `fork_blocks` のプロセスの扱い（シグナル、子の中の例外、警告の抑え方、BLAS の関数を親で解決）だけで、計算の値（ブロックの区間、和、共有メモリの形）は変えていない。出力の比べは下の「直しの後の確かめ」で 0 行）。
- **比べ方を変えた試験は 2 本**（レビューの直しで、作りが変わったため。今の 41 本のうち 2 本）:
  - `test_a_failed_worker_stops_the_others_and_the_parent_raises` → `test_a_worker_that_raised_stops_the_others_and_leaves_the_work_to_the_caller`: 子の中の例外のとき、`compute` が `RuntimeError` を上げて子の traceback が標準エラーに出る（旧）のを、`Fallback("failed")` を上げて標準エラーが空（新）に変えた。親が上げる例外は下の新しい試験（`blocks` で ValueError が ValueError のまま）。残りの子が全部回収される確かめは同じ。
  - `test_the_fork_does_not_warn_of_the_threads_of_the_parent`: 同じプロセスの中で `catch_warnings(record=True)` + `simplefilter("always")` で警告を数える形（module の filter より前に `always` が入るので、filter の確かめにならない）から、別のプロセス（`-W always::DeprecationWarning`）で、`compute` が警告を出さず、対照の fork が警告を出すことを確かめる形に変えた。
  - 試験の前処理（`clean`）に `_functions`（親が見つけた BLAS の関数）を戻す 1 行を足した。ほかの 39 本は変えていない。`pyproject.toml` の pytest の `filterwarnings` に、fork の警告の ignore を足した。
- 新しい試験（`tests/unit/test_fork_blocks.py`。+16 本）: 
  - 窓: fork の輪の間、別のスレッドから SIGINT・SIGTERM を送る（`os.fork` を包み、2 つ目の fork の直後に別スレッドが `os.kill` する。古い作りではここで例外が上がり、子が一覧に入らない形）。輪の中の handler が「覚えるだけ」（`_Handlers`）に替わっていること、3 つの子が全部作られ、輪の後で `KeyboardInterrupt`・`SystemExit(143)` が上がり、全部の子が回収され（ゾンビ無し）、handler が元に戻ること（2 本）。元の SIGINT が `SIG_IGN` なら、輪の中で受けても無視のままで結果が出ること（1 本）。主スレッドでないスレッドで子が作れること（1 本）。
  - handler を戻す所: `signal.signal` が、戻すところで 1 回だけ例外を上げても（戻す前に上げる・戻した後に上げる）、SIGINT・SIGTERM の両方の handler が元に戻り、例外が上がること（2 × 2 = 4 本）。
  - 殺すのと回収: 全部の `kill` が最初の `waitpid` より前（1 本）。
  - 子の側の守り: `_child` が壊れて fork の直後に例外を上げても、子が親のコードを進まない（別のプロセスで、親の行が 1 回だけ出ること。1 本）。
  - 子の中の例外: ValueError が親で同じ型・同じメッセージの ValueError（`blocks`。1 本）、子だけの失敗は直列の結果のビットで終わる（1 本）、シグナルで死んだ子は `RuntimeError` のまま（`blocks`。1 本）、`job.run` の `-t1` と `-t3` で ` ** ValueError: … **` の行が同じ（`normal_eqns.np` を `np.sqrt` が失敗するものに替える。1 本）。
  - 警告の「1 回」が消えない（別のプロセス。1 本）。子の中で BLAS のライブラリを探さない（`openblas_libraries`、`_thread_functions`、`ctypes.CDLL`、`open` を子の中から呼んだら失敗にする。1 本）。
- 新しい単体試験（最初の版の 41 本。shelxl も CCDC のデータも使わない。COD の 2243923 を使う）:
  - 子の部分和の足し算が直列と相対 1e-13 以内（W = 2、3、8、ブロックより多い W = 40 → ブロックの数に減る）。W を増やしても、同じ W で 2 回回したら同じビット。
  - 直列の条件ごと（`no-fork` は `os.fork` を消す、`small`、`few-blocks`、`memory`、`blas`（OpenBLAS を見つけられない、子が 1 スレッドにできない）、`not-plain`（EXTI））で直列になり、直列の結果は**今までのループとビットまで同じ**（試験の中に、変える前のループを複写して、結果をビットで比べる）。`-t1`（`one-worker`）も同じ。`os.fork` が失敗したとき、共有メモリが作れないときは直列でやり直し、作った子を回収する。
  - 子の失敗（子の中の例外、シグナルでの終了）、親の SIGINT（`KeyboardInterrupt`）と SIGTERM（`SystemExit(143)`、handler は元に戻る）で、全部の子が回収される（`os.waitpid(-1, os.WNOHANG)` が `ChildProcessError`、子の pid に `os.kill(pid, 0)` が `ProcessLookupError`）。
  - 子が `os._exit` で終わる（親のバッファに残した行が二重に出ない。別のプロセスで確かめる）、fork の前に flush の関数が呼ばれる、`job.run` を `-t1` と `-t3` で回して標準出力と .lst の行数が同じで子が残らない。子の BLAS が 1 スレッド、親の BLAS のスレッド数と信号のマスクが変わらない。
  - fork の試験は、`os.fork` が無い Windows では skip される（`pytest.mark.skipif`）。ubuntu の CI では回る。
- **右辺の測り方**: 右辺は 2 つの大きなベクトル（k yo と k² yc）の差の小さい値で、ワーカーは和の結びつきを替える。右辺の差を右辺の最大値で割ると、今の `-t` の違いと同程度（P-3 で 2506278 の右辺の相対差が 1e-10）になり、1e-13 には収まらない。試験は、右辺の差を**差を取る前の大きなベクトルの大きさ**（`ls.scale_cross` の k yc）で割って 1e-13 を確かめる。正規行列は最大値に対して 1e-13 で足りる。

## 直しの後の確かめ（2026-11-29、レビューの直し `53f782d2`・`9497aece`）

- **出力の比べ**（`out/p4a/fix/cmp_fix.py`。0067a5fe の f の出力 `out/p4a/time/<入力>_t<N>_r1_f` と、直した版の出力 `out/p4a/fix/time/` の同じ `-t`。`exact_diff` で、.res・.fcf・.lst・標準出力）: 2023249、2244034、1571068 の `-t1`・`-t8`、2506278 の `-t8`（7 run）で、**全部 0 行**。.res と .fcf のバイト列の違いは、.res の `created by takanawa ... at 時刻` の 1 行だけ（.fcf は同一）。計算の値は変わっていない。
- **2506278 の `-t8`**: wall **73.31 秒**（elapsed 72.78、maxrss 1342 MiB、物理フットプリント 549 MiB。静かな機械で `--wait-quiet 10`、other_cpu 4.6）。直す前の 73.51 秒、73.12 秒と同じ。ワーカー 8 つ、BLAS は 1 スレッド（`fork_info.json`）。ほか: 2023249 は `-t1` 5.97 秒、`-t8` 3.64 秒（直す前 5.99、3.67）。
- **実行ファイル**（`out/p4a/fix/pyi/`。終わりに消した）: `packaging/takanawa.spec` を直した版で作り（30 秒、203 MB）、2023249 の `-t4` を回した。**出力は直す前の env 版の `-t4`（0067a5fe）と、最初の版の実行ファイルの出力の両方と 0 行の違い**（.res・.lst・.fcf・標準出力）、**標準エラーは空**。fork の確かめは `ps` のサンプル（3 ms ごと）で、同時に最大 4 つ、違う pid 86（組み立て 21 回 × 4 + 起動の子 2）。作った直後の最初の 1 回は 35 秒（macOS の検査）。警告の filter が実行ファイルで効くこと: 上の「`DeprecationWarning`」。
- **Actions**: 上の run 46163186323（ubuntu 3700 / 1876、windows 3645 / 1931。両方 success）。
- **SIGTERM・SIGINT の実機**: 上の「子の終わり方、失敗、割り込み」の最後の項目。

## 分からなかったこと

- **（a）閉じた窓**: `pthread_sigmask` だけでは、親の別のスレッド（OpenMP・OpenBLAS）が受けたプロセス宛ての SIGINT・SIGTERM の Python の handler が、`os.fork()` の戻りの直後（pid を一覧に入れる前）に主スレッドで動きうる（Python 3.13 以降）。レビューの指摘で、fork の輪の間は handler を「覚えるだけ」にして閉じた（「子の終わり方、失敗、割り込み」）。窓そのものは決まって起こせないので、試験は別スレッドから 2 つ目の fork の直後に送って、古い作りなら子が一覧に入らない形を作っている。実際の run でこの窓に当たったことはない。
- **（b）OpenMP 版 OpenBLAS**: この env の macOS の OpenBLAS も OpenMP 版（`libopenblas-0.3.34-openmp_h5e6e99c_1`、`libomp.dylib` = llvm-openmp 23.1.3 に結ぶ。`conda-meta` と `otool -L` で確かめた）。macOS の測りと実行ファイルは、OpenMP 版で通っている。**確かめていないのは Linux の libgomp**（ubuntu の CI の env は pthread 版 `libopenblasp`）。Intel Mac、Windows（直列のまま）も同じ。
- **（c）container のコア数**: `os.cpu_count()` が実際に使えるコアより多い環境（container など）で `-t` なしにすると、W が多すぎて遅くなりうる。Python 3.13 以降の `os.process_cpu_count()`（affinity を見る。`docker run --cpuset-cpus` のような固定は見えるが、`--cpus` の CPU quota は見えない）が候補。spec が「コア数」なので、**変えるなら持ち主に聞く。この step では変えていない**。
- **（d）親の死を子が知る道**: 親が `SIGKILL` で殺された（親の例外処理が走らない）ときは、ワーカーは自分の仕事が終わるまで動いて終わる（残りは数秒〜数分）。子が知る道は 2 つ: Linux の `prctl(PR_SET_PDEATHSIG, SIGKILL)`（macOS には無い）、ブロックごとの `os.getppid()` の確かめ（親が死ぬと 1 になる。ブロックの間（約 1 秒）に気付く。macOS でも使える）。**この step では入れていない**。回収と止める処理の最中に 2 回目の Ctrl-C を受けた場合は、先に全部 SIGKILL を送るので、残るのは回収だけ（子は死にかけていて、親が死ねば init が回収する）。
- **（e）numpy が使う BLAS と、見つけた OpenBLAS が同じか**: 子の BLAS を 1 スレッドにするのは、プロセスに読み込まれた OpenBLAS のライブラリ（名前に openblas）で、numpy が実際に呼ぶ BLAS が同じライブラリかは確かめていない（pip の numpy は macOS で Accelerate を使い、別の拡張が OpenBLAS を読み込む env では、1 スレッドにした OpenBLAS が numpy の BLAS ではない）。conda の env（この env の numpy は `libblas`・`libcblas`・`liblapack` の OpenBLAS ビルドに依る。`conda-meta`。ubuntu の CI も `environment.yml` の conda の env）と、それを集めた PyInstaller の実行ファイルでは、見つけた OpenBLAS と numpy の BLAS は同じはずで、macOS では速さ（8 つのワーカーで 2506278 が 73 秒）が、子の BLAS が 1 スレッドで動いたことと合う。numpy が呼ぶ BLAS の識別（`threadpoolctl` の情報など）はやっていない。
- 実行ファイルは `packaging/entry.py` からの記録の口が無いので、fork を通ったことは `ps` のサンプルで確かめた（3 ms ごと。サンプルは下限）。Linux と Windows の実行ファイルは作っていない。
- メモリの上限（物理メモリの 1/2）は判断。16 GB の機械で、P が 1 万を超える構造（W が 3 に下がる）は `plan` の計算だけで、実際には回していない。2506278 より大きい構造は手元に無い。
- ワーカーへの動的な割り当て（効率コアの待ち。P-3 で約 5 秒）、固定の組に分けて W に依らない結果にする形は、試作していない。
- 子の `ru_maxrss` は copy-on-write で受け継いだページを含む。物理フットプリントをワーカーの終わりに測り直す（P-3 の分からなかったこと）形は、この step ではやっていない（サンプルの合計と、ワーカーの `ru_maxrss` の両方を書いた）。

## P-4b に向けて（EXTI、SWAT、双晶、Debye-Waller 補正の経路）

**済み（2026-11-29）**: 下の「P-4b」の節（全部の経路を fork に載せた。確かめたこと、速さ、試験はそこに書いた）。以下は P-4a の時点の見立て。

- 道具は揃っている: `accumulate(starts, normal)` が全部の経路を持っていて、`plain` の条件を広げれば fork に載る。ワーカーが使う物は、fork で子に渡る（`correction`、`ls.swat_state`、`ls.reparametrisation.extinction`、`linearisation`）。`correction.differences(indices[start:end], derivatives=True)` は区間ごとに呼ぶ純粋な関数（`dwcut.py`）で、ブロックごとの大きさ（ブロック × 列）の配列を作るだけ。
- 確かめること: (1) 保存した 40 入力のうち `not-plain` の 3 入力（EXTI・SWAT・双晶）と、Debye-Waller 補正の入力（`-t8` で main と 0 行か、受け付けた種類か）、(2) 双晶の入力は反射 1 つあたりの仕事が増える（`linearise` が成分の数だけ増える）ので、しきい値の `MIN_WORK`（反射 × パラメータ）は別の値が要る可能性、(3) EXTI の `extinction.compute` と SWAT の `swat_gradient` が子の中で状態を変えないこと（変えるなら、親に戻らないので結果が違う）。試験は `not-plain` の試験（EXTI）を、fork のときの値の一致に替える。
- **子の中の例外が `-t` で変わらないこと**: 双晶と Debye-Waller 補正の経路は、子の中で例外が出うる（`linearise`、`correction.differences`）。レビューの直し（1.5）で、子の中の例外は親が直列でやり直して本当の例外を上げるので、` ** ValueError: … **` の行は `-t1` と同じになる。P-4b では、それらの経路で例外が出る入力を `-t1` と `-t8` で比べ、行が同じことを確かめる。
- **EXTI の試験**: 今の `not-plain` の試験（EXTI。W = 4 と W = 1 のどちらも直列でビットまで同じ）は、EXTI を fork に載せたら、fork の値の一致（直列と相対 1e-13）に替える。SWAT・双晶・Debye-Waller 補正の試験も同じ形で足す。
- 大きさ: 小（`plain` の条件の変更と、それぞれの経路の fork の値の一致の試験、40 入力の比べ）。

## spec の文案（オーケストレーター用）

**§3 の `-t` の記述（109 行あたり）に足す文**:

> 正規行列を組む反射のブロックは、POSIX（macOS と Linux）では `-t` の値の数の fork したプロセスに分ける（`-t` なしはコア数。W はブロックの数とメモリで下げる。D-128、`findings/fork-normal.md`）。子の BLAS は 1 スレッドで、親の BLAS と smtbx のスレッド数は今のまま。Windows、`-t1`、小さい入力（反射 × パラメータが 30 万未満、またはブロックが 2 つ未満）、メモリが物理メモリの 1/2 に収まらない入力、BLAS のスレッド数を 1 にできない環境、Debye-Waller 補正・SWAT・EXTI・双晶の入力（step P-4a の時点）は、今までと同じ直列で、ビットまで同じ結果になる。分けたときは和の結びつきが変わるので、結果の最後の桁が W で変わる（今の `-t` の違いと同じ種類。.lst の符号付きの 0 と収束後の名指し）。

**§12「速度」に足す 1〜2 文**:

> **step P-4a（2026-11-28、`findings/fork-normal.md`）**: P-0 の案 2（D-128）を plain の経路に入れた（`src/takanawa/fork_blocks.py`）。2506278 は `-t8` で 120.5 → 73.5 秒、`-t4` で 122.1 → 86.2 秒、`-t` なし（W = 8）で 119.8 → 74.2 秒（shelxl の 61.8 秒に対して 1.95 倍 → 1.19 倍）、`-t1` は直列で 239.9 → 240.6 秒。2023249 は `-t8` で 4.89 → 3.67 秒。小さい入力は直列のまま（2243923 は m の 0.98〜1.02 倍）。.res・.fcf は 7 入力（`-t1`・`-t4`・`-t8`、`-t` なし）と保存した 40 入力（`-t1`・`-t8`）の全部で 0 行の違い、.lst の違いは受け付けた種類だけ（符号付きの 0、収束後の名指し）。ピークのメモリは `-t8` で、親が +256 MiB、ワーカー 8 つで約 1 GiB（物理メモリの 1/2 に収まる W に下げる）。EXTI・SWAT・双晶・Debye-Waller 補正の経路は P-4b。

**D-128 に足す 1〜2 文**:

> 製品に入れた（step P-4a、2026-11-28、plain の経路。しきい値は反射 × パラメータ 30 万、メモリの上限は物理メモリの 1/2、子の BLAS が 1 スレッドにできない環境は直列）。`.lst` の `Running N threads` の行と `Memory required`（親の最大常駐メモリ）は変えていない。

**`Memory required` の案**（変えるなら持ち主の了承が要る。この step では変えていない）: 上の「`-t`、`.lst` の行、`Memory required`」の (a)（今のまま、親だけ）をおすすめする。shelxl の行は shelxl の確保量で、takanawa の値は「このプロセスの測れる最大常駐メモリ」（D-89）と決めてあり、子は別のプロセスで一時的。子を足す形（(b)、(c)）は、共有メモリのページを二重に数えるか、macOS 以外で測れない。`-t8` の 2506278 で親の値は 1091 → 1347 MiB に増える。


## P-4b（EXTI・SWAT・双晶・Debye-Waller 補正の経路、2026-11-29）

ブランチ `perf/p4b-fork-paths`（main a5e125b9 から。main は P-4a を含む）、作業用の出力は `out/p4b/`（git の外）。持ち主の決定（spec D-128、issue takanawa_private#8 の後半）: step P-4a では plain の経路だけだった fork を、今まで直列だった経路（Debye-Waller 補正 `correction`、SWAT、EXTI、merohedral の双晶）にも広げる。HKLF 5 の双晶は範囲の外（下の「調べ」の最後）。**.res・.fcf は変えない**（D-128 が受け付けているのは .lst の印字の揺れだけ）。

### 要約（P-4b）

- **4 つの経路を全部 fork に載せた。直列のまま残した経路は無い。** 下の「調べ」で、`accumulate` の中で使う物が子の中で何も書き換えず、ブロックをまたぐ状態も無いことを読んで確かめた。`normal_eqns.py` の `plain` の条件と、`fork_blocks.py` の `plain` の引数・`not-plain` の理由は消した。計算の中身（ブロックの区間、和の順、共有メモリの形）は P-4a と同じ。
- **`MIN_WORK`（反射 × パラメータ 30 万）は経路ごとに変えなかった。** 同じ入力・同じブロックの数で `fork_blocks.blocks` 1 回の直列と fork を測ると、損得の境（fork / 直列 = 1）は経路で違い、双晶が低い（下の表）。ただし 30 万の手前（ブロックが 2 つ以上で、パラメータが 146 より少ない入力）で fork しない損は、12〜15 万の入力で測ると 1 回あたり双晶で 7〜14 ms、Debye-Waller 補正で 5〜8 ms、EXTI・SWAT で 1〜4 ms で、1 回の run の組み立ては 5〜20 回。30 万のすぐ手前（20〜30 万）は測っていないが、12〜15 万と 60 万の点を結ぶと双晶で 1 回あたり 12〜20 ms、run あたり 0.5 秒未満と見込む（見込み、測っていない）。1 つの数のままにする。
- **L1・L4**（P-4a のレビューの低い指摘）: `put_back` は戻すのが成功するまで回す。元の SIGTERM が `SIG_IGN` なら、fork の間も子も無視のまま。元が Python の呼べる handler なら、SIGINT・SIGTERM とも**受けたあとにその handler を呼ぶ**形にした（CLI の既定では今までと同じ `KeyboardInterrupt`・`SystemExit(143)`）。
- **出力**（main の同じ `-t` と比べた。main は plain だけ fork する P-4a）: 経路ごとの 19 入力（EXTI 3、SWAT 1、双晶 7、Debye-Waller 補正 8）× `-t1`・`-t4`・`-t8` と、大きい入力 `2506278_dw`（`-t1`・`-t8`）で、**.res・.fcf は全部 0 行の違い**。`-t1` は全部 0 行。.lst の違いは 3 入力の `-t4`・`-t8` の符号付きの 0（`sign0`）だけ。保存した 40 入力は、`-t1`・`-t8` とも**main と違う入力が 0**（fork を通ったのは 19 入力。P-4a は 17 で、`not-plain` だった `exti`・`swat` が加わった。`twin2` は 1 ブロックなので `few-blocks`）。
- **速さ**（静かな機械、M1 8 コア）: `-t8` の run の wall は、EXTI 2023082 で 4.22 → **3.19 秒**（−24%）、双晶 2023082 で 5.36 → **3.48 秒**（−35%）、2023600 で 2.94 → 2.06 秒、2023464 で 2.19 → 1.60 秒（−27〜30%）、Debye-Waller 補正 2506278（89240 反射、P = 2441）で 91.9 → **76.3 秒**（−17%。補正の組み立ては 11 回のうち 3 回）。SWAT は入力が小さく（3354 反射）、`-t8` で 1.16 → 1.15 秒（変わらない）。`-t1` は全部変わらない。組み立て 1 回だけでは、反射 7772 × P = 571、W = 4 で、直列 → fork が plain 145 → 66 ms、EXTI 162 → 71、SWAT 165 → 68、双晶 281 → 106、Debye-Waller 補正 219 → 85 ms。
- **実行ファイル**（PyInstaller）で、4 つの経路の入力を `-t4` で回し、env 版と 0 行の違い、標準エラーは空（双晶の入力では子が 41 個見えた = 13 回 × 3 + 起動の子 2）。
- **試験**: 単体 **3636 passed、0 skipped**（P-4a は 3600）、`test_fork_blocks.py` は 93 本（57 本から +36。変えた試験は下）。既定の全体 **5590 passed、4 failed、20 skipped**（4 failed は裏の実行で SIGINT が無視だったための試験の前提の崩れで、試験の前処理を直して解決。製品の誤りではない）、slow **592 passed、0 failed**（詳しくは下の「試験」）。Actions は ubuntu **3736 passed / 1876 skipped**、windows **3645 / 1967**（main の run 46164900157 は 3700 / 1876 と 3645 / 1931。ubuntu で fork の試験は skip されずに回った）。
- 持ち主に決めてほしいことは、この step で増えていない（`Memory required`、container のコア数は P-4a のまま）。

### 調べ: 各経路が子の中で状態を変えないか

fork した子は、親のメモリの写しの上で `accumulate(starts, normal)` を動かし、`normal`（共有メモリの自分の部分）と戻り値の和だけを親に返す。子の中で書き換えた物は親に戻らない。そこで、`accumulate` が使う物のうち、書き換えるもの、前のブロックの結果を次のブロックが使うものを、コードを読んで確かめた。

| 経路で使う物 | 読んだ所 | 子の中で書き換えるか |
|---|---|---|
| `ls.one_h_linearisation.linearise(h)`（全経路。smtbx の C++ `f_calc_modulus_squared`） | `smtbx/structure_factors/direct/standard_xray.h` の `compute`: 呼ぶたびに `f_calc = 0`、`grad_f_calc` のカーソルを先頭に戻し、全原子を足し直す | 書くのは自分の結果（`f_calc`、`observable`、`grad_observable` など）だけで、次の呼び出しが全部上書きする。ブロックをまたぐ状態は無い。`data_normal_equations` のあと、`ls.one_h_linearisation` を読む所は無い（`grep`。smtbx 自身の目的関数の組み立ては `build_up(objective_only=True)` で、`data_normal_equations` の前に済む）。P-4a の plain の経路と同じ |
| Debye-Waller 補正 `correction.differences(indices[start:end], derivatives=True)`（`dwcut.py`） | `Correction.differences`、`atom`、`_reflection_data` | **何も書かない**。`self.xs`、`self.held`、`self.reference`、`self.slices`、`self.operations` は読むだけで、反射ごとの形factor の辞書 `factors` と `_data` は呼び出しの中の局所変数。ブロックごとに独立 |
| EXTI `extinction.compute(h, intensity, True)`（cctbx の `shelx_extinction_correction`） | `cctbx/xray/extinction.h` | `compute` は `const`（`value`、`wavelength`、`u_cell` を読むだけ）。`grad`、`grad_index` は読むだけ |
| SWAT `swat_gradient(swat, ls.swat_state, index, intensity, gradient)` | `normal_eqns.py`、`swat.py` | `ls.swat_state`（`_swat_objective` が親で 1 回作った `(a, d_g, d_u, raw)` の配列）と `swat.grad_indices`（`p.index` の読み取り）を読むだけ。`gradient *= ...` は、その反射の `grad`（`jac * ...` が作る新しい `flex.double`）への書き込み |
| merohedral 双晶 `observations.merohedral_components` の `value`、`grad`、`grad_index`、`twin_law.num()`、成分ごとの `linearisation.linearise(transformed)` | `normal_eqns.py`、`cctbx/xray/twin_component.h` | 成分は読むだけ。成分の `linearise` は主反射の値を書き換えるが、主反射の値（`intensity`、`mixed_intensity`、`grad`）はその前に別の変数へ取ってあり、その反射のあと（次の反射の `linearise` が全部上書き）にも、EXTI の枝（`correction is None` のとき `mixed_intensity` を使う。補正と双晶の組は `_refuse_unsupported_corrections` が止める）にも古い状態は残らない |
| 入力の配列（`indices`、`fo`、`fc`、`weights`、`jac`、`ls.scale_factor()`） | `data_normal_equations` | 読むだけ（`jac * grad` は新しい物を返す） |

- ブロックをまたぐ状態は、**ブロックの中の和（`yo_grad`、`yc_grad`、`yc2`、`yoyc`）だけ**で、P-4a で区間（run）ごとに作って親が足す形にしてある（和の結びつきの違いで最後の桁が W で変わる）。どの経路にも、前のブロックの結果を次のブロックが使うものは無い。
- メモリの式（`memory_needed`）は変えていない。経路が子の中で足す配列は、`differences` の（ブロック × 保持した原子の列）の複素数配列だけで（ブロック 2048 × 数十列 × 16 バイトで 1 MiB 未満）、設計行列のブロック（2048 × P × 8 バイト）に比べて小さい。
- **HKLF 5 の双晶**（`observations.twin_fractions`）は、今 `data_normal_equations` に入らない。`_refuse_unsupported_corrections` が `NotImplementedError("twin components: ...")` で、ブロックを作る前に止める（単体試験 `test_hklf_5_twin_fractions_do_not_reach_the_blocks`: `fork_blocks.COUNTS` と `LAST` が空のまま）。コマンドは HKLF 5 を受け付けない（policy が `BASF` と `TWIN` の組と、反転の双晶だけを通す）。

### 載せた経路と残した経路

- **載せた**: Debye-Waller 補正、SWAT、EXTI、merohedral の双晶（反転の双晶 = コマンドが受け付ける形、と、成分が 2 つの一般の双晶 = 単体試験だけ）。EXTI と Debye-Waller 補正、EXTI と双晶の組み合わせ（今のコードが通る組）も。
- **残した**: 無い。
- `fork_blocks.plan(reflections, parameters, blocks, block_size, requested=None)`、`blocks(work, n, starts, reflections, block_size)`（`plain` の引数を消した）。直列の理由は `no-fork`、`one-worker`、`few-blocks`、`small`、`memory`、`blas`、`fork`、`failed`（`not-plain` は無い）。`probe_fork_threshold.py` の `blocks` の包みも直した。

### `MIN_WORK`（経路ごとに変えるか）

`probe_fork_threshold.py`（`FORK_BLOCK_SIZE` で `normal_eqns.BLOCK_SIZE` を変え、2 ブロック・3 ブロック・4 ブロックにする。`-t8`、W = ブロックの数）で、`fork_blocks.blocks` 1 回の時間（反射ごとの行、積、fork の全部）を、同じ入力の直列と fork（`MIN_WORK = 0`）で 2 回ずつ測り、経路で分けて平均した（入力は COD の 2023244、2022948、2023081、2023450 に、`probe_fork_inputs.py` で EXTI、SWAT、TWIN と BASF、XNPD と負の U33 を足した物と、足さない物（plain））。直列 / fork の ms（括弧は fork / 直列）。SWAT は 1 回目の組み立て 1 回だけ（SWAT の g が範囲を出て、1 サイクルで止まる入力）。Debye-Waller 補正は 1 回目の 1 回だけ。

| 入力（反射、P）、ブロック | 反射 × P | plain | EXTI | SWAT | 双晶（反転） | Debye-Waller 補正 |
|---|---:|---|---|---|---|---|
| 2023244（745、54）、2 | 4.0 万 | 5.9 / 8.5（1.44） | 7.4 / 11.5（1.55） | 7.3 / 11.9（1.62） | 13.9 / 14.6（1.05） | |
| 2022948（1411、87〜89）、2 | 12.3〜12.6 万 | 12.9 / 14.6（1.13） | 16.0 / 14.8（0.92） | 16.4 / 14.8（0.90） | 30.5 / 23.8（0.78） | 26.0 / 21.3（0.82） |
| 2022948、3 | 12.3〜12.6 万 | 13.7 / 12.3（0.90） | 16.5 / 12.7（0.77） | 16.4 / 12.5（0.77） | 30.8 / 18.5（0.60） | 27.2 / 18.9（0.69） |
| 2023081（1567、97〜99）、2 | 15.2〜15.5 万 | 12.3 / 14.7（1.20） | 15.6 / 14.7（0.95） | 15.8 / 15.3（0.97） | 29.2 / 21.6（0.74） | |
| 2023081、4 | 15.2〜15.5 万 | 13.0 / 13.0（1.00） | 16.4 / 13.1（0.80） | 16.8 / 13.6（0.81） | 30.3 / 16.0（0.53） | |
| 2023450（2752、217〜219）、2 | 60 万 | 25.2 / 21.0（0.83） | 31.2 / 24.1（0.77） | 31.5 / 24.5（0.78） | 60.4 / 39.2（0.65） | |
| 2023450、4 | 60 万 | 26.1 / 16.4（0.63） | 32.7 / 19.4（0.59） | 32.1 / 19.8（0.61） | 59.0 / 25.3（0.43） | |
| 2023082（7772、570）、4 | 440 万 | 145 / 66（0.46） | 162 / 71（0.44） | 165 / 68（0.41） | 281 / 106（0.38） | 219 / 85（0.39） |

- fork が勝つ境（2 ブロック、W = 2。ブロックが増える（W が増える）と境は下がる）の反射 × P は、plain がおよそ 20〜30 万（15 万で 1.20、60 万で 0.83。P-4a の測りの 30 万）、EXTI・SWAT・Debye-Waller 補正が 10 万前後（4 万で 1.5〜1.6、12 万で 0.8〜0.9）、双晶が 4〜5 万（4 万で 1.05、12 万で 0.78）。直列の 1 回の時間が plain の何倍かが、境の下がり方: EXTI・SWAT が 1.25 倍（反射ごとの `extinction.compute`、`swat_gradient`）、Debye-Waller 補正が 1.5〜2 倍（ブロックごとの `differences` の numpy）、双晶が 1.9〜2.4 倍（成分 1 つの `linearise`）。
- **30 万のままにする**: 30 万より下（ブロックが 2 つ以上で、パラメータが 146 より少ない入力）で fork しないことの損は、1 回あたり、双晶が 12〜15 万で 7〜14 ms（2〜4 ブロック）、Debye-Waller 補正が 5〜8 ms、EXTI・SWAT が 1〜4 ms、plain は損が無い（2 ブロックでは fork の方が遅い）。組み立ては 1 回の run で 5〜20 回、そのような入力の run は 1〜2 秒なので、12〜15 万の入力では双晶で 0.1〜0.3 秒、ほかは 0.1 秒前後（30 万のすぐ手前では、双晶で run あたり 0.5 秒未満と見込む。測っていない）。経路ごとの値を足すと、`plan` の引数と試験が増え、得は run の 5% 程度に収まる。1 つの数のままにする。30 万より下を足したくなったら、双晶の係数（1 + 成分の数。反射 × P × 係数 ≥ 30 万）を `plan` に渡す形が自然。

### L1・L4（`fork_blocks.py`）

- **L1**: `_Handlers.put_back` の `for _ in range(4)` をやめ、`while True` で、`signal.signal` が例外を上げなくなるまで回す。例外を上げた呼び出しは保留のシグナルを 1 つ使い切るので、輪は終わる（回数の上限があると、シグナルが続いたとき handler が元に戻らないまま残る）。例外は最初の 1 つを覚えて、全部の handler を戻してから上げ直す（今まで通り）。試験: 戻す呼び出しが 6 回続けて例外を上げても、handler が両方戻り、例外が上がる（SIGINT・SIGTERM。4 回の上限の版では落ちる。main の `src` に当てて確かめた）。
- **L4（1）元の SIGTERM（と SIGINT）が `SIG_IGN`**: 親は handler を替えない（`note()` が `SIG_IGN` の信号を飛ばし、`release`・`put_back` も触らない）ので、fork の間もワーカーを待つ間も無視のまま。子は SIGINT を無視、SIGTERM は親が無視しているなら無視のまま（それ以外は今まで通り `SIG_DFL`）。試験: 親の SIGTERM を無視にして `compute` を回すと、fork の輪の中も `SIG_IGN`、ワーカーの SIGTERM も SIG_IGN、ワーカーの動いている間に SIGTERM を送っても止まらない。
- **L4（2）元が Python の呼べる handler**: **「受けたあとにその handler を呼ぶ」形にした**（今のまま `KeyboardInterrupt`・`SystemExit(143)` にする案はやめた）。fork の輪の間は今まで通り「覚えるだけ」で、全部の pid が一覧に入ってから `raise_noted` がその handler を `handler(signum, frame)` で呼ぶ。ワーカーを待つ間は、元の handler をそのまま立て直す（`release`。SIGTERM が `SIG_DFL` のときだけ `SystemExit(143)` の handler）。handler が例外を上げれば、その例外（自分の例外でも）が上がり、ワーカーは全部殺して回収する（今まで通り）。handler が上げずに戻れば、仕事は続き、結果が返る。理由: `takanawa.cli` の既定（SIGINT = `default_int_handler`、SIGTERM = `SIG_DFL`）では、今までと同じ例外が同じ所で上がる（`default_int_handler` を呼ぶと `KeyboardInterrupt`）。takanawa を別の Python から呼ぶとき（`job.run`）の自分の handler の意味（終了の旗を立てる、独自の例外を上げるなど）を、fork の間だけ変えない方が、驚きが少ない。試験: 自分の handler が `Stop` を上げる（待つ間と fork の輪の間の 2 通り × SIGINT・SIGTERM）と `Stop` が上がり、ワーカーが全部回収されて handler が元に戻る。上げずに戻る handler では、結果が返って handler が 1 回呼ばれる。
- 変えない: 親が SIGINT・SIGTERM を fork の間だけ別の関数に替えること、`pthread_sigmask`、殺して回収する順（P-4a と同じ）。

### 比べ

main は `~/claude/takanawa/src`（a5e125b9。P-4a の plain の fork を含む）、ブランチは worktree の `src`。同じ `-t` の main と比べた（`probe_speed_run.py` と `probe_fork_cmp.py`、`probe_fork_b40.py`。数は `-` と `+` の合計で、本数はその半分）。種類は P-4a と同じ（`sign0` 符号付きの 0、`maxname` 収束後の名指し、`period` 周期の同じ点）。

**入力**（`scripts/dev/probe_fork_inputs.py` が作る。git の外の `out/p4b/in/`）: COD の CIF（`tests/data/cod`。EXTI・TWIN・BASF は落とす）か、7 入力（`out/p0/in`。読むだけ）に、次の命令を `WGHT` の前に足した。
- **EXTI**: `EXTI 0.002`。
- **SWAT**: `SWAT 0.2 3.0`。コマンドが通して、g と U が範囲を出ずに回り切ったのは、COD 1567881 だけだった（保存した 40 入力の `swat` は別）。COD の 22 構造に足した中で、15 構造は g・U が 1〜4 サイクルで範囲を出る・定まらないとして止まり（`SWAT: g would become ...`）、5 構造は policy（FMAP、AFIX との組）が、1 構造は別の理由（PART の riding U）で止めた。7 入力に足した物も、1571068 は g が範囲を出て止まり、2023249・2243787・2244034・2506278 は policy が止めた。
- **TWIN**: `TWIN`、`BASF 0.3`、`MERG 2`（反転の双晶。中心対称でない COD の 7 構造。7 入力に足した物は、1571068（AFIX 163）、2243787（AFIX 3）、2244034（AFIX 13 と 147）、2506278（AFIX 6・7 ほか）を policy が止めた）。
- **Debye-Waller 補正**: `XNPD -0.3` と、第 1 の SFAC の型（炭素）の異方性原子で U11 + U22 が最大のものの U33 を -0.04（calculation floor の下）にして、原子を保持する（`_held`）。XNPD で保持が続くが、数サイクルで原子の U は floor の上に戻るので、補正の組み立ては run の 1〜4 回（`probe_fork_run.py` の `fork_info.json` の `paths`）。7 入力から作った物が 5（1571068、2243787、2244034、2023249、2506278）、COD から 4（2023082、2023464、2022851、2023600）。
- EXTI は 7 入力のうち 1571068 だけが policy を通った（ほかは AFIX 3・13 と 33・93、FMAP、自由変数の組で止まった）。COD から 2 つ（2023464、2023082）。
- 入力の条件（反射 × P ≥ 30 万、ブロック 2 つ以上）は全部満たす（W = 2〜5。`fork_info.json` の `forked`。`-t1` は `one-worker`）。

| 入力（反射、P、ブロック） | 経路の組み立て（`-t8`） | `-t1` | `-t4` | `-t8` |
|---|---|---|---|---|
| 1571068_exti（5028、326、3） | exti 5 | 0 行 | .lst 3 本（6 行。sign0 3） | .lst 1 本（2 行。sign0 1） |
| 2023464_exti（8763、175、5） | exti 5 | 0 行 | 0 行 | 0 行 |
| 2023082_exti（7772、571、4） | exti 11 | 0 行 | 0 行 | 0 行 |
| 1567881_swat（3354、172、2） | swat 5 | 0 行 | 0 行 | 0 行 |
| 2023464_twin（8763、175、5） | twin 5 | 0 行 | 0 行 | 0 行 |
| 2022831_twin（3869、361、2） | twin 5 | 0 行 | 0 行 | 0 行 |
| 2244206_twin（3786、221、2） | twin 11 | 0 行 | .lst 1 本（2 行。sign0 1） | 0 行 |
| 2023600_twin（5347、282、3） | twin 13 | 0 行 | 0 行 | 0 行 |
| 2023082_twin（7772、571、4） | twin 11 | 0 行 | 0 行 | 0 行 |
| 2022851_twin（5874、271、3） | twin 5 | 0 行 | 0 行 | 0 行 |
| 2023450_twin（2752、218、2） | twin 11 | 0 行 | 0 行 | 0 行 |
| 1571068_dw（5028、325、3） | dw 1、plain 4 | 0 行 | .lst 5 本（10 行。sign0 5） | 0 行 |
| 2243787_dw（6797、279、4） | dw 2、plain 4 | 0 行 | 0 行 | 0 行 |
| 2244034_dw（4420、343、3） | dw 1、plain 20 | 0 行 | 0 行 | 0 行 |
| 2023249_dw（7726、514、4） | dw 1、plain 20 | 0 行 | 0 行 | 0 行 |
| 2023082_dw（7772、570、4） | dw 1、plain 10 | 0 行 | 0 行 | 0 行 |
| 2023464_dw（8763、174、5） | dw 4、plain 1 | 0 行 | 0 行 | 0 行 |
| 2022851_dw（5874、270、3） | dw 2、plain 3 | 0 行 | 0 行 | 0 行 |
| 2023600_dw（5347、281、3） | dw 2、plain 11 | 0 行 | 0 行 | 0 行 |
| 2506278_dw（89240、2441、44。W = 8） | dw 3、plain 8 | 0 行 | | 0 行 |

- **.res と .fcf は 19 入力 × 3 + 2 の全部で 0 行**、`-t1` も全部 0 行。.lst の違いは 3 入力（`1571068_exti`、`2244206_twin`、`1571068_dw`）の `-t4`・`-t8` の `sign0` だけで、受け付けた種類の外（`other`）は 0 本。標準出力の違いも 0。
- 入力 `2022851_twin` は、**main の `-t1` と `-t8`（と `-t4`）の間で .fcf が 1 行違う**（種類 `other`。位相の列が `360.0` と `0.0`、同じ角の印字の違い。今の main の `-t` の違いで、fork の `-t8` は main の `-t8` と 0 行）。この step の差ではなく、記録だけ。
- **保存した 40 入力**（`probe_fork_b40.py`。`-t1`・`-t8`）: main と違う入力は **0**（P-4a と同じ）。fork を通った入力 19（`exti` 3 回、`swat` 2 回の組み立てが増えた）、`few-blocks` 4（`twin2` が加わった。反射 351 で 1 ブロック）、`small` 5、組み立て無し 12。`-t1` は 28 入力が `one-worker`、12 が組み立て無し。main の `-t8` と `-t1` の間（今の `-t` の違い）は npd の 1 本（符号付きの 0）で、P-4a と同じ。`stderr` は全部空。

### 速さ

静かな機械（Apple M1、`probe_speed_run.py --wait-quiet 10`、1 本ずつ。ほかの重い処理を並べていない）。wall の中央値（秒）、`-t1` は直列なので main と同じ。小さい入力は 3 回（m と f を交互に）、`2506278_dw` は 1 回。m は main の `src`（a5e125b9）、f はブランチ。`other` は測る直前のほかのプロセスの最大 %CPU（上の入力の run は `other` が 10% 未満。macOS の `mediaanalysisd` が 120% ほど動いていた間に回した入力（`2023600_twin`、`2023464_twin`、`2023249_dw`、`2023082_dw`）は、静かになってから回し直した（`other` 最大 9.7%）。最初の測りの値も同じ（3% 以内））。

| 経路 | 入力（反射、P、ブロック） | `-t1`（m / f） | `-t8`（m / f） |
|---|---|---|---|
| EXTI | 2023082_exti（7772、571、4） | 5.03 / 5.04 | 4.22 / **3.19**（−24%） |
| EXTI | 1571068_exti（5028、326、3） | 2.00 / 2.00 | 1.74 / 1.57（−10%） |
| SWAT | 1567881_swat（3354、172、2） | 1.22 / 1.28 | 1.16 / 1.15（−1%） |
| 双晶 | 2023082_twin（7772、571、4） | 6.68 / 6.72 | 5.36 / **3.48**（−35%） |
| 双晶 | 2023600_twin（5347、282、3） | 3.35 / 3.34 | 2.94 / 2.06（−30%） |
| 双晶 | 2023464_twin（8763、175、5） | 2.50 / 2.50 | 2.19 / 1.60（−27%） |
| Debye-Waller 補正 | 2023249_dw（7726、514、4） | 6.07 / 6.08 | 3.86 / 3.75（−3%） |
| Debye-Waller 補正 | 2023082_dw（7772、570、4） | 4.77 / 4.77 | 3.18 / 3.05（−4%） |
| Debye-Waller 補正 | 2506278_dw（89240、2441、44。W = 8。1 回） | 249.7 / 248.9 | 91.9 / **76.3**（−17%） |
| （参考）plain | 2506278（P-4a と同じ入力。1 回） | | 72.8 / 73.2 |

- **Debye-Waller 補正は run の中の少ない組み立てにしか付かない**（`dw` の回数は表の「経路の組み立て」）。2023082_dw は 11 回のうち 1 回で、その 1 回が 219 → 85 ms（−0.13 秒）。2506278_dw は 11 回のうち 3 回で、1 回あたり約 5 秒の差（91.9 → 76.3 秒）。2506278 の plain は main が P-4a の fork で既に 72.8 秒で、Debye-Waller 補正の 3 回の直列の組み立ての分（+19 秒）が、ブランチでは +3.5 秒に減った。
- 経路の組み立てが run の中で多いのは EXTI と双晶（全部の組み立てが対象）で、`-t8` の wall が 24〜35% 短くなる。SWAT は入力が小さく（run が 1.2 秒で、起動と Fourier が大半）、変わらない。SWAT の大きい入力は、コマンドが通る物が無かった（上の入力）。SWAT の 1 回の組み立ては、COD 2023082（7772 反射、P = 572。g が範囲を出て 1 サイクルで止まる入力）で 165 → 68 ms（W = 4）。
- `-t1` は main と同じ（直列）で、4 回の差も run の揺れの中（−1% 〜 +4%）。

### 実行ファイル（PyInstaller）

`packaging/takanawa.spec` を、`--distpath out/p4b/pyi/dist --workpath out/p4b/pyi/work` で env の pyinstaller に通した（38 秒、203 MB。`bin/` と `packaging/` は触っていない。終わりに `dist` と `work` を消した）。4 つの経路の入力を `-t4` で回した: `2023600_twin`、`2023082_exti`、`1567881_swat`、`2023082_dw`。

- **出力は env 版（ブランチ）の `-t4` と 0 行の違い**（.res、.lst、.fcf、標準出力。4 入力とも）。**標準エラーは空**。
- fork を通ったことは `probe_fork_frozen.py`（3 ms ごとの `ps`）で、`2023600_twin`（3 ブロック）の `-t4`: 同時に最大 3、違う pid が 41（組み立て 13 回 × 3 + 起動の子 2）、標準エラー無し。`-t1`: 違う pid 2（起動の子だけ）。

### 試験

- 単体（前台。`PYTHONPATH=src env/bin/python -m pytest -q tests/unit`、`ed4196c7`）: **3636 passed、0 skipped**（147 秒。P-4a は 3600）。SIGINT の試験も回った（前台）。
- `tests/unit/test_fork_blocks.py` は **93 本**（P-4a は 57 本）。
  - **変えた試験（3 つ）**: ③ 自動の前処理 `clean`（下の全体の 4 failed の直し）。以下、① `test_a_path_that_the_workers_do_not_carry_is_serial`（`plan(plain=False)` が `not-plain`）は、`not-plain` の理由が無くなったので消した。② `test_each_serial_condition_gives_the_bits_of_the_serial_loop` の `not-plain` の場合（EXTI の構造で W = 4 と W = 1 がどちらも直列でビットまで同じ）は、EXTI が fork に載ったので消し、下の「fork の値の一致」の試験に替えた。ほかの試験は変えていない。③ `clean`: SIGINT が `SIG_IGN` で始まったプロセス（裏の実行）では、試験の間だけ Python の `default_int_handler` にして戻す（前台では何も変わらない）。
  - 経路ごとの fork の値の一致（`test_the_forked_normal_equations_of_each_path_are_those_of_the_serial_loop`。W = 2・3 × 7 経路 = 14 本）: Debye-Waller 補正（COD 2243923 の異方性の炭素の U を -0.2 にして保持）、EXTI、SWAT、双晶（反転 = 2022948、成分が 3 つで 2 つの BASF = 2243923 の 3 回軸）、Debye-Waller 補正 + EXTI、EXTI + 双晶。直列（`-t1`）との差が、正規行列は最大値の相対 1e-13 以内、右辺は `scale_cross` の大きさの 1e-13 以内、`scale_cross` と `yc2` は 1e-13 以内（実測は 1e-15 の桁）。同じ W の 2 回が同じビット（7 本）。
  - 子の中の例外（`test_an_exception_in_a_worker_of_each_path_...`。5 本 + `job.run` の 1 本）: `correction.differences`、`extinction_gradient`、`swat_gradient` の ValueError と、双晶の `linearise` の ValueError（一定の回ごとに上げる包み）が、`-t1` と同じ型・同じメッセージで親から上がり、`COUNTS["failed"]` が 1、標準エラーは空、子が残らない。`job.run` では EXTI の入力で ` ** ValueError: … **` の行が `-t1` と `-t3` で同じ。
  - HKLF 5 の双晶が止まる（1 本）。L1（2 本）、L4（SIGTERM の `SIG_IGN` 2 本、自分の handler 6 本）。
  - 新しい試験が試験として働くことは、main の `src`（a5e125b9）に当てて確かめた: 経路の fork の一致・子の中の例外・`job.run` の行の 20 本が落ち、L1 の 2 本と L4 の 6 本も落ちる（P-4a の `put_back` と handler の形では通らない）。
- 既定の全体（`SHELXL_MEM=2g`、`ed4196c7`、nohup で裏。62 分 19 秒）: **5590 passed、4 failed、20 skipped、608 deselected、2 xfailed、5 warnings**（P-4a は 5543 passed）。警告 5 は `tests/shelxl/test_stop_read.py` の `refine.py:1573` の `RuntimeWarning`（P-4a と同じ、この step と関係のない所）。**4 failed は全部 `test_fork_blocks.py` の信号の試験**（`test_a_signal_between_the_fork_and_the_list_is_raised...[SIGTERM]`、`test_both_handlers_are_put_back_when_putting_one_back_raises[before・after-SIGINT]`、新しい `test_the_handlers_are_put_back_however_often...[SIGINT]`）で、原因は、**裏で回したプロセスは SIGINT を無視（`SIG_IGN`）で始まり、L4 の直しで親が `SIG_IGN` の信号に触らなくなった**ため、試験の前提（元の SIGINT の handler が Python の既定で、`release` や `put_back` が呼ばれる）が崩れたこと（子が `signal.signal(SIGINT, SIG_IGN)` を呼ぶ所で、試験の包みが例外を上げて `Fallback: failed` になったものもある）。製品の誤りではない。この試験ファイルの自動の前処理（`clean`）が、SIGINT が `SIG_IGN` なら試験の間だけ `default_int_handler` にして戻すよう直した（`baf05ba1`）。直した試験ファイルを同じ条件（`nohup`、SIGINT 無視）で回して **93 passed**（直す前は同じ条件で 4 failed）、前台で `tests/unit` 全体が **3636 passed**（167 秒）。全体を回し直してはいない（`src` は変わらず、ほかの 5590 passed は直す前のまま）。
- slow（`-m slow`、同じ `ed4196c7`、19 分 19 秒）: **592 passed、5616 deselected、16 xfailed、1 warning、0 failed**（P-4a は 592 passed）。警告 1 は `test_qpeaks_compare.py` の「Q peak list no longer differs ... take it out of KNOWN」で、P-4a と同じ。

### Actions（GitHub、`workflow_dispatch`）

run **46171274248**（`ed4196c7`）と **46177310537**（最後の試験の直し `baf05ba1`）を `workflow_dispatch` で回した。どちらも ubuntu・windows とも success。比べる基準は main（a5e125b9）の run 46164900157。

| run | 版 | ubuntu passed / skipped | main との差 | windows passed / skipped | main との差 |
|---|---|---|---|---|---|
| 46164900157（main） | a5e125b9 | 3700 / 1876 | | 3645 / 1931 | |
| **46171274248** | `ed4196c7` | **3736 / 1876** | **+36 passed、skip ±0** | **3645 / 1967** | **passed ±0、+36 skipped** |
| **46177310537** | `baf05ba1`（試験の前処理の直し） | **3736 / 1876** | **+36 passed、skip ±0** | **3645 / 1967** | **passed ±0、+36 skipped** |

- **ubuntu で fork の単体試験が skip されずに回った**: skip が main と同じ 1876 で、passed が新しい試験の差（93 − 57 = +36）だけ増えた。SIGINT・SIGTERM の試験も skip されていない。
- windows は `os.fork` の要る試験が skip（+36 skipped）で、passed は main と同じ 3645（`no-fork` の試験などは通る）。Windows は直列のまま。
- ubuntu の env の OpenBLAS は P-4a と同じ pthread 版（`libopenblasp`）。

### 分からなかったこと（P-4b）

- **Debye-Waller 補正が run の中で続く入力**は作れなかった（保持した U は数サイクルで floor の上に戻る。site symmetry で U が制限され、負のまま続く原子の入力は試していない）。補正の組み立ては単体試験（`differences` が毎回独立）と、1〜4 回の入力の run で確かめた。補正が続く入力でも、組み立ては毎回独立なので、値と速さは同じ形のはず。
- **SWAT の大きい入力**は、コマンドが通る物が無かった（上の「比べ」）。大きい入力の速さは、1 サイクルで止まる入力の組み立て 1 回で測った。
- 成分が 3 つ以上の双晶と、反転以外の一般の双晶は、コマンドが受け付けない（`strict` を外した開発用の道）。単体試験（W = 2・3 の値の一致）だけ。
- 双晶の経路は、反射ごとに `ls.observations.merohedral_components` を何度も呼ぶ（Boost.Python の包みを毎回作る）。1 回の run の組み立てで目立たないので、そのままにした（結果が同じで速くするだけの変更は、この step に入れない）。
- レビュー（Opus）の低い指摘で、直さずに残したもの: (1) `raise_noted` は、fork の輪の間に同じ信号が 2 回来ると元の Python の handler を 2 回呼ぶ（Python 自身は 1 回にまとめる）。(2) 元の SIGINT が `SIG_DFL` のとき、子を待つ間の SIGINT では親だけが C の既定で終わり、子は自分の区間を終えるまで残る（輪の間に来た分は `KeyboardInterrupt`）。どちらも CLI の既定（`default_int_handler`）では起きない。(3) 試験の `test_both_handlers_...` の SIGTERM の場合と 6 回の試験は、包んだ `signal.signal` が子の中の `signal.signal(SIGTERM, SIG_DFL)` にも当たり、子が FAILED になる道で `put_back` を確かめている（ワーカーが成功したあとの `put_back` の道は通っていない。包みの条件に親の pid を足せば通る）。(4) Debye-Waller 補正と SWAT の組（`_refuse_unsupported_corrections` が止めない）は単体試験にも入力にも無い。(5) `scripts/dev/probe_fork_b40.py` の `BASE` は `out/p4b/b40` に書き換えてあり、P-4a の場所では引数なしに回らない。
- 経路ごとの `MIN_WORK`（上の「`MIN_WORK`」）、container の `-t` なしのコア数、`Memory required` は P-4a の「分からなかったこと」のまま。Linux の libgomp、Intel Mac、Windows（直列のまま）は確かめていない。

## spec の文案（オーケストレーター用、P-4b）

**§3 の `-t` の記述に足してある文を、次に直す**（P-4a の文から「Debye-Waller 補正・SWAT・EXTI・双晶の入力（step P-4a の時点）」を消し、2 文目を足す）:

> 正規行列を組む反射のブロックは、POSIX（macOS と Linux）では `-t` の値の数の fork したプロセスに分ける（`-t` なしはコア数。W はブロックの数とメモリで下げる。D-128、`findings/fork-normal.md`）。Debye-Waller 補正、SWAT、EXTI、merohedral の双晶の行も同じに分ける（step P-4b。HKLF 5 の双晶は今も入力の段階で止める）。子の BLAS は 1 スレッドで、親の BLAS と smtbx のスレッド数は今のまま。Windows、`-t1`、小さい入力（反射 × パラメータが 30 万未満、またはブロックが 2 つ未満）、メモリが物理メモリの 1/2 に収まらない入力、BLAS のスレッド数を 1 にできない環境は、今までと同じ直列で、ビットまで同じ結果になる。分けたときは和の結びつきが変わるので、結果の最後の桁が W で変わる（今の `-t` の違いと同じ種類。.lst の符号付きの 0 と収束後の名指し）。

**§12「速度」に足す 1〜2 文**（step P-4a の文のあとに）:

> **step P-4b（2026-11-29、`findings/fork-normal.md`）**: Debye-Waller 補正・SWAT・EXTI・merohedral の双晶の経路も fork に載せた（直列のまま残した経路は無い。しきい値は経路ごとに変えず反射 × パラメータ 30 万）。`-t8` の wall は、EXTI（7772 反射、P = 571）で 4.22 → 3.19 秒、反転の双晶（同じ大きさ）で 5.36 → 3.48 秒、Debye-Waller 補正のある 2506278（89240 反射。補正の組み立ては 11 回のうち 3 回）で 91.9 → 76.3 秒、`-t1` は変わらない。.res・.fcf は経路ごとの 19 入力（`-t1`・`-t4`・`-t8`）と保存した 40 入力（`-t1`・`-t8`）の全部で 0 行の違い、.lst の違いは符号付きの 0 だけ。

**D-128 に足す 1 文**（P-4a の文のあとに）:

> P-4b（2026-11-29）で、Debye-Waller 補正・SWAT・EXTI・merohedral の双晶の経路も同じ形で製品に入れた（子の中で何も書き換えないことを確かめた。HKLF 5 の双晶は入力の段階で止まるので範囲の外）。しきい値は 1 つのまま。親の SIGINT・SIGTERM の handler は、元が無視なら無視のまま、Python の handler があれば fork の間も受けたあとにそれを呼ぶ。
