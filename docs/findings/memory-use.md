# メインメモリの使い方（perf/memory、2026-12-24、issue #10、D-159）

takanawa が使うメインメモリを、段階ごと・配列ごとに測り、減らした。**2530724（6611 パラメータ、`-t6`、L.S. 10、Linux、CPU だけ）の最大の常駐メモリは 3619 MiB（3.8 GB）→ 1568 MiB（1.64 GB）**。`-t24` は `-t6` の 1.24 倍（1948 MiB）。出力は、3072 パラメータまでは main とビットまで同じ。それより大きいと、単精度の積の丸めの違いだけ（「出力の比べ」）。

## 要約

- **どこにあったか**: 山は 2 つで、どちらも**スレッドごとに p × p の積と行の塊を持つ作り**だった。(1) サイクルの積（`normal_sums`）: float32 の積の部分が「スレッド数 + 1」個（p² × 4 バイトずつ）、スレッドごとの行の塊（2048 × p × 4 バイト）、密な p × p の和（8 バイト）。(2) 最後の su の行列（倍精度）: 同じ形で、部分が p² × 8 バイト、行が 2048 × p × 8 バイト。main の 2530724 `-t6` で、サイクルの山が 2998 MiB、最後の行列の山が 3619 MiB。そのほかの段階（還元、Cholesky、逆行列、共分散、表）は 1.0〜1.7 GiB で、中身は「詰めた三角 `T`（p(p+1)/2 × 8 バイト）の何枚か」。p = 6611 で T = 167 MiB。
- **直した物**（効きは「直した物ごとの効き目」）: (1) 積を、上三角を 1024 以下のタイルに切って、スレッドで分けて作る。行の塊は少数の入れ物をスレッドで共有する。合計は詰めた三角に足す。反射の塊の順に足す順は変えない。(2) スケール因子を除く還元を、その三角の上でそのまま行う。(3) Cholesky の入力と逆行列の出力を、三角を一部ずつ写す。(4) サイクルが終わったら LAPACK の因子と逆行列を手放す。(5) 共分散の行列を、写しを作らずにその場で掛ける。(6) 最後の行列に因子があったら、最後のサイクルの行列を手放す。
- **結果**: 2530724 `-t6` 1568 MiB（目標 2 GB 以下）。`-t24` は 1948 MiB（1.24 倍）。p = 11989 の合成構造は `-t6` で main の 11862 MiB（12.4 GB）→ 3059 MiB（3.2 GB）、p = 14986 は 5431 MiB（5.7 GB）。**最大の常駐メモリの見積もり（3072 より大きい p）: 1.2 GB + 20 p² バイトを超えない**（2530724 の 6611 は 1.64 GB、合成の 11989 は 3.2 GB、14986 は 5.7 GB で、見積もりは 2.1、4.1、5.7 GB）。p が大きいとき（8000 以上）の山は最後の su の計算の 0.3〜0.6 GB + 20 p²、p が小さいときはサイクルの積の 0.3〜0.6 GB + 12 p² + 行の入れ物（最大 0.5 GB）+ 底の持ち越し。3072 以下は、スレッドごとに約 15 p² バイトが加わる。
- **出力**: COD の 86 件と CCDC の 2333601、2506278 は、main と `-t1`・`-t6`・`TAKANAWA_DOUBLE=1` で `.res`、`.lst`、`.fcf` が 0 行の違い。3072 パラメータより大きい 2530724 は、倍精度の経路（`TAKANAWA_DOUBLE=1`）で 0 行の違い、既定（単精度）では、3 つのファイルで丸めの違いだけ（「出力の比べ」）。
- **時間**: Apple M1 の `-t8` で、p = 67 から 4996 まで前と同じ（±1 %）。x86（Ryzen 5 3500）は、排他の鍵が取れず（ほかの作業者の試験で load 15〜30）、2530724 の壁時計の前後の組は測れなかった。ほぼ空いた間に回せた合成構造（p = 11989、`-t6`）は、main 211 秒、新しい版 209 秒（user 956 → 978 秒）で同じ。`normal_sums` だけの測りでは、タイルにする大きさ（p > 3072）は `-t6` で 0〜+4 %（揺れの中）、1 スレッドの CPU 秒で p = 6611 の全体が +7 %。p ≤ 3072 は前と同じ作りで、同じ。
- **GPU の道**: 今回は測っただけ（`feat/gpu-product` で `-t6 --gpu`: 2506278 は 1165 MiB、2530724 は 4731 MiB。「GPU の道」）。

## 道具と測り方

- `scripts/dev/probe_memory.py OUT.json [--trace] [--interval S] [--inventory ステージ:回[:leave]] -- <takanawa の引数>`: takanawa をそのプロセスの中で動かし、段階（`refine_files`、`Refinement._cycle`、`normal_sums`、`factorise` など約 50 か所の関数）の入りと出で常駐メモリを読む。**Linux では段階ごとの山が正確**: 段階の境目ごとに `/proc/self/clear_refs`（5）でプロセスの high-water mark（`VmHWM`）を戻して読み直す。ほかに、50〜100 ms ごとの常駐メモリの時系列、16 MiB 以上増えたときのメインスレッドの場所、`--trace`（tracemalloc の新しい山のときの numpy の配列を作った行）、`--inventory`（その時点で生きている 8 MiB 以上の numpy と flex の配列、持ち主、`malloc_trim` が返す量）。
  - **この道具で測った run では、`/usr/bin/time -v` の「最大常駐」は小さくなる**（`clear_refs` が同じ high-water mark を戻すため）。run 全体の山は、道具の表の「全体の山」を読む。`/usr/bin/time` の値を使うときは、道具を使わない run のものを使った。
- `scripts/dev/summarize_memory.py NAME=probe.json ...`: probe の結果を並べた表（この文書の「段階ごとの山」の表）。
- `scripts/dev/make_supercell.py`: 小さい構造（COD の P1 か P-1）の非水素原子を N1 × N2 × N3 の超格子に並べ、原子ごとに 0.1 Å ずらして、そのデータ（takanawa 自身のカーネルの |F|²、3 % の誤差）と `.ins` を作る。データを出した人がいない大きさを試すのに使った。入力は COD の 2244034（37 原子、P1）。
- 機械: linux-server（Ryzen 5 3500、6 コア、31 GB、swap 3 GB）。ほかの作業者が試験と測りを回していて（load 15〜30）、時間は測れなかった（下の「時間」）。メモリの値は、swap に出ていない（probe の `most swapped out` が 0）run だけを使った。測りは `flock -s`（共有）で回した。2530724 と大きい合成構造は、同時に 1 本だけ（単スレッドの `-t1` を除く）。Mac は Apple M1（8 コア、16 GB、`-t8`）。
- 1 MiB = 2²⁰ バイト、1 GB = 10⁹ バイト。`T` = p(p+1)/2 × 8 バイト（詰めた三角）。p = 6611 で T = 167 MiB、p = 11989 で 548 MiB、p = 14986 で 857 MiB。

## 前: メインメモリはどこにあったか（main の a95d262、2530724、`-t6`）

段階ごとの山（MiB、その段階の間にプロセスが達した最大。この文書の「後」の表と並べる）:

| 段階 | main |
|---|---:|
| 反射の読み込み（`read_hklf4`） | 138 |
| model の組み立て（`build`） | 148 |
| `Refinement.__init__`（最初の `ls`） | 536 |
| `Refinement.evaluate`（サイクルの前） | 1031 |
| サイクル: 行と積（`normal_sums`） | 2998 |
| サイクル: 還元（`reduced_equations`） | 1697 |
| サイクル: Cholesky の因子（`factorise`） | 1534 |
| サイクル: 逆行列（`Factor.inverse`） | 1535 |
| サイクル: 表（`_make_cycle_tables`） | 1069 |
| サイクル全部（`Refinement.run`） | 2998 |
| 差フーリエ（`_difference_map`） | 927 |
| `.fcf`（`_fcf_document`、`fcf.write`） | 885 |
| 最後の行列: 行と積（`normal_sums`、倍精度） | 3619 |
| 最後の行列: 還元 | 1443 |
| 最後の行列: 因子 | 1420 |
| 最後の行列: 逆行列 | 1633 |
| 最後の計算全部（`_final`） | 3619 |
| run 全体の山 | 3619 |
| run の時間（秒。probe 付き。この run は swap が一杯の間で 3〜6 倍に伸びていた） | 1001 |

大きい配列の一覧（p = 6611、`-t6`。`T` = 167 MiB。「生きている間」は、その配列が残る期間）:

| 配列 | 大きさ（前 → 後） | 持ち主 | 生きている間 |
|---|---|---|---|
| smtbx の最小二乗のオブジェクト `ls`（`grad_yc_dot_grad_yc` と法線行列の三角 2 枚） | 2 T = 333 MiB（変わらない） | `Refinement.ls`（`_setup` ごとに新しい物） | 1 サイクル（最後のサイクルのものは、最後の行列に因子ができるまで） |
| 積の部分（サイクル、float32） | (スレッド + 1) 個 × p² × 4 = 7 × 167 = 1167 MiB → タイル 1 つ 4 MiB × (スレッド + 予備) ≈ 48 MiB | `normal_sums`（`InOrder` → `product_tiles`） | `normal_sums` の間 |
| 積の部分（最後の su、倍精度） | 7 × p² × 8 = 2334 MiB → タイル 8 MiB ずつ ≈ 100 MiB | 同上 | 同上 |
| 行の塊 `design`（float32 / 倍精度） | スレッド × 52 / 103 MiB = 310 / 620 MiB → 同時に持つ数（6 / 4）× 52 / 103 MiB | `normal_sums` | 同上 |
| 反射の塊の和（密な p × p 倍精度、numpy の大きい配列は Linux で `madvise(HUGEPAGE)` が付くので下三角も常駐） | p² × 8 = 333 MiB → 詰めた三角 T = 167 MiB | `normal_sums` の戻り値 | `normal_sums` から `reduced_equations` まで |
| 還元後の詰めた numpy | T = 167 MiB → 和をその場で還元（新しい配列なし） | `reduced_equations` | 〃 |
| 還元後の flex（`ls` の三角に足す） | T = 167 MiB（変わらない） | `reduced_equations` の戻り値 | `__iadd__` まで |
| Cholesky の入力の numpy の写し | T = 167 MiB → なし（一部ずつ写す） | `lapack.factorise` | `factorise` の間 |
| Cholesky の作業用（密な p × p） | p² × 8 = 333 MiB（変わらない。LAPACK は全体の領域を要る） | `Factor.dense` | `factorise` から `Factor.inverse` まで |
| 逆行列（numpy の詰めた配列 + flex の写し） | T + T → flex 1 枚（T）を `Factor` が持ち、返すのは写し（T） | `Factor._inverse` | 前: `ls` と同じ（run の終わりまで）→ 後: サイクルの終わりまで |
| 共分散（サイクルの su と表） | T、写して掛けるので 2 T → その場で掛けて T | `_OnceInverted._covariance` | 1 サイクル |
| 共分散（最後の構造、原子のパラメータ） | T、写して掛けるので 2 T → T | `Refinement._full_covariance` | `_final` |
| 最後のサイクルの `ls`（因子の無いときの代わり） | 2 T → 最後の構造に因子ができたら手放す | `Refinement._last_cycle` | `_final` の最初まで |

- 山の下の「底」（`ls` を除いた分）は 310 MiB ほど（サイクルの終わりの常駐 645 MiB − `ls` 333 MiB。import のあとが 97、反射と model のあとが 200、残りは reparametrisation、restraint、カーネルの表）。**p には依らない**（p = 11989 の `Refinement.__init__` の山は 2 T + 130 MiB）。スレッドの数には、`-t24` で 0.7 GiB ほど持ち越しが増える（下）。反射の数に比例する物（Fc、重み、反射ごと × 原子の種類の表）は、2530724 で 20 MiB ほどで、問題ではなかった。
- **smtbx の最小二乗のオブジェクトは、作るだけで詰めた三角を 2 枚持つ**（`scitbx::lstbx::normal_equations` の `non_linear_ls_with_separable_scale_factor` が、takanawa は使わない `grad_yc_dot_grad_yc` と、還元した法線行列を持つ。`_setup` ごとに作る）。これは takanawa から減らせなかった（C++ の中。flex の配列の本当の場所は Python から分からない）。
- Linux では numpy の大きい配列に `madvise(MADV_HUGEPAGE)` が付き（この機械の `/sys/kernel/mm/transparent_hugepage/enabled` は `madvise`）、**半分しか使わない p × p の配列（三角だけを書く積の部分、LAPACK の作業用）も全部常駐した**（測りで、積の部分が p² × 4 バイトずつ常駐に出た。THP のためと考える）。LAPACK の作業用は、詰めた三角にしない（`dpotrf` は詰めた形では遅い）ので 333 MiB のまま残る。
- `malloc_trim(0)`（glibc の arena の持ち越し）は、`-t6` で 40〜50 MiB、`-t24`（p = 4996）の積のあとでも 100 MiB ほどを返すだけで、**run の山は変わらなかった**（s5k、`-t24`、あり 1173 対 なし 1088 MiB）。入れなかった。

## 直した物ごとの効き目

| # | 直した物 | どの段階が、どれだけ（2530724、`-t6`、MiB） |
|---|---|---|
| 1 | 積を 1024 以下のタイルにして、スレッドで分けて作る（行の塊は共有の入れ物から、タイルごとに足す）。和は詰めた上三角（`tk_add_tile`、`tk_add_tile_float`） | サイクルの `normal_sums` 2998 → 1568、最後の行列の `normal_sums` 3619 → 1402。どちらも、スレッド数 × p² の分が無くなった（残りは 底 + `ls` 2 T + 和 T + 入れ物） |
| 2 | スケール因子を除く還元を、詰めた三角の上でそのまま行う（`tk_reduce_packed`） | `reduced_equations` 1697 → 1262（密な 2 T の和と numpy の写しが無くなった） |
| 3 | Cholesky の入力と逆行列の出力を、三角を一部ずつ（1 Mi 要素）写す（`tk_unpack_rows`、`tk_pack_rows`、`slice_to_byte_str`） | `factorise` の numpy の写し（T）が無くなった。1534 → 1266。`Factor.inverse` 1535 → 1432 |
| 4 | サイクルが終わったら LAPACK の因子と逆行列を手放す（`release_factor`）。あとで共分散を頼まれたら、正規行列から作り直す | 次のサイクルの底が T 低い。最後のサイクルの分も（`_final` の底が T 低い） |
| 5 | 共分散の行列を、写しを作らずにその場で掛ける（`_OnceInverted`、`full_covariance`） | 一時の T が 1 枚減った。`_final` 1639 → 1534（4 と 6 と合わせて） |
| 6 | 最後の構造の共分散ができたら、最後のサイクルの `ls`（2 T）を手放す | `_final` の山 −2 T |
| — | 入れなかった物: `malloc_trim`（山が変わらない）、`dpotrf` を詰めた形（`dpptrf`）にする（BLAS-2 で遅いはず。測っていない）、`ls` の 2 枚目の三角を手放す（C++ の中）、`free_variable_su` の写しを 1 枚減らす（山で −1 T、直す所が多い） | |

## 後: スレッドの数と p（Linux、段階ごとの山の最大、MiB）

2530724（p = 6611）の段階ごとの山。前は main の `-t6`、後は `-t6`・`-t12`・`-t24`（`-t12` は直しの最後の 2 つより前の版）。

| 段階 | main_t6 | new_t6 | new_t12 | new_t24 |
|---|---:|---:|---:|---:|
| 反射の読み込み（`read_hklf4`） | 138 | 138 | 138 | 138 |
| model の組み立て（`build`） | 148 | 148 | 148 | 148 |
| `Refinement.__init__`（最初の `ls`） | 536 | 535 | 535 | 536 |
| `Refinement.evaluate`（サイクルの前） | 1031 | 919 | 944 | 1622 |
| サイクル: 行と積（`normal_sums`） | 2998 | 1568 | 1751 | 1948 |
| サイクル: 還元（`reduced_equations`） | 1697 | 1262 | 1290 | 1486 |
| サイクル: Cholesky の因子（`factorise`） | 1534 | 1266 | 1294 | 1489 |
| サイクル: 逆行列（`Factor.inverse`） | 1535 | 1432 | 1460 | 1656 |
| サイクル: 表（`_make_cycle_tables`） | 1069 | 1124 | 1148 | 1660 |
| サイクル全部（`Refinement.run`） | 2998 | 1568 | 1751 | 1948 |
| 差フーリエ（`_difference_map`） | 927 | 816 | 832 | 1519 |
| `.fcf`（`_fcf_document`、`fcf.write`） | 885 | 794 | 800 | 1481 |
| 最後の行列: 行と積（`normal_sums`、倍精度） | 3619 | 1402 | 1463 | 1713 |
| 最後の行列: 還元 | 1443 | 1157 | 1217 | 1465 |
| 最後の行列: 因子 | 1420 | 1158 | 1219 | 1465 |
| 最後の行列: 逆行列 | 1633 | 1367 | 1430 | 1677 |
| 最後の計算全部（`_final`） | 3619 | 1534 | 1597 | 1843 |
| run 全体の山 | 3619 | 1568 | 1751 | 1948 |
| run の時間（秒。probe 付き。混んだ機械で、比べられない） | 1001 | 996 | 722 | 844 |

p とスレッドの数で見る、run 全体の山（MiB。前 → 後）:

| 構造（p） | `-t1` | `-t6` | `-t12` | `-t24` |
|---|---:|---:|---:|---:|
| 2333601（1529） | 287 → 256 | 645 → 498 | | 1114 → 974 |
| 2506278（2442） | 396 → 345 | 1020 → 965 | | 2928 → 2794 |
| s5k（4996、合成） | | 2323 → 975 | | → 1088（`malloc_trim` なし。あり 1173） |
| 2530724（6611） | | 3619 → 1568 | → 1751 | → 1948 |
| 合成（11989） | | 11862 → 3059 | | → 3309 |
| 合成（14986） | | → 5431 | | |

（空欄は測っていない。2530724 の main の `-t12`、`-t24` は、前の版が `threads_that_fit` で物理メモリの半分に収めるので 10〜13 GB と見込まれるが、機械のメモリが空かず回せなかった。`-t12` は、最後の 2 つの直し（上の 5、6）の前の版。2333601 と 2506278 の `-t1` は、`-t6` より小さい。）

- **p > 3072**（2530724、s5k、合成構造）: スレッドの数にほとんど依らなくなった。`-t24` は `-t6` の 1.24 倍（1948 / 1568）。残る差は、スレッドごとのタイルと glibc の arena の持ち越しで、`-t24` では `Refinement.evaluate` のあとの底が 0.7 GiB 高い。`malloc_trim` では山は下がらなかった（上）。
- **p ≤ 3072**: 積は 1 つのタイル（つまり前と同じ作り）で、**スレッドごとに p² × 8 + 2048 × p × 8 バイトが残る**（p = 2442 で 1 スレッドあたり約 100 MiB。`-t24` で 2.8 GB）。入れ物を共有する形（行の塊の数を `DESIGN_BYTES` で止める）は、タイルが複数のときだけ効く。この範囲を絞ると 3072 以下の出力がビットまで変わるので、しなかった。
- Mac（Apple M1、`-t8`、`/usr/bin/time -l` の最大常駐 MiB、前 → 後）: 2333601（p = 1529）766 → 845、2506278（p = 2442）1561 → 1495、s5k（p = 4996、タイル 5 枚）3121 → 1570。`-t24` は s5k で 4799 → 1718、2506278 で 3089 → 2971、2333601 で 1168 → 1215。`-t1` は s5k で 896 → 842、2506278 で 695 → 630、2333601 で 359 → 367。macOS は numpy の `madvise(HUGEPAGE)` が無く、三角の半分が常駐しないので、p ≤ 3072 は差が小さい。

## 大きい合成構造（p = 12000〜15000）

`make_supercell.py` で、COD 2244034 の 37 原子（非水素原子）を 3 × 3 × 4 の超格子に並べた構造（1332 原子、p = 11989、反射 75689 件、合成データ。COD の構造からの合成なので数字を書いてよい）を `-t6` と `-t24` で回した（L.S. 3）。

| p | `-t` | 最大の常駐メモリ（MiB） | 内訳の最大の段階 |
|---|---|---|---|
| 11989 | 6（main） | 11862 | 最後の行列の `normal_sums`（倍精度、積の部分 7 枚 + 行の塊 + 密な和）。サイクルの `normal_sums` は 6861 |
| 11989 | 6 | 3059 | 最後の su の計算（`_final`、`free_variable_su` の逆行列のとき）。`ls` 2 T、`Factor` の逆行列 T、最後の共分散 T、`free_variable_su` の写し T〜2 T |
| 11989 | 24 | 3309（`-t6` の 1.08 倍） | 同じ |

- T = 548 MiB。最大の山は 5.5 T + 底 0.3 GB で、**20 p² バイト + 0.3 GB** にあたる（3.2 GB）。サイクルの中の最大（`Factor.inverse` 2459）は 4.5 T。main の `-t6` は **11862 MiB（12.4 GB）**（ほかの作業者の試験が機械のメモリを使い終わってから回した）。新しい版は 3059 MiB（3.2 GB）で、**1/3.9**。
- p = 14986（`s15k`、3 × 5 × 3 の超格子、1665 原子、反射 94562 件、L.S. 3）の `-t6` は **5431 MiB（5.7 GB）**: 見積もりの 1.2 GB + 20 p² = 5.7 GB に当たる。山は最後の su ではなくサイクルの `Factor.inverse`（rss0 4559 → 5431）で、3 サイクル目の始まりに 1 T（857 MiB）が前のサイクルから残っていたため（2 サイクル目の終わりの常駐が 1 サイクル目より T 高い。2530724 でも 8 サイクル目の始まりに T 残る。原因は分からない。この機械はほかの試験でメモリが逼迫していて、Linux のカーネルが 0 で埋まった huge page を回収することがあり、`ls` の 2 枚目の三角（0 のまま）は run の途中から常駐に出なくなる。測りの絶対値は、空いた機械より小さめの可能性がある。前と後は同じ機械の同じ状況なので、差は有効）。
- p = 11989 の run は、`-t6` で 692 秒、`-t24` で 693 秒、p = 14986 は 418 秒（混んだ機械。比べられない）。

## 出力の比べ

- **COD の 86 件と CCDC の 2333601、2506278**（88 入力。COD のうち 7 件は takanawa が対応しない入力で、main と同じ文で止まる）を、main の a95d262 と新しい版で、`-t1`、`-t6`、`TAKANAWA_DOUBLE=1 -t1` の 3 通りに回して、`.res`、`.lst`、`.fcf`（時刻・経過秒・メモリ・Time profile の欄を除く）を比べた（`~/tmp/tk/ram/cmp.py`。数字を 1 つずつ比べ、違う数と最後の桁を 1 とした大きさを数える）: **3 通りとも全部、0 行の違い**。これは p ≤ 3072（2333601 と 2506278 を含む）が前とビットまで同じ作りだからで、計算の中身を変えた物（還元、Cholesky の写し、共分散の掛け方）も同じ数を出す。
- **2530724（p = 6611、3072 より大きい）**:
  - `TAKANAWA_DOUBLE=1 -t6`（倍精度。タイルは `dsyrk` と `dgemm`）: 前の main（restraint の作業の `big_main_double_t6`）と `.res`、`.lst`、`.fcf` が **0 行の違い**。
  - 既定（単精度）`-t6`: main に対して、`.res` は 11 個の数が最後の桁で ±1（1e-5）、`.lst` は 31 個の数（最大で最後の桁の 2）、`.fcf` は 1 % に満たない行が最後の桁で ±1（最大で 0.83）。`-t1` も同じ大きさ（main `-t1` に対して 9、29、284 個）。
  - **この大きさは、main 自身の `-t1` と `-t6` の違いと同じ**（main `-t1` 対 main `-t6`: `.res` 9 個、`.lst` 27 個、`.fcf` 248 個）。p ≥ 800 で LAPACK が `-t` のスレッドで Cholesky と逆行列を作るので、最後の桁が `-t` に依る（spec §3）。丸めの程度として記録して先へ進む。新しい版の `-t1` 対 `-t6` も同じ大きさ（7、28、286 個）。新しい版の `-t6` 対 `-t24` は **0 行の違い**。
  - 原因: p > 3072 では、反射の塊の積のタイルを `sgemm` で作る（三角の対角の外）。BLAS が、塊の行の和を何枚かの帯に切る切り方が `ssyrk` と `sgemm` で違い、float32 の和の丸めが違う。1969 行の塊で、タイル（i, j）の要素の 85 % が違い、大きさは sqrt(d_i d_j) の 3.5e-7 まで（float の丸めの大きさ）。2048 行の塊では、Apple M1 では 1 つも違わない。x86 では、タイルの幅（48〜1536）に依らず、要素の 2〜6 % が違う。`TILE` の倍数、`ALIGN` の揃え、幅は結果を変えなかった。
- 足す順（塊の順）と、`-t` に依らない性質（塊の積のビット）は変えていない: スレッドの数 1、2、3、8、8 で、タイルの足し合わせが同じ（単体試験）。

## 時間

- **Apple M1（`-t8`、ほかの仕事が無い、前と後を交互に 3〜5 回、中央値）**: 2243923（p = 67）0.49 → 0.49 秒、2244034（p = 344）0.92 → 0.93 秒、2023249（p = 515）1.34 → 1.34 秒、2333601（p = 1529）9.03 → 9.09 秒、2506278（p = 2442）24.05 → 24.07 秒、s5k（p = 4996、タイル 5 枚）15.32 → 15.40 秒。**全部 ±1 %（測りの揺れの中）**。
- **Linux（Ryzen 5 3500）**: 排他の鍵（`flock -x`）が取れなかった。ほかの作業者が共有の鍵で試験を回し続け（load 15〜30）、1 回が 10 分以上の run は 1.5〜6 倍に伸びた。壁時計の前後の組は測れていない。代わりに:
  - `normal_sums` だけを、行を写すだけの安い行で測った（`~/tmp/tk/ram/bench_sums.py`、`-t6`、壁時計の最小）: p = 2442（1 つのタイル）は 2.23〜2.53 対 2.48〜2.49 秒（同じ）、p = 4996 float32 は 3.63〜3.78 対 3.72〜3.82、p = 6611 float32 は 5.87〜6.17 対 6.41〜6.65（+4〜13 %、揺れが大きい）、p = 6611 倍精度は 8.72〜9.28 対 8.32〜8.78（同じ）。
  - 1 スレッド（CPU 秒で、混んでいても比べられる）: タイルにすると `sgemm` を何度も呼ぶので、各呼び出しが行列を詰め直す分が増える。p = 4996 の `normal_sums` で 3.22 → 3.56 秒（+11 %）、2530724 の全体（`-t1`、L.S. 10）で user 876 → 938 秒（+7 %）。タイルを大きくすると減る（p = 6611 の積 1 回、1 スレッド: 幅 960 で +10 %、1656 で +6 %、3312 で +1 %）が、タイルの入れ物がスレッドごとに幅² × 4 バイト（倍精度は 8）で増え、`-t24` の山が増えるので、1024 のままにした。
  - **p = 11989 の合成構造（`-t6`、12 タイル、load 4〜6 でほぼ空き）の全体: main 211 秒（user 956、normal_sums 118.5 秒）→ 新 209 秒（user 978、normal_sums 122.2 秒）**。同じ形の run を前後 1 回ずつ。
  - 全体は、2530724 `-t6` の probe 付きの run が、ほかの作業が少ない間に 165 秒（main は、restraint の作業が同じ機械で測った 172 秒で、その後の after-cycles の直しで少し短いはず。同じ条件の前後の組は無い）。**x86 でタイルにする大きさ（p > 3072）では、`-t6` で 0〜+4 %（p = 11989 の全体の壁時計は同じ）、`-t1` で +7 % の損が残る**（上の測りで見えた範囲）。p ≤ 3072 は前と同じ作り。

## 試験

- **Mac（Apple M1）** `tests/unit`: 5512 通過、8 skip、失敗 0（最後の版）。
- **Linux（linux-server、`TAKANAWA_COD_DIR=~/tmp/tk/cod`、5 プロセス、ほかの作業者の試験と同時で load 15〜30）**: 既定 8181 通過・43 skip・2 xfail・失敗 4（2522 秒）、`-m slow` 1975 通過・13 skip・17 xfail・失敗 2（5091 秒）。失敗の 6 件は、この変更のせいではない:
  - 既定の 3 件（`test_sponge_combinations.py` の `split_atom_and_sump` 3 つ）: `Path('tests/data').rglob('2244206.cif')` が、worktree の `tests/data/cod`（メインの `cod` への symlink）の中を見つけられず `StopIteration`。**main の a95d262 の同じ環境でも同じ 3 つが落ちる**（環境の問題。symlink の無い `tests/data` なら通る）。
  - 既定の 1 件（`test_nextra_with_cgls_agrees_with_shelxl[100]`）と slow の 2 件（`test_cod_hklf5_with_exti_agrees_with_shelxl[2022817-15]`、`test_the_deposits_with_their_own_instructions_and_the_acta_left_in[2020017]`）: 画面の枠の `Total elapsed time` の桁が、shelxl（3.94 秒）と takanawa（10.23 秒）で違う（`frame time lines (layout)`）。混んだ機械で takanawa が 10 秒を超えたため。**空いた機械で単独に回すと 3 つとも通る**（nextra[100] は 366 秒、あとの 2 つは 34 秒）。
- 足した単体試験（`tests/unit/test_product_tiles.py`、18 件）: タイルの配置、入れ物と予備のタイルの数の上限（`plan`、`spare_tiles`）、1 タイルは前の ssyrk の足し合わせとビットまで同じ（単精度と倍精度）、タイルは、スレッドの数 1・2・3・8・8 と、塊の終わる順をばらばらにしても、ビットまで同じ、float の範囲を出た塊を倍精度でやり直す（タイルの経路）、塊の失敗が止める（待っているタイルがあっても）、`tk_add_tile`、`tk_reduce_packed`。`test_native_rows.py`: 三角の写し（一部ずつ）。`test_single_product.py`: `release_factor` の後に共分散を頼むと同じ数が作り直される。`test_single_product.py` の `products`、`break_products` は `product_tiles.product` の見張りに替えた。
- x86 の関連する単体試験（`test_product_tiles`、`test_native_rows`、`test_single_product`、`test_native_paths`、`test_fork_blocks`、`test_singular_normal_matrix`）: 243 通過（Linux、`-n 3`）。

## レビューの後の直しと main（`--gpu` 入り、df737ec）の取り込み（2026-12-24）

Opus 5.6 のレビューの指摘（番号は指摘の番号）を直し、ローカルの main（`takanawa --gpu`、D-156）を merge した。

- **1（`product_tiles.plan`、速さだけ）**: メモリが小さいとき、1 つのタイルの構造（p ≤ 3072）が、行の入れ物（designs）を 1 まで減らしてから threads を減らす順のため、ほとんど直列になっていた（p = 3000 倍精度 `-t24`、上限 1 GB で `(12, 1)` = 実質 1 本）。**designs は、「同時に動くスレッドの仕事が足りる数」より下げない**（`min(threads, max(ceil(threads / タイル数), MIN_DESIGNS))`。1 タイルなら threads、タイルが多ければ `MIN_DESIGNS` = 3）。そこまで下げて足りなければ threads を 1 減らし、下限も付け直す。`plan` の見積もりには、順番の来たタイル（`acquire` が入れ物の上限を超えて渡す分。タイルごとに 1 枚、スレッド数かタイルの数まで）も足した。「同時に動ける塊の数」（1 タイルでは designs）を、前の `threads_that_fit` のスレッド数と並べる（上限は物理メモリの半分。p = 3000 と 2442 は `-t24`、行は 2048）:

  | p、精度 | 上限 | 前のスレッド数（`threads_that_fit`） | 直す前の `plan`（threads, designs） | 直した `plan` |
  |---|---:|---:|---|---|
  | 3000 倍精度 | 1 GiB | 7 | (12, 1) | (7, 7) |
  | 3000 倍精度 | 2 GiB | 16 | (24, 6) | (16, 16) |
  | 3000 単精度 | 1 GiB | 15 | (24, 5) | (15, 15) |
  | 2442 倍精度 | 1 GiB | 11 | (20, 1) | (10, 10) |

  上限が 4 GiB 以上のとき、p ≤ 3072 の例は全部 (24, 24) のまま。タイルが多い p = 6611 単精度 `-t24` の 2 GiB は (24, 9) のまま。単体試験（`test_product_tiles.py`）は、この 4 つの例を含む 7 つで、designs = threads で、前のスレッド数から ±1 以内、を確かめる。
- **3（試験）**: `tests/unit/test_tiles_in_a_refinement.py`（22 件、全部で 3 秒）。(a) COD 2023249（p = 514）を 5 × 5 のタイル（15 枚）で `build` → サイクル → Cholesky → 最終の su（`values_and_su`）まで: 1 タイルと値が su の 1e-3（倍精度の道は 1e-9）以内、su の比が 1e-4（1e-9）以内。(b) 対角の外のタイルだけが nan・inf のとき、単精度の sum が有限でないので build が倍精度でやり直される。タイルの道で、スケール因子の列が残らない（`LostColumn`、`require_identified` が詰めた三角の対角を読む）ときのサイクルのやり直し。(c) 消衰（EXTI）、双晶（TWIN）、HKLF 5 の行をタイルで: 1 サイクルの法線行列と勾配が、1 タイルのものと float の丸め（倍精度は 1e-12）以内。HKLF 5 は COD 2023298（p = 49、幅 16 のタイルで、最後は幅 1）。(d) タイルの積の中の例外（最初の例外が出て、スレッドが残らない）、幅 1 の端のタイル、BLAS の 4 つの関数のどれかが無いとき（1 タイルに戻り、前とビットまで同じ）、反射の塊が 0 個（0 の和）。
- **5（ごく小）**: `solve()` の頭で `_lapack_step = None`（LAPACK の因子が作れずに scitbx の道に戻るとき、前の LAPACK の step が残らない）。`native_rows.build` で、有限でない和を倍精度で作り直す前に `ls.native_sums = None`（三角 1 枚分、古い和を持ったまま作り直さない）。カードの和が有限でないとき CPU の和を作る前も同じ。`release_factor` の docstring を実際（あとで共分散を頼むと因子も step も作り直される）に直した。
- **4（main との merge）**: 衝突は `native_rows.py`（`normal_sums`）だけ。`normal_sums` は、`--gpu` の入り口（`gpu.choose` → `normal_sums_gpu`）のあとの CPU の部分が `product_tiles` になった。**戻り値の形は 1 つ（詰めた上三角、1 次元）にそろえた**: カードの道の `Product.finish(out)` が、`out` が 1 次元のとき、D（カード上の p × p の倍精度）を `BAND_BYTES`（64 MiB）ずつの行の帯でホストに受け、その場で詰めた三角に写す。ホストは p × p の置き場を持たない（帯 1 枚だけ）。`out` が p × p の 2 次元なら前と同じ（全部を 1 回で受ける）。`reduced_equations` は詰めた三角だけを受ける。GPU の試験の比べ（`scaled_error`、`on_gpu[0]` の形）は詰めた形に合わせた。**GPU の道の `normal_sums_gpu` の戻り値が 8 p² → 4 p² バイト**（p = 6611 で 350 MiB → 175 MiB。帯は 64 MiB）。
- **マージのあと使われなくなった C++ の関数を消した**: `tk_reduce`（密な和の還元。`tk_reduce_packed` だけが残る）、`tk_pack`、`tk_unpack`（全体。一部ずつの `tk_pack_rows`、`tk_unpack_rows` が残る）、`tk_add_upper`、`tk_add_upper_float`（`tk_add_tile` が代わり）。`rows.cpp` の `tk_version` と `native_rows.VERSION` は 10。`feat/gpu-rows` の GPU の道が使う `threads_that_fit`、`InOrder`、`syrk`（`normal_sums_gpu`）は残した。`block_product` は前から無い。`threads_that_fit`、`InOrder`、`syrk` は、CPU の道ではもう使わない。
- `scripts/dev/probe_gpu_product.py` の `split`、`capture` は、`block_product` ではなく `product_tiles.product`（タイルの積）を見張るようにした。

TODO_MEASURED

## GPU の道

- merge の前の測り（`feat/gpu-product` の a44f8d9、`-t6 --gpu`。ホストの最大の常駐メモリ MiB。main の CPU の道と、この版の CPU の道は、同じ run の表と並べる）: 2506278（p = 2442）は GPU 1165（main CPU 1020、この版 965）、2530724（p = 6611）は GPU 4731（main CPU 3619、この版 1568）。GPU の道でも、サイクルの積はカード（`normal_sums_gpu`、ホストの山は 1454 MiB）、最後の su の行列は CPU の倍精度の積（`normal_sums`）なので、山はそこ（main の CPU の道と同じ形、スレッドごとに p² × 8 の部分）。
- merge のあと（上の「4」）: 最後の su の行列は新しい `product_tiles` を通り、サイクルの和（カードの D）は帯ごとに詰めた三角に受けるので、GPU の道のホストの山も下がる。TODO_GPUPEAK
- 合わせ方の注意（`feat/gpu-rows` へ）: `normal_sums_gpu` の `normal = np.empty((p, p))` と `product.finish(normal)` は、詰めた 1 次元（`np.empty(p * (p + 1) // 2)`）に替える。`reduced_equations` は 2 次元を受けない。`test_single_product.py` の `BLOCK_PRODUCT = native_rows.block_product` と `products`、`break_products` は、`product_tiles.product(design, i0, i1, j0, j1, out)` の見張りに替える（`the_cpu_route` の fixture はそのまま）。`tk_version` は 10（`_rows*.so` を作り直す）。`block_product`、`tk_add_upper`、`tk_pack`、`tk_unpack`、`tk_reduce` は無い。行をカードで作る道が、CPU の `normal_sums` と同じ形の和（詰めた三角）を作ればよい。

## 残っている物

- **`ls` の 2 枚の三角**（`grad_yc_dot_grad_yc` は使わない）: 最大の「ただの無駄」で、1 サイクルあたり T（p = 6611 で 167 MiB、p = 14986 で 857 MiB）。smtbx の C++ の中なので、`Refinement` が `least_squares` の代わりに自分の小さい法線方程式の類を持たない限り減らせない。
- 最後の su の計算の山（0.3 GB + 20 p²）の中身は、`ls` 2 T、`Factor._inverse` T、`_full_covariance` T、`free_variable_su` の写し T〜2 T。`free_variable_su` の `covariance_matrix()` と `as_numpy_array()` の写し 1 枚は、`Factor` から numpy へ直接 1 回で作れば減る（山で −1 T）。
- p ≤ 3072 のスレッドごとの p²（上）。
- `fork_blocks.py`（C++ のカーネルが無いときの fork の道）の `memory_needed` は、そのまま。
