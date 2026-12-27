# 正規方程式の積を GPU（CUDA）で作る試作（issue #10 の 1 歩目、spec D-156）

1 塊の行の単精度の積 Σ w g gᵀ（CPU では `ssyrk`）と、塊どうしの倍精度の和を、GTX 1080 Ti で作る自作のカーネルで作り、速さと精度を cuBLAS と CPU の両方と比べた。**この前半（「製品に入れた形」より前）は試作の記録**で、そのときは `--gpu` をコマンドラインに入れていなかった（切り替えは環境変数 `TAKANAWA_GPU_TRIAL=1` だけ。試験は `test_gpu_trial.py`、PTX は git の外の `_product.ptx`）。製品の `--gpu`（`TAKANAWA_GPU=always`、`tests/unit/test_gpu.py`、git の中の `product.ptx`）は後半の「製品に入れた形」に書いた。ブランチは `feat/gpu-product`。**行の生成もカードに載せた作業（D-158、`feat/gpu-rows`）は、末尾の「行をカードで作る」の節**（試作・製品の節の「行は CPU」は、その前の版の話）。CCDC の値は書かない（構造の番号で指す）。入力と結果は Linux の `~/tmp/tk/gpu/`（試作）、`~/tmp/tk/gpu2/`（製品）、`~/tmp/tk/gpurows/`（行。git の外）。

## 要約

- **合格**。2506278（p = 2442、L.S. 10、`-t6`）の全体は **26.2 → 16.7 秒**（5 回ずつ交互、CPU 26.18〜26.33、GPU 16.62〜16.86。合格の線は 17 秒で、余裕は 0.3 秒しかない）。精度は CPU の単精度と同じ程度（最大の差が CPU の 1.1 倍以内）、`-t` と回によらず同じ値、p = 4884 は確保した量で **約 650 MiB**（nvidia-smi で context 込み 799 MiB。8 GB に収まる）。
- **自作のカーネルの速さ**: n = 2048 の 1 塊で、p = 2442 が 5.9〜6.5 TFLOPS、p = 4884 が 7.0、p = 10000 が 7.3（上三角だけの n·p² を 1 回の flop として。GPU のクロックで実行ごとに 10% ほど揺れる）。同じ実行の cuBLAS の `ssyrk`（9.0〜10.3 TFLOPS）の 0.65〜0.8 倍。CPU の 6 スレッド（約 0.59 TFLOPS）の約 10〜13 倍。**精度は cuBLAS の `ssyrk` より良い**: `ssyrk` の誤差は 2048 行を 1 本の float の鎖で足した版（自作の試しの B）と同じ 2.0e-6 で、CPU の `ssyrk` の約 5 倍（√(C_ii C_jj) を単位にした最大の誤差で 4e-7）。自作は 256 行ごとの float の和を、塊の中で順に足してから double で和に足す形で、CPU と同じか少し良い（3e-7）。
- **通しの内訳**: 2506278 の `normal_sums` 10 回（float32）が約 12.6 秒 → 3.1 秒（積は GPU）。この 3.1 秒は行の生成（6 スレッド）が決める（転送は 1 サイクル約 0.07 秒、カーネルは約 0.09 秒で重なり、カードには余裕がある。カードを待つスレッドの時間の合計は 1.3 秒）。最後の su の行列（倍精度、2.5 秒）は CPU のまま残り、全体の 15% を占める。
- **小さい構造は損**: 2023249（p = 515）は 1.88 → 1.91 秒、2244034（p = 344）は 1.17 → 1.27、2243923（p = 67）は 0.47 → 0.59 秒。COD の 9 件（p が 12〜281）でも +0.10〜0.14 秒。固定の損は約 0.12 秒。分かれ目は下の「分かれ目」（W = サイクル数 × n × p² が 7e10 で損得なし、1.5e11 を超えれば GPU）。
- **決まった値**: `-t1`、`-t2`、`-t6` と、続けた 5 回で、`.res`、`.lst`、`.fcf` は時刻・メモリ・スレッド数の行を除いて 0 行の違い（2333601 は 7 回の実行、2506278 は 4 回）。
- **精度（通し）**: 倍精度の takanawa との差は、CCDC 2 件と COD の 22 入力（双晶、HKLF 5 の 2 件、EXTI の 2 件、CGLS、restraint、自由占有率、SWAT、極性の P1 と P2₁ を含む。L.S. 0、1、10、CCDC は 3 も）の全部の組で、値が 4.9e-5 su 以下、su が 5.5e-6 以下（相対）、R1・wR2・GooF が 3.5e-8 以下。全部が単精度のまま終わった。CPU の単精度の同じ表の最大（4.9e-5、5.7e-6、3.4e-8）と、どの入力の組でも 1.1 倍以内。
- **cuBLAS を使わない**ので、実行ファイルに NVIDIA の部品は入らない。PTX は 53,798 バイト（`.version 8.8`、`.target sm_61`）。

## 作り

### カーネル（`src/takanawa/native/product.cu`、`scripts/build_ptx.sh`）

- 入力: float32 の行 `A`（n × p、行優先、n ≤ 2048。行は √w を掛けてある）と、double の和 `D`（p × p、行優先）。`D[i][j] += double(Σ_k A[k][i] A[k][j])` を i ≤ j について作る。**1 つのカーネルが積と和の両方を作る**（CPU の `ssyrk` ＋ `tk_add_upper_float` に当たる）。塊は 1 本のストリームに塊の番号の順に入れるので、和の順は CPU と同じ（塊の番号の順）。
- タイル: 1 つのスレッドブロック（256 スレッド）が D の 128 行 × 64 列のタイルを作る。スレッド 1 つが 8 × 4 の要素。上三角に 1 つも要素が無いタイルはすぐに戻る。行は 16 行ずつ共有メモリに二重の置き場で読み、次の 16 行はレジスタに先読みする。共有メモリは 24 KB、レジスタは 112 個で、1 つの SM に 2 ブロック（16 ワープ）が載る。
- **足し算の順は源の中で決めてある**: (1) 積の和は `fmaf` を明示し、行 0、1、2、… の順に 256 行ごとの float の和（`acc`）を作る。(2) 256 行ごとに `acc` を float の合計 `total` に足す（`__fadd_rn`）。(3) 最後に `total + acc` を double に広げて D に足す（`__dadd_rn`）。(4) `-fmad=false` で nvcc が勝手に FMA を作らない。PTX を調べると `fma.rn.f32` が 512、`add.rn.f32` が 64、`add.rn.f64` が 33 で、丸めの指定の無い `add.f32`、`mul.f32`、`add.f64` は 0（`grep`）。(5) atomic は使わない。D の 1 つの要素を書くのは 1 つのスレッドブロックだけ。**カードの種類・ドライバ・回・ホストのスレッド数によらず、同じ入力は同じビットになる**（PTX が同じなら、ptxas は浮動小数点の順を替えない。PTX ISA の `add`/`mul` の節: 丸めの指定が付いた命令は最適化器が保守的に扱い、指定の無い mul/add は FMA にされうる）。
- なぜ 256 行ごとの和か: 2048 行を 1 本の float の鎖で足すと誤差が CPU の約 5 倍（2e-6 対 4e-7）になる。CPU の `ssyrk`（OpenBLAS）は K を塊に分けて足す。256 行ごとに分けると 3e-7 で CPU と同じか少し良い。128 行ごとは 2.5e-7（速さは 2% 落ちる）。
- `tk_add_upper_double`: 倍精度に作り直した塊（float の範囲を出た塊）の積を D に足す（上三角、1 要素 1 スレッド）。
- `__constant__ int tk_config[3]` に、スレッド数・タイルの行数・列数を持つ。ホスト（`gpu.py`）が `cuModuleGetGlobal` で読んで launch の形を決める（カーネルを替えても `gpu.py` を直さない）。

### ホスト側（`src/takanawa/gpu.py`）

- `ctypes` で `libcuda.so.1`（Linux）か `nvcuda.dll`（Windows）を開く。macOS では開かずに理由（「macOS has no CUDA driver」）を返す。使うのは Driver API だけ。CUDA の実行時ライブラリにも NVIDIA の Python の部品にも頼らない。関数の引数の型は全部宣言する（`CUdeviceptr` は `c_uint64`、サイズは `c_size_t`）。版付きの記号は `cuda.h`（12.9）の `#define` で確かめた（`cuMemAlloc_v2`、`cuMemFree_v2`、`cuMemGetInfo_v2`、`cuDeviceTotalMem_v2`、`cuMemcpyHtoDAsync_v2`、`cuMemcpyDtoH_v2`、`cuStreamDestroy_v2`、`cuEventDestroy_v2`、`cuDevicePrimaryCtxRelease_v2`、`cuDevicePrimaryCtxSetFlags_v2`）。
- `unavailable()` が「使えない理由」を文で返す（ドライバが無い、`cuInit` が失敗、GPU が無い、PTX が無い）。Mac でも import できる。
- **primary context**を使い、スレッドごとに `cuCtxSetCurrent`（`Device.bind`）。ストリームは 2 本（コピーとカーネル、どちらも `CU_STREAM_NON_BLOCKING`）。待つスレッドが眠るように、primary context のスケジュールを `CU_CTX_SCHED_BLOCKING_SYNC`、イベントを `CU_EVENT_BLOCKING_SYNC` にした（行を作るスレッドの CPU を取らない）。
- 転送は **page-locked のホストメモリ**（`cuMemHostAlloc`、旗なし）に、行を直接書かせる。スロット（ホストのページロック + カード側の同じ大きさ + 2 つのイベント）を「スレッド数 + 2」個持ち、1 つの塊は 1 つのスロットを通る: スレッドが行を作って `tk_weigh_float`（yo、yc と √w の掛け算は CPU のまま）→ 塊の順番が来たら `cuMemcpyHtoDAsync`（コピーのストリーム）→ イベント → カーネルのストリームがイベントを待ってカーネル → 「済んだ」イベント。スロットを使い回すときは、そのイベントを待つ（`Product.reuse`）。転送と計算が重なる。
- D（p × p double）はカードに置き、`cuMemsetD32Async` で 0 にしてから始め、全部の塊のあとで `cuMemcpyDtoH`。**p ごとのバッファ（`Product`）は 1 回の精密化の間、サイクルをまたいで持ち続ける**（ページロックの確保は 1 サイクルごとにやると遅い）。p か塊の大きさが替われば作り直す。
- 後始末: `Device.close`（`atexit` にも登録）は、ストリームを待ってから、スロット・D・スクラッチ・モジュール・ストリーム・primary context を返す。例外のとき（`normal_sums_gpu` の `except`）は `Product.abandon` で待ってからスロットを空きにし、ドライバのエラー（`GpuError`）なら `release()` で全部返して CPU の道でやり直す。`tests/unit/test_gpu_trial.py` が、返したあとの空きメモリが元に戻ること、例外のあとにも使えることを見る。
- `gpu.USED`（Counter）: このプロセスがカードで作った和・塊・倍精度の塊の数（試験とプローブのため）。

### つなぎ（`native_rows.normal_sums` → `normal_sums_gpu`）

- `float32` の道で `TAKANAWA_GPU_TRIAL` が立っているときだけ入る。入れない（ドライバが無い、確保できない、エラー）ときは `None` を返し、CPU の道に続ける（画面にも .lst にも出さない。DEBUG のログだけ）。
- 行は `make_rows(start, end, slot.host[:n])` が、ページロックのメモリに直接書く。D-154 の安全策はそのまま働く: `check_rows` は GPU でも前に動く。float の範囲を出た塊（`FloatRange`）は CPU が倍精度の行から倍精度の積を作り（`tk_weigh` と `dsyrk`）、**塊の順番が来たとき**にカードへ送って D に足す（`add_double`。順は CPU の道と同じ）。有限でない和は `build` が見つけて倍精度でやり直す（GPU では float の鎖が inf になれば D が非有限になり、同じ検査に引っかかる）。`require_identified`、コレスキーの失敗でのやり直しは、D が CPU の道と同じ形（上三角だけ。下三角は 0）で返るので変わらない。
- yo、yc は CPU が `tk_weigh_float` で作り、塊の順に足す（CPU の道と同じビット）。
- 最後の su の行列（`for_final_su`）と DAMP が小さい入力と倍精度に落ちたサイクルは `float32` でないので、GPU に入らない。

## 測った条件

Linux（Ryzen 5 3500、6 コア、GTX 1080 Ti 11 GB、PCIe 3.0 x16、ドライバ 580.196.07、Ubuntu、カーネル 7.0、gcc 15.2（ホストの C++ カーネルの作り）、nvcc 12.9.86 + conda-forge の gcc 14.4（PTX の作り。`.tools/cuda129`、git の外）、cuBLAS 12.9.3.13（比べるだけ））。測る前に `uptime` と `nvidia-smi`（負荷 0.1 以下、GPU の仕事なし、SM クロック 139 MHz で P8）で静かなことを確かめた。**GPU のクロックは測るたびに 10〜20% 揺れる**（cuBLAS の `ssyrk` が同じ入力で 8.1〜10.1 TFLOPS）ので、表の cuBLAS との比は同じ実行の中で比べた。`nvidia-smi` が最大 SM クロック 1911 MHz と報告する。公称（約 11.3 TFLOPS）ではなく、このカードの 1 回の実行の最大は cuBLAS の約 10.3 TFLOPS。

道具: `scripts/dev/probe_gpu_product.py`（`product`: 乱数の行で自作・cuBLAS・CPU を比べる、`startup`、`split`: takanawa の 1 回の実行の各部分の時間、`capture`: 本当の行の精度）。通しは `python -m takanawa NAME -t6`（`~/tmp/tk/times040/in/` の入力、L.S. は README の表と同じ 10、10、20、20、10）、CPU と GPU を交互に 5 回ずつ。精度の通しは `scripts/dev/compare_single.py`（既定の takanawa と `TAKANAWA_DOUBLE=1`）。

## 作りの試し（カーネル 5 通り）

p = 2442、n = 2048 の 1 塊の時間（ms）と、同じ実行の cuBLAS `ssyrk` との比（大きいほど良い）。精度は乱数の行で、√(C_ii C_jj) を単位にした最大の誤差。

| 作り | レジスタ | 時間（cuBLAS 比） | 精度 | 
|---|---:|---:|---:|
| A: 128 × 128 のタイル、256 スレッド、8 × 8、256 行ごとの float の合計をレジスタに | 194 | 2.96（0.51） | 3.0e-7 |
| B: A から合計を除く（2048 行を 1 本の鎖） | 116〜118 | 1.78〜1.99（0.72〜0.76） | **2.0e-6**（cuBLAS と同じ） |
| C: 256 行ごとに D（double）へ直接足す（合計のレジスタを D の読み書きに替える） | 128（制限） | 3.24（0.43） | 3.2e-7 |
| D: 128 × 128、512 スレッド、8 × 4（ワープは 4 列 × 8 行のスレッド） | 116 | 2.1〜2.45（0.60〜0.62） | 3.1e-7 |
| **E: 128 × 64、256 スレッド、8 × 4、256 行ごとの合計（採用）** | 112 | **1.87（0.73）** | 3.2e-7 |

- A はレジスタが多くて 1 SM に 1 ブロックしか載らず遅い。B は速いが精度が cuBLAS 並みに悪く（CPU の約 5 倍）、D の更新が 1 回だけだから速い。C は D の更新（読み 8 + 書き 8 バイト × 要素）が 1 回 0.19 ms（p = 2442）かかり、256 行ごとだと 8 回で 1.5 ms 増える。D はタイルを 128 × 128 のまま 512 スレッドにしたもので、ワープの中のスレッドの並びを「4 列 × 8 行」にしたら共有メモリの読みが 1 回ずつの転送で済み、5.0 → 5.8 TFLOPS になった。E は D と同じ 1 スレッド 8 × 4 のままタイルを半分にして、256 スレッド × 112 レジスタで 1 SM に 2 ブロック載せた（バリアの待ちをもう 1 つのブロックが埋める）。E の合計のレジスタ 32 個は、B より約 4% 遅いだけで精度が 6 倍良くなる。
- E で試した変更: 16 行ずつを 8 行ずつにすると 2.33 ms（0.64）、256 行ごとを 128 行ごとにすると 1.91 ms（0.70、精度 2.55e-7）、合計なしにすると 1.8 ms（0.76、2.0e-6）。**cuBLAS の半分には届かないことは無かった**（5 通りのどれもで 0.43 以上、採用した E は 0.73）。

## 表

### 積だけ（乱数の行。n = 2048、各 40 回の平均、GPU のクロックの揺れで ±10%）

| p | 自作 ms | 自作 TFLOPS | cuBLAS `ssyrk` ms | `ssyrk` TFLOPS | `sgemm` ms | `sgemm` TFLOPS（2 倍の flop） | 転送 ms | 転送 GB/s | 倍精度の和 ms | CPU 1 スレッド ms | CPU 6 スレッドの 1 つあたり ms | 確保 MiB | 誤差 自作 | 誤差 cuBLAS | 誤差 CPU |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 515 | 0.280 | 1.94 | 0.230 | 2.36 | 0.209 | 5.2 | 0.33 | 12.8 | 0.020 | 5.84 | 2.86 | 50 | 2.7e-7 | 1.6e-6 | 3.7e-7 |
| 1529 | 0.874 | 5.48 | 0.666 | 7.18 | 1.21 | 7.92 | 0.96 | 13.0 | 0.113 | 45.5 | 8.62 | 120 | 2.9e-7 | 2.0e-6 | 4.1e-7 |
| 2442 | 2.08 | 5.87 | 1.36 | 9.00 | 2.88 | 8.47 | 1.53 | 13.0 | 0.263 | 113 | 20.6 | 232 | 4.0e-7 | 2.2e-6 | 3.8e-7 |
| 4884 | 6.99 | 6.99 | 4.79 | 10.2 | 10.1 | 9.64 | 3.06 | 13.1 | 1.06 | 434 | 91.1 | 644 | 3.4e-7 | 2.4e-6 | 4.6e-7 |
| 10000 | 28.2 | 7.27 | 19.8 | 10.3 | 41.3 | 9.92 | 6.26 | 13.1 | 2.52 | 1730 | 337 | 2088 | （基準を作らず） | | |

- 「確保」は、D（8p² バイト）と、8 個のスロット（4 · 2048 · p バイトずつ）と、倍精度の塊のスクラッチ（8p² バイト）を `cuMemGetInfo` の空きの差で測った量。context の分は含まない（nvidia-smi では、p = 4884 で context 込み 799 MiB、10000 で 2243 MiB。context は 1080 Ti で約 160 MiB）。**p = 4884 は 11 GB のカードの 6%（8 GB のカードの 8%）**。8 GB に収まる最大の p は、確保が 16p² + 65536p バイト（D とスクラッチが 8p² ずつ、スロット 8 個）+ context 160 MiB なので、約 2 万まで。
- 「倍精度の和」は、行が 0 の塊（D を読んで足して書くだけ）の時間で、自作のカーネルの中の最後の更新に当たる（p = 2442 で全体の 13%）。
- 自作 / cuBLAS `ssyrk` の時間の比（同じ実行の中）: 0.82、0.76、0.65、0.69、0.71。n が小さいとき（p = 2442）: n = 256 で自作 0.376 ms（cuBLAS 0.183 + 和 0.25 に当たる）、n = 1024 で 0.941 ms。
- 誤差は √(C_ii C_jj) を単位にした、倍精度の積（同じ float32 の行から）との差の最大。n = 256 では 3 つとも同じ値（6〜8e-7、1 本の鎖で 256 行を足すため）。
- CPU の積は `blas.threads(1)` の 1 スレッドで作った値が「1 スレッド」の列。6 スレッドの列は、6 本が 1 つずつ同時に作って 1 つあたりに直した値（約 5.5 倍）。

### 立ち上げ（新しいプロセス）

| | 1 回目（`CUDA_CACHE_PATH` を空のフォルダ） | 2 回目（キャッシュに有る） | キャッシュ無効 |
|---|---:|---:|---:|
| `cuInit` + デバイス数 | 0.014 s | 0.011 s | 0.009〜0.014 s |
| context（primary、フラグ設定込み） | 0.052 s | 0.044〜0.047 s | 0.043〜0.048 s |
| PTX の読み込み（JIT） | **0.076 s** | 0.001 s | 0.076 s |
| 合計 | 0.143 s | 0.057〜0.058 s | 0.128〜0.139 s |

キャッシュ（`CUDA_CACHE_PATH`、既定は `~/.nv/ComputeCache`）の大きさは 92 KB。このマシンで最初に cuInit したとき（ドライバが眠っていた）は、合計 0.26 秒（JIT 0.19 秒）だった。ページロックの確保は別（下の通しの内訳）。

### 通し（`-t6`、CPU と GPU を交互に 5 回、中央値（範囲））

| 構造 | p | L.S. | CPU 秒 | GPU 秒 | GPU / CPU |
|---|---:|---:|---:|---:|---:|
| 2506278 | 2442 | 10 | 26.22（26.18〜26.33） | **16.67（16.62〜16.86）** | 0.64 |
| 2333601 | 1529 | 10 | 8.14（8.10〜8.21） | 6.88（6.85〜7.00） | 0.85 |
| 2023249 | 515 | 20 | 1.88（1.86〜1.90） | 1.91（1.89〜1.93） | 1.02 |
| 2244034 | 344 | 20 | 1.17（1.16〜1.17） | 1.27（1.26〜1.31） | 1.09 |
| 2243923 | 67 | 10 | 0.47（0.47〜0.47） | 0.59（0.58〜0.59） | 1.25 |

サイクルの中の内訳（`probe_gpu_product.py split`。同じプロセスの中の壁時間と、スレッドの時間の合計。1 回ずつ、`-t6`）:

| | 全体 s | `build`（19 回）s | `normal_sums`（11 回）s | うち GPU の `normal_sums_gpu`（10 回）s | 行（スレッドの合計）s | CPU の `block_product`（スレッドの合計）s |
|---|---:|---:|---:|---:|---:|---:|
| 2506278 CPU | 25.74 | 15.89 | 15.06 | – | 19.6 | 66.8 |
| 2506278 GPU | 16.46 | 6.41 | 5.61 | 3.14 | 20.7 | 11.6（最後の su の倍精度の分だけ） |
| 2333601 CPU | 7.87 | 2.97 | 2.67 | – | 5.0 | 9.9 |
| 2333601 GPU | 6.54 | 1.69 | 1.39 | 0.97 | 5.2 | 1.8（同じ） |

- `normal_sums` の 11 回目は最後の su の行列の倍精度（CPU のまま）。2506278 で 5.61 − 3.14 = 2.47 秒、2333601 で 0.42 秒。**GPU の道の全体の 15%（2506278）が、まだ CPU の倍精度の積**。
- GPU の道の中: カードを待つスレッドの時間の合計が 2506278 で 1.29 秒、2333601 で 0.16 秒（スロットが全部使用中のとき。壁時間では 6 スレッドで割って 0.2 秒と 0.03 秒）、スロット（ページロック + カードのバッファ）の確保が 0.25 秒と 0.15 秒（最初のサイクルに集まる）、`Device()` の立ち上げが 0.07 秒と 0.05 秒、D を持ち帰る `finish` が 10 回で 0.10 秒と 0.04 秒、D の確保が 0.09 秒と 0.06 秒。
- 1 サイクルあたり、転送は PCIe の 13 GB/s で約 0.07 秒、カーネルは約 0.09 秒（2 本のストリームで重なる）。実測の `normal_sums_gpu` は 0.31 秒で、**行の生成（6 スレッド）が律速**で、カードには 3 分の 1 の仕事しか無い。カードを待つスレッドの時間の合計 1.3 秒は、10 サイクル × 6 スレッドで 1 回 20 ms ほどの、スロットの空きを待つ瞬間的な待ち。2506278 の全体を決めるのは行の生成の速さで、17 秒を安定して切るなら、ここと最後の倍精度の積を詰める。

## 分かれ目

GPU の道に入る損は 1 回の精密化あたり約 0.12 秒（立ち上げ: `cuInit` 0.01 + context 0.05 + PTX 0.001〜0.076 + python 側の import と確保）で、得は積の CPU 時間と同じだけある。積の CPU 時間は **W = サイクル数 × n × p²**（n は測定の数、p はパラメータ）を、CPU の 1 スレッドあたり約 98 GFLOPS（6 スレッドで 0.59 TFLOPS）で割った値。

> **得 ≈ W / (0.98e11 × スレッド数) − 0.12 秒**。損得なしは W ≈ 7e10（6 スレッド）。0.13 秒以上の得を見込む線は W ≥ 1.5e11。

測って確かめた: 2333601（p = 1529）の L.S. を 1、2、3、5、10 にして、CPU と GPU を 3 回ずつ交互に（中央値）。

| L.S. | 1 | 2 | 3 | 5 | 10 |
|---|---:|---:|---:|---:|---:|
| GPU − CPU（秒） | +0.02 | −0.12 | −0.21 | −0.48 | −1.26 |
| 式の見込み（1 サイクル増えるごとに 0.12 秒） | 0 | −0.12 | −0.24 | −0.48 | −1.08 |

（2333601 の積の CPU の時間は 1 サイクルで約 0.12 秒で、固定の損 0.12 秒と同じ大きさなので、L.S. 1 は損得なしになる。最後の su の倍精度の積は CPU のまま。10 回の差は式より 0.2 秒大きい。理由は調べていない。）損の側の測定: p = 67、344、515 の 3 件と COD の 9 件（p が 12〜281）で、+0.10〜0.14 秒（式の −0.12 と W / 5.9e11 の足し算に合う）。

**「小さい構造は自動で CPU」を決める式**（次の作業）: 精密化を始める前に W = (L.S. のサイクル数) × (測定の数) × p² を作り、`W ≥ 1.5e11 × (スレッド数 / 6)` なら GPU（`-t` が小さいと CPU の積が遅いので線が下がる）。普通の結晶で n は p の 15〜60 倍なので、**目安は p ≥ 約 800（L.S. 10 のとき。サイクル数が 20 なら p ≥ 約 650）**。W に入れる測定の数は、双晶や HKLF 5 では行の数（`lines.n`）に近い。測るのは `kernel.n_rows` と `len(fo)`、サイクル数は L.S. の数（CGLS も同じ）。

p が大きいほど固定の損は小さく見える（2506278 の立ち上げは 0.07 + スロット 0.25 秒）。GPU のカードが速い（またはスレッド数が多い CPU が遅い）ほど線は下がるので、定数 1.5e11 は 1080 Ti と Ryzen 5 3500 での値。別のカードでは、立ち上げの 0.12 秒と CPU の GFLOPS を測り直す。

## 精度

### 積（1 塊）

積の誤差は、同じ float32 の行の倍精度の積を基準にして、√(C_ii C_jj) を単位にした最大の誤差と、フロベニウスノルムの相対誤差（`probe_gpu_product.py capture`。本当の行は、1 スレッド・1 サイクルの CPU の道で、`ssyrk` に入る行（√w を掛けたあとの float32）を塊ごとに写して、メモリの中だけで比べた）。この表の CPU の `ssyrk` は、BLAS の既定のスレッド数のままで呼んだ値。

| 行 | 塊 | 自作（フロベニウス、最大） | cuBLAS `ssyrk` | CPU `ssyrk` |
|---|---|---|---|---|
| 乱数 p = 515 | n = 2048 | （最大だけ）2.7e-7 | 1.6e-6 | 3.7e-7 |
| 乱数 p = 2442 | n = 2048 | 4.0e-7 | 2.2e-6 | 3.8e-7 |
| 乱数 p = 4884 | n = 2048 | 3.4e-7 | 2.4e-6 | 4.6e-7 |
| 2506278 の本当の行 | 最初、10、20、40 番目（0 から数える）と最後の短い塊 | 1.1〜2.0e-7、4.6〜7.2e-7 | 4.6〜7.2e-7、2.2〜5.3e-6 | 0.9〜1.7e-7、3.9〜6.7e-7 |
| 2333601 の本当の行 | 最初、5、10 番目と最後（どれも 2048 行以下） | 0.9〜1.3e-7、3.2〜5.4e-7 | 4.9〜7.3e-7、1.8〜4.1e-6 | 1.2〜1.6e-7、4.8〜7.6e-7 |

自作は CPU の `ssyrk` と同じ大きさ（比は 0.7〜1.2）で、cuBLAS の `ssyrk` の約 1/5。cuBLAS の誤差は、2048 行を 1 本の float の鎖で足した版（試しの B）と同じ 2.0e-6 になる。float32 の行そのものの丸め（行の相対 6e-8）は、3 つに共通で、ここには入らない。

乱数の行の誤差は、n = 256 では 3 つとも同じ値になる。BLAS を 1 スレッドにしたとき（takanawa の `build` の中と同じ）に確かめると、**n ≤ 256 と n = 512 の塊では、自作の積とこの機械の CPU（OpenBLAS）の `ssyrk` がビット単位で同じ**（p = 200〜267 の乱数の行で、n = 4、8、16、32、64、128、256、512。n = 257、384、1000、1024、2048 は 40〜90% の要素が違う）。OpenBLAS が K を 256 ごとの塊に分けて float で足し、自作の 256 行ごとの順と一致するのだと考えられる（OpenBLAS のソースは見ていない）。BLAS が複数スレッドのときは K を分けるので一致しない。別の BLAS（AVX-512、ARM、MKL）でも保証しない。takanawa の通しでは、1 つの塊が 256 行以下になる小さい構造（測定の数が 4096 以下）で、GPU と CPU の結果が同じになる（下の表の組の多くが、印字した桁で CPU の結果と同じ）。

### 通し（倍精度の takanawa との差）

`scripts/dev/compare_single.py`（既定の takanawa と `TAKANAWA_DOUBLE=1`。`fp32.md` の「差の表」と同じ形と道具）を、CPU の単精度（環境そのまま）と GPU（`TAKANAWA_GPU_TRIAL=1`）の 2 通りで、同じ入力・同じ L.S.（0、1、10、CCDC は 0、1、3、10）に回した。入力は `fp32.md` の検証の入力（`out/fp32`）の中から。値は最終構造の x、y、z、占有率、U の差の最大（倍精度の su で割る）、su は最後の行列から作った su の相対の差の最大、R1(gt)・wR2・GooF は絶対の差の最大。最大の値（全部の L.S. の中）:

| 入力の組 | CPU 単精度: 値 su | su 相対 | R1、wR2、GooF | **GPU: 値 su** | **su 相対** | **R1、wR2、GooF** |
|---|---:|---:|---|---:|---:|---|
| CCDC の 2 件 | 1.2e-5 | 5.7e-6 | 1.3e-9、1.1e-9、8.4e-9 | 1.3e-5 | 5.5e-6 | 1.2e-9、1.0e-9、8.9e-9 |
| COD の deposit 13 件（P1 の 2023249 と 2023477、P2₁ 系の 2023475 と 2023575 を含む） | 4.9e-5 | 1.5e-6 | 8.2e-9、4.4e-10、1.9e-8 | 4.9e-5 | 1.5e-6 | 8.2e-9、6.0e-10、1.9e-8 |
| 双晶（2243787 の TWIN） | 7.0e-6 | 1.8e-7 | 1.9e-10、1.0e-10、8.5e-10 | 7.0e-6 | 1.8e-7 | 同じ |
| HKLF 5（2023091、2023092） | 9.5e-6 | 1.6e-6 | 8.0e-10、5.2e-10、3.4e-9 | 7.6e-6 | 1.6e-6 | 8.0e-10、3.3e-10、3.4e-9 |
| EXTI（2243787 と 2023477） | 2.0e-5 | 4.3e-7 | 5.1e-10、1.6e-9、3.4e-8 | 2.0e-5 | 3.1e-7 | 7.5e-10、1.6e-9、3.5e-8 |
| CGLS 10（2023249） | 9.4e-6 | 8.6e-7 | 1.0e-9、3.1e-10、5.2e-9 | 8.0e-6 | 8.6e-7 | 8.4e-10、3.2e-10、5.2e-9 |
| restraint（2023249） | 6.4e-6 | 9.2e-7 | 1.8e-9、8.2e-10、8.1e-9 | 6.3e-6 | 9.7e-7 | 1.7e-9、7.5e-10、8.3e-9 |
| 自由占有率（2243994） | 8.5e-6 | 9.3e-7 | 5.3e-10、1.1e-10、6.3e-11 | 同じ | 同じ | 同じ |
| SWAT | 3.7e-6 | 5.5e-8 | 1.8e-10、6.1e-10、4.5e-9 | 同じ | 同じ | 同じ |
| **全部** | **4.9e-5** | **5.7e-6** | **8.2e-9、1.6e-9、3.4e-8** | **4.9e-5** | **5.5e-6** | **8.2e-9、1.6e-9、3.5e-8** |

- 全部の行で単精度のまま終わった（倍精度に落ちた行は無い）。収束までのサイクル数（shift が 1e-3 su を下回る回）は CPU 単精度と倍精度で全部同じ（`cycles mismatch: []`）。**GPU の最大は、どの入力の組でも CPU の単精度の最大の 1.1 倍以内**（「3 倍以内」の合格の線の中）。値 0.005 su、su 0.1% の目安（spec §2、`fp32.md`）より 2 桁以上小さい。
- 差の表の出力: `~/tmp/tk/gpu/cmp_gpu.md` と `cmp_cpu.md`（git の外）。2243787_twin の L.S. 0 は TWIN が L.S. 1 以上を求めるので両方とも拒否。
- 見えない所: 測定が 4096 以下の小さい構造（塊が 256 行以下）では CPU と GPU の結果が同じなので、この表で GPU と CPU が違うのは大きい塊のある構造（CCDC 2 件、2023091、2023249 とその CGLS・restraint、2023475、2023477、2023600、2243787 とその EXTI、2244034）だけで、そこで GPU と CPU の積が別の足し方になる（上の「積」）。
- shelxl との比べは、この作業に要らない（持ち主の指示）。次の作業（`--gpu` を入れたあと）で、CPU の単精度と同じ試験を回す。

## 決まった値になるか

`-t1`、`-t2`、`-t6` と、同じ `-t6` の 5 回（2333601。7 回の実行）、2506278 は `-t1`、`-t2`、`-t6` の 2 回（4 回の実行）で、`TAKANAWA_GPU_TRIAL=1` の `.res`、`.lst`、`.fcf` を、時刻と実行ごとの行（`started at`、`finished at`、`elapsed time`、`created by takanawa`、`Memory required`、`Maximum memory`、`Command line parameters`、`Running N threads`、時間の表の行）を除いて比べた: **全部、0 行の違い**。

- 1 つのスレッドだけが GPU に命令を出し、塊の順番（`InOrder`）に、コピー・カーネルの順で入る。D の 1 つの要素は 1 つのスレッドブロックだけが書き、atomic は無いので、和の順は固定している。
- 単体試験（`tests/unit/test_gpu_trial.py`）: `workers` を 1、2、3、6、6 にした `normal_sums` の積がバイト単位で同じ、float の範囲を出た塊が混ざっても同じ。
- 1 つ注意: p が 800 を超えると、コレスキー分解と逆行列を BLAS が `-t` のスレッドで作るので、`-t` で `.res` の最後の桁が変わることが CPU の道でもある（spec §3）。GPU の試験の 2333601（p = 1529）と 2506278（p = 2442）では、**`.res`、`.lst`、`.fcf` が `-t1` と `-t6` で同じだった**（この BLAS では）。GPU の部分（和）は `-t` に依らない。

## 確かめた文書

CUDA 12.9.1 の文書（`docs.nvidia.com/cuda/archive/12.9.1/`）と、インストールした `cuda.h`（12.9）で確かめた。

（節の名前は文書の見出し。文書の本文は `scratchpad/cudadocs/` と `drvapi/` に字にして読んだ）

| 文書 | 節 | 確かめたこと | 効いた所 |
|---|---|---|---|
| Driver API | Initialization（`cuInit`） | 引数は 0 だけ。ほかの関数より前に呼ぶ。呼ばないと `CUDA_ERROR_NOT_INITIALIZED` | `gpu.driver()` |
| Driver API | Primary Context Management | `cuDevicePrimaryCtxRetain` の context は release まで有効で、`cuCtxCreate` と違い**スタックに積まれない**。`Release` は retain 済みのものだけ。最後の参照を外すと reset。`SetFlags` の下位 3 ビットが待ち方（`CU_CTX_SCHED_AUTO` の既定は context の数が CPU より少なければ spin） | primary context を使い、待つスレッドが眠る `BLOCKING_SYNC` を選んだ |
| Driver API | Context Management（`cuCtxSetCurrent`） | 呼んだ CPU スレッドに結び付く。NULL で外す | `Device.bind`（スレッドごと） |
| Programming Guide | 21 Driver API、21.1 Context、21.4 Interoperability | 1 つのホストスレッドが同時に current にできる context は 1 つ。無いと `CUDA_ERROR_INVALID_CONTEXT`。primary context は runtime と共有（cuBLAS の比べが同じ context で動く） | 作業スレッドから呼ぶときの扱い、cuBLAS の比べ |
| Programming Guide | 6.2.1 Initialization | primary context は**アプリの全ホストスレッドで共有** | 1 つの context を全スレッドで使う |
| Programming Guide | 6.2.8.5 Streams | ストリームは「（別のホストスレッドが出してもよい）命令の列」で、**同じストリームの中は順に実行、別のストリームとは順不同** | 命令を出すのは 1 スレッドずつ・塊の順。イベントで 2 本のストリームの順を付ける |
| Driver API | API synchronization behavior | ピンドメモリ → カードの `Async` は完全に非同期。ページ可能なメモリはホストに対して同期になりうる。カーネルの起動は非同期。memset の `Async` は常に非同期 | 行を直接ページロックに書く設計 |
| Driver API | Stream synchronization behavior | レガシーの既定のストリームは、ブロックする他のストリームと暗黙に同期する。`CU_STREAM_NON_BLOCKING` は同期しない | 2 本とも `CU_STREAM_NON_BLOCKING` |
| Driver API | Memory Management（`cuMemHostAlloc`、`cuMemFreeHost`、`cuMemGetInfo`、`cuMemsetD32Async`） | ページロックは控えめに（システムが遅くなる）。旗は PORTABLE、DEVICEMAP、WRITECOMBINED（WC は CPU が読むと遅い: 使わない）。解放は `cuMemFreeHost`。`cuMemsetD32Async` の N は 32 ビットの値の数（文書: 「N 個の 32 ビットの値」）。`cuMemGetInfo` は current context の空き | スロット数を絞る、旗なし、`2 p²` ワードの memset |
| Driver API | Module Management（`cuModuleLoadDataEx`）と Data types の `CUjit_option`、`CUresult` | 画像は cubin、fatbin、または **NULL 終端の PTX**。ログのバッファは `CU_JIT_INFO/ERROR_LOG_BUFFER`（3〜6）。失敗は `CUDA_ERROR_INVALID_PTX`（218）、`CUDA_ERROR_UNSUPPORTED_PTX_VERSION`（222: 新しい toolchain の PTX）、`CUDA_ERROR_NO_BINARY_FOR_GPU` | `Device._load_module` のエラーの文 |
| Driver API | Execution Control（`cuLaunchKernel`） | 引数は「各引数の値へのポインタ」の配列。起動はホストに対して非同期 | `Device.launch` |
| `cuda.h`（12.9） | `#define` | `cuMemAlloc` → `cuMemAlloc_v2` など（上の 10 個）。`CUdeviceptr` は 64 ビットでは `unsigned long long`。**`__CUDA_API_PER_THREAD_DEFAULT_STREAM` を付けない限り**`_ptsz` の名は付かない | `_FUNCTIONS` の名前と型 |
| Programming Guide | 6.1.1.2 Just-in-Time Compilation、6.1.3 PTX Compatibility、6.1.4 Application Compatibility | PTX は**同じ計算能力以上の**カードへドライバが読み込み時に翻訳する。翻訳はキャッシュされ、ドライバを替えると無効になる。将来のカードで動くのは PTX だけ | `compute_61` の PTX 1 つ |
| Programming Guide | 22 CUDA Environment Variables（Table 31） | `CUDA_CACHE_PATH`（既定は Linux で `~/.nv/ComputeCache`、Windows で `%APPDATA%\NVIDIA\ComputeCache`）、`CUDA_CACHE_DISABLE`、`CUDA_CACHE_MAXSIZE`（既定 1 GiB）、`CUDA_VISIBLE_DEVICES`、`CUDA_DEVICE_ORDER`（`FASTEST_FIRST` が既定、`PCI_BUS_ID`） | 立ち上げの測り方、複数 GPU |
| nvcc 12.9 ユーザーガイド | 4.2.7.11 `--fmad`、4.2.7.1 `--gpu-architecture`、4.2.2.10 `--ptx`、`--compiler-bindir` | `--fmad` は既定が true で、乗算と加算を FMA にまとめる。`-use_fast_math` も true にする | `-fmad=false`。`-use_fast_math` は使わない |
| Programming Guide | 17.2 Intrinsic Functions | `__fadd_rn`、`__fmul_rn`、`__dadd_rn` は**コンパイラが FMA にまとめない** | 源の中の足し算 |
| Floating Point and IEEE 754 | 4.3 Controlling Fused Multiply-add | FMA を止めるには丸めを指定した intrinsic で書く | 同上 |
| PTX ISA 8.8 | `add`、`mul` の節、Release History | 丸めの指定が無い mul/add は FMA にまとめられうる（指定のある `add.rn` は保守的に扱われる）。sm_60/61/62 は PTX ISA 5.0 から。**PTX ISA 8.8 は CUDA 12.9（ドライバ r575）の版** | PTX の中を数えた（`fma.rn.f32` 512、`add.rn.f32` 64、`add.rn.f64` 33、丸め指定なし 0）、最低のドライバの注意 |
| Installation Guide 12.9 | 2.3 Host Compiler Support Policy | Linux x86_64 の gcc は 6.x〜14.x | 機械の gcc 15.2 は新しすぎるので conda-forge の gcc 14.4 |
| CUDA 13.0 Release Notes | 2.6.2 Deprecated Architectures | Maxwell・Pascal・Volta の**オフラインのコンパイルとライブラリは 13.0 で削除**、12.x では引き続き可能 | CUDA 12.9 を使う（D-156） |
| Driver API | Device Management（`cuDeviceGetAttribute`）と Data types の `CUdevice_attribute` | 属性の意味（SM 数、クロック kHz、メモリクロックとバス幅、計算能力、計算モード、非同期エンジンの数、統合 GPU） | 複数 GPU の見積もり |

**確かめられなかったこと**: Driver API の関数が複数のスレッドから同時に呼べることを明言する文は、12.9.1 の Driver API と Programming Guide の中に見つからなかった（ストリームが複数のスレッドから命令を受けることは書いてある）。実装は、共有のストリームへの命令を 1 スレッドずつ（`InOrder` の中）にし、割り当てとイベントの待ちだけを複数のスレッドから呼ぶ。繰り返した実行（上の「決まった値」）で問題は出ていない。

## 良い方の GPU の決め方の案（GPU が 2 枚以上あるとき）

文書で確かめた事実（上の表）:

- ドライバが数える順序は、`CUDA_DEVICE_ORDER`（既定 `FASTEST_FIRST`: 「簡単な見積もりで速い順」。`PCI_BUS_ID`: バスの番号順）と `CUDA_VISIBLE_DEVICES`（番号か UUID の列。見える GPU とその順を決める。無効な番号より後は見えない）で決まり、ドライバが読む（Programming Guide 22）。takanawa は設定を変えずに尊重する: 使う人がカードを選ぶ道が残る。
- `cuDeviceGetAttribute` は **context を作らずに**、SM の数、クロック（kHz）、メモリのクロックとバス幅、計算能力、計算モード、非同期エンジンの数、統合 GPU かどうかを返す。`cuDeviceTotalMem` で全メモリも分かる。**空きメモリは context を作らないと分からない**（`cuMemGetInfo` は current context が要る）。context は 1 枚あたり 0.05 秒と約 160 MiB。
- PCIe のリンクの幅と世代は、ドライバ API では分からない（NVML か sysfs が要る）。

実装した見積もり（`gpu.Info`、`gpu.best_device`）: FP32 の公称の速さ = SM 数 × 1 SM の FP32 コア数（計算能力の表: 6.1 は 128、7.x は 64、8.0 は 64、8.6 以降は 128）× 2 × クロック。1080 Ti で 11.3 TFLOPS（実測の最大の cuBLAS は 10.3）。

**おすすめの決め方**:

1. 使えない物を除く: 計算能力 6.1 未満（PTX の対象）、計算モードが PROHIBITED、統合 GPU（ホストとメモリを共有）。
2. 並べる: FP32 の公称（大きい順）、同じなら全メモリ（大きい順）、同じならドライバの番号（小さい順）。この積は FP32 の演算と PCIe の転送が律速（1080 Ti で p = 2442 の 1 塊が、転送 1.5 ms、カーネル 2.1 ms）なので、FP32 の見積もりが一番合う指標。メモリの帯域は D の読み書き（カーネルの 13%）だけに効く。
3. 1 位から context を作る。作れない（計算モードが EXCLUSIVE_PROCESS で別のプロセスが使っている、メモリ不足）か、`cuMemGetInfo` の空きが必要量（D + スクラッチ + スロット + 余裕 256 MiB）に足りなければ、次の順位へ。どれも駄目なら CPU（画面と .lst に理由）。1 回の精密化で使うのは 1 枚（D-156）。
4. 見積もりが外れる場合: x4 のスロットの速いカードは、x16 の遅いカードに転送で負けうる。最初に 64 MiB の転送を 1 回測れば分かる（0.01 秒）が、上の 2 枚を同時に context に出す必要がある。**次の作業で、2 枚の機械で確かめてから決める**（この機械は 1 枚）。
5. 利用者向けの逃げ道: `CUDA_VISIBLE_DEVICES` でカードを 1 枚に決められる（ドライバが処理する）。

テスト: 1 枚の機械では `best_device()` が 1080 Ti を返すことだけ確かめた（`tests/unit/test_gpu_trial.py`）。2 枚以上の機械で順位づけは試していない。

## 次の作業への注意

（試作の終わりに書いた。1〜3、6、10、12 は製品で済んだ: 下の「製品に入れた形」。4、5、7〜9、11 は変えていない。）

1. **PTX の渡し方**: 製品は `src/takanawa/_product.ptx`（`scripts/build_ptx.sh`。git の外）を読む。実行ファイルに PTX を入れるには、(a) 生成した PTX（約 54 KB の文字）を git に入れる（CI に nvcc が要らない。源との一致は、nvcc のある機械で作り直して比べる）、(b) CI で conda-forge の `cuda-nvcc=12.9` と `gxx_linux-64=14` を入れて作る、の 2 つ。持ち主の決め。
2. **最低のドライバ**: PTX の先頭は `.version 8.8`（CUDA 12.9 の版）で、これを読めるドライバは **r575 以上**（PTX ISA の Release History）。古いドライバは `CUDA_ERROR_UNSUPPORTED_PTX_VERSION` を返す（それも「使えない理由」にして CPU に戻る）。`.version` の行を `5.0`（sm_61 が入った版）に書き換えた PTX も、ptxas が通り、ドライバ 580 で同じビットの結果を返した（`.version 7.0`、`6.0`、`5.0`）。ただし古いドライバ（r450 など）と新しいカードでは確かめていない。書き換えるかは、古いドライバの機械で確かめてから。
3. **起動の 0.12 秒と 0.25 秒**: `cuInit` + context + PTX（キャッシュが無いと 0.076 秒）は、`--gpu` のとき**プログラムの最初に別スレッドで始める**と、入力の読み込みと重なる。ページロックのスロットの確保（2506278 で 0.25 秒）も、最初のサイクルの前に別スレッドで始められる。
4. **最後の su の行列（倍精度）が CPU で 2.5 秒**（2506278 の全体の 15%）。GTX 1080 Ti の倍精度は CPU の 6 スレッドと同じ程度（D-137 の見積もり）で、この試作では GPU に移していない。17 秒を安定して切るなら、行の生成と、ここが残る。
5. **`Memory required` の行**: `.lst` の `Memory required = 0 / N / 0` と `Maximum memory` は、プロセスの最大の常駐メモリ（`ru_maxrss`）を測った値で、GPU の道では約 80 MB 増える（2333601 で 377 → 454 MB。ページロックと CUDA の context）。`Memory required` の行は実行ごとに違う行として扱われている。
6. **`--gpu` の画面と .lst の文**（D-156）: `unavailable()` が理由を文で返す。必要な文面は、使えない（理由）と、小さいので CPU（W と線）の 2 つ。`normal_sums_gpu` が `None` を返したとき（ドライバのエラーを含む）に、その理由を `LOG.debug` ではなく利用者に出す道を作る。今は DEBUG のログだけ。
7. **スロットの数**: スレッド数 + 2。1 つのスレッドが自分の番の塊を作っているあいだ、ほかが先の塊を持っていると、順番の塊のために追加のスロットが作られる（`InOrder.buffer`）。2506278 で 8 + 数個。メモリの上限（`threads_that_fit`）は CPU の式のまま。GPU の道ではスレッドごとの部分行列が要らないので、もっと緩くできる。
8. **`n ≤ 2048`**: `block_size` が 2048 を上限にしているのでスロットも 2048 行。カーネルは任意の n を扱うが、float の 256 行ごとの和の構造と CPU との比べ（n ≤ 256 と 512 でビットが同じ）は、塊の大きさに依る。
9. **D を持ち帰る形**: p × p の double 全部（8p² バイト）を 1 サイクルに 1 回 `cuMemcpyDtoH` している（p = 2442 で 48 MB、0.01 秒。`finish` が 10 回で 0.10 秒）。p = 10000 では 800 MB（測っていない。ページ可能なメモリへは 10 GB/s で 0.1 秒の見込み）。上三角だけをカードで詰めて送り、`tk_reduce` に詰めた形を読ませれば半分になるが、C++ の版（`tk_version` 7）が替わる。p の大きい入力で必要になってから。
10. **Windows**: `nvcuda.dll` を `ctypes.CDLL` で開く道は書いたが、動かしていない。WDDM の TDR（約 2 秒の応答の制限）に対しては、カーネルの 1 回が p = 10000 で 28 ms なので十分に短い。
11. **GPU のクロック**: 1080 Ti は P8 から上がるのに 1 秒ほどかかり、実行ごとに速さが 10% ほど揺れる。時間の合格の線（17 秒）は、揺れの外の 0.3 秒の余裕しかない。
12. **試験**: `tests/unit/test_gpu_trial.py`（GPU の無い機械で通る 5 件、GPU の機械で動く 10 件）。次の作業で `--gpu` を入れたら、小さい構造は CPU に行くことと、`-t` に依らないことを、shelxl との比べ（CPU の単精度と同じ試験）の中に入れる。

### spec へ入れるとよい文（英語の案。spec は書かない）

- D-156: *The kernel adds the products of a block of rows in chunks of 256 rows with `fmaf` and adds the chunks in a float total in order of the chunks (the float product of OpenBLAS's `ssyrk` is also in chunks; one chain of 2048 rows is five times less accurate), then adds the total to the double sum on the card. For a block of at most 256 rows, or 512, the bits are those of OpenBLAS's single-thread `ssyrk`.*
- D-156 / §3: *The GPU is used when W = (number of cycles) × (number of measurements) × p² is at least 1.5e11 (6 threads), where the time that it saves, W / 5.9e11 s, covers its fixed cost of 0.12 s (measured on a GTX 1080 Ti and a Ryzen 5 3500: break-even at W = 7e10).*
- §12 (memory): *With p parameters the card holds 16 p² bytes (D and the scratch for a block made again in double) and 65 536 p bytes (eight slots) plus its context (about 160 MiB): 650 MiB at p = 4884.*
- §11 or D-156: *PTX 8.8 needs a driver of r575 or newer (CUDA 12.9's); older drivers say CUDA_ERROR_UNSUPPORTED_PTX_VERSION and takanawa goes on with the CPU.*

## 製品に入れた形（`takanawa --gpu`、2026-12-23）

試作（上）を、`--gpu` という引数で使える製品の機能にした。ブランチ `feat/gpu-product`。CCDC の値は書かない（構造の番号で指す）。入力と結果は Linux の `~/tmp/tk/gpu2/`（git の外）。

### 要約

- **使い方**: `takanawa name --gpu`（名前の前でも後でもよい。`-t` などと一緒に使える。`.ins` に行は足さない）。`--gpu` の綴りはこれだけ（`--GPU`、`--gpu=1`、`-gpu` は ` ** Bad command line **`、終了コード 1。2 回書くのは 1 回と同じ）。環境変数 `TAKANAWA_GPU=always` は `--gpu` と同じで、小さい構造も GPU で作る（試験のため。試作の `TAKANAWA_GPU_TRIAL` は無い）。
- **`--gpu` 無しは 1 バイトも変わらない**: main（50c3ff3）と、COD の 18 件と CCDC の 2 件（2333601、2506278）で、`.res`、`.lst`、`.fcf`、画面、終了コードを、時刻・時間・メモリの行を除いて比べた: **20 件全部で同じ**（`-t6`、`~/tmp/tk/gpu2/identity.py`）。`.lst` の `GPU:` の行の置き場を替えたあと（a3b6635）の最後のコミット（75e8528）でもう一度回して、20 件全部で同じ（`identity2.log`）。
- **時間**（最後のコミット 75e8528、機械を 1 人で使って、`-t6`、CPU と GPU を交互に 5 回（小さい 3 件は 10 回）、中央値。「時間の表」）: 2506278 は **26.39 → 16.89 秒**（GPU 16.86〜17.04。**17 秒の線を超えた 1 回（17.04）がある。中央値は線の中**。同じ機械の前日の測り（22:23）は GPU 16.73〜16.78、CPU 26.03〜26.46 で、今回は CPU も中央値で 0.08 秒遅い: 機械の揺れの範囲）、2333601 は 8.21 → 6.94 秒。小さい 3 件（COD の 2023249、2244034、2243923）は、10 回ずつの中央値で `--gpu` 付きと無しが**同じ**（差 0.00、−0.01、0.00 秒。許す線は 0.03 秒）。CCDC 2530724（L.S. 10、p = 6611）は CPU 244 秒、GPU 160 秒（1 回ずつ）。
- **ドライバ**: PTX は CUDA 12.0 の nvcc で作り（`.version 8.0`）、**r525 以上**（Linux 525.60.13、Windows 527.41）で読める。12.9 の版（`.version 8.8`、r575 以上）と PTX は `.version` の行以外は同じで、580 のドライバで 4 通りの形の積の SHA-256 が一致し、速さも同じ。
- **PTX は git に入れる**（`src/takanawa/product.ptx`、54,222 バイト）。頭の注釈に `product.cu` の SHA-256（改行を LF にして）、nvcc の版、命令を書き、`tests/unit/test_gpu_ptx.py` が源と合わないと落ちる。

### 文面（実物）

`.lst`（画面には出さない）:

```
 GPU: NVIDIA GeForce GTX 1080 Ti (product of the normal equations)
 GPU: not used, the CPU is faster for a structure of this size
 GPU: not used, there is no least-squares cycle (L.S. 0)
 GPU: not used, the product is made in double precision (DAMP 0.5 is below 0.7)
 GPU: not used, the product is made in double precision (TAKANAWA_DOUBLE is set)
```

画面と `.lst`（使えないとき、途中で失敗したとき。Olex2 が `Warning` を含む行をオレンジの警告にするので、takanawa の他の警告と同じ ` ** Warning: ... **` の形にした）:

```
 ** Warning: --gpu: no GPU used (macOS has no CUDA driver); the CPU does the work **
 ** Warning: --gpu: no GPU used (the NVIDIA driver (libcuda.so.1) is not installed); the CPU does the work **
 ** Warning: --gpu: no GPU used (the NVIDIA driver is too old for the kernel (PTX 8.0, driver r525 or newer is needed)); the CPU does the work **
 ** Warning: --gpu: no GPU used (cuMemAlloc (18 MB): CUDA_ERROR_OUT_OF_MEMORY (out of memory)); the CPU does the work **
 ** Warning: --gpu: the GPU failed in the product of cycle 2 (cuLaunchKernel: CUDA_ERROR_LAUNCH_FAILED (unspecified launch failure)); the CPU does the rest of the work **
```

`Command line parameters` の行の終わりに ` --gpu`（付けたときだけ。`TAKANAWA_GPU=always` では付けない）。

**場所**: `.lst` の頭（`Command line parameters` の近く）には置けない。カードの名前は取れても、**使うか使わないか（小さいか）が決まるのは、.ins と .hkl を読んで模型を作ったあと**（p、測定の数、サイクル数が要る）で、その時には頭の部分（枠、`Command line parameters`、`Running N threads`、.ins のエコー）は書き終わっている（`.lst` は先頭から順に書くファイル。あとで書き直すと、途中で止まったとき見かけが壊れ、Windows では 2 つの handle で同じファイルを触る）。そこで**最初のサイクルの前**（`Default effective X-H ...` の表のあと、` Least-squares cycle   1 ...` の前。前後に空行 2 つ）に置いた。GPU を使う run では、その場所はカードの名前が決まる最初の和の計算の時、小さい構造では `gpu.plan`（最初の評価の前）の時で、どちらもサイクルの最初の行より前。警告は takanawa の他の警告と同じ作り（直前の行との間に空行 1 つ）。画面では、警告は最初の `wR2 = ... before cycle 1` の前に出る。

GPU の行（`Listing.lst_note`）は、見出しの空行 2 つのうちの 1 つを後ろの空行として借りる。**借りるのは、行の前に空行を実際に書いたときだけ**（直前の行が ` ** ` の警告のときは、空行を書かないので借りない。借りると、shelxl の 2 つの行の間の空行が 1 つ減る）。借りた空行を取る見出しが来ないまま run が止まるとき（GPU の行のあと、最初のサイクルで止まる）は、終わりの枠の前に借りを返す（`Listing.end_borrowing`）。そうしないと、終わりの枠の前の空行が 1 つ少なくなる。

### PTX: CUDA 12.0 の nvcc

conda-forge の `cuda-nvcc=12.0`（12.0.76）と `gxx_linux-64=12`（12.4.0）、`cuda-cudart-dev=12.0` を `.tools/cuda120`（git の外、`env/` には何も足さない）に入れて作った。`scripts/build_ptx.sh` が既定でこれを使う。12.9 の PTX との違いは **`.version` の行（8.0 と 8.8）と `tk_config` の初期値の書き方（0 を明示するか）だけ**。命令の数も同じ（`fma.rn.f32` 512、`add.rn.f32` 64、`add.rn.f64` 33、丸めの指定の無い `add`、`mul` は 0）。

- **ビット**: 580 のドライバで、12.9 の PTX と 12.0 の PTX で、乱数の行の積（n × p = 2048 × 515、1000 × 2442、300 × 130、2048 × 4884、どれも 3 塊）の SHA-256 が 4 つとも一致（`~/tmp/tk/gpu2/ptxcmp.py`）。
- **速さ**: p = 2442 の 1 塊（転送を含む）が 12.9 で 3.35〜3.99 ms、12.0 で 3.34〜3.84 ms（ほかの作業が動いていて ±10%。差は見えない）。通しは 2506278 が 16.73〜16.78 秒（12.0 の PTX）で、試作（12.9）の 16.62〜16.86 秒と同じ。
- **ドライバ**: PTX ISA 8.0 の Release History に「PTX ISA 8.0: CUDA 12.0, driver r525」（`docs.nvidia.com/cuda/archive/12.0.0/parallel-thread-execution/`）。CUDA 12.0 の Release Notes の表に、NVIDIA Linux Driver 525.60.13、NVIDIA Windows Driver 527.41。これより古いドライバは `CUDA_ERROR_UNSUPPORTED_PTX_VERSION`（222）を返し、`the NVIDIA driver is too old for the kernel (PTX 8.0, driver r525 or newer is needed)` の理由で CPU に戻る（偽のドライバで試験）。**`.version` の行だけを手で書き換えることはしない**。
- **ptxas が命令の順を替えない**ことは試作と同じ理由づけ（PTX が `.rn` を付けた演算だけ）で、`test_the_ptx_fixes_the_order_of_the_additions` が PTX の中の `add`、`mul`、`fma`、`sub` に `.rn` が付いていること、`atom`、`red` が無いことを毎回見る。
- 出力の PTX に NVIDIA のコードの本体（libdevice の関数）は入らない（`.func` が無い。`fmaf` など `.rn` の命令だけ）。

### 立ち上げ: 小さい構造に損をさせない

カードは、入力を読むのと重ねるため、プログラムの最初に別スレッドで開く案（持ち主の案）を、**そのとおり作って測った**。結果、**小さい構造が 0.05 秒損をした**（COD の 2243923、2244034、2023249 の 3 件とも +0.050〜+0.055 秒、`-t6`、10 回ずつの交互。許す線は 0.03 秒）。

| 1 回の run の壁時間（COD 2243923、`-t6`、中央値） | 秒 | 差 |
|---|---:|---:|
| `--gpu` 無し | 0.470 | |
| カードを最初に開く（`cuInit`、context、PTX） | 0.524 | +0.054 |
| そのうち、最後のカードを返す `close` を外す（`atexit` を外す） | 0.520 | +0.050 |
| `cuInit` だけ（context 無し）を最初に | 0.498 | +0.026 |
| 最後に `os._exit`（Python の後始末を飛ばす） | 0.479 | +0.007 |

損の中身は、**`job.run` の中ではなく、プロセスの終わり**（スクリプトの終わりからプロセスの終わりまで: CPU 0.046 秒、`--gpu` 0.095 秒。`cuInit` だけで +0.024 秒、context で +0.05 秒）で、ドライバが開いている間は Python の後始末が遅くなる。カードを返す `close`（0.025 秒）を外しても 0.01 秒しか減らない。`cuInit` は 0.04 秒、context は 0.05 秒、PTX の読み込みは（キャッシュがあれば）0.001 秒で、`job.run` の中ではほとんど隠れる（+0.007 秒）。

そこで**カードを開く時を、構造が分かったときに替えた**。`job.refine_files` の、最初の評価（`Refinement.evaluate`）の前に、`gpu.plan(サイクル数, p, 測定の数, スレッド数)` を呼ぶ。

- 小さい（W = サイクル数 × 測定の数 × p² が 1.5e11 × スレッド数 / 6 より小さい）なら、**カードに一切触らない**（`.lst` に 1 行）。損 **+0.000 秒**（COD の 3 件、10 回ずつの中央値）。
- 大きいなら、その時にカードの context と PTX を別のスレッドで作り始める。最初の和（`normal_sums`）までの時間は、2506278 で **0.6 秒**（Linux。`plan` が 1.53 秒、最初の和が 2.15 秒。Mac の M1 では最初の評価が 0.4 秒）で、context と PTX は 0.067 秒（キャッシュがあるとき。キャッシュが無いと 0.14 秒、ドライバが眠っていた最初の起動で 0.4 秒）なので、**待たない**。2506278 の通しは 16.76 秒で、プログラムの最初に開く版と同じ。
- ドライバのライブラリが開けるかどうか（Linux は `dlopen`、1 ms。Windows は System32 の `nvcuda.dll`）だけは、最初に見る。Mac では、構造の大きさによらず、「使えない」の警告が出る（`L.S. 0` でも）。
- `gpu.begin("driver")`、`gpu.begin("card")` で、最初に始める版（持ち主の案）に戻せる（試験にある）。既定は `gpu.EARLY_STAGE = None`。

**ページロックの置き場（スロット）を裏で確保する案は入れない**（測って、効かない）。2506278 で、スロット 8 個の確保は、最初のサイクルで 6 つのスレッドが同時にやり（壁時間 0.09 秒、各 0.03〜0.04 秒）、全部で 0.24 秒のスレッドの時間。先に確保するには p が要り、p が分かる時（`plan`）から最初の和までは 0.6 秒だが、スロットを作るスレッドは行を作るスレッドと同じ数のコアを取り合う。得は多くても 0.09 秒（全体の 0.5%）。

### 小さい構造の判定

`gpu.is_small`: W = サイクル数 × 測定の数 × p² < 1.5e11 × (スレッド数 / 6)。試作の式のまま。サイクル数は `L.S.` の数（CGLS も同じ。CGLS は小さい構造の判定には入るが、単精度の積を作る run なので GPU を使う。指示にあった「CGLS は単精度の積を 1 回も作らない」は、takanawa の CGLS ではそうでない: spec §8.1 のとおり CGLS の 1 サイクルも L.S. と同じ全行列を解く）。単精度の積を 1 回も作らない run: `L.S. 0`、`DAMP` が 0.7 より小さい、`TAKANAWA_DOUBLE=1`、C++ のカーネルか BLAS の `ssyrk` が無い、または**カーネルがその入力を受け付けない（`native_rows.usable` が偽。HKLF 5 や双晶の行に Debye-Waller の補正が付く、SHELXL のものでない重み、など。その run は単精度の行を作らない）**は、`plan` が先に見て、カードに触らずに `.lst` に理由（`no C++ kernel for this input`）を書く（`job.refine_files` が `native_rows.usable(refinement.ls)` を `gpu.plan` に渡す）。最初のサイクルが倍精度に落ちて、単精度の和が 1 回も作られなかったときは、サイクルが終わった時に `.lst` に書く（`gpu.end_cycles`）。

### 良い方の GPU

試作の案のとおり（`gpu.ranked`）: 計算能力 6.1 未満、計算モードが PROHIBITED、統合 GPU を除き、FP32 の公称の速さ（SM 数 × 1 SM のコア数 × 2 × クロック）の大きい順、同じなら全メモリ、同じならドライバの番号。`CUDA_VISIBLE_DEVICES` と `CUDA_DEVICE_ORDER` はドライバが読むので、takanawa は設定も変更もしない（試験で環境が変わらないことを見る）。**統合 GPU を除く判定は試作では書いただけで入っていなかった**（`integrated` を見ていなかった）ので入れた。

1 位でカードが開けない（context が作れない: 別のプロセスが独占している、PTX を読めない）、または空きメモリが足りないときは、次の順位へ進む（`gpu.device`、`gpu.product`）。足りないかどうかは、構造が分かってからの `gpu.memory_needed` = D とスクラッチ（8p² ずつ）+ スロット（スレッド数 + 2 個の 4 · 行数 · p バイト。**塊の数より多くは数えない**: 1 つの塊は 1 つのスロットしか取らず、3 塊の構造は 3 つ）+ 余裕 256 MiB と、`cuMemGetInfo` の空きの比べ（context を作らないと空きは分からない）。**空きを測る前に、使い回せない古い `Product`（p か行数が替わった）を閉じる**（`L.S. n nrf` の遅れた ANIS で p が増えるとき、古い `Product` が持つ D の分だけ空きが足りなく見えて、空きがあるのに CPU に落ちた）。どれも駄目なら、1 つの警告に、それぞれの理由を `カードの名前: 理由` で並べる（カードが 1 枚のときは名前を付けない）。1 位を開いたあとで 2 位に替わるときは、1 位の context を返してから開く。**2 位が開けなくても 3 位以下を試す**（名前を指して開く `device(info)` は、失敗しても `disable` しない。`disable` は名前なしの探し方（`device()`）が全部駄目だったときだけで、`product` が全部駄目だったときは `choose` が警告 1 行にする）。

偽のドライバ（`tests/unit/gpu_fake.py`。ドライバの関数を ctypes の呼び出しと同じ引数で受ける Python の表）で、**2 枚と 3 枚の機械**（速さの順、メモリの順、番号の順）、**1 枚目が満杯**（空きが足りなくて 2 枚目へ。1 枚目の context が返っている）、**1 枚目が古い**（計算能力 6.1 未満で除く）、1 枚目の context が作れない、どれも駄目、を試験した。**3 枚の機械で、1 枚目の空きが足りず 2 枚目が開けないとき 3 枚目になること**も試験した（`test_a_third_card_is_tried_when_the_second_cannot_be_opened`）。**本物の 2 枚の機械では試していない**（この機械は 1080 Ti だけ）。

### 待ちの上限

ドライバの `cuStreamSynchronize` と `cuEventSynchronize` には時間の引数が無い（`cuda.h` の文書: 「stream の仕事が全部終わるまで待つ」。待つ時間を決める道は文書に無い）。**待ちの上限を置ける道は、`cuStreamQuery` と `cuEventQuery`**（`CUDA_ERROR_NOT_READY` を返す）を見ながら寝ることだけで、takanawa はこれで待つ（`Device.poll`: 0.05 ms から 0.5 ms まで倍々に寝て見る。上限 60 秒 = `gpu.WAIT_LIMIT`。1 回の待ちは普通は数 ms）。上限を超えると `GpuError`（`the GPU did not finish ... in 60 seconds`）、そのカードは `hung` として、**ドライバにもう何も頼まない**（返す `close` でも、ストリームの完了を待たず、メモリを返さない。止まっているかもしれないカードに頼むと、そこで永久に待つため）。CPU の道でやり直し、画面と `.lst` に 1 行。`Product.abandon`（例外のあとの後始末）も、`hung` のカードは待たない。

**限界**: `cuMemAlloc`、`cuMemHostAlloc`、`cuMemcpyDtoH`（同期の関数）と `cuCtxSetCurrent` や、ドライバの中で止まって戻らない呼び出しには、上限を置けない（時間の引数が無く、問い合わせの関数も無い）。この機械で本物のカードを応答させなくすることはしていない（止まる条件）。偽のドライバ（`cuStreamQuery` が NOT_READY のまま）と、本物のドライバの関数を差し替えた run（`cuStreamQuery` と `cuEventQuery` が NOT_READY を返し続ける。上限を 3 秒にして）で、**3 秒後に警告 1 行を出し、CPU の結果（R1、wR2 が CPU の run と同じ）で終わる**ことを確かめた。Windows の WDDM の TDR（約 2 秒）では、ドライバが `CUDA_ERROR_LAUNCH_TIMEOUT` を返すので、それは普通の失敗（`GpuError`）として CPU に戻る。

**返す呼び出しの限界**（Driver API 12.9.1 の文書で確かめた。「確かめた文書（製品の作業）」）: `cuMemFree` は、`cuMemAllocAsync` などで取った物でない普通の確保には「暗黙の同期をしうる」（Memory Management: "For all other pointers, this API may perform implicit synchronization"）。`cuStreamDestroy` と `cuEventDestroy` は仕事が終わるのを待たずにすぐ戻る（資源は終わってから自動で解放される）。`cuMemFreeHost`、`cuModuleUnload`、`cuDevicePrimaryCtxRelease` には待つとも待たないとも書かれていない。API synchronization behavior の節は「どの CUDA の呼び出しも、内部の資源の取り合いなどで止まりうる」と書く。どれにも時間の引数が無く、問い合わせの関数も無いので、**返す呼び出しの中で固まるカードには上限を置けない**。そこで `Device.close` と `Product.close` は、返す前にキューを上限つきで待つ（`wait_for_the_queues`。応答しないカードはここで `hung` になり、何も返さずに終わる）。**問い合わせには答えたあとで、返す呼び出しの中で固まるカードは守れない**（限界として書く。そうなったカードは普通は問い合わせの時点で止まっている）。

### Windows の `nvcuda.dll`

- `System32` のものだけを、フルパス（`GetSystemDirectoryW` で取る。環境変数 `SystemRoot` は読まない）で開く: `ctypes.WinDLL(<System32>\nvcuda.dll, winmode=LOAD_LIBRARY_SEARCH_SYSTEM32)`。`LoadLibraryExW` の文書（Microsoft Learn）: **「完全なパスを指定すれば、その場所だけを探す」**、`LOAD_LIBRARY_SEARCH_SYSTEM32`（0x800）は「`%windows%\system32` で、その DLL と、その DLL が頼る DLL を探す。標準の探す場所は探さない」。作業フォルダ、実行ファイルのフォルダ、PATH にある `nvcuda.dll`（や、それが頼る DLL の偽物）は開かない。Python の `ctypes` の既定（`LOAD_LIBRARY_SEARCH_DEFAULT_DIRS`）は実行ファイルのフォルダを含むので、`winmode` を渡す必要がある。実行ファイル（PyInstaller）の中でも同じ関数なので同じ。
- 呼び出し規約: `cuda.h`（12.9）に `#ifdef _WIN32 #define CUDAAPI __stdcall`。**64 ビットの Windows では `__stdcall` はコンパイラに無視される**（Microsoft Learn の `__stdcall` の文書: 「ARM と x64 では `__stdcall` は受け付けられ、無視される」）ので、`CDLL` と `WinDLL` は同じ。takanawa は 64 ビットだけで、`WinDLL`（`__stdcall`）にした（32 ビットでも正しい）。
- 試験: 名前の差し替えで、`WinDLL` に渡るのが System32 のフルパスと `winmode=0x800` であること、`CDLL` を使わないこと、`SystemRoot` を環境から読まないこと。**本物の Windows で動かしてはいない**（GitHub の Windows のランナーにはカードが無いので、「ドライバが無い」の道と、偽のドライバの試験が通ることまで）。

### 後始末

- カードを開いたプロセスから `fork` した子（`fork_blocks` の worker。C++ のカーネルの無い道だけで使われ、そのときは単精度の積が無いのでカードは開かない）が `Device.close` を呼んでも、何もしない（`pid` を覚えている）。
- 例外（Ctrl-C を含む）: `normal_sums_gpu` は `GpuError` ならカードを返して CPU でやり直し、ほかの例外（`KeyboardInterrupt` を含む）はスロットを空きにして（`Product.abandon`）、そのまま出す。偽のドライバの試験は `KeyboardInterrupt`、`ValueError` で、例外が出て、次の和が正しいことを見る。
- **ドライバの側の `GpuError` でない例外も、警告 1 行で CPU に続ける**: PTX の `OSError`（読めない）、名前やログの `UnicodeDecodeError`、立ち上げのスレッドが作れない `RuntimeError`、`ctypes` の例外（`ArgumentError`、アクセス違反の `OSError`）。ドライバを呼ぶ関数（`Device.bind`、`Product` の `take`、`reuse`、`start`、`add`、`add_double`、`finish`）は `GpuError` 以外の `Exception` を `GpuError` にし（`_driver_calls`、`_as_error`: `型の名前: 文` を 1 行にして 200 字で切る）、`device`、`choose`、`library`、`driver` も同じに受ける。ブロックの行を作る側（`make_rows`）の例外は今までどおりそのまま出す。名前とログは `decode(errors="replace")`、JIT のログは 1 行にまとめて 200 字で切る。古すぎるドライバの `undefined symbol`（`cuDevicePrimaryCtxSetFlags_v2` などが無い。CUDA 11 より前）は「the NVIDIA driver is too old (it has no 関数名); driver r525 or newer is needed」にする。立ち上げのスレッドが作れなければ、最初の和が自分のスレッドで開く（待つ）。
- **返し方**: `Device.close` は、キューを上限つきで待つ（エラーが返れば待つのをやめる。応答しなければ `hung`）。そのあとの解放は 1 つずつ戻り値と例外を無視して進め（`Device.give_back`。解放、ストリームとイベントの破棄、module の unload）、**最後に必ず primary context を返す**。「一度失敗したら、あとの呼び出しが全部同じエラー」のドライバ（起動の失敗のあとの context）でも、返す呼び出しは全部呼ばれる（偽のドライバの `fail(..., sticky=True)` で、`cuMemFree`・`cuMemFreeHost`・`cuEventDestroy`・`cuStreamDestroy`・`cuModuleUnload`・`cuDevicePrimaryCtxRelease` の呼び出しの数を見る）。`Product.close` も同じ形。
- 終わり: カードは run のあとも開いたままプロセスの終わりまで持つ（同じプロセスの次の run が速い。試験が使う）。`atexit` の `Device.close` が、ストリームを待ってから、スロット、D、スクラッチ、module、ストリーム、primary context を返す。

### 壊れ方の試験（本物のカード、本物のコマンドライン）

`cli.main(["2333601", "-t6", "--gpu"])` を、ドライバの関数を 1 つだけ壊して回した（`~/tmp/tk/gpu2/failrun.py`、`fails.sh`、`fails2.sh`。COD でなく CCDC の 2333601 なので、結果は `out/` の側にだけ書いた）。**どれも、終了コード 0（shelxl と同じ）、最後の R1 と wR2 が CPU の run と同じ、警告は画面と .lst に 1 行ずつ、カードのメモリは 3 MiB に戻る（`nvidia-smi`）**:

| 壊し方 | 画面と .lst の警告（短縮） | 時間 |
|---|---|---:|
| ドライバの名前が無い（`libcuda.so.1` を開けない） | `no GPU used (the NVIDIA driver (libcuda.so.1) is not installed)` | 9.1 s |
| 古いドライバ（`cuModuleLoadDataEx` が 222） | `no GPU used (the NVIDIA driver is too old for the kernel (PTX 8.0, driver r525 or newer is needed))` | 8.1 s |
| 最初の `cuMemAlloc`（D）が OOM | `no GPU used (cuMemAlloc (18 MB): CUDA_ERROR_OUT_OF_MEMORY ...)` | 8.2 s |
| 途中（スロットの 4 つ目）が OOM | `the GPU failed in the product of cycle 1 (cuMemAlloc (11 MB): ...)` | 8.2 s |
| 途中（スロットの 8 つ目）が OOM | 同上 | |
| サイクル 2 の `cuLaunchKernel` が失敗（719） | `the GPU failed in the product of cycle 2 (cuLaunchKernel: CUDA_ERROR_LAUNCH_FAILED ...)` | 8.1 s |
| サイクル 3 の `cuMemcpyHtoDAsync` が失敗 | `the GPU failed in the product of cycle 3 (cuMemcpyHtoDAsync: ...)` | 8.0 s |
| 持ち帰った和に NaN（サイクル 2 から） | **（直す前: 警告なし。毎サイクル倍精度でやり直すので遅かった: 10.5 s）** 直した後: `the GPU failed in the product of cycle 2 (the sums of the GPU were not finite, those of the CPU are)`、R1・wR2 は CPU の run と同じ（下の「レビューの指摘の直し」12） | 8.2 s |
| ストリームが終わらない（`cuStreamQuery` が NOT_READY のまま。上限を 3 秒にして） | `the GPU failed in the product of cycle 1 (the GPU did not finish the work on the card in 3 seconds)` | 11.2 s |
| イベントが終わらない（`cuEventQuery`） | `... did not finish the work of a block in 3 seconds` | 11.2 s |
| `--gpu --gpu`、`--gpu name`（名前の前） | 警告なし、GPU の行が 1 つ | 6.9 s |
| `--gpu=1`、`--GPU` | ` ** Bad command line **`、終了コード 1 | 0.1 s |
| 名前なしの `--gpu` | 使い方、終了コード 0 | 0.1 s |
| 実行中に `name.fin` ができる | 2 サイクル目で止まり、`name.fin` は消える。GPU の行がある。終了コード 0 | |
| Ctrl-C（SIGINT）を 3 秒、5.5 秒、7.5 秒で | 終了コード 130、`KeyboardInterrupt` の traceback（CPU の run と同じ）。カードは 3 MiB に戻る（プロセスは残らない） | |

CPU の run は 8.2 秒（R1 と wR2 の列は同じ）。偽のドライバの単体試験は、この全部と、スロットの確保、`cuMemHostAlloc`、`cuMemcpyDtoH`、`cuEventRecord` の失敗、倍精度の塊のスクラッチの OOM も、CPU の結果とバイト単位で同じになることを見る。

### shelxl との比べ（spec §2）

`scripts/compare_shelxl.py <CIF> --cycles 10`（shelxl は `-t1`、Linux の x86_64 の SHELXL 2025/1）を、takanawa の計算を GPU にして（`TAKANAWA_GPU=always`。2 件とも大きいので `--gpu` と同じ）回した。カードが使われたことは `gpu.USED`（どちらも 10 回の和がカードで作られた）で確かめた。

| | 基準（spec §2）の外の行 | CPU の単精度（`--gpu` 無し、0.4.0 と同じ）との違い |
|---|---:|---|
| CCDC 2333601 | 基準の外の行は無い | 基準の外は無いのも同じ。表の値は同じで、FVAR の su の 1/1000 以下の桁だけが違う |
| CCDC 2506278 | 基準の外の行がある（統計量と水素原子の位置） | **CPU の単精度の run と同じ行、同じ値**。表の違いは FVAR 2 の su の 1/1000 以下の桁だけ |

2506278 の基準の外の行は、`--gpu` 無しの takanawa でも同じ（spec §2 の基準の外の既知の差で、GPU が足した物ではない）。GPU の run は 2 回とも同じ値（決まった値）。

### 時間の表（最後のコミット 75e8528、2026-12-24 04:23〜04:39、GTX 1080 Ti、Ryzen 5 3500、ドライバ 580.196、`-t6`）

`flock -x`（ほかの作業の無い機械）の中で、`alt.sh`（CPU と GPU を交互に。各 run の前に CPU が 92% 以上空くのを待つ）。壁時間（秒）、中央値（最小〜最大）。ログは Linux の `~/tmp/tk/gpu2/ft_*.log`。

| 構造（p、L.S.） | 回数 | CPU（`--gpu` 無し） | `--gpu` | `.lst` の GPU の行 |
|---|---:|---|---|---|
| CCDC 2506278（2442、10） | 5 | 26.39（26.30〜26.48） | **16.89（16.86〜17.04）** | 使った |
| CCDC 2333601（1529、10） | 5 | 8.21（8.18〜8.23） | **6.94（6.91〜6.97）** | 使った |
| COD 2023249（515、20） | 10 | 1.89（1.86〜1.93） | 1.88（1.87〜1.92） | 小さい（使わない） |
| COD 2244034（344、20） | 10 | 1.18（1.17〜1.19） | 1.18（1.17〜1.19） | 小さい（使わない） |
| COD 2243923（67、10） | 10 | 0.48（0.47〜0.49） | 0.48（0.48〜0.48） | 小さい（使わない） |
| CCDC 2530724（6611、10） | 1 | 244.2 | **159.7** | 使った |

小さい 3 件は `--gpu` の損が 0.01 秒より小さい（許す線 0.03 秒）。2506278 は 0.64 倍、2333601 は 0.85 倍の時間。

**レビューの指摘の直しのあと**（コードのコミット cc5be67、2026-12-24 06:10〜06:22、同じ条件。ログは `~/tmp/tk/gpu2/fix1_big.log`、`fix1_big2.log`）: 時間は変わらない。2506278 は 5 回交互で CPU 26.46（26.45〜26.57）、**`--gpu` 16.93（16.89〜17.26）**。2333601 は 3 回交互で CPU 8.16（8.13〜8.23）、**`--gpu` 6.97（6.97〜7.04）**。（機械が空いた直後の最初の 3 回の測りでは、`--gpu` の 17.67 と 19.82 秒が 1 回ずつあった。5 回の測りでは出ず、前の表の範囲と同じ。17 秒の線を 17.26 が 1 回超えたが、中央値は線の中。）

### 実行ファイル（PyInstaller、Linux x86_64）

`scripts/build_binary.sh`（linux-server。worktree の写しで）で 1 個のファイルが作れた（`bin/one_file/linux_x86_64/takanawa`、100.0 MB。0.4.0 は 105 MB。`check_left_out.py`: NVIDIA の部品は無い。フォルダに `_internal/takanawa/product.ptx` がある）。**`--gpu` が動く**（`libcuda.so.1` は機械のドライバを開く。ドライバの部品が頼るのは libm、libc、libdl、libpthread、librt だけ（`ldd`）で、フォルダの libstdc++ などを持ち込んで開けない、ということは起きていない）。時間（最後のコミットの版を作り直して。`TAKANAWA_UNPACK_DIR` に開けて、最初の起動は測らない。2 回ずつの壁時間。「時間の表」と同じ `flock -x` の中で、そのすぐあと（04:35〜04:39）。`~/tmp/tk/gpu2/ft_exe.log`）:

| 1 個のファイル（`-t6`） | CPU | `--gpu` |
|---|---|---|
| CCDC 2333601 | 8.57、8.56 | 7.30、7.35 |
| CCDC 2506278 | 27.22、27.12 | 17.36、17.46 |

1 個のファイルは、ソースからの run（上の表）より、CPU も GPU も 0.4〜0.8 秒遅い（PyInstaller の起動と読み込み。`--gpu` の有無によらない）。`.lst` の GPU の行は 2 件とも `GPU: NVIDIA GeForce GTX 1080 Ti (product of the normal equations)`、R1 は `--gpu` 無しと同じ桁まで同じ（値は `out/` の側にだけ）。

### レビューの指摘の直し（2026-12-24、dbc7dbf から。レビュー: 条件つき、黙って違う結果になる道は無し）

1. **古い `Product` を閉じてから空きを測る**（`gpu.product`）。`L.S. n nrf` の遅れた ANIS で p が増えるとき、古い `Product` が持つ D の分だけ空きが足りなく見えて、空きがあるのに CPU に落ちた。空きが「新しい分だけは入る」カードの偽のドライバで試験した（直す前は落ちる）。**本物のカードで、COD 1573263 を等方性にして ANIS を付けた `L.S. 10 3`（p = 40 → 90）を `TAKANAWA_GPU=always` で回した**: `Product` は p = 40 と p = 90 の 2 つ、10 回の和が全部カード（160 塊）、警告なし、R1・wR2・GooF と `.res` の数が CPU の単精度の run と同じ（`.res` の 133 個の数の最大の差 0）。カードの空きは十分にあったので、直す前の失敗そのものは本物では見えない（偽のドライバだけ）。
2. **返し方**（`Device.close`、`Product.close`）: 上の「後始末」と「待ちの上限」の「返す呼び出しの限界」。偽のドライバに「一度失敗したら、あとの呼び出しが全部同じエラー」の型（`fail(..., sticky=True)`）と、呼び出しが例外を出す型（`raises`）を足した。
3. **`GpuError` でない例外**: 上の「後始末」。PTX を読めない（`PermissionError`）、名前が UTF-8 でない、JIT のログが複数行で長い、立ち上げのスレッドが作れない、`ctypes.ArgumentError`・アクセス違反の `OSError`・`MemoryError`・`UnicodeDecodeError`・`ValueError`・`TypeError` が呼び出しの途中の 8 か所（確保、起動、コピー、イベント、問い合わせ、持ち帰り、エラーの名前）で出る、を偽のドライバで試験した: **どれも CPU の結果とバイト単位で同じ、警告 1 行**。
4. **`.lst` の空行**（`Listing.lst_note`、`_borrowed`）: 上の「文面」の「場所」。(b) 直前の行が ` ** ` の警告のとき、(a) GPU の行のあと最初のサイクルで止まる run、の 2 つの試験を足した（(a) は `end_borrowing` を外すと落ちる）。
5. **文書**: README.txt（Linux、Windows）と README.md と changes.md は、ドライバを「古ければ更新が要る（Linux 525.60、Windows 527.41 以上）」と読める文にした。README.txt と changes.md の時間は 1 個のファイルの実測（27.2 → 17.4 秒、8.6 → 7.3 秒。上の「実行ファイル」の表）。README.md の時間はソースの run の表（26 → 17、8.1 → 6.9）のまま。`development.md` の「同じビット」は「作りの上でそうなる。試したのは 1 枚（1080 Ti）」。2 枚以上の機械は「まだ試していない」に足した。80 桁を大きく超えていた README.txt の行を折った。
6. **偽のドライバに「遅れる」型**（`FakeDriver(lazy=True)`）: コピー、カーネル、memset をストリームごとの列にためて、`cuStreamQuery`、`cuEventQuery`、`cuStreamSynchronize`、`cuEventSynchronize`、`cuCtxSynchronize`、`cuStreamWaitEvent`（待つストリームの仕事が来たとき）で初めて動かす。イベントは記録の回数を数え、待つのは「その時の記録」まで（イベントの順を守る）。コピーはホストのメモリを動かす時に読むので、**書き換えが早すぎる（`Product.reuse` の待ちが無い）と、カーネルがコピーより先に動く（`cuStreamWaitEvent` が無い）と、和が違う**。**一時的に外して確かめた（コミットしていない）: `Product.reuse` の `wait_event` を外すと lazy の 5 件が落ち、eager の 5 件は通る。`cuStreamWaitEvent` を外しても lazy の 5 件が落ち、eager は通る**。`test_gpu.py` の偽のドライバを使う試験は、eager と lazy の 2 通りで回る（それとは別に、lazy が本当に遅れることを確かめる試験を 1 つ足した）。列に仕事がある物の領域を解放すると `violations` に残り、試験の終わりに空でなければ落ちる。
7. **3 枚以上**: 上の「良い方の GPU」。
8. **`job.py`**: `gpu.plan` の `native` に `native_rows.usable(refinement.ls)` を足した。偽のドライバで、`usable` が偽のとき `.lst` が `GPU: not used, the product is made in double precision (no C++ kernel for this input)` で、カードに触らない試験。文は「the C++ kernel is missing」から、カーネルが無い場合と入力を受け付けない場合の両方を言う文に替えた。
9. **スロット数を塊の数で頭打ち**: 上の「良い方の GPU」（`gpu.memory_needed(p, rows, workers, blocks)`、`gpu.product(…, blocks)`、`choose` が塊の数を渡す）。
10. **`Product.abandon()` は `hung` のとき待たない**: 上の「待ちの上限」。
11. **`test_a_structure_that_is_big_enough_is_on_the_card_and_the_lst_says_which`**: 偽のカードの積は CPU の `ssyrk` と足し方が違うので、`.res` が最後の桁まで同じとは言えない。コメントを「数は 2e-4 以内」に直し、`.res` の数を 1 つずつ比べる（数でない所は同じ、数は 2e-4 以内）。
12. **カードの和が有限でない**: `native_rows.build` は、カードの和が有限でないとき、**CPU の単精度の和を同じ行から作り直して原因を見分ける**（`normal_sums(..., card=False)`）。CPU の和が有限なら**カードのせい**: カードを返し、警告を 1 行（`the GPU failed in the product of cycle n (the sums of the GPU were not finite, those of the CPU are); the CPU does the rest of the work`）、このサイクルの和は作り直した CPU の物（倍精度にならない）、あとは CPU。CPU の和も有限でないなら**入力のせい**（EXTI の列が float の範囲を超える、など）: カードのせいにせず何も言わず、これまでどおり倍精度でやり直し、毎サイクル捨てる和を作らないようにカードをやめる（`gpu.not_finite`）。指示の「2 回続いたら」にはしていない: 見分けが 1 回で付くので、1 回で足りる。偽のドライバ（NaN を入れるカード、入力が非有限）の run 全体と、**本物のカード（`failrun.py nan`、2333601）**で確かめた: 警告 1 行（サイクル 2）、終了コード 0、R1・wR2 が CPU の run と同じ、時間 8.21 秒（機械を 1 人で使って。CPU の run は 8.16 秒。直す前は毎サイクル倍精度でやり直して 10.5 秒だった）。

`feat/gpu-rows` に合わせるとき: `gpu.py` の差分は、同じ関数の中の小さな変更に限った（`Device.close`、`Product.close`、`product`、`device`、`choose`、`memory_needed`、`Plan`、`Slot`/`Product` の確保と解放の呼び出し）。新しい関数は `_one_line`、`_as_error`、`_driver_calls`（ファイルの前の方）、`Device.give_back`、`Device.wait_for_the_queues`、`not_finite`（ファイルの終わり）。`native_rows.py` は `normal_sums` の引数 `card`、`normal_sums_gpu` の最後の `gpu.PLAN.on_card = True`、`build` の非有限の和の所、`_finite`。

### 試験

- **GPU の無い機械で通る**（偽のドライバ。`tests/unit/gpu_fake.py` と `test_gpu.py`、`test_gpu_run.py`、`test_gpu_ptx.py`、`test_cli.py`、`test_left_out.py`）: ドライバの有無と理由（Linux、macOS、Windows の名前の差し替え。Windows の `nvcuda.dll` は System32 のフルパスと `winmode=0x800`）、カードの選び方（速さ、メモリ、番号、除く 3 つ、1 枚目が開かない、1 枚目が満杯、どれも駄目）、古いドライバ、`cuInit` の失敗、待ちの上限（応答しないカード）、立ち上げのスレッドと取り消し（小さい構造は待たない）、`plan` の判定（L.S. 0、DAMP、`TAKANAWA_DOUBLE`、C++ のカーネル無し、小さい、大きい、`always`）、偽のカードの上の和が CPU の和と同じ（`yo`、`yc` はバイト単位で同じ。積は float の丸めの範囲）、倍精度の塊、途中の失敗（割り当て 3 通り、コピー、起動、イベント、持ち帰りの 6 通りで、CPU の結果とバイト単位で同じ）、スクラッチの OOM、`KeyboardInterrupt` と例外、`--gpu` の解釈と `Command line parameters`、`job.run` 全体（`.lst` の行、画面の警告の 1 行、同じ `.res`、`--gpu` 無しでドライバに触らない）、PTX が源と合うこと（SHA-256。改行に左右されない）、PTX の命令の丸め、PTX が `.gitignore` に無く、`.gitattributes` が LF、`takanawa.spec` が PTX を詰めること、NVIDIA の名前を `left_out.py` が全部の OS で除くこと。
- **GPU のある機械だけ**（`needs_gpu`。本物のカード）: 積が倍精度の積と合う（5 通りの形）、`-t` と回数によらず同じビット、倍精度の塊、例外のあとにカードが使える、ドライバの関数を差し替えて失敗させた run が CPU の結果と同じ、`release` でメモリが戻る。
- **Linux（GTX 1080 Ti）**: `tests/unit/test_gpu.py`、`test_gpu_run.py`、`test_gpu_ptx.py` が全部通る（179 件。偽のドライバの試験は eager と lazy の 2 通り、`needs_gpu` の 13 件は本物のカード）。
- **全部の試験**（2026-12-24。Linux の機械で `scripts/dev/full_tests.sh` と同じ命令。main の 0.4.0 は既定 7991 通過・38 skip・2 xfail、slow 1977 通過・13 skip・17 xfail）:

  | | 既定 | slow |
  |---|---|---|
  | `--gpu` 無し（環境変数も無し） | 8081 通過、38 skip、2 xfail、失敗 0 | 1971 通過、19 skip、17 xfail、失敗 0 |
  | `TAKANAWA_GPU=always`（全部の run が GPU を使う。4 並列で 1 枚のカードを分ける） | 8077 通過、**4 失敗**（下）、38 skip、2 xfail | 1971 通過、19 skip、17 xfail、失敗 0 |
  | Mac（`tests/unit`、`tests/regression`、`tests/test_blas3_product.py`、最後のコミット） | 5453 通過、17 skip | |

  - **4 失敗**は GPU の行のせい（GPU の結果の違いではない）: `.lst` の `GPU:` の行が見出しの前に 1 行入る（前に空行 1 つ、後ろに見出しの空行の 1 つ。上の「文面」）ので、「見出しの直前の空行の数」を数える 4 つの試験（`test_listing_format.py` の 1 つと、`tests/shelxl/test_listing_diagnostics_compare.py` の 3 つ）が、`Least-squares cycle   1` と最初の水素の表で 1 つ少なく数えた。shelxl との間の空行の合計は同じ（format check はその数え方で通る）。**GPU の行を、警告の ` ** ` の行と同じに数えない**ように、比べの道具（`listing_diagnostics_check`、`listing_geometry_check`）と試験の道具（`heading_blanks`）を直した（75e8528）。直したあと、この 3 つのファイルは `TAKANAWA_GPU=always` で 137 通過。
  - **19 skip（main の 13 より 6 多い）は GPU のせいではない**: `--gpu` 無しの run も同じ 19。6 件は COD 2108645（11.6 MB、git の外）の試験（`test_general_twin.py` の `test_cod_twins_agree_with_shelxl[2108645-0・15]`、`test_cod_2108645_fcf_agrees_with_shelxl[4・6]`、`test_cod_2108645_difference_map_agrees_with_shelxl`、`test_the_torsion_angle_of_the_ch3_groups_of_a_deposited_twin_with_absent_first_components_is_shelxls`）で、`TAKANAWA_COD_DIR` が無いと skip する。Linux の `~/tmp/tk/cod/` にあるので、`TAKANAWA_COD_DIR=~/tmp/tk/cod` を付けて回した: **`TAKANAWA_GPU=always` で 40 通過、付けないで 40 通過**（このうち 6 件が skip だった物）。
  - GitHub Actions（`tests.yml`、75e8528）: ubuntu、windows とも通る（run 51393011134）。
  - **レビューの指摘の直しのあと**（2026-12-24、コードのコミット cc5be67）: Linux、`TAKANAWA_GPU=always`、`TAKANAWA_COD_DIR=~/tmp/tk/cod`、既定の全部（`~/tmp/tk/gpu2/runpart.sh` の形、4 並列）: **8177 通過、38 skip、2 xfail、失敗 0**（1083 秒。偽のドライバの試験を eager と lazy の 2 通りにし、新しい試験を足したので、直す前の 8081 より 96 件多い）。Mac（`tests/unit`、`tests/regression`、`tests/test_blas3_product.py`）: 5548 通過、17 skip（直す前は 5453）。`--gpu` 無しで main と 1 バイトも変わらないこと（`identity.py`、COD の 18 件と CCDC の 2 件、`-t6`）: **20 件全部で同じ**（`~/tmp/tk/gpu2/identity3.log`）。本物のカードの壊れ方の試験（`fails.sh` の 17 の場合）も、直す前と同じ結果（NaN の場合だけ、上のとおり警告 1 行に替わった）。slow（同じ設定、`TAKANAWA_GPU=always`、`-m slow`、shelxl との比べを含む）: **1977 通過、13 skip、17 xfail、失敗 0**（6082 秒。main の 0.4.0 と同じ件数）。GitHub Actions（`tests.yml`、cc5be67、run 51434285073）: ubuntu（4 分 46 秒）、windows（5 分 10 秒）とも通る。

### 確かめた文書（製品の作業）

| 文書 | 節 | 確かめたこと | 効いた所 |
|---|---|---|---|
| PTX ISA 8.0（`docs.nvidia.com/cuda/archive/12.0.0/parallel-thread-execution/`） | Release History（PTX ISA と CUDA の版、ドライバの版の表） | 「PTX ISA 8.0: CUDA 12.0, driver r525」、「PTX ISA 5.0: CUDA 8.0, driver r361」、「PTX ISA 8.8: CUDA 12.9 の版（r575）」 | `gpu.PTX_DRIVER`、古いドライバの警告の文 |
| CUDA Toolkit 12.0 Release Notes（`…/archive/12.0.0/cuda-toolkit-release-notes/`） | Component Versions の表 | NVIDIA Linux Driver 525.60.13、NVIDIA Windows Driver 527.41 | README、changes、読み物の「要るドライバ」 |
| Microsoft Learn: `LoadLibraryExW` | 引数 `lpFileName`、`dwFlags` | 完全なパスなら**その場所だけ**を探す。`LOAD_LIBRARY_SEARCH_SYSTEM32`（0x800）は「`%windows%\system32` で DLL と、それが頼る DLL を探す。標準の場所は探さない」。`LOAD_LIBRARY_SEARCH_DEFAULT_DIRS` は、アプリのフォルダ、System32、利用者のフォルダの組 | `_open_library`（Windows） |
| Microsoft Learn: `__stdcall` | 注 | 「ARM と x64 では `__stdcall` は受け付けられ、無視される」 | `WinDLL` を使う理由（`cuda.h` の `CUDAAPI` は `_WIN32` で `__stdcall`） |
| `cuda.h`（12.9） | `cuStreamSynchronize`、`cuStreamQuery`、`cuEventSynchronize`、`cuEventQuery` の説明、`CUDAAPI`、`CUDA_ERROR_NOT_READY` | 待つ関数に時間の引数が無い。問い合わせは `NOT_READY` を返す。`CUDAAPI` は `_WIN32` で `__stdcall`、それ以外は空 | `Device.poll`、待ちの上限 |
| CPython の `Lib/ctypes/__init__.py`（3.14 の源を読んだ） | `CDLL._load_library`（Windows） | `winmode` が None なら `LOAD_LIBRARY_SEARCH_DEFAULT_DIRS`（アプリのフォルダを含む）で、名前に `\` か `/` があれば `LOAD_LIBRARY_SEARCH_DLL_LOAD_DIR` が足される。`winmode` を渡せば、そのとおり使われる | `winmode=0x800` を渡す |
| CUDA Driver API 12.9.1（`docs.nvidia.com/cuda/archive/12.9.1/cuda-driver-api/`） | Memory Management の `cuMemFree` | 「`cuMemAllocAsync` などで取った物以外の確保には、暗黙の同期をしうる」。`cuMemFreeHost` には待つかどうかの記述が無い。どちらにも「前の非同期の起動のエラーを返しうる」の注 | 返す呼び出しの限界（待ちの上限）、`give_back` が戻り値を見ない理由 |
| 同（Stream Management、Event Management） | `cuStreamDestroy`、`cuEventDestroy` | 仕事の途中でも**すぐ戻り**、資源は仕事が終わってから自動で解放される。`cuEventDestroy` は完了を待たない | 返す前に待つ必要が無い物と有る物（メモリ）の区別 |
| 同（Module Management、Primary Context Management） | `cuModuleUnload`、`cuDevicePrimaryCtxRelease` | 待つとも待たないとも書かれていない。Release は「最後の参照を外すと context は reset される」 | 返す順（module、最後に primary context） |
| 同（API synchronization behavior） | 2 節 | 「どの CUDA の呼び出しも、内部の資源の取り合いなどで、止まったり同期したりしうる」 | 返す呼び出しに上限を置けないという限界 |
| Olex2 のソース（`docs/findings/olex2.md`） | `refinement_observer` | ` ** … **` の行は警告として拾われ、`Warning` を含めばオレンジ、ほかは赤 | 警告の形（`** Warning: --gpu: … **`） |

## 残る疑問

- **新しいカードの速さ**: PTX は `compute_61` のままドライバが JIT する。Turing 以降（FP32 が倍に増えた Ampere 以降を含む）で、スカラーの FMA + 共有メモリのこのカーネルがどれだけ出るかは、1080 Ti しか無いので測っていない（2 ブロック / SM の想定のレジスタ 112 個は、Ampere 以降のレジスタファイルと SM の構成では最良でない）。**新しいカードで JIT が効くことと速さは未確認**。小さい構造の判定の定数（W ≥ 1.5e11 × スレッド数 / 6）も 1080 Ti と Ryzen 5 3500 での値で、速いカードでは線が下がる。
- **古いドライバ**: r525 より古いドライバ（Pascal の GTX 10 のドライバは 470、510 などのまま使っている人がいる）は、警告を出して CPU になる。`.version` を手で書き換えた PTX（5.0 から読める）は、580 のドライバで同じビットの積を返したが、古いドライバでは確かめていないので、入れていない。
- **カードの種類によらずビットが同じ**は、PTX が丸めを指定した演算（`fma.rn`、`add.rn`）だけでできていること（PTX の `grep`。`test_gpu_ptx.py` が毎回見る）と、ptxas が浮動小数点の順を替えないこと（PTX ISA の `add`/`mul` の節）に基づく理由づけで、**2 種類目のカードでは確かめていない**（この機械は 1080 Ti だけ）。同じカードで、JIT し直した PTX（`.version` の行だけが違う 4 つ。12.0 と 12.9 の PTX を含む）が同じビットの積を返したことは確かめた。
- **Windows**（`nvcuda.dll`、WDDM）と **macOS 以外の ARM**（Jetson など）は未確認。Windows は偽のドライバの試験（名前の差し替えと、System32 のフルパス）と、GitHub のランナー（カードが無い）で「ドライバが無い」の道が動くことまで。
- **Driver API のスレッド安全**の明言が文書に見つからなかった（上）。
- **複数 GPU の順位づけ**は偽のドライバ（2 枚、3 枚）で試験しただけ。本物の 2 枚の機械では未確認。x4 のスロットの速いカードは、x16 の遅いカードに転送で負けうる（見積もりは FP32 の公称だけ）。
- **カードが固まったとき**: 待ちには上限がある（60 秒）が、同期の呼び出し（`cuMemAlloc`、`cuMemHostAlloc`、`cuMemcpyDtoH`）と、ドライバの中で止まる呼び出しには上限を置けない。本物のカードを応答させなくする試験はしていない。返す呼び出し（`cuMemFree` など）の中で固まるカードにも上限は置けない（上の「待ちの上限」）。
- **GPU の和が有限でない**とき（カードの故障、カーネルの誤り）は、CPU の単精度の和を同じ行から作り直して、原因を見分ける（下「カードの和が有限でない」）。CPU の和も有限でない入力（EXTI の列が float の範囲を超える、など）は、カードのせいにせず何も言わない。**見分けは最初の 1 回で付く**ので、「2 回続いたら」にはしていない。
- **サイクルの途中で p が変わる入力**（`L.S. n nrf` で ANIS が遅れて始まる）は、`plan` が最初の p で判定する（あとで p が増えても、判定は替えない。`Product` は p が替われば、古い方を閉じてから作り直す）。本物のカードで 1 回回した（下「レビューの指摘の直し」）。
- **`.lst` の `GPU:` の行の場所**: 頭（`Command line parameters` の近く）でなく、最初のサイクルの前（上の「文面」）。持ち主が頭を望むなら、`.lst` を後から書き直す道（行の長さを決めておいて上書き）か、構造が分かるまで頭を溜める道になる。
- **ドライバの JIT キャッシュ**: 読み込み専用の HOME や `CUDA_CACHE_DISABLE` では、実行ごとに 0.076 秒かかる（許せる）。キャッシュの大きさは 92 KB。
- **cuBLAS の `sgemm`**の誤差は測っていない（`ssyrk` だけ）。
- **GPU の 2 ブロック / SM のバリアの待ち**など、カーネルをさらに 2 割ほど速くする余地はある（cuBLAS の `ssyrk` の約 0.7 → 0.9）が、通しは行の生成が律速で、2506278 では効かない。大きい p（4884 以上）で効く。
- 通しの時間の合格（17 秒）は 0.2 秒の余裕（16.73〜16.78 秒）。持ち主が重視するなら、行の生成か最後の倍精度の積に手を入れる。

## 行をカードで作る（`takanawa --gpu`、2026-12-24、issue #10、D-158、ブランチ `feat/gpu-rows`）

D-158（持ち主、2026-12-23）: 「`--gpu` では可能な限り計算を GPU に載せ、CPU とのデータの行き来を抑える」。上の「製品に入れた形」までは、行（F、|F|² の微分、ヤコビアンの転置、√w。2530724 で 1 サイクル約 3 GB）を CPU が作ってカードへ送っていた。ここでは**行の生成をカードに載せ**、1 サイクルにカードへ送るのは原子・疎なヤコビアン・数個の数（約 1 MB）、戻るのは D（和の行列）・yo・yc・反射ごとの数（Fc²、重み、…）だけにした。CCDC の値は書かない（構造の番号で指す。CCDC の原子や反射の数も書かない）。入力と結果は Linux の `~/tmp/tk/gpurows/`（git の外）。

### 作り

カーネルは `src/takanawa/native/rows.cu`（PTX は git の `src/takanawa/rows.ptx`。`scripts/build_ptx.sh rows`、CUDA 12.0 の nvcc）、ホスト側は `src/takanawa/gpu_rows.py`。`--gpu` で最初のサイクルの `normal_sums` の前に `gpu_rows.begin` が呼ばれ、カードの上の行が使えるときは、1 塊（最大 2048 反射）ごとに次の 5 つの命令が **カードの上の順番どおりに**並ぶ（ホストのスレッドは 1 本。行の生成に CPU のスレッドは要らない）。

1. `tk_rows_f`（1 反射を 1 つのワープが受け持つ）: F と |F|²（原子の和は型ごとに double、sin・cos・exp は `rows.cpp` と同じ float の級数）、続けて**原子ごとの微分**（x、y、z、等方 U、占有率、U\*の 6 つ。12 個の float）を `grad`（反射 × 12 × 原子の数）へ。型ごとの和は、レーンがそれぞれの原子（j、j + 32、…）を受け持ち、最後にバタフライで足す（順は固定）。位相は**32 ビットの固定小数点**（座標・並進は 2⁻³² 回転単位、h·R は整数）で作り、積が 2³² を巻き戻るのが「整数の回転を落とす」ことになる（`fp32.md` の `Jp`。座標は最大 1.2e-10 回転、F と微分で同じ量だけ動く）。1 反射ごとの数（Fc²、重み、EXTI の m と倍率、SWAT の倍率と追加の列、√w、w·Fo、w·Fc²）も同じワープが倍精度で作る（`native_rows.build` の numpy と同じ式と順）。双晶と HKLF 5 では、測定の線を順に（線の順に）処理し、線ごとの微分に領域の割合を掛けて足し、強度は割合ごとの和から測定の強度にする。
2. `tk_rows_heavy`: ヤコビアンの 1 行（独立パラメータ）が 5 つ以上の全パラメータの列で出来る列（無秩序の自由変数など）だけを、行 × 列ごとに 1 ワープで作る。
3. `tk_rows_gather`（1 スレッドが 1 つの独立パラメータの列を、64 行ずつ）: ヤコビアンの疎な行（全パラメータの列の順に並べ直したもの。CPU が足す順と同じ）で `grad` の列を集め、双晶の割合の列、EXTI・SWAT の倍率と列を足し、√w を掛けて `rows` へ。yo = Σ w fo g と yc = Σ w c g は 64 行ごとに倍精度（行の順）で作る。
4. `tk_rows_sums`: 64 行ごとの yo、yc を、順に足して全体に足す。
5. 積のカーネル（`product.cu`）が `rows` を読み、D に足す。

**2 本目の stream**: 行の生成（1〜4）は専用の stream、積は積の stream。`rows` は 2 組持ち、イベント（`ready`、`done`）で「行ができた」「積が読み終わった」を渡す。積は塊の順に 1 本の stream に入るので、D の和の順は変わらない。行の生成は積の影に入る。

**グラフの外の決まり**（D-154、D-158）: (1) `check_rows` の見本の反射の行は**カードが作った行**（`Rows.sample`）を倍精度の行と比べる。(2) float の範囲を出た塊（|F|² が 3e38 を超える、NaN、重みが NaN）は、カードが旗を立て、**そのサイクルの和は今までの道（CPU の行 + カードの積）でやり直す**（警告なし。DEBUG のログ）。(3) 有限でない和、`require_identified`、コレスキーの失敗は今までのとおり（行列は同じ形で返る）。(4) カードの失敗（割り当て・起動・コピー・待ちの上限 60 秒）は `gpu.failed`（今までと同じ警告、CPU が続ける）。行のためのメモリが足りないだけのとき（`CUDA_ERROR_OUT_OF_MEMORY`）は警告なしで積だけをカードで作る。(5) 載せない物の理由は DEBUG のログ（`the rows are not made on the card: …`）。

足し算の順は源（`rows.cu`）で決めてあり、PTX の丸めの指定（`.rn`）、`atom`/`red` が無いこと、`.approx` の命令が無いことを `tests/unit/test_gpu_ptx.py` が毎回見る。**同じ入力は、`-t`、回、カードの種類によらず同じビット**（`-t` はカードの道に効かない）。

載せる物と載せない物: プレーン、EXTI、SWAT、ABIN（f_mask 経由）、双晶、HKLF 5 と、その組み合わせを載せた。載せない物は Debye-Waller 補正（NPD の原子の微分の列が反射ごとの複素数で来る。稀）、1 つの測定が 32 を超える線、領域が 16 を超える、群の操作（インバージョンと centring を除く）が 16 を超える（Fm-3m、Ia-3d など。パラメータが少なく CPU が速い）、回転が整数でない群。これらは今までの道（CPU の行 + カードの積）で動く。

### 作りの試し（4 通り以上）

2506278（p = 2441）の最初のサイクルを `scripts/dev/probe_gpu_rows.py bench` で繰り返し、各カーネルの時間（イベント。1 サイクルあたり ms）と `Rows.sums` の壁時間。最初の 3 行は、ほかの作業で CPU が埋まった機械での値（カーネルの時間はそれほど揺れないが壁時間は揺れる）。

| 作り | F と微分 | gather | その他 | 壁時間 |
|---|---:|---:|---|---:|
| ① ワープ = 1 反射、レーン = 原子。位相は 64 ビット固定小数点、演算の表は全部グローバルメモリから、gather は 1 スレッドが 256 行（多くの列でできる行が 1 つあり、その行のスレッドが遅い） | 46 | **280** | | 約 430 |
| ② gather を 64 行ずつの部分に分け、多い列（5 つ以上）を別のカーネル（`tk_rows_heavy`）、反射ごとの数を共有メモリへ | 46 | 8 | heavy 2 | 約 160 |
| ③ F: 32 ビットの固定小数点、演算の表を反射ごとに共有メモリ、読み取り専用の配列に `__ldg`、等方の原子は exp を飛ばす（u = 0 なら 1 で、同じビット） | **24** | 8.5 | | 約 150 |
| ④ F の書き込み: 原子ごとの 12 個の float を、float4 3 つで原子の番号の所へ書く / **32 原子ずつを共有メモリで揃えて 1.5 KB の連続で書く** | 20 / **13** | 9.3 | | 133 |
| ⑤ D をページロックのメモリに持ち帰る（毎回 50 MB のページ割り当てを無くす） | 13 | 9.3 | | 117 |
| ⑥ **行の生成と積を 2 本の stream で重ねる** | 14 | 9.6 | 積 84 | **104** |
| ⑦ 双晶と HKLF 5 を足した後、レジスタ 80 → 64、共有メモリ 27 → 21 KB（1 つの SM に 4 ブロック） | 14.2 | 9.6 | | 106〜109 |

④ の「連続で書く」は、レーンごとに 48 バイトの塊を書く形が、F のカーネルの残りの全部の 1.8 倍の時間（`-DTK_NO_WRITE` で書き込みを外した版が 8.5 ms、書き込みありが 24 ms）を食っていたのを見て替えた。D のページロックと 2 本の stream で壁時間が 133 → 117 → 104 ms。積のカーネルだけは約 84 ms。

### 壊れ方の試験（本物のカード、本物のコマンドライン。行がカードの上にあるとき）

`cli.main(["2333601", "-t6", "--gpu"])` を、ドライバの関数を 1 つだけ壊して回した（`~/tmp/tk/gpurows/failrun3.py`、`fails3.sh`。CCDC なので結果は `out/` の側にだけ書いた）。ドライバの呼び出しの数え方: `cuMemAlloc_v2` の 1 回目が D、2 回目からが行のバッファ。**どれも、終了コード 0、最後の R1 と wR2 が CPU の run と同じ、警告は画面と .lst に 1 行ずつ（出る場合）、カードのメモリは 3 MiB に戻る（`nvidia-smi`）**:

| 壊し方 | 画面と .lst の警告（短縮） |
|---|---|
| ドライバが無い | `no GPU used (the NVIDIA driver (libcuda.so.1) is not installed)` |
| 古いドライバ（`cuModuleLoadDataEx` が 222） | `no GPU used (the NVIDIA driver is too old for the kernel (PTX 8.0, driver r525 or newer is needed))` |
| **行のモジュールだけ**読めない（2 回目の `cuModuleLoadDataEx`） | **警告なし**。積だけがカード（`.lst` の GPU の行は普通） |
| 行の最初のバッファが OOM（`cuMemAlloc_v2` の 2 回目）、途中（5 回目）が OOM | **警告なし**。積だけがカード（行のバッファは返す。その run では行をカードで作ることをもうしない） |
| 2 回目からの割り当てが全部 OOM | `the GPU failed in the product of cycle 1 (cuMemAlloc (11 MB): CUDA_ERROR_OUT_OF_MEMORY …)` |
| `cuLaunchKernel` が 4 回目から / 61 回目から失敗（719） | `the GPU failed in the product of cycle 1 (cuLaunchKernel: CUDA_ERROR_LAUNCH_FAILED …)` |
| `cuMemcpyHtoD_v2`（原子とヤコビアンの送り。直す前の形。今は `cuMemcpyHtoDAsync_v2`）が 4 回目から失敗 | `… failed in the product of cycle 3 (cuMemcpyHtoD: …)` |
| `cuMemsetD32Async` が 13 回目から失敗 | `… cycle 1 (cuMemsetD32Async: …)` |
| `cuStreamWaitEvent` が 21 回目から失敗 | `… cycle 1 (cuStreamWaitEvent: …)` |
| 持ち帰った D に NaN / yo に NaN | （この時点では）**警告なし**。有限でない和は D-154 の安全策が倍精度でやり直す（毎サイクルなので遅い）。main の取り込み後は、CPU の行で和を作り直して有限なら**カードのせい**とし、警告 1 行でカードをやめる（末尾の節） |
| カードが旗を立て続ける（`cuMemcpyDtoH_v2` の 4 バイトを 1 に） | **警告なし**。毎サイクル、今までの道（CPU の行 + カードの積） |
| ストリームが終わらない（`cuStreamQuery` が NOT_READY。上限 3 秒にして） | `… cycle 1 (the GPU did not finish the work on the card in 3 seconds)` |
| `--gpu --gpu`、`--gpu name`（名前の前） | 警告なし、GPU の行が 1 つ |
| `--gpu=1` / 名前なしの `--gpu` | ` ** Bad command line **`、終了コード 1 / 使い方、終了コード 0 |
| 実行中に `name.fin` ができる | 止まる。終了コード 0 |
| Ctrl-C（SIGINT）を 2、4、6 秒で | 終了コード 130。カードは 3 MiB に戻る |

偽のドライバ（`tests/unit/gpu_fake.py` の `rows=True`、`gpu_rows_fake.py`: 行のカーネルを CPU の倍精度のカーネルとヤコビアンの疎な行で動かす）の単体試験は、この全部と、旗、`KeyboardInterrupt`、メモリの返し、`check_rows` が受け取る行がカードの物であることを見る（GPU の無い機械でも通る）。

### 確かめた文書（行をカードで作る作業）

CUDA 12.9.1 の文書（`docs.nvidia.com/cuda/archive/12.9.1/`。文字にしたものは `scratchpad/cudadocs/` と `drvapi/`）と、nvcc は 12.0.76（PTX の作り。`scripts/build_ptx.sh rows`）。

| 文書 | 節 | 確かめたこと | 効いた所 |
|---|---|---|---|
| Programming Guide | Read-Only Data Cache Load Function（`__ldg`）、Global Memory | 計算能力 5.0 以上で、カーネルの間ずっと読み取り専用の物は `__ldg` で L1/テクスチャのキャッシュを通る。`const __restrict__` の付いたポインタなら、コンパイラが自分で見つけることもある | `rows.cu` の読み取り専用の配列の読み（原子・反射・演算の表）に `__ldg`。構造体の中のポインタには `restrict` が付けられないので明示した（初版は `__ldg` が無く、③で他の変更と一緒に入れて F が 46 → 24 ms） |
| Programming Guide | Warp Synchronize Functions（`__syncwarp`）、Warp Shuffle（`__shfl_xor_sync`） | sm_6x 以下では、`mask` の全スレッドが**収束して**同じ `__syncwarp` を実行する。`__syncwarp` はメモリの順も保つ（同じワープのスレッドがメモリ経由で渡せる） | ワープ全体が必ず通る所にだけ置いた（`tk_rows_f` の早い `return` は 1 ワープまるごと）。共有メモリの表とタイルを渡すのに使う |
| Programming Guide | Compute Capability 6.x（SM の構成）、Shared Memory | 6.1 は L1/テクスチャが 48 KB、共有メモリが SM あたり 96 KB（1 ブロック 48 KB まで） | 共有メモリを 21 KB（レジスタ 64 個）にして 1 つの SM に 4 ブロック（27 KB だと 3 ブロック） |
| Programming Guide | `__global__` function parameters | 引数は定数メモリで渡り、古い構造は 4 KB まで（Volta から 32 KB） | 引数の構造体 `RowsParams` は 712 バイト（ptxas の `cmem[0]` 1032 から運転手の 320 を引いた値。試験が見る） |
| Driver API | Stream Management（`cuStreamWaitEvent`）、Event Management（`cuEventRecord`） | イベントは何度でも記録し直せて、`cuStreamWaitEvent` は**呼んだ時に最後に記録された**状態を待つ。1 回目の記録の前は空の仕事 | `ready[2]`、`done[2]` の再利用。3 つ目の塊から前の積の `done` を待つ（最初の 2 塊は待たない） |
| Driver API | Stream synchronization behavior（レガシーの既定ストリーム）、API synchronization behavior（Memcpy） | レガシーの既定のストリームは、**非ブロックのストリームとは同期しない**。同期の `cuMemcpy…` は既定のストリームを通る。device → host は終わってから戻る | 2 本の非ブロックのストリームの仕事は、`cuMemcpyDtoH_v2`（同期）の前に `synchronize` で待つ（`Rows.sample`、`sums`）。**原子の送りを同期の `cuMemcpyHtoD_v2` にしたのは誤り**（ページ可能なメモリからの同期のコピーは、中継のメモリに写した時点で戻り、DMA の完了は保証されず、非ブロックのストリームとも順序が付かない。レビューの指摘 1）。末尾の「直しとマージ」で `cuMemcpyHtoDAsync_v2` に直した |
| nvcc ユーザーガイド | `--prec-div`、`--prec-sqrt`、`--fmad` | 既定は IEEE の丸め（`--prec-div=true`、`--prec-sqrt=true`）。`--fmad=false` で FMA を勝手に作らない | 倍精度の `/` と `sqrt` は `div.rn.f64`、`sqrt.rn.f64`。`-fmad=false` で `fmaf` を明示（前の作業と同じ） |
| PTX ISA | `cvt`（丸めの指定） | 整数から float への変換は丸めの指定が要る（`.rn`） | `(float)(int)位相` が `cvt.rn.f32.s32`（PTX の中で確かめた: `tests/unit/test_gpu_ptx.py` は、`add`、`sub`、`mul`、`fma`、`div`、`sqrt` が全部 `.rn` であること、`.approx`、`atom`、`red`、`.func`、`.ftz` が無いことを見る） |

### 精度

**行**（`scripts/dev/probe_gpu_rows.py compare`。最初のサイクルの、散らした 6 か所の反射の行を、倍精度の行（CPU）と比べる）: 列ごとの rms（差 / 倍精度の行）の最大。CPU の float32 の行とカードの行の比が 1 前後（カードの位相は固定小数点なので入力の丸めが違う）。

| 入力 | p | CPU の float32 | カード | カード / CPU |
|---|---:|---:|---:|---:|
| CCDC 2333601 | 1528 | 5.0e-7 | 5.0e-7 | 0.99 |
| CCDC 2506278 | 2441 | 9.5e-7 | 1.1e-6 | 1.17 |
| COD 2243787（EXTI） | 280 | 2.6e-7 | 2.6e-7 | 0.98 |
| COD 2023477（EXTI） | 405 | 2.8e-7 | 3.0e-7 | 1.09 |
| swat-t-p212121-79（SWAT） | 56 | 2.4e-7 | 2.6e-7 | 1.10 |
| COD 2243787 の双晶 | 280 | 1.4e-6 | 1.3e-6 | 0.99 |
| COD 2023091（HKLF 5） | 187 | 3.0e-7 | 3.2e-7 | 1.08 |
| COD 2023092（HKLF 5） | 53 | 2.4e-7 | 2.5e-7 | 1.05 |

誤差は CPU の float32 の行の 1.2 倍以内（指示の線は 2 倍）。

**1 サイクルの和**（同じ比べ。CPU の倍精度の行から作った和を基準に、`N` の上三角のフロベニウス相対誤差、yo と yc はノルムに対する相対）: カードは CPU の float32 と同じか少し小さい（例: 2333601 は N 1.10e-7 対 1.14e-7、yo 9.4e-8 対 1.0e-7、yc 1.4e-7 対 1.5e-7。2506278 は 6.8e-8 対 8.0e-8）。反射ごとの Fc²（最大の相対誤差。平均の 1e-4 以下は 1e-4 に切って）と重みの誤差も同じ程度（2333601: Fc² 1.5e-5 と 1.5e-5、重み 1.8e-6 と 2.1e-6）。

**通し**（`scripts/dev/compare_single.py`。既定の takanawa と `TAKANAWA_DOUBLE=1` の差。同じ入力・L.S. で `TAKANAWA_GPU=always`。CCDC の 2 件と COD の 22 入力、L.S. 0、1、10（CCDC は 0、1、3、10）の 73 行。入力は上の「通し（倍精度の takanawa との差）」と同じ）:

| | 値 / su の最大 | su の相対の最大 | R1、wR2、GooF の差の最大 | 1e-3 su までのサイクル数 | 最後まで単精度 |
|---|---:|---:|---|---|---|
| CPU の単精度（前の表） | 4.9e-5 | 5.7e-6 | 8.2e-9、1.6e-9、3.4e-8 | | 全部 |
| **行をカードで**（双晶と HKLF 5 も） | **4.5e-5** | **3.1e-6** | 8.2e-9、1.5e-9、3.3e-8 | **全部同じ** | **全部** |

双晶（COD 2243787）と HKLF 5（2023091、2023092）の行がカードの上なのが、この表の最後の版（双晶と HKLF 5 はそれ以前の版ではカードの上に無く、CPU の行だった）。この 3 つの値 / su の最大は 9.6e-6 以下で、CPU の単精度の同じ行（9.5e-6 以下）と同じ程度。CCDC 2530724（p = 6611）は L.S. 1 で値 1.0e-5 su、su 1.1e-6、L.S. 3 で 9.8e-6 su、7.0e-7（CCDC の 2 件の最大は 1.2e-5、3.1e-6）。

単体試験（`tests/unit/test_native_paths.py`、`test_hklf5_rows.py`、`test_twin_*.py`、`test_exti_*.py`、`test_swat*.py`、`test_abin_*.py`、`test_single_product.py` など 615 件）を `TAKANAWA_GPU=always` で本物のカードで回して全部通る（行をカードで作った和が 92 回で、どれも行が載った）。

### 時間

条件: Linux（Ryzen 5 3500、6 コア、GTX 1080 Ti、ドライバ 580.196）、`-t6`、L.S. 10、`flock -x`（ほかの作業の無い機械。各 run の前に CPU が 92% 以上空くのを待つ）、CPU（`--gpu` 無し）・**今まで**（`--gpu`。行は CPU、積はカード。dbc7dbf）・**新**（行もカード。7f9e447）を交互に。壁時間（秒）、中央値（最小〜最大）。ログは Linux の `~/tmp/tk/gpurows/f_*.log`、`repeat_new.log`。

| 構造（p、L.S.） | 回数 | CPU | 今まで | **新** | 新 / CPU |
|---|---:|---|---|---|---:|
| CCDC 2506278（2442、10） | 5 + 8 | 26.67（26.60〜28.03） | 17.09（17.02〜17.22） | **15.13**（15.06〜15.19、別の 8 回は 14.79〜14.98。1 回だけ 26.34） | 0.57 |
| CCDC 2333601（1529、10） | 5 | 8.39（8.37〜11.02） | 7.05（7.01〜7.11） | **6.48**（6.45〜6.49） | 0.77 |
| CCDC 2530724（6611、10） | 1 | 244.7 | 159.2 | **154.1** | 0.63 |
| COD 2023249（515、20） | 10 | 2.04 | 2.04 | 2.05（小さいので CPU。`GPU: not used` の 1 行） | 1.00 |
| COD 2244034（344、20） | 10 | 1.35 | 1.34 | 1.35（同上） | 1.00 |
| COD 2243923（67、10） | 10 | 0.64 | 0.64 | 0.64（同上） | 1.00 |

- 2506278 の「1 回だけ 26.34」: 5 回目の 1 回（CPU の時間と同じ）。同じ条件の別の 8 回（14.79〜14.98）には無く、画面が残っていないので原因は分からない（機械の負荷の瞬間か、カードが使われなかったか）。
- カードの最大の使用量（`nvidia-smi` を 100 ms ごと、context 込み）: 2506278 は 297 MiB（今まで 351）、2333601 は 221（259）、2530724 は 757（895）。
- 目標（`normal_sums` に当たる時間が、カードのカーネル（積と和）の時間の 1.3 倍以下）: **2506278 で `Rows.sums` 10 回が 1.04 秒、積のカーネルが 0.92 秒（比 1.13）、2530724 で 8.46 秒と 7.70 秒（比 1.10）**（`probe_gpu_rows.py split`。積のカーネルの時間は、カードのイベント。行のカーネルは積と重なるので、積のカーネルの時間の外に出るのは行の最初の塊と、D などを持ち帰る分だけ）。今まで（`normal_sums_gpu`）は 2506278 で 3.1 秒、2530724 で 15.3 秒。
- 1 サイクルの内訳（`probe_gpu_rows.py bench`、2506278、p = 2441、静かな機械）: `Rows.sums` の壁時間 103.9 ms（最小 103.7）。カーネルのイベントの時間は、F と微分 14.5、gather 10.1、積 93（2 本の stream が重なるので、積の時間は行のカーネルと取り合った分を含む。行を重ねる前の積だけは 84 ms）。2530724（p = 6610）は 840 ms（最小 839）、F 53、gather 43、積 765。乱数の構造（`memory` コマンド、反射は 15 p）の p = 4878 で 1 サイクル 269 ms のうち積が 249 ms、p = 9999 で 2128 ms のうち積が 2011 ms で、**行の生成は積の中に隠れる**（壁時間は積の 1.05〜1.1 倍）。

### 小さい構造の判定（行をカードで作るとき）

`--gpu` を付けた小さい構造の run（`TAKANAWA_GPU=always` でカードを使わせた）と CPU の run を、L.S. 10 で、`-t6` で 12 構造（3 回ずつ交互、`~/tmp/tk/gpurows/f_thr6.log`）、`-t1`、`-t2` で 3 構造:

| 構造 | n | p | `-t6` カード − CPU（秒） | `-t1` | `-t2` |
|---|---:|---:|---:|---:|---:|
| COD 1570811 | 105 | 12 | +0.15 | | |
| COD 2243923 | 1051 | 67 | +0.14 | | |
| COD 2022948 | 1411 | 88 | +0.12 | | |
| COD 2244157 | 1980 | 110 | +0.12 | | |
| COD 2023085 | 2887 | 105 | +0.13 | +0.10 | +0.12 |
| COD 2023450 | 2752 | 218 | +0.13 | | |
| COD 2243994 | 3777 | 268 | +0.11 | | |
| COD 2023475 | 5484 | 274 | +0.10 | | |
| COD 2243787 | 6797 | 280 | +0.10 | | |
| COD 2244034 | 4420 | 344 | +0.11 | 0.00 | +0.06 |
| COD 2023249 | 7726 | 515 | +0.03 | **−0.27** | **−0.10** |
| CCDC 2333601 | （書かない） | 1529 | **−1.89** | | |

（n は COD の測定の数。CCDC の n は書かない。）固定の損は 0.15 秒（立ち上げ、最初のコピー、和を持ち帰る分）。得は、CPU が行と積に使う時間で、**行は n·p に、積は n·p² に比例する**: 損得の差 = 0.15 − (a · サイクル数 · n · p + b · サイクル数 · n · p²)（`-t6`）を 2333601 と 2023249 の 2 点で合わせると a = 2.3e-9、b = 1.34e-12（秒）で、ほかの 5 構造の損（+0.10〜+0.13）を ±0.01 で当てる。式にすると、`-t6` で得 = 1.34e-12 · W、W = サイクル数 · n · p · (p + 1700)。`-t` が小さいと CPU が遅い分、得が大きい（2023249 で 6、2、1 スレッドの得が 0.12、0.25、0.42 秒: スレッド数の −0.6 乗）。

> **GPU を使うのは W ≥ 1.2e11 × (スレッド数 / 6)^0.6 のとき**（`gpu.is_small`。今までは W = サイクル数 · n · p² ≥ 1.5e11 × スレッド数 / 6）。上の 15 の測定（12 + 3）に当てると、損になる所（+0.03 の 2023249 の `-t6` を含む）は CPU、得になる所は GPU になる（2023249 の `-t1`、`-t2` は GPU、2244034 の `-t1` は損得なしの CPU）。今までの式は 2023249 の `-t1` で CPU（得を逃す）、新しい式は逃さない。

載せない入力（Debye-Waller の補正、1 つの測定が 32 線を超える、操作が 16 を超える群）は積だけがカードなので、得は積の分（b の項）だけで、この式では損になりうる（境のあたりで +0.1 秒以下）。

### カードのメモリ

`probe_gpu_rows.py memory --p N`（乱数の構造。異方性の原子 N / 9 個、反射 15 p、2 つの操作）の、自分のプロセスの確保量（`cuMemGetInfo` の差。context の約 160 MiB は別）:

| p | D と積のバッファ | 行（`grad` + 2 組の行 + ほか） | 合計（context 込みの目安） | 1 サイクル（積） |
|---:|---:|---:|---:|---:|
| 4878 | 182 MiB | 152 MiB | 約 0.5 GiB | 269 ms（249） |
| 6597（反射 18 p） | 334 MiB | 200 MiB | 約 0.7 GiB | 730 ms（680） |
| 9999 | 764 MiB | 304 MiB | 約 1.2 GiB | 2128 ms（2011） |

実構造の run の `nvidia-smi` の最大（context 込み、100 ms ごと）は 2530724（p = 6611）で 757 MiB（今まで 895）。式: D = 8 p² バイト（半分は使わない）、行 = 2 組 × 2048 × p × 4 バイト、`grad` = 2048 × 12 × 原子の数 × 4 バイト、反射ごとに約 80 バイト。**p = 4884 も 10000 も 8 GB のカードに収まる**（p = 10000 で 1.2 GiB）。D だけで 8 p² なので、8 GB に入る p は約 2 万まで（D と積のスクラッチで 16 p²）。（持ち帰る D をページロックの 8 p² バイトで持つ形は、末尾の「直しとマージ」で、詰めた三角を 2 × 16 MiB のページロックの帯で受ける形に替えた。ホストは p × p を持たない。）

### 次の段への注意と秒の見込み（cProfile、2 つの構造、`--gpu`、`-t6`）

行をカードで作ったあとの 1 回の run（2506278、14.4 秒。`~/tmp/tk/gpurows/f_prof.log`、`f_split.log`）と 2530724（152 秒。`f_prof2.log`、`f_split2.log`）で、時間が残っている所:

| 所 | 2506278 | 2530724 | カードの上に載せたときの見込み |
|---|---:|---:|---|
| サイクルのカード（行・積・D を持ち帰る） | 1.0 秒（10 回） | 8.5 秒 | — （この作業。積のカーネルの 1.1 倍） |
| **最後の su の行列**（倍精度の行と積、CPU） | **2.5 秒** | **21 秒** | D-158 で float でもよい。行（カードで作れる）と積（カード）で 2506278 は約 0.15 秒、2530724 は約 1 秒。su の誤差の測りと、相関が強い所だけ倍精度にする検査が要る |
| 行だけの計算（F と |F|²。`intensities`、Fourier・.fcf・統計のため、倍精度）| 0.96 秒（8 回） | 未測定 | `tk_rows_f` の位相 1 だけ（倍精度の位相で）: カードで 0.05 秒ほど。2506278 で 0.9 秒の得 |
| コレスキー分解と解（`do_scale_shifts`、dpotrf） | 0.85 秒（10 回） | 未測定 | 倍精度の `potrf` は p = 2441 で 5e9 flop、1080 Ti（倍精度 0.35 TFLOPS）で約 15 ms + D の行き来 5 ms で、CPU の 85 ms より短い: 0.6 秒の得。D をカードに残せば行き来は無い |
| 逆行列（`lapack.inverse`、dpotri） | 0.80 秒（12 回） | 未測定（p = 6611 で 1 回 約 5 秒の見込み） | p³ の倍精度。2506278 は CPU と同じ程度で、得は小さい（0.4 秒） |
| restraint の行を足す（`restraints.add_to`、密な行列） | 小さい | **46 秒（10 サイクル）** | 行をカードで作る前から CPU の仕事（D-157 の restraint の高速化）。D をカードに置けば、疎な restraint の行の足し込みはカードで作れる |
| restraint の評価（`evaluate_rigu` など） | 小さい | 17 秒 | 同上（CPU の Python と numpy の仕事） |
| 差フーリエ・.fcf・サイクルの表・原子の一覧 | 2.1 + 1.4 + 1.3 + 0.3 秒 | 未測定 | カードの仕事ではない（cctbx の FFT、Python の表） |

2506278 で、カードに載せられる所（最後の su 2.4 秒、Fc だけ 0.9 秒、コレスキー 0.6 秒、逆行列 0.4 秒）を全部載せると約 4.3 秒の得で、14.4 秒が約 10 秒になる（残りは差フーリエ、.fcf、表、Python の読み込みと立ち上げ）。2530724 は、152 秒のうち **restraint が 63〜66 秒、最後の su が 21 秒、逆行列と共分散が数十秒**で、行のカードはもう効かない（サイクルのカードは 8.5 秒）。この構造で CPU に圧勝するには、restraint の行の足し込みと評価、最後の su の行列、逆行列が先。

D をカードに残す形（次の段のコレスキー）への注意: 今は D（8 p² バイト。詰めた三角で受けるので、ホストが受けるのは p = 2441 で 24 MB、p = 6611 で 175 MB。持ち帰りは 1 サイクル p = 2441 で約 4 ms、p = 6611 で約 30 ms）を毎サイクル持ち帰る。コレスキーまでカードの上にするとこの行き来が無くなり、解（p 個の数）だけが戻る。restraint の行（疎）を D にカードの上で足すには、restraint の行の p 列の数と列の番号をカードへ送る（1 サイクル数 MB）。

### 試験（行をカードで作る作業）

- **新しい単体試験**: `tests/unit/test_gpu_rows.py`（偽のドライバ `gpu_fake.FakeDriver(rows=True)` の上で、カードのカーネルの代わりに `gpu_rows_fake.py`（C++ の倍精度のカーネルとヤコビアンの疎な行）が動く。GPU の無い機械で全部通り、本物のカードがあれば同じ試験が本物のカードでも動く）: ヤコビアンの疎な行と原子の 12 個の並び、プレーン・EXTI・SWAT・ABIN・双晶・EXTI と双晶・HKLF 5 の 3 件で、行をカードで作った和が CPU の単精度の和（`state(r, True)`、各部が最大の値の 1e-5 以内）と合うこと、載せない物（DW）は載らず積だけがカードに行くこと、`-t` と回によらず同じビット、`check_rows` の見本がカードの行であること、その列が雑音のとき倍精度に落ちること、カードの失敗（割り当て、起動、コピー、memset、イベント、持ち帰り）で CPU の結果とバイト単位で同じになり警告 1 行で後始末をすること、旗（float の範囲）で今までの道に戻ること、`KeyboardInterrupt` のあとカードが使えること、行のメモリだけが足りないとき警告なしで積だけをカードで作ること、行のモジュールが読めない（偽のドライバが知らない）ときも同じこと、小さい構造の線。`test_gpu_ptx.py` は 2 つの PTX（源の SHA-256、命令の丸め、`.approx`・`atom`・`.func` が無いこと、パッケージに入ること）。
- **Mac**（`tests/unit`、`tests/regression`、`tests/test_blas3_product.py`、最後のコミット）: 5492 通過、32 skip（本物のカードの試験）。
- **Linux（GTX 1080 Ti）**: 本物のカードの単体試験（`test_gpu_rows.py`、`test_gpu_ptx.py`、`test_gpu.py`、`test_gpu_run.py`、`test_native_paths.py`）169 件が通る。**`TAKANAWA_GPU=always`（全部の run がカードを使う。4 並列で 1 枚を分け合う）で、既定の試験 8136 通過・38 skip・2 xfail・失敗 0（24 分）、slow の試験 1971 通過・19 skip・17 xfail・失敗 0（2 時間）**。`--gpu` 無し（環境変数も無し）の既定の試験は 8136 通過・38 skip・2 xfail・失敗 0（16 分。slow の `--gpu` 無しは回していない: `--gpu` 無しの出力は上の 20 件で main と同じ）。前の版（行は CPU）の同じ試験は 8081 と 1971。双晶、HKLF 5、EXTI、SWAT、ABIN の単体試験（`test_native_paths.py`、`test_hklf5_*`、`test_twin_*`、`test_exti_*`、`test_swat*`、`test_abin_*`、`test_single_product.py`、`test_fork_blocks.py` の 615 件）は、`always` で本物のカードで通り、行をカードで作った和が 92 回。
- **`--gpu` 無しは main と 1 バイトも変わらない**: main（50c3ff3）と最後の版で、COD の 18 件と CCDC の 2 件の `.res`、`.lst`、`.fcf`、画面、終了コードを、時刻・時間・メモリの行を除いて比べた（`-t6`、`~/tmp/tk/gpurows/identity3.py`）: **20 件全部で同じ**。

## 直しとマージ（2026-12-24、`feat/gpu-rows`、レビューの指摘と `main`（edc851f）との合わせ）

前の節の作業のレビュー（Opus、読み取りだけ）の判定は「直しのあとマージしてよい」（式に、黙って違う結果になる食い違いは無い。マージの前に直すのは指摘 1 と 2、3 と 4 も同じときに）。ここは、その直し、`main`（`--gpu` の積と、メインメモリの削減 D-159 が入っている）の取り込み、本物のカードでの確かめ、合わせたあとの時間。CCDC の値と反射の数は書かない。入力と結果は Linux の `~/tmp/tk/rowsfix/`（git の外）。

### main との合わせ

`main` を `feat/gpu-rows` に merge した（rebase はしない）。衝突は `gpu.py`（`Device.close`）、`native_rows.py`（import、`normal_sums`、`build`）、`tests/unit/gpu_fake.py`（`__init__`、`_cuLaunchKernel`）の 3 つ。レビューの「マージのときに合わせる所」のとおりに合わせた:

1. **有限でない和の見分け**: main は `gpu.PLAN.on_card` が真のときだけ CPU の単精度で作り直して見分ける。`gpu.made_on_card(product)` が、`card.sums()` が成功したときにも、`normal_sums_gpu` が成功したときにも立てる。有限でないとき、`ls.native_sums` を先に外し、CPU の行で作り直し（`card=False`）、有限ならカードのせいとして外し（`gpu.not_finite`。警告 1 行）、有限でなければ入力のせいで、カードは責めない。カードの和の `normal` はホストの普通の配列なので、カードを閉じても無効な番地を指さない。
2. `normal_sums(…, card=True, product=NOT_CHOSEN)`: 両方を残した（`card=False` のときは `product` を見ない）。
3. **例外**: `gpu_rows.begin`（`prepare` を含む）、`Rows.sample`、`Rows.sums` を `gpu._driver_calls` で包む（`build` は `GpuError` しか受けない）。`check_rows` 全体は包まない（`LostColumn` が化ける）。
4. **`gpu_rows.attach`** は `Exception` を受けて「行だけ無し」（`rows.ptx` の `OSError`、ログの `UnicodeDecodeError`。`Cancelled` は通す）。ログは `decode(errors="replace")` と `_one_line`。
5. **後始末**: `Device.close` は「待つ（行の stream も）→ 行 → 積 → stream → 行のモジュール → 積のモジュール → context」の順。`hung` と fork の枝は行にも `forget()`。`Rows.close` は main の `Product.close` と同じ形（stream、event、各バッファ、ページロックのメモリを 1 つずつ `give_back`。カードが `hung` なら `forget()`、fork した子なら何も呼ばない）。`release_extras` は例外を出さない。
6. **`gpu.product()`**: 古い `Product` を閉じる前に、行を閉じる（p が途中で増える遅れた ANIS で、古い `Rows` が場所を取ったままにならない）。同じ p と塊の `Product` が残っていれば行は閉じない。
7. `memory_needed` は main の `blocks` 付きの形のまま。行の分は `begin` が別に見る（足りなければ積だけ）。
8. **偽のドライバ**（`gpu_fake.py`）: 行のカーネルの起動を、積と同じに、`_enqueue` に載せる（`Params` は毎回同じ物を書き換えるので、起動のときに `from_buffer_copy` で写す。`touches` に行が読み書きする物を入れる）。「ページ可能なメモリからの `cuMemcpyHtoD_v2` が戻ったあと、DMA が着くのが遅い」型（`delay_pageable`）、ある stream を先に動かす型（`run_first`）、ある event の `cuStreamWaitEvent` を無かったことにする型（`ignore_waits`）、ちょうど 1 回だけ失敗させる（`fail(..., once=True)`）を足した。行のカーネルを持たない偽のドライバでは行のモジュールが読めない（218）ことにした（main の試験が数える `cuModuleUnload` を増やさない）。
9. **`is_small`**: 式はブランチの物（W = サイクル数 · n · p · (p + 1700) ≥ 1.2e11 × (スレッド数 / 6)^0.6）、`plan` の `native`（`native_rows.usable`）の条件と文は main の物。main の CPU が速くなった（D-157 など）あとの境の近くを下で測り直した。
10. `native_rows.VERSION` は 10（main）。`rows.cpp` の差分に `tk_rows_single` の変更は無く、カードの式はそのまま（`rows.cu`、`rows.ptx` は変えていない）。

main の取り込みで、**D はホストでは詰めた三角**（`normal_sums` の戻り値と同じ）で受ける形に揃えた（下の指摘 3）。`GPU:` の行は、カードの最初の和が出来たあとに書く（指摘 2）。その試験は main の 6 つの試験（`choose` の直後に行を見ていた）を、`made_on_card` のあとに見る形に替えた。

### 指摘 1: 原子とヤコビアンの送りが、カーネルの前に着く保証が無い

**文書**（CUDA 12.0.1 の Driver API、`docs.nvidia.com/cuda/archive/12.0.1/cuda-driver-api/`。自分で取って読んだ）:
- 「API synchronization behavior」の Memcpy、Synchronous: "For transfers from pageable host memory to device memory, a stream sync is performed before the copy is initiated. The function will return once the pageable buffer has been copied to the staging memory for DMA transfer to device memory, but the DMA to final destination may not have completed."（ページ可能なメモリからの同期のコピーは、中継のメモリに写した時点で戻る）。ピンドメモリからは「ホストに対して同期」。device → host は終わってから戻る。Asynchronous: "For all other transfers, the function is fully asynchronous. If pageable memory must first be staged to pinned memory, this will be handled asynchronously with a worker thread."（`Async` はページ可能なメモリからでも非同期。元のメモリはストリームの同期まで変えない）。Memset: 同期の memset も、ピンドメモリと Unified Memory の外ではホストに対して非同期。
- 「Stream synchronization behavior」: "The legacy default stream is an implicit stream which synchronizes with all other streams in the same CUcontext except for non-blocking streams"。行の stream は `CU_STREAM_NON_BLOCKING`。

つまり、前の作りの `cuMemcpyHtoD_v2`（レガシーの既定ストリーム）の戻りは、DMA の完了も、非ブロックの stream の `tk_rows_f` との順序も保証しない。2 サイクル目からは同じ番地に前のサイクルの値が残っているので、カーネルが着く前の値を読んでも有限で近い値になり、`check_rows` を抜けうる。

**直し**: `gpu_rows.Packed.put(arrays, stream)` は `cuMemcpyHtoDAsync_v2` を行の stream（`Rows.stream`。作るのを `fixed.put` の前にした）に置き、元の配列を `Packed.host` に持つ（`Packed.done()` が `Rows.sample` と `Rows.sums` の stream の同期のあとで手放す。同期の前に次の `put` が来たら先に同期する）。**`gpu.Product.add_double`（`cuMemcpyHtoD_v2` のすぐあとに `compute_stream` でカーネル）の同じ形も**、`cuMemcpyHtoDAsync_v2` を `compute_stream` に置く形に直した（関数の最後が `synchronize(compute_stream)` なので、元の行列は戻るまで変わらない）。ページロックのメモリに写してから送る形は取らなかった（ドライバが裏のスレッドで中継するので、1 サイクル約 1 MB で遅くならない。同期のコピーの形と交互に 5 回ずつ: 2506278 は 9.97 秒と 9.93 秒、2333601 は 4.04 秒と 4.03 秒で、差は揺れの中）。
`cuMemcpyHtoD`、`cuMemset`、`cuMemcpyDtoD` の全部を見た: `cuMemcpyHtoD_v2` はこの 2 か所だけだった。`cuMemset` は全部 `cuMemsetD32Async`（stream 順）。`cuMemcpyDtoH_v2`（同期）は、読む物を作った stream を `synchronize` で待ったあと（`Rows.sample`、`Rows.sums`、`Product.finish`）か、モジュールの最初の設定の読み出し。`cuMemcpyDtoD` は使っていない。
**試験**: 偽のドライバの `delay_pageable`（ページ可能なメモリからの `cuMemcpyHtoD_v2` が戻り、DMA は、レガシーの stream や context の同期、同期の device → host のコピー、`cuMemFree` のときに着く。非ブロックの stream の同期では着かない）で、直した形が CPU の和と合うこと、直す前の形（試験の中の `put_before`、`add_double_before`）では最初の行が違うこと（カードが以前に持っていた物から作られる）を見る。

### 指摘 2: 最初のサイクルが倍精度に落ちると、`.lst` が「GPU を使った」と嘘を書く

`gpu.choose` が先、`check_rows` が後になった（行の見本がカードの行になったため）ので、`choose` が書いていた `GPU: <名前> (product of the normal equations)` が、最初のサイクルが `LostColumn` で倍精度に落ちる run（異常散乱なしで対称中心にある重原子、P2₁ の極軸）でも出ていた（レビューが偽のドライバで再現）。**`choose` は書かず、`gpu.made_on_card(product)`（`card.sums()` か `normal_sums_gpu` の成功のあと）が、最初のときに `state` を `gpu` にして書く**。最初のサイクルが倍精度に落ちた run は `end_cycles` が `GPU: not used, the product was made in double precision (…)` を書く。最初の和でカードが失敗したときは、行は書かれず警告 1 行だけ（前は行のあとに警告）。試験: `test_gpu_run.py` の `test_a_first_cycle_that_goes_on_in_double_precision_is_not_said_to_have_used_the_card`（行をカードで作る偽のドライバで `check_rows` が `LostColumn` を出す run を、`job.run` で回し、`.lst` に「使った」の行が無く「not used」が 1 行あること。`choose` が書く形に戻すと落ちることを確かめた）、`test_gpu.py` の `choose` と `made_on_card`。

### 指摘 3: ページロックの D を run の終わりまで持つ

D（8 p² バイト）を、ページロックのメモリに持ち続けていた（p = 6611 で約 350 MB、p = 10000 で 760 MB）。D-159（主メモリを減らす）と逆。**直し**: D は `perf/memory` の形、**詰めた上三角**で受ける。`Rows` が持つページロックのメモリは 2 × 16 MiB（`gpu_rows.STAGE` の 2 枚）だけ。`Product.finish(out, stage)`（1 次元の `out`）が、D を帯（行）ごとにこの 2 枚へ `cuMemcpyDtoHAsync_v2` で受け、カードが次の帯を写す間にホストが前の帯を `out` に詰める（main が積の側に入れた形と同じ。`Product._packed(out, stage)`）。ホストの `normal` は毎サイクル新しい詰めた配列（`np.empty(p (p + 1) / 2)`）で、`reduced_equations` がそれを使う。**p × p は、ホストのどこにも無い**。`end_cycles`（最後のサイクルのあと、最後の su の行列を作る前）が `gpu.release_rows()` で、行のカードのバッファとページロックのメモリを返す。旗が立ったとき（行をやり直す）は、D を受けずに積の stream だけ待つ（`Product.abandon`）。
`Product._packed` の `finally` の `synchronize` は、`hung` のカードをもう 60 秒待たない（`hung` なら待たず、event も返さない）。`Rows.abandon` も同じ。ホストのメモリの見積もり（`threads_that_fit`、`product_tiles.plan`）には、ページロックの 32 MiB（p によらない定数）を入れていない（この道では CPU のスレッドは行を作らない。積だけの道に戻ったときの 32 MiB は、メモリの上限の半分の枠に比べて無視できる）。
速さ: 乱数の構造（`probe_gpu_rows.py memory`）で、帯の大きさ（4、16、32 MiB）では 1 サイクルの時間が変わらない（他の作業が走る機械での測り）。静かな機械（`flock -x`）で、前の形（ページロックの密な 8 p² を 1 回持ち帰る）と交互に 2 回ずつ: **p = 4884 で 1 サイクル 260 → 267 ms（+7 ms、+2.7%）、p = 10000 で 2082〜2121 → 2131〜2151 ms（+29〜+49 ms、+1.4〜2.3%）**。詰める分（Python の行ごとの代入、毎サイクルの新しい配列のページ割り当て）。run 全体では 10 サイクルで 0.1〜0.5 秒で、下の表のとおり、速さは落ちていない（2530724 は 68.6 秒で、main の `--gpu` の 74.3 秒より速い）。カードで詰めて半分にして送る形（`tk_pack`）は、この差が run 全体の 0.5% 未満なので、足さなかった。

### 指摘 4、5、6

- **4（行のメモリの見積もり）**: `gpu_rows.memory_needed(p, n, block, atoms, entries, heavy, lines, types)`: 2 組の行（`2 × 4 · min(block, n) · p`）、`grad`、`heavy`、反射ごとの量（`info` 48、`out` 32、双晶の割合 64 バイト）、1 回だけ送る配列と毎サイクルの配列（ヤコビアンの項の数 `entries` から）に 1/8 の余白、余白 64 MiB。試験が、実際の確保（偽のドライバの `bytes_held`）以上で、実際の 1.3 倍以内（+ 64 KiB）であることを、プレーン、EXTI、双晶で見る。`prepare` も `begin` の同じ `try` に入れ、OOM（`CUDA_ERROR_OUT_OF_MEMORY`）なら `kept.close()`、`gpu_rows_refused` に理由を書き、警告なしで積だけをカードで作る（その run では行をもう頼まない）。9 番目の確保（最初の `prepare` の中）を 1 回だけ失敗させる試験で見た。
- **5（fork した子の `Rows.__del__`）**: `Rows.close` の頭で `os.getpid() != device.pid or device.hung` なら `forget()`（ドライバを呼ばない）。`Device.pid` を替えて子の形にした試験で、`__del__` がドライバを呼ばないこと。
- **6（小さい物）**: `gpu_rows.py` の頭の説明を直した（双晶も HKLF 5 も載せる、操作の上限は 16、送りと D の帯）。`probe_gpu_rows.py` に `--log FILE`（`takanawa.gpu` と `takanawa.single` の DEBUG のログを残す）を足した（`.lst` には書かず、DEBUG のログだけに残す）。`Rows.abandon` は `hung` のカードを待たない。

### 確かめた文書（この作業）

| 文書 | 節 | 確かめたこと | 効いた所 |
|---|---|---|---|
| Driver API（CUDA 12.0.1） | API synchronization behavior（Memcpy、Memset） | ページ可能なメモリからの同期のコピーは中継のメモリに写した時点で戻り、DMA の完了は保証されない。`Async` は完全に非同期（ページ可能なメモリは裏のスレッドで中継。元は stream の同期まで変えない）。同期の memset はピンドメモリ以外でホストに対して非同期 | `Packed.put`、`Product.add_double` を `cuMemcpyHtoDAsync_v2` に。元の配列を同期まで持つ |
| Driver API（CUDA 12.0.1） | Stream synchronization behavior（Default stream） | レガシーの既定ストリーム（同期の `cuMemcpy…` が通る所）は、`CU_STREAM_NON_BLOCKING` の stream とは同期しない | 非ブロックの stream の仕事の前に着く保証は、同期のコピーには無い。偽のドライバの `delay_pageable` |
| Driver API（CUDA 12.0.1） | `cuMemcpyHtoD`、`cuMemcpyHtoDAsync`、`cuMemsetD32`、`cuMemsetD32Async`（Memory Management） | 同期の物は既定のストリームに入る。`Async` は渡したストリームの順 | 全部の呼び出しを見直した（指摘 1） |

### 試験（この作業）

- **偽のドライバの試験**（GPU の無い機械で通る。`test_gpu_rows.py` の偽のドライバは eager と lazy（`delay_pageable` つき）の 2 通り、`card` の試験は本物のカードも）: 原子とヤコビアンの送りが行の stream の `Async` であること（`cuMemcpyHtoD_v2` が 0 回）と、`delay_pageable` で直す前の形が見つかること（`Packed.put`、`Product.add_double`）、`ready` と `done` の待ちを外すと違う和になること（`run_first`、`ignore_waits`）、まだ待たれていない送りの上に次の `put` が来ても先に着くこと、和が詰めた三角で（`normal.shape == (p (p + 1) / 2,)`）ホストに p × p が無いこと（ページロックは 2 × `STAGE` が最大）、帯の大きさ（4 行から 1 行まで、帯より行が大きい）によらず同じ和、`end_cycles` で行が返り次の run で作り直すこと、`gpu.product` が p の違う古い行を先に返すこと、`memory_needed` が実際の確保以上で 1.3 倍以内、`prepare` の中の OOM で積だけになり行が返ること、ドライバの答えでない例外（`OSError`）が警告 1 行と CPU の結果になること、カードの和が有限でないとき CPU が作り直しカードを外すこと、後始末（待ちが終わらない、全部の呼び出しがエラー、`cuMemFree` や `cuStreamDestroy` が例外、行の `close` が例外、fork した子）、`Device.close` が行の stream を待つこと、行のモジュールが読めない 3 通り（ドライバの答え、ファイルが読めない、ログが UTF-8 でない）、`hung` のカードを `abandon` と `_packed` の `finally` が待たないこと。
- `test_gpu_run.py`: 行をカードで作る run の `.lst`（使った行が 1 つ）、**最初のサイクルが倍精度に落ちた run の `.lst`（「使った」が無い）**。`test_gpu.py`: `choose` と `made_on_card`、`add_double`。
- **Mac**（`tests/unit`、`tests/test_blas3_product.py`）: 5903 通過・37 skip・失敗 0（3 分 7 秒。skip は本物のカードの試験）。
- **Linux（GTX 1080 Ti）**: 本物のカードの単体試験（`test_gpu_rows.py`、`test_gpu.py`、`test_gpu_run.py`、`test_gpu_ptx.py`）332 通過・1 skip・失敗 0（偽のドライバの試験が、本物のカードの変種でも動く）。**`TAKANAWA_GPU=always`（全部の run がカードを使う）で、既定の試験 8555 通過・43 skip・2 xfail・失敗 0（11 分 49 秒）、slow の試験 1977 通過・13 skip・17 xfail・失敗 0（56 分）**。`--gpu` 無し（環境変数も無し）の既定の試験は 8555 通過・43 skip・2 xfail・失敗 0（16 分 16 秒）。slow の `--gpu` 無しは回していない（出力は main と同じ。下）。
- **`--gpu` 無しの出力は main（edc851f）と同じ**: COD の 10 件（1566848、1567881、1570811、1571068、2022811、2023085、2023249、2243787、2243994、2244034）と CCDC の 2 件で、`.res`、`.lst`、`.fcf`、画面、終了コードを、時刻・時間・メモリの行を除いて比べた（`-t6`、`~/tmp/tk/rowsfix/identity4.py`）: **12 件全部で 0 行の違い**。

### 精度（この作業）

`scripts/dev/compare_single.py`（既定の takanawa と `TAKANAWA_DOUBLE=1` の差。`TAKANAWA_GPU=always`。CCDC の 2 件と COD の 22 入力の 73 行。前の節と同じ入力・L.S.）: 値 / su の最大 **4.5e-5**（COD 2243923、L.S. 1）、su の相対の最大 **3.1e-6**（CCDC 2506278、L.S. 3）、R1・wR2・GooF の差の最大 8.2e-9、1.5e-9、3.3e-8、**1e-3 su までのサイクル数は CPU の単精度と全部同じ、全部が単精度のまま終わった**。前の節の値（4.5e-5、3.1e-6、8.2e-9、1.5e-9、3.3e-8）と同じで、CPU の単精度の表（4.9e-5、5.7e-6）の範囲に入る。CCDC 2530724（p = 6611）は L.S. 1 で 1.0e-5 su、su の相対 1.1e-6、L.S. 3 で 9.8e-6 su、7.0e-7（前と同じ）。行の式とカーネルは変えていないので、行の精度の表（上）も同じ。

### 壊れ方の試験（本物のカード、本物のコマンドライン。この作業の版）

`cli.main(["2333601", "-t6", "--gpu"])` を、ドライバの関数を 1 つだけ壊して回した（`~/tmp/tk/rowsfix/failrun4.py`、`fails4.sh`。前の節の 25 通りのうち、行に関わる物と後始末が変わった物に、新しい 4 通りを足した。カードを壊すカーネル（不正な番地）は起こしていない）。**どれも、終了コード 0（Ctrl-C は 130）、最後の R1 と wR2 が CPU の run と同じ、警告は画面と .lst に 1 行ずつ（出る場合）、カードのメモリは終わると 5 MiB（何も走っていないときの値）に戻る（`nvidia-smi`）**:

| 壊し方 | 画面と .lst の警告（短縮）、`.lst` の GPU の行 |
|---|---|
| ドライバが無い / 古いドライバ（`cuModuleLoadDataEx` が 222） | `no GPU used (…)`。GPU の行は無い |
| 行のモジュールだけ読めない（2 回目の `cuModuleLoadDataEx`） | 警告なし。積だけがカード（GPU の行あり） |
| 行の最初のバッファが OOM（`cuMemAlloc_v2` の 2 回目）/ 途中（5 回目） | 警告なし。積だけがカード |
| **新**: `prepare` の最初のバッファ（9 回目の `cuMemAlloc_v2` だけ）が OOM | 警告なし。積だけがカード（行のバッファは返す） |
| 2 回目からの割り当てが全部 OOM | `the GPU failed in the product of cycle 1 (cuMemAlloc (11 MB): CUDA_ERROR_OUT_OF_MEMORY …)`。GPU の行は無い（最初の和が出来ていない） |
| `cuLaunchKernel` が 4 回目から / 61 回目から失敗（719） | `… cycle 1 (cuLaunchKernel: CUDA_ERROR_LAUNCH_FAILED …)`。GPU の行は無い |
| 原子の送り（**`cuMemcpyHtoDAsync_v2`**）が 4 回目から / **新**: 1 回目から失敗 | `… cycle 3 (cuMemcpyHtoDAsync: …)`（GPU の行あり）/ `… cycle 1 (…)`（無し） |
| `cuMemsetD32Async` が 13 回目から、`cuStreamWaitEvent` が 21 回目から失敗 | `… cycle 1 (cuMemsetD32Async: …)`、`… (cuStreamWaitEvent: …)`。GPU の行は無い |
| 持ち帰った D（詰めた三角）に NaN / yo に NaN | `… cycle 1 (the sums of the GPU were not finite, those of the CPU are)`（main の見分け: CPU の行で作り直すと有限なので、カードのせい。GPU の行はある） |
| カードが旗を立て続ける（`cuMemcpyDtoH_v2` の 4 バイトを 1 に） | 警告なし。毎サイクル、今までの道（CPU の行 + カードの積） |
| ストリームが終わらない（`cuStreamQuery` が NOT_READY。上限 3 秒にして） | `… cycle 1 (the GPU did not finish the work on the card in 3 seconds)` |
| **新**: 30 回目の `cuLaunchKernel` のあと、全部のドライバの呼び出しが 719（context が壊れた形） | `… cycle 1 (cuLaunchKernel: CUDA_ERROR_LAUNCH_FAILED …)`。run は終わり、終了コード 0 |
| `--gpu --gpu`、`--gpu name`（名前の前）、`--gpu=1`、名前なしの `--gpu`、実行中に `name.fin` | 前の節と同じ（警告なし・GPU の行 1 つ / `Bad command line`・終了コード 1 / 使い方・終了コード 0 / 止まる・終了コード 0） |
| Ctrl-C（SIGINT）を 2、4、6 秒で | 終了コード 130 |

### 時間（`flock -x`、ほかの作業の無い機械、各 run の前に CPU が 92% 以上空くのを待つ。`-t6`、L.S. 10、2026-12-24 14:34〜14:54）

壁時間（秒）、中央値（最小〜最大）。**CPU** は同じ版を `--gpu` 無しで、**今まで**は `main`（edc851f）の `--gpu`（行は CPU、積はカード）、**新**は行もカード。**直す前**は merge の前の版（ec37957。メモリの削減の前の main の上）。ホストは最大の常駐メモリ（`/usr/bin/time`）、カードは `nvidia-smi` の最大（100 ms ごと、context 込み）。ログは `~/tmp/tk/rowsfix/timing.log`（交互に、構造ごとに `rowscpu`、`rows`、`old`、`maing`）。

| 構造（p） | 回数 | CPU | 今まで（main の `--gpu`） | 直す前 | **新** | 新 / CPU |
|---|---:|---|---|---|---|---:|
| CCDC 2506278（2442） | 5 | 21.40（21.34〜21.45） | 12.01（11.91〜12.08） | 14.85 | **9.95**（9.93〜9.99） | 0.46 |
| CCDC 2333601（1529） | 5 | 5.87（5.78〜5.89） | 4.63（4.62〜4.83） | 6.31 | **4.02**（3.98〜4.06） | 0.68 |
| CCDC 2530724（6611、restraint が多い） | 3 / 1 | 165.3 | 74.3 | 153.8 | **68.6**（68.4〜68.7） | 0.41 |

| 構造（p） | CPU のホスト | 今まで | 直す前 | **新のホスト** | 新のカード（今まで） |
|---|---:|---:|---:|---:|---:|
| 2506278 | 1108 MB | 1141 MB | 1170 MB | **976 MB** | 297 MiB（351） |
| 2333601 | 558 MB | 710 MB | 714 MB | **621 MB** | 221 MiB（259） |
| 2530724 | 1571 MB | 2072 MB | 6313 MB | **1622 MB** | 757 MiB（895） |

- 行をカードで作ると、main の `--gpu`（積だけ）より、2506278 で 12.0 → 9.95 秒、2333601 で 4.63 → 4.02 秒、2530724 で 74.3 → 68.6 秒。ホストのメモリは、行（2530724 で 1 サイクル約 3 GB）を CPU が作らないので、積だけの `--gpu` より少なく、CPU だけと同じ程度（2530724 は +51 MB。ページロックの 32 MiB と CUDA の context）。
- 2530724 の 68.6 秒の内訳は測り直していない。restraint の行の足し込みは、main の D-157 で 63〜66 秒から 1.3 秒になった（`restraint-speed.md`）ので、前の節の内訳（restraint 63〜66 秒）は古い。

### 26 秒の件（前の節: 2506278 の 5 回のうち 1 回だけ 26.34 秒）

`takanawa.gpu` と `takanawa.single` の DEBUG のログを取りながら（`~/tmp/tk/rowsfix/dbg.py`、`dbg30.sh`）、2506278 を `--gpu`、`-t6`、L.S. 10 で **30 回**、`flock -x` の静かな機械で回した。**30 回とも 9.90〜10.06 秒、警告 0、`.lst` に GPU の行、DEBUG のログは `GPU: …` の 1 行だけ**（行を CPU に戻した理由も、倍精度に落ちた理由も出ていない）。遅い回は出なかったので、原因は分からないまま。前の測りの 26.34 秒は、CPU の時間と同じで、カードが使われなかった run と思われる。画面が残っていないので、警告が出たかは分からない。仮説は 2 つ: (1) カードを開く時に、ほかの作業の `nvidia-smi` や試験がカードを握っていて「カードが使えない」警告になった（`flock -x` は他の作業の試験を止めるが、`flock` を取らないプログラムは止めない）、(2) 最初のサイクルが `LostColumn` で倍精度に落ちた（指摘 2 の道。今は `.lst` が「not used」と言う）。(2) は同じ入力なら毎回同じに起きるはずで、5 回に 1 回と合わず、30 回でも出なかった。今後 26 秒が出たら、`.lst` の GPU の行と DEBUG のログ（`probe_gpu_rows.py --log`）が理由を残す。

### 小さい構造の判定の確かめ直し（境の近くの 3 つ。`TAKANAWA_GPU=always` と CPU、`-t6`、5 回ずつ交互、秒）

W = サイクル数 · n · p · (p + 1700)、線は 1.2e11（`-t6`）。

| 入力 | W / 線 | CPU | カード | カード − CPU | 判定（`gpu.is_small`） |
|---|---:|---:|---:|---:|---|
| COD 2023249（p = 515）、L.S. 10 | 0.73 | 1.05 | 1.10 | +0.05 | 小さい（CPU）。合っている |
| COD 2023249、L.S. 20 | 1.47 | 1.40 | 1.38 | −0.02 | カード。損得なし（−0.02 秒） |
| CCDC 2333601（p = 1529）、L.S. 1 | 1.25 | 2.89 | 2.76 | −0.13 | カード。合っている |

式は、損になる所を CPU、得になる所をカードにする（境の ±0.1 秒の中では損得なし）。固定の損 0.15 秒と得の係数 1.34e-12 は変えない（main の CPU が速くなったあとでも、符号は合う: 予測は +0.03、−0.09、−0.05 秒で、測りは +0.05、−0.02、−0.13 秒）。「約 800 パラメータ」は、式から出し直すと、n が p の 15 倍（COD の 9 件が 13〜24 倍）で 10 サイクルなら **約 600**（n が 12 p で 650、24 p で 450）。公開文書はこの値にした。


## 最後の su の行列をカードで作る（`takanawa --gpu`、2026-12-24、issue #10、D-158、ブランチ `feat/gpu-su`）

D-158（持ち主、2026-12-23）: 「最後の su の行列は、su の誤差が実用上困らないなら倍精度でなくてよい。`--gpu` ではできるだけ計算をカードに載せ、行き来を減らす」。前の節までは、この行列（2530724 で約 21 秒、2506278 で約 2.5 秒）だけが CPU の倍精度（行も積も）だった。ここでは、行をカードの float のまま作り、積を精度を上げたカーネルに替えて、カードで作る。あわせて、D のカードの上の持ち方を詰めた三角（約 4 p²）にし、カードを使うかの判定を機械（カードと CPU）に合わせた。CCDC の値は書かない（番号で構造を指す。パラメータの数、時間、メモリは書く）。入力と結果は Linux の `~/tmp/tk/gpusu/`（git の外）。

### 要約

- **選んだ形**: 行はカードの float（`rows.cu`、サイクルと同じ）。積は `tk_product_exact`（`product.cu`）: **4 行ずつ `fmaf` で足した float の鎖の和を、float の対 (hi, lo) に TwoSum で足す**（鎖の和の足し算の丸めの誤差を `lo` に集める）。サイクルの積（256 行の鎖、float の合計）より、行列の要素の誤差 max |Δ| / sqrt(d_i d_j) が **15〜50 倍小さく**（2.2〜3.6e-7 → 7〜8e-9）、カーネルの時間は **2.1 倍**（p = 6611、2048 行の塊で 12.6 → 26.5 ms）。2530724 の 1 回の和は約 1.6 秒。
- **見張り**（`Refinement._final_matrix_is_reliable`）: コレスキー因子があり、逆行列が有限で、`require_identified` が通り、**D_i (A⁻¹)_ii の最大が 1000 以下**のときだけ、その行列を使う。D_i = A_ii（消去、restraint、DAMP のあとの対角）と「スケール因子を消す前の対角（`k² d_i / norm`、DAMP の分を掛けた物）」の**大きいほう**（A_ii (A⁻¹)_ii = 1 / (1 − R_i²) は、列が消去で小さくならなければ D_i (A⁻¹)_ii と同じ。レビューの指摘 1 の直し: 下の「レビューの指摘の直し」）。外れたら CPU の倍精度で作り直す（DEBUG のログだけ。`L.S. 0` では `.lst` の GPU の行が「使わなかった」になる）。**COD の 17 件と CCDC の 3 件（2333601、2506278、2530724）、合成の 5000 パラメータ 2 件で掛かったのは 0 件**（最大は 2333601 の 489。前の測り方の最大は 488）。
- **誤差**: 見張りを通る実構造の su の相対のずれは **6.2e-7 以下**（2333601 が最大）。見張りを通る合成の入力（条件の悪い対）でも 6e-6 以下。
- **時間**（`-t6`、L.S. 10、前は 5ebf5fe）: 2333601 4.01 → **3.67** 秒、2506278 9.95 → **7.71**、2530724 68.41 → **48.52**（`L.S. 0` は自由変数のある入力で、下の「レビューの指摘の直し」の表: 行列を 1 回だけ作る形に直したあとの値）。ホストの最大の常駐メモリも減る（2506278 で 948 → 481 MB）。
- **VRAM**: D は上三角のバンド（128 行ずつ）で **8 p² → 4 p²**、倍精度の塊のための 8 p² のスクラッチは**バンド 1 つ（1 MiB × p / 1000）**に。`memory_needed` = 4 p² + 行のバッファ + 256 MiB（下の式と表）。同じカードに入る p がほぼ 2 倍になる。
- **CPU だけの run**: 同じ工夫（float の行 + 短い鎖の `ssyrk`）は**得が無い**（短い鎖の `ssyrk` は倍精度の `dsyrk` の 2.6〜2.9 倍遅い。下の表）。製品には入れていない。
- **カードを使うかの判定**: カードの公称の FP32 と CPU の `ssyrk`（起動時に 5 ms 弱、境の近くだけ測る。√2 の累乗に丸める）で、遅いカードと速い CPU の組ではカードを使わない。1080 Ti + Ryzen 5 3500 では今までの線と同じ。
- **コーディネーターの依頼の 2 件**（この作業の最初の直し）: (1) 最初のサイクルの和がカードで出来たあと捨てられると、`.lst` に「GPU: …」が残った件。(2) `Rows.close` が自分の stream を待たない件。下の「依頼の 2 件」。

### 作り

`--gpu` でカードがサイクルを作った run（と、`L.S. 0` でカードを使うと決まった run）は、最後の su の行列（`Refinement._build_covariance_of`。`_last_cycle_in_double` も同じ関数を通る）を次の形で作る。

1. `native_rows.build` が `ls.for_final_su` を見て、`final_sums` を呼ぶ。`gpu.choose_final`（カードがサイクルで使われていれば同じ `Product` と `Rows`）→ `gpu_rows.begin`（行の道具）→ **`check_rows`（サイクルと同じ見張り。サイクルが 1 本も無い `L.S. 0` でも要る）** → `Rows.sums(exact=True)`。D は、塊の順に、`tk_product_exact` が足す。カードが使えない、行をカードで作れない入力（Debye-Waller の補正など）、float の範囲を出た旗、有限でない和、`LostColumn` は、CPU の倍精度（今までの形）。
2. 行列を作ったあと、ダンピングを足し、**見張り**に掛ける: 因子と逆行列を 1 回作り（su を作る逆行列と同じ物。因子が保持するので、2 回目は無い）、`D_i × (A⁻¹)_ii` の最大を測る（D_i は上の要約）。1000 を超える、有限でない、コレスキーが失敗する、のどれかなら、同じ `ls` で CPU の倍精度の行列を作り直す（**2 回目の重みは 1 回目と同じスケール因子で作る**: `ls.final_scale`。作り直しを倍精度の直の道と同じビットにするため。試験で確かめた）。
3. 行列がカードで出来て見張りを通ったら、行のバッファ（`Rows`）をカードに返す（`gpu.release_rows`）。**`end_cycles` はもう行を返さない**（最後の su の行列まで残す。カードの上の約 200〜300 MiB。主メモリは変わらない）。
4. `L.S. 0`: **最後の su の行列から出る su を書く入力だけ**（自由変数があり、CGLS でない。`L.S. 0` で su を書くのは自由変数の行だけ: `listing_values.su_written`。`job._final_su_is_asked`）が、カードで行列を作る。ほかの `L.S. 0`（自由変数が無い、CGLS 0）は行列を作らず、`.lst` は今までの `GPU: not used, there is no least-squares cycle (L.S. 0)`（`gpu.plan(final_su=False)`）。作る `L.S. 0` では、`gpu.plan` が `n_cycles + FINAL`（`FINAL` = 1.9。最後の su の行列をカードが作ると、CPU の行と積のサイクル 1.9 回分が減る。`L.S. 0` は `FINAL_ALONE` = 1.5: カードの立ち上げがサイクルに隠れない分。下の「時間とメモリ」の測りから）で、小さい構造かを決める。`job.refine_files` は、最終の評価のあとに自由変数の su（`free_variable_su()`。行列は遅延して作られ、リストが最初に su を求める所＝最終の表の途中に `GPU:` の行が出るため、その前に）を 1 回作り、`JobResult.free_variable_su` に取っておく（リストはそれを使う。行列は 1 回）。作ったあとで最終の状態をもう一度 `evaluate()` する（行列の build が `ls` に残す Fc²、重み、スケールが `.res` と `.fcf` に入らないように）。`.lst` の GPU の行は、サイクルのある run と同じ場所（最終の計算の見出しの上）に出る。見張りで倍精度に戻った `L.S. 0` は `GPU: not used, the matrix of the final su was made in double precision`。
5. **線形の constraint（`_linear_transform`）がある入力は、最後の su の行列を今までどおり倍精度で作る**（`ls.final_double`。`require_identified` の線形の道は足していない）。

D の持ち方（`product.cu` の `d_index`、`gpu.band_elements`）: 上三角を、128 行ずつのバンド y（各行は列 128 y から最後の列まで）として順に並べる。要素の数は p²/2 + 64 p。`Product.finish` は、バンドの一部（1 つのバンドの中の行は連続）を、ページロックの 2 つの半分に交互に持ち帰り、詰めた三角に詰める（今までの形と同じ。ホストに p × p は無い）。倍精度の塊（`add_double`）は、128 行の帯ごとにカードへ送り（スクラッチは 8 TILE_ROWS p バイトの 1 つ）、`tk_add_band_double` が D に足し、帯ごとに待つ（稀な道）。

### 作りの試し（積のカーネル 10 通り）

乱数の行（2048 行、p = 2442 と 6611。列 1 が列 0 に 1e-3 の雑音を足したもの、最後の列が列 2 と 3 の和に雑音を足したもの。行列に小さい固有値がある）を、1 つの塊として、GTX 1080 Ti で（イベントの時間の平均。`scripts/dev/probe_gpu_su.py product`）。誤差は、同じ float の行の倍精度の積に対する max |Δ_ij| / sqrt(d_i d_j)。

| 作り | p = 2442（ms） | p = 6611（ms） | 倍（サイクルのカーネル比） | 誤差 |
|---|---:|---:|---:|---:|
| サイクルのカーネル（256 行の鎖、float の合計） | 2.22 | 12.6 | 1.0 | 3.2e-7、3.6e-7 |
| 16 行の鎖、float の合計（鎖を短くしただけ） | 2.09 | 14.0 | 1.1 | 6.3e-7、5.6e-7（悪い: 合計の足し算が長い） |
| 鎖の和を **double** に足す（`cvt` + `dadd.rn.f64`）、鎖 32 行 | 4.24 | 28.8 | 2.3 | 3.8e-8 |
| 同、鎖 64 行 | 3.19 | 22.1 | 1.8 | 7.2e-8、9.0e-8 |
| **TwoSum** の対 (hi, lo)、鎖 32 行 | 2.65 | 18.7 | 1.5 | 3.8e-8 |
| 同、鎖 16 行（`__launch_bounds__(256, 2)`） | 2.55 | 17.7 | 1.4 | 2.1e-8、2.4e-8 |
| 同、鎖 8 行 | 3.93 | 21.3 | 1.7 | 1.5e-8、1.3e-8 |
| 同、**鎖 4 行（製品）** | 4.19 | **26.5** | **2.1** | **7.2e-9、8.0e-9** |
| 同、鎖 2 行 | 5.92 | 37.4 | 3.0 | 6.2e-9、4.7e-9 |
| 同、鎖 1 行（積の丸めだけが残る） | 19.8 | 124.7 | 9.9 | 3.2e-9、3.4e-9 |
| 積も対にする（`p = a b`、`e = fmaf(a, b, −p)`、TwoSum で `hi` に足し `lo` に `e` を足す） | 24.3 | 153.8 | 12.2 | 2.4e-12、3.1e-12 |

- **double に足す形は GTX 1080 Ti では遅い**: 倍精度の足し算と、float から double への変換は、どちらも 1 SM あたり 1 クロックに 4 個（float の FMA は 128 個。Programming Guide の Table 7「Throughput of Native Arithmetic Instructions」の計算能力 6.1 の欄。本文は 12.9 の版を字にした物を読んだ）。鎖の和の 1 つに変換と足し算の 2 命令が要るので、鎖が 32 行でも FMA の時間の 2 倍かかる。TwoSum（float の足し算 6 つ）は FMA と同じ 128 個なので、鎖が 4 行でも 2 倍で済む。
- 誤差は鎖の長さの約 0.8 乗で減り、1 行（積の丸めだけ）で 3e-9、積も対にして（`fmaf` で積の誤差を取り出す）初めて 1e-12 になる。**積も対にする形（最後の行）は 12 倍遅い**（2530724 で 9 秒を超え、CPU の倍精度の 21 秒の半分に届かない）ので、3 秒の線を満たさない。鎖 4 行の TwoSum が、**3 秒以下（2530724 の最後の su の行列の和は約 1.6 秒）で、見張りの線の下の入力の su の誤差が 1e-5 以下**を満たす中でいちばん単純な形。
- `__launch_bounds__(256, 2)`（レジスタ 128、スピル 8 バイト）にすると、`(256, 1)`（レジスタ 150）より 20% 速い（鎖 16 行: 21.1 → 17.7 ms）。
- PTX で確かめた（`tests/unit/test_gpu_ptx.py`）: 製品のカーネルの PTX に、`sub.rn.f32` が 4 × 32 要素 × 5 か所（鎖の終わり 4 か所と最後の 1 か所）= 640 個、`fma.rn.f32` が 32 × 16 = 512 個あり、丸めの指定の無い浮動小数点の命令が 1 つも無い（コンパイラは TwoSum を実数の恒等式として消していない。`-fmad=false` と `__fadd_rn`、`__fsub_rn`）。サイクルのカーネルは今までと同じ PTX（レジスタ 112）。

### 誤差の表（最後の su: カードの run と倍精度の run の su の相対の差の最大）

`scripts/dev/probe_gpu_su.py su`（`TAKANAWA_GPU=always`、L.S. 0、`-t6`。入力は `~/tmp/tk/lowprec/data/`: CCDC、COD の deposit、合成の対と殻。条件の悪い入力は `--any-damp`（DAMP 0 でもカードに作らせる）と `--no-guard`（見張りで倍精度に戻さない）で、誤差そのものを見る。プローブは自由変数の無い入力でも、`L.S. 0` の行列をカードに作らせる）。**VIF** = A_ii (A⁻¹)_ii の最大（ダンピングの後）。**D** = 見張りの値 D_i (A⁻¹)_ii の最大（D_i は、A_ii と消去の前の対角の大きいほう。レビューの指摘 1 の直しのあと。**この節のこの先の表の VIF の列は、直したあとの D に替えた**。前の A_ii (A⁻¹)_ii は括弧に）。

実構造（見張りを通る。製品の形）:

| 入力 | p | D（括弧は前の VIF） | su の相対のずれ |
|---|---:|---:|---:|
| CCDC 2333601 | 1528 | 489（488） | 6.2e-7 |
| CCDC 2506278 | 2441 | 19.7（19.7） | 1.0e-7 |
| CCDC 2530724 | 6610 | 77（77） | 1.2e-7 |
| 合成の 5000 パラメータ（555 原子）2 件 | 約 5000 | 330（330）、76.3（76.2） | 6.2e-7、1.3e-7 |
| COD 17 件の deposit | 3〜515 | 1.7〜308（最大は 2023249。前は 1.0〜307） | 6.0e-7（2023249）。ほかは 1.2e-7 以下 |

条件の悪い合成の入力（`pair` = 同じ元素の 2 原子の距離を縮めた物、`shell` = 臭素の占有率・U・スケール因子の相関を強めた物）で、積の形ごとの su の相対のずれ（見張り無し）:

| 入力（DAMP） | D（括弧は前の VIF） | 鎖 16 行 | 8 行 | **4 行（製品）** | 2 行 | 積も対 |
|---|---:|---:|---:|---:|---:|---:|
| shell 2.0（0） | 55（7.0） | 5.7e-8 | 8.6e-8 | 8.1e-8 | 7.8e-8 | 7.9e-8 |
| shell 0.5（0） | 313（39.5） | 1.4e-6 | 3.6e-7 | 5.0e-7 | 1.0e-6 | 8.7e-7 |
| pair 0.3（0） | 173（172） | 2.7e-6 | 7.7e-7 | 4.4e-7 | 1.9e-7 | 6.3e-8 |
| shell 0.2（0） | 1.8e3（225） | 8.8e-6 | 4.5e-6 | 9.1e-7 | 6.5e-7 | 1.2e-6 |
| pair 11 件（0.7。ダンピングで VIF が約 650 に収まる） | 125〜672（124〜672） | 1.0e-6〜9.4e-6 | 1.0e-6〜5.0e-6 | 4.5e-7〜3.8e-6 | 2.2e-7〜1.9e-6 | 7.1e-8〜1.3e-7 |
| pair + 占有率 4 件（0.7） | 699〜703（699〜702） | 7.7e-6〜1.8e-5 | 5.1e-6〜1.0e-5 | 2.1e-6〜5.7e-6 | 1.7e-6〜3.8e-6 | 9.9e-8〜2.1e-7 |
| shell 0.1（0） | 6.4e3（858） | 6.4e-5 | 2.9e-5 | **2.5e-6** | 7.9e-6 | 1.4e-6 |
| shell 0.05（0） | 2.5e4（3.6e3） | 1.9e-4 | 1.9e-4 | 1.5e-4 | 6.5e-5 | 7.5e-5 |
| shell 0.02（0） | 2.1e5（3.2e4） | 4.9e-4 | 1.5e-3 | 1.5e-3 | 9.3e-4 | 5.2e-4 |
| pair 0.12（0） | 5.0e4（5.0e4） | 6.1e-4 | 2.5e-4 | 8.0e-5 | 6.8e-5 | 1.3e-6 |
| shell 0.01（0） | 4.4e5（9.0e4） | 2.7e-3 | 1.4e-3 | 8.9e-4 | 1.7e-3 | 1.2e-3 |

- **D が約 2.5e4（前の VIF で約 3000）より大きい所では、積の形に依らず、行（float）の誤差が残る**（積も対にした形でも shell 0.05 で 7.5e-5、shell 0.02 で 5.2e-4）。積を精度よくしても、float の行では su の 1e-4 は D 数万までしか保てない。対（`pair`）は積の誤差で決まり（pair 0.12 は 6.1e-4 → 8.0e-5 → 1.3e-6）、殻（`shell`）は行の誤差で決まる。
- **`shell` の誤差は新しい D で説明できる**（レビューの指摘 1 の問い）。製品の鎖 4 行の su の誤差を D で割ると、shell 2.0〜0.01 で 4e-10〜7e-9（2.0: 1.0e-9、0.5: 1.5e-9、0.1: 4.1e-10、0.05: 5.9e-9、0.02: 7.0e-9、0.01: 2.0e-9）、pair は 1.6e-9〜8.2e-9（pair + 占有率の 5.7e-6 / 699 が最大）で、**ほぼ全部が積の誤差の大きさ（約 8e-9。上の「作り」）以下**。前の VIF では shell 0.05 が 4.1e-8、0.02 が 4.6e-8（pair の 5〜6 倍）と合わず、`shell` の誤差が VIF のわりに大きい理由が分からなかった。shell は占有率・U・スケール因子の相関で、列がスケール因子とほぼ平行なので、消去で対角が 1/5〜1/7 に減る（D / VIF = 2.5e4 / 3.6e3 など）。誤差は消去の前の対角に比例するのに、VIF は消去のあとの対角で測っていた。極端な shell 0.005（D 4.7e6）は 1.4e-8 で、すこし超える（行の float の誤差。線の遥か上）。
- 実構造の su のずれは、同じ D の合成の入力よりずっと小さい（2333601 は D 489 で 6e-7、合成の対は D 650〜700 で 2〜6e-6）。

### 見張りの線の決め方

指示の規則: 「線は 1 の測りの条件数の列から、余裕を 10 倍取って決める」。su のずれが 1e-4（印字の桁に出ない線）に届く値を、上の列から読み、その 1/10 を線にする。**以下の値は、直したあとの見張りの D**（前の VIF は括弧、上の表）。

- 鎖 16 行: 1e-4 に届くのは D 約 8e3（shell 0.1 の 6.4e3 で 6.4e-5、0.05 の 2.5e4 で 1.9e-4、pair 0.12 は 5.0e4 で 6.1e-4）→ 線 約 800。
- 鎖 8 行: 約 1.3e4（shell 0.1 で 2.9e-5、0.05 で 1.9e-4）→ 線 約 1300。
- **鎖 4 行（製品）: 約 2e4（shell 0.05 の 2.5e4 で 1.5e-4、pair 0.12 の 5.0e4 で 8.0e-5）→ 線 約 2000**。
- 前の見張り（消去のあとの VIF）で同じ規則を読むと、鎖 16 行は線 150、鎖 4 行は 300〜360 で、2333601（488）と COD の 2023249（307）が掛かった。それで規則を「線の下の合成の入力の su のずれが 1e-5 以下」に替えて 1000 にした。**D で測ると、前の規則（10 倍）のままでも実構造は掛からない**（鎖 4 行は線 約 2000、実構造の最大は 2333601 の 489）。

**製品の線は 1000 のまま**（`single.MAX_FINAL_VIF`。指示で動かさない。**意味は D になった**）。1000 は、「線の下の合成の入力の su のずれが 1e-5 以下」を満たす（誤差 ≒ 8e-9 × D から、1000 で約 8e-6。D 703 までの対が 5.7e-6）。実構造の最大の D（2333601 の 489）には 2 倍の余裕。**持ち主に確かめてほしい点**: 線を 300 にして 2333601 と COD の 2023249（308）を倍精度に戻す（su の誤差の余裕が 10 倍）か、1000（実構造の余裕が 2 倍、su の誤差の余裕が 10 倍）か。上の D の読みでは、10 倍の規則の線（約 2000）が 1000 より緩いので、1000 は規則より 2 倍厳しい。

線を超える入力は CPU の倍精度で作り直す（DEBUG のログだけ）。作り直しは、サイクルで使うのと同じ形ではなく、今までの最後の su の行列と同じビット。

### CPU だけの run: 同じ工夫の得（製品には入れない）

指示: 「同じ工夫（float の行 + 短い鎖の `ssyrk`）で得があるかを、2530724 と 2506278 の積の時間だけ測る」。`scripts/dev/probe_gpu_su.py cpu`（Ryzen 5 3500、1 スレッド、2048 行の 1 塊。行は乱数。各スレッドが 1 塊ずつ作るので、6 スレッドの全体はこの 1/6 の時間ごとに 1 塊）。鎖 k 行は、`ssyrk` を k 行ごとに呼び、そのつど p × p の float を double の詰めた和に足す（`tk_add_tile_float`）。

| p | 積 | 時間（ms） | `dsyrk`（倍精度の行、今の最後の su）との比 | 誤差 max \|Δ\| / sqrt(d_i d_j) |
|---:|---|---:|---:|---:|
| 2442（2506278） | `dsyrk`（double の行） | 237 | 1.00 | 0 |
| | `ssyrk` 全体（サイクルの形） | 112 | 0.47 | 3.9e-7 |
| | `ssyrk` 256 行ずつ | 137 | 0.58 | 2.8e-7 |
| | 64 行ずつ | 228 | 0.96 | 7.2e-8 |
| | 16 行ずつ | 613 | 2.59 | 2.1e-8 |
| | 4 行ずつ | 2318 | 9.80 | 7.2e-9 |
| 6611（2530724） | `dsyrk` | 1567 | 1.00 | 0 |
| | `ssyrk` 全体 | 788 | 0.50 | 4.5e-7 |
| | 256 行ずつ | 946 | 0.60 | 3.0e-7 |
| | 64 行ずつ | 1624 | 1.04 | 9.0e-8 |
| | 16 行ずつ | 4556 | 2.91 | 2.4e-8 |
| | 4 行ずつ | 17062 | 10.9 | 8.0e-9 |

**得は無い**。誤差がカードの製品の形（鎖 4 行で 8e-9）と同じ桁になる鎖 16 行以下では、`ssyrk` の出力（p × p の float）を何度も書き、double の和に足す分で、`dsyrk` の 2.6〜10.9 倍遅い。得（0.5 倍）が出る全体の `ssyrk` は誤差がサイクルの積と同じ（4e-7）で、最後の su には使えない。カードの TwoSum のような、鎖の間を安く足す形（レジスタの中で足す）は、`ssyrk` の呼び出しの外では作れない。CPU だけの run の最後の su は、行だけを float にする（行の時間の約半分）ことも含めて、今までの倍精度のまま。

### VRAM

**式**（行をカードが作る run。`probe_gpu_rows.py memory --p N`: 異方性の原子 p / 9 個、反射 15 p、操作 2 つ、2048 行の塊。`nvidia-smi` の使用量は context 込みで、サイクルを回したあとの値）:

- D: 8 × `band_elements(p)` = **4 p² + 512 p** バイト（前は 8 p²。倍精度の塊のためのスクラッチ 8 p² は、128 行の帯 1 つ = 1024 p バイトに）
- 行: 2 組 × 2048 行 × p × 4 バイト（積と重なる 2 つの組）+ `grad` 2048 × 12 × 原子の数 × 4 バイト + 反射ごとの約 80 バイト + 和の置き場 + 原子とヤコビアン。実測では約 29 000 p バイト（p = 6606 で 200 MiB、p = 19 998 で 594 MiB）
- context 約 160 MiB

| p | D（式、MiB） | 前の D（8 p²） | 行ほか（測り、MiB） | `nvidia-smi`（新、MiB） | 前（式: 160 + 8 p² + 行ほか、MiB） |
|---:|---:|---:|---:|---:|---:|
| 2439 | 24 | 45 | 76 | **245** | 281 |
| 6606 | 170 | 333 | 200 | **515** | 693（p = 6597 の測りは約 700。2530724 の run は 757） |
| 9999 | 388 | 764 | 302 | **835** | 1226（測りは約 1230） |
| 19 998 | 1536 | 3050 | 594 | **2275** | 3805 |

測りの式: 使用量 ≈ 160 MiB + 4 p² + 29 000 p バイト（p = 6606 で 510、9999 で 835、19 998 で 2240 MiB。測りは 515、835、2275）。

`memory_needed`（`product()` が始める前に見積もり、空きがなければ次のカードか CPU）: `gpu.memory_needed(p, rows, workers)` = D（4 p² + 512 p）+ スクラッチの帯（1024 p）+ **行の 2 組**（2 × 4 × rows × p）+ 256 MiB。前は、スレッドの数 + 2 組の行（CPU の行の道のスロット。行をカードが作るときは使わない）を数えていた。**スロットはこの見積もりに含めず、CPU の行の道が要るときに作る**（作れなければ `GpuError` で CPU に戻る。行をカードで作れない入力が、空きが足りないカードに当たる場合だけ）。`gpu_rows.memory_needed` は行の分。

**カードの大きさごとに入る p**（`memory_needed` + `gpu_rows.memory_needed`（反射 15 p、原子 p / 9）+ context 160 MiB + 256 MiB、空きは容量 − 0.3 GiB。見積もりで、実際の使用量はこれより少ない）:

| カード | 今 | 前（16 p² + 8 組の行） |
|---|---:|---:|
| 4 GB | **約 23 800** | 約 12 000 |
| 8 GB | **約 38 200** | 約 19 200 |
| 12 GB | **約 48 900** | 約 24 500 |
| 16 GB | **約 57 900** | 約 29 000 |
| 24 GB | **約 72 900** | 約 36 500 |

**製品の run のカードの使用量**（`-t6`、`--gpu`、L.S. 10。`nvidia-smi --query-compute-apps` の、その run のプロセスの最大。100 ms ごと、context 込み。前は 5ebf5fe。別の作業がカードを使っていても混ざらない）:

| 構造（p） | 前（MiB） | 後（MiB） |
|---|---:|---:|
| CCDC 2333601（1529） | 216 | **208** |
| CCDC 2506278（2442） | 292 | **270** |
| CCDC 2530724（6611） | 752 | **588** |

（行は最後の su の行列まで残る。積のバッファ D が半分になった分が減る。カード全体の使用量を 100 ms ごとに測った値は、同じ時に別の試験がカードを使っていたので 2506278 で後が 419 MiB と出たが、それは混ざった値。）

**サイクルの積のカーネルの時間は変わらない**（指示: ±3 %）。`probe_gpu_rows.py memory`（乱数の構造、`--repeat 5`、カードのイベントの `product`、1 サイクルあたり ms。前と後を 3 回ずつ）: p = 2442: 前 34.0〜40.2（最初の 1 回は 40.2、37.1。熱が安定した 3 回目は 34.0）、後 33.7〜34.0。p = 6611: 前 578.2、580.3、581.2、後 582.6、584.6、586.1 → **+0.7 %**。D のバンドの番地の式（`d_index`）の分は、積の時間に見えない。

### 時間とメモリ（`flock -x`、`-t6`、L.S. 10、前は 5ebf5fe、2026-12-24 16:46〜16:55。`one_su.sh`）

壁時間（秒）、中央値（最小〜最大）。前と後を交互に。最大の常駐メモリは `/usr/bin/time`。R1 の行の md5 は前後で同じ（全部の run）。

| 構造（p） | 回数 | 前（5ebf5fe） | **後** | 前 − 後 | ホストのメモリ（前 → 後、MB） |
|---|---:|---|---|---:|---|
| CCDC 2333601（1529） | 5 | 4.01（3.99〜4.05） | **3.67**（3.61〜3.74） | 0.34 | 606 → 368 |
| CCDC 2506278（2442） | 5 | 9.95（9.89〜9.98） | **7.71**（7.69〜7.74） | 2.24 | 948 → 481 |
| CCDC 2530724（6611） | 3 | 68.41（68.30〜68.43） | **48.52**（48.28〜48.63） | 19.9 | 1596 → 1516 |

**測りの注意（Linux の作業の木）**: 最初に測った後の値（3.88、8.50、52.86 秒）は、`rsync --delete` が `_rows_avx2.so`（Mac に無い C++ の AVX2 版。git の外）を消していたので、AVX2 無しの C++ のカーネルで走っていた（`_rows.so` だけ）。CPU の行を使う所（`check_rows` の見本、強度）が 0.8 秒遅かった。AVX2 を作り直して測り直したのが上の表（ビットは同じ。R1 の行の md5 は前後で同じ）。試験の一式（下）は、最初の分を AVX2 無しで、直したあとの `TAKANAWA_GPU=always` の既定と `--gpu` 無しの既定を AVX2 つきで回した。

`L.S. 0`（最後の su だけ。`--gpu`、`-t6`、交互。2333601 と 2506278 は 3 回ずつ、2530724 は 2 回ずつ。`.lst` の GPU の行が上に出る形。**後はカードを使った run**（`TAKANAWA_GPU=always`。2333601 は判定が「カードを使う」になる前の 2.35 秒の CPU の run もある））:

| 構造（p） | 前（5ebf5fe。`GPU: not used, there is no least-squares cycle`） | **後**（カードが最後の su の行列） | 前 − 後 |
|---|---|---|---:|
| CCDC 2333601（1529） | 2.36、2.34、2.36 | 2.23、2.20、2.23 | **0.13** |
| CCDC 2506278（2442） | 5.85、5.87、5.90 | 4.17、4.20、4.13 | 1.7 |
| CCDC 2530724（6611） | 34.66、34.85 | 18.91、18.86 | 15.8 |

`FINAL` の求め方: 得 = a · X − c（X = n · p · (p + 1700)）を、L.S. 10 の 2333601（X = 1.5e11、得 0.34 秒）と 2506278（9.0e11、2.24 秒）から a = 2.53e-12（= 1.9 × サイクルの係数 1.34e-12）、c = 0.04 秒。2530724 の得 19.9 秒は X = 7.9e12 に当たる（n と p から出る値と合う）。`L.S. 0` は、2333601（0.13 秒）と 2506278（1.7 秒）から a = 2.1e-12（1.5 サイクル分）、c = 0.19 秒（立ち上げが隠れない）。固定の損は今までの 0.15 秒のままで、`FINAL` と `FINAL_ALONE` をこの 1.9 と 1.5 にすると、上の 3 つとも、予測が測りの ±0.1 秒に入る。

目標（2530724 の最後の su の行列の和が 3 秒以下）: 行のカーネル + 積の和は **約 1.6 秒**（積のカーネル 2.1 倍 × 0.77 秒）。

**2530724 の残りの内訳**（後。cProfile、`--gpu`、`-t6`、L.S. 10、52.8 秒。cProfile を付けない run は 48.5 秒。AVX2 つきの C++ のカーネル。`~/tmp/tk/gpusu/prof_cum.txt`、`prof_tot.txt`）:

| 所 | 回数 | 時間（秒） | 説明 |
|---|---:|---:|---|
| `lapack.inverse`（`dpotri`） | 13 | 10.8（自分の分 9.6） | 逆行列。サイクルごとに 1 回（su の表のため）と最後 |
| `time.sleep`（カードの待ち） | 17 455 | 9.5 | `Rows.sums` 11 回の待ち。サイクルの積が 1 回に約 0.85 秒、最後の su の行列（`exact` の積）が約 1.7 秒（積のカーネル 2.1 倍 × 0.77 秒 + 行） |
| `lapack.factorise`（`dpotrf`） | 11 | 5.2（自分の分 4.6） | コレスキー分解 |
| `native_rows.rows`（C++ のカーネルが 6 本のスレッドで作る行。`check_rows` の見本、Fc の強度） | 952 | 4.7（スレッドの合計。壁時間は重なる） | |
| `smtbx` の `least_squares.__init__` | 13 | 1.5 | 最小二乗のオブジェクトを作る |
| `lapack.pack_upper`、`reduced_equations`、`native_tables.symmetric_product` | 11、11、43 | 1.1、0.7、0.8 | 詰めた三角の出し入れ、スケール因子の消去、su の表の積 |
| `Refinement._fourier_data_made_at_scale` | 3 | 2.1 | 差フーリエ・.fcf の強度 |
| `cycle_tables.cycle_tables` | 10 | 1.7 | サイクルの表 |
| `job._final`（最終の計算と表） | 1 | 7.6 | |

最後の su の行列の分（今は）: 行と積の和が約 1.7 秒（カード）+ 見張りの因子と逆行列（約 1.4 秒。su を作る逆行列と同じ物で、2 回は作らない）。**残りの大きい物は、逆行列（11 秒）、カードの待ち（サイクルの積 9 秒）、コレスキー（5 秒）、C++ のカーネルの行（`check_rows` の見本など）**。逆行列とコレスキーは倍精度で、1080 Ti の倍精度は CPU の 6 コアと同程度（D-156）。

### カードを使うかの判定を、機械に合わせる

`gpu.is_small(cycles, n, p, workers, gflops=REF_GFLOPS, rate=REF_RATE)`: 前は `W = サイクル数 · n · p · (p + 1700)` が `1.2e11 (スレッド数/6)^0.6` 未満なら CPU。この線の定数は GTX 1080 Ti と Ryzen 5 3500 の測り（得 = 1.34e-12 W 秒、固定の損 0.15 秒）。**カードが遅く CPU が速い組では、カードを選ぶと CPU だけより遅くなる**（D-158）。

- CPU が「カードに渡す物（行と積）」にかける時間を 1.455e-12 W 秒（6 スレッド）、カードがかける時間を 1.15e-13 W 秒（`Rows.sums` の壁時間、2506278 の 10 サイクルで約 1.04 秒、W = 9.0e12）とした（差が 1.34e-12）。カードの分は公称の FP32（`Info.gflops`）に反比例（1080 Ti は 11 340）、CPU の分は 1 スレッドの `ssyrk` の速さ（`cpu_rate`）に反比例（Ryzen 5 3500 は **90 GFLOPS**）、スレッド数は今までの `(6/t)^0.6`。得が負なら（カードが遅くて CPU が速い）どんなに大きい構造でも CPU。得が固定の損 0.15 秒を超える W だけカード。1080 Ti + 3500 の 6 スレッドでは **今までと同じ線（1.2e11）**。1 スレッドでは 4.1e10 → 3.9e10。
- `cpu_rate(workers)`: `workers` 本のスレッドがそれぞれ 128 行 × 512 列の `ssyrk` を 1 回ずつ（最良の 3 回）。**起動時に 1 回、約 5〜9 ms**（17 ms の回もあり、最初のスレッドの起動）。測りは Ryzen 5 3500 で 88.6〜91.8 GFLOPS（ゆれは 3%）。**√2 の累乗に丸める**（90 → 90、100 → 90、130 → 127）ので、ゆれで線の上下が替わるのは、測りが丸めの境にあたるときだけ。
- **知るのに安い順に**（`gpu._too_small`）: (1) どんなカードでも CPU が 8 倍遅くても小さい構造（W が約 1.4e10 未満）は、何も見ない。(2) 線に近い構造（CPU が 8 倍速くても、無限に速いカードが得をする）は、CPU を測り（5〜15 ms）、**無限に速いカードでも得でなければ**ドライバを開かずに CPU。(3) それ以外は、ドライバを開いて（`cuInit`。context は作らない）最良のカードの公称の FP32 を聞き、CPU の速さは (2) で測った物（`cpu_rate` は 1 つのプロセスで 1 回）で決める。カードが「CPU が 8 倍速くても得」なら測らない（2506278 などの大きい構造）。
- 偽のドライバの試験（`tests/unit/test_gpu.py`）: 公称 2 TFLOPS 相当の遅いカード（1 TFLOPS 相当）と 2.5 倍速い CPU の組はどんな構造でも CPU（`GPU: not used, the CPU is faster for a structure of this size`）、同じ構造が 1080 Ti 相当 + 基準の CPU ではカード。

**測りのゆれ対策の限界**: 丸めても、`cpu_rate` の測りが丸めの境にある機械では、境の近くの構造の run ごとに、カードかどうかが替わりうる（出力の最後の桁が替わる）。保存（キャッシュのファイル）は、持ち主の機械にファイルを書くことになるので入れていない。良い形が無いと思う場合は、公称値だけ（`gflops` と、CPU は基準）で決める形にできる。

### 依頼の 2 件（`feat/gpu-rows` の見直しのレビューの指摘）

1. **最初のサイクルの和がカードで出来たあとに捨てられると、`.lst` に「GPU: <名前> (product of the normal equations)」が残った**（値は正しい）。起きるのは、最初のサイクルで (a) `reduced_equations` の `require_identified`（線形の constraint のあとのものも）が `LostColumn`、(b) 単精度の行列にコレスキー因子が無い、(c) カードの和も CPU の単精度の和も有限でない（`not_finite(False)`）。直し: `gpu.made_on_card` は `on_card = True` とカードの名前の記録だけにし、`state = "gpu"` と `.lst` の行は、**最初のサイクルが単精度のまま通ったあと**（`Refinement.run` の `self.cycle()` の直後、callback の前。`gpu.cycle_made(ls.built_single)`）に移した。(c) は `state` が None なら `not_used(…)`（`GPU: not used, the product was made in double precision (the sums in single precision are not finite)`）。(a)、(b) は `end_cycles` が「使わなかった」と書く。`.lst` での行の位置（最初のサイクルの見出しの前）は変わらない。試験: `test_gpu_run.py`（(a) `LostColumn`、(b) コレスキーの失敗、(c) 有限でない和、最初のサイクルのあとで止まる run の末尾）、`test_gpu.py`（`made_on_card` / `cycle_made` / `not_finite`）。
2. **`Rows.close` → `Device.wait_for_the_queues` は行の stream を弱い参照の集まり（`extras`）から拾うので、循環の GC で `__del__` に来たときに自分の stream を待たないかもしれない**。直し: `wait_for_the_queues(*own)` が呼ぶ側の stream を受け取り、`Rows.close` は `wait_for_the_queues(self.stream)`。試験: `test_rows_that_the_collector_closes_wait_for_their_own_stream`（`extras` から外した `Rows` を `close` して、その stream が問い合わされること）。

### 確かめた文書（この作業）

| 文書 | 節 | 確かめたこと | 効いた所 |
|---|---|---|---|
| CUDA C++ Programming Guide（12.9 の版を字にした物。12.0 の版は手元に無い。計算能力 6.1 の欄の数は版で変わらない） | 8.4.1 Arithmetic Instructions、Table 7 Throughput of Native Arithmetic Instructions | 計算能力 6.1 で、32 ビットの浮動小数点の加算・乗算・乗加算は 1 クロックに 128 個（SM あたり）、64 ビットは **4 個**、64 ビットの型との変換も **4 個**（6.1 の欄。表は字にすると列が並ぶだけなので、列の数えを GP102 の 1/32 の倍精度と合わせた） | 鎖の和を double に足す形（変換と加算の 2 命令）を捨てた。TwoSum（float の加算 6 つ）は 128 個の命令だけ |
| CUDA C++ Programming Guide | 17.2 Intrinsic Functions（前の作業で確かめた） | `__fadd_rn`、`__fmul_rn`、`__dadd_rn`（と同じ系統の `__fsub_rn`）は FMA にまとめられない | TwoSum と鎖の和。PTX で `sub.rn.f32` が 640 個あることを試験で見る |
| PTX ISA 8.0（nvcc 12.0 の PTX の `.version`） | `add`、`sub`、`fma` の丸めの指定 | `.rn` が付いた命令は、丸めを変える最適化の対象にならない | 製品の PTX に丸めの指定の無い浮動小数点の命令が無いこと（試験） |

### 試験（この作業）

- 偽のドライバ（`gpu_fake.py` に、バンドの D、`tk_product_exact`（倍精度の積）、`tk_add_band_double` を足した）で、カードが最後の su の行列を作る形、見張り（線を 1.0001 にして倍精度に戻す、コレスキーが無い行列、有限でない和、`LostColumn`）、倍精度に戻したときの行列が直の倍精度の道と同じ（`tests/unit/test_gpu_final_su.py`）、`L.S. 0`（`test_gpu_run.py`: カードを使う run の `.lst` の行の位置、見張りで戻る run）、`end_cycles` が行を返さず最後の su のあとで返すこと、カードの失敗（`failed in the product of the final su`）、判定（`test_gpu.py`: 遅いカードと速い CPU、測りは要るときだけ、√2 の累乗）。
- PTX の試験: 3 つのカーネル、TwoSum が残ること（`sub.rn.f32` 640、`fma.rn.f32` 512、積の `mul` が無い）、PTX が源と同じ。
- **Mac**（`tests/unit`、`tests/test_blas3_product.py`）: 5931 通過・41 skip・失敗 0（3 分 9 秒。skip は本物のカードの試験）。
- **`--gpu` 無しの出力は 5ebf5fe と同じ**: COD の 3 件（2023249、2243923、2244034）と CCDC の 2 件（2333601、2506278）で、`.res`、`.lst`、`.fcf`、画面を、時刻・時間・メモリの行を除いて比べた（`-t6`、Linux、AVX2 つき）: **5 件とも 0 行の違い**。
- **Linux（GTX 1080 Ti）**: 本物のカードの試験（`test_gpu_final_su.py` の本物のカードの 4 通りと、`test_gpu.py`、`test_gpu_rows.py`、`test_gpu_run.py`、`test_gpu_ptx.py`）も、既定の試験の中で動く。**`TAKANAWA_GPU=always`（全部の run がカードを使い、最後の su の行列もカード）の既定の試験 8587 通過・43 skip・2 xfail・失敗 0（8 分 3 秒）、`--gpu` 無し（環境変数も無し）の既定の試験 8587 通過・43 skip・2 xfail・失敗 0（7 分 24 秒）、`TAKANAWA_GPU=always` の slow の試験 1977 通過・13 skip・17 xfail・失敗 0（58 分 43 秒）**（slow は AVX2 無しの C++ のカーネルで回した。上の「測りの注意」。ビットは同じなので、回し直していない。ほかの 2 つは AVX2 つき、最後のコード）。最初の `TAKANAWA_GPU=always` の既定の試験は 1 件落ちた（`test_distance_restraints.py` の「単精度の行列を倍精度で作り直す」。100 パラメータ未満の行列は scitbx が因子で上書きするので、見張りが先に因子を作ると行列が読めなくなった。見張りは小さい行列では自分のコピーで調べる形に直した）。

### 精度（この作業。通し、倍精度の takanawa との差）

`scripts/dev/compare_single.py`（既定の takanawa と `TAKANAWA_DOUBLE=1` の差。`TAKANAWA_GPU=always`、`-t6`。CCDC の 2 件（L.S. 0、1、3、10）と COD の 22 入力（L.S. 0、1、10）の 73 行に、CCDC 2530724 の L.S. 0、1 を足した 75 行。入力は前の節と同じ）。**最後の su の行列がカードで作られるので、L.S. 0 でも su がずれる**（前の表は 0）。

| | 値 / su の最大 | su の相対の最大 | R1、wR2、GooF の差の最大 | 1e-3 su までのサイクル数 | 最後まで単精度 |
|---|---:|---:|---|---|---|
| CPU の単精度（0.4.0。倍精度の最後の su） | 4.9e-5 | 5.7e-6 | 8.2e-9、1.6e-9、3.4e-8 | | 全部 |
| 行をカードで（前の節。最後の su は倍精度） | 4.5e-5 | 3.1e-6 | 8.2e-9、1.5e-9、3.3e-8 | 全部同じ | 全部 |
| **最後の su もカード（この作業）** | **4.5e-5** | **3.1e-6** | 8.2e-9、1.5e-9、3.3e-8 | **全部同じ** | **全部** |

L.S. ごとの su の相対の最大: L.S. 0（最後の su だけ。24 行）**1.1e-6**（COD 2023249 の CGLS）、L.S. 1（25 行）3.1e-6（COD 2023092、HKLF 5）、L.S. 3（2 行）3.1e-6（CCDC 2506278）、L.S. 10（24 行）2.4e-6（CCDC 2333601）。値 / su は最後の su と無関係（サイクルの値）で、前の節と同じ（4.5e-5 は COD 2243923 の L.S. 1）。CCDC 2530724: L.S. 0 は su 1.1e-7、L.S. 1 は値 1.0e-5 su、su 9.8e-7。**倍精度に戻された最後の su の行列は、見張りに掛かった 0 件**（上）。


### shelxl との比べ（spec §2）

`scripts/compare_shelxl.py tests/data/<番号>.cif --cycles 10`（shelxl は Linux の x86_64 の SHELXL 2025/1、`-t1`）を、takanawa を `TAKANAWA_GPU=always`（カードがサイクルと最後の su の行列を作る）と CPU だけ（`--gpu` 無し）で回し、2 つの表を比べた（`~/tmp/tk/gpusu/shelxl_{gpu,cpu}_<番号>.txt`）。

| | 基準（spec §2）の外の行 | CPU だけとの違い |
|---|---|---|
| CCDC 2333601 | 2970 行を比べて**外は 0** | 表の行は全部同じ。違うのは FVAR 2〜8 の**値**の 7 桁目以降だけ（許し 0.0015 の中）。**su の行は全部同じ値** |
| CCDC 2506278 | 4359 行を比べて外は 4（統計 2 行と、H の位置 2 行） | **CPU だけと同じ 4 行、同じ値**。違うのは FVAR 2 の値の 8 桁目だけ。su の行は全部同じ |

2506278 の外の 4 行は、CPU だけの takanawa でも同じ（spec §2 の基準の外の既知の差）。**最後の su の行列をカードで作ったことで、su の新しい外れは無い**（su の列は、印字の桁で CPU だけと同じ）。


### レビューの指摘の直し（2026-12-24、`feat/gpu-su` のレビュー: 直したあとマージしてよい。指摘 1〜5）

#### 指摘 1（必須）: 見張りが、スケール因子の消去の前の対角も見る

**何が足りなかったか**: カードの積の誤差は、消去の**前**の対角 d_i に比例する（約 8e-9 × sqrt(d_i d_j)）。見張りの A_ii (A⁻¹)_ii の A_ii は、消去、restraint、DAMP の**あと**の値で、スケール因子とほぼ平行な列（自由変数に結んだ占有率など）は消去で対角が 1/100〜1/1000 に減るので、誤差は相対で同じだけ大きく出るのに VIF には出ない。止めるのは「1e-4 以上残る」（`single.MIN_KEPT`）だけで、2 つの線が掛け合わさる（レビューの上限は 1e4 × 1000）。

**直し**:

- `native_rows.reduced_equations` が持っていた `k * k * before / norm` を `ls.final_noise` に残す（最後の su の行列の build だけ。倍精度の build も残す。`build_up` ごとに忘れる）。
- `Refinement.final_diagonal(ls, direct)`: **D_i = max(A_ii, final_noise_i × (1 + DAMP/1000))**。見張り（`_final_matrix_is_reliable`）は **max_i D_i (A⁻¹)_ii ≤ `MAX_FINAL_VIF`（1000。動かしていない）**。コレスキーの因子・逆行列の有限・`require_identified` は今までどおり。100 パラメータ未満の numpy の道（自分の写しの上）も同じ関数を通る。
- **並びと単位**（式で確かめた）: `tk_reduce_packed` は N を `(k² N + k (yc gkᵀ + gk ycᵀ) + yc2 gk gkᵀ) / norm` に置き換える。`k² N_ii / norm` は、その式の第 1 項の対角で、**消去のあとの行列と同じ単位**（同じ `norm` で割る）。DAMP は `_damp_covariance` が対角に (1 + DAMP/1000) を掛けるので、A_ii にはあって、`k² N_ii / norm` には無い: D_i の消去の前の値にも同じ因子を掛ける（0.07 % の差。DAMP を掛けても、消去で減らなかった列は D_i = A_ii になる）。restraint の行は消去のあとに倍精度で足される（正確な物）ので、restraint で大きくなる列は A_ii のほうが大きく D_i = A_ii（安全側）。線形の constraint の入力はカードの道に入らない（`final_double`）。逆行列は A と同じ行列（DAMP、消去、restraint のあと）のもの: 誤差の伝わり方は δ(A⁻¹)_ii ≈ ε Σ_jk (A⁻¹)_ij sqrt(d_j d_k) (A⁻¹)_ki で、D_j (A⁻¹)_jj の最大が上限になる（Cauchy-Schwarz。列がそろうとき）。
- 試験（`test_gpu_final_su.py`）: (1) **スケールとほぼ平行な列が 2 本あり、互いにも相関する行列**（消去で 5e-4 が残り、消去のあとの A_ii (A⁻¹)_ii は 200 ほど。D は 4e5）を、100 パラメータ未満（numpy の道）と以上（LAPACK の道）で: 見張りは倍精度に戻す。**前の見張り（`final_noise` を見ない形）は通してしまう**（一時的に戻して確かめた。試験は落ちる）。何も消えなかった行列は前と同じ値。(2) 同じことを `_build_covariance_of` の道で（`final_noise` を大きくした run は倍精度の行列、ビットも同じ）。(3) `final_noise` が、カードの build と CPU の倍精度の build で 1e-5 以内で同じ。

**実際の構造で取り直した値**（`probe_gpu_su.py su`、`TAKANAWA_GPU=always`、L.S. 0、`-t6`。COD は 17 件、CCDC は 3 件、合成の 5000 パラメータは 2 件）:

| | p | D（新）の最大 | A_ii (A⁻¹)_ii（前の VIF）の最大 | 線 1000 に**掛かった件数** | su の相対のずれの最大（カード対倍精度） |
|---|---:|---:|---:|---:|---:|
| COD 17 件 | 3〜515 | 308（2023249） | 307 | **0** | 6.0e-7（2023249）。ほかは 1.2e-7 以下 |
| CCDC 2333601 | 1528 | 489 | 488 | **0** | 6.2e-7 |
| CCDC 2506278 | 2441 | 19.7 | 19.7 | **0** | 1.0e-7 |
| CCDC 2530724 | 6610 | 77 | 77 | **0** | 1.2e-7 |
| 合成の 5000 パラメータ 2 件 | 約 5000 | 330、76.3 | 330、76.2 | **0** | 6.2e-7、1.3e-7 |

**実構造で掛かった物は 0 件**（新旧の値はほぼ同じで、3 つの CCDC と合成の 2 件は 0.2 % 以内）。COD の 2 件（1569783、1570811）は行をカードで作れない入力（「16 より多い対称操作」）なので、カードの列は倍精度の行列の値（D は 2.5 と 2.3、前の VIF は 1.0 と 1.6）。いちばん差が出た 2 件でも 1000 の 1/400 以下。**線は動かしていない**（1000 のまま。上の「見張りの線の決め方」）。

条件の悪い合成の入力（`pair`、`shell`）の D と su のずれは、上の誤差の表の VIF の列を D に替えた（括弧が前の VIF）。**`shell` の誤差は D で説明できる**（誤差 / D は 4e-10〜7e-9。前の VIF では 5 倍まで合わなかった。上の表の下の 1 行）。

#### 指摘 2（必須）: `L.S. 0` が使わない行列を作って捨てる

**直し**: `L.S. 0` でカードに行列を作らせるのは、**その行列から出る su を書く入力だけ**（自由変数があり、CGLS でない: `job._final_su_is_asked`。`L.S. 0` で su を書くのは自由変数の行だけ）。ほかの `L.S. 0`（自由変数が無い、`CGLS 0`）は今までの `GPU: not used, there is no least-squares cycle (L.S. 0)` で、行列は `--gpu` 無しと同じく作らない（`gpu.plan(..., final_su=False)`）。作る `L.S. 0` は、最終の評価のあとに `free_variable_su()` を 1 回呼び（`GPU:` の行を最終の見出しの上に出すため）、答えを `JobResult.free_variable_su` に取っておく。リストはそれを使う（行列は **1 回**）。そのあと最終の状態をもう一度 `evaluate()` する（行列の build が `ls` に残す Fc²、重み、スケールが `.res`、`.fcf`、統計に入らないように）。呼ぶのを最終の評価の**あと**にした理由: 前の形（最終の評価の前）は、`ANIS` のある `L.S. 0` で、`run` の終わりの `apply_delayed_anis` が原子を替える前の `ls`（最初の評価のもの）から行列を作るので、答えを取っておくと古い構造の su になりうる。最終の評価の `ls` は、リストが使う状態と同じ。

| 入力（偽のドライバ、COD 2243923。数えたのは `_build_covariance_of` の回数） | `--gpu` 無し | 前（15667f3） | 直したあと |
|---|---:|---:|---:|
| `L.S. 0`、自由変数なし | 0 | 1（どこにも使わない） | **0** |
| `CGLS 0` | 0 | 1 | **0** |
| `L.S. 0`、自由変数あり | 1 | 2 | **1** |

試験（`test_gpu_run.py`）: 自由変数あり（行列 1 回、`.lst` の GPU の行が最終の見出しの上、`.res` と自由変数の su が CPU だけと同じ）、自由変数なしと `CGLS 0`（行列 0 回、カードに触らない、`GPU: not used, there is no least-squares cycle (L.S. 0)`、`.lst` のそのほかの行は CPU だけと同じ）、`--gpu` 無しの回数（なし 0、あり 1）、見張りで戻る `L.S. 0`（行列 1 回）、DAMP が 0.7 未満の `L.S. 0`（自由変数あり: `the product is made in double precision (DAMP …)`）。`test_gpu.py`: `plan(final_su=False)`。前の形（15667f3）はこの試験の 4 つが落ちる。

前の報告の `L.S. 0` の時間（2333601 2.36 → 2.22、2506278 5.87 → 4.17、2530724 34.7 → 18.9 秒）は、自由変数のある入力で、前は行列を 2 回カードで作っていた。直したあとの値は下の「時間」。

#### 指摘 3: 判定の中の例外で run が止まる

`gpu.is_small` は、`gflops` が 0 以下か数でない（ドライバがクロックを 0 と答えるカード、仮想の GPU）ときは `REF_GFLOPS`、`rate` が 0 以下のときは `REF_RATE` と見なす。`gpu.cpu_rate` の失敗（時間が 0、スレッドが起こせない、`ssyrk` が投げる）は `None`（呼ぶ側はもう `None` を `REF_RATE` と読む。1 プロセスで 1 回だけ試す）。試験（`test_gpu.py`）: 3 種類の `gflops`（0、−1、nan）で `is_small`、`too_small_for_this_machine`、`plan` が落ちず、基準のカードと同じ答え。`cpu_rate` は、時計が止まる、スレッドが起こせない、`ssyrk` が投げる、の 3 通りで `None`。前の形は 7 つとも落ちる。

#### 指摘 4: 行列を作ったあと、`ls.fc_sq` と重みがカードの float 由来の値になる

**直し**: 行列を作ったあとの `ls.fc_sq`、`ls.weights`、混ぜた強度、m、残差の和、`objective`、`chi_sq`、スケール因子、SWAT の状態は、**倍精度の値**（目的関数の式、同じ model、同じスケール: `native_rows.build` の `numbers_in_double`、強度は `_line_intensities` が持つ倍精度の物）に戻す。試験: CPU だけの run（倍精度の build）と、`fc_sq`、重みが 1e-12 以内、`scale_factor`、`sum_w_yo_sq`、`objective`、`chi_sq`、`goof` が相対 1e-12 以内で同じ（強度の丸めの差だけ）。

**途中で見つけたこと（直した）**: 最初は行列を作った直後に倍精度の値に替えたが、`shell` の入力の su が 2.5e-6 → 3.3e-4 に悪くなった。消去（`reduced_equations`）は、行列を作った**同じ float の数**（Fc²、重み）の和を引く（`yc2` = Σ w c²、`yo·yc`、`yc` の列）。スケール因子とほぼ平行な列は消去で 1e-4 しか残らないので、消す和の数が行列の数と相対で 1e-9 違うと、残りの 1e-5 の誤差になる。**消去には、カードの数のまま渡し、消去が済んだあとで倍精度の値に替える**（`reduced_equations` の終わりで `ls.native["double_numbers"]`）。替え直した値の `shell` の su は、前と同じ（0.1 で 2.6e-6）。試験（`test_gpu_final_su.py`）で、消去がカードの数を取ること（float と 1e-9 以上違う）と、あとの値が倍精度であることを見る。**戻せない事情は無かった**（`_line_intensities` は同じパラメータなら保持した値を返すので、費用はほぼ 0）。

#### 指摘 5: 細かい 3 つ

- **行が run の終わりまで残る**: `end_cycles` が行を返さなくなったので、最後の su の行列が CPU の倍精度の道（カードが使えない、`check_rows` の `LostColumn`、float の範囲の旗、有限でない和、線形の constraint）のとき、行（カードとページロックのメモリ）が run の終わりまで残った。`native_rows.build` が、最後の su の行列の build のあと（誰が作っても）`gpu.release_rows()` を呼ぶ。試験（`test_gpu_final_su.py`）: 倍精度の道（`final_double`）、有限でない和で、行が閉じる。
- `_build_covariance_of` の途中で例外が出ても `ls.final_scale` を `finally` で None に戻す。試験: 見張りが例外を投げても None。
- 古い説明の 2 か所: `_final_matrix_is_reliable` の `single.MAX_VIF`（`MAX_FINAL_VIF`）、`gpu.release_rows` の「倍精度で CPU が作る」。`single.py` の最初の説明の `L.S. 0 is double throughout` も、`--gpu` の `L.S. 0` を書き足した。

#### 試験、時間、出力（直したあと。最後のコミット前の木）

- **Mac**（`tests/unit`、`tests/test_blas3_product.py`）: **5949 通過・41 skip・失敗 0**（3 分 15 秒。skip は本物のカードの試験。前は 5931: 新しい試験 18）。
- **Linux（GTX 1080 Ti、AVX2 つき、写しを rsync したあとに `_rows_avx2.so` があることを確かめた）**: 試験は `flock -s`。**`TAKANAWA_GPU=always` の既定 8605 通過・43 skip・2 xfail・失敗 0（8 分 15 秒）、`--gpu` 無し（環境変数も無し）の既定 8605 通過・43 skip・2 xfail・失敗 0（12 分 41 秒。ほかの作業と並んだ）、`TAKANAWA_GPU=always` の slow 1977 通過・13 skip・17 xfail・失敗 0（59 分 41 秒）**。
- **`--gpu` 無しの出力は 5ebf5fe（= main の `src`。main との違いは spec だけ）と同じ**: COD の 3 件（2023249、2243923、2244034）と CCDC の 2 件（2333601、2506278）で、`.res`、`.lst`、`.fcf`、画面を比べた（`-t6`、`flock -x`）: `.fcf`、`.lst`、画面は時刻・時間・メモリの行を除いて同じ、`.res` は `TITL` 行と「created by … at 時刻」の行（時計）だけが違う。**5 件とも 0 行の違い**。
- **時間**（`-t6`、`--gpu`、L.S. 10、`flock -x`。前の値は 2333601 3.67、2506278 7.71、2530724 48.52 秒）: 2333601 3.71、3.64、3.62 秒（3 回）、2506278 7.81、7.74、7.69（3 回）、2530724 48.81（1 回）。**変わらない**（0.1 秒以内、2530724 は +0.3 秒）。R1 の行の md5 は前と同じ（88a0fd64、10f89059、76641afd）。
- **`L.S. 0` の時間**（`-t6`、`--gpu`、`flock -x`、自由変数のある入力。前 = 5ebf5fe。秒、中央値（最小〜最大）。直した形は行列を **1 回**だけ作る）:

  | 構造 | 回数 | 前（5ebf5fe） | 前の報告の「後」（15667f3。行列が 2 回） | **直したあと** |
  |---|---:|---|---:|---|
  | CCDC 2333601 | 3 | 2.34（2.33〜2.39） | 2.22 | **2.15**（2.12〜2.22） |
  | CCDC 2506278 | 3 | 5.86（5.84〜5.87） | 4.17 | **3.91**（3.91〜3.92） |
  | CCDC 2530724 | 2 | 34.70（34.67〜34.72） | 18.9 | **15.86**（15.77〜15.94） |

  R1 の行の md5 は前後で同じ（98d57fbc、10f89059、e16f76f5）。2530724 の約 3 秒の差は、行列を作る約 1.7 秒の 2 回目と、見張りの因子と逆行列約 1.4 秒の 2 回目が無くなった分。

#### spec へ入れるとよい文（英語の案。spec は書かない。最後の su の行列。前の報告の案を、新しい見張りの式と `L.S. 0` の扱いに合わせた物）

- *D-158 (append) / §8.1, the normal equations on a GPU*: With `--gpu`, where the card made the cycles (or the run is an `L.S. 0` that asks for an su that only the matrix of the final structure gives, the su of the free variables, and the structure is big enough for the card), the matrix of the final su (and the matrix of the last cycle where the su come from it) is made on the card too: the rows are the card's float rows and the product is a second kernel, `tk_product_exact`, whose sums over the rows are chains of 4 float additions added to a pair of floats by TwoSum (relative error about 8e-9 of sqrt(d_i d_j), the d_i the diagonal of the sums, 30 to 50 times smaller than that of the cycles' product, at 2.1 times its time). The matrix is kept only where it has a Cholesky factor, its sums and its inverse are finite, no column is float noise after the scale factor is taken out, no block left float's range, and the largest D_i (A^-1)_ii is at most 1000; A is the matrix as the su are made from it (the scale factor taken out, the restraints and DAMP added) and D_i is the larger of A_ii and the diagonal of the sums before the scale factor was taken out (in the units of A, times 1 + DAMP/1000): the error of the card's product is proportional to the latter, and a column that is nearly parallel to the scale factor's (all the occupancies tied to a free variable) keeps a small part of it, so that its error is a larger part of what is left (D_i (A^-1)_ii is A_ii (A^-1)_ii = 1 / (1 - R_i^2) where nothing was taken out of the column). Otherwise (and for a matrix after linear constraints, or whose rows the card does not make) the CPU makes it in double precision as before. The elimination of the scale factor takes the card's own numbers, which its sums are made of; Fc^2, the weights and the sums of the residuals that the build leaves are those of double precision, as the CPU's matrix leaves them. Measured relative error of the su: 6.2e-7 or less in the deposited structures (17 of COD, CCDC 2333601, 2506278, 2530724, and two synthetic ones of 5000 parameters; none above the line, the largest D_i (A^-1)_ii is 489), 6e-6 or less in synthetic inputs below the line (against 1e-4: the error is at most about 1e-8 D_i (A^-1)_ii). Times (GTX 1080 Ti, Ryzen 5 3500, `-t6`, `L.S. 10`): 2333601 4.01 -> 3.67 s, 2506278 9.95 -> 7.71 s, 2530724 68.4 -> 48.5 s; `L.S. 0` of an input with free variables: 2333601 2.34 -> 2.15 s, 2506278 5.86 -> 3.91 s, 2530724 34.7 -> 15.9 s.
- *§8.1, `L.S. 0`*: An `L.S. 0` makes the matrix of the final su only where the .lst writes an su from it (the su of the free variables; not with CGLS), once, and keeps the su for the listing; an `L.S. 0` that writes none (no free variable, `CGLS 0`) makes no matrix, and with `--gpu` the .lst says `GPU: not used, there is no least-squares cycle (L.S. 0)` as before. In the list of runs that make no single-precision sum, `L.S. 0` stays only for these.
- *The memory of the card*: D is the upper triangle in bands of 128 rows (4 p^2 + 512 p bytes); a block made again in double goes to the card a band at a time; `memory_needed` is D, one band, two sets of rows and 256 MiB. In use (rows on the card): 160 MiB + 4 p^2 + 29 000 p bytes (515 MiB at 6606 parameters, 2275 MiB at 19 998); cards of 4, 8, 12, 16 and 24 GB take about 23 800, 38 200, 48 900, 57 900 and 72 900 parameters. The rows stay on the card after the last cycle for the matrix of the final su and are given back when it is made, by whoever makes it.
- *Which machine takes the card*: the line of a structure "too small for the card" is made for the card (nominal FP32; a card that says 0 is taken as that of the measurements) and the CPU (speed of one thread of its `ssyrk`, timed once at the start in 5 to 17 ms only where the choice depends on it, rounded to a power of the square root of 2; a CPU that cannot be timed is taken as that of the measurements), and the final su counts as 1.9 cycles (1.5 in an `L.S. 0`); on the machine of the measurements the line is cycles x n x p x (p + 1700) = 1.2e11 as before; a slow card with a fast CPU takes no structure.
- *The .lst*: `GPU: <name> (product of the normal equations)` is written after the first cycle that stayed in single precision (or, in an `L.S. 0`, after the matrix of the final su was made on the card); a thrown-away first sum leaves `GPU: not used, the product was made in double precision (...)`, a matrix of the final su that the guard sent back `GPU: not used, the matrix of the final su was made in double precision`.
- *D-154 safeguard (1)*: add "(with `--gpu` see D-158)".

## サイクルの逆行列・shift と全反射の Fc をカードで作る（`takanawa --gpu`、2026-12-24〜25、issue #10、D-158、ブランチ `feat/gpu-solve`）

D-158（持ち主）: 「`--gpu` ではできるだけ計算をカードに載せ、CPU との行き来を減らす。誤差が実用上困らないなら単精度でよい」。前の節まででカードが作っていたのは行、積、最後の su の行列で、残りの大きい物は、サイクルごとの**コレスキー分解（約 0.47 秒）・shift・逆行列（約 0.83 秒）**（2530724、p = 6611、サイクル 10 回で約 16 秒）と、サイクルのあとで 7〜9 回作り直す**全反射の Fc**（約 4.5 秒）だった。ここでは両方をカードに載せた。CCDC の値は書かない（番号で構造を指す。パラメータの数、時間、メモリは書く）。入力と結果は Linux の `~/tmp/tk/gpusolve/`（git の外）。

### 要約

- **選んだ形（サイクル）**: ホストが damped の正規行列を対角 1 に揃えて float でカードの D の置き場（前半）へ送り、`solve.cu` の**ブロック（64 行）ごとの対称の掃き出し**（Beaton の sweep）が逆行列を作る。shift は、カードの逆行列と右辺の積を、**ホストの倍精度の行列の残差で直す**（普通は 1 回。|r| ≤ 1e-7 |b|）。逆行列は倍精度の packed 三角で戻る。足す順は固定（`-fmad=false`、atomic は旗だけ）で、run ごと、`-t` ごと、カードごとに同じ値（`-t1/2/6` と 2 回で `.res`、`.lst`、`.fcf` が同じ）。**VRAM は増えない**（行列は D の置き場の前半、足場は 528 p バイト）。**最後の su の行列には使わない**（その行列の float の逆行列の su のずれが 2333601 で 5.6e-5、2530724 で 1.4e-5 で、線 1e-5 を 3 構造のうち 2 つが超える）。
- **誤差**: 実際の正規行列の逆行列の対角の相対誤差は最大 1.0e-4（2333601）、3.5e-6（2506278）、2.7e-5（2530724）（su はその半分）。shift は CPU の倍精度と 3.7e-9 以下（1 回の直しのあと）。**通し 75 行（`compare_single.py`）は前と同じ値**: 値 / su の最大 4.5e-5、su の相対の最大 3.1e-6、R1、wR2、GooF の差 8.2e-9、1.5e-9、3.3e-8、1e-3 su までのサイクル数は全部同じ。`.lst` のサイクルの表の印字は 3 構造で変わらない（変わった行は最も合わない反射の表の Fc² の最後の桁、restraint の警告の値の 9 桁目、原子の表の最後の桁。2333601 で 27 行、2506278 で 0 行、2530724 で 34 行）。shelxl との比べ: 新しい外れは無い（CPU の道と同じ）。
- **全反射の Fc**: (1) 同じ状態、同じ指数の F は 1 回だけ作る（`FactorStore`）: 2530724 で 9 回 4.6 秒 → 6 回 1.3 秒。`--gpu` 無しの run にも効き、**出力は 1 バイトも変わらない**（COD の 18 件と CCDC の 2 件）。(2) 残りをカードで、**倍精度で CPU と同じ演算を同じ順に**（`tk_fc_double`）作ったので、**F は CPU と 1 ビットも違わない**（float と TwoSum の版は要らない）。2506278 で 0.37 → 0.08 秒。
- **時間**（`-t6`、L.S. 10、`flock -x`）: **2530724 48.47 → 33.86 秒（線は 36 秒以下）、2506278 7.68 → 6.31 秒（線は 6.8 秒以下）、2333601 3.67 → 3.30 秒**、`--gpu` 無しの 2506278 は 21.54 → 21.16 秒。**VRAM**: 2530724 の run で 588 → 604 MiB（context 込み）、8 GB のカードに p = 30 000 の解が入る。
- **線**: 100 パラメータ未満と、カードが CPU より遅い組は CPU。p の線は基準の機械で 400（カードと CPU の速さに合わせて動く）。
- **レビューの直し**（2026-12-25。節「レビューの指摘の直し」）: 逆行列の戻しを `on_card` の `try` の中へ（戻しの失敗で run が止まらず、CPU へ）、逆行列の VIF の見張り（線 1e4）、`structure_state` に席の重み、F のメモリ不足は F だけ CPU へ、`tk_fc_double` の launch を仕事の量でも区切る（1 回 5e7 まで）、ほかのカーネルの launch の時間の表。

### サイクルの逆行列と shift（`gpu_solve.py`、`native/solve.cu`、`solve.ptx`）

**作り**（`Refinement` の `StableLeastSquares.solve` が、`--gpu` でそのサイクルの和をカードが作ったとき、まずカードに頼む。だめなら今までの LAPACK）:

1. ホストが、damping まで済んだ正規行列（倍精度の packed 上三角。スケールの消去、restraint、原点、DAMP はこれまでどおりホストの倍精度）を、対角を 1 に揃えて（`s_i = 1/sqrt(A_ii)`、`A_ij s_i s_j`）float でカードへ送る。置き場は **D の置き場の前半**（D はホストが受け取ったあとなので要らない）。並びは D と同じ 128 行ずつのバンド（各行はバンドの最初の列から）で、行の長さを 4 の倍数に丸めた（1 スレッドが float4 で読み書きするため）。カードの上の大きさは約 2 p²（D の半分）。**VRAM は増えない**（足場は X、W の 2 × 4 × 64 p バイトと小さい物だけ）。
2. カーネル（`solve.cu`）が **ブロック（64 行）ごとの対称の掃き出し**（Beaton の sweep。ブロック Gauss–Jordan）で逆行列を作る。ブロック K ごとに `gather`（K の行を密な 64 × p の X に集める。三角で持っているので、対角の左はその列から読む）、`pivot`（K の対角ブロックの −逆行列 P を共有メモリの中のスカラーの sweep で。正でない、有限でない主元があれば旗）、`scale`（W = −P X）、`update`（`M_ij -= Σ_r X_ri W_rj` を、積のカーネル（`product.cu`）と同じ 128 × 64 のタイルで。K の行と列は W、W^T、P で置き換える）。最後に行列は −A⁻¹。足す順は固定（64 個の積の `fmaf` の鎖、1 回の引き算。atomic は旗の OR だけ）。`-fmad=false`。run ごと、`-t` ごと、カードごとに同じ値。
3. **shift**: x = A⁻¹ b をカード（行列とベクトルの積。float の行列、足し算は double、順は固定）で作り、**ホストが残差 r = b − A x を倍精度（ホストの行列そのまま）で作り、x += A⁻¹ r**（iterative refinement）。|r| ≤ 1e-7 |b|（どちらもスケール後）で終わる。普通は 1 回の直し。**直しで残差が 100 分の 1 に縮まない**（= 逆行列が 1% より悪い）、3 回で届かない、有限でないときは、**黙って CPU の倍精度の道へ戻る**（DEBUG のログ）。
4. 逆行列は倍精度の packed 上三角（`lapack.Factor.inverse` と同じ形）で返る。スケールを戻す（`-(v s_i) s_j`）変換は C++（`tk_band_from_float`）。

**戻る条件**（今までの CPU の道がそのまま働く。出力は、カードが引き受けなかったサイクルでは今までと同じ）: カードにカーネルが無い（`solve.ptx` が読めない）、行列の次数が線より小さい（下）、対角が正でない、float の掃き出しで主元が正でない（= 単精度で正定値でない）、shift が収束しない、カードのメモリが足りない（確保の失敗は、そのサイクルだけでなく以後も CPU が解く。カードは行と積に使い続ける）、カードの失敗（`gpu.failed`: 警告 1 行、以後 CPU）。線形の constraint のある入力と最後の su の行列は、これまでどおりホストの倍精度。

### 作りの試し（逆行列の作り方、更新カーネルの形、ホストの側）

1. **コレスキー（`potrf`）+ 三角の逆行列（`trtri`）+ `U U^T`（`lauum`）か、対称の掃き出しか**。三つとも p³/3 flop で、前の二つは三角 × 三角のカーネルが 2 種類要る。掃き出しは 1 つの更新カーネル（積のカーネルの形）と小さい 3 つのカーネルで済み、**逆行列と shift（逆行列と右辺の積）が同じ行列から出る**ので、掃き出しにした（指示の「ブロックの Gauss–Jordan でもよい」）。カーネルを書く前に、**float32 の numpy で同じブロックの掃き出しを実際の正規行列（`solve` の入口でダンプした damped の行列。2333601 の c1、c5、c10、2506278 の c1、c10、2530724 の c1、c10）に当てて**誤差を見た: 単位対角に揃えた行列の条件数 7.5e3（2333601）、1.7e2（2506278）、1.7e3（2530724）、逆行列の対角の相対誤差は最大 6.9e-5、3.1e-6、2.2e-5（平均 1.5e-6、1.9e-7、6.2e-7）、**倍精度の残差で直すと 1 回で 1e-7〜1e-9、2 回で 1e-11（shift/su の誤差 1e-14 以下）**。それで掃き出しの float で足りると判断した。
2. **更新カーネルのエピローグ**（`M_ij -= Σ X W` を 32 要素ずつ読み書きする所）が時間の大半だった（p = 6610、`update` の 104 ブロック分の合計、1080 Ti）: 1 要素ずつ `d_index` で読み書き **183 ms**（読み書きを省くと 36 ms: 計算は 36 ms、残りは行列 1 周 176 MB の読み書きが 1 つのブロックごとに 104 回）。行の長さを 4 の倍数に詰め（バンドの先頭も 16 バイト境界）、1 スレッドが 4 要素を float4 で読み書き → **85 ms**。掃き出し全体で 0.23 → **0.11 秒**。ブロックを 128 にして 104 → 52 回にすることは、`pivot` の対角ブロックの共有メモリが 64 KB になり 1 つのスレッドブロックの 48 KB（計算能力 6.1。下の文書の注）を超えるので、64 のまま。
3. **ホストの側**（p = 6610、1 サイクル）: shift の残差と upload のために flex の packed 三角を 128 行ずつ `slice_to_byte_str` で取る形は、shift の部分が **0.121 秒**（残差の `tk_symv_rows` 2 回）、upload 34 ms。三角を 1 回 `as_numpy_array()`（21 ms、倍精度 175 MB）で取り、その上で upload と残差を作る形で **shift の部分 0.020 秒、upload 15 ms**。1 GiB を超える三角（p が約 16 000 より上）は、メモリを増やさないため従来どおり 128 行ずつ（`HostMatrix`）。
4. 逆行列のホストへの戻し（85 ms、カードから 128 行ずつ page-locked の 2 つの半分へ、片方をコピーする間に片方を倍精度へ。`tk_band_from_float`）は、flex の packed 三角へ `extend` する分が半分。サイクルの共分散を `flex` の上で `/= sum_w`、`*= scale`、`*= su_scale²` する 3 回の 175 MB の通過（約 75 ms）は、`covariance_matrix` の中の別の仕事なので手を付けていない（下「小さい物」）。

### 確かめた文書（この作業）

| 文書 | 節 | 確かめたこと | 効いた所 |
|---|---|---|---|
| CUDA プログラミングガイド（新しい版の `cuda-programming-guide`。前の作業で読んだ 12.9 の C++ ガイドの後継） | 5.4.6.5 Warp Shuffle Functions | `__shfl_down_sync` の `var` は `int`、`unsigned`、`long`、`unsigned long`、`long long`、`unsigned long long`、`float`、**`double`**。読めるのは mask に入って動いているスレッドの値だけ（動いていないスレッドの値は未定義） | `tk_symv_rows` の 32 レーンの double の和（mask 0xffffffff、全レーンが入る。木の順は固定） |
| 同 | 5.4.2.3 Built-in Types、Table 49 | `float4` の大きさ 16、アライン 16 | 更新カーネルの float4 の読み書き。行の先頭が全部 16 バイト境界になるように、行の長さを 4 の倍数に詰め、バンドの先頭をその倍数にした（バンドは 128 行、`cudaMalloc` の戻りは 256 バイト境界） |
| 同 | 5.4.5.1.6 `atomicOr()` | 1 回の atomic の中で old と val の OR を書く。device の範囲。順序は relaxed（フェンスは入らない） | 旗（主元が正でない、有限でない）だけ。OR は交換でき結合するので、最後の値は順に依らない（返り値の old は依るが読まない） |
| nvcc の文書（12.9 の `cuda-compiler-driver-nvcc`） | 4.2.7.9 `--prec-div`、4.2.7.11 `--fmad` | `--prec-div` の既定は true（単精度の割り算と逆数は IEEE の丸め最近）。`--fmad` の既定は true（掛けと足しを fused にする。製品は `false` で作る: `build_ptx.sh`） | `pivot` の `1.0f / d` は IEEE（PTX の `rcp.rn.f32`）。PTX の浮動小数点の命令に丸めの指定の無い物が無いこと、`fma.rn.f64` が 1 つも無いこと（倍精度の F は CPU と同じ演算だけ）を試験で見る |
| 計算能力 6.1 の「ブロックごとの共有メモリの上限（48 KB）」、1 つの SM の共有メモリ、レジスタの数 | 技術仕様の表（Compute Capabilities の付録） | **確かめられなかった**（読み出し道具が表まで届かなかった。旧版の 12.0 の C++ ガイドの該当の表は 261 000 字の後ろで、同じ） | 使っている共有メモリは `pivot` 17 KB、`update` 24 KB で、どの版の上限よりも下。ブロックを 128 にしない理由（`pivot` の 64 KB）は、上限を**記憶**で 48 KB としたもの（これだけは文書では未確認） |

前の作業で確かめた物（`-fmad=false`、`__fadd_rn` 等が FMA にまとめられないこと、PTX ISA の `.rn`、ドライバの r525、ページロックと非同期コピー、cuStreamQuery の待ち）は、そのまま使った。

### 精度（逆行列と shift）

**カードの逆行列と shift を、`solve` の入口でダンプした実際の damped の正規行列に当てて、CPU の倍精度（LAPACK の `dpotrf`、`dpotrs`、`dpotri`）と比べた**（`probe_solve.py`。1080 Ti。逆行列の誤差は `A_ii (A⁻¹)_ii` を 1 とする単位対角のスケールでの対角の相対誤差。su はその半分）:

| 構造（p）、サイクル | 単位対角の行列の条件数 | 逆行列の対角の相対誤差（最大、平均） | 相関の絶対誤差の最大 | 残差の経過（\|r\|/\|b\|） | shift のずれ（最大 / 最大の \|x\|、CPU の倍精度との） |
|---|---:|---|---:|---|---:|
| 2333601（1528）サイクル 10 | 7.5e3 | 1.0e-4、2.5e-6 | 1.0e-4 | 1.1e-5 → 6e-10 | 3.7e-9 |
| 2506278（2441）サイクル 10 | 1.7e2 | 3.5e-6、3.1e-7 | 3.5e-6 | 5.3e-7 → 1.1e-12 | 1.6e-13 |
| 2530724（6610）サイクル 10 | 1.5e3 | 2.7e-5、8.7e-7 | 2.7e-5 | 9.7e-6 → 2.3e-10 | 5.4e-11 |

shift は、残差が小さくなるまで（|r| ≤ 1e-7 |b|）直して、**どの構造も 1 回の直しで終わる**（残差は 1 回で 1e-4〜1e-5 倍に縮む。これが `I − A X` の大きさで、逆行列の相対誤差でもある）。直しの前の shift（逆行列と右辺の float の積だけ）の相対誤差は 3.7e-7〜3.6e-5（2506278、2333601）。**直した shift の誤差は、float の行列の誤差（su の 1e-14〜1e-18、すなわち無い）ではなく、終わりの線 1e-7 で決まる**: shift の誤差は今の線で 3.7e-9（2333601）が最大。逆行列の誤差（su の 5e-5 まで）は、サイクルの表（su、shift/su、相関）と limse の縮め（最大の shift/su が 15 を超えるとき）にだけ入る。

**通し**（`compare_single.py`、`TAKANAWA_GPU=always`、`-t6`、CCDC の 2 件（L.S. 0、1、3、10）と COD の 22 入力（L.S. 0、1、10）に CCDC 2530724 の L.S. 0、1 を足した 75 行。倍精度の takanawa との差。前の節の表と同じ入力）: **値 / su の最大 4.5e-5、su の相対の最大 3.1e-6、R1、wR2、GooF の差の最大 8.2e-9、1.5e-9、3.3e-8、1e-3 su までのサイクル数は全部同じ、全部が単精度のまま終わった**。**前の節の表と、桁も、最大になる入力（COD 2243923 の L.S. 1、COD 2023092 の L.S. 1）も同じ**。L.S. ごとの su の相対の最大: L.S. 0 が 1.1e-6、L.S. 1 が 3.1e-6、L.S. 3 が 3.1e-6、L.S. 10 が 2.4e-6（前と同じ）。**`feat/gpu-su` のマージのあと（同じ 75 行）も同じ**: 値 / su 4.5e-5、su の相対 3.1e-6（L.S. 0 は値 / su が 9e-14）、R1、wR2、GooF の差 8.2e-9、1.5e-9、3.3e-8、サイクル数は全部同じ、全部が単精度のまま終わった。

**`.lst` と `.fcf`**（`--gpu`、`-t6`、L.S. 10、前（15667f3）と後ろを同じ入力で。印字が変わる行）:

| | `.res` | `.lst`（時間・メモリの行を除く）| `.fcf` |
|---|---|---|---|
| CCDC 2333601 | 同じ | **27 行**（4120 行のうち）。全部、「最も合わない反射」の表の Fc² の最後の桁（2 桁目の小数。0.01〜0.05、Fc² が 4.5e4〜6.7e6 の行）。**サイクルの表の行は 0 行** | 330 行（30 520 行のうち）。最後の桁（0.01）で、相対 3.5e-4 以下（最大は Fc² が 28 の反射） |
| CCDC 2506278 | 同じ | **0 行** | 同じ |
| CCDC 2530724 | 8 行（時刻の行のほか 7 行。座標か U の最後の桁が 1 違う） | **34 行**（17 585 行のうち）。19 行は最も合わない反射の表（最大 0.06 は Fc² が 5e5 の行の 2 桁目の小数）、10 行は restraint の警告の中の値（`RIGU rounding is unverified: ... value=0.0051427355` が `0.0051427351`。値の 9 桁目）、5 行は原子の表の最後の桁（座標か U の 5 桁目）。**サイクルの表（shift/su、su、相関）の行は 0 行** | 388 行 |

サイクルの表の印字は 3 構造で変わらなかった。変わった行はすべて、サイクルのパラメータの 1e-9〜1e-7 の違い（shift の終わりの線 1e-7 と、float の逆行列が limse の縮めに入らないこと）が Fc² の 8〜9 桁目に出たもの。

**run ごと、`-t` ごとに同じ値**: `--gpu` の run を `-t1`、`-t2`、`-t6`、`-t6`（2 回）で回し、`.res`、`.fcf`、`.lst`（時間、メモリの行を除く）を比べた: 2333601 と 2506278 とも、**4 本とも 1 バイトも同じ**（`determinism.sh`）。

### 線（p）と機械の速さ

`gpu_solve.wanted_for(device, n)`: カードが解くのは n ≥ 線のとき。線は 1080 Ti + Ryzen 5 3500（6 スレッド）の測りで決め、他のカードと CPU には `gpu.is_small` と同じ考え（カードの公称の FP32 `gflops` と CPU の `cpu_rate`）で動かす。

測り（ランダムな正定値の行列、`probe_sizes.py`。因子 + shift + 逆行列の時間、秒）:

| p | CPU（LAPACK、6 スレッド） | カード（upload、掃き出し、shift、戻し） |
|---:|---:|---:|
| 150 | 0.0004 | 0.0015 |
| 300 | 0.0015 | 0.0022 |
| 500 | 0.0062 | 0.0031 |
| 800 | 0.0074 | 0.0054 |
| 1100 | 0.0195 | 0.0090 |
| 1500 | 0.0348 | 0.0140 |
| 2000 | 0.0659 | 0.0220 |
| 3000 | 0.2001 | 0.0633 |

損得なしは p = 400 付近。大きい p ではカードの時間は CPU の 0.32 倍。**カードの CPU に対する時間の比 = 0.32 × `REF_GFLOPS / gflops` × `rate / REF_RATE`**（カードの公称の FP32 と、CPU の 1 スレッドの `ssyrk`（`gpu.cpu_rate`、√2 の累乗に丸める）で動かす）と置き、**線 = 400 × ((1 − 0.32) / (1 − 比))^(1/3)**（比が 1 以上、すなわちカードが遅く CPU が速い組では、どんな p でもカードは解かない。基準の機械では 400）。**100 パラメータ未満は、前と同じく CPU**（scitbx の因子の上書き）。`plan`（小さい構造を CPU に任せる W の線）は変えていない: 解の得（p = 1000 で 1 サイクル 0.01 秒）は、その線の外の構造には、行と積の得に比べて小さいため。

### VRAM

行列は **D の置き場の前半**を使い直す（D はホストへ戻したあとは要らない）。足りない物は、掃き出しのブロック X、W（それぞれ 64 × p の float）、ピボットのブロック、旗、ベクトル 2 本（double、p 個ずつ）で、**528 p + 16 KiB バイト**（p = 6611 で 3.4 MiB、p = 30 000 で 15 MiB）。ホスト側は page-locked の 2 × 128 行（4 × 128 × p バイト × 2: p = 6611 で 6.8 MB）。`gpu.memory_needed` に足した。

**製品の run のカードの使用量**（`-t6`、`--gpu`、L.S. 10。`nvidia-smi --query-compute-apps` の、その run のプロセスの最大。100 ms ごと、context 込み。前は 15667f3）:

| 構造（p） | 前（MiB） | 後（MiB） | 増えた分 |
|---|---:|---:|---|
| CCDC 2333601（1529） | 208 | **210** | 2 |
| CCDC 2506278（2442） | 270 | **278** | 8（解の足場と、F のカーネルの入出力の置き場: 反射 89 240 で約 6 MB） |
| CCDC 2530724（6611） | 588 | **604** | 16（同: 反射 118 601 で約 10 MB と、足場 3.4 MB） |

**解だけの試験**（ランダムな対角優位の行列、`probe_vram.py`。プロセスの使用量、context 込み、掃き出しのあと）: **p = 6611: 314 MiB、10 000: 538 MiB、20 000: 1690 MiB、30 000: 3606 MiB**（D の置き場 + 約 160 MiB の context。足場は誤差の中）。**8 GB のカードに p = 30 000 の解が入る**（解の時間は 30 000 で掃き出し 9.1 秒、shift と逆行列の戻し 7.2 秒。CPU の LAPACK なら 1.3 秒 × (30 000/6611)³ で約 120 秒）。

**カードの大きさごとに入る p**（前の節と同じ見積もり: `memory_needed` + `gpu_rows.memory_needed` + context 160 MiB + 256 MiB、空きは容量 − 0.3 GiB）: 4、8、12、16、24 GB で**前の表と同じ**（解の足場の分だけ p が 0.15% 小さい: 約 22 600 → 22 560、37 370 → 37 310、48 280 → 48 220、57 350 → 57 290、72 410 → 72 350。前の表の数字は 23 800、38 200、48 900、57 900、72 900 で、見積もりの入力（原子の数など）が違うので絶対値は合わない。差だけ見る）。

### 全反射の Fc（使い回しと、カード）

サイクルのあと、最後の R、差フーリエ、`.fcf`、絶対構造が、最後の構造の F をカーネル（`native_rows.intensities`）へ頼む。2530724（p = 6611、反射 118 601、原子 約 440、`-t6`）の呼びは **9 回、計 4.6 秒**（cProfile。1 回 0.63 秒（反射 118 601）または 0.34 秒（60 897））:

| 呼び元 | 構造 | 指標 | 反射 | 前 | 今 |
|---|---|---|---:|---|---|
| 最初の R（`evaluate`） | 始めの構造 | F（f''あり）、最小二乗の I | 118 601 | CPU | CPU（カードはまだ使っていない） |
| 最後の R（`evaluate`） | 最後の構造 | F、I | 118 601 | CPU | **カード** |
| `fourier_f0` | 最後 | F0（f'' = 0） | 118 601 | CPU | **カード** |
| EXTI の `_fourier_data_made_at_scale` | 最後 | F | 118 601 | CPU | **使い回し**（最後の R の F の 1 つ） |
| `difference_coefficients` | 最後 | F0 | 60 897 | CPU | **使い回し**（`fourier_f0` の 118 601 の中。504 だけ計算） |
| `.fcf`（`document`） | 最後 | F、F0、−h の F | 60 897 × 3 | CPU | **使い回し**（F0 は同じ、F は最後の R の中、−h は 2689 だけ計算） |
| 絶対構造の `ordinary` | 最後 | −h の F | 118 601 | CPU | **使い回し**（上の −h の中） |

**1. 使い回し（`native_rows.FactorStore`。`--gpu` の無い run にも効く）**: 前の呼びがあるか確かめて、同じ物を 1 回で済ませる。同じ「状態」の F は同じビットなので、**状態 = セルと空間群、原子（種類、座標、U、占有率、f'、f''、旗）、種類ごとの形状因子の表**（`structure_state`）をキーにして、**指数ごと**（h、k、l を 1 つの整数にして整列した配列）に、計算した F を最近の 3 つの状態で持つ。同じ指数は取り出し、無い指数だけを計算する。最小二乗が最後の R で作った F（`lines.single`、ABIN と Debye-Waller の補正の無いとき）も入れる。持つのは複素数 1 つ（16 バイト）× 指数の数 × 3 状態で、p² の配列は持たない（D-159: 反射 118 601 で約 5 MB）。**出力は 1 バイトも変わらない**: **`--gpu` の無い run（`-t6`）で、COD の 18 件（1566848、1567881、1569783、1570560、1570811、1571068、1573263、2022811、2022948、2023085、2023204、2023249、2243787、2243923、2243994、2244034、2244157、2244206）と CCDC の 2 件（2333601、2506278）で、`.res`、`.lst`、`.fcf`、画面が 15667f3 と同じ**（時刻、時間、メモリの行を除く。`identity.py`）。今の呼び（2530724）は **6 回 計 1.3 秒**（cProfile。最初の R 約 0.6 秒、最後の 2 回（カード）が各 0.3 秒ほど、残りの 3 回の計算は合わせて 0.1 秒）。F がキーを指数にして持たれることの試験: `test_factor_store.py`（順序、部分集合、重複、別の構造、別の形状因子の表、3 つを超えると古いのが消えること）。

**2. 残りをカードで（`gpu_fc.py`、`solve.cu` の `tk_fc_double`）**: **倍精度のカーネルを選んだ**。CPU のカーネル（`rows.cpp` の `tk_rows` の F の部分）と**同じ演算を同じ順に**（`wave` の級数、操作の和、種類の中の原子の和、種類の和）、**FMA 無し**（`-fmad=false`）、**ライブラリ関数なし**（sin、cos、exp は CPU と同じ級数）で書いたので、**F、I は CPU と 1 ビットも違わない**（実カードで、乱数の構造の 2 × 20 000 反射、と実際の構造 2333601（30 485）、2506278（89 240）の全反射で、CPU のカーネルと `tobytes()` が一致）。float と TwoSum の版は作らなかった（理由: 倍精度が足りる速さで、**1 ビットも違わないので印字を比べる表が要らない**）。

倍精度の速さ（1080 Ti、`bench_dp.cu`）: sincos の対 **6.3 G/s**、exp 9.2 G/s（単精度の sincosf は 20 G/s）。F の作りは「反射 × 原子 × 操作」の数の sincos と exp なので、2506278（反射 89 240 × 原子 435 × 操作 2 = 7.8e7）で **CPU 0.37 秒 → カード 0.08 秒**（混んだ機械。CPU が静かなら 0.2 秒前後）、2333601（1.8e7）で 0.10 → 0.03 秒。

**使う線**（`gpu_fc.worth`）: 仕事 = 反射 × 原子 × 操作 として、CPU の時間 = 仕事 × 1.9e-9 秒（6 スレッド、`(スレッド数/6)^-0.6`、`REF_RATE / rate`）、カードの時間 = 0.014 秒（バッファとコピー）+ 仕事 × 8e-10 秒（`REF_GFLOPS / gflops`: 消費者向けのカードの倍精度は単精度に比例する）。CPU のほうが大きいときだけカード。**カードを使うのは、サイクルをカードが作った run のあと**（`gpu.PLAN.state == "gpu"`）。最初の R（サイクルの前）は CPU。カードが失敗したら警告 1 行（`--gpu: the GPU failed in the structure factors (...)`）、以後 CPU。

### 最後の su の行列（逆行列をカードで作れるか）

指示: 「最後の su の逆行列にも使えるかを測る（`MAX_FINAL_VIF` の見張りと、su の相対のずれ 1e-5 以下の線の中で。だめなら最後だけ CPU の倍精度のまま）」。**使わない**。理由: 最後の su の行列を同じ作り（`probe_solve.py`）でカードに通した逆行列の対角の相対誤差の半分（= su の相対誤差）は、**2333601 で 5.6e-5（最後の su の行列そのもの。最大 1.1e-4）、2506278 で 1.7e-6（同）、2530724 で 1.4e-5（サイクル 10 の行列。最後の su の行列は取っていない）**で、**1e-5 の線を 3 構造のうち 2 つが超える**。誤差の大きさは行列の条件数（2333601 で 7.5e3、VIF 488）と、行列の float への丸め（6e-8 × 条件数）で決まり、`exact` の積でも直らない。直す形（倍精度の行列との積による Newton 法）は p³ の積が数回要り、見積もりでは掃き出しの数倍（測っていない）。**最後の su の逆行列は CPU の倍精度のまま**（コレスキー 0.47 秒 + 逆行列 0.83 秒、1 回）。

### 時間とメモリ（`flock -x`、他の作業の無い機械、`-t6`、L.S. 10、前は 15667f3、2026-12-24 21:29〜21:42。`solve_one.sh`）

壁時間（秒）、中央値（最小〜最大）。前と後ろを交互に。最大の常駐メモリは `/usr/bin/time`。R1 の行の md5 は前後で同じ（全部の run）。

| 構造（p） | 回数 | 前（15667f3） | **後** | 前 − 後 | ホストのメモリ（前 → 後、MB） |
|---|---:|---|---|---:|---|
| CCDC 2333601（1529）`--gpu` | 5 | 3.67（3.66〜3.73） | **3.30**（3.28〜3.34） | 0.37 | 369 → 348 |
| CCDC 2506278（2442）`--gpu` | 5 | 7.68（7.67〜7.75） | **6.31**（6.25〜6.37） | 1.37 | 482 → 501 |
| CCDC 2530724（6611）`--gpu` | 3 | 48.47（48.41〜48.61） | **33.86**（33.74〜33.89） | 14.6 | 1528 → 1551 |
| CCDC 2506278、`--gpu` 無し（CPU だけ） | 5 | 21.54（21.43〜21.54） | **21.16**（21.07〜21.28） | 0.38 | 1080 → 1064 |

**main（7915554、`feat/gpu-su` のレビューの直しが入った版）とのマージのあと**（同じ機械、`flock -x`、2026-12-24 22:23〜22:33、main の木と今の木を交互に 3 回ずつ。R1 の行の md5 は同じ）: 2333601 `--gpu` **3.71 → 3.29** 秒、2506278 `--gpu` **7.78 → 6.38**、2530724 `--gpu` **48.71 → 33.98**、2506278 `--gpu` 無し 21.59 → 21.15 秒。ホストの最大の常駐メモリ（MB）: 369 → 347、482 → 499、1527 → 1549、1078 → 1085。カードの使用量（MiB）: 208 → 214、270 → 278、588 → 604。残りの内訳（cProfile）はマージの前と同じ（前の表のとおり）。

線: 2530724 が 48.5 → **36 秒以下**（33.9 秒）、2506278 が 7.71 → **6.8 秒以下**（6.3 秒）。どの構造も前より遅くならない（`--gpu` 無しも、全反射の使い回しの分だけ 0.4 秒速い）。ホストの最大の常駐メモリは 2506278 と 2530724 で +19、+23 MB（解の足場とカードの F のバッファの page-locked のメモリ。三角の `as_numpy_array()` の写しは最大の山の上には乗らない）。

**2530724 の残りの内訳**（cProfile、`--gpu`、`-t6`、L.S. 10。親子で分けた累積の秒。cProfile を付けない run は 33.9 秒。AVX2 つきの C++ のカーネル。前は同じ機械で同じ時に取り直した 15667f3。`prof_table.py`、`proftree.py`）:

| 所 | 回数 | 前 | 今 | 説明 |
|---|---:|---:|---:|---|
| `job.run` の全体 | 1 | 53.4 | 38.6 | |
| 　`refine_files` | 1 | 43.8 | 30.6 | 読み込み、準備、サイクル、差フーリエ |
| 　　サイクル（`_cycle`） | 10 | 33.5 | 21.9 | |
| 　　　行とサイクルの積（`build_up`、うちカードの待ち `time.sleep` 前 9.5、今 11.2） | 18 | 15.7 | 15.4 | 変わらない（行と積はカード）。カードの待ちには今、掃き出しの待ちも入る |
| 　　　shift（`solve`） | 11 | 5.6 | 2.2 | 前: `lapack.factorise` 5.2 秒（11 回）。今: カードの掃き出し 1.1（upload 0.16）、残差と直し 0.2 |
| 　　　共分散（`covariance_matrix`） | 13 | 12.1 | 3.8 | 前: `lapack.inverse` 10.9 秒（13 回、うち最後の su の 3 回）。今: `gpu_solve.inverse` 1.5（D2H と倍精度への変換 0.9、写し）+ 最後の su の `lapack.inverse` 1.1（3 回）+ `flex` の上での 3 回の通し |
| 　　　`_setup`（うち smtbx の `LeastSquares.__init__` 1.5） | 13 | 2.5 | 2.8 | 変わらない（正規行列と右辺の 0 埋め） |
| 　　　サイクルの表（`cycle_tables`） | 10 | 1.75 | 1.9 | 変わらない |
| 　　　`display_rows`、`reduced_equations`、restraint の `add_to` | | 0.7、0.75、0.2 | 0.6、0.74、0.2 | 変わらない |
| 　　差フーリエ（`_difference_map`） | 1 | 2.4 | 1.2 | 使い回し |
| 　　最後の R の 2 回（`evaluate`） | 2 | 2.3 | 2.0 | 最初の R は CPU、最後の R はカード |
| 　`_final`（最後の su、表、`.fcf` の外） | 1 | 7.6 | 7.0 | うち絶対構造 0.9 → 0.3 |
| 　`.fcf`（`_fcf_document`） | 1 | 1.65 | 0.7 | 使い回し |
| `native_rows.intensities`（全反射の F） | 9 → 6 | 4.6 | 1.3 | 上の節 |
| `lapack` の詰め・ほどき（`pack_upper`、`unpack_upper`） | 11 | 1.7 | 0.15 | 最後の su の分だけ残る |
| 最後の su の行列（`_build_covariance_of`、3 回、うち `_final_matrix_is_reliable` 1.5） | 3 | 3.4 | 3.5 | 変わらない（CPU の倍精度の因子と逆行列 + カードの行列） |

**残る大きい物**: サイクルの行と積のカードの待ち（約 11 秒）、`_final` の表の作り（約 7 秒）、最後の su の行列（約 3.5 秒）、サイクルの `_setup` と表（約 5 秒）、`covariance_matrix` の中の flex の通し（約 0.3 秒 × 10）。カードの上の仕事（行、積、掃き出し）は、ホストが待つ間に、ホストは何もしていない（サイクルの中の依存で重ねられない）。

### 小さい物（指示の 3 つ。どれも入れていない）

1. **smtbx の `LeastSquares.__init__`**（毎サイクル 約 0.11 秒、2530724 で 13 回 1.5 秒）: 中身は `non_linear_ls_with_separable_scale_factor_BLAS_2(n)` の C++ の構築（p = 6611 で packed の正規行列 175 MB と右辺の 0 埋め）。Mac で `flex.double(n(n+1)/2)` の 0 埋めが 15 ms、その構築が 21〜26 ms（Linux ではその 2〜3 倍）、残りが `direct.f_calc_modulus_squared` など。**構築が smtbx の C++ にあるので、takanawa の側からは避けられない**（要るのは 0 埋めされた領域だけで、行列をこちらで持つ形にするのは別の仕事）。
2. **行列の詰め・ほどきの回数**: この作業で `lapack.pack_upper`、`unpack_upper`（サイクルごとの倍精度の因子と逆行列のため）は 1.7 秒 → 0.15 秒（最後の su の 1 回だけ）になった。残っているのは `reduced_equations`（スケールの消去の C++ と `flex.double(normal)` の写し、サイクルごとに 0.07 秒）、`normal_matrix_packed_u().__iadd__`、`covariance_matrix` の中の `/= sum_w`、`*= scale`、`*= su_scale²`（サイクルごとに 3 回の 175 MB の通し、約 75 ms）。**通しをまとめると、CPU の道では浮動小数点の演算の順が変わり、出力が 1 バイト変わりうる**（`(x / w) * s` と `x * (s / w)` の最後の桁）ので、出力を変えない条件のもとでは手を付けられない。カードの道だけなら、`CardFactor.inverse` の戻しの変換に係数を入れて 3 回を 1 回にできる（約 0.6 秒、2%）。
3. **`cycle_tables` の `symmetric_product`**（43 回 0.76 秒）: 各サイクルで共分散の packed 三角を `as_numpy_array()` で写す 21 ms と、積 3 回。写しを 1 回にまとめるだけの得は 0.2 秒（0.6%）。

3 つとも 2530724 の 33.9 秒に対して 1〜2% 以下で、出力を変えない条件の中では簡単に取れない。

### 収束しない悪い入力（大きい構造 2 件。名前と値は書かない）

指示（coordinator）: 収束しない大きい構造 2 件（A: 2541 パラメータ、反射 8234。B: 6811 パラメータ、反射 51 346）で、コレスキー・逆行列・shift の道が CPU の道と同じに進むか（サイクルごとの wR2、CPU に戻った回数）と、F の使い回しの時間を見る。入力は git の外。`-t6`、`--gpu`（カード）、CPU（`--gpu` 無し）、`TAKANAWA_DOUBLE=1`、L.S. 6、`BLOC`、`SWAT`、`ACTA` を除く。B は最初のスケール因子の別の不具合で 1 サイクル目に潰れる（別の作業で直す。触っていない）。

**サイクルごとの wR2（印字 4 桁）はカードの run と CPU の run で全部同じ**。最後の R1、wR2、GooF、Restrained GooF も同じ。

**カードの解が CPU に戻った回数: 0 回**（A は 6 サイクル、B は 6 サイクルとも、カードが解いた。`on_card` を数えた）。A の最後の su の行列だけは、既にある見張り（`D_i (A⁻¹)_ii` が 1.1e3 で線 1000 を超えた）で倍精度に作り直された（CPU に戻った回数 1。解ではない）。**残差の経過（|r|/|b|、1 サイクルごと）**: A は 2e-4 → 1.8e-7 → 1.5e-9、1.4e-4 → 1.9e-7 → 5.6e-9、1.2e-4 → 3.1e-7 → 9.9e-9、1.4e-4 → 6.8e-7 → 4.2e-8、5.0e-5 → 9.0e-8、4.8e-5 → 1.2e-7 → 2.0e-9（2 回の直しが多い）。B は 9.5e-4 → 2.4e-6 → 8.0e-8、3.7e-4 → 1.6e-7 → 1.1e-9、2.5e-4 → 6.9e-8、1.9e-4 → 5.0e-8、1.7e-4 → 4.5e-8、9.6e-5 → 1.1e-8。**今までの 3 構造（1 回の直しで 1e-4〜1e-5 倍）より悪い**: 直しごとの縮みは 2.5e-3〜3.3e-2（B の 2 回目 3.3e-2、A の 4 サイクル目 6e-2 は、その直しで線 1e-7 に届いたので通った。届かない縮みが 1e-2 より悪いと CPU に戻る見張り）。すなわち、この 2 件の逆行列の誤差はサイクルの表（su と shift/su）に 1% 程度入りうる（印字しているサイクルの表は、この run では wR2 だけ比べた）。

| 入力 | カード | CPU | 倍精度（`TAKANAWA_DOUBLE=1`） |
|---|---:|---:|---:|
| A（2541） | 12.7 秒（ホスト 810 MB） | 28.4 秒（781 MB） | 28.7 秒（696 MB） |
| B（6811） | 81.2 秒（1465 MB） | 201.3 秒（1924 MB） | （サイクル 3 まで: wR2 は同じ） |

**F の使い回しの時間**（`trace_fc.py`、`--gpu`、L.S. 1、main（7915554）と今の木。F のカーネルの呼びの回数と計）: A（反射 8234）は **15 回 1.0 秒 → 11 回 0.2 秒**、B（反射 51 346）は **13 回 8.4 秒 → 6 回 1.7 秒**（最後の R、F0、使い回しで済んだ呼びは 0.02 秒前後）。B の呼びが多いのは、サイクルのあとの最後の su の行列と、最後の表が、同じモデルの F を別々の最小二乗の対象（`numbers_in_double` を含む）から何度も頼むため。

### shelxl との比べ（spec §2）

`scripts/compare_shelxl.py tests/data/<番号>.cif --cycles 10`（shelxl は Linux の x86_64 の SHELXL 2025/1、`-t1`）を、takanawa を `TAKANAWA_GPU=always`（カードが行、積、サイクルの逆行列と shift、最後の su の行列、F を作る。`feat/gpu-su` のマージ前（`~/tmp/tk/gpusolve/chk2n/`）と後（`chk3/`）の両方）と CPU だけ（`--gpu` 無し。マージ前）で回した:

| | 基準（spec §2）の外の行 | CPU だけとの違い |
|---|---|---|
| CCDC 2333601 | 2970 行を比べて**外は 0**（マージ前、マージ後とも） | 表の行は全部同じ。違うのは FVAR 2〜8 の**値**の 7 桁目以降だけ。**su の行は全部同じ値** |
| CCDC 2506278 | 4359 行を比べて外は 4（統計 2 行と、H の位置 2 行。マージ前、マージ後とも） | **CPU だけと同じ 4 行、同じ値**。違うのは FVAR 2 の値の 8 桁目だけ。su の行は全部同じ |

2506278 の外の 4 行は、CPU だけの takanawa でも同じ（spec §2 の基準の外の既知の差）。**サイクルの逆行列と shift をカードで作ったことで、新しい外れは無い**。

### 試験（この作業）

- 新しい試験: `tests/unit/test_gpu_solve.py`（偽のドライバで解: layout、行列と逆行列と shift の誤差、正定値でない行列、対角が正でない、収束しない shift、大きい三角を 1 帯ずつ取る形、線 `minimum_order`、カーネルが無い、メモリが足りない（以後 CPU、カードは使い続ける）、カードの失敗（allocation、page-locked の確保、コピー、launch の 3 通りの時点、memset、event、待ちの上限）で CPU へ戻って警告 1 行、solver が行と一緒に返ること、run 全体が CPU と同じ精製であること）、`test_gpu_fc.py`（F をカードで: CPU のカーネルとビットが同じ、塊、`add`、使わない条件、失敗、バッファが返ること、線）、`test_factor_store.py`（`FactorStore`）、`test_gpu_ptx.py`（`solve.ptx` が源と同じ、`.rn` のない浮動小数点の命令が無い、`fma.rn.f64` が無い、atomic は OR だけ、カーネルは 7 つ）。偽のドライバは `solve=True`（`rows=True` なら既定）で `gpu_solve_fake.py` が `solve.cu` のカーネルを numpy で作る（F は CPU のカーネル自身）。
- **Mac**（`tests/unit`、`tests/test_blas3_product.py`）: **5992 通過、43 skip、失敗 0**（3 分 11 秒。skip は本物のカードの試験）。
- **Linux（GTX 1080 Ti）、AVX2 つき、`feat/gpu-su` のマージのあと（5f2b721、`TAKANAWA_GPU=always` の既定、`--gpu` 無しの既定）**: **`TAKANAWA_GPU=always` の既定の試験 8649 通過・43 skip・2 xfail・失敗 0（10 分 28 秒）、`--gpu` 無し 8649 通過・43 skip・2 xfail・失敗 0（7 分 22 秒）**。マージの前（6a7668f、3c1d1f4 の木）も同じ結果（8621 通過、失敗 0。最初の回の 3 件の失敗は、写しの `tests/data/cod` が symlink のディレクトリで `rglob` が降りないという写しの作りの違いで、直した）。slow（`TAKANAWA_GPU=always`、`-m slow`、shelxl との比べを含む。マージのあとの木 5f2b721）: **1977 通過、13 skip、17 xfail、失敗 0**（57 分 25 秒。main の 0.4.0 と同じ件数）。最後のコミット（c43a5a9 の木。`I` を使い回す変更が入った）で、既定の試験を `TAKANAWA_GPU=always` と `--gpu` 無しで回し直した: **どちらも 8650 通過、43 skip、2 xfail、失敗 0**（10 分 19 秒、8 分 35 秒）。
- 本物のカードの試験: `test_the_real_card_solves_a_matrix_to_the_precision_of_a_float`（p = 130、777、1500、同じビットが 2 回）、`test_the_real_card_makes_f_bit_for_bit_as_the_cpu_does`（2 構造）。
- `--gpu` 無しの出力: **COD の 18 件と CCDC の 2 件（2333601、2506278）で、`.res`、`.lst`、`.fcf`、画面が 15667f3 と 1 バイトも変わらない**（`-t6`、時刻、時間、メモリの行を除く。上のとおり）。
- 本物のカードでの壊れ方の試験（指示は偽のドライバ）は作っていない。

### レビューの指摘の直し（2026-12-25、`feat/gpu-solve` のレビュー: 直したあとマージしてよい。指摘 1〜5）

#### 指摘 1（必須）: 逆行列の戻しが `on_card` の `try` の外にあった

**起きていたこと**: カードの逆行列はサイクルの表のために `covariance_matrix` が `CardFactor.inverse()` で初めてカードから戻していた。`GpuError` を受けるのは `on_card` の中だけなので、`on_card` のあとの戻しで DtoH、event、待ちが失敗する（上限時間切れも）と、`GpuError` が `Refinement.cycle` を抜けて `job.py` の最後の `except Exception` で `** GpuError: ... **` と書かれ、精製が途中で終わった。main ではこの戻しは CPU の LAPACK なので、新しく増えた道だった。

**直し**: `on_card` が `solve` のあとにすぐ戻し（`CardFactor.fetch_inverse`）、`_inverse` に持つ。失敗は今までの `except GpuError`（`gpu.failed`: 警告 1 行、以後 CPU）がそのまま受け、CPU が同じ行列（書き換わらない）を解く。`inverse()` は戻してあるものの写しを返すだけで、戻していなければ `RuntimeError`（カードを呼ぶ道は 1 つだけ）。逆行列はサイクルごとに必ず使う（表の su、shift/su、相関）ので時間は増えない。ホストの行列の写しは `solve` が先に放すので、主メモリの山も変わらない。

**試験**（偽のドライバ）: 戻しの DtoH の失敗（3 帯の行列の 1 帯目、2 帯目、最後の帯。失敗させる呼びの番号は、うまくいくサイクルの呼びの数えから出す）、戻しの待ちの時間切れ（`cuEventQuery` が NOT_READY のまま、上限 0.05 秒）: どれも `on_card` が None、警告 1 行（`failed in the solution of cycle N`）、カードは返された、行列は元のまま（CPU が解く）。**通しの run**（`job.run`、3 サイクル目の戻しの DtoH を失敗させる）: 画面と `.lst` に警告が 1 行ずつ、終了コード 0、`GpuError` の行が無い、カードに逆行列を頼んだのは 3 回で止まる、`.res` の行数とサイクルの数が CPU の run と同じ。戻しを元の遅れた形（`inverse()` の中でカードから取る）に戻して回すと、戻しの待ちの時間切れの試験と通しの試験は落ちる（確かめた）。

#### 指摘 2: 逆行列そのものの見張り（`MAX_VIF`）

shift の残差は右辺 b の向きの誤差しか見ないので、b がほとんど持たない向き（強い相関の組）の逆行列の誤差は残差に出ない。戻した逆行列の対角から **VIF = max A_ii (A⁻¹)_ii**（A は damped の、解く行列）を取り、**線 `MAX_VIF` を超える、有限でない、正でない（対角に 1 つでも正でない物がある）とき、そのサイクルは CPU が解く**（黙って。DEBUG のログ）。カードは諦めず、次のサイクルはまたカードに頼む。

**線の決め方**: 候補は 1e5 と 1e4。毎サイクルの VIF（`--gpu`、見張りを外して記録）:

| 入力 | パラメータ | サイクルごとの VIF |
|---|---:|---|
| CCDC 2333601 | 1529 | 488〜492（10 サイクル） |
| CCDC 2506278 | 2442 | 19.7（10 サイクル） |
| CCDC 2530724 | 6611 | 72.9〜77（10 サイクル） |
| 収束しない A | 2541 | 1.10e3〜1.11e3（6 サイクル） |
| 収束しない B | 6811 | 991〜993（6 サイクル） |

どの入力も 1e4 の線の 10 分の 1 以下なので、**1e4 で毎サイクルカードに残る**（見張りのある木で A、B を L.S. 6、`-t6` で回し直した: カードの解が CPU に戻った回数は B で 0、A で 1（最後の su の行列。既にある線 1e3 で倍精度に作り直す。解ではない）、サイクルごとの wR2 と最後の R1 は見張りの前と同じ）。小さい 1e4 に決めた。レビューの測り（偽のドライバ、p = 300、2 列をほぼ平行にした。ブロックの中は倍精度なので、実カードより甘い）: VIF 1.2e4 で逆行列の対角の誤差が 2.7e-4 まで、shift の差が 8e-8 su まで、1.3e5 以上は全部 CPU に戻る。**最後の su の見張り（`final_diagonal`、スケール因子を消す前の対角 D_i も見る）は、サイクルには入れない**: サイクルの逆行列はサイクルの表（shift/su、su、相関）と shift の上限にだけ使う物で、公表する su ではない（最後の su の行列はカードの逆行列を使わない）。shift 自体は倍精度の残差で直す。

試験: 線を超える（線を VIF の 0.9 倍にする）と None で警告無し、カードは生きていて次のサイクルは 1.1 倍の線で通る、対角の 1 つが NaN、負、0 の逆行列も None で警告無し、`factor.vif` が numpy の `max(diag(A) diag(A⁻¹))` と 1e-3 の中で合う（`fetch_inverse` を呼ぶ形に合わせて、既存の試験も直した）。

#### 指摘 3: `structure_state` に席の重み

カーネルが読む `weight_without_occupancy()` が鍵に無く、同じ座標で特殊位置の判定だけが違う構造（`build.py` には `min_distance_sym_equiv` の違う設定が 3 つある）が 2 つあれば、黙って違う F を返しうる。**鍵に `s.weight_without_occupancy()` を足した**。試験（`test_factor_store.py`）: 反転中心の原子を `min_distance_sym_equiv` 0.5（特殊位置、重み 1/2）と 0（一般位置、重み 1）で同じ座標に置いた 2 つの構造は、状態が違い、F はそれぞれ CPU のカーネルとビットが同じで、互いに違う。

#### 指摘 4: `gpu_fc` のメモリ不足は F だけ CPU へ

F のバッファ（page-locked の確保とカードの確保）がメモリ不足（`CUDA_ERROR_OUT_OF_MEMORY`）で失敗したとき、`gpu.failed`（カードの放棄、残りは全部 CPU）にせず、**その F だけ CPU が作る**（DEBUG のログ。警告無し。持っていた物は `finally` が返す。次の呼びはまたカードに頼む）。ほかの失敗は今までどおり（警告 1 行、以後 CPU）。試験: カードの確保、page-locked の確保それぞれで 1 回だけ失敗させる: 警告無し、CPU の F とビットが同じ、カードは使い続け、バッファは返り、次の呼びはカードが作る。

#### 指摘 5: launch の長さ（Windows の TDR、約 2 秒）

`tk_fc_double` の 1 回の launch は反射 2^18 で区切るだけだったので、**仕事の量（反射 × 原子 × 操作）でも区切る**: 1 回 `WORK` = 5e7 まで（反射の数は少なくとも 128 = カーネルの 1 ブロック）。1080 Ti の測り（`launch_probe.py`: launch ごとに event を挟む）で **1 回の最長は 40 ms（2530724: 反射 16 384 × 原子 × 操作 約 3050）、42 ms（2506278: 57 472 × 870）**、つまり 8e-10 秒 / 仕事（`CARD_SECONDS` と同じ）。**10 分の 1 の速さのカードで 0.40〜0.42 秒**。答えのビットは変わらない（反射ごとに独立。偽のドライバの試験で、塊を小さくしても CPU のカーネルと 1 ビットも違わない）。

ほかのカーネルの 1 回の launch の最長（ms、GTX 1080 Ti、`launch_probe.py`。p = 6611 は 2530724 の run（L.S. 2、`-t6`、`--gpu`）の最長、p = 20 000 は合成の行列と乱数の行（2048 行）で**測った**。行のカーネルは p = 20 000 の入力が無いので p に比例（×3.03）と**見積もった**。「10 分の 1」は 10 倍した値）:

| カーネル | p = 6611 | p = 20 000 | 10 分の 1 のカード、p = 20 000（p = 6611） |
|---|---:|---:|---:|
| `tk_fc_double`（`WORK` 5e7） | 40.1 | 同じ（p によらない） | **0.40 秒**（0.40） |
| `tk_rows_f` | 1.2 | 3.7（見積もり） | 37 ms |
| `tk_rows_heavy` | 28.0 | 85（見積もり） | **0.85 秒**（0.28） |
| `tk_rows_gather` | 0.78 | 2.4（見積もり） | 24 ms |
| `tk_rows_sums` | 0.024 | 0.07（見積もり） | 0.7 ms |
| `tk_product_upper`（2048 行） | 13.9（合成で 11.7） | 109 | **1.09 秒**（0.14） |
| `tk_product_exact`（2048 行） | 29.2（合成で 26.9） | 245 | **2.5 秒**（0.29） |
| `tk_sweep_gather` | 0.074 | 0.22 | 2 ms |
| `tk_sweep_pivot` | 0.18 | 0.20 | 2 ms |
| `tk_sweep_scale` | 0.037 | 0.10 | 1 ms |
| `tk_sweep_update` | 0.83 | 6.2 | 62 ms |
| `tk_symv_rows` | 0.38 | 3.1 | 31 ms |
| `tk_symv_columns` | 1.73 | 6.0 | 60 ms |
| `tk_add_band_double` | 0.12 | 0.25 | 2.5 ms |

**超える物**: 10 分の 1 のカードで p = 20 000 のとき、`tk_product_exact`（最後の su の行列の積）が 2.5 秒で TDR の 2 秒を超え、`tk_product_upper`（サイクルの積）が 1.09 秒で、`tk_rows_heavy`（見積もり）が 0.85 秒。p = 6611 ではどれも 0.3 秒以下。**直していない**: 積のカーネルを行（2048 行）で割ると、float の合計の鎖（TK_CHUNK 256 行、exact は 4 行ごとの TwoSum）と D への倍精度の足しの区切りが変わって**答えのビットが変わる**。タイルの範囲（grid）で割るにはカーネルに引数（タイルの offset）を足して PTX を作り直す必要がある（簡単な区切りではない）。10 分の 1 の速さのカードでは、`gpu_solve.minimum_order` の比（0.32 × 10）が 1 以上で線が無限大になる（カードは解かない）ので、掃き出しと shift の launch は起きない（表の掃き出しの行は、3 分の 1 より速いカードの値）。Windows は動かしていないので、実際に起きたら `CUDA_ERROR_LAUNCH_TIMEOUT` は普通の失敗（`GpuError`）として CPU に戻り、警告 1 行が出る（上の「Windows の `nvcuda.dll`」）。

#### 試験、時間、出力（直したあと）

- **新しい試験**: `test_gpu_solve.py`（戻しの帯の失敗 3 通り、戻しの待ちの時間切れ、VIF の線と、対角が NaN・負・0 の逆行列、戻す前の `inverse()`、通しの run）、`test_gpu_fc.py`（launch の仕事の限り、メモリ不足 2 通り）、`test_factor_store.py`（席の重み）。
- **Mac**（`tests/unit`、`tests/test_blas3_product.py`）: **6007 通過、43 skip、失敗 0**（3 分 11 秒）。
- **Linux（GTX 1080 Ti）、AVX2 つき、直したあとの木（f0c0814。そのあと通しの試験に R の行の比べを 1 行足しただけ）**: `TAKANAWA_GPU=always` の既定 **8665 通過、43 skip、2 xfail、失敗 0**（11 分 18 秒）、`--gpu` 無しの既定 **8665 通過、43 skip、2 xfail、失敗 0**（10 分 48 秒）。slow は回していない（前の木で通っている）。
- **時間**（`-t6`、L.S. 10、`flock -x`、`--gpu`、直す前 → 直したあと）: 2333601 3.29 → **3.16** 秒、2506278 6.38 → **6.39、6.39、6.41** 秒（3 回）、2530724 33.98 → **33.74** 秒（1 回）。R1 の行の md5 は 3 構造とも前と同じ（88a0fd64、10f89059、76641afd）。収束しない A、B（L.S. 6、`-t6`）は 7.4 秒、70.1 秒（カードの解が CPU に戻った回数は 0 と 0。A の最後の su は倍精度）。
- **`--gpu` 無しの出力が main（bae8488）と同じ**: COD の 2023249、2244034、2243923 と CCDC 2333601、2506278 で、`.res`、`.lst`、`.fcf`、画面が 1 バイトも変わらない（`-t6`、時刻、時間、メモリの行を除く）。

## 0.5.0 の最後の表（2026-12-25、ブランチ `fix/first-scale`、issue #10）

最初のスケール因子の直しと Q ピークの高速化（`ls0-and-sigma0.md` の 5、`qpeaks.md`）、レビューの指摘の直し（しきいを 0.8 に、やり直しの戻し方）が入った版（コード bc16a27）と、0.4.0 を並べた。`--gpu` の 4 つの作業（積、行、最後の su、逆行列と Fc）は全部入っている。

**条件**: linux-server（GTX 1080 Ti 11 GB、ドライバ 580.196.07、Ryzen 5 3500 の 6 コア）。2026-12-25 03:14〜03:30。`-t6`、`L.S. 10`（印の付いた所だけ 4）。run ごとに `flock -x`（ほかの run と試験は動いていない）、新しいプロセスで 1 回ずつ。回数が 2 回以上の物は、版を交互に回した中央値（最小〜最大）。AVX2 つきの C++ のカーネルが 2 つの木とも読み込まれていることを、`native_rows.LIB` で確かめてから測った（今の版は `scripts/build_native.sh` で作り直した。0.4.0 は `git archive v0.4.0` の `src` に同じ手順で作った物で、配る実行ファイルではない）。メモリは `/usr/bin/time -v` の Maximum resident set size（MiB に直した）。カードは `nvidia-smi --query-compute-apps` の、その run のプロセスの最大（100 ms ごと、context 込み。時間を測る run とは別の 1 回。前の測りと同じ方法）。入力は `~/tmp/tk/after/in/` の `.ins`（`L.S.` の行だけ書き換え）。最後の R1 の行は、3 つの版（悪い 2 件は 2 つ）で、全部の入力・全部の L.S. で印字の桁まで同じ。

### 時間（秒）

| 入力 | パラメータ | 反射 | 回数 | 0.4.0 | 今、`--gpu` 無し | 今、`--gpu` |
|---|---:|---:|---:|---:|---:|---:|
| COD 2244034 | 344 | 4420 | 5 | 0.94（0.93〜0.97） | **0.76**（0.74〜0.76） | **0.77**（0.75〜0.77。カードは使わない） |
| COD 2023249 | 515 | 7726 | 5 | 1.46（1.44〜1.61） | **1.04**（1.03〜1.04） | **1.04**（1.03〜1.06。カードは使わない） |
| CCDC 2333601 | 1529 | 30 485 | 3 | 8.11（8.10〜8.14） | **5.66**（5.59〜5.67） | **3.09**（3.05〜3.10） |
| CCDC 2506278 | 2442 | 89 240 | 3 | 26.42（26.37〜26.49） | **20.81**（20.81〜21.00） | **6.21**（6.20〜6.22） |
| CCDC 2530724 | 6611 | 118 601 | 1 | 244.6 | **162.0** | **33.4** |
| 収束しない大きい構造（悪い 2 件のうち小さいほう） | 2541 | 8234 | 1 | （測らない） | 6.74 | 4.84 |
| 収束しない大きい構造（大きいほう） | 6811 | 51 346 | 1 | （測らない） | 95.75 | 29.49 |

小さい 2 件は `--gpu` でもカードを使わない（`.lst` に `GPU: not used, the CPU is faster for a structure of this size`）ので、`--gpu` 無しと同じ。悪い 2 件の L.S. 10 の最後の R1 は `--gpu` 無しと `--gpu` で同じ。

### 主メモリの最大（MiB）

| 入力 | 0.4.0 | 今、`--gpu` 無し | 今、`--gpu` |
|---|---:|---:|---:|
| COD 2244034（344） | 142 | 139 | 141 |
| COD 2023249（515） | 173 | 165 | 166 |
| CCDC 2333601（1529） | 608 | 532 | 348 |
| CCDC 2506278（2442） | 1183 | 1000 | 499 |
| CCDC 2530724（6611） | 5698 | 1540 | 1541 |
| 2541 パラメータの物 | | 788 | 795 |
| 6811 パラメータの物 | | 1853 | 1804 |

0.4.0 に対する 2530724 の減りの内訳は `memory-use.md` と `restraint-speed.md`。

### カードのメモリの最大（MiB、`--gpu`）

| 入力 | カード |
|---|---:|
| 344、515 パラメータの 2 件 | 使わない |
| CCDC 2333601（1529） | 210 |
| CCDC 2506278（2442） | 276 |
| CCDC 2530724（6611） | 594 |
| 2541 パラメータの物 | 200 |
| 6811 パラメータの物 | 602 |

前の測り（この節の上、`feat/gpu-solve` の VRAM の節。同じ方法）は 210、278、604 で、今は同じか、わずかに小さい（調べていない）。

### 通常の使い方の目安（`L.S. 4`、`-t6`、3 回、秒）

| 入力 | `--gpu` 無し | `--gpu` |
|---|---:|---:|
| CCDC 2333601 | 3.62（3.62〜3.70） | **2.46**（2.39〜2.48） |
| CCDC 2506278 | 11.74（11.72〜11.76） | **4.46**（4.43〜4.51） |

主メモリは 2333601 が 520 → 344 MiB、2506278 が 1005 → 480 MiB（L.S. 10 と同じ形）。

### shelxl の値の出どころ

`docs/findings/speed.md`「Linux の機械での SHELXL との比べ」（2026-12-23）と README の表: 同じ機械（Ryzen 5 3500、x86_64 の SHELXL 2025/1、仮想マシン無し）、`-t6`、5 回の中央値、`scripts/dev/time_readme.py`。2333601 は **14.07 秒**（L.S. 10）、2506278 は **103.0 秒**（L.S. 10。README の値。speed.md の別の測りは 103.43）で、この表と同じ機械、同じ `L.S. 10`、同じ `-t6`。小さい 2 件は L.S. 20 の値で、2244034 が 0.42 秒、2023249 が 0.85 秒（この表は L.S. 10 なので、並べられない。目安）。2530724 は、この表のあとに同じ機械で測った（2026-12-25 03:34、`-t6 -b7000`、L.S. 10、1 回、`flock -x`）: **1080.8 秒**（行列の和 864、方程式を解く 189、F と微分 22）、主メモリの最大 623 MiB。

takanawa は、2333601 が shelxl の 14.07 秒に対して `--gpu` 無しで 5.66 秒、`--gpu` で 3.09 秒。2506278 は 103.0 秒に対して 20.81 秒と 6.21 秒。2530724 は 1080.8 秒に対して 162.0 秒と 33.4 秒。主メモリは takanawa のほうが多い（2530724 で 1540 と 623 MiB）。

### この作業の確かめ（まとめ）

- 試験: Mac の `tests/unit` 一式 6030 通過、43 skip（失敗 0）。Linux の `--gpu` 無しの既定 8738 通過、43 skip、2 xfail、失敗 0（5 分 53 秒）。`TAKANAWA_GPU=always` の既定 8738 通過、43 skip、2 xfail、失敗 0（6 分 28 秒）。slow は、直しが収束した構造の出力を変えないこと（COD 79 件と CCDC の 2 件の出力が e0f4a1e と同じ、`ls0-and-sigma0.md` 5.5）が分かったので回していない。
- 悪い 2 件のサイクルごとの wR2 と最後の R1、wR2、GooF は、FVAR を 5 通りにしても e0f4a1e と同じ（`ls0-and-sigma0.md` 5.5）。

## コアを使い切る（2026-12-25、ブランチ `feat/use-cores`、issue #10）

持ち主の希望: 「`-t6` を指定している以上は使い切る努力をしたい」。`--gpu` の run は、2530724（6611 パラメータ、118 601 反射、`-t6`、L.S. 10）の 33.1 秒で、平均 1.1 コアしか使っていなかった（`/usr/bin/time -v` の Percent of CPU が 110%）。始めの内訳（main 54defdf、cProfile つき 38 秒）は、カードを待つ間の `time.sleep` が 11.1 秒（この間 CPU は何もしない）、サイクルごとに 1 コアで回る Python と C++ が 22 秒だった。

**要約**: カードが次のサイクルの正規行列を作る間（1 サイクル約 0.8 秒、主スレッドは寝ている）に、別の仕事を主スレッドにさせるようにした（`gpu.run_idle`。別のスレッドは作らない）: 前のサイクルの表と画面・`.lst` の出力、次のサイクルの最小二乗のオブジェクトの C++ の土台（smtbx が作る 2 つの三角行列、350 MB）、restraint の行。そのほかに、5 つの無駄（`compile_sadi` の 2 度目、サイクルの逆行列の 175 MB のコピー、サイクルごとに最小二乗のオブジェクトを残していた循環参照、`_parameter_names` の 1 GB の密行列、`_occupancy_jacobian` の単位ベクトルの積）を無くし、`check_rows` の標本の行をスレッドで作り、`add_residual` の Python のループを `map` にした。2530724 の `--gpu` は 33.1 → 28.0 秒、2506278 は 6.2 → 5.6 秒、2333601 は 2.96 → 2.86 秒（目標の 27、5.2、2.7 には届かない）。`--gpu` 無しは速さが同じで、主メモリは減る（2506278 で 1041 → 902 MiB）。出力（`.res`、`.lst`、`.fcf`、画面）は main と同じ。

### 条件

linux-server（GTX 1080 Ti、ドライバ 580、Ryzen 5 3500 の 6 コア）。`-t6`、L.S. 10、run ごとに `flock -x`（ほかの run と試験は動かさない）、新しいプロセス。main（54defdf）と今の版を交互に回した中央値（回数は表）。時間と主メモリは `/usr/bin/time -v`（Elapsed、Percent of CPU、Maximum resident set size）。入力は前の作業の `~/tmp/tk/last/in/` と同じ（2244034 だけ `~/tmp/tk/after/in/`）。C++ のカーネルとカードの PTX は main のままで、変えていない（Python だけの変更）。

### 見つかったこと

1. **最初の接触のページの割り当てが 4.3 秒**。main の 2530724（`--gpu`）は、`/usr/bin/time -v` の System time が 4.3 秒、minor page fault が 296 万回（1 回 1.4 マイクロ秒）だった。`cProfile` の時計を「呼び出したスレッドの minor fault の数」に替えて測ると（`resource.getrusage(RUSAGE_THREAD)`）、296 万回のうち 124 万回（42%）は smtbx の `least_squares.__init__` で、1 回の構築が 8.5 万ページ（334 MB）。C++ の `non_linear_ls_with_separable_scale_factor` の構築が、サイクルごとに三角行列を 2 つ作る（`grad_yc_dot_grad_yc` と `reduced_ls`）。後者は `finalise` が捨てて、前者が正規行列になる。構築の時間 0.115 秒は、`reset()` の 0.010 秒（同じメモリのゼロ詰め）の 11 倍で、ほとんどがページの最初の接触。続いて `reduced_equations`（flex への 175 MB のコピー）、`gpu_solve.download`（逆行列の flex）、`CardFactor.inverse` のコピー。
2. **循環参照が最小二乗のオブジェクトを残す**。`scitbx.lstbx.normal_eqns_solving.iterations` と、それが作る `journaled_non_linear_ls` は互いを指す。反復の結果を捨てても、巡回ごみ集めが回るまで、そのサイクルの最小二乗のオブジェクト（正規行列を持つ。6600 パラメータで 175 MB の三角行列 1 つ以上）が残る。main では、ごみ集めがサイクルのうちに回っていたので目立たなかったが、前のサイクルの表をあとで作ると（下の「カードを待つ間にする仕事」）、その間 2〜3 サイクル分が残り、2506278 の主メモリの山が 30% 増えた。反復のオブジェクトの `non_linear_ls` を捨てて循環を断つと、main の山と同じになる。
3. **カードを待つ間の主スレッドの内訳**（2530724、1 サイクル）: 行列の積の launch が 0.03 秒、待ちが 0.78 秒、結果を受け取るのが 0.05 秒。待ちの間に主スレッドがした仕事（下の「カードを待つ間にする仕事」）は 0.19 秒で収まり、カードの時間は変わらない（仕事を入れない 1 回目のサイクルの待ちは 0.78 秒、入れたサイクルの仕事 + 待ちは 0.77 秒）。

### したこと（コミットごと）

各サイクルの前後の時間は、2530724 の `--gpu`、`-t6`、L.S. 10、1 回ずつ（秒、細かい差は ±0.1）。

| コミット | したこと | 前 → 後 |
|---|---|---|
| 96e1da4 | `job.configure` が model の SADI の群を使い、`compile_sadi` を 2 度しない（0.6 秒）。サイクルの逆行列を、共分散行列を作る 1 回の使い手に、コピー無しで渡す（`inverse(take=True)`。`_OnceInverted` が最後の使い手。2 度目の `covariance_matrix` は、因子が渡し切られていれば行列から作り直す）。 | 33.3 → 32.3、minor fault 296 万 → 254 万 |
| 20a0c32 | 前のサイクルの表（`cycle_tables`）と `.lst`・画面の出力（`callback`）を、次のサイクルの正規行列をカードが作る間に、同じスレッドで作る（下の「カードを待つ間にする仕事」）。反復の循環参照を断つ。 | 32.3 → 30.3（主メモリの山は main と同じ） |
| 4d74a2f | 最小二乗のオブジェクトの C++ の土台をカードの待ちの間に作る（次の 2 つの三角行列。`ensure_base`）。restraint の表の行（`display_rows`）を表と同じ仕事に入れる。`_occupancy_jacobian` を、単位ベクトルとの積ではなく疎な列の非 0 の要素から作る（同じ値、ビットまで）。 | 30.3 → 28.8 |
| 83298c1 | `check_rows` の標本（12 の範囲、各 8 反射）の double の行をスレッドで作る（範囲の順に足すので、`-t` によらず同じビット）。 | 28.8 → 28.5 |
| 09680c1 | `_parameter_names` が疎な Jacobian の非 0 の要素から作る（1 GB の密行列と、パラメータごとの全列の走査が無くなる。名前、owner、lever arm、iso の番号は 3 件で同じ）。restraint の行もカードの待ちの間に作る。`leave` の `add_residual` を `map` で呼ぶ（同じ呼び、同じ順）。 | 28.5 → 27.9 |

### カードを待つ間にする仕事（`gpu.run_idle`）

`Refinement.run` が、サイクル k の「表と出力」を `_Deferred` にして `gpu.set_idle` に渡す。次のサイクルの `Rows.sums` が、ブロックを全部 launch したあと、`synchronize` の前に `gpu.run_idle()` で、まず「前のサイクルの表と出力」、そのあと `native_rows.build` が足した仕事（最小二乗の土台、restraint の行）を同じスレッドで 1 回ずつ回す。別のスレッドではない（GIL も鍵も要らない）。

- サイクル k の表は、サイクル k の終わりの状態（`cycle_tables.State`: 構造のコピー、自由変数とその微分、BASF・EXTI・SWAT の値、パラメータの名前）と、共分散行列だけを持つ `cycle_tables.Solved` から作る。次のサイクルの `_setup` が変えるもの（再パラメータ化、riding の U）は、表の材料ではない。
- 出る順は同じ: `gpu._say`（カードの警告・説明の行）、カードを待たなかったサイクル、エラーで止まるサイクル、`should_stop`（`name.fin`）、run の終わり、最後のサイクルは、前のサイクルの仕事を先に回す。カードを待たなかったサイクル（`check_rows` の `LostColumn` で、待つ前に倍精度でやり直すもの。行のメモリが無くなり、カードが積だけ作るもの）では、**そのサイクルの表を作る前**に回す（`_cycle` が `gpu.run_idle` を呼ぶ）。表の OSF の shift/esd と Mean・Maximum の行は、前のサイクルの表が出した OSF との差だから。はじめの版は `run` に戻ってから回していて、この 2 つの場合に今のサイクルの表が先に作られ、`.lst` と画面の値が違った（2026-12-26 のレビューで直した）。（`name.fin` の確かめだけは、サイクルの出力より前に来る。利用者が作る `name.fin` は、確かめが同じ場所なので同じサイクル数で止まるが、出力の中で作ると 1 サイクル遅れる）。仕事の中の例外（`Exception`）は `_Deferred.error` に取っておき、そのサイクルが例外を出したはずの場所（次のサイクルの終わり）で `run` が出す（Ctrl-C は、その場で出る）。表を作る側の例外は、以前から `cycle.tables_error` に入る。`State` と `Solved` を作るところの例外も、同じ警告にする（run は止まらない）。
- 使う条件: `--gpu` で、前のサイクルの和をカードが作り（`PLAN.on_card`）、行もカードが作っている（`ls.native["gpu_rows"]`）とき。倍精度に戻ったあと（`single.on` が偽）は、待つカードが無いので引き渡さない（引き渡すと、行が 1 サイクル遅れて出る）。線形制約（EADP などの reduced parameters）の run は、同期で作る。
- 画面の出力は、次のサイクルの始めから約 1 秒遅れる（大きい構造では 1 サイクルが 3 秒以上かかる）。

### 試して、入れなかったこと

- **glibc の malloc の設定**（`MALLOC_MMAP_MAX_=0` と `MALLOC_TRIM_THRESHOLD_`）: 大きい配列を mmap でなく heap から取り、返さない。2530724 で 33.4 → 30.0 秒（system time 4.45 → 0.71 秒、minor fault 296 万 → 43 万）だが、主メモリの山が 1.58 → 2.05 GB（+30%）。`MALLOC_MMAP_MAX_=0` だけは 31.9 秒、1.86 GB、`MALLOC_ARENA_MAX=1` を足すと 30.3 秒、2.09 GB。主メモリが増えるので入れない。プロセスの外から環境変数で試せる。`M_MMAP_THRESHOLD` は 32 MB までしか上げられない（`mallopt` の上限）ので、175 MB の行列には効かない。
- **smtbx の構築を無くすこと**: 構築の 2 つの三角行列のうち 1 つは `finalise` で捨てられるが、構築子の引数は 1 つ（次数）で、C++ は変えない（環境の cctbx）。次数 0 で作り、あとから `__init__` を呼び直す（`ensure_base`、Boost.Python は 2 度目の `__init__` を受け付ける）形で、構築をカードの待ちに移した。構築そのものは、まだサイクルごとに 0.11 秒かかる（待ちの中）。
- **ほかの 1 コアの C++ をスレッドに分けること**: `tk_reduce_packed`（2530724 で 14 ミリ秒、ページの接触を含む `flex.double(normal)` のコピーが 52 ミリ秒）、`native_tables.symmetric_product`（0.79 秒。今はカードの待ちの中で、最後のサイクルだけが見える）、`gpu_solve.download` の double への変換（ページの接触が大半）は、分けて縮まる分が 0.15 秒より小さいか、すでに待ちの中にある。`check_rows` の標本だけが、分けて意味があった（0.36 秒）。
- **`connectivity.build` の共有**: `build` の中で `compile_rigu`、`compile_similar_adp`、`compile_sadi`、job の `bond_graph` が、同じ入力から同じ接続のグラフを 4 度作る（各 0.14 秒、2530724）。グラフは、遅延する節点の保存（`_nodes`）、`_same_edge_sets`、`.sites` の書き換えを持つので、共有すると SAME の表示の順などが変わるかもしれない。入れていない（得は 0.4 秒）。
- **`_limit_adps`**（0.39 秒）: 原子ごとの固有値分解。まとめると境界の判定が変わるので、入れていない。
- **最後のサイクルの表と出力**（2530724 で約 0.3 秒）は、次のサイクルが無いので待ちの中に入らない。最後の su の行列（カードの待ち 1.5 秒）にも入れていない（その run の状態が、行列を作ると変わるので、`.res` と `.fcf` の材料も変わる）。
- 目標に届かなかった理由: 28.0 秒のうち、カードの仕事（10 サイクルで 7.8 秒 + 最後の su の行列 1.5 秒 + 逆行列の掃き出し 1.1 秒）と、その前後の 1 コアの仕事（`_setup`、restraint の `add_to`、`reduced_equations`、逆行列の flex への download、解の shift の計算、`_limit_adps`、`.fcf`・差フーリエ・結合とねじれの表 2.5 秒）が、順に並んでいる。1 コアの仕事は、メモリの最初の接触と flex の配列の 1 本の流れが大半で、スレッドで割れない。

### 時間、コア、主メモリの前後

main（54defdf）と今の版（dbfa56a の前のコミット 09680c1 までの測り。dbfa56a は例外の道だけ）。中央値（最小〜最大）、回数は n。Percent of CPU は 100% が 1 コア。

| 入力 | n | 時間 main → 今（秒） | CPU（%）main → 今 | 主メモリ（MiB）main → 今 |
|---|---:|---|---|---|
| 2530724 `--gpu`（6611 パラメータ） | 2 | 33.14（33.13〜33.14）→ **27.97**（27.94〜28.00） | 110 → 124 | 1534 → 1552 |
| 2506278 `--gpu`（2442） | 3 | 6.15（6.12〜6.21）→ **5.59**（5.55〜5.60） | 114 → 123 | 500 → 487 |
| 2333601 `--gpu`（1529） | 3 | 2.96（2.92〜3.07）→ **2.86**（2.85〜2.90） | 142 → 149 | 349 → 350 |
| COD 2023249 `--gpu`（515、カードは使わない） | 5 | 1.06（1.03〜1.07）→ 1.04（1.03〜1.09） | 225 → 222 | 168 → 167 |
| COD 2244034 `--gpu`（344、カードは使わない） | 5 | 0.97（0.97〜0.98）→ 0.98（0.96〜0.99） | 209 → 211 | 147 → 139 |
| 2530724 `--gpu` 無し | 1 | 162.11 → 160.21 | 543 → 549 | 1538 → 1499 |
| 2506278 `--gpu` 無し | 3 | 20.79（20.74〜20.94）→ 20.70（20.61〜20.71） | 487 → 489 | 1041 → 902 |
| 2333601 `--gpu` 無し | 3 | 5.63（5.61〜5.69）→ 5.63（5.59〜5.67） | 412 → 414 | 533 → 492 |
| COD 2023249 `--gpu` 無し | 5 | 1.05（1.04〜1.07）→ 1.04（1.02〜1.05） | 219 → 221 | 169 → 164 |

`--gpu` 無しは速さが同じで、主メモリは、サイクルごとに最小二乗のオブジェクトを残していた循環参照（見つかったこと 2）が無くなった分だけ減る（2506278 で 1041 → 902 MiB、2333601 で 533 → 492 MiB）。`--gpu` の 2530724 の主メモリは、山が最後の su の行列の所（`_final`）にあり、1.2% 増えただけ（1534 → 1552 MiB。10% の限りの内）。

コアの数: `--gpu` の run のコアは 1.1 → 1.24 に増えただけである。カードの仕事（1 サイクル 0.78 秒）の間に主スレッドがする仕事は 0.2〜0.4 秒で、あとの待ちは寝ている（`time.sleep` の合計 11.1 → 6.9 秒）。1 コアの Python と C++ は、flex の配列の割り当てと、C++ の関数の 1 本の流れが大半で、スレッドで割れない（上の「入れなかったこと」）。

### 出力の比べ（main 54defdf と今の版）

比べる道具は `scripts/dev/compare_binary.py`（`.res`、`.lst`、`.fcf`、画面を、時刻とメモリの欄を直してから 1 行ずつ）と、同じ規則で 2 つの run の置き場を比べる小さい道具（`cmpdirs.py`、git の外）。

| 比べ | 結果 |
|---|---|
| COD 86 件、`--gpu` 無し、`-t6` | 79 件が同じ。7 件は main でも今の版でも takanawa が止まる入力（HKLF 5 の FREE、riding U の負の PART、など）で、止まり方も同じ |
| COD 86 件、`TAKANAWA_GPU=always`（小さい構造もカード）、`-t6` | 79 件が同じ、7 件は上と同じ止まる入力 |
| COD 86 件、`--gpu` 無し、`-t1` | 79 件が同じ、7 件は上と同じ止まる入力 |
| CCDC 2333601、2506278、`--gpu` 無し、`-t6` と `-t1` | 4 つとも同じ |
| CCDC 2333601、2506278、`TAKANAWA_GPU=always`、`-t6` | 同じ |
| `--gpu` の 2333601、2506278、2530724、COD 2023249（各 2 回） | `.res`、`.lst`、`.fcf`、画面の全部が main と同じ（行の数も同じ） |
| `--gpu` 無しの 2530724、2506278、2333601 | 全部が main と同じ |
| 今の版の `-t1`、`-t2`、`-t6`、`--gpu`（2333601、2506278、2530724） | `.res` と `.fcf` が同じ。`.lst` と画面は、コマンドラインと `Running N threads` の行（1 つの run あたり 6 行と 4 行）だけが違う |
| 今の版の `-t1`、`-t2`、`-t6`、`--gpu` 無し（2333601、2506278） | `.res` が同じ。`.lst` はその 6 行だけが違う。2333601 の `-t1` と `-t6` は `.fcf` の 16 行が違う（`--gpu` 無しの run の `-t` による最後の桁の動き。D-128。main の `-t1` と今の `-t1`、main の `-t6` と今の `-t6` は同じ） |

### 試験

- 新しい単体試験（`tests/unit`）: `test_cores_defer.py`（はじめの版は 19 件。仕事の順、カードを待たないサイクル、サイクルがエラーで止まるとき、仕事の例外、Ctrl-C、`name.fin`（`should_stop` の例外も）、最後のサイクル、`gpu._say` が先に仕事を回すこと、`State` が refinement に付いて行かないこと、`--gpu` の全体の run が引き渡し有りと無しで同じこと、サイクルの途中で倍精度に戻る run、`_occupancy_jacobian` が単位ベクトルの積と同じこと）、`test_cores_inverse.py`（逆行列の引き渡し）、`test_cores_threads.py`（`check_rows` の標本が `-t` によらず同じビット、カードの float の行の順、`FloatRange` と例外）。
- Mac: `tests/unit` と `tests/test_blas3_product.py` 一式 6105 通過、43 skip、失敗 0（最後のコード、9e89125 で）。
- Linux（写しは `~/claude/takanawa/.claude/worktrees/cores`、`flock -s`、6 プロセス）: `--gpu` 無しの既定 8763 通過、43 skip、2 xfail、失敗 0（10 分 38 秒、ほかの試験と並べた）。1 回目の試し（09680c1）では `tests/test_blas3_product.py` の `fo-scale` の 12 件が落ちた（その試験は smtbx 自身の class に差し替えるので `ensure_base` が無い）。`ensure_base` を持つ class にだけ呼ぶ直し（9e89125）で通る。`TAKANAWA_GPU=always` の既定 8762 通過、43 skip、2 xfail、失敗 1（8 分 49 秒）: `test_a_name_fin_made_during_the_run_stops_it_after_the_cycle` は、`x.fin` を**サイクル 2 の出力の中で**作る試験で、出力をカードの待ちの中で書くとき（`--gpu`）は、サイクルの終わりの `name.fin` の確かめが出力より先になり、1 サイクル遅れて止まる（3 サイクル）。利用者が作る `name.fin`（サイクルの途中のどこでも）は、確かめが同じ場所なので同じ。試験を、出力の引き渡し無しの形（元の試験）と、サイクルの途中で作る形（引き渡し有りと無しで同じ 2 サイクル）に分けた。slow（`-m slow`、6 プロセス）: 2003 件が終わり、失敗 0、error 0（通過 1968、skip 18、xfail 17）。残りの 4 件前後（CCDC の `ABIN` + 反転双晶と EXTI を shelxl の `-t1` と比べる試験。shelxl の 1 回が 55 分を超えても終わらなかった）は、打ち切った。1 回目の slow は /tmp（16 GB の tmpfs）が pytest の置き場 13 GB で埋まり `Disk quota exceeded` で落ちたので、終わった置き場（12-23〜25）を消して回し直した。

レビューの直し（2026-12-26）のあと:

- `test_cores_defer.py` に 8 件足した（直す前は 8 件とも落ちる）。途中のサイクル（2 と 4）で `check_rows` が `LostColumn` を出す run と、行のメモリが無くなりカードが積だけ作る run が、引き渡しの有無で同じ。和のあとの `LostColumn` のあとは、どのサイクルも次のサイクルが始まる前に書かれる。待たないサイクルの中で書いた出力の例外は `run` が出す。`State`・`Solved` の例外は表の警告。画面の「Mean shift/esd」の行は、時刻だけを消して比べる（前は行ごと落としていた）。
- Mac: `tests/unit` と `tests/test_blas3_product.py` 一式 6114 通過、43 skip、失敗 0。
- Linux（`flock -s`、`-n 3` を 2 本並べた）: `--gpu` 無しの既定 8772 通過、43 skip、2 xfail、失敗 0。`TAKANAWA_GPU=always` の既定は 1 回目に `test_without_gpu_…` が落ちた（同じプロセスで前に回った試験が残したスレッドを見る、試験の順による落ち方。main でも同じ順で落ちる）。試験の側を直して回し直し、8772 通過、43 skip、2 xfail、失敗 0。
- 打ち切った slow（CCDC の `ABIN` + 反転双晶と `EXTI` の 5 件）: 5 件を選んで回し、5 件とも通過（`-n 5`、ほかの試験と並べて 66 分。一番長いのは 2506278 の `ABIN` + 反転双晶の 66 分で、待っていたのは鍵でなく shelxl `-t1` の計算: サイクル 1 回に CPU 時間で約 1 分、準備の 40 サイクルと比べる 10 サイクル）。
- 時間（`--gpu`、`-t6`、`flock -x`、2 回ずつ）: 2530724 は 27.5 と 27.7 秒、2506278 は 5.53 と 5.51 秒（直す前 28.0 と 5.6 秒）。

## restraint と減衰をカードで足し、正規行列を毎サイクル CPU に戻さない（2026-12-27、ブランチ `feat/card-restraints`、issue #10）

`--gpu` の既定の道。カードが作った和 D（倍精度、上三角の帯）は host に戻さず、そこで正規行列に仕上げて、サイクルを解く。host に戻るのは対角、restraint が足す要素、逆行列。host の三角には**対角だけがある**。最後の su の行列（`for_final_su`）、線形制約（EADP など）、`--gpu` 無しは今までの道。

### 何をどこでするか

| host の仕事 | 今の場所（`gpu_matrix.py`、`native/matrix.cu`） |
|---|---|
| 和が有限か | `tk_d_finite`（有限でなければ D を戻して今までの道） |
| スケールの消去、対角、`require_identified` | `tk_d_reduce`。対角だけ戻す |
| restraint と減衰の行 | 行が足す要素（重なりを除いた場所）を host の三角に集め、host の `Rows.add_to` が塊ごとに同じ順で足し、書き戻して host はゼロに戻す。場所は行の形が変わるまで使い回す（host 8、カード 16 バイト／要素） |
| 原点固定の行 | `tk_d_rank1` |
| D-50 の投影 | 判定は対角で host と同じ関数。当たる行と列をカードで 0、対角を床に |
| DAMP、対角の検査、scale | 対角だけを host で（今までどおり） |
| float の行列、shift の残差 | `tk_d_float`、`tk_d_symv`（host と同じ順に足す）。掃き出しは `solve.cu` |
| 逆行列 | 今までどおり host へ戻る（`.lst` の表、shift/su、相関に要る） |

倍精度の積和は `__dmul_rn`・`__dadd_rn`・`__ddiv_rn`（PTX の `.rn` は FMA に縮まらない。倍精度の `+ * / sqrt` は IEEE の round-to-nearest-even: CUDA C++ Programming Guide 12.9 の「Double-Precision Floating-Point Functions」）、host は `-ffp-contract=off`。**x86_64 ではビットまで同じ**。Linux arm64 では scitbx の `add_equation` などが FMA になりうるので、末尾の桁が違うことがある（確かめていない）。

### 戻る道

- 掃き出しが正定値でない、残差が縮まない、`MAX_VIF` を超える、対角が正でない: D を戻して（`bring_back`）CPU の LAPACK。
- カードのメモリが足りない: 和の直後に `memory()` を見て、float の行列と 24p バイト、掃き出しの置き場、`HEADROOM`（256 MiB）が空いていなければ行列は置かない。restraint の場所は、取る前に空きを見る。投影の小さい置き場は、取れなかったことだけを見る。足りなければ D を戻して、**host の行列で `--gpu` の道を続ける**（警告は無い。以後のサイクルも同じ。`gpu.memory_needed` には足していない）。
- カードの失敗（`GpuError`）: 行列はカードと一緒に失われる。警告 1 行でカードを捨て、そのサイクルを CPU で作り直す（`CardLost`、1 サイクルに 1 回だけ）。解の途中の失敗でも、今までと違ってサイクルの作り直しになる。
- カードの各操作は、行列がまだある（和の番号が同じで、閉じられていない）ことを先に確かめる。

`matrix.ptx` はカードを開くスレッドが読む（`Device.load_kernels`。`solve.ptx` と同じ関数）。受け付けなければ行列は host の道。

### 確かめ

GTX 1080 Ti、`main`（a971b90）の `--gpu` と比べた。`.res`・`.lst`・`.fcf`・画面（時刻とメモリの行は揃える）、止まる入力も比べる。

- 入力は CCDC 2333601、2506278、2530724（`L.S. 10`）、収束しない大きい 2 件（`L.S. 3`。名前と値はここに書かない）、COD 86 件、CGLS・DAMP・SIMU・DELU・RIGU・ISOR・EXTI・SWAT の変種 20 件（双晶、HKLF 5、SADI、DFIX、EADP を含む）。
- `--gpu`、`TAKANAWA_GPU=always`、`always` でカードが解く次数の線を 2 に下げた回（小さい構造もカードの行列の道を通る。1022 サイクルで行列がカードに残った）、GPU 無し、の 4 通りで全部同じ（止まる入力は同じ所で止まる）。
- `--gpu` の回では、COD の 2 件（2023477、2312546）が 1 度だけ違った。片方の run がカードを、片方が CPU を選んだため（小さい構造の選び方は測った CPU の速さを使うので、混んだ機械では回ごとに変わる。`main` からの性質）。3 回やり直して全部同じ。
- `tests/unit`: Mac 6150 passed / 54 skipped、Linux は既定と `TAKANAWA_GPU=always` で 6176 passed / 14 skipped、失敗 0（`test_release_returns_the_memory_and_the_context` は、ほかのプロセスがカードを使っている間は落ちる）
- `tests/unit/test_gpu_matrix.py`: 偽のカードで、戻る道、各呼び出しの失敗、`Work` を取ったあとのメモリ不足、行列が消えた場合、SWAT・EXTI・BASF の作り直し、host の非対角を NaN にする番。実カードで 7 つのカーネルを host とビット比較（p = 1、127、128、129、257、1000）。
- Windows の実カードでは走らせていない。

### 時間とメモリ

`--gpu -t6`、`L.S. 10`、GTX 1080 Ti と Ryzen 5 3500、`flock -x` で 1 本ずつ、前（`main`）と後を交互に 3 回の中央値。主メモリは最大 RSS、VRAM は `nvidia-smi` の自分のプロセスの最大。

| 構造（パラメータ） | 時間 前 → 後 | VRAM 前 → 後 | 主メモリ 前 → 後 |
|---|---|---|---|
| 2333601（1529） | 3.00 → 2.86 s | 210 → 220 MiB | 349 → 348 MiB |
| 2506278（2442） | 5.69 → 5.34 s | 270 → 286 MiB | 476 → 488 MiB |
| 2530724（6611） | 28.63 → 26.58 s | 594 → 684 MiB | 1550 → 1548 MiB |

主メモリは変わらない（2506278 の差は回ごとの揺れの中: 前は 476〜491 MiB）。VRAM の増え分は float の行列（約 2p² バイト: p = 6611 で 85 MiB、25 000 で 1.17 GiB。D は 4p²）、24p バイト、restraint の要素（16 バイト／要素）。2530724 の約 −2 s は、D を戻して詰める、host での消去と行列への足し込み、float にして送り直す、の分がなくなったため。最初の試作は D-50 の投影を host でしていて、床の下の列がある 2530724 では毎サイクル行列が全部戻り、何も速くならなかった。

### 保つこと

- `build_up` のあとで host の行列の非対角を読む処理を足すと、黙ってゼロを読む。試験の NaN の番が落ちる。
- 消去、足し込み、原点の行、投影、float、残差は host と `matrix.cu` の 2 か所にある。片方を直したら両方直す（偽のカードの試験が落ちる）。

## 小さいカードと速い CPU（2026-12-27、0.5.0 の配布物、Windows 11）

RTX 30 世代の入門クラスのカード（メモリ 8 GB）と 24 コアの CPU。CCDC 2530724（6611 パラメータ）、`L.S. 10`、各 1 回（持ち主の測定）。

| | CPU | `--gpu` |
|---|---:|---:|
| 全体 | 50.5 秒 | 36.0 秒 |
| うち最小二乗 | 35.5 秒 | 25.3 秒 |

- 得は 1.4 倍。GTX 1080 Ti と 6 コアの Ryzen 5 3500 では 155 → 26 秒（6 倍）だった。CPU が速いほど、カードが小さいほど、得は小さい。
- 環境変数なしで、takanawa が自分でカードを選んだ。R1、wR2 は同じ。`.res` の違いは 3321 行のうち 16 行で、時刻のほかは最後の桁の 1。GPU の警告は無い。
