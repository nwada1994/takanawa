# Linux（x86_64・arm64）と Windows（x86_64）の実行ファイルを GitHub Actions で作る（issue takanawa_private#20、spec D-139）

2026-12-08。ブランチ `feat/ci-build`。製品のコード（`src/`）は変えていない。shelxl は使っていない。入力は git に入っている COD の CIF だけ（CCDC のデータは使っていない）。基準は「CI の中で、実行ファイルが env 版（Python から動かした takanawa）と、時刻とメモリの行を除いて同じ出力を出すこと」（D-125 と同じ）。

## 要約

- **3 つのランナーで、単体試験が通り、実行ファイルのフォルダができ、COD の 9 入力で env 版と同じ出力になった**（最後に通った run は `48029680399`）。作ったのは `.github/workflows/build.yml`（`workflow_dispatch` だけ）、`packaging/takanawa.spec` と `scripts/build_binary.sh` の直し、`packaging/readme/`（日本語の README.txt の元）、比べの道具 3 つ（`scripts/dev/`）。CI は全部で 6 回回した（上限 15）。
- **ランナー**: `ubuntu-22.04`（x86_64）、`ubuntu-22.04-arm`（arm64）、`windows-latest`（Windows Server 2025）。**`ubuntu-22.04-arm` は private のリポジトリでも使えた**（`ubuntu-24.04-arm` に替える必要は無かった）。どれも 2 vCPU。
- **glibc**: フォルダの中の ELF が要求する glibc は、**x86_64 も arm64 も 2.17**（conda-forge の部品の下限）。D-139 の「Ubuntu 26.04 で作った版は glibc 2.43 以上が要る」は誤りで、手元の 26.04 で作った Python 3.12 の版（takanawa_private#15 の tar.gz）も、同じ道具で調べると 2.17 だった。Ubuntu 22.04 のランナーで作る意味は、結果としては glibc の下限には無い（害も無い）。
- **Windows**: conda の env の作りが違う（拡張モジュールは `Lib/*.pyd`、libtbx の環境ファイルは `Library/share/cctbx/libtbx_env`）。spec をそれに合わせた。BLAS は **Intel MKL**（`environment.yml` が win-64 で選ぶもの）。**OpenBLAS（`libblas=*=*openblas`）に替えると、AMD EPYC 9V45（Zen 5）のランナーで numpy の行列積がアクセス違反で落ちる**（4 節）ので、MKL のままにした。
- **Mac の出力との比べ**: 3 つのランナーの env 版を、Mac の env 版と、同じ .ins・`-t1` で並べた（6 節）。**座標・U・占有率（.res の 6 桁）・su（.lst の 5 桁）・.fcf は 9 入力すべて同じで、R1・wR2・GooF も同じ**。違うのは .lst と標準出力の一部の行だけで、種類は D-128 が受け付けた符号付きの 0、収束後に名指す原子、周期の同じ点（`Highest peak` が x = 0 と 1）と、等距離の隣の原子の並び（.lst の結合表）。座標 0.001 Å、U 0.0005 Å² の目安には全く届かない（差は 0）。
- **ライセンス**（7 節）: Linux は x86_64 も arm64 も、takanawa_private#18 の一覧にあるもの（BSD・MIT・Boost・PSF・Apache-2.0・ICU、GCC Runtime Library Exception 付きの libgcc・libstdc++・libgfortran・libgomp）に、permissive な小さなもの（ncurses の X11、Tcl/Tk、SQLite の blessing、zlib、bzip2、0BSD の xz、libuuid の BSD-3、libX11 系の MIT）が足されるだけ。Python 3.14 なので libcrypt・libnsl は入らず、**LGPL-2.1 の libquadmath は x86_64 にだけ入る**（arm64 には無い）。**Windows に新しく出るのは、Intel MKL（Intel Simplified Software License、再配布には著作権表示と使用条件を付ける条件）、libiconv の DLL 2 つ（LGPL-2.1）、Microsoft の実行時ライブラリ（vc14_runtime・vcomp14・ucrt）**。GPL のものと出どころの不明なものは無い。
- **artifact の大きさ**: Linux x86_64 約 122 MB（tar.gz、展開で 328 MB）、Linux arm64 約 113 MB（314 MB）、Windows 約 258 MB（zip、展開で 713 MB。MKL が大きい）。3 つで約 493 MB で、Free の private の置き場（500 MB）にほぼ入り切る。保持は既定 7 日で、**同じ run の artifact を消すまで、次の build は置けなくなる**恐れがある（8 節）。

## 1. workflow（`.github/workflows/build.yml`）

起こし方は `workflow_dispatch` だけ（入力 `retention_days`、既定 7）。workflow のファイルが既定のブランチ（main）にあって初めて `env/bin/gh workflow run build.yml` で起こせる。main に入れる前は、試しの間だけ `on: push: branches: [ci-build-try]` を足し、`git push -f origin HEAD:ci-build-try` で起こした（試しの run は artifact の保持を 1 日にした）。**このトリガーと、リモートの `ci-build-try`（と `ci-build-stress`）は作業の終わりに消した**。

matrix は `ubuntu-22.04`（linux_x86_64）、`ubuntu-22.04-arm`（linux_arm64）、`windows-latest`（windows_x86_64）。シェルは `bash -el {0}`（tests.yml と同じ。Windows では Git Bash で、setup-micromamba が env を有効にする）。

| 手順 | 中身 |
|---|---|
| env | `mamba-org/setup-micromamba@v3` で `environment.yml` から（tests.yml は `cache-environment: true`。build.yml は §11 のとおり環境をキャッシュしない） |
| 単体試験 | `python -m pytest -q`（4000 本ほど。CCDC のデータや shelxl の要る試験は飛ぶ） |
| フォルダ | `PYTHON=python scripts/build_binary.sh`（PyInstaller。README.txt を中に入れる） |
| glibc（Linux） | `scripts/dev/glibc_floor.py`（フォルダの中の ELF が要求する `GLIBC_x.y` の最高）と、そのファイルの `objdump -p` |
| 比べ | `scripts/dev/compare_binary.py <exe> --list scripts/dev/ci_inputs.txt`（9 入力を env 版と実行ファイルで回して、標準出力・.res・.lst・.fcf を比べる。違いがあればジョブは失敗）。続けて `-t2` で 2023082 だけをもう一度（反射 × パラメータ ≥ 30 万、ブロック 2 つ以上、W = 2 で、Linux では反射のブロックの fork の経路に入る条件を満たす。Windows は直列のまま） |
| ライセンス | `scripts/dev/bundle_licenses.py`（フォルダの中の共有ライブラリ・DLL ごとの conda のパッケージと、そのパッケージが言うライセンス） |
| 圧縮 | `takanawa_<platform>-<YYYYMMDD>.tar.gz`（Linux。`tar` で権限が残る）、`.zip`（Windows。`shutil.make_archive`） |
| artifact | `takanawa_<platform>-<YYYYMMDD>`（上の圧縮ファイルが入った zip）、`results-<platform>`（env 版の .ins・.res・.lst・.fcf と標準出力。約 0.5 MB、Mac との比べ用）、`licenses-<platform>`（ライセンスの一覧） |

- **実行ファイルは env を隠して回す**: CI では env が有効（Windows は `Library\bin` が PATH に入っている）なので、フォルダに無い DLL が env から見つかって気づかない恐れがある。`compare_binary.py` は実行ファイルを、PATH をシステムのフォルダだけにし、`PYTHON*`・`CONDA*` などの変数を外して動かす。MKL の DLL（`mkl_rt` を解決できないという PyInstaller の警告が出る）も、この形で通った。
- 実行ファイルの入力は、どの OS でも LF で書く（同じ CIF から、どこでも同じ .ins）。
- **所要時間**（最後の run `48029680399` の 1 ジョブ）: linux_x86_64 5.1 分、linux_arm64 5.3 分、windows_x86_64 9.0 分。内訳（Linux x86_64 / arm64 / Windows）: env の作り 16 / 12 / 78 秒、単体試験 181 / 196 / 270 秒（4091・4091・3994 本が通る）、PyInstaller 27 / 27 / 43 秒、実行ファイルの比べ（9 入力 + `-t2` の 1 回、env 版との両方を回す）50 / 52 / 79 秒、圧縮 14 / 10 / 39 秒。3 つの job は並んで走るので、workflow 全体は約 9 分。
- **artifact を `gh run download` で取る**: `archive: false`（zip にしない。名前がファイル名になる）で置くと、gh 2.106.1 は `error extracting zip archive: zip: not a valid zip file` で取れない（`gh api repos/<owner>/<repo>/actions/artifacts/<id>/zip > file` なら生のファイルが取れる）。そこで zip の中に tar.gz / zip を入れる形（`compression-level: 0`。二重に圧縮しない）にした。`gh run download <run id> -n takanawa_linux_arm64-20261208` で `.tar.gz` が出る。この回線では 1 MB/s ほどで、100 MB で 2 分かかる。

CI の run（全部で 6 回。上限は 15）:

| 番号 | run id | 中身 | 結果 |
|---|---|---|---|
| 1 | `48021424816` | 初めの形（artifact は置かない） | 3 つとも成功（`compare_binary.py` は 8 入力） |
| 2 | `48023362653` | 実行ファイルを env 無しの環境で回す、9 入力、artifact を置く | 3 つとも成功 |
| 3 | `48025579335` | Windows だけ OpenBLAS（実験） | 成功（zip 60 MB） |
| 4 | `48027589752` | Windows に OpenBLAS | **Windows の単体試験が SIGSEGV**、Linux 2 つは成功 |
| — | `48028952578` | OpenBLAS と MKL の `test_blas3_product.py` を 6 回ずつ（一時の `stress.yml`） | OpenBLAS は EPYC 9V45 で落ちる、MKL は通る（4 節） |
| 5 | `48029680399` | **最後の形**（Windows は MKL、`-t2` の比べを足した。push のトリガーを消す前の同じ内容） | **3 つとも成功** |

最後の形の `build.yml`（push のトリガーを消したもの）は、run 5 のファイルから `on:` の `push:` の 2 行と、保持日数の式（`inputs.retention_days || '1'` を `|| '7'` に）だけが違う。

## 2. COD の入力（`scripts/dev/ci_inputs.txt`）

9 件。どれも Mac で 1 件 1〜5 秒（`-t1`、env 版）。ACTA は `compare_binary.py` が外す。ABIN は CIF の `_shelx_fab_file` から .fab も書く（compare_binary.py に足した）。`CIF@LINE` の形で、HKLF の前に命令を 1 行足せる（TWST は COD に無いので、これで入れた）。

| COD | 反射 | パラメータ | 中身 |
|---|---|---|---|
| 1569852 | 4169 | 339 | HKLF 4、DFIX・DANG の restraint（7 本）、AFIX 13・23・43 |
| 2243994 | 3777 | 268 | HKLF 4、Pna2₁（極性。Flack x）、AFIX 13・23 |
| 2023248 | 3813 | 226 | ABIN（.fab 付き）、`L.S. 5 0 26`（nextra）、AFIX |
| 2023184 | 1953 | 167 | HKLF 4 の TWIN と BASF、DFIX |
| 2023221 | 1600 | 59 | HKLF 4、EXTI、AFIX 137・43 |
| 2023478 | 2179 | 117 | HKLF 5（2 領域、BASF）、EXTI |
| 2023092 | 3235 | 54 | HKLF 5（3 領域、BASF 2 つ）、DFIX |
| 2023216@TWST 2 | 3597 | 102 | HKLF 5（2 領域）に `TWST 2` を足したもの |
| 2023082 | 7772 | 571 | HKLF 4、パラメータが 400 以上（su の逆行列を scipy の LAPACK で作る経路。実行ファイルの中の scipy を通す）、DFIX、AFIX 13・23・43・137 |

指示は 6〜8 件だったが、2023082 だけは実行ファイルの中の scipy（`scipy.linalg` の LAPACK）を通すために足した（ほかの 8 件は P ≤ 339 で、その経路に入らない）。HFIX は、COD の .res では AFIX に展開済みなので入っていない。HKLF 4 + TWIN の COD（2023004）は「中心対称の TWIN は未確認」で止まるので使わなかった。

## 3. Windows の conda の env と spec の直し

Windows の `cctbx-base`（win-64、2026.9）の中身を、conda-forge のパッケージ（`cctbx-base-2026.9-py314hd0a8dbe_0.conda`）の一覧で調べた。Mac・Linux との違い:

| | Mac・Linux | Windows |
|---|---|---|
| cctbx の拡張モジュール | `lib/python3.14/lib-dynload/*_ext*.so` | `Lib/*_ext*.pyd`（`Lib` は `sys.path` に入っている。162 個。takanawa が使う 79 個の名前は Mac と同じ） |
| 拡張が使う DLL | `lib/*.so` | `Library/bin/*.dll`（PyInstaller は PATH から探す。CI では env が有効なので見つかる） |
| libtbx の環境ファイル | `share/cctbx/libtbx_env` | `Library/share/cctbx/libtbx_env`（`libtbx.env_config.get_installed_path` が win32 で `sys.prefix\Library\share\cctbx` を見る） |
| `platform.machine()` | `arm64`・`x86_64`・`aarch64` | `AMD64` |
| BLAS | Mac・Linux は OpenBLAS | **Intel MKL**（`libblas 3.11.0 12_*_mkl`。numpy・scipy と cctbx が使う） |
| readline | 入る（GPL なので spec で外す） | 無い |

spec の直し（`packaging/takanawa.spec`）: 4 つの組（Darwin arm64、Linux x86_64、Linux aarch64、Windows AMD64）でフォルダ名を決める（`takanawa_applesilicon`・`takanawa_linux_x86_64`・`takanawa_linux_arm64`・`takanawa_windows_x86_64`。前の 2 つは変えない）。拡張モジュールの場所と、libtbx_env を置く場所（`Library/share/cctbx`）を OS で変える。拡張が 1 つも見つからなければ assert で止める。`target_arch` は Mac だけ。実行ファイルは `takanawa.exe`。

`scripts/build_binary.sh`: Mac・Linux・Windows（Git Bash。`MINGW*`）で動く。`PYTHON=python scripts/build_binary.sh` で env の python を選べる（既定は `./env/bin/python` で、Mac での使い方は変わらない。`python -m PyInstaller` で呼ぶ）。README.txt の元（`packaging/readme/`）の `@FOLDER@`・`@BUILD_DATE@`・`@COMMIT@`・`@PYTHON@`・`@GLIBC@` を埋めてフォルダに写す（Windows は CRLF）。Linux では `@GLIBC@` を `glibc_floor.py` で作る。Mac でこの script が `bin/takanawa_applesilicon/`（203 MB、約 35 秒）を前と同じに作ることを確かめた。

PyInstaller の警告（Windows）: `Conda distribution '__win', dependency of 'numpy', was not found`、`Hidden import "scipy.special._cdflib" not found!`（Linux も同じ）、`could not resolve 'mkl_rt.dll'`（`libblas.dll`・`liblapack.dll`・`libcblas.dll` が依存する汎用の名前）、`impi.dll`・`msmpi.dll`（MKL の MPI 用の DLL）。どれも実行ファイルの動作には影響しなかった（env を隠した状態でも 9 入力が通った）。numpy の PyInstaller の hook が MKL の DLL を 26 個（`mkl_core`・`mkl_def`・`mkl_avx2`・`mkl_avx512`・`mkl_avx10`・`mkl_vml_*`、使わない `mkl_blacs_*`・`mkl_scalapack_*`・`mkl_cdft_core` も）フォルダに入れる。使わないものを外せば小さくなるが、今はしていない。

## 4. Windows の BLAS: MKL と OpenBLAS

`environment.yml` が win-64 で選ぶ BLAS は MKL。Mac・Linux は OpenBLAS で、MKL だと (a) フォルダが 713 MB（zip で 258 MB）になる、(b) Intel Simplified Software License の部品が入る、(c) libiconv（LGPL-2.1）が入る（7 節）、(d) `-t` が BLAS のスレッド数に効くか（takanawa は `OPENBLAS_NUM_THREADS` を設定する）は確かめていない。

そこで `create-args: libblas=*=*openblas` を足した Windows の job を試した（run `48025579335`、`48027589752`）。

| | MKL（run 1、2、5） | OpenBLAS（run 3） |
|---|---|---|
| フォルダ / zip | 713 MB / 258 MB | **140 MB / 60 MB** |
| バイナリ | 340 個、36 パッケージ | 291 個、28 パッケージ |
| Intel の license、libiconv、tbb・hwloc・OpenMP の DLL | 入る | 入らない（Microsoft の DLL のほかは BSD・MIT・Boost・PSF・Apache・zlib 系だけ） |
| Mac との比べ（9 入力、6 節） | 座標・U・su・R1・wR2・GooF が同じ。.lst と標準出力の違いは 1569852 の周期の点 1 行 | 同じ。違いは 1569852 が 0 行（Mac と同じ OpenBLAS） |
| 単体試験（run 3） | 通った | 通った |

**ところが run 4（同じ設定）で、単体試験が `Windows fatal exception: access violation` で落ちた**（`tests/test_blas3_product.py` の `normal_eqns.py:285` の `normal += design.T @ design`。pytest ごと SIGSEGV）。run 3 は通っていたので、使われた CPU を調べるために一時の workflow（`stress.yml`、`ci-build-stress` ブランチ。消した）で、`tests/test_blas3_product.py`（25 本、MKL で 9〜15 秒）を Windows のランナーで 6 回ずつ回した:

| 構成（job 2 つずつ。1 つの job は 6 回回した） | AMD EPYC 9V45（Zen 5）のランナー | AMD EPYC 7763（Zen 3）のランナー |
|---|---|---|
| MKL | 6 回とも通った | 6 回とも通った |
| OpenBLAS | **2 つの job とも、1 回目で SIGSEGV** | （引かなかった。run 3 は通った） |
| OpenBLAS + `OPENBLAS_CORETYPE=Haswell` | **SIGSEGV**（カーネルを指定しても直らない） | 6 回とも通った |

つまり、**conda-forge の libopenblas 0.3.34（pthreads、win-64）は、Zen 5 の EPYC 9V45 で、numpy の `A.T @ A`（2048 行 × P の設計行列）がアクセス違反になる**。MKL は同じ CPU で通る。原因は追っていない（仮説 1: Zen 5 の検出と OpenBLAS のカーネル。`OPENBLAS_CORETYPE=Haswell` で直らなかったので外れ。仮説 2 は試していない）。ランナーの CPU は選べないので、**OpenBLAS の Windows の実行ファイルは配れない**（利用者の Zen 5 の機械で落ちる恐れ）。**MKL のままにした**。MKL にするとライセンスの扱いが要る（7 節、持ち主の判断）。

## 5. Linux: glibc の版

`scripts/dev/glibc_floor.py` は、フォルダの中の全部の ELF ファイルに入っている `GLIBC_x.y` の名前の最高を取る（ELF の version-needed の表にある、使っている glibc の関数の版。バイト列として読むので objdump は要らない）。CI では `objdump -p` でも同じファイルを確かめている。

| フォルダ | ELF | 要求する glibc の最高 |
|---|---|---|
| Linux x86_64（CI、ubuntu-22.04、Python 3.14） | 304 | **2.17**（`libtinfo`・`libstdc++`・`libssl`・`libpython3.14`・`libgfortran` など、conda-forge の部品） |
| Linux arm64（CI、ubuntu-22.04-arm、Python 3.14） | 300 | **2.17** |
| 手元の Ubuntu 26.04 で作った x86_64（takanawa_private#15 の tar.gz、Python 3.12） | 302 | **2.17**（同じ道具で調べ直した） |

下限を決めているのは conda-forge の部品（glibc 2.17 の sysroot で作られている）で、作る機械の glibc ではない。PyInstaller の起動部（`takanawa`）は 2.7 まで、libstdc++ はフォルダの中のもの（GLIBCXX 3.4.36）が使われる。**古い glibc の Linux（CentOS 7 など）で実際に動かしてはいない**（静的に調べただけ）。README.txt の glibc の行は、この値をビルドのときに埋める。

## 6. Mac の出力との比べ

CI の 3 つのランナーの env 版が出した結果（`results-<platform>`）を `gh run download` で取り、Mac（Apple Silicon、env 版、同じコミット、同じ .ins、`-t1`）の結果と `scripts/dev/compare_platforms.py` で並べた。列: 座標の最大の差（.res の分率の差を最小の像に直し、格子で Å に直す）、U の最大の差（.res の Uij・Uiso）、占有率の列、su の最大の差（.lst の最後の `ATOM` の表の su の行。座標は分率に格子の辺を掛けて Å、U は Å²）、R1・wR2・GooF（標準出力の最後の行。同じなら `=`）、違う行の数（.res + .lst + .fcf + 標準出力。時刻・メモリの行と改行は数えない）、.lst・.fcf・標準出力の違う行の種類（`sign0` 符号付きの 0、`order` 同じ語と数が別の順、`text` 別の語、`many` 数が最後の桁の 10 以上違う）。

### Linux x86_64（ubuntu-22.04、OpenBLAS）と Mac

| input | atoms | xyz max (A) | U max (A^2) | sof max | su xyz max (A) | su U max (A^2) | R1 | wR2 | GooF | lines res+lst+fcf+stdout | kinds of the .lst, .fcf and stdout lines |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1569852 | 62 | 0 | 0 | 0 | 0 | 0 | = | = | = | 0+1+0+1 | 2 many |
| 2023082 | 108 | 0 | 0 | 0 | 0 | 0 | = | = | = | 0+0+0+0 | - |
| 2023092 | 10 | 0 | 0 | 0 | 0 | 0 | = | = | = | 0+16+0+0 | 12 order,4 text |
| 2023184 | 23 | 0 | 0 | 0 | 0 | 0 | = | = | = | 0+21+0+11 | 14 sign0,2 order,16 text |
| 2023216+TWST_2 | 18 | 0 | 0 | 0 | 0 | 0 | = | = | = | 0+0+0+0 | - |
| 2023221 | 13 | 0 | 0 | 0 | 0 | 0 | = | = | = | 0+9+0+1 | 2 order,8 text |
| 2023248 | 40 | 0 | 0 | 0 | 0 | 0 | = | = | = | 0+0+0+0 | - |
| 2023478 | 21 | 0 | 0 | 0 | 0 | 0 | = | = | = | 0+0+0+0 | - |
| 2243994 | 55 | 0 | 0 | 0 | 0 | 0 | = | = | = | 0+0+0+0 | - |

### Linux arm64（ubuntu-22.04-arm、OpenBLAS）と Mac

| input | atoms | xyz max (A) | U max (A^2) | sof max | su xyz max (A) | su U max (A^2) | R1 | wR2 | GooF | lines res+lst+fcf+stdout | kinds of the .lst, .fcf and stdout lines |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1569852 | 62 | 0 | 0 | 0 | 0 | 0 | = | = | = | 0+0+0+0 | - |
| 2023082 | 108 | 0 | 0 | 0 | 0 | 0 | = | = | = | 0+0+0+0 | - |
| 2023092 | 10 | 0 | 0 | 0 | 0 | 0 | = | = | = | 1+17+0+0 | 1 sign0,12 order,4 text |
| 2023184 | 23 | 0 | 0 | 0 | 0 | 0 | = | = | = | 0+12+0+8 | 4 sign0,16 text |
| 2023216+TWST_2 | 18 | 0 | 0 | 0 | 0 | 0 | = | = | = | 0+0+0+0 | - |
| 2023221 | 13 | 0 | 0 | 0 | 0 | 0 | = | = | = | 0+0+0+0 | - |
| 2023248 | 40 | 0 | 0 | 0 | 0 | 0 | = | = | = | 0+0+0+0 | - |
| 2023478 | 21 | 0 | 0 | 0 | 0 | 0 | = | = | = | 0+0+0+0 | - |
| 2243994 | 55 | 0 | 0 | 0 | 0 | 0 | = | = | = | 0+0+0+0 | - |

### Windows x86_64（windows-latest、MKL）と Mac

| input | atoms | xyz max (A) | U max (A^2) | sof max | su xyz max (A) | su U max (A^2) | R1 | wR2 | GooF | lines res+lst+fcf+stdout | kinds of the .lst, .fcf and stdout lines |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1569852 | 62 | 0 | 0 | 0 | 0 | 0 | = | = | = | 0+0+0+0 | - |
| 2023082 | 108 | 0 | 0 | 0 | 0 | 0 | = | = | = | 0+0+0+0 | - |
| 2023092 | 10 | 0 | 0 | 0 | 0 | 0 | = | = | = | 0+16+0+0 | 12 order,4 text |
| 2023184 | 23 | 0 | 0 | 0 | 0 | 0 | = | = | = | 0+18+0+21 | 12 sign0,27 text |
| 2023216+TWST_2 | 18 | 0 | 0 | 0 | 0 | 0 | = | = | = | 0+0+0+0 | - |
| 2023221 | 13 | 0 | 0 | 0 | 0 | 0 | = | = | = | 0+10+0+2 | 2 sign0,2 order,8 text |
| 2023248 | 40 | 0 | 0 | 0 | 0 | 0 | = | = | = | 0+0+0+0 | - |
| 2023478 | 21 | 0 | 0 | 0 | 0 | 0 | = | = | = | 0+0+0+0 | - |
| 2243994 | 55 | 0 | 0 | 0 | 0 | 0 | = | = | = | 0+0+0+0 | - |

（参考: Windows を OpenBLAS にした run 3 と Mac。4 節の理由で配らない構成。）

| input | atoms | xyz max (A) | U max (A^2) | sof max | su xyz max (A) | su U max (A^2) | R1 | wR2 | GooF | lines res+lst+fcf+stdout | kinds of the .lst, .fcf and stdout lines |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1569852 | 62 | 0 | 0 | 0 | 0 | 0 | = | = | = | 0+0+0+0 | - |
| 2023082 | 108 | 0 | 0 | 0 | 0 | 0 | = | = | = | 0+0+0+0 | - |
| 2023092 | 10 | 0 | 0 | 0 | 0 | 0 | = | = | = | 0+16+0+0 | 12 order,4 text |
| 2023184 | 23 | 0 | 0 | 0 | 0 | 0 | = | = | = | 0+21+0+16 | 14 sign0,23 text |
| 2023216+TWST_2 | 18 | 0 | 0 | 0 | 0 | 0 | = | = | = | 0+0+0+0 | - |
| 2023221 | 13 | 0 | 0 | 0 | 0 | 0 | = | = | = | 0+10+0+2 | 2 sign0,2 order,8 text |
| 2023248 | 40 | 0 | 0 | 0 | 0 | 0 | = | = | = | 0+0+0+0 | - |
| 2023478 | 21 | 0 | 0 | 0 | 0 | 0 | = | = | = | 0+0+0+0 | - |
| 2243994 | 55 | 0 | 0 | 0 | 0 | 0 | = | = | = | 0+0+0+0 | - |

**まとめ**

- 座標・U・占有率・su・.fcf は、9 入力 × 3 つのランナーで、**Mac と同じ**（`.res` の 6 桁、`.lst` の 5 桁、`.fcf` の 2 桁のどれでも差が 0）。つまり座標の差は分率で 1×10⁻⁶ 未満（格子の辺が 20 Å でも 0.00002 Å 未満）、U の差は 1×10⁻⁵ Å² 未満。R1・wR2・GooF も同じ。目安（座標 0.001 Å、U 0.0005 Å²）を超えるものも、どちらかだけが止まる入力も無い。
- 違う行は .lst と標準出力にだけあり、全部 D-128 などで受け付けた種類:
  - **符号付きの 0**（`sign0`）: サイクルの表の OSF・BASF の `shift/esd`（`-0.000` と `0.000`）、`Mean shift/esd`・`Max. dU`、.res と .lst の Q ピークの座標（`-0.0000`）。2023184（`L.S. 24` で 24 サイクル回し、最小点に着いたあと値が 0 の揺れの中）に集中する。
  - **収束後に名指す原子**（`text`）: 同じ 2023184 の `Max. shift = 0.000 A for H3N` と `H2N` のような、値が 0.000 のときの名前。
  - **周期の同じ点**（`many`）: 1569852 の `Highest peak 0.82 at 0.0000 1.0000 0.0000 [0.00 A from NI1]` が x = 0 と 1 の違い（Linux x86_64 と、run 2 の Windows）。
  - **等距離の隣の原子の並び**（`order`）: 2023092・2023221 の .lst の結合表（`Ni2 - O4 O4_$2 ...` と `O4_$2 O4`）。距離が同じ（結晶の対称で等価）な隣の原子の順で、`** Warning: connectivity equal-distance order not verified **`（takanawa が名指している警告）の対象。
- ランナーごとの違い: Linux arm64 は Mac に一番近い（違う入力は 2023092 と 2023184 の 2 つだけ）。Windows（MKL）は 2023092・2023184・2023221 の 3 つ、Linux x86_64 は 1569852 を加えた 4 つ。Windows を OpenBLAS にした run 3 では 1569852 の違いが無く（Mac と同じ OpenBLAS）、MKL の Windows でも run 5 では 1569852 の違いは 0 行で、run 2 では 1 行（周期の点）だった。**同じ構成でも、ランナーの CPU（AMD EPYC 7763 と 9V45）で違い方が少し変わる**。どれも .res・.fcf には出ない。
- **異常は無かった**ので、原因は追っていない。

## 7. 実行ファイルに入るライセンス

`scripts/dev/bundle_licenses.py` が、フォルダの中の共有ライブラリ・DLL・拡張モジュールを、env の `conda-meta/*.json` の `files` で conda のパッケージに引き、パッケージが言うライセンス（`license`）を並べる。一覧の全体は CI の `licenses-<platform>` に置く（ファイル名までの完全な表）。ここには、takanawa_private#18 の一覧（BSD・MIT・Boost・PSF・Apache-2.0・ICU、GCC Runtime Library Exception 付きの libgcc・libstdc++・libgfortran・libgomp、LGPL-2.1 の libquadmath、Linux の libcrypt・libnsl）に無いものを書く。

### Linux（x86_64 308 個・32 パッケージ、arm64 305 個・31 パッケージ。ほぼ同じ構成）

- **LGPL の部品**: x86_64 には **libquadmath**（`libquadmath.so.0.0.0`。`libgcc` のパッケージ。LGPL-2.1。takanawa_private#18 にある）が入る。**arm64 には無い**（`libgcc` のパッケージが aarch64 では libquadmath を持たない）。libcrypt・libnsl（takanawa_private#18 にある）は x86_64 にも入っていない（`crypt`・`nis` の module が Python 3.13 で消えたため）。手元の Python 3.12 の env で作った前の x86_64 の版（takanawa_private#15）には、libquadmath・libcrypt・libnsl が入っていた。
- takanawa_private#18 に無いもの（どれも permissive）: ncurses（`libtinfo`・`libncursesw` など。`X11 AND BSD-3-Clause`）、Tcl/Tk（`libtcl8.6`・`libtk8.6`。TCL）、SQLite（`libsqlite3`。blessing = public domain）、zlib（Zlib）、bzip2（bzip2-1.0.6）、xz（`liblzma`。0BSD）、libuuid（BSD-3-Clause）、libffi・libexpat・libyaml（MIT）、libX11・libXau・libXdmcp（MIT。tkinter を外したのに Tcl/Tk の `libtk` が付いてくる）。
- `cctbx-base` の license の欄は LGPL-2.0・2.1・3.0 を含むが、これは cctbx-base が持つ部品全体（ANN・CMA-ES・CCP4 の MTZ・wx）で、フォルダに入っている cctbx の共有ライブラリ（`libcctbx`・`libscitbx_*`・`libsmtbx_*`・`libxcif`・`libspotfinder`・`lib*_ext` など）にそれは無い（spec の excludes が外している）。
- 出どころの分からないファイルは無い（`takanawa` 自身のほかは全部 conda のパッケージに引けた）。

### Windows x86_64（340 個、36 パッケージ）

- **Intel oneMKL**（`mkl` 2026.2.1、26 個の DLL: `mkl_core`・`mkl_def`・`mkl_avx2`・`mkl_avx512`・`mkl_avx10`・`mkl_vml_*`・`mkl_rt`・`mkl_blacs_*`・`mkl_scalapack_*` など）。ライセンスは **Intel Simplified Software License（2022 年 10 月版）**。バイナリのまま再配布してよいが、条件が 3 つある: (1) 配布物と文書に Intel の著作権表示とこの使用条件を付ける、(2) Intel の名前を宣伝に使わない、(3) 逆アセンブル・改変をしない。**BSD などの permissive ではないが、copyleft でもなく、出どころも分かっている**。(1) のために、フォルダに conda パッケージの `info/licenses/mkl/info/licenses/license.txt` を入れる必要がある（今は README.txt に条件を書いただけ。takanawa_private#18 の THIRD_PARTY_LICENSES で入れる）。
- **libiconv**（`charset.dll`・`iconv.dll`）: **LGPL-2.1-only**。libxml2 が使う。別の DLL なので入れ替えられる（takanawa_private#18 の libquadmath と同じ扱い）。**（2026-12-22 に抜いた。13 節）**
- **Microsoft の実行時**: `vc14_runtime` の 11 個（`vcruntime140.dll`・`vcruntime140_1.dll`・`msvcp140*.dll`・`concrt140.dll`・`vccorlib140.dll`・`vcamp140.dll` など）、`vcomp14` の `vcomp140.dll`、`ucrt` の 46 個（`ucrtbase.dll` と `api-ms-win-*.dll`）。conda-forge のパッケージのライセンスは `LicenseRef-MicrosoftVisualCpp2015-2022Runtime`・`LicenseRef-MicrosoftWindowsSDK10`。**パッケージに付いている文は「MICROSOFT SOFTWARE LICENSE TERMS — MICROSOFT VISUAL C++ 2015 - 2022 RUNTIME」で、「share, publish, rent or lease the software; or provide the software as a stand-alone offering or combined with any of your applications for others to use」を禁じている**（これは再配布用インストーラ vc_redist の使用許諾）。アプリと一緒に置く形（app-local）で配ってよいとされるのは、Visual Studio の使用許諾の「Distributable Code」（REDIST.TXT に載る vcruntime140・msvcp140・vcomp140・concrt140 など）と Windows SDK の再配布用のファイル（UCRT）の側の根拠によるもので、conda のパッケージの文だけでは言えない。Python 本体の配布物も同じ DLL を同じ形で入れている。**使ってよいかは持ち主の判断**（DLL を外して、利用者に Visual C++ 再配布可能パッケージを入れてもらう手もある。ucrt は Windows 10 以降の OS に入っている）。
- そのほか permissive: tbb（Apache-2.0）、tcm（Apache-2.0 WITH LLVM-exception）、libhwloc（BSD-3-Clause）、llvm-openmp の `libomp.dll`・`libiomp5md.dll`（Apache-2.0 WITH LLVM-exception）、libwinpthread（MIT）、pywin32（PSF-2.0）、tk（TCL）、sqlite（blessing）、zlib・bzip2・xz・zstd・openssl・icu（Apache-2.0・BSD・MIT・0BSD）。
- GPL のもの・出どころの分からないものは無い（`takanawa.exe` のほかは全部 conda のパッケージに引けた）。

### Mac（参考。今の spec の記述と同じ）

libquadmath（LGPL-2.1。`libgcc` のパッケージ）が入る。

## 8. 作ってわかったこと（記録）

- **artifact の置き場**: Free の private は 500 MB。MKL の Windows の zip（258 MB）と Linux の 2 つ（122 + 113 MB）で約 493 MB。保持を 1 日にした試しの間は、run ごとに `gh api -X DELETE repos/<owner>/<repo>/actions/artifacts/<id>` で消した。保持 7 日で build を何回も起こすと、置き場が足りなくなる恐れがある（artifact を取ったあとで消す）。OpenBLAS にすると Windows が 60 MB になって楽になる（4 節の理由で今は使えない）。
- **runner のログ**: run が終わる前は `gh run view --log` が使えない。終わった job なら `gh api repos/<owner>/<repo>/actions/jobs/<id>/logs` で読める（`--allow-escape-sequences` が要る）。
- **compare_binary.py の直し**: `Total elapsed time:` の行は右揃えで、時間の桁数が違うと空白の数が変わる。今までは数だけを置き換えていたので、10 秒を超える/超えない所で「違い」になる恐れがあった（Mac で `-t2` の実行ファイルの初回の 36 秒で見つかった）。空白ごと置き換えるようにした。
- **ランナーの CPU は選べない**: Windows は AMD EPYC 7763（Zen 3）と 9V45（Zen 5）が出た。CPU 依存の不具合（4 節の OpenBLAS）は、同じ設定の run が通ったり落ちたりする形で出る。
- **PyInstaller の警告**: 3 節。
- **`ubuntu-22.04-arm`**: kernel 6.8（azure）、aarch64、2 vCPU、ジョブは割り当てられるまで数秒だった。Python 3.14.10（conda-forge）、cctbx-base 2026.9 の linux-aarch64 の build が `environment.yml` のままで入る。
- **実行ファイルの `-t`**: 2023082 の `-t2` は、env 版と実行ファイルで同じ出力になった（Linux では fork の条件を満たす入力。fork に入ったことそのものは、出力からは確かめていない）。Windows は直列（D-128）。MKL で `-t` が BLAS のスレッド数に効くかは確かめていない。

## 9. 持ち主の判断が要ること、spec に書くこと

- **Windows の BLAS**（4・7 節）: MKL のまま配るか（フォルダに Intel の license.txt を入れる。258 MB）、OpenBLAS の不具合（EPYC 9V45）の原因を調べて OpenBLAS にするか（60 MB、ライセンスが綺麗）。
- **Microsoft の実行時 DLL を入れてよいか**（7 節）。
- **D-139 の glibc の記述**を、2.17（conda-forge の部品の下限。作る機械の glibc ではない）に直す。
- 配る zip・tar.gz に入る README.txt は `packaging/readme/` の日本語。Windows 版を人に試してもらう結果は takanawa_private#20 に書き足す。

## 10. 直し（ブランチ `fix/ci-build-review`、レビューのあと）

### 決まったこと

- **Windows の BLAS は Intel MKL のまま**（4 節。OpenBLAS は AMD EPYC 9V45 で numpy の行列積が落ちる）。
- **Intel MKL、libiconv、Microsoft の実行時の DLL は、今はフォルダに入れたままにする。** 入れてよいかの最終の判断は公開のとき（takanawa_private#18）。（この決まりは 2026-12-08 のもの。libiconv は 2026-12-22 に持ち主が抜いてよいと言い、抜いた。13 節）
- **今から人に渡すので、使用条件の文を実行ファイルのフォルダの `licenses/` に入れる**。文は `packaging/licenses/` に、conda のパッケージから取って git に置いた（ビルドのたびに env から探さない）。どのパッケージ・どの版から取ったか、sha256 は `packaging/licenses/README.md`（英語）に書いた。`scripts/build_binary.sh` が OS ごとのフォルダを `licenses/` に写す。
  - Windows: Intel MKL 2026.2.1 の `license.txt`（Intel Simplified Software License）と `tpp.txt`（その license が指す第三者の注記）。libiconv 1.18 の `COPYING.LIB`（LGPL-2.1。`charset.dll`・`iconv.dll`。2026-12-22 に Windows のフォルダから libiconv を抜いたあとも、このファイルは `packaging/licenses/windows_x86_64/` に残してある。どのフォルダの NOTICE も使っていない）。
  - Mac と Linux x86_64: libquadmath の LGPL-2.1 の文（`COPYING.LIB`。libiconv の文を使う）と、GCC Runtime Library Exception 3.1 の文（`RUNTIME.LIBRARY.EXCEPTION`。libgcc 16.2.0 の `share/licenses/gcc-libs/`）。Linux arm64 は、LGPL の部品が無いので GCC の文だけ。
  - 各フォルダの `NOTICE.txt`（英語）: LGPL の部品の名前・版・ファイル名、別の共有ライブラリなので入れ替えられること、ソースの在りか（GNU・GCC のページと、conda-forge の feedstock の URL）。GCC の実行時ライブラリの注記（GPL-3.0-only with the GCC Runtime Library Exception の文の所在）。
- **出どころの訂正**: この直しの依頼では「libgfortran の `info/licenses` に GCC の文がある」としていたが、16.2.0 のパッケージでは文は `info/licenses/` に無く、`share/licenses/` にある（libgcc・libgfortran5 の pkg の部分）。LGPL-2.1 の文は libiconv の `info/licenses/COPYING.LIB` にある。libquadmath の LGPL-2.1 は、パッケージの中に表示が無く、GCC のソースの表明による（libgcc パッケージの license 欄は GPL-3.0-only WITH GCC-exception-3.1）。
- **MKL の文は `info/licenses/mkl/info/licenses/` の下にある**（`license.txt` と `tpp.txt`）。`tpp.txt` は license が「third-party-software.txt などの同様の文書」として指すものなので、一緒に入れた（依頼の 1 つでは `license.txt` だけだった）。
- **Microsoft の実行時の DLL（vcruntime・msvcp・vcomp・ucrt）の扱いは、まだ決めていない**（7 節。持ち主の判断）。文は入れていない。

### この直しで変えたこと

- **README.txt**（日本語）:
  - 使い方の例を、実行ファイルのフルパスで書いた（Windows は `C:\takanawa\...\takanawa.exe name`、Linux は `~/...`、Mac は `/Applications/...`）。PATH に入れる 1 行を添えた。
  - Windows: 「すべて展開」で `…-日付\takanawa_windows_x86_64\` の二重のフォルダができ、実行ファイルはその内側にあること。Windows 11 の「スマート アプリ コントロール」が有効だと、署名の無い exe は「実行」のボタン無しで止められ、SmartScreen の手順では抜けられないこと。設定で一度切ると元に戻せないので、無理をせず shelxl を使うこと。
  - Windows の `-t`: MKL のスレッド数まで変えるかは確かめていないと書いた（前の「-t はスレッドの数」は、そう読める書き方だったので弱めた）。
  - 5 節のライセンス: libstdc++・libgfortran・libgcc（と Linux の libgomp）は「GCC Runtime Library Exception 付きの GPL-3」と分けて書いた（spec §11 の言い方）。libquadmath（x86_64 だけ）は LGPL-2.1。licenses フォルダの文の所在を書いた。
  - applesilicon の 5 節の「Python 3.14」を、版の行と同じ `@PYTHON@` の埋め方にそろえた。
- **`.gitattributes`**: `*.sh`、`packaging/readme/*.txt`、`packaging/licenses/**` を `text eol=lf`。`git add --renormalize .` を試したところ、変わったのは `scripts/build_binary.sh`（この直しで編集したもの）だけ。追跡中の 1036 ファイルは全部 LF だったので、ほかのファイルは変わらなかった。
- **`build.yml`**:
  - `permissions: contents: read` を明示した（workflow の最上位）。
  - `retention_days` の既定を 1 にした（3 つの artifact で約 490 MB。Free の private は 500 MB）。最初のステップで 1〜90 の整数かを確かめ、外れたらすぐ失敗する（`case` で `[1-9]|[1-8][0-9]|90` 以外を拒否。`08` と空も拒否）。
  - `-t2` のコメントを 8 節のとおりに直した（2023082 は Linux で fork の条件を満たす入力。fork に入ったかは出力からは分からず、確かめていない。この step は、-t2 の結果が env 版と同じかだけを見る）。
- **`scripts/build_binary.sh`**: 実行ファイルのフォルダの `licenses/` に `packaging/licenses/<OS>/` を写す。
- **`scripts/dev/compare_platforms.py`**（su の読み方）:
  - 前の版は、riding の原子の行（`listing.atom_su_row` で行の先頭 38 桁が空白）も、index 1〜3 を xyz、5 以降を U として読んでいた。riding の行は `[sof su, U su …]` で、sof の列から始まるので、U を取りこぼし、U の値を xyz として比べていた。
  - 直した: 行の形（riding かどうか）で列を読み分ける。riding は sof の次から U、ほかは x・y・z と sof の次から U。
  - 前は、型や長さの違う行の組を `continue` で黙って飛ばしていた。直した: 比べないで数え、表の新しい列「su rows not compared」に出す（0 なら全部比べた）。
  - 合成の .lst（riding の iso と aniso、非 riding の aniso、型の違う組）で確かめた: xyz は C1 の z の su の差 0.00003 Å の c 倍 0.00042 Å、U は H1 の 0.001 Å²、型の違う組は 1 行と数えられた。

### 記録だけの点（レビューで出た。直さない）

- env を隠しても、ランナーの OS 側（Windows の System32 の VC の実行時、Linux の /usr/lib）にあるライブラリの不足は捕まらない。
- PyInstaller の起動部（bootloader）は GPL-2.0-or-later に、bootloader の例外（配布する実行ファイルのライセンスを縛らない例外）が付いたもの。
- 純 Python の部品（certifi と cacert.pem、charset_normalizer、mrcfile、six、tomli、typing_extensions、setuptools、packaging）は、`bundle_licenses.py` の一覧に入っていない。certifi は METADATA の表示で MPL-2.0（cacert.pem を含む）。MPL-2.0 の文と出どころは、配布のときに確かめる（今は `licenses/` に入れていない）。

## 11. 全部の部品のライセンスの文（THIRD_PARTY_LICENSES）と certifi の除外（`fix/ci-build-review` の続き、2026-12-08）

spec §11 と D-139 のとおり。各フォルダに、フォルダに入った全部の部品のライセンスの文を入れ、使わない certifi を外した。Windows の Microsoft の実行時の DLL（vcruntime140・msvcp140・vcomp140・concrt140・vccorlib140・vcamp140・ucrtbase・api-ms-win-*）は、この時点では入れていた。**12 節で外した**（spec §11、D-139）。Linux の GCC の実行時の一覧に libitm を足した（両方の Linux のフォルダに入っている）。

### THIRD_PARTY_LICENSES の作り方

- `packaging/third_party_licenses.py`。`scripts/build_binary.sh` が `licenses/` を写したあと、同じ python で `packaging/third_party_licenses.py bin/<folder> out/pyinstaller/takanawa` を呼ぶ。出力は `licenses/THIRD_PARTY_LICENSES.txt`（英語。README.txt だけ日本語）。
- 部品の数え方:
  - フォルダの各ファイル（PyInstaller の `COLLECT-00.toc` の BINARY・EXTENSION・DATA。SYMLINK と takanawa 本体は除く）。
  - 実行ファイルの中の Python のモジュール（`PYZ-00.toc`。`src/` と `packaging/` の takanawa 自身のコードは除く）。
  - Python 本体（`base_library.zip` は標準ライブラリから作られるので、python のパッケージに入れる）。
  - PyInstaller の起動部（bootloader。`pyinstaller` のパッケージの文）。
- 出どころ（パッケージ）: 環境の `conda-meta/*.json` の `files` でファイルの相対パスを引く。環境の外にある BINARY（Windows で PyInstaller が System32 から取った DLL など）は、同じ名前のファイルを持つパッケージが 1 つだけのときに限り、そのパッケージに引き、標準出力に出す（12 節で、2 つ以上と BINARY 以外は失敗に変えた）。
- 文の取り方（この順）:
  1. パッケージの `info/licenses/`（pkgs キャッシュ）。
  2. パッケージの `share/licenses/`（libgcc・libgfortran5・libstdcxx の RUNTIME.LIBRARY.EXCEPTION はここ）。
  3. 環境に入ったファイルのうち、`share/licenses/`、dist-info の licenses 下、または LICENSE・COPYING・NOTICE の名前の平文のもの。1・2 のほかに、**いつも**足す（12 節。前は 1・2 が無いときだけの代わり）。
  4. `packaging/licenses/common/`（`PACKAGE_TEXTS`）。libsqlite だけ（パッケージは `blessing` と述べるが文が無い）。出どころは https://www.sqlite.org/copyright.html の「SQLite Is Public Domain」の節（2026-12-08 に取った。ページの文言どおり。バイト単位では照合していない）。
  - libquadmath（x86_64 の libgcc の中）は、libgcc のパッケージに LGPL-2.1 の文が無いので、フォルダの `licenses/COPYING.LIB`（libiconv の文、LGPL-2.1）を使う（`LIBRARY_PARTS`）。
  - DOCX・RTF は使わず、プレーンテキストだけ使う（vc14_runtime・vcomp14 は `LICENSE.DOCX`・`LICENSE.RTF` と `LICENSE.TXT` を持つ）。
- 同じ文は一度だけ入れ、以後は「同じ文は…（text N と同じ）」と書く。
- 失敗にする条件: 文が 1 つも取れない部品、どのパッケージにも引けないファイル、`certifi` のパッケージやファイル（`cacert.pem`）がフォルダにあること。失敗のとき `THIRD_PARTY_LICENSES.txt` は作らない（`set -e` でビルドが止まる）。
- CI（build.yml）: `setup-micromamba` は `cache-environment: false`、`cache-downloads: true`。最初の CI（run `48053713914`）は、環境のキャッシュが当たったのに pkgs のキャッシュが外れて、環境の conda-meta が指す展開済みのパッケージが無く、3 つのランナーとも「文が無い」で止まった（生成スクリプトは正しく失敗した）。環境のキャッシュを使わなければ、パッケージは毎回 pkgs に展開されるので、文は必ず取れる（その分、環境の作成が遅くなる）。

### 文の出どころの確かめ（CI の 3 つの環境）

- CI の 3 つの環境（linux-64・linux-aarch64・win-64）の、フォルダに入る各パッケージの .conda（キャッシュの代わりに、その版を conda-forge から取って）の `info/licenses/` と `share/licenses/` を調べた。**libsqlite の 3 つ以外は、全部に `info/licenses/` か `share/licenses/` の文があった。** 版が手元の記録と違うもの（icu 78.3、libexpat 2.9.0、liblzma 5.8.3、zstd 1.5.7、llvm-openmp 23.1.6）は、取れなかった（同じ系統の別の版の Mac の env に文があった）。
- Mac（env の pkgs キャッシュ）: 36 部品、43 種類の文。libsqlite（common）と libquadmath（フォルダの COPYING.LIB）を含む。

### certifi を外したこと

- certifi は、PyInstaller の `PYZ-00.toc` に 2 モジュール（`certifi`・`certifi.core`）、`COLLECT-00.toc` に `certifi/cacert.pem` と `certifi/py.typed` として入っていた（Mac の前の版）。
- 入っていた経路: `libtbx/env_config.py` の `environment.write_bin_sh_dispatcher`（1477 行目）の `import certifi`。`SSL_CERT_FILE` を設定するためで、`try: ... except ImportError: pass` に囲まれている。この関数を呼ぶのは、`write_dispatcher`・`write_lib_dispatcher_head` を経由する `process_args`・`refresh`・`write_python_and_show_path_duplicates`・`process_exe`・`process_command_line_directories`、と `auto_build/conda_build/update_libtbx_env.py` の `update_libtbx_env`（どれも configure・refresh・インストーラの経路）だけ。takanawa の `src/` は `libtbx.env` を使わず、`libtbx.load_env` の import は libtbx_env を unpickle するだけ。**使われない経路なので、外してよいと判断した。** `excludes` に `certifi` を足した（`packaging/takanawa.spec`）。
- Mac で再ビルドして確かめた: `PYZ-00.toc` と `COLLECT-00.toc` に certifi が無い。`bin/takanawa_applesilicon/` の中に `cacert.pem` も certifi も無い（`find`）。THIRD_PARTY に certifi の部品が無い（生成スクリプトが、certifi のパッケージとファイルがあれば失敗する）。
- 同じ Mac の実行ファイルで `scripts/dev/compare_binary.py` の 3 件（`extra/1569852`、`abin/2023248`、`hklf5/2023478`）を env 版と比べ、3 件とも「同じ」。

### 記録だけの点（この直しでは直さない）

- certifi は MPL-2.0（`cacert.pem` を含む）。外したので配る部品ではなくなった。
- `cctbx-base` の文は、パッケージの 9 つの LICENSE（cctbx 全体の文。ANN・CMA-ES・MTZ の LGPL の文も含む）をそのまま入れた。フォルダの中に無い部品の文だが、パッケージの文として入れる。
- `setuptools` の文は `info/licenses/LICENSE`（MIT）だけ。setuptools の中の vendored パッケージの文は、このファイルに含まれているかを、配布のときに確かめる。

### CI の結果（`fix/ci-build-review`、run `48055083081` が 3 ジョブとも success）

- 最初の run `48053713914` は 3 ジョブとも「文が無い」で止まった（上の、環境のキャッシュの話）。その後、`cache-environment: false` にして run `48055083081` で通った。手で起こした CI は 2 回（上限 3）。
- 単体試験、フォルダのビルド、`compare_binary.py` の COD の 9 入力（env 版と同じ）と `-t2` の比べ、artifact の作成まで、3 ジョブとも通った。
- artifact を取って確かめた（`gh run download`、tar.gz・zip を展開して見た。確かめのあと、この run の 9 個の artifact を `gh api -X DELETE` で消した）:
  - `THIRD_PARTY_LICENSES.txt` は 3 つのフォルダとも有る。部品と種類の数は次のとおり（種類は、同じ文を 1 つと数えた）。

    | フォルダ | 部品（パッケージ） | 文の種類 | 出どころ |
    |---|---|---|---|
    | linux_x86_64 | 40（39） | 45 | info/licenses 42、share/licenses 1（libgcc の例外）、COPYING.LIB 1（libquadmath の LGPL）、common 1（libsqlite） |
    | linux_arm64 | 39（39） | 44 | info/licenses 42、share/licenses 1、common 1 |
    | windows_x86_64 | 43（43） | 51 | info/licenses 50、common 1（libsqlite） |
    | applesilicon（Mac、手元） | 36（35） | 43 | info/licenses 40、share/licenses 1、COPYING.LIB 1、common 1 |

  - どの部品の文も、パッケージのキャッシュから取れた（インストール済みファイルからの代わりの取り方は、どれにも使われなかった）。環境の外から名前で引いた部品は、どのフォルダにも無かった（標準出力の「taken from outside the environment, owned by name」の表示は無し）。
  - 3 つのフォルダとも `certifi` のファイルと `cacert.pem` が無い（`find` で確かめた）。
  - README.txt に `@…@` の残りは無い。Windows の README は全行 CRLF。
  - NOTICE: Linux の 2 つに libitm。Windows の NOTICE の 3 に Microsoft の実行時（vc14_runtime・vcomp14・ucrt の文は THIRD_PARTY にある）。

## 12. Microsoft の実行時を Windows のフォルダから外す、ライセンスの文の直し（`fix/ci-build-review` の続き、2026-12-08）

### 決まったこと（spec §11・D-139）

- **Microsoft の実行時の DLL は Windows のフォルダに入れない。** 理由は 2 つ。フォルダに付く conda の `vc14_runtime` の文（`LICENSE.TXT`）が、アプリと一緒に配ることを禁じている（11 節に引用）。Visual Studio の REDIST の許しは、Visual Studio の使用許諾を受けて作るプログラムの話で、takanawa の作り方には当たらない。
- 利用者に、Microsoft の「Visual C++ 再頒布可能パッケージ」の最新版（x64）を入れてもらう。古い版の `msvcp140.dll` では、新しいツールセットで作られた DLL が正しく動かないことがある。UCRT（`ucrtbase.dll`・`api-ms-win-*.dll`）は Windows 10 以降の OS に入っている。
- 取る場所は、Microsoft の「Latest Supported Visual C++ Redistributable Downloads」（https://learn.microsoft.com/cpp/windows/latest-supported-vc-redist）の X64 の行（`https://aka.ms/vc14/vc_redist.x64.exe` へのリンク）。2026-12-08 に開いて確かめた（ページの更新は 2026-08-04、X64 の行がある）。README には直接の URL を書かず、ページの名前と URL だけを書いた。
- ページには「再頒布は Visual Studio のライセンスを受けた利用者に限る」とも書かれている。takanawa は再頒布しないで、利用者が自分で入れるので、ここでは当たらないと読んだ。公開（takanawa_private#18）の前に持ち主が確かめる（報告の判断 1）。
- LGPL の部品のソースは、公開のとき配る場所に置く（takanawa_private#18。この直しではしない）。

### 変えたこと

- **`packaging/takanawa.spec`**: Windows のとき `a.binaries` から次の名前を外す: `vcruntime140*.dll`・`msvcp140*.dll`・`vcomp140*.dll`・`concrt140*.dll`・`vccorlib140*.dll`・`vcamp140*.dll`・`ucrtbase.dll`・`api-ms-win-*.dll`（名前は小文字に直して照らす）。前の Windows の folder（run 48055083081 の artifact）の 375 個の中で、この名前に当たるのは **58 個・5,157,456 バイト**（vc14_runtime の 11 個、vcomp14 の 1 個、ucrt の 46 個）。その folder の全体は 747,442,418 バイト。`vcamp140.dll` は vc14_runtime のパッケージのもので、一覧には無かったので加えた。
- **`packaging/third_party_licenses.py`**:
  - 文の取り方: `info/licenses`・`share/licenses` に加え、**いつも**インストールしたファイルの中の license の文を足す（numpy の `numpy-*.dist-info/licenses/`（lapack_lite・pocketfft・SVML など）、scipy の `spatial/qhull_src/COPYING_QHULL.txt`・`fft/_duccfft/LICENSE.md`・`integrate/LICENSE_DOP`・`_lib/_uarray/LICENSE`、setuptools の `_vendor/*.dist-info/` の文）。同じ文は sha256 でまとめる。
  - `is_license_file`: 平文の LICENSE・COPYING・NOTICE・OFL の名前のもの（`license.py` のような .py は含めない）と、dist-info の licenses の下のファイル。
  - 名前で引く経路: 環境の外の部品は、**BINARY で、同じ名前のファイルを持つパッケージが 1 つだけ**のときに限る。2 つ以上と BINARY 以外は失敗。標準出力は `taken from outside the environment, owned by name: …`（この表示は 11 節のとおり）。
  - PYZ のモジュールが環境の外にあれば失敗（takanawa 自身の `src/`・`packaging/` は今どおり除く）。
  - `EXCLUDED_FILES`（`cacert.pem`）は、Windows で大文字小文字を区別しない（`key()`）。
  - `THIRD_PARTY_LICENSES.txt` の頭の「copied unchanged」を改めた。例外は 3 つ: `packaging/licenses/common/`（libsqlite は sqlite.org のページの文）、`licenses/COPYING.LIB`（libquadmath の LGPL-2.1。libiconv のパッケージの文を使う。libgcc のパッケージには LGPL の文が無い）、`installed`（パッケージのインストールしたファイルの中の文）。
- **NOTICE.txt（4 つの OS）**: 版とビルドの文字列（`1.18 hc1393d2_3`、`2026.2.1 h5461014_12`、`16.2.0` など）を外し、「版と build は THIRD_PARTY_LICENSES.txt を見る」と書いた。environment.yml は版を留めていないので、NOTICE の版が黙って古くなるのを防ぐ。`packaging/licenses/README.md` の表（sha256 とパスの記録）は、ファイルの出どころの記録なので版を残した。
- **Windows の NOTICE.txt の 3**: 「入れていない。利用者が Microsoft の Visual C++ 再頒布可能パッケージを入れる」に書き替えた。REDIST と UCRT の再配布を根拠に配ってよいと言い切る文は消した。
- **`packaging/licenses/README.md`**: Microsoft の DLL は Windows の spec が外すこと、THIRD_PARTY の文の取り方（いつも installed を足す）を書いた。
- **Windows の README.txt**:
  - 1 節の後に「Visual C++ 再頒布可能パッケージ（先に入れてください）」の節。最新版の X64、古い版が入っていても最新版、起動で `VCRUNTIME140.dll`・`MSVCP140.dll` が見つからないと出たら入れる、UCRT は Windows 10 以降にある。ダウンロードの直接の URL は書かない。
  - 冒頭: この zip に Microsoft の実行時が入っていないこと。ランナーではランナーに入っていた実行時で動かした。
  - 5 節: Microsoft の実行時は入っていないと書いた（1 節を指す）。PyInstaller の起動部（bootloader の例外付きの GPL-2.0-or-later）の行を足した（Mac と Linux と同じ）。「GPL-3.0 の全文は入っていません」の文は消した（Windows の folder には GCC の部品が無い）。
- **11 節の直し**: 「`name-matched` の表示」を、スクリプトが実際に出す文言（`taken from outside the environment, owned by name`）に直した。11 節の Microsoft の DLL を「入れる」とした判断は、この 12 節で改めた。

### 残したもの（見直しの記録の点。この直しでは直さない）

- `PKG-00.toc` は読んでいない。部品は COLLECT と PYZ と Python と bootloader から数えている。
- スクリプトが失敗したとき、`bin/` の下のフォルダが THIRD_PARTY の無いまま残る（スクリプトは THIRD_PARTY を書かずに止まり、build_binary.sh は `set -e` で止まる。artifact は作られない）。
- Windows の licenses の文は LF の改行（THIRD_PARTY・NOTICE・COPYING の文）。README.txt だけ CRLF。メモ帳では行が一続きに見えることがある。
- LGPL-2.1 §4・§6 のソースの置き方（libiconv と libquadmath を含む GCC のソース一式を、公開のとき配る場所に置く）は takanawa_private#18。

### Microsoft の DLL を外した形は、CI では確かめられない部分がある

- CI のランナーには System32 に Visual C++ の実行時があるので、外したフォルダでも COD の比べが通る見込みだった（CI の結果は下）。
- 実行時の無い PC での起動は、CI では確かめられない。持ち主が人の Windows の機械で試す。README の 1 節は、実行時が無いときに Redistributable を入れてから試すよう書いた。

### 確かめた結果

- **CI run `48061087925`**（https://github.com/nwada1994/takanawa/actions/runs/48061087925。ブランチの木は `45e37513`）。3 ジョブとも success（`linux_x86_64`・`linux_arm64`・`windows_x86_64`）。この直しで CI を回したのは 1 回（上限 3）。
- **単体試験**（Mac の手元）: `PYTHONPATH=src env/bin/python -m pytest -q tests/unit -x` は 3991 passed。
- **Mac の folder**（最後の build は THIRD_PARTY の見出しを直したあと）: 36 部品、85 種類の文。numpy・scipy・setuptools の中の部品の文が入った。環境の外から名前で引いた部品は無い（「taken from outside the environment」は出ない）。certifi は無い。COD の 9 入力（`scripts/dev/ci_inputs.txt`）で `compare_binary.py` が env 版と「同じ」（9 件とも same）。`-t2` の 2023082 も same。
- **artifact**（`gh run download` で取り、tar.gz・zip を展開して確かめた。確かめのあと、この run の 9 個を `gh api -X DELETE` で消し、残り 0 を確かめた）:
  - **Windows の folder: 317 個、742,514,649 バイト**（前の run `48055083081` の 375 個、747,442,418 バイトから 58 個を外した。外した DLL は 5,157,456 バイト。全体は 4,927,769 バイト減ったので、差の 229,687 バイトは THIRD_PARTY と README などの増えた分）。
  - Windows の folder に Microsoft の DLL は 0 個。THIRD_PARTY に `vc14_runtime`・`vcomp14`・`ucrt` の部品は無い（部品は 43 から 40 になった）。
  - Windows の README: Visual C++ 再頒布可能パッケージの節がある。「GPL-3.0 の全文は入っていません」の文は無い。bootloader の行がある。CRLF の改行。`@…@` は無い。
  - Windows の NOTICE: 3 は「not in this folder」。REDIST と UCRT の根拠の文は無い。4 つの NOTICE に版の文字列（`1.18 hc1393d2_3`・`2026.2.1`・`16.2.0`・`h5461014`）は無い。
  - THIRD_PARTY の文（種類）: Windows 51 から 98（+47。installed の文が +50、`vc14_runtime`・`vcomp14`・`ucrt` の info の文が −3）。linux_x86_64 45 から 87（+42）。linux_arm64 44 から 86（+42）。Mac 43 から 85（+42）。
  - 増えた文は、numpy（`numpy-*.dist-info/licenses/` の lapack_lite・pocketfft・SVML など）、scipy（`spatial/qhull_src/COPYING_QHULL.txt`・`fft/_duccfft/LICENSE.md`・`integrate/LICENSE_DOP`・`_lib/_uarray/LICENSE`）、setuptools（`_vendor/*.dist-info/` の文）を含む。
- **外した 58 個**（spec の名前で一致したもの。前の artifact の一覧で数えた）:
  - `vc14_runtime` の 11 個: concrt140.dll、msvcp140.dll、msvcp140_1.dll、msvcp140_2.dll、msvcp140_atomic_wait.dll、msvcp140_codecvt_ids.dll、vcamp140.dll、vccorlib140.dll、vcruntime140.dll、vcruntime140_1.dll、vcruntime140_threads.dll
  - `vcomp14` の 1 個: vcomp140.dll
  - `ucrt` の 46 個: ucrtbase.dll と api-ms-win-*.dll の 45 個（全部の名前は前の artifact の `licenses-windows_x86_64` の ucrt の行）

### この直しで確かめ切れなかったこと

- Windows の実行は CI の中だけ。ランナーの System32 にある Visual C++ の実行時で動いた。Visual C++ の実行時が無い PC での起動は確かめていない（持ち主が人の Windows の機械で試す。README の 1 節は、入れてから試すよう書いた）。
- THIRD_PARTY の cctbx-base の文には、フォルダに入っていない部品（ANN の `annlib`、CMA-ES の `cma_es`）の文も入る。cctbx-base のパッケージが持つ文をそのまま入れたもの（過剰だが無害。前からの点）。
- installed の文は、パッケージの中の license の名前（LICENSE・COPYING・NOTICE・OFL と dist-info の licenses 下）で拾う。名前が違う文は入らない。11 節で「setuptools の vendored の文は配布のときに確かめる」としていた点は、この直しで入った（`_vendor/*.dist-info/`）。

## 13. フォルダを小さくする: SQLite と ICU（4 つの OS）、使わない MKL の部品（Windows）（issue #9、ブランチ `feat/smaller-files`、2026-12-22）

`plan-0.4.0.md` 3 節の案 D と A。計算の部品（MKL と CPU 別の部品、OpenBLAS）は替えていない（B・C はしていない）。shelxl は使っていない。入力は COD の CIF だけ。

### 要約

- **実行ファイル（1 個の形）と広げたあとのフォルダは、4 つの OS とも小さくなった。出力は前と同じ（バイト単位。時刻とメモリの行を除く）で、時間も変わらない。**

  | | 実行ファイル 前 → 後（MB） | 広げたあと 前 → 後（MB） | 抜いたもの |
  |---|---|---|---|
  | Windows x86_64 | 254.3 → **178.6**（−75.7） | 742.7 → 535.6（−207） | 37 ファイル。ICU 12（49.9 MB）、sqlite3 1（3.3 MB）、MKL の `mkl_vml_*` 6（77.7）・`mkl_tbb_thread` 1（30.9）・`mkl_sequential` 1（25.0）・`mkl_scalapack_*` 2（15.9）・`mkl_blacs_*` 6 と `mkl_cdft_core` 1（2.2）、tbb・tcm・hwloc 6（0.9）、libxml2 1（1.2） |
  | Linux x86_64 | 121.3 → **104.5**（−16.8） | 343.4 → 299.8（−43.6） | 21 ファイル（リンクも）。ICU と SQLite |
  | Linux arm64 | 112.1 → **95.1**（−17.0） | 328.0 → 283.4（−44.6） | 同じ |
  | Mac（Apple Silicon、手元の M1） | 74.8 → **58.7**（−16.1） | 213.3 → 171.7（−41.6） | 同じ（21 ファイル） |
  | Mac（Actions の macos-15 ランナー、Apple M1 (Virtual)。run 7・8） | — → **60.1** | — → 178.0 | 同じ（`LEFT OUT` は手元と同じ 21 ファイル。env の版が手元と違い、実行ファイルは手元より 1.4 MB、広げたあとは 6.3 MB 大きい） |

  「前」は同じコミットを `TAKANAWA_KEEP_LEFT_OUT=1`（何も抜かない）で作ったもの。実行ファイルは `ls -l`（1e6 バイト）、広げたあとは `scripts/dev/check_left_out.py` が数えるファイルの大きさの和（リンクを除く）。
- 抜く一覧は `packaging/left_out.py`（名前の型。大文字小文字は区別しない）。`takanawa.spec` が numpy の hook の集めた `a.binaries`・`a.datas` から外し、組み立てのログに `LEFT OUT <バイト数> <名前>` で 1 行ずつ出す。`sqlite3` を `excludes` に足しただけでは**足りない**: SQLite と ICU は `sqlite3` を import するから入るのではなく、numpy の PyInstaller の hook が「numpy の conda の依存の全部の共有ライブラリ」（python → libsqlite → icu）として集めるため（`readline` と同じ。spec に既にある外し方）。takanawa・cctbx・libtbx は `sqlite3` を import しない（`grep` と、PyInstaller の解析に `excluded module named sqlite3 - imported by …` の行が 1 つも出ないこと）。

### 抜いたものを使っていないことの確かめ

1. **名前**: `scripts/dev/check_left_out.py`（`build.yml`、組み立ての直後）が、フォルダに一覧の名前が 1 つも無いことを見る。
2. **依存**: フォルダの共有ライブラリ全部（Linux は `objdump -p` の NEEDED、Mac は `otool -L`、Windows は `pefile`）が、抜いた名前を求めていないこと。この確かめは、読めない共有ライブラリを名前を出して失敗にし（ツールが終了コードで失敗、または `otool -L` が 1 つも挙げない Mach-O。pefile が読めない PE も）、読めた共有ライブラリが 0 個なら失敗にし、Windows では遅延 import（`DIRECTORY_ENTRY_DELAY_IMPORT`）の表も読む（`tests/unit/test_left_out.py`。直しを外すと 5 本が落ちることを確かめた）。名前で開く形（dlopen、LoadLibrary）はこの確かめでは見えない。**これが run 1 で 2 つ見つけた**: Windows の `libxml2.dll` が `icuuc79.dll` を、`tcm.dll` が `hwloc-15.dll` を求める。どちらも tbb（と hwloc）の連れで、tbb・hwloc を抜くと要らなくなるので、`tcm*` と `libxml2*` も一覧に足した（`libxml2` を残すと ICU が残る）。足したあと、抜いた名前を求めるファイルは無い。`--who NAME` で、その名前を求めるファイルを数えられる。
3. **大きさの上限**: `ci_matrix.py` の `max_mb`（Mac 66、Linux x86_64 113、arm64 104、Windows 192）。実行ファイルがこれ以上なら止める（抜いたものが戻る、または新しい大きなものが入ったときに気付く）。実際の大きさ（run 4）は 58.7・104.5・95.1・178.6 MB で、余りは 7.3・8.5・8.9・13.4 MB（+7〜12%）。上限は最初 +4〜5% だったが、ゆるめた。ゆるめても戻りは捕まる: ICU が戻ると一個の形は 16〜19 MB 増える（見積もり）。その増えた分は余り（7〜13 MB）より大きいので、上限を超える。
4. **前の実行ファイルとバイト単位で同じ**（run 2、`compare_binary.py --reference <前のフォルダの実行ファイル>`）: `ci_inputs.txt` の 9 入力が 3 つの runner（Windows・Linux x86_64・arm64）で、後が前と**全部 same**（標準出力・.res・.lst・.fcf。時刻とメモリの行を除く。env の版との比べも通った）。Windows にはさらに `ci_inputs_blas.txt` の 4 入力（COD 2020017: 824 パラメータ、13146 反射、Cc + Ir で、COD の中で一番大きい。`1569852`・`2243994`・`2023082` を `L.S.` の代わりに `CGLS 6` にしたもの）と、2020017 の `-t 2`。MKL を一番使うのは大きな正規方程式（`dsyrk`、Cholesky、`dpotri`、scipy の LAPACK）なので、ここに大きな入力を置いた。対称（P-1、C2/c、P2₁/c、P2₁/n）・非対称（P2₁、Pna2₁）・TWIN・HKLF 5（2 領域、3 領域）・ABIN・EXTI・差フーリエ（どの入力も最後に Q ピークを出す）を含む。
5. **Windows の MKL の部品を env から外した単体試験**（`hide_left_out.py`）: env から抜く名前のライブラリ（37 個。ICU、`mkl_vml_*` など）を別の場所に動かして、`pytest` を回した。**4703 本が通った**（動かす前と同じ数。run 2 と run 3 の両方。run 2 は名前が合えば conda-meta の JSON や hwloc の文書も 554 個動かしたが、通った）。numpy・scipy・cctbx の呼ぶ BLAS・LAPACK を広く通すので、`mkl_vml_*` を MKL が必要とする道（VML の関数）があれば、ここで `Intel MKL FATAL ERROR` で止まる。止まらなかった。
6. **MKL_THREADING_LAYER**（下）: ユーザーの値が `TBB`・`GNU`・`SEQUENTIAL` でも動く（run 2 の Windows。`compare_binary.py --exe-env`。3 つとも env の版と same）。`MKL_VERBOSE=1` で、環境が `TBB`・`SEQUENTIAL`・`GNU` でも `lp64 intel_thread`（Intel OpenMP の層）が使われているのを見た。

### MKL_THREADING_LAYER を決める所

`packaging/entry.py`（PyInstaller の入口。フォルダの `takanawa.exe` も、1 個の形も、ここを通る）が、Windows だけ、numpy を import する前に `os.environ["MKL_THREADING_LAYER"] = "INTEL"` を決める。**ユーザーが決めていた値は上書きする**: 抜いたあとのフォルダには Intel OpenMP の層（`mkl_intel_thread`、`libiomp5md.dll`）しか無く、`TBB`・`GNU`・`SEQUENTIAL` が求める DLL は無いので、そのまま通すと最初の行列積が `Intel MKL FATAL ERROR: Cannot load mkl_tbb_thread…` で止まる（`INTEL` を決めたのと同じ値なら変わらない）。スレッド数は、ここでは決めない。`-t` が決めるのは `OMP_NUM_THREADS` と `OPENBLAS_NUM_THREADS` だけ（`src/takanawa/cli.py`）で、`MKL_NUM_THREADS` は `-t` が決めない。`MKL_NUM_THREADS` はユーザーの値がそのまま効き、無いときは MKL が `OMP_NUM_THREADS`（`-t` の値）を読む。起動役（`launcher.c`）では決めない: フォルダの `takanawa.exe` を直接動かす場合（CI の比べ）でも同じにするため。Mac・Linux は MKL ではない（OpenBLAS）ので何もしない。試験は `tests/unit/test_left_out.py`（`entry.py` を `win32` のつもりで動かして、ユーザーの値が 6 通りでも `INTEL` になること、ほかの OS では触らないこと）。

### 時間（前後。`scripts/dev/time_folders.py`: 前と後の実行ファイルを 1 回ずつ交互に動かし、1 回目は数えず、5 回の中央値。環境は compare_binary.py と同じ）

どの入力も出力は前と同じ（`same`）。小: COD 2023221（59 パラメータ、1600 反射）、中: 2023082（571 パラメータ、7772 反射）、大: 2020017（824 パラメータ、13146 反射。2 回の中央値）。秒、前 → 後。

| 環境 | -t | 小 | 中 | 大 |
|---|---|---|---|---|
| Windows（run 2）AMD EPYC 9V45 96-Core、4 論理 CPU | 1 | 0.77 → 0.78 | 2.34 → 2.36 | |
| | 2 | 0.78 → 0.79 | 2.02 → 2.01 | 11.34 → 11.43 |
| Linux x86_64（run 2）AMD EPYC 9V45、4 CPU | 1 | 0.58 → 0.58 | 1.63 → 1.61 | |
| | 2 | 0.57 → 0.56 | 1.35 → 1.32 | 6.44 → 6.45 |
| Linux x86_64（run 1）Intel Xeon Platinum 8573C、4 CPU | 1 | 0.88 → 0.88 | 2.53 → 2.54 | |
| | 2 | 0.89 → 0.89 | 2.08 → 2.09 | 10.12 → 10.08 |
| Linux arm64（run 2）4 CPU（この run では機種を記録していない） | 1 | 0.80 → 0.80 | 3.41 → 3.44 | |
| | 2 | 0.80 → 0.80 | 2.45 → 2.45 | 14.83 → 14.75 |
| Windows（run 3）AMD EPYC 9V74 80-Core、4 論理 CPU | 1 | 0.93 → 0.95 | 2.87 → 2.87 | |
| | 2 | 0.94 → 0.94 | 2.35 → 2.35 | 13.52 → 13.34 |
| Linux arm64（run 3）Arm の CPU part 0xd84、4 CPU | 1 | 0.57 → 0.57 | 3.00 → 3.01 | |
| | 2 | 0.56 → 0.56 | 2.01 → 2.02 | 13.48 → 13.47 |
| Mac（Apple M1、手元。1 個の形） | 1 | 0.94 → 0.95 | 2.57 → 2.60 | |
| | 2 | 0.90 → 0.90 | 2.08 → 2.08 | |

差は 0.2 秒以内で、向きはそろわない（雑音。run ごとにランナーの CPU が違い、同じ構成でも run 2 と run 3 で 20% ほど違う）。**速さは変わらない**。MKL が選ぶ CPU 別の部品（`mkl_avx512`・`mkl_avx10`・`mkl_avx2`・`mkl_mc3`・`mkl_def`）は 1 つも抜いていない。

### 初回の起動と 2 回目からの起動（前後。`check_one_file.py`: 空のキャッシュで 1 回目、続けて 5 回、フォルダの実行ファイルの 5 回。run 3 で、前の実行ファイルにも同じことをした）

| 環境（run 3） | 初回の起動 前 → 後（秒） | 2 回目からの起動 前 → 後（秒） |
|---|---|---|
| Windows AMD EPYC 9V74 | 7.16 → 6.68（同じ run の後の step でもう 1 回 5.18） | 0.22 → 0.21（フォルダの実行ファイルは 0.20 → 0.21） |
| Linux x86_64 AMD EPYC 9V45 | 3.04 → 2.47 | 0.11 → 0.11 |
| Linux arm64 Arm の CPU part 0xd84 | 2.88 → 2.25 | 0.11 → 0.12 |

初回の起動は、広げる量（ファイルの大きさ）と、ディスクとウイルス対策の読み方で決まるので、Windows は 5〜7 秒の間でばらつく。Linux は広げる量が 13% 少なく、0.6 秒ほど速い。

### run（`gh workflow run build.yml --ref feat/smaller-files`。使ったのは 8 回中 5 回）

| 番号 | run id | 中身 | 結果 |
|---|---|---|---|
| 1 | `51019883662` | D と A（抜く一覧に `tcm`・`libxml2` なし）、前後の測り、確かめの steps | Linux 2 つは成功（前後 same）。**Windows は `check_left_out.py` が 2 つ見つけて止まった**（libxml2 → ICU、tcm → hwloc）。上の 2 |
| 2 | `51023740825` | 一覧に `tcm`・`libxml2` を足した。確かめの失敗で止めずに全部の steps を回した | 3 つとも成功。Windows の確かめは通り、前後の 13 入力が全部 same、単体試験（MKL の部品を外した env）4703 本が通った |
| 3 | `51027242913` | 上限と `hide_left_out.py` を直した（ライブラリだけ動かす）。初回の起動の前後の測り | 3 つとも成功。Windows の runner は AMD EPYC 9V74（run 1・2 は 9V45）。単体試験（env から 37 個のライブラリを外した）4703 本が通った。前後の 13 入力が全部 same |
| 4 | `51032735539`（`31face9`） | 測りの steps を外した最後の形（`feat/acta-olex2` の 6379df3 を取り込んだあと） | 3 つとも成功。Windows AMD EPYC 9V45、Linux x86_64 Intel Xeon 6973P-C、arm64 Arm の CPU part 0xd49。実行ファイルは 178.6・104.5・95.1 MB（上限 186・109・100 の内）。確かめの steps（名前、依存、大きさ、env の版との比べ、Windows の `MKL_THREADING_LAYER` 3 つ、MKL の部品を外した env の単体試験 4703 本）が全部通った |
| 5 | `51038874763`（`d79f99e`） | 確かめの直し（`check_left_out.py` の読めない・0 個・遅延 import、上限を 66・113・104・192 MB に、`MKL_VERBOSE` の step）。測りはしていない | 3 つとも成功。CPU は Windows AMD EPYC 9V74 80-Core（4 論理 CPU）、Linux x86_64 AMD EPYC 9V45 96-Core（4 CPU）、arm64 Arm の CPU part 0xd49。実行ファイルは 178.6・104.5・95.1 MB（上限 192・113・104 の内）。`check_left_out.py` は 3 つとも ok（読んだ共有ライブラリは 248・300・296 個）。Windows の compare は全部 same（`ci_inputs.txt` の 9 入力と 2023082 の `-t 2`、`ci_inputs_blas.txt` の 4 入力と 2020017 の `-t 2`、`TBB`・`GNU`・`SEQUENTIAL` の 3 つ、one file、Olex2 の環境）。**MKL_VERBOSE の見出しは取れなかった**: step は終了コード 0 で通ったが、2023221 の出力に `MKL_VERBOSE Intel` で始まる行が無かった（見出しは `MKL_VERBOSE oneMKL 2026 Update 2 …` で始まるため。探す語を `MKL_VERBOSE ` に直した。直したあとの run はまだ無い）。この run の folder の MKL の DLL は `.3.dll` の形（`mkl_rt.3.dll`、`mkl_core.3.dll` など 9 個。mkl 2026.2.1）。 |
| 6 | `51074018331`（`71789dd`） | libiconv（`iconv.dll`・`charset.dll`）を抜いた。Windows は `lgpl: none`、上限 188 MB。draft は作らない（`gh workflow run build.yml --ref feat/smaller-files`） | 3 つとも成功（draft の 2 つは skip）。CPU は Windows AMD EPYC 7763 64-Core（4 論理 CPU）、Linux x86_64 AMD EPYC 9V45 96-Core（4 CPU）、arm64 Arm の CPU part 0xd49。実行ファイルは 177.3・104.5・95.1 MB（上限 188・113・104 の内）。`check_left_out.py` は 3 つとも ok。Windows の LEFT OUT は 39 個（iconv の 2 つを含む）。compare は Windows 20 行、Linux 12 行ずつ全部 `same`。MKL の見出しは `MKL_VERBOSE oneMKL 2026 Update 3 Product build 20261215 for Intel(R) 64 architecture Intel(R) Architecture processors, Win 3.17GHz lp64 intel_thread`（終了コード 0）。単体試験は Windows 4711 本（env から 39 個を外した後も 4711 本）、Linux x86_64 4815、arm64 4814 本が通った。 |

### libiconv を抜いた（run 6、`71789dd`、2026-12-22）

- 持ち主の了承（2026-12-22「libiconvは抜いていい」）に従い、Windows のフォルダから `iconv.dll`・`charset.dll` を抜いた（`packaging/left_out.py` の Windows の型）。理由: libxml2 が抜けたあと、フォルダの誰も iconv を求めない（`check_left_out.py --who iconv.dll` は 0 件）。
- 抜いたもの: LEFT OUT は 37 → 39 個。`iconv.dll` 1,086,464 バイト、`charset.dll` 12,800 バイト（計 約 1.1 MB。見積もりの 1.7 MB より小さい）。`hide_left_out.py` も 39 個を env から動かし、単体試験 4711 本が通った。
- **Windows の版に LGPL の部品は無くなった。** ほかに copyleft を探した: `licenses-windows_x86_64`（run 51038874763）の 27 パッケージの license は、cctbx-base を除けば、Apache-2.0・BSD 系・BSL-1.0・MIT・PSF・Python-2.0・TCL・Zlib・0BSD・Intel の license、それに libiconv（LGPL-2.1。今は抜いた）だけ。cctbx-base の license 欄は LGPL-2.0・2.1・3.0 を含む（7 節のとおり、フォルダに無い部品の文。`lgpl_sources.py` の `LGPL_NOT_IN_FOLDER`）。PyInstaller の bootloader（GPL-2.0-or-later with the bootloader exception）は従来どおり THIRD_PARTY_LICENSES.txt と README に書いてある。
- 変えたこと: `scripts/dev/ci_matrix.py`（Windows の `lgpl` を `none`、上限を 192 → 188 MB）、`scripts/dev/release_notes.py`（Windows に LGPL ソースが無い。本文の License の段落）、`packaging/licenses/windows_x86_64/NOTICE.txt`（1 節の libiconv を外し、2・3 を 1・2 に）、`packaging/licenses/README.md`（NOTICE の item 3 → 2）、`packaging/readme/windows_x86_64.txt`（libiconv の段落）、`README.md`（Windows の LGPL の文）、`packaging/changes.md`（0.4.0 の Smaller に libiconv を足した）、`.github/workflows/build.yml` の頭のコメント、試験（`test_left_out.py`、`test_release_scripts.py`）。`lgpl_sources.py` は変えていない: `--expect none` と LGPL の無い folder は、単体試験（`test_a_folder_without_lgpl_parts_writes_nothing`）と build.yml の `test ! -e` で確かめた。
- 残したもの: `packaging/licenses/windows_x86_64/COPYING.LIB`（libiconv の LGPL の文）は、Windows のどの NOTICE も使わないが、消していない（作業の指示で COPYING.LIB は変えないとしたため）。消すかは持ち主の判断。
- **大きさ（前の run と比べるときの注意）**: 実行ファイル（1 個）は 178.6 → **177.3 MB**（上限 188、余り 10.7 MB）。広げたあとのフォルダは 535.6 → **546.3 MB** に**増えた**。`micromamba list` の差は mkl の 1 行だけ（2026.2.1 → **2026.3.0**）で、MKL の見出しも Update 2 → Update 3 になった。libiconv の分（約 1.1 MB）より MKL の分が大きい。1 個の大きさが小さくなった理由は調べていない。0.4.0 の `packaging/changes.md` の Windows の数字（254 → 179 MB、743 → 536 MB）は MKL 2026.2.1 のときの測り。リリースの前に測り直す。
- 上限 188 MB は、実行ファイル 177.3 MB から 10.7 MB 上（7〜13 MB の範囲）。ICU が戻れば 16 MB 以上増えるので、上限を超える。

### Mac の job（run 7、run 8。`gh workflow run build.yml --ref <branch> -f applesilicon=true`、2026-12-22）

Mac の job を Actions で回したのは、これが初めて（macos-15、arm64、Apple M1 (Virtual)、3 コア）。

| 番号 | run id | 中身 | 結果 |
|---|---|---|---|
| 7 | `51080676593`（main の `100bcbf`） | main の形 | Windows と Linux は全部通った。**Mac は「The one file in the environment that Olex2 gives a program」で落ちた**: 2023082 が 5419 行違い（`.res`・`.lst`・`.fcf` は同じで、標準出力の違い。最初の 6 行は `dyld[…]: symbol '…' missing from root that overrides /usr/lib/libc++.1.dylib. Use of that symbol in …Security.framework… is being set to 0xBAD4007.`）。原因と直しは `olex2.md` 3.6 |
| 8 | `51088178452`（`f6ea962`、`fix/mac-olex2-environment`） | OS にもある名前の共有ライブラリは、確かめの道具が中身の無い物でなく写しを置く | 全部成功（Mac は 5 分 9 秒。ランナーを待ったのが 10 分ほど）。Mac の step は全部通った: 単体試験 4820 本、組み立て、抜いたものが無いこと（共有ライブラリ 292 個を読んだ）、macOS 11.0 が下限、env 版との比べ（`ci_inputs.txt` の 9 入力と 2023082 の `-t 2`、全部 same）、1 個の形（初回 1.41 秒、次から 0.15〜0.17 秒）、**Olex2 の環境（2023082 が same、dyld の行は 0）**、`.res` の版（10 個）、詰める step（`takanawa_applesilicon-20261222.tar.gz` 59.7 MB）、詰めたものが 1 個で動くこと、添付（artifact） |

Mac の実行ファイル（1 個）は run 7・8 とも **60.1 MB**（上限 66.0）。手元の M1 の 58.7 MB より 1.4 MB 大きい。

### 分かったこと・残ること

- **libiconv（`iconv.dll`・`charset.dll`、LGPL-2.1）は、libxml2 を抜いたあと、フォルダの誰も求めない**（`check_left_out.py --who iconv.dll`。`iconv.dll` が `charset.dll` を求めるだけ）。抜くと Windows の版に LGPL の部品が無くなり、`NOTICE.txt` の 1 節、`lgpl_sources.py`、release の `…-lgpl-sources.tar.gz`、`ci_matrix.py` の `lgpl`、`release_notes.py` の LGPL の扱いが要らなくなる（約 1.7 MB）。ライセンスの扱いに触れるので持ち主に聞いたところ、2026-12-22 に「libiconv は抜いていい」と了承を得て、抜いた（run 6。下の「libiconv を抜いた」の節）。
- `packaging/licenses/common/sqlite-public-domain.txt` と libsqlite の項は、どの OS のフォルダにも SQLite が無くなったので、消した（`PACKAGE_TEXTS` は空。`common/` の仕組みは残した）。
- Windows の ICU は、名前に版の数字があるものと無いもの（`icuuc79.dll` と `icuuc.dll`、`icuin`・`icuio`・`icutu`・`icutest` も）が同じ大きさで 2 組入っていた（run 4 の組み立てのログの `LEFT OUT` の行: `icuuc` 2,793,984 バイトずつ。どちらも `Library\bin`。なぜ 2 組かは調べていない）。**例外は `icudt.dll`**: 1024 バイト（1 KB）で、`icudt79.dll`（33,561,088 バイト、33.6 MB）とは違う。
- **確かめていないこと**: Windows の MKL は、ランナーの AMD EPYC（run 1・2 は 9V45 = Zen 5、run 3 は 9V74 = Zen 4。どちらも AVX-512 の命令を持つ）でしか動かしていない。AMD の run の `MKL_VERBOSE` の見出しには AVX2 や AVX-512 の名前が出ていない。だから、どの CPU 別の部品を使ったかは見えておらず、AMD では `mkl_def` の道を使うと思われる（推測。確かめていない）。**Intel の CPU では、2026-12-23 に持ち主が Windows の機（Intel の AVX2 の CPU、24 コア）で、main 971aad5 の 1 個の実行ファイル（VML を抜いた形）を動かして確かめた**: `MKL_VERBOSE` の見出しは `oneMKL 2026 Update 3`、Intel AVX2（DL Boost）、`lp64 intel_thread`。COD 2023249 の R1・wR2・GooF が shelxl と同じ（Olex2 の画面から 3 回続けても最後まで通った。初回 4.4 秒（展開こみ）、2 回目から 1.7 秒）。これで `mkl_avx2` の道は確かめた。**`mkl_avx512`・`mkl_avx10`・`mkl_mc3` の道は、まだ動かしたことが無い**（AVX-512 や AVX10 を持つ Intel の CPU が要る）。build.yml の Windows の MKL の step は、`MKL_VERBOSE=1` で 2023221 を 1 回動かし、見出しの行（MKL の版と CPU の種類）をログに出す（取れなくても step は落ちない。終了コードが 0 でなければ落ちる）。Intel のランナーに当たった run の見出しで、どの道を通ったかが分かる。run 5 では探す語の誤りで取れなかった（上の run の表）。`mkl_vml_*` は 4703 本の単体試験と 13 入力で一度も開かれなかった（開かれれば止まる）が、MKL の LAPACK の中で VML を使う関数が takanawa や scipy の道にあれば、別の入力で止まる恐れは残る。そのときの表れ方は `Intel MKL FATAL ERROR: Cannot load mkl_vml_<cpu>.3.dll` で、黙って別の値になることは無い。Mac は run 8 で初めて Actions で作った（上の「Mac の job」。この節の前後の測りと時間は手元の M1 の数）。
- 案 B（AVX-512・AVX10・mc3 の部品を抜く。さらに約 52 MB）は、この作業ではしていない。
