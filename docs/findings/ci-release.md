# 0.1.0 のリリース: GitHub Actions で 4 つのフォルダを作り、下書きのリリースにする

`.github/workflows/build.yml` に Apple Silicon（arm64 の macOS ランナー）を足し、`draft_release` を true にして起こすと、
`v<version>` の**下書きの GitHub release** に 4 つのアーカイブ・LGPL ソース・`SHA256SUMS.txt` を置くようにした
（持ち主の決定 2026-12-09: Mac のフォルダも Actions で作る、最初の版は 0.1.0、下書きにして持ち主が Publish を押す）。
関連: `ci-build.md`（Linux・Windows のフォルダを Actions で作る仕組みと、Mac との比べ合わせ。D-139）。

## 1. 仕組み（`build.yml`）

- 版: `pyproject.toml` の `version` と `src/takanawa/__init__.py` の `__version__` は 0.1.0 で、`tests/unit/test_version.py` が一致を見る。
  実行ファイルの使い方の文・.res の `created by takanawa <version>` の行・.lst の枠・フォルダの `README.txt` の `Version:` の行に入る。
- ジョブは 3 種類: `prepare`（ubuntu。`draft_release` のときだけ。版を pyproject から読み、タグ `v<version>` の**公開済みの release があれば失敗**、
  同じタグの**下書きは消し**、実行したコミットを target にして下書きを作る。本文は「作成中」の 1 文）、
  `build`（4 プラットフォームの matrix）、`finalize`（ubuntu。全部成功したときだけ。ファイルを落とし、`SHA256SUMS.txt` を作って上げ、
  Mac と Linux のフォルダから最低の macOS・glibc を読んで本文を書き、`verify` で期待するファイルが全部あることを確かめる）。
- `build` は従来の手順（単体テスト、`scripts/build_binary.sh`、PyInstaller の警告、glibc/macOS の下限、`compare_binary.py` を 9 入力と `-t2`、ライブラリとライセンス）に、
  runner の `uname -m` が期待の値であることの確認、**`.res` の `created by takanawa <version> at` を 10 ファイルで確かめる**手順、
  `lgpl_sources.py`（`--expect`）、詰めたアーカイブを展開して**使い方の文と `README.txt` の版**を確かめる手順を足した。
  `draft_release` のときはアーカイブを Actions の artifact に通さず、`scripts/dev/release_assets.py`（REST API）で下書きに上げる
  （private の Free プランの artifact は 500 MB で、4 つで超えるため）。`draft_release` なしの動きは従来のまま（artifact、`retention_days`）。
- 権限: 全体は `contents: read`。`prepare`・`build`・`finalize` の各ジョブにだけ `contents: write`（下書きに触るため）。
- 名前: `takanawa-<version>-<platform>.tar.gz`（Windows は `.zip`）、中のフォルダは `takanawa_<platform>`。LGPL ソースは
  `takanawa-<version>-<platform>-lgpl-sources.tar.gz`（applesilicon・linux_x86_64・windows_x86_64。linux_arm64 は LGPL のライブラリが無いので無い）。
  名前の一覧は `scripts/dev/release_notes.py` の 1 か所にあり、テストが見ている。
- 補助の script（`scripts/dev/`）: `release_assets.py`（下書きの作成・削除・アップロード・ダウンロード・本文・検査。標準ライブラリだけ。
  テストは偽の API サーバーに向けて走る）、`release_notes.py`（ファイル名・チェックサム・本文）、`macos_floor.py`（Mach-O の `minos`。Linux でも読める）、
  `lgpl_sources.py`（次節）。
- Mac のための直し: `build_binary.sh` が `@MACOS@`・`@VERSION@` を `README.txt` に入れる（`@MACOS@` は Mac の README だけ）。
  Windows の python は `print` で CRLF を書くので、`$(python …)` で取る版と python の版には `tr -d '\r'` を付けた。
  Mac の tar は `COPYFILE_DISABLE=1`（`._*` を作らない）、チェックサムは `sha256sum` が無い Mac では `shasum -a 256`。

## 2. LGPL ソース（`scripts/dev/lgpl_sources.py`）

フォルダの中のファイルのうち LGPL のものを、env の `conda-meta/*.json` の `files` で conda のパッケージに引き（持ち主が 1 つに決まらなければ止まる）、
そのパッケージの `info/recipe/`（conda-build が書き出した `meta.yaml`・パッチ・ビルドの script）と、recipe の `source` の URL から落とした元のソースを、
recipe の sha256 と照らして 1 つの `.tar.gz` にまとめ、`README.txt`（どのファイルがどのパッケージ・ビルドから来たか）を付ける。
`--expect` で、`NOTICE.txt` が名前を挙げたパッケージ以外の LGPL が入っていたり、挙げたのに無かったりしたら止まる。
パッケージ自体は `package_tarball_full_path` にあればそれを、無ければ conda-meta の `url` から落として、conda-meta の sha256 と照らす。
ソースの URL は recipe の順に試し、`http` は `https` も、`ftp.gnu.org` は `ftpmirror.gnu.org` も試す（各 3 回）。

1 回目の実行（2026-12-09）で、3 つの runner が作った・見た結果:

| platform | パッケージ | 版・ビルド | ライブラリのファイル | 元のソース（URL, sha256） | アーカイブ（大きさ, sha256） |
|---|---|---|---|---|---|
| linux_x86_64 | conda-forge `libgcc`（linux-64）、feedstock は ctng-compilers-feedstock の 9130f5e7 | 16.2.0 `ha9f2e26_7` | `libquadmath.so`・`.so.0`・`.so.0.0.0` | `https://ftp.gnu.org/gnu/gcc/gcc-16.2.0/gcc-16.2.0.tar.gz` 071d00a097579e5ef7ce97fc4a9e58e73fd3503c0a013c765c970370a5a53b9b と `https://github.com/madler/zlib/releases/download/v1.3.1/zlib-1.3.1.tar.gz` 9a93b2b7dfdac77ceba5a558a580e74667dd6fede4585b91eefb60f03b72df23（recipe の `zlib2`）、パッチ 4 つ | 193826448 bytes, 2752981dc3f317b467d56fe31c9cbbb1d651dd1baf97324466a420da40747350 |
| windows_x86_64 | conda-forge `libiconv`（win-64）、feedstock は libiconv-feedstock の c7fdcb1b | 1.18 `hc1393d2_3` | `iconv.dll`・`charset.dll` | `http://ftp.gnu.org/pub/gnu/libiconv/libiconv-1.18.tar.gz` 3b08f5f4f9b4eb82f151a7040bfd6fe6c6fb922efe4b1659c66ea933276965e8、パッチ 3 つ | 5124333 bytes, e63c00b471596fe67d5fd025fb39f4379f25d58e38c997ea08a9183a3f55c084 |
| linux_arm64 | なし（`--expect none` が通った。linux-aarch64 の `libgcc` に libquadmath が無い） | | | | |
| applesilicon | conda-forge `libgcc`（osx-arm64）16.2.0 `h3cf6597_7` のはず | | `libquadmath.0.dylib` | 同じ gcc-16.2.0.tar.gz と zlib-1.3.1.tar.gz、パッチは Linux と別（`patches/0001`・`0002`、`macos/0002`〜`0004`、`macos/gcc-16.2.0.diff`） | **まだ作っていない**（4 節） |

- パッケージは `https://conda.anaconda.org/conda-forge/<subdir>/<name>-<version>-<build>.conda`（libgcc linux-64 の sha256 は e031634c3a928f9594eba868bc46ef5230d6571a364a0c63215b06c4563bfcea、
  libiconv win-64 は 35e04e3ddac7720fc7c550a1c9f998604299d6a7bd1f3ec9b2825d825061daa2。conda-meta の値と一致）。
- libgcc の recipe は複数の出力を持つ 1 つの recipe で、出力ごとの `meta.yaml` はパッチ・script を親（`conda-recipe/parent/`）に置いている。アーカイブには `info/recipe/` を丸ごと入れた。
- 古い `NOTICE.txt` が feedstock を `gcc-feedstock` と書いていたのは誤りで、`ctng-compilers-feedstock` が正しい（直した）。
- 下書きから落としたアーカイブの中の 3 つのソース（Linux x86_64 の gcc と zlib、Windows の libiconv）の sha256 は、手元で数えなおして recipe の値と一致した。
- Windows の libiconv の recipe は、Linux・Mac 用のパッチ（`glibc.patch`・`utf_8_mac.patch`）も持つが、win-64 が使うのは `CMakeLists.txt.patch`・`config.h.patch`・`configure.cmake.patch`。

## 3. 1 回目の実行の結果

run 48418128569（`ci/release` の 0150d35、`draft_release=true`）。

- `prepare` 8 秒、成功。下書き `v0.1.0`（id 475895075、target は 0150d35）ができた。
- `linux_x86_64` 6 分 15 秒、`linux_arm64` 5 分 45 秒、`windows_x86_64` 9 分 52 秒、**3 つとも成功**（単体テスト 4142 件・4142 件・4045 件が通り、`compare_binary.py` は 9 入力と `-t2` で `same`、
  `.res` 10 ファイルが `created by takanawa 0.1.0`、詰めたフォルダの使い方の文と `README.txt` が 0.1.0、LGPL ソースを作って下書きに上げた）。
- **`applesilicon` は始まらずに取り消された**: `The configuration 'macos-14-arm64-us-xl' is not supported`（job 148711843622 の annotation）。`runs-on: macos-14` に対する GitHub の返答で、
  ステップは 1 つも走っていない（macOS の分は使っていない）。`finalize` は、`build` が成功でないので走らず、下書きは本文が「作成中」のまま、`SHA256SUMS.txt` が無い。
  なので、Mac の job（`macos_floor.py`・`otool`・`lgpl_sources.py` の Mac の部分・`shasum`・`tar` の Mac 向けの手順）と `finalize` は**まだ一度も実際には走っていない**。
- 下書きに上がったもの（1 回目）: `takanawa-0.1.0-linux_x86_64.tar.gz` 121824322 bytes、`takanawa-0.1.0-linux_arm64.tar.gz` 112499198、
  `takanawa-0.1.0-windows_x86_64.zip` 256040226、`-linux_x86_64-lgpl-sources.tar.gz` 193826448、`-windows_x86_64-lgpl-sources.tar.gz` 5124333。
  アーカイブの sha256（runner のログ）: linux_x86_64 da481bcc…8b03a40、linux_arm64 39a27318…a186cc、windows_x86_64 3d3a0896…c77c257。
- このコンテナで、下書きの `takanawa-0.1.0-linux_x86_64.tar.gz` を落として（大きさ・sha256 が runner のログと一致）、展開し、`scripts/dev/compare_binary.py` で COD 2243923 に走らせた。env 版と同じ結果で、
  `.res` に `created by takanawa 0.1.0`、`.lst` の枠に `Version 0.1.0`。`SHA256SUMS.txt` は（`finalize` が走っていないので）無く、runner のログの値と比べた。

## 4. まだ分かっていないこと

- **最低の macOS**: Mac の job が走っていないので、`macos_floor.py` の実際の値（conda-forge の osx-arm64 の部品の `minos`。多くは 11.0 と思われるが、**測っていない**）は不明。
  `macos_floor.py` は合成の Mach-O のヘッダで試した（`tests/unit/test_macos_floor.py`）だけ。
- Mac の `lgpl_sources.py`: osx-arm64 の libgcc のパッケージの recipe は手元で読んで、パッチの在りかを確かめた。実際に runner で走らせてはいない。
- `macos-14` が使えないのが、この account・プランで macOS の runner が使えないのか、`macos-14` の名前だけなのか（`macos-15`・`macos-latest` など）は、実際に起こさないと分からない（持ち主の判断。上の「止まる条件」）。
