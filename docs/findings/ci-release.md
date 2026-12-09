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
  Mac と Linux のフォルダから最低の macOS・glibc を読んで本文を書き、`verify` で期待するファイルが全部あること・下書きであること・タグが `v<version>` であることを確かめる）。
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
  `lgpl_sources.py`（2 節）。
- Mac のための直し: `build_binary.sh` が `@MACOS@`・`@VERSION@` を `README.txt` に入れる（`@MACOS@` は Mac の README だけ）。
  Windows の python は `print` で CRLF を書くので、`$(python …)` で取る版と python の版には `tr -d '\r'` を付けた。
  Mac の tar は `COPYFILE_DISABLE=1`（`._*` を作らない）、チェックサムは `sha256sum` が無い Mac では `shasum -a 256`。
- 下書きのタグ: 2 回目の実行で分かったこと。下書きは作った直後と `verify` の時点ではタグ `v0.1.0` だったが、`finalize` が本文を PATCH したあと、
  API の `tag_name` が `untagged-<hash>` になっていた（タグの無い下書きを、タグを付けずに編集すると GitHub がそうする）。
  `release_assets.py body` が `tag_name`・`target_commitish`・`name` を本文と一緒に送り直し、読み返して違えばもう一度送り、それでも違えば止まるようにした。
  `finalize` の最後の `verify --tag` が見る。偽の API サーバーでの試験（タグを落とす動きまで真似る）は通る。実際の GitHub での確認は 3 回目の実行。

## 2. LGPL ソース（`scripts/dev/lgpl_sources.py`）

フォルダの中のファイルのうち LGPL のものを、env の `conda-meta/*.json` の `files` で conda のパッケージに引き（持ち主が 1 つに決まらなければ止まる）、
そのパッケージの `info/recipe/`（conda-build が書き出した `meta.yaml`・パッチ・ビルドの script）と、recipe の `source` の URL から落とした元のソースを、
recipe の sha256 と照らして 1 つの `.tar.gz` にまとめ、`README.txt`（どのファイルがどのパッケージ・ビルドから来たか）を付ける。
`--expect` で、`NOTICE.txt` が名前を挙げたパッケージ以外の LGPL が入っていたり、挙げたのに無かったりしたら止まる。
パッケージ自体は `package_tarball_full_path` にあればそれを、無ければ conda-meta の `url` から落として、conda-meta の sha256 と照らす。
ソースの URL は recipe の順に試し、`http` は `https` も、`ftp.gnu.org` は `ftpmirror.gnu.org` も試す（各 3 回）。

runner が実際に見つけて作ったもの（2 回目の実行。Linux x86_64・Windows は 1 回目も同じ）:

| platform | パッケージ（conda-forge） | 版・ビルド | パッケージの sha256 | フォルダの中のライブラリ | パッチ |
|---|---|---|---|---|---|
| applesilicon | `libgcc` osx-arm64 | 16.2.0 `h3cf6597_7` | deacf62bd6cbbe05eb085dd69a2ca120053597c37066d53c8f7cf6815f26e9eb | `libquadmath.0.dylib`・`libquadmath.dylib` | 6 つ: `patches/0001`・`0002` と `patches/macos/0002`・`0003`・`0004`・`gcc-16.2.0.diff` |
| linux_x86_64 | `libgcc` linux-64 | 16.2.0 `ha9f2e26_7` | e031634c3a928f9594eba868bc46ef5230d6571a364a0c63215b06c4563bfcea | `libquadmath.so`・`.so.0`・`.so.0.0.0` | 4 つ: `patches/0001`〜`0004` |
| windows_x86_64 | `libiconv` win-64 | 1.18 `hc1393d2_3` | 35e04e3ddac7720fc7c550a1c9f998604299d6a7bd1f3ec9b2825d825061daa2 | `iconv.dll`・`charset.dll` | 3 つ: `CMakeLists.txt.patch`・`config.h.patch`・`configure.cmake.patch` |
| linux_arm64 | なし（`--expect none` が通った。linux-aarch64 の `libgcc` に libquadmath が無い） | | | | |

- libgcc（Mac・Linux x86_64）の元のソースは 2 つ。gcc-16.2.0.tar.gz: `https://ftp.gnu.org/gnu/gcc/gcc-16.2.0/gcc-16.2.0.tar.gz`、sha256 071d00a097579e5ef7ce97fc4a9e58e73fd3503c0a013c765c970370a5a53b9b（193311409 bytes）。
  zlib-1.3.1.tar.gz（recipe の `zlib2`）: `https://github.com/madler/zlib/releases/download/v1.3.1/zlib-1.3.1.tar.gz`、sha256 9a93b2b7dfdac77ceba5a558a580e74667dd6fede4585b91eefb60f03b72df23。
- libiconv の元のソース: libiconv-1.18.tar.gz、`http://ftp.gnu.org/pub/gnu/libiconv/libiconv-1.18.tar.gz`、sha256 3b08f5f4f9b4eb82f151a7040bfd6fe6c6fb922efe4b1659c66ea933276965e8。
- feedstock: libgcc は ctng-compilers-feedstock の 9130f5e7a99ff6de8041ce7b9542d5454e863689（osx-arm64・linux-64 とも）、libiconv は libiconv-feedstock の c7fdcb1b68d6579a08d0c5dc5f34cbbf38780538。
- 下書きから落としたアーカイブ（Mac・Linux x86_64・Windows）の中のソース（gcc、zlib、libiconv）の sha256 は、手元で数えなおして recipe の値と一致した。
- libgcc の recipe は複数の出力を持つ 1 つの recipe で、出力ごとの `meta.yaml` はパッチ・script を親（`conda-recipe/parent/`）に置いている。アーカイブには `info/recipe/` を丸ごと入れた
  （Mac のアーカイブには gcc 14・15・16 の macOS 用のパッチが `parent/patches/macos/` に入っている。recipe の `source` が使うのは gcc-16.2.0 のもの）。
- 古い `NOTICE.txt` が feedstock を `gcc-feedstock` と書いていたのは誤りで、`ctng-compilers-feedstock` が正しい（直した）。
- Windows の libiconv の recipe は、Linux・Mac 用のパッチ（`glibc.patch`・`utf_8_mac.patch`）も持つが、win-64 が使うのは上の 3 つ。
- アーカイブの大きさ（2 回目）: Mac 194012260 bytes、Linux x86_64 193826442、Windows 5124376。大部分は gcc のソース（`.tar.gz`）。アーカイブの sha256 は作るたびに変わる（`SHA256SUMS.txt` に入る）。

## 3. 実行の記録

1 回目（run 48418128569、`ci/release` の 0150d35、`draft_release=true`）:
- `applesilicon`（`runs-on: macos-14`）は**始まらずに取り消された**: `The configuration 'macos-14-arm64-us-xl' is not supported`（job の annotation）。ステップは 1 つも走っておらず、macOS の分は使っていない。
- Linux x86_64・Linux arm64・Windows は成功（6 分 15 秒・5 分 45 秒・9 分 52 秒）。単体テスト、`compare_binary.py`（9 入力と `-t2` が `same`）、`.res` の `created by takanawa 0.1.0`、
  詰めたフォルダの使い方の文と README の版、LGPL ソースの作成と下書きへの upload が通った。`finalize` は、`build` が成功でないので走らなかった。
- このコンテナで下書きの `takanawa-0.1.0-linux_x86_64.tar.gz` を落とし、大きさ・sha256 が runner のログと一致することを確かめ、展開して `scripts/dev/compare_binary.py` で COD 2243923 に走らせた
  （env 版と同じ結果。`.res` に `created by takanawa 0.1.0`、`.lst` の枠に `Version 0.1.0`）。

2 回目（run 48420792632、`ci/release` の 5304176、`os: macos-15`）: **全ジョブが成功**。

| job | 時間 |
|---|---|
| prepare（draft release） | 8 秒 |
| linux_x86_64 | 5 分 4 秒 |
| linux_arm64 | 5 分 23 秒 |
| **applesilicon（macos-15）** | **5 分 48 秒** |
| windows_x86_64 | 9 分 19 秒 |
| finalize | 51 秒 |

- Mac の job: runner image `macos-15-arm64` 20261130.0572、macOS 15.8.2（`uname -m` は arm64）。単体テスト 4142 件が通り（3 分 3 秒）、`compare_binary.py` は 9 入力と `-t2`
  がすべて `same`、`.res` 10 ファイルが `created by takanawa 0.1.0`、詰めたフォルダ（アーカイブから展開）が 0.1.0 と名乗る。
  課金される macOS の分は 6 分（切り上げ）の 10 倍。
- 下書き `v0.1.0` の assets は 8 つ（SHA256SUMS.txt 746 bytes、Mac のアーカイブ 75953588 bytes、Linux x86_64 121816188、Linux arm64 112497995、Windows 256039859、LGPL ソース 3 つ。2 節）。
  `sha256sum -c SHA256SUMS.txt` が runner で全部 OK。本文は 3 つのフォルダの下限（macOS 11.0、glibc 2.17、glibc 2.17）を含む。
- 2 回目の実行の下書きは、本文を書いたあとタグが `untagged-…` になっていた（1 節。3 回目で直しを確かめる）。

## 4. 最低の macOS（測った値）

**11.0**（`macos_floor.py`、2 回目の実行の Mac の job）。フォルダには Mach-O のファイルが 299 あり、`LC_BUILD_VERSION`（platform 1 = macOS）の `minos` の最高が 11.0
（最も高いものを並べた上位 12 個はすべて 11.0。`sdk` も 11.0）。実行ファイル `takanawa`（PyInstaller の bootloader）、Python の拡張モジュール（`_yaml`、scipy など）、
共有ライブラリのどれも 11.0 より上を求めない。`otool -l` でも同じ数字を job のログに出している（`takanawa`・`_yaml…so`・`_stats_pythran…so` で `minos 11.0`）。
build した runner の macOS（15.8.2）はフォルダの下限に影響しない（部品は conda-forge のビルド済みで、bootloader も PyInstaller が持ってくる）。
下書きの本文と Mac の `README.txt` にこの値（macOS 11.0）が入る。Intel の Mac は対象外（arm64 だけ）。

## 5. まだ分かっていないこと

- 実際の macOS 11 から 14 での動作は確かめていない（runner は macOS 15.8.2）。下限は Mach-O の宣言の読み取りで、動かして確かめた値ではない。
- ダウンロードして quarantine のついた Mac のフォルダで `xattr -dr com.apple.quarantine` が要ること、署名の無い実行ファイルの Gatekeeper の表示は、runner では確かめられない。
- Windows のフォルダに Microsoft の実行時ライブラリが入っていないことの確認は、runner（System32 に実行時ライブラリがある）では見えない（`ci-build.md`）。
