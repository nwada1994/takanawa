# 0.4.0 の残りの調べ（2026-12-13）

issue #9。持ち主の決定（2026-12-13）: 始めていないものは調べだけにして、実装はサブスクを再開してから。ここは shelxl の振る舞い、直す場所、手間の見込み。shelxl は 2025/1。

持ち主が 2026-12-21 に、4 つとも 0.4.0 に入れると決めた（spec D-148）。順は **1. ABIN と HKLF 5 → 2. R_free → 3. Windows 版の縮小 → 4. 一般の双晶（広げてから、ABIN との組）**。済んだものは、それぞれの節にそう書く。

## 1. ABIN と HKLF 5（小さい。半日ほど）

**済んだ（2026-12-22）**: 結果と shelxl との比べ合わせは `hklf5-abin-twst.md` の節「ABIN と HKLF 5」。検査を外しただけでは足りず、`.fab` に無い類の数え方（行ごと、行の指数のまま、`(twin component n)`）、系統消滅の行が A + iB を取らないこと、中心対称で B ≠ 0 のときの共役（`.ins` の SYMM を書かれた順に当てて、最後に着いた操作が反転との積なら共役。HKLF 4 の同じ規則の誤りも直した）を足した。下の文は出発点の見立て。

**shelxl の規則: 行ごとに、その行の指数の A + iB を足す**（反転双晶と同じ）。Fc² = k² Σ xₖ |F(hₖ) + A(hₖ) + iB(hₖ)|²。

- 確かめ（L.S. 0、合成、雑音なし）: 全構造から作ったデータを、原子を 2 つ抜いたモデルと、その 2 原子の `name.fab` で計算させた。P2₁/c・P-1・P2₁・P4 の 2 領域とも、R1 = 0.0000〜0.0001（ABIN を外すと 0.25〜0.37）。
- **takanawa の計算はもうできている**: 止めている検査（下に挙げる）を外しただけの写しで、4 つとも R1 が shelxl と同じ。`native_rows.abin_lines` が行ごとの指数で A + iB を取る。
- 外す検査: `policy._check_abin`（HKLF 5）、`ABIN_NOT_YET` の `BASF`、`job.refine_files` の `ValueError`、`refine.py` の `NotImplementedError`、`native_rows.usable` の `hklf5 and abin_f`。HKLF 5 の policy にも同じ文の検査がもう 1 つある。
- 残る仕事: L.S. ≥ 1 の比べ（微分。反転双晶の ABIN と同じ式なので合う見込み）、`.fcf`（LIST 4・6）、差フーリエの F0 + A + iB、EXTI・TWST との組、`.fab` に無い指数の扱い、調整外の COD。試験は `test_abin.py` と `test_hklf5.py` の入力を合わせれば作れる。

## 2. R_free（`L.S. n -m`。中くらい。1 日ほど）

**済んだ（2026-12-22）**: `rfree.md`。受け付けるのは `-m`（m ≥ 2）、`-1`、正の nrf（ANIS）。Sigma-A の行は、式は決まったが殻は見つからず、近い値を書く（`rfree.md` の 1.8 節）。HKLF 5 と nrf < 0、整数でない nrf、正の nrf と ANIS の一部の組は止める（`rfree.md` の 5 節）。以下は始めの調べ。

`L.S.`・`CGLS` の 2 つめの数 nrf。

| nrf | shelxl の振る舞い（COD 2243923、2244034） |
|---|---|
| 正 | 初めの nrf サイクルは ANIS を掛けない。ANIS の無い入力では何も変わらない |
| 負（−m、m ≥ 2） | 平均したあとの反射を `.fcf` の順（l、k、h の順）に並べ、**m、2m、3m … 番目**を精密化から外す。m = 2・3・7・10・20 で全部この規則。対称心の無い群でも平均後の並びの順で、Friedel の相手とは別々に選ばれる |
| −1 | `.hkl` のバッチの列の負の印を使うはずだが、9 行に 1 行だけ −1 を付けたデータでは 0 本だった（等価な反射の全部に要るのかもしれない。未確認） |

外した反射があるときの出力:

- `wR2 …` の行、GooF、R1、重みの提案、フーリエは、残りの反射だけ。
- 標準出力・`.lst`・`.res` の REM に `R1(Free) = 0.0220 for 97 Fo > 4sig(Fo) and 0.0239 for all 105 data`（R1 の行の**前**）。`.lst` にはその前に `Nfree(I>2sig)` と `Nfree(all)` の 2 行（Σ|Fo−Fc| と ΣFo）。
- `.fcf` には全部の反射を書き、外したものは印が `x`（ふつうは `o`）。
- 最も合わない反射の表に入り、行の頭に `*` が付く。
- L.S. 0 でも同じ。−1 で 0 本のときも `R1(Free) = 0.0000 for 0 …` を書く。

直す場所: `policy`（nrf ≠ 0 の検査）、`job.refine_files`（平均のあとで分ける）、`refine`（最終の統計を 2 組）、`fcf.py` の印、最も合わない反射の表、`listing.py` の 3 行、フーリエの入力。決めること: Flack の対、`Reflection statistics`、`Unique reflections, of which … suppressed` の数え方（shelxl の `.lst` で見る）。

## 3. Windows 版の縮小（中くらい。ランナーで試す時間が要る）

0.2.0 の `takanawa.exe`（254 MB、広げて 743 MB）の中身を `packaging/onefile/pack.py list` で見た。MKL が圧縮後で約 188 MB。

| 案 | 圧縮後に減る量 | 危なさ |
|---|---|---|
| A. 使わない MKL の DLL を抜く: `mkl_scalapack_*`・`mkl_blacs_*`・`mkl_cdft_core`（MPI 用）、`mkl_tbb_thread`・`tbb*`・`hwloc`（別のスレッド層）、`mkl_sequential`、`mkl_vml_*`（ベクトル関数） | 約 55 MB（254 → 約 200） | 小さい。MKL は DLL を実行時に名前で開くので、抜いてよいかは試験で確かめる。スレッド層は `MKL_THREADING_LAYER=INTEL` に固定する |
| B. A に加えて、CPU 別の部品を AVX2 と既定だけにする（`mkl_avx512`・`mkl_avx10`・`mkl_mc3` を抜き、`MKL_ENABLE_INSTRUCTIONS=AVX2`） | さらに約 52 MB（→ 約 145） | 中。AVX-512 の機械で遅くなる。部品が無いと MKL は落ちるので、古い CPU での動きを見る要がある |
| C. OpenBLAS に替える | → 約 60 | 大。EPYC 9V45（Zen 5）で落ちた原因が未解明（`ci-build.md` 4 節。`OPENBLAS_CORETYPE=Haswell` でも落ちた） |
| D. ICU と sqlite3 を抜く（**4 つの OS とも**）。`icudt79.dll` 33.6 MB などは sqlite3 が引き込む。takanawa は sqlite3 を使わない | 約 19 MB（Mac・Linux も 13〜19 MB 小さくなる） | 小さい。`takanawa.spec` の `excludes` に `sqlite3` を足し、ICU の DLL が残らないか見る |

**D と A は済んだ（2026-12-22。ブランチ `feat/smaller-files`。場所は `ci-build.md` の 13 節）**: Windows の実行ファイルは 254 → 179 MB（広げたあと 743 → 536 MB）、Linux x86_64 は 121 → 105 MB、arm64 は 112 → 95 MB、Mac は 75 → 59 MB。出力は前の実行ファイルとバイト単位で同じ（13 入力）で、時間も変わらない。B（AVX-512・AVX10 の部品）と C（OpenBLAS）はしていない。Windows で減った 76 MB は表の見込み（A 約 55 MB、D 約 19 MB）どおり。広げたあとでは MKL の部品が 152 MB、ICU が 50 MB（`icuuc.dll` と `icuuc79.dll` のように同じ大きさのものが 2 組入っていた）。

おすすめは **D と A を先に**（254 → 約 180 MB。計算の部品は替えないので、危なさは小さい）。C を試すなら、まだ試していない仮説は、(1) スレッドを 1 本にする（0.2.0 からは takanawa のカーネルが BLAS を 1 スレッドずつ呼ぶので、落ちた `A.T @ A` の形はもう主な道ではない）、(2) OpenMP 版の libopenblas、(3) 新しい版。ランナーの CPU は選べないので、Zen 5 を引くまで何度か回す。

## 4. ABIN と一般の双晶（ABIN の分は小さいが、その前の壁が大きい）

**済んだ（2026-12-22〜23）**: 一般の双晶を広げた（5a。`twin.md` の最初の「0.4.0 で広げた分」）と、ABIN と組めるようにした（5b。同じ `twin.md` の「ABIN と一般の双晶（0.4.0、5b）」）。以下は始めの調べ。

**ABIN の規則は同じ**: 成分ごとに自分の指数の A + iB。P4（`0 1 0 1 0 0 0 0 -1 2`）、P2₁・P2₁/c・P-1（メロヘドリーでない 2 回軸、β = 90°）の 4 つで、shelxl の `.fcf` の Fc² と誤差 0.0000。「h の A + iB を両方に足す」「1 つめだけに足す」「足さない」は合わない（0.12〜0.52）。

**壁は一般の双晶そのもの**: takanawa が受け付ける一般の双晶は、確かめた 2 つの形だけで（`policy.is_verified_general_twin`、D-105）、対称心のある群はすべて止まる。ABIN との組を使えるようにするには、先に一般の双晶を広げて比べる仕事（法則の種類、対称心のある群、L.S. 0、n ≥ 3、n < 0）が要る。1〜2 日。

## 調べに使った入力
git の外（`out/next/`、Mac だけ）。`rfree.py`・`rfree2.py`（R_free）、`abin.py`（一般の双晶と ABIN）、`abin5.py`（HKLF 5 と ABIN）、`trial.py`・`trial2.py`（検査を外した写し）。どれも 50 行ほどで、上の説明から作り直せる。
