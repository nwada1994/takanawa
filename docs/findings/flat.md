# FLAT（step 15-2）前半の観測

2026-10-28、SHELXL 2025/1。公開 [SHELXL マニュアル](https://shelx.uni-goettingen.de/shelxl_html.php) の FLAT・DEFS は、三角錐の CHIV と同じ体積を 0 に近づけ、σ は Å³、既定値は DEFS の第２値と説明する。以下の micro は調整用であり、収束後の合否ではない。保存済み `restraints-survey.md` §3・5・6 と同じ入力を参照。新しい観測は `PYTHONPATH=src ~/claude/takanawa/env/bin/python scripts/dev/probe_flat_observe.py`、追加分は同コマンドに `n8 riding special all_res` を指定。`out/flat/observe/` に保存、shelxl は逐次１本、鍵、-t1、2g。全件 L.S. 0。後者の実行は results.json を上書きするため個別の .lst を参照。

## 定義と縮退

仮説は先頭３原子を共通とする、連続４原子、最小二乗平面の３つ。保存済み flat4/flat5 の代表 .2871 と５原子の rms .2440 は、先頭３原子と後続各原子の三重積の rms .243988 と一致し、他２案（.203159、.039729）は不一致。`n6` は３行・rms 2.5694、`shuffled` は３行・rms 4.5191、`n8` は５行。表示上の代表は n6 の C1 C2 C3 C6 4.4370、shuffled の C5 C3 C1 C6 7.8180。三重積そのもの、目標 0、数 N−3 を支持。n8 は UNIT と原子数の不一致の警告があり、数以外の実証には使わない。符号は目標 0 のため正規方程式では反転しても同じ。

`collinear` では先頭３原子をほぼ一直線にすると２行のまま rms 0.0000、基底の選び直しを支持しない。`duplicate_atom` は先頭に同じ原子を２度書いて２行、rms 0。`short` は３原子で０行。いずれも FLAT についての警告は見当たらない。近傍を含む一般の縮退条件の範囲は未確認。

## σ と重み

`defs` は DEFS .03 .2 で .2、`sigma` は .03。`zero`、`negative`、`floor`（.00001）は実効 .0001、２行、Restrained GooF 26.908。通常の .1 では .652。負の絶対値を使う仮説と下限なしは不支持。

`scripts/dev/probe_flat_weight.py`（`PYTHONPATH=src ~/claude/takanawa/env/bin/python scripts/dev/probe_flat_weight.py`、`out/flat/weight/`）は２体積の解析微分を使う独立の１サイクル予測。中心対称 MERG2、非中心対称 MERG2/3 で、Q/n の最大印字値差はそれぞれ 5.02e−6、5.06e−6、4.99e−6。単位重みは .00139、.000547、.000995、非中心 MERG2 の Q/nF は .00199。Q/n と 1/σ² を支持し、DFIX の入口と食い違わない。これらには NPD 警告があるため、収束後の一致は別に試験する。su は未確認。

## 名前・表示

`residue` と `all_res` は１残基の class と * で２行、`range` は C1 > C5 で２行。保存済み reverse は逆向きの `<` を拒否、res_crossrange は残基をまたぐ範囲を観測。`eqiv` は指定像で２行、`part` は明示した異なる PART の原子も２行、`riding`、`special` は２行。これらは行数の観測であり展開の一般化や微分の検証ではない。`duplicate` は同じ命令２回で４行。複数残基、同名 PART、riding・特殊位置の独立変数への微分は未確認。

MORE 3 の Disagreeable 表は１命令について代表１行、Observed と Target が空、Error は最大絶対体積、Sigma は実効値、名前は先頭３原子と最大体積の原子。n6 と shuffled は他にも大きな体積がある場合 `etc.` が付いた。表示しきい値と同値時の選択は未確認。Summary は Number が N−3、rms sigma は各行の実効 σ の rms、rms deviation は各体積の rms。表の実装は対象外。

## 未完了

独立変数の有限差分（EQIV・riding H・特殊位置）、８原子の体積の数値照合、表示しきい値、収束後の shelxl 比較と su、調整外 COD、全体試験は未実施。未検証の展開はエラーで扱う必要がある。

## 実装と途中の検証

自前の `Rows` は共通の体積・微分を使い、各体積に 1/σ² を与える。`DisplayRow` は各命令の最大絶対体積の四面体と元の命令を保持。既存の iotbx FLAT 経路を外した。PART を含む選択、H、特殊位置は未検証として拒否する。通常・EQIV の独立変数有限差分は `tests/unit/test_flat_rows.py` で通過。L.S. 0 と収束した非中心 micro の数と統計量は `tests/shelxl/test_flat.py` の２試験で一致。単体試験全体 1709 passed（通常、2026-10-28）。

`probe_flat_final.py` の micro 12 件のうち10件は双方収束・基準内。非中心の６原子２件は不収束（shelxl 最終 shift/su 2.669、2.442）で除外。独立 COD 芳香環は 1566848、1567881、1570100、1569379、2023204、2023294 の６件が双方収束し §2 内、いずれも FLAT ３行。後２件は 14-1・14-2・15-1 の指定構造群以外。各 Restrained GooF は順に 0.985、1.047、1.055、1.055、1.207、1.076（shelxl 印字）。1573263 は最終 shift/su .002 で除外。1572657 は条件に合う６員環を自動選択できず候補止まり。比較の詳細は `out/flat/final/takanawa/<case>/comparison.json`。出力 su の粗い丸めで 1% を判定できないものは従前の §2 の印字精度規則を使う。

`probe_flat_parity.py` は main のアーカイブと比較し、FLAT を除いた restraint なし、DFIX、DANG、SADI、CHIV、2333601、2506278 の .res がバイト単位で一致（作成日時固定、前５件は５サイクル、後２件は１サイクル）。`probe_flat_2333601.py` は SAME と ACTA を双方から除き、元の FLAT と他の restraint を保持して30サイクル。shelxl は restraint 422、最終 shift/su が 0.1 を超えて不収束。takanawa は restraint 440。Restrained GooF は小数 2 桁目で違う。既存 iotbx restraint を含むため、この数の差の原因は未調査。比較器は shelxl のパラメータ印字不足を検出し、座標・su を合格扱いにしなかった。この構造は不収束として合否外。

通常の全体試験、残基・EQIV の収束比較、８原子・riding H・特殊位置の独立変数有限差分、FLAT の有無での最終値の違い、表しきい値は未完了。

## 追加の検証（2026-10-28）

`probe_flat_final.py --cases centric_n7 centric_n8 centric_residue centric_eqiv` は全４件が双方収束し §2 内、行数は順に４、５、２、２。７・８原子の各行と EQIV は独立変数への有限差分で一致。riding H は smtbx の固定軸の接空間、特殊位置はその Jacobian に沿った有限差分で体積微分が一致（`tests/unit/test_flat_rows.py`）。ただし riding の再理想化を含む真の微分は既存の smtbx 近似と異なる可能性があり、H・特殊位置の製品入力はまだ拒否する。FLAT のある収束結果は、同じ micro から FLAT を除いた結果と座標が異なることを `tests/shelxl/test_flat.py` で確認。

８原子観測の先頭３原子を共通にした５体積は −.2871、.1914、4.4370、1.5921、.8352 Å³、rms 2.146549 で shelxl の 2.1466 に一致。`probe_flat_observe.py threshold2 threshold3 threshold4` は既定 MORE で 1.91σ には表なし、3.02σ と 4.10σ には表あり。正確な境界は未確認。

通常の全体試験は修正前に 2948 passed、3 failed、18 skipped、516 deselected、1 xfailed（2043.49 秒）。失敗は旧 iotbx の FLAT proxy と自前の行の比較１件、および FLAT PART を製品で拒否することに伴う名前解決試験２件。旧経路との同一性試験から両方の FLAT を除き、名前解決試験は対象２件のみ行 compiler を差し替えて resolver を直接検証し、製品の PART 拒否は維持した。３件の再実行は 3 passed。全体試験の再実行は別途記録する。

## main 取り込み後の確認（2026-10-29）

`origin/main` 267836e を取り込んだ。FLAT がある場合は表・Summary をともに省略して警告１回とし、iotbx 経路の restraint が同時にあればその警告を優先する。FLAT 単独、DFIX 併用、SIMU 併用の単体試験で確認。未確認の複数残基への展開、残基をまたぐ選択、同名 PART（EQIV で最初の原子だけを選ぶ場合を含む）、元素・LAST 選択をエラーにした。１残基の class と明示 EQIV は収束比較で確認済み。`*` と範囲の L.S. 0 観測は上の「名前・表示」、収束比較は下の追試を参照。H、特殊位置、PART も引き続き拒否する。

`probe_flat_counts.py` は 2333601 から ACTA・SAME を除き、同じ DISP・L.S. 0 で FLAT の有無を比較した。命令は５原子（２行）、４原子（１行）、４原子（１行）。shelxl は FLAT あり 421、なし 417、takanawa は 439、435 で、両者の FLAT の差は４、残りの差は 18。30 サイクルの 422/440 との差は L.S. 0 の数え方を区別して記録する。`restraint-names.md` の Summary（FLAT 4、全体 421）は shelxl の観測であり、main 側の takanawa の数や差 18 を直接示すものではない。差 18 はこのブランチでの L.S. 0 比較から得た FLAT 以外の差で、仮 iotbx 経路を含む。個々の原因は今回特定していない。

`probe_flat_parity.py` は取り込み先 267836e の `git archive` を `out/flat/merged-main` に展開し、`restraint_table_parity_runner.py` で両方のソース位置を検証した。FLAT なし、DFIX、DANG、SADI、CHIV、2333601、2506278 の７入力で、時刻固定の .res・.fcf はバイト単位で一致し、.lst の Disagreeable 表と Summary も一致した。DFIX・DANG・SADI はそれぞれ６組の表を比較し、CHIV・両 CCDC 入力では双方とも警告して表を省略。CCDC 入力は ACTA・SAME・FLAT を除いた１サイクル。

## 収束比較の印字値の差

下表の最大差/su と su の相対差は保存した双方の印字値から計算した参考値。shelxl の su の印字は粗く、相対差だけでは 1% 判定できない。合否は印字精度を考慮した比較器の全項目で判定する。調整用 micro はいずれも非極性または中心対称、COD は調整外・非極性。

| 入力 | 調整 | 収束 | restraint 数 | Restrained GooF | 最大座標・U 差/su | 最大 su 相対差（印字） | 判定 |
|---|---|---|---:|---:|---:|---:|---|
| 1566848 | 外 | 双方 | 3 | 0.985 | 0.006494 | 7.50% | 合格 |
| 1567881 | 外 | 双方 | 3 | 1.047 | 0.002941 | 15.00% | 合格 |
| 1569379 | 外 | 双方 | 3 | 1.055 | 0.002941 | 8.33% | 合格 |
| 1570100 | 外 | 双方 | 3 | 1.055 | 0 | 8.33% | 合格 |
| 1573263 | 外 | 不収束 | 3 | 1.31 | — | — | 合否外 |
| 2023204 | 外 | 双方 | 3 | 1.207 | 0 | 4.17% | 合格 |
| 2023294 | 外 | 双方 | 3 | 1.076 | 0.003704 | 7.50% | 合格 |
| centric_all_res | 用 | 双方 | 2 | 0.923 | 0 | 2.50% | 合格 |
| centric_range | 用 | 双方 | 2 | 0.923 | 0 | 2.50% | 合格 |
| centric_eqiv | 用 | 双方 | 2 | 0.923 | 0 | 2.50% | 合格 |
| centric_m2_defs | 用 | 双方 | 2 | 0.922 | 0.004762 | 2.50% | 合格 |
| centric_m2_n4 | 用 | 双方 | 1 | 0.923 | 0.005 | 2.50% | 合格 |
| centric_m2_n5 | 用 | 双方 | 2 | 0.923 | 0 | 2.50% | 合格 |
| centric_m2_n6 | 用 | 双方 | 3 | 1.355 | 0 | 2.50% | 合格 |
| centric_n7 | 用 | 双方 | 4 | 1.081 | 0 | 2.27% | 合格 |
| centric_n8 | 用 | 双方 | 5 | 1.079 | 0 | 1.79% | 合格 |
| centric_residue | 用 | 双方 | 2 | 0.923 | 0 | 2.50% | 合格 |
| nonpolar_m2_defs | 用 | 双方 | 2 | 0.929 | 0.00216 | 1.16% | 合格 |
| nonpolar_m2_n4 | 用 | 双方 | 1 | 0.93 | 0 | 1.25% | 合格 |
| nonpolar_m2_n5 | 用 | 双方 | 2 | 0.931 | 0 | 1.28% | 合格 |
| nonpolar_m2_n6 | 用 | 不収束 | 3 | 1.45 | — | — | 合否外 |
| nonpolar_m3_defs | 用 | 双方 | 2 | 0.866 | 0 | 1.67% | 合格 |
| nonpolar_m3_n4 | 用 | 双方 | 1 | 0.867 | 0.003333 | 1.67% | 合格 |
| nonpolar_m3_n5 | 用 | 双方 | 2 | 0.868 | 0.003067 | 1.67% | 合格 |
| nonpolar_m3_n6 | 用 | 不収束 | 3 | 1.595 | — | — | 合否外 |

main 取り込み後の通常（not slow）全体試験の初回は 2987 passed、1 failed、18 skipped、516 deselected、1 xfailed、6 warnings、2410 秒。失敗した `res_crossrange` は resolver の挙動を調べる既存試験が製品の新しい拒否に当たったもの。既存 PART ケースと同じく resolver の試験時のみ FLAT compiler を差し替え、製品の拒否は `test_unverified_expansion_rejected` で別に検証する。修正後の該当 shelxl 試験は 1 passed。

修正後の通常（not slow）全体試験 `PYTHONPATH=src ~/claude/takanawa/env/bin/python -m pytest -q -p no:cacheprovider` は 2988 passed、18 skipped、516 deselected、1 xfailed、6 warnings、2292.62 秒（38 分 12 秒）、失敗 0。ログは `out/flat/pytest-merged-final.log`。

## レビュー後の追試（2026-10-29）

`origin/main` の CHIV 表対応を取り込み、CHIV と FLAT の併用でも FLAT の警告１回で表と Summary を省略する単体試験を追加した。

L.S. 0 の名前解決・行数の観測とは別に、`probe_flat_final.py --cases centric_all_res centric_range` で、中心対称 micro の `RESI 1 LIG` に対する `FLAT_* .1 C1 C2 C3 C4 C5` と、既定残基に対する `FLAT .1 C1 > C5` を各 L.S. 100 で比較した。いずれも双方収束（最終 shift/su は shelxl 0.000、takanawa 4.70e−13）、restraint ２行、shelxl の Restrained GooF 0.923、印字値の最大座標・U 差/su 0、§2 合格。明示 RESI 内の無修飾範囲は、命令を RESI の前または直後に置いた試行で shelxl が原子を解決せず、収束比較の証拠には含めない。

CHIV 表対応の main 取り込みとレビュー修正後、通常の全体試験（`PYTHONPATH=src SHELXL_MEM=2g ~/claude/takanawa/env/bin/python -m pytest -q -p no:cacheprovider`）は 3008 passed、18 skipped、516 deselected、1 xfailed、6 warnings、1668.97 秒、失敗 0。ログは `out/flat/pytest-review-final.log`。
