# ENDを省いたSHELXL出力とGaussian併合境界の比較（2026-10-23）

対象は`stage1/qpeaks`の6ccfa99に残るslow失敗9件のうち、
`test_two_gaussian_peaks_bracket_shelxls_merging_distance`の2件だけ。
正本mainのspec v1.23 §2・4.1・8.6・9.1・10、plan、同日のセッション記録と、
この枝の`qpeaks.md` §23を読んで調べた。Fourier、格子、併合閾値、KNOWN、
ピーク比較の合否基準は変更していない。

## 入力のEND欠落ではない

保存出力`out/qpeaks/slow-after-extremum-labels/test_two_gaussian_peaks_bracke[01]/`
と新しい2回の対照を確認した。両方の入力.insは`HKLF 4`の次に`END`がある。
それでもSHELXL 2025/1の出力.resにはENDが無い。HKLF、REMの統計行、
数値の`REM Highest difference peak`、Q1〜Q10の一覧はある。
.lstにはHighest/Deepestの両行と正常完了の`finished at`・`Total elapsed time:`があり、
プロセスの終了コードも0だった。入力へENDを追加して解決するfixtureではない。

| 中心間隔 Å | 入力END | 出力END | 従来q_linesの個数 | 実際のQ個数 | 高さ1超のQ個数 |
|---|---|---|---|---:|---:|
| 0.325 | 有り | 無し | 0 | 10 | 1 |
| 0.326 | 有り | 無し | 0 | 10 | 2 |

0.325では強いQ1の印字高さ1.99、0.326ではQ1/Q2が1.99/1.54。
REMの最高はそれぞれ1.995/1.994、最低-0.342、sigma0.140。
SHELXL自身のFCFから再構成した強い生候補2個の距離は既存の
0.3150/0.3177 Åの検査内で、既存の併合が1個/2個に分かれ、
位置・高さもspec §2の既存比較で合う。失敗はEND必須の読取境界だった。

この入力は長い定数SFAC、L.S.0、WGHT0を使う。別の極値対照でも同じEND欠落を
観察済みだが、どの条件がEND欠落を起こすかは今回特定していない。
生成反射には波長0.71073 Åで使えない高分解能のものもあるが、この試験は
SHELXLが実際に出したFCFを使い、候補数と実距離を先に確かめるため、
生成時のGaussian中心間隔そのものを併合距離として採用してはいない。

## 比較器の例外は明示呼出しに限定

`dev.fourier_check.q_lines`の既定は従来どおりEND後だけを読む。
`q_peaks`や製品経路、通常の比較呼出しもこのまま。
追加した`allow_missing_end=True`を使う実際の呼出しは上の2対照だけで、
終了コード・正常完了行・最高/最低の両行・REM・Q1〜Q10を全て検査する。
Q列が空や途中で終われば、この対照は個数と名前の検査で落ちる。

明示許可時も、実ENDがあればそれを優先する。ENDが無い場合だけ、lexerの
レコードを使ってFRAG外のHKLFの後にある有限数値3個の地図REMを探す。
その直後の連続したQ行だけを読み、別の命令が現れれば止める。
HKLF前の通常Q、FRAG内Q、END前のQ、HKLF後でも地図REM前のQは採らない。
HKLFらしく見える字下げ注釈や継続行、FRAG内HKLFも境界にならない。
空入力、HKLF/地図REMの欠落・逆順、非数値/星の地図REM、切れた地図REMの
単体対照もある。既存のEND前Q誤認防止試験は両オプションで維持した。

このオプション自体は正常終了を証明しない。呼出し側による正常性の確認が前提で、
任意の.insや未確認の.resを読みやすくするための一般的な緩和には使わない。
SHELXLのEND無し出力を製品で再現する変更もしていない。

## 限定検証

- 比較器単体：95 passed、1.33秒。
- 対象SHELXL再比較：2 passed・177 deselected、2.80秒。
- `git diff --check`：異常なし。

SHELXLは`dev.shelxl.run`の鍵経由、1本ずつ、`-t1`・mem2gで実行した。
全体通常914/slow445+9failは再実行しておらず、残る7失敗を解消したとはしない。

再現物はgit対象外の`out/qpeaks/`内：`end-boundary-unit.log`、
`end-boundary-final.log`、`end-boundary-final/`、`end-boundary-summary.json`。
初回限定実行も`end-boundary-targeted.log`と同名ディレクトリへ残した。
