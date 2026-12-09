# 段階 2 の差分試験（step 19-4）

## 調査の経過

2026-11-03。spec v1.64 の §5 では EXYZ・EADP は段階 3、
EXTI・SWAT・TWIN・BASF は段階 4 のエラー側。生成器は seed を
固定してセル、対称操作、2〜5 種の restraint と観測反射を作る。
未対応命令は別に記録する。入力と出力は `out/differential-stage2/`
以下でプログラムごとに分ける。以下は調査中の記録。最終集計と未確認事項は末尾に示す。

既存の `test_restraint_combinations.py` は 6 passed（35.54 秒）。

最初の seed 0〜5 の L.S. 0 を試行。seed 1・3 は WGHT に含めた
`3.0D-2` を shelxl が `3.0 -2` と解釈し、takanawa の 0.03 と
異なる重みを用いた。入力の字句の差の候補として、収束後と、数字の
書式だけを変えた対照を確かめる。seed 5 は DELU と自動認識された
特殊位置の組み合わせで takanawa が未検証として止まったため、
生成器の範囲分類に反映が必要。UNIT の数と L.S. 0 の比較件数の
集計に生成器の誤りがあり修正した。

seed 1 の L.S. 100 では双方収束し、restraint 数 15/15、比較器の
失敗は 215 件。`WGHT 3.0D-2 .50` だけを `WGHT .03 .50` に変えた
対照は双方収束、188 項目比較、失敗 0、restraint 15/15。SHELXL の
.res に前者は `WGHT 3.000000 -2.000000 0.500000` と出力され、
takanawa は Fortran の指数として解釈した。現行 spec §4.2 は D 指数を
受け付けると定めているため、仕様を変更せず候補として記録する。

座標を seed ごとにわずかに変えた再試行（L.S. 100、seed 0〜11）では、
3、4、6、7、8、9 が双方収束、失敗 0、restraint 数一致。seed 1 は
D 指数の差。seed 2 は双方未収束。seed 5・11 は意図せず特殊位置と
SAME が重なった生成器の不備。seed 0・10 の CGLS は shelxl の
収束判定とパラメータ表の読み取りが既存比較器ではできておらず、
合否未判定。表示上のセル内容警告も要確認。

範囲外の seed 0〜20 を実行し、全 21 件で takanawa は停止した。
EXYZ・EADP・SPEC・MOVE・EXTI・SWAT・TWIN・BASF・MERG 0/1/4・
OMIT 正値・WGHT c・BUMP・LIST 3・負の L.S. は未対応として拒否し、
対応する shelxl は完走。HKLF 5 は反射が HKLF 4 の形のため shelxl も
形式エラー。ACTA は偶然の CGLS 併用で shelxl も拒否、AFIX 12 は
不正な AFIX 群として双方エラー、長い SFAC も数が不足し shelxl は
エラー。これらは妥当な未対応入力の検証としては数え直す必要がある。

## 収束試行の途中結果（L.S./CGLS 100）

先行の L.S. 0 は別世代の座標を含むため、この表には含めない。未収束の比較器の失敗は収束後の差とは数えない。CGLS は判定保留。

| seed | 晶系 | restraint | 数 SHELXL/takanawa | 収束 | 比較器の失敗 | 状態 |
|---:|---|---|---:|---|---:|---|
| 0 | triclinic | SIMU, DANG, CHIV | 8/8 | 未収束・未判定 | 1 | 判定保留 |
| 1 | monoclinic | DFIX, SAME, CHIV, ISOR | 16/16 | 双方収束 | 217 | D 指数 |
| 2 | orthorhombic | CHIV, SIMU, DFIX, DELU, RIGU | 12/12 | 未収束・未判定 | 48 | 判定保留 |
| 3 | tetragonal | DFIX, DANG, SADI, DELU, SIMU | 10/10 | 双方収束 | 0 | 収束後一致 |
| 4 | hexagonal | FLAT, SADI, SIMU, CHIV | 9/9 | 双方収束 | 0 | 収束後一致 |
| 5 | — | — | — | — | — | 生成または実行エラー |
| 6 | triclinic | SAME, DANG, DELU, SADI | 11/11 | 双方収束 | 0 | 収束後一致 |
| 7 | monoclinic | DFIX, FLAT, SAME, SIMU, DANG | 17/17 | 双方収束 | 0 | 収束後一致 |
| 8 | orthorhombic | RIGU, DELU, DANG, ISOR, SADI | 12/12 | 双方収束 | 0 | 収束後一致 |
| 9 | tetragonal | DELU, DANG | 2/2 | 双方収束 | 0 | 収束後一致 |
| 10 | hexagonal | RIGU, SADI, SIMU, ISOR | 16/16 | 未収束・未判定 | 6 | 判定保留 |
| 11 | — | — | — | — | — | 生成または実行エラー |
| 12 | triclinic | CHIV, ISOR | 7/7 | 双方収束 | 0 | 収束後一致 |
| 13 | monoclinic | DANG, SIMU, RIGU | 10/10 | 未収束・未判定 | 219 | D 指数 |
| 14 | orthorhombic | SADI, CHIV, SIMU | 8/8 | 未収束・未判定 | 4 | 判定保留 |
| 15 | tetragonal | FLAT, SIMU, DELU, DANG | 9/9 | 未収束・未判定 | 1 | 判定保留 |
| 16 | hexagonal | RIGU, SAME | 12/12 | 未収束・未判定 | 3 | 判定保留 |
| 17 | — | — | — | — | — | 生成または実行エラー |
| 18 | triclinic | SAME, CHIV, FLAT, DELU | 11/11 | 双方収束 | 0 | 収束後一致 |
| 19 | monoclinic | DANG, CHIV, RIGU | 5/5 | 双方収束 | 0 | 収束後一致 |
| 20 | orthorhombic | ISOR, DELU, DANG, SAME | 16/16 | 未収束・未判定 | 6 | 判定保留 |
| 21 | tetragonal | SAME, RIGU, DFIX, SADI, SIMU | 19/19 | 双方収束 | 0 | 収束後一致 |
| 22 | hexagonal | SAME, SIMU | 15/15 | 双方収束 | 0 | 収束後一致 |
| 23 | — | — | — | — | — | 生成または実行エラー |
| 24 | triclinic | SIMU, RIGU, DANG, ISOR, SADI | 17/17 | 双方収束 | 0 | 収束後一致 |
| 25 | monoclinic | CHIV, ISOR, RIGU | 10/10 | 未収束・未判定 | 6 | D 指数 |
| 26 | orthorhombic | SADI, SAME, FLAT | 10/10 | 双方収束 | 0 | 収束後一致 |
| 27 | tetragonal | RIGU, ISOR | 9/9 | 双方収束 | 0 | 収束後一致 |
| 28 | hexagonal | SADI, CHIV, SIMU | 8/8 | 双方収束 | 0 | 収束後一致 |
| 29 | — | — | — | — | — | 生成または実行エラー |
| 30 | triclinic | CHIV, DANG, DELU, DFIX | 4/4 | 未収束・未判定 | 1 | 判定保留 |
| 31 | monoclinic | ISOR, FLAT, CHIV, SADI, RIGU | 12/12 | 双方収束 | 0 | 収束後一致 |
| 32 | orthorhombic | SIMU, FLAT, RIGU | 10/10 | 未収束・未判定 | 35 | 判定保留 |
| 33 | tetragonal | DFIX, DELU, SIMU, SADI, RIGU | 12/12 | 双方収束 | 0 | 収束後一致 |
| 34 | hexagonal | CHIV, DFIX, DELU, DANG | 4/4 | 未収束・未判定 | 4 | 判定保留 |
| 35 | — | — | — | — | — | 生成または実行エラー |
| 36 | triclinic | DELU, SADI, DANG | 3/3 | 双方収束 | 0 | 収束後一致 |
| 37 | monoclinic | DANG, DELU | 2/2 | 未収束・未判定 | 218 | D 指数 |
| 38 | orthorhombic | DELU, CHIV, FLAT | 3/3 | 未収束・未判定 | 17 | 判定保留 |
| 39 | tetragonal | SIMU, DANG, RIGU, FLAT | 11/11 | 双方収束 | 0 | 収束後一致 |
| 40 | hexagonal | DANG, SIMU, ISOR, SAME | 22/22 | 未収束・未判定 | 1 | 判定保留 |
| 41 | cubic | DANG, DFIX | 2/2 | 未収束・未判定 | 221 | 判定保留 |
| 42 | triclinic | SADI, DELU | 2/2 | 双方収束 | 0 | 収束後一致 |
| 43 | monoclinic | SADI, DANG, SAME, SIMU, FLAT | 17/17 | 双方収束 | 0 | 収束後一致 |
| 44 | orthorhombic | DANG, CHIV, SAME | 10/10 | 双方収束 | 0 | 収束後一致 |
| 45 | tetragonal | SAME, DELU | 9/9 | 未収束・未判定 | 1 | 判定保留 |
| 46 | hexagonal | DELU, RIGU | 4/4 | 未収束・未判定 | 0 | 判定保留 |
| 47 | — | — | — | — | — | 生成または実行エラー |
| 48 | triclinic | SADI, RIGU | 4/4 | 双方収束 | 0 | 収束後一致 |
| 49 | monoclinic | DELU, ISOR, CHIV, SADI, RIGU | 12/12 | 未収束・未判定 | 220 | D 指数 |
| 50 | orthorhombic | DANG, SAME, ISOR, DELU, RIGU | 19/19 | 未収束・未判定 | 1 | 判定保留 |
| 51 | tetragonal | CHIV, SIMU | 7/7 | 双方収束 | 0 | 収束後一致 |
| 52 | hexagonal | SIMU, RIGU, CHIV | 10/10 | 双方収束 | 0 | 収束後一致 |
| 53 | — | — | — | — | — | 生成または実行エラー |
| 54 | triclinic | SIMU, CHIV, SADI, DFIX, ISOR | 15/15 | 双方収束 | 0 | 収束後一致 |
| 55 | — | — | — | — | — | 生成または実行エラー |
| 56 | — | — | — | — | — | 生成または実行エラー |
| 57 | tetragonal | SAME, SADI, CHIV, DANG | 11/11 | 双方収束 | 0 | 収束後一致 |
| 58 | hexagonal | ISOR, DFIX, DANG, DELU, SAME | 19/18 | 未収束・未判定 | 26 | 判定保留 |
| 59 | — | — | — | — | — | 生成または実行エラー |
| 60 | triclinic | CHIV, SAME, DFIX | 10/10 | 未収束・未判定 | 1 | 判定保留 |
| 61 | monoclinic | SIMU, SAME, ISOR, FLAT, SADI | 22/22 | 双方収束 | 219 | D 指数 |
| 62 | orthorhombic | FLAT, DANG, ISOR | 8/8 | 未収束・未判定 | 3 | 判定保留 |
| 63 | tetragonal | SAME, SADI | 9/9 | 双方収束 | 0 | 収束後一致 |
| 64 | hexagonal | DANG, SADI | 2/2 | 双方収束 | 0 | 収束後一致 |
| 65 | — | — | — | — | — | 生成または実行エラー |
| 66 | triclinic | CHIV, DANG | 2/2 | 双方収束 | 0 | 収束後一致 |
| 67 | monoclinic | DELU, CHIV | 2/2 | 未収束・未判定 | 4 | 判定保留 |
| 68 | orthorhombic | DFIX, DANG, SADI, CHIV | 4/4 | 双方収束 | 0 | 収束後一致 |
| 69 | tetragonal | FLAT, SADI, SIMU | 8/8 | 双方収束 | 0 | 収束後一致 |
| 70 | hexagonal | RIGU, ISOR | 9/9 | 未収束・未判定 | 1 | 判定保留 |
| 71 | — | — | — | — | — | 生成または実行エラー |

固定 seed 3・4・6・7・8 の L.S. 0・100 は新規の試験として追加し、
10 passed（36.37 秒）。次の seed 群には PART・FVAR・SUMP と RESI を
加える。CHIV と PART の併用は現行の拒否範囲なので除く。

新しい PART/FVAR/SUMP・SAME・RIGU・FLAT の seed 102 の L.S. 0 は、
restraint 数が 12/13、Restrained GooF が 1.899/4.457 と異なった。
数の不一致は収束前であっても対象とし、各命令を外した対照で調べる。

対照では SAME だけを外すと 5/5、RIGU・FLAT・SUMP を一つずつ
外しても差が残る。SAME と PART のみに縮めた L.S. 0 は 7/8、PART を
外すと 8/8。後者の収束試行は cycle 4 で負の占有率になり、既定の
保護で takanawa が止まるため収束後は未判定。

原因は `SAME C7 > C12` の範囲展開が、先頭 C7 の PART 1 と互換でない
途中の PART 2 の C8 を先に除外し、その後の複数 PART の拒否に届かない
こと。複数 PART を含む SAME 範囲を絞り込み前に拒否する修正と単体試験を
加えた（既存の未検証形の拒否、仕様の拡大はしない）。
`tests/unit/test_same_rows.py` は 28 passed。最小の再現入力と反射は
`out/differential-stage2/controls/shelxl/minimal/` に保存。

修正後、既存の SAME・restraint の名前解決の SHELXL 試験は
189 passed、1 deselected（6 分）。L.S. 0 の seed 0〜71 の一括結果は
`out/differential-stage2/` に保存。CGLS の最終 su の比較は依然未対応。

HFIX 13・23・43・137 と DFIX・DANG を持つ P1 の合成入力を追加で
調査。L.S. 100 は双方収束、restraint 数 5/5。AFIX 137 の H 3 原子は
位置集合としてほぼ一致するが、名前が環状に入れ替わり、名前ごとの
比較では約 1.568 Å の差。一般位置の名前の入れ替わりは spec §2 の
例外ではない。極性 P1 の su の差は I-9 として扱う。L.S. 0 は
初期 H 位置が異なり R 等 5 件不一致。各 HFIX を外した対照を実施する。

HFIX の対照: 13・23・43 を外し 137 だけにしても名前の循環が残る。
DFIX・DANG も外して残る。137 を外すと H の名前の差は消える。
P1 の原点と su は I-9 の影響を含み、座標差の個々の解釈は未確定。
HFIX 13・23・43・137 の合成群を seed 200 以降に追加した。

PART・FVAR・SUMP を含む seed 111・114 と、RESI を含む seed 103・118
は双方収束、restraint 数一致、失敗 0。seed 102 は修正後に期待どおり
複数 PART の SAME として拒否された。

固定 seed 8 個の L.S. 0・100 の試験は 16 passed（54.36 秒）。
立方晶の seed は特殊位置と過近接に偶然入るものが多かったため、
seed 120 以降では分子全体を seed から決まる並進で移し、対称像との
過近接を避ける生成を試す。

立方晶の並進のみでは配置が見つからず、小さい原子ごとの揺らぎを
加えた。seed 137・143・149 の L.S. 0 は restraint 数一致・失敗 0。
seed 125・131 は CHIV の未検証の配位数として拒否された。

立方晶 seed 137・143・149 の L.S. 100 は、いずれも NPD を伴い
双方未収束。seed 137 は初期スケールを観測値に合わせても SHELXL が
REFINEMENT UNSTABLE で停止し、最終値の合否には使えなかった。

追加の seed 72〜99 の収束試行を記録した。ここまで保存された L.S. 100
123 試行のうち、双方収束・比較失敗 0 は 51 件、生成・実行の例外は
25 件。双方収束後の不一致 4 件は D 指数の WGHT によるもの。
残りには未収束と CGLS の比較器による未判定を含む。各入力の L.S. 0 を
揃えてから、同一 seed の双方の結果を集計する。

seed 72〜119 の L.S. 0 を追加実行。計算途中の R の表示・丸めの差は
最終値の差とは数えない。入力ごとに保存した JSON を最後に集計する。

seed 120〜159 の収束試行では、126・127・128・132・134・136・139・
142・151・154・156・158・159 が双方収束、数一致、失敗 0。
これらの L.S. 0 を続けて確かめる。

L.S. 0 と 100 の両方で数一致、収束後の失敗 0・比較 1 件以上の
seed は 61 件。立方晶の収束と非中心対称、特殊位置の範囲がまだ薄い
ため、seed 160 以降に 222 の非中心対称と単斜の特殊位置を加える。

## 追加の結果（L.S. 0 と 100）

数は SHELXL/takanawa、各欄は 0 / 100。未収束の比較器の失敗は最終結果の差に数えない。

| seed | 晶系・特徴 | restraint | 数 0 / 100 | 収束 | 失敗 0 / 100 | 分類 |
|---:|---|---|---|---|---|---|
| 72 | triclinic / base | DANG, CHIV, ISOR, RIGU | 11/11 / 11/11 | 双方収束 | 0 / 0 | 合格 |
| 73 | monoclinic / base | DANG, RIGU, ISOR | 10/10 / 10/10 | 双方収束 | 3 / 216 | 新差：D 指数 |
| 74 | orthorhombic / base | SADI, DELU, FLAT, SAME, CHIV | 12/12 / 12/12 | 双方収束 | 0 / 0 | 合格 |
| 75 | tetragonal / base | SIMU, DELU, DFIX, FLAT, SAME | 17/17 / 17/17 | 未収束・未判定 | 0 / 1 | 未収束・未判定 |
| 76 | hexagonal / base | ISOR, CHIV, RIGU | 10/10 / 10/10 | 未収束・未判定 | 0 / 3 | 未収束・未判定 |
| 77 | — / — | — | — / — | 未収束・未判定 | — / — | 生成・実行エラー |
| 78 | triclinic / base | SADI, SAME, ISOR, CHIV, DFIX | 17/17 / 17/17 | 双方収束 | 0 / 0 | 合格 |
| 79 | monoclinic / base | ISOR, RIGU | 9/9 / 9/9 | 未収束・未判定 | 0 / 5 | 未収束・未判定 |
| 80 | orthorhombic / base | FLAT, ISOR, CHIV | 8/8 / 8/8 | 未収束・未判定 | 0 / 6 | 未収束・未判定 |
| 81 | tetragonal / base | ISOR, SADI, DELU | 8/8 / 8/8 | 双方収束 | 0 / 0 | 合格 |
| 82 | hexagonal / base | DANG, RIGU, SADI, DELU, DFIX | 7/7 / 7/7 | 双方収束 | 0 / 0 | 合格 |
| 83 | — / — | — | — / — | 未収束・未判定 | — / — | 生成・実行エラー |
| 84 | triclinic / base | RIGU, DFIX, CHIV | 5/5 / 5/5 | 双方収束 | 0 / 0 | 合格 |
| 85 | monoclinic / base | DELU, RIGU | 4/4 / 4/4 | 未収束・未判定 | 4 / 6 | 未収束・未判定 |
| 86 | orthorhombic / base | SADI, DELU | 2/2 / 2/2 | 双方収束 | 0 / 0 | 合格 |
| 87 | tetragonal / base | SADI, CHIV, DANG, SAME | 11/11 / 11/11 | 双方収束 | 0 / 0 | 合格 |
| 88 | hexagonal / base | DFIX, SADI, FLAT, RIGU | 6/6 / 6/6 | 双方収束 | 0 / 0 | 合格 |
| 89 | — / — | — | — / — | 未収束・未判定 | — / — | 生成・実行エラー |
| 90 | triclinic / base | SADI, CHIV | 2/2 / 2/2 | 未収束・未判定 | 0 / 1 | 未収束・未判定 |
| 91 | — / — | — | — / — | 未収束・未判定 | — / — | 生成・実行エラー |
| 92 | orthorhombic / base | SAME, SADI, CHIV | 10/10 / 10/10 | 双方収束 | 0 / 0 | 合格 |
| 93 | tetragonal / base | RIGU, SADI, SIMU | 10/10 / 10/10 | 双方収束 | 0 / 0 | 合格 |
| 94 | hexagonal / base | SADI, SIMU, SAME, DFIX, ISOR | 22/22 / 22/22 | 双方収束 | 0 / 0 | 合格 |
| 95 | — / — | — | — / — | 未収束・未判定 | — / — | 生成・実行エラー |
| 96 | triclinic / base | FLAT, ISOR, CHIV, DFIX | 9/9 / 9/9 | 双方収束 | 0 / 0 | 合格 |
| 97 | monoclinic / base | CHIV, FLAT, SADI, DELU, DFIX | 5/5 / 5/5 | 未収束・未判定 | 3 / 220 | 未収束・未判定 |
| 98 | orthorhombic / base | ISOR, DFIX, RIGU, DANG | 11/11 / 11/11 | 双方収束 | 0 / 0 | 合格 |
| 99 | tetragonal / base | RIGU, SADI, ISOR | 10/10 / 10/10 | 双方収束 | 1 / 0 | 未収束・未判定 |
| 100 | hexagonal / RESI | ISOR, SAME, DELU | 16/16 / 16/16 | 未収束・未判定 | 0 / 1 | 未収束・未判定 |
| 101 | — / — | — | — / — | 未収束・未判定 | — / — | 生成・実行エラー |
| 102 | — / — | — | — / — | 未収束・未判定 | — / — | 生成・実行エラー |
| 103 | monoclinic / RESI | SAME, CHIV, SIMU | 15/15 / 15/15 | 双方収束 | 0 / 0 | 合格 |
| 104 | orthorhombic / base | SIMU, DELU, DFIX | 8/8 / 8/8 | 未収束・未判定 | 0 / 44 | 未収束・未判定 |
| 105 | tetragonal / PART/FVAR/SUMP | SADI, SIMU, SUMP | 8/8 / 8/8 | 未収束・未判定 | 0 / 1 | 未収束・未判定 |
| 106 | hexagonal / RESI | ISOR, RIGU, SAME, DFIX | 19/19 / 19/19 | 未収束・未判定 | 0 / 3 | 未収束・未判定 |
| 107 | — / — | — | — / — | 未収束・未判定 | — / — | 生成・実行エラー |
| 108 | — / — | — | — / — | 未収束・未判定 | — / — | 生成・実行エラー |
| 109 | monoclinic / RESI | DFIX, ISOR, FLAT | 8/8 / 8/8 | 双方収束 | 3 / 218 | 新差：D 指数 |
| 110 | orthorhombic / base | SIMU, SAME, ISOR | 20/20 / 20/20 | 未収束・未判定 | 1 / 1 | 未収束・未判定 |
| 111 | tetragonal / PART/FVAR/SUMP | ISOR, FLAT, SUMP | 8/8 / 8/8 | 双方収束 | 0 / 0 | 合格 |
| 112 | hexagonal / RESI | CHIV, ISOR, DELU, SIMU, FLAT | 14/14 / 14/14 | 未収束・未判定 | 0 / 4 | 未収束・未判定 |
| 113 | — / — | — | — / — | 未収束・未判定 | — / — | 生成・実行エラー |
| 114 | triclinic / PART/FVAR/SUMP | ISOR, DELU, SIMU, SUMP | 14/14 / 14/14 | 双方収束 | 0 / 0 | 合格 |
| 115 | monoclinic / RESI | SADI, SAME, CHIV | 10/10 / 10/10 | 未収束・未判定 | 0 / 1 | 未収束・未判定 |
| 116 | orthorhombic / base | DELU, RIGU | 4/4 / 4/4 | 未収束・未判定 | 0 / 123 | 未収束・未判定 |
| 117 | — / — | — | — / — | 未収束・未判定 | — / — | 生成・実行エラー |
| 118 | hexagonal / RESI | SIMU, DANG, DFIX, SAME, ISOR | 23/23 / 23/23 | 双方収束 | 0 / 0 | 合格 |
| 119 | — / — | — | — / — | 未収束・未判定 | — / — | 生成・実行エラー |
| 125 | — / — | — | — / — | 未収束・未判定 | — / — | 生成・実行エラー |
| 126 | triclinic / PART/FVAR/SUMP | DANG, SIMU, SUMP | 8/8 / 8/8 | 双方収束 | 0 / 0 | 合格 |
| 127 | monoclinic / RESI | SAME, ISOR | 14/14 / 14/14 | 双方収束 | 0 / 0 | 合格 |
| 128 | orthorhombic / base | DELU, CHIV, ISOR | 8/8 / 8/8 | 双方収束 | 0 / 0 | 合格 |
| 131 | — / — | — | — / — | 未収束・未判定 | — / — | 生成・実行エラー |
| 132 | triclinic / PART/FVAR/SUMP | DELU, ISOR, FLAT, SUMP | 9/9 / 9/9 | 双方収束 | 0 / 0 | 合格 |
| 134 | orthorhombic / base | SIMU, DANG, SAME, ISOR | 21/21 / 21/21 | 双方収束 | 1 / 0 | 未収束・未判定 |
| 136 | hexagonal / RESI | SIMU, CHIV | 7/7 / 7/7 | 双方収束 | 0 / 0 | 合格 |
| 137 | cubic / base | ISOR, FLAT, SADI | 8/8 / 8/8 | 未収束・未判定 | 0 / 213 | 未収束・未判定 |
| 139 | monoclinic / RESI | RIGU, SADI, ISOR, SIMU | 16/16 / 16/16 | 双方収束 | 0 / 0 | 合格 |
| 142 | hexagonal / RESI | DANG, SIMU, SADI, ISOR, DFIX | 15/15 / 15/15 | 双方収束 | 0 / 0 | 合格 |
| 143 | cubic / base | ISOR, DFIX, DELU, DANG | 8/8 / 8/8 | 未収束・未判定 | 0 / 54 | 未収束・未判定 |
| 149 | cubic / base | ISOR, SAME, RIGU, SIMU, DANG | 20/20 / 20/20 | 未収束・未判定 | 0 / 219 | 未収束・未判定 |
| 151 | monoclinic / RESI | SADI, SAME, ISOR | 15/15 / 15/15 | 双方収束 | 0 / 0 | 合格 |
| 154 | hexagonal / RESI | RIGU, DANG, SIMU, DELU, SADI | 12/12 / 12/12 | 双方収束 | 0 / 0 | 合格 |
| 156 | triclinic / PART/FVAR/SUMP | DANG, SIMU, ISOR, DFIX, SUMP | 15/15 / 15/15 | 双方収束 | 0 / 0 | 合格 |
| 158 | orthorhombic / base | RIGU, FLAT | 4/4 / 4/4 | 双方収束 | 0 / 0 | 合格 |
| 159 | tetragonal / PART/FVAR/SUMP | RIGU, DFIX, DANG, DELU, ISOR, SUMP | 13/13 / 13/13 | 双方収束 | 0 / 0 | 合格 |
| 164 | orthorhombic / noncentrosymmetric 222 | ISOR, DFIX | 7/7 / 7/7 | 双方収束 | 0 / 0 | 合格 |
| 176 | orthorhombic / noncentrosymmetric 222 | SADI, RIGU | 4/4 / 4/4 | 双方収束 | 0 / 0 | 合格 |
| 187 | monoclinic / special position | DFIX, DANG | 2/2 / 2/2 | 双方収束 | 0 / 0 | 合格 |
| 188 | orthorhombic / noncentrosymmetric 222 | CHIV, RIGU, DANG | 5/5 / 5/5 | 双方収束 | 1 / 0 | 未収束・未判定 |
| 201 | triclinic P1 / HFIX 13/23/43/137 | DFIX, DANG, SADI | 3/3 / 6/6 | 双方収束 | 5 / 20 | I-9・HFIX の差候補 |

この表の分類: 合格 33, 新差：D 指数 2, 未収束・未判定 21, 生成・実行エラー 14, I-9・HFIX の差候補 1。
非中心対称 222 の seed 164・176 と特殊位置の seed 187 は両サイクルで合格。seed 188 は収束後に一致したが、L.S. 0 の表示の差があり合格から外した。

## 残りの課題

立方晶の収束した例、CGLS の su と収束の比較、AFIX の明示入力、HKLF の対応形式・倍率の組み合わせ、全 restraint・構文の網羅、表示だけの差の全数は未確認。生成前の範囲判定は未完成で、生成時に特殊位置などの拒否が発生する。HKLF 5 の反射と長い SFAC の妥当な例、および妥当な AFIX 12 は作り直す必要がある。範囲外の判定は任意の例外を成功と数えず Refused に限定する。段階 3・4 ではこれらを補い、追加された命令を範囲内に移し、失敗を再現できる seed と入力を保存する。



## 結論（2026-11-03）

集計は保存された同一 seed の L.S. 0 と 100 の両方を対象とし、合格は両方で失敗 0・restraint 数一致、100 で双方収束かつ比較対象あり。合格した入力は、両サイクルの .ins がサイクル数以外同じで .hkl も同一と確認した。合格は **66 入力**。100 のみの試行は合格数に含めない。表の分類は優先順で重複を避けているため、CGLS と D 指数が重なる入力は CGLS に数える。範囲外と生成器の不備は、仕様内の合否に数えない。未収束の場合の最終値の比較失敗は新差に数えない。

| 分類 | 入力数 |
|---|---:|
| CGLS 比較未対応 | 19 |
| D/E 指数（決定によりエラー） | 8 |
| 未収束・未判定（うち shelxl のみ収束が 3 件: seed 38・67・104） | 20 |
| 合格 | 66 |
| 生成器の不備・範囲外 | 22 |
| 実行エラー | 2 |
| 既知差：結合半径 | 1 |
| L.S. 0 表示差 | 4 |
| 片方のみ | 25 |
| 既知差：HFIX 初期探索 / I-9 | 1 |


### seed ごとの最終集計

数は SHELXL/takanawa、0 / 100 の順。失敗は比較器の件数で、未収束時の値は合否を表さない。「生成器の不備・範囲外」には、意図しない特殊位置のため対応外になったものと、生成時の未検証形を含む。seed 102・108・117 は複数 PART をまたぐ SAME を生成しないよう修正して再実行した。117 は 100 サイクルで未収束。L.S. 0 の表示差は R1 の最終桁の差で、規格の合格には含めていない。

| seed | 晶系 / 特徴 | restraint | 数 0 / 100 | 収束 | 失敗 0 / 100 | 分類 |
|---:|---|---|---|---|---|---|
| 0 | triclinic / base | SIMU, DANG, CHIV | 8/8 / 8/8 | 未収束・未判定 | 0 / 1 | CGLS 比較未対応 |
| 1 | monoclinic / base | DFIX, SAME, CHIV, ISOR | 16/16 / 16/16 | 双方収束 | 4 / 217 | D/E 指数 |
| 2 | orthorhombic / base | CHIV, SIMU, DFIX, DELU, RIGU | 12/12 / 12/12 | 未収束・未判定 | 0 / 48 | 未収束・未判定 |
| 3 | tetragonal / base | DFIX, DANG, SADI, DELU, SIMU | 10/10 / 10/10 | 双方収束 | 0 / 0 | 合格 |
| 4 | hexagonal / base | FLAT, SADI, SIMU, CHIV | 9/9 / 9/9 | 双方収束 | 0 / 0 | 合格 |
| 5 | — / — | — | — / — | 未収束・未判定 | — / — | 生成器の不備・範囲外（ShelxError: SAME at a special position is not supported） |
| 6 | triclinic / base | SAME, DANG, DELU, SADI | 11/11 / 11/11 | 双方収束 | 0 / 0 | 合格 |
| 7 | monoclinic / base | DFIX, FLAT, SAME, SIMU, DANG | 17/17 / 17/17 | 双方収束 | 0 / 0 | 合格 |
| 8 | orthorhombic / base | RIGU, DELU, DANG, ISOR, SADI | 12/12 / 12/12 | 双方収束 | 0 / 0 | 合格 |
| 9 | tetragonal / base | DELU, DANG | 2/2 / 2/2 | 双方収束 | 0 / 0 | 合格 |
| 10 | hexagonal / base | RIGU, SADI, SIMU, ISOR | 16/16 / 16/16 | 未収束・未判定 | 0 / 6 | CGLS 比較未対応 |
| 11 | — / — | — | — / — | 未収束・未判定 | — / — | 生成器の不備・範囲外（ShelxError: SAME at a special position is not supported） |
| 12 | triclinic / base | CHIV, ISOR | 7/7 / 7/7 | 双方収束 | 0 / 0 | 合格 |
| 13 | monoclinic / base | DANG, SIMU, RIGU | 10/10 / 10/10 | 未収束・未判定 | 3 / 219 | D/E 指数 |
| 14 | orthorhombic / base | SADI, CHIV, SIMU | 8/8 / 8/8 | 未収束・未判定 | 0 / 4 | 未収束・未判定 |
| 15 | tetragonal / base | FLAT, SIMU, DELU, DANG | 9/9 / 9/9 | 未収束・未判定 | 0 / 1 | CGLS 比較未対応 |
| 16 | hexagonal / base | RIGU, SAME | 12/12 / 12/12 | 未収束・未判定 | 0 / 3 | 未収束・未判定 |
| 17 | — / — | — | — / — | 未収束・未判定 | — / — | 生成器の不備・範囲外（ShelxError: Unverified FLAT special position） |
| 18 | triclinic / base | SAME, CHIV, FLAT, DELU | 11/11 / 11/11 | 双方収束 | 0 / 0 | 合格 |
| 19 | monoclinic / base | DANG, CHIV, RIGU | 5/5 / 5/5 | 双方収束 | 0 / 0 | 合格 |
| 20 | orthorhombic / base | ISOR, DELU, DANG, SAME | 16/16 / 16/16 | 未収束・未判定 | 0 / 6 | CGLS 比較未対応 |
| 21 | tetragonal / base | SAME, RIGU, DFIX, SADI, SIMU | 19/19 / 19/19 | 双方収束 | 0 / 0 | 合格 |
| 22 | hexagonal / base | SAME, SIMU | 15/15 / 15/15 | 双方収束 | 0 / 0 | 合格 |
| 23 | — / — | — | — / — | 未収束・未判定 | — / — | 生成器の不備・範囲外（ShelxError: SAME at a special position is not supported） |
| 24 | triclinic / base | SIMU, RIGU, DANG, ISOR, SADI | 17/17 / 17/17 | 双方収束 | 0 / 0 | 合格 |
| 25 | monoclinic / base | CHIV, ISOR, RIGU | 10/10 / 10/10 | 未収束・未判定 | 3 / 6 | CGLS 比較未対応 |
| 26 | orthorhombic / base | SADI, SAME, FLAT | 10/10 / 10/10 | 双方収束 | 0 / 0 | 合格 |
| 27 | tetragonal / base | RIGU, ISOR | 9/9 / 9/9 | 双方収束 | 0 / 0 | 合格 |
| 28 | hexagonal / base | SADI, CHIV, SIMU | 8/8 / 8/8 | 双方収束 | 0 / 0 | 合格 |
| 29 | — / — | — | — / — | 未収束・未判定 | — / — | 生成器の不備・範囲外（ShelxError: Unverified CHIV special-position centre） |
| 30 | triclinic / base | CHIV, DANG, DELU, DFIX | 4/4 / 4/4 | 未収束・未判定 | 0 / 1 | CGLS 比較未対応 |
| 31 | monoclinic / base | ISOR, FLAT, CHIV, SADI, RIGU | 12/12 / 12/12 | 双方収束 | 0 / 0 | 合格 |
| 32 | orthorhombic / base | SIMU, FLAT, RIGU | 10/10 / 10/10 | 未収束・未判定 | 0 / 35 | 未収束・未判定 |
| 33 | tetragonal / base | DFIX, DELU, SIMU, SADI, RIGU | 12/12 / 12/12 | 双方収束 | 0 / 0 | 合格 |
| 34 | hexagonal / base | CHIV, DFIX, DELU, DANG | 4/4 / 4/4 | 未収束・未判定 | 0 / 4 | 未収束・未判定 |
| 35 | — / — | — | — / — | 未収束・未判定 | — / — | 生成器の不備・範囲外（ShelxError: SAME at a special position is not supported） |
| 36 | triclinic / base | DELU, SADI, DANG | 3/3 / 3/3 | 双方収束 | 0 / 0 | 合格 |
| 37 | monoclinic / base | DANG, DELU | 2/2 / 2/2 | 未収束・未判定 | 3 / 218 | D/E 指数 |
| 38 | orthorhombic / base | DELU, CHIV, FLAT | 3/3 / 3/3 | 未収束・未判定 | 0 / 17 | 未収束・未判定 |
| 39 | tetragonal / base | SIMU, DANG, RIGU, FLAT | 11/11 / 11/11 | 双方収束 | 0 / 0 | 合格 |
| 40 | hexagonal / base | DANG, SIMU, ISOR, SAME | 22/22 / 22/22 | 未収束・未判定 | 0 / 1 | CGLS 比較未対応 |
| 41 | cubic / base | DANG, DFIX | 2/2 / 2/2 | 未収束・未判定 | 5 / 221 | 未収束・未判定 |
| 42 | triclinic / base | SADI, DELU | 2/2 / 2/2 | 双方収束 | 0 / 0 | 合格 |
| 43 | monoclinic / base | SADI, DANG, SAME, SIMU, FLAT | 17/17 / 17/17 | 双方収束 | 0 / 0 | 合格 |
| 44 | orthorhombic / base | DANG, CHIV, SAME | 10/10 / 10/10 | 双方収束 | 0 / 0 | 合格 |
| 45 | tetragonal / base | SAME, DELU | 9/9 / 9/9 | 未収束・未判定 | 0 / 1 | CGLS 比較未対応 |
| 46 | hexagonal / base | DELU, RIGU | 4/4 / 4/4 | 未収束・未判定 | 0 / 0 | 未収束・未判定 |
| 47 | — / — | — | — / — | 未収束・未判定 | — / — | 生成器の不備・範囲外（ShelxError: Unverified FLAT special position） |
| 48 | triclinic / base | SADI, RIGU | 4/4 / 4/4 | 双方収束 | 0 / 0 | 合格 |
| 49 | monoclinic / base | DELU, ISOR, CHIV, SADI, RIGU | 12/12 / 12/12 | 未収束・未判定 | 3 / 220 | D/E 指数 |
| 50 | orthorhombic / base | DANG, SAME, ISOR, DELU, RIGU | 19/19 / 19/19 | 未収束・未判定 | 0 / 1 | CGLS 比較未対応 |
| 51 | tetragonal / base | CHIV, SIMU | 7/7 / 7/7 | 双方収束 | 0 / 0 | 合格 |
| 52 | hexagonal / base | SIMU, RIGU, CHIV | 10/10 / 10/10 | 双方収束 | 0 / 0 | 合格 |
| 53 | — / — | — | — / — | 未収束・未判定 | — / — | 生成器の不備・範囲外（ShelxError: SAME at a special position is not supported） |
| 54 | triclinic / base | SIMU, CHIV, SADI, DFIX, ISOR | 15/15 / 15/15 | 双方収束 | 0 / 0 | 合格 |
| 55 | — / — | — | — / — | 未収束・未判定 | — / — | 生成器の不備・範囲外（ShelxError: SAME at a special position is not supported） |
| 56 | orthorhombic / base | SADI, DELU | 2/2 / — | 未収束・未判定 | 1 / — | 実行エラー（RuntimeError: SHELXL did not finish refinement in out/differential-stage2/shelxl/056-100: ['** REFINEMENT UNSTABLE **']） |
| 57 | tetragonal / base | SAME, SADI, CHIV, DANG | 11/11 / 11/11 | 双方収束 | 0 / 0 | 合格 |
| 58 | hexagonal / base | ISOR, DFIX, DANG, DELU, SAME | 19/18 / 19/18 | 未収束・未判定 | 2 / 26 | 既知差：結合半径 |
| 59 | — / — | — | — / — | 未収束・未判定 | — / — | 生成器の不備・範囲外（ShelxError: Unverified ADP special position） |
| 60 | triclinic / base | CHIV, SAME, DFIX | 10/10 / 10/10 | 未収束・未判定 | 0 / 1 | CGLS 比較未対応 |
| 61 | monoclinic / base | SIMU, SAME, ISOR, FLAT, SADI | 22/22 / 22/22 | 双方収束 | 3 / 219 | D/E 指数 |
| 62 | orthorhombic / base | FLAT, DANG, ISOR | 8/8 / 8/8 | 未収束・未判定 | 0 / 3 | 未収束・未判定 |
| 63 | tetragonal / base | SAME, SADI | 9/9 / 9/9 | 双方収束 | 0 / 0 | 合格 |
| 64 | hexagonal / base | DANG, SADI | 2/2 / 2/2 | 双方収束 | 0 / 0 | 合格 |
| 65 | — / — | — | — / — | 未収束・未判定 | — / — | 生成器の不備・範囲外（ShelxError: Unverified ADP special position） |
| 66 | triclinic / base | CHIV, DANG | 2/2 / 2/2 | 双方収束 | 0 / 0 | 合格 |
| 67 | monoclinic / base | DELU, CHIV | 2/2 / 2/2 | 未収束・未判定 | 0 / 4 | 未収束・未判定 |
| 68 | orthorhombic / base | DFIX, DANG, SADI, CHIV | 4/4 / 4/4 | 双方収束 | 1 / 0 | L.S. 0 表示差 |
| 69 | tetragonal / base | FLAT, SADI, SIMU | 8/8 / 8/8 | 双方収束 | 0 / 0 | 合格 |
| 70 | hexagonal / base | RIGU, ISOR | 9/9 / 9/9 | 未収束・未判定 | 0 / 1 | CGLS 比較未対応 |
| 71 | — / — | — | — / — | 未収束・未判定 | — / — | 生成器の不備・範囲外（ShelxError: Unverified FLAT special position） |
| 72 | triclinic / base | DANG, CHIV, ISOR, RIGU | 11/11 / 11/11 | 双方収束 | 0 / 0 | 合格 |
| 73 | monoclinic / base | DANG, RIGU, ISOR | 10/10 / 10/10 | 双方収束 | 3 / 216 | D/E 指数 |
| 74 | orthorhombic / base | SADI, DELU, FLAT, SAME, CHIV | 12/12 / 12/12 | 双方収束 | 0 / 0 | 合格 |
| 75 | tetragonal / base | SIMU, DELU, DFIX, FLAT, SAME | 17/17 / 17/17 | 未収束・未判定 | 0 / 1 | CGLS 比較未対応 |
| 76 | hexagonal / base | ISOR, CHIV, RIGU | 10/10 / 10/10 | 未収束・未判定 | 0 / 3 | 未収束・未判定 |
| 77 | — / — | — | — / — | 未収束・未判定 | — / — | 生成器の不備・範囲外（ShelxError: SAME at a special position is not supported） |
| 78 | triclinic / base | SADI, SAME, ISOR, CHIV, DFIX | 17/17 / 17/17 | 双方収束 | 0 / 0 | 合格 |
| 79 | monoclinic / base | ISOR, RIGU | 9/9 / 9/9 | 未収束・未判定 | 0 / 5 | 未収束・未判定 |
| 80 | orthorhombic / base | FLAT, ISOR, CHIV | 8/8 / 8/8 | 未収束・未判定 | 0 / 6 | CGLS 比較未対応 |
| 81 | tetragonal / base | ISOR, SADI, DELU | 8/8 / 8/8 | 双方収束 | 0 / 0 | 合格 |
| 82 | hexagonal / base | DANG, RIGU, SADI, DELU, DFIX | 7/7 / 7/7 | 双方収束 | 0 / 0 | 合格 |
| 83 | — / — | — | — / — | 未収束・未判定 | — / — | 生成器の不備・範囲外（ShelxError: SAME at a special position is not supported） |
| 84 | triclinic / base | RIGU, DFIX, CHIV | 5/5 / 5/5 | 双方収束 | 0 / 0 | 合格 |
| 85 | monoclinic / base | DELU, RIGU | 4/4 / 4/4 | 未収束・未判定 | 4 / 6 | CGLS 比較未対応 |
| 86 | orthorhombic / base | SADI, DELU | 2/2 / 2/2 | 双方収束 | 0 / 0 | 合格 |
| 87 | tetragonal / base | SADI, CHIV, DANG, SAME | 11/11 / 11/11 | 双方収束 | 0 / 0 | 合格 |
| 88 | hexagonal / base | DFIX, SADI, FLAT, RIGU | 6/6 / 6/6 | 双方収束 | 0 / 0 | 合格 |
| 89 | — / — | — | — / — | 未収束・未判定 | — / — | 実行エラー（RuntimeError: SHELXL did not finish refinement in out/differential-stage2/shelxl/089-0: ['** LOCAL CONSTRAINTS CLASH WITH FREE VARIABLES **']） |
| 90 | triclinic / base | SADI, CHIV | 2/2 / 2/2 | 未収束・未判定 | 0 / 1 | CGLS 比較未対応 |
| 91 | — / — | — | — / — | 未収束・未判定 | — / — | 生成器の不備・範囲外（ShelxError: SAME at a special position is not supported） |
| 92 | orthorhombic / base | SAME, SADI, CHIV | 10/10 / 10/10 | 双方収束 | 0 / 0 | 合格 |
| 93 | tetragonal / base | RIGU, SADI, SIMU | 10/10 / 10/10 | 双方収束 | 0 / 0 | 合格 |
| 94 | hexagonal / base | SADI, SIMU, SAME, DFIX, ISOR | 22/22 / 22/22 | 双方収束 | 0 / 0 | 合格 |
| 95 | — / — | — | — / — | 未収束・未判定 | — / — | 生成器の不備・範囲外（ShelxError: Unverified CHIV special-position centre） |
| 96 | triclinic / base | FLAT, ISOR, CHIV, DFIX | 9/9 / 9/9 | 双方収束 | 0 / 0 | 合格 |
| 97 | monoclinic / base | CHIV, FLAT, SADI, DELU, DFIX | 5/5 / 5/5 | 未収束・未判定 | 3 / 220 | D/E 指数 |
| 98 | orthorhombic / base | ISOR, DFIX, RIGU, DANG | 11/11 / 11/11 | 双方収束 | 0 / 0 | 合格 |
| 99 | tetragonal / base | RIGU, SADI, ISOR | 10/10 / 10/10 | 双方収束 | 1 / 0 | L.S. 0 表示差 |
| 100 | hexagonal / RESI | ISOR, SAME, DELU | 16/16 / 16/16 | 未収束・未判定 | 0 / 1 | CGLS 比較未対応 |
| 101 | — / — | — | — / — | 未収束・未判定 | — / — | 生成器の不備・範囲外（ShelxError: Unverified CHIV coordination number） |
| 102 | triclinic / PART/FVAR/SUMP | RIGU, FLAT, SUMP | 5/5 / 5/5 | 双方収束 | 0 / 0 | 合格 |
| 103 | monoclinic / RESI | SAME, CHIV, SIMU | 15/15 / 15/15 | 双方収束 | 0 / 0 | 合格 |
| 104 | orthorhombic / base | SIMU, DELU, DFIX | 8/8 / 8/8 | 未収束・未判定 | 0 / 44 | 未収束・未判定 |
| 105 | tetragonal / PART/FVAR/SUMP | SADI, SIMU, SUMP | 8/8 / 8/8 | 未収束・未判定 | 0 / 1 | CGLS 比較未対応 |
| 106 | hexagonal / RESI | ISOR, RIGU, SAME, DFIX | 19/19 / 19/19 | 未収束・未判定 | 0 / 3 | 未収束・未判定 |
| 107 | — / — | — | — / — | 未収束・未判定 | — / — | 生成器の不備・範囲外（ShelxError: Unverified ADP special position） |
| 108 | triclinic / PART/FVAR/SUMP | RIGU, SUMP | 4/4 / 4/4 | 双方収束 | 0 / 0 | 合格 |
| 109 | monoclinic / RESI | DFIX, ISOR, FLAT | 8/8 / 8/8 | 双方収束 | 3 / 218 | D/E 指数 |
| 110 | orthorhombic / base | SIMU, SAME, ISOR | 20/20 / 20/20 | 未収束・未判定 | 1 / 1 | CGLS 比較未対応 |
| 111 | tetragonal / PART/FVAR/SUMP | ISOR, FLAT, SUMP | 8/8 / 8/8 | 双方収束 | 0 / 0 | 合格 |
| 112 | hexagonal / RESI | CHIV, ISOR, DELU, SIMU, FLAT | 14/14 / 14/14 | 未収束・未判定 | 0 / 4 | 未収束・未判定 |
| 113 | — / — | — | — / — | 未収束・未判定 | — / — | 生成器の不備・範囲外（ShelxError: Unverified FLAT special position） |
| 114 | triclinic / PART/FVAR/SUMP | ISOR, DELU, SIMU, SUMP | 14/14 / 14/14 | 双方収束 | 0 / 0 | 合格 |
| 115 | monoclinic / RESI | SADI, SAME, CHIV | 10/10 / 10/10 | 未収束・未判定 | 0 / 1 | CGLS 比較未対応 |
| 116 | orthorhombic / base | DELU, RIGU | 4/4 / 4/4 | 未収束・未判定 | 0 / 123 | 未収束・未判定 |
| 117 | tetragonal / PART/FVAR/SUMP | SADI, RIGU, SUMP | 5/5 / 5/5 | 未収束・未判定 | 0 / 0 | 未収束・未判定 |
| 118 | hexagonal / RESI | SIMU, DANG, DFIX, SAME, ISOR | 23/23 / 23/23 | 双方収束 | 0 / 0 | 合格 |
| 119 | — / — | — | — / — | 未収束・未判定 | — / — | 生成器の不備・範囲外（ShelxError: Unverified FLAT special position） |
| 125 | — / — | — | — / — | 未収束・未判定 | — / — | 生成器の不備・範囲外（ShelxError: Unverified CHIV coordination number） |
| 126 | triclinic / PART/FVAR/SUMP | DANG, SIMU, SUMP | 8/8 / 8/8 | 双方収束 | 0 / 0 | 合格 |
| 127 | monoclinic / RESI | SAME, ISOR | 14/14 / 14/14 | 双方収束 | 0 / 0 | 合格 |
| 128 | orthorhombic / base | DELU, CHIV, ISOR | 8/8 / 8/8 | 双方収束 | 0 / 0 | 合格 |
| 131 | — / — | — | — / — | 未収束・未判定 | — / — | 生成器の不備・範囲外（ShelxError: Unverified CHIV coordination number） |
| 132 | triclinic / PART/FVAR/SUMP | DELU, ISOR, FLAT, SUMP | 9/9 / 9/9 | 双方収束 | 0 / 0 | 合格 |
| 134 | orthorhombic / base | SIMU, DANG, SAME, ISOR | 21/21 / 21/21 | 双方収束 | 1 / 0 | L.S. 0 表示差 |
| 136 | hexagonal / RESI | SIMU, CHIV | 7/7 / 7/7 | 双方収束 | 0 / 0 | 合格 |
| 137 | cubic / base | ISOR, FLAT, SADI | 8/8 / 8/8 | 未収束・未判定 | 0 / 213 | 未収束・未判定 |
| 139 | monoclinic / RESI | RIGU, SADI, ISOR, SIMU | 16/16 / 16/16 | 双方収束 | 0 / 0 | 合格 |
| 142 | hexagonal / RESI | DANG, SIMU, SADI, ISOR, DFIX | 15/15 / 15/15 | 双方収束 | 0 / 0 | 合格 |
| 143 | cubic / base | ISOR, DFIX, DELU, DANG | 8/8 / 8/8 | 未収束・未判定 | 0 / 54 | 未収束・未判定 |
| 149 | cubic / base | ISOR, SAME, RIGU, SIMU, DANG | 20/20 / 20/20 | 未収束・未判定 | 0 / 219 | 未収束・未判定 |
| 151 | monoclinic / RESI | SADI, SAME, ISOR | 15/15 / 15/15 | 双方収束 | 0 / 0 | 合格 |
| 154 | hexagonal / RESI | RIGU, DANG, SIMU, DELU, SADI | 12/12 / 12/12 | 双方収束 | 0 / 0 | 合格 |
| 156 | triclinic / PART/FVAR/SUMP | DANG, SIMU, ISOR, DFIX, SUMP | 15/15 / 15/15 | 双方収束 | 0 / 0 | 合格 |
| 158 | orthorhombic / base | RIGU, FLAT | 4/4 / 4/4 | 双方収束 | 0 / 0 | 合格 |
| 159 | tetragonal / PART/FVAR/SUMP | RIGU, DFIX, DANG, DELU, ISOR, SUMP | 13/13 / 13/13 | 双方収束 | 0 / 0 | 合格 |
| 164 | orthorhombic / noncentrosymmetric 222 | ISOR, DFIX | 7/7 / 7/7 | 双方収束 | 0 / 0 | 合格 |
| 176 | orthorhombic / noncentrosymmetric 222 | SADI, RIGU | 4/4 / 4/4 | 双方収束 | 0 / 0 | 合格 |
| 187 | monoclinic / special position | DFIX, DANG | 2/2 / 2/2 | 双方収束 | 0 / 0 | 合格 |
| 188 | orthorhombic / noncentrosymmetric 222 | CHIV, RIGU, DANG | 5/5 / 5/5 | 双方収束 | 1 / 0 | L.S. 0 表示差 |
| 201 | triclinic P1 / HFIX 13/23/43/137 | DFIX, DANG, SADI | 3/3 / 6/6 | 双方収束 | 5 / 20 | 既知差：HFIX 初期探索 / I-9 |

範囲外の試行 21 件のうち、妥当性に問題があり shelxl も拒否した HKLF 5（seed 8）、AFIX 12（16）、長い SFAC（19）と、CGLS と ACTA の不適切な併用（15）を除くと、**17 件**。この 17 件はすべて takanawa が `Refused` で止まり、shelxl は完走した。対象: 0 EXYZ C1 C2、1 EADP C1 C2、2 SPEC .2、3 MOVE 0 0 0、4 EXTI .01、5 SWAT .1 2、6 TWIN -1 0 0 0 -1 0 0 0 1、7 BASF .2、9 MERG 0、10 MERG 1、11 MERG 4、12 OMIT 1 50、13 WGHT .1 .2 .3、14 BUMP、17 LIST 3、18 L.S. -1、20 EXYZ C1 C2。除外: 8 HKLF 5、15 ACTA、16 AFIX 12、19 SFAC C 1 2 3 4 5 6 7 8 9 10 11。


### 結果に響く差と対照

- 指数表記: seed 1 の WGHT `3.0D-2 .50` は shelxl で `3.0 -2 .50`、takanawa で `.03 .50`。双方収束後の比較失敗 215 件。`.03 .50` にだけ変えると 188 項目、失敗 0、restraint 15/15。次の表と仕様選択を参照。
- seed 58（六方、ISOR・DFIX・DANG・DELU・SAME）では L.S. 0 の restraint 数が 19/18。SAME を外すと 9/9、失敗 0。ISOR のみ外すと 13/12、失敗 2。したがって ISOR 自体ではなく SAME を含む組み合わせに差がある。最小の対象となる命令は `SAME C1 > C6` と `SAME C7 > C12`、座標・セルは `out/differential-stage2/shelxl/058-0/t.ins`。100 サイクルでは双方収束せず、収束後の影響は未判定。原因は後述の結合半径境界（I-14／D-22）。対照の入力は `out/differential-stage2/controls/shelxl/058-no-same/` と `058-no-isor/` にある。
  seed 58 の再現入力（反射は `generate(58)` で再生成）。対照は上記の 2 個だけであり、SAME 単独までの最小化は未実施。

```text
TITL restraint framework survey
CELL .71073 15 15 16 90 90 120
ZERR 2 .001 .001 .001 0 0 0
LATT 1
SYMM X-Y,X,Z
SYMM -Y,X-Y,Z
SYMM -X,-Y,Z
SYMM -X+Y,-X,Z
SYMM Y,-X+Y,Z
SFAC C
DISP C 0 0 0
UNIT 144
L.S. 0
WGHT .03 .5
MERG 2
ISOR .02 .04 C5
DFIX 1.6 .04 C1 C2
DANG 2.5 .08 C1 C3
DELU .01 .02 C1 C2
SAME C1 > C6
SAME C7 > C12
BIND C4 C5
BIND C10 C11
FVAR .8
C1 1 0.144795315 0.126270709 0.128407265 11 0.025000 0.035000 =
 0.045000 0.002000 0.003000 -0.001000
C2 1 0.257144222 0.122322288 0.123785591 11 0.028000 0.037000 =
 0.043000 0.003000 0.002000 0.000000
C3 1 0.300054122 0.208243399 0.145296187 11 0.031000 0.039000 =
 0.041000 0.004000 0.001000 0.001000
C4 1 0.404058686 0.213960139 0.123056734 11 0.034000 0.041000 =
 0.039000 0.005000 0.000000 0.002000
C5 1 0.312495523 0.297177290 0.156001549 11 0.037000 0.043000 =
 0.037000 0.006000 -0.001000 0.003000
C6 1 0.427850480 0.323095916 0.313784749 11 0.040000 0.045000 =
 0.035000 0.007000 -0.002000 0.004000
C7 1 0.564795315 0.476270709 0.438407265 11 0.025000 0.035000 =
 0.045000 0.002000 0.003000 -0.001000
C8 1 0.677144222 0.472322288 0.433785591 11 0.028000 0.037000 =
 0.043000 0.003000 0.002000 0.000000
C9 1 0.720054122 0.558243399 0.455296187 11 0.031000 0.039000 =
 0.041000 0.004000 0.001000 0.001000
C10 1 0.824058686 0.563960139 0.433056734 11 0.034000 0.041000 =
 0.039000 0.005000 0.000000 0.002000
C11 1 0.732495523 0.647177290 0.466001549 11 0.037000 0.043000 =
 0.037000 0.006000 -0.001000 0.003000
C12 1 0.847850480 0.673095916 0.623784749 11 0.040000 0.045000 =
 0.035000 0.007000 -0.002000 0.004000
HKLF 4
END
```

- HFIX 137 の H 名が循環する候補は、他の HFIX と DFIX・DANG を外しても残り、137 を外すと消えた。seed 201 は極性 P1 で I-9 の su の差も含むため、P-1 に縮めた下記の対照で、初期の回転角の差が収束後の名前の循環につながる既知の現象と確認した。製品は変更していない。
- SAME と複数 PART の範囲展開では 7/8 の restraint 数の差があり、既に未検証形として明示的に拒否する修正と単体試験を加えた。生成器は今回その形を避けるよう修正した。

表示差だけの全数は調べていない。今回の表には L.S. 0 の R1 の末尾 1 桁のみが異なり収束後は一致する 4 入力を別計上した。I-14／D-22 の既知差は seed 58 で 1 件確認した。I-9 は seed 201 に重なるため別の件数として足さない。

### seed 58 の結合表と SAME の対照（2026-11-03）

上の入力から ISOR・DFIX・DANG・DELU を除き、SAME 2 命令と
BIND 2 命令を残して MORE 3、L.S. 1 で調べた。結合表の差は恒等操作の
C1–C3 と C7–C9 だけで、両者とも 2.0359356 Å。shelxl の表示半径は
C 0.770 Å、takanawa の Cordero 半径は 0.760 Å なので、判定境界は
それぞれ 2.040 Å と 2.020 Å。この 2 組は前者だけで結合する。

| SAME の対応距離 | shelxl の σ | takanawa の σ |
|---|---:|---:|
| C7–C9 と C1–C3 | 0.020（1,2） | 0.040（1,3） |
| C7–C11 と C1–C5 | 0.040（1,3） | なし |

ほかの SAME 距離と σ は一致。shelxl の Sigma and equivalent
(non)bonds の節と takanawa の内部の SAME 距離群を照合した（takanawa は
SAME の表を出力しない）。SAME の restraint 数は 10/9。両組を `BIND`
で明示すると結合表・距離群とも一致し 10/10、`FREE` で明示すると
一致し 9/9。これは D-22 で受け入れた既知の結合半径差であり、製品は
変更しない。元の 19/18 は他の restraint を含む件数で、双方未収束のため
収束後の影響は判断しない。各入力・出力は
`out/diff2-investigation/{shelxl,takanawa}/{base,bind,free}/`。

### HFIX 137 の P-1 対照（2026-11-03）

seed 201 から HFIX 13・23・43、restraint、C3 周辺を外し、LATT 1
（P-1）に変えた下の縮小入力で、極性原点と他の HFIX に依存せず
名前の循環を再現した。反射は `probe_dfix_weights.data(text, dmin=2.0,
seed=10201)` でこの入力から生成する。L.S. 0 と 100 は同じ反射を使う。
3 重原子だけのさらに小さい対照では、この seed で循環は出なかった。

```text
TITL synthetic
CELL 0.71073 30 30 30 90 90 90
ZERR 1 .001 .001 .001 0 0 0
LATT 1
SFAC C H
DISP C 0 0 0
DISP H 0 0 0
UNIT 20 6
L.S. 100
WGHT .1
FVAR .9
HFIX 137 C4
C1 1 .100000 .100000 .100000 11 .0300
Z001 1 .129445 .129445 .129445 11 .0300
Z002 1 .129637 .070363 .070363 11 .0300
Z003 1 .070170 .129830 .070170 11 .0300
C2 1 .300000 .100000 .100000 11 .0300
Z004 1 .329252 .129252 .129252 11 .0300
Z005 1 .329637 .070363 .070363 11 .0300
C4 1 .700000 .100000 .100000 11 .0300
Z008 1 .729252 .129252 .129252 11 .0300
Z009 1 .767093 .162780 .132589 11 .0300
HKLF 4
END
```

L.S. 0 では位置集合を巡回対応させても H の距離は約 0.350 Å 異なり、
名前だけでなく初期回転角も違う。L.S. 100 は双方収束、restraint 0/0。
収束後の C4 と H の分率座標は .res の小数 6 桁で一致するが、対応は
shelxl H4A/H4B/H4C = takanawa H4B/H4C/H4A。名前ごとには
約 1.568 Å 違う。比較器の収束後の失敗は H 3 件。名前を入れ替えた
位置集合はこの表示精度で一致し、回転方向に残る差は確認されない。

これは [hfix.md](hfix.md) §6 の、初期探索の差が H1 の選択窓を越え、
収束後も一般位置の名前が違う 1570100 C16 の既知の現象と同種。
初期探索と名前の規則を正確に合わせる方法は自明でなく、既知の初期
探索差の調査を続けるか、一般位置の名前差を残す選択肢がある。
§2 の 0.001 Å の条件は満たさず、合格ではない。D-51 の扱いに従い、各名前の観測距離 1.567692、1.567680、1.567689 Å に座標の印字丸めの余裕 0.000030 Å を加えた上限で回帰試験を設ける。位置の入れ替えを合格にはしない。入力・出力は
`out/diff2-investigation/{shelxl,takanawa}/hfix-reduce-3{,-100}/`。

### D/E 指数の観察と選択肢

SHELXL 2025/1、seed 3 の合成入力、同一の hkl、L.S. 0（L.S. 自体を変える行を除く）。各欄は `1D-2`、`1.0D0`、`1d-2`、`1E-2` の順。takanawa の数値変換はそれぞれ 0.01、1、0.01、0.01（その後、命令ごとの検証・整数変換がある）。SHELXL の .res と .lst を確認した。

| 入力箇所 | shelxl の観察（4 書式） | takanawa の読み方 |
|---|---|---|
| WGHT 第1値 | 全形で分割: `1 -2`、`1.0 0`、`1 -2`、`1 -2`。後続の `.5` は次の値 | 指数として 1 値 |
| FVAR 追加値 | 全形で分割。末尾に `-2`、`0`、`-2`、`-2` が現れる | 指数として 1 値 |
| 原子の x、sof、U | 4 形とも BAD ATOM で停止。数値の個数が変わる形で受理しない | 指数として各 1 値 |
| DFIX 距離 | 4 形とも数値の個数が不正として停止 | 指数として 1 値 |
| L.S. サイクル数 | 4 形とも 1 サイクル。後続数値の意味は別途未確認 | 指数として読み、整数化: 0、1、0、0 |
| CELL 波長 | 4 形とも BAD CELL で停止。分割された各数値の解釈自体は未確認 | 指数として 1 値 |

原子行の SFAC 番号は既存の `test_stop_read.py` に `1D0` の観察があるが、上の x・sof・U の結果からこの番号の挙動は推測しない。命令により停止や後続引数への移動が違うため、すべての命令で一律に同じエラーになるとは限らない。小文字 E、空白を含む形、その他の命令は未確認。

選択肢は、(1) shelxl と違って読まれる D/E 指数を明示的にエラーにする、(2) shelxl の分割規則を命令・原子行ごとに再現する、(3) 現状どおり指数として受理し差を残す。**おすすめは (1)**。黙って違う値を使わない D58 の方針に合い、分割規則の未確認部分を誤って実装しない。ただし E 指数も影響し、spec §4.2 の変更が必要なので持ち主の決定が必要。今回、製品と仕様は変更していない。

### D/E 指数の決定と実装（2026-11-03）

持ち主は選択肢 (1) をおすすめどおり選んだ（decisions D75）。.ins の命令と原子行の数値欄にある D/E 指数を、行と綴りを示してエラーにする。自由な文、原子名・残基名・SFAC 元素名、ファイル名、.hkl は対象外。spec v1.66、D-86。結論の 8 入力は、旧実装の差として計上したもので、新実装ではエラーになる。

停止の試験では、上の観察と同じく異方性原子行を使う。等方性原子行の x に指数を入れた例では、shelxl は分割後の余分な値を無視して完走したため、原子行のすべての形が停止するとは限らない。

### 残る確認と段階 3・4

立方晶の収束例、CGLS の su と収束の比較、AFIX 明示入力、HKLF 対応形式と倍率、特殊位置と restraint の網羅、表示差の全数は未確認。HKLF 5 の正しい反射と長い SFAC の妥当な入力、妥当な AFIX 12 は再生成が必要。生成前の範囲判定は完全ではない。段階 3・4 の終わりには、新たに対応した constraint・双晶等を範囲内に移し、生成器の特別位置と結合距離の妥当性を検査し、L.S. 0 と収束の両方で同じ入力を使って再集計する。


### 片側だけが収束した 3 入力の延長（2026-11-03）

L.S. 100 で shelxl の最終最大 shift/su は 3 件とも表示 0.000、
takanawa は seed 38 が 0.184253、67 が 0.084502、104 が 0.789809。
同じ生成入力と反射で L.S. 300 を実行した。両者の出力は別ディレクトリ。

| seed | takanawa 最終最大 shift/su | shelxl 表示 | 比較器の失敗数 |
|---:|---:|---:|---:|
| 38 | 0.537940 | 0.000 | 21 |
| 67 | 0.084422 | 0.000 | 4 |
| 104 | 0.570065 | 0.000 | 35 |

3 件とも takanawa は 300 サイクルでも未収束（判定閾値 0.0001）。
失敗数は未収束時の参考値で、収束後の一致判定ではない。既知の shift 規則
（I-28）の差との関係を含め、原因は未解明。
製品の数値処理は変更していない。再現は `PYTHONPATH=src:scripts/dev
~/claude/takanawa/env/bin/python scripts/dev/differential_stage2.py
--seeds 38 67 104 --cycles 300 --output out/differential-review-300`。

3 件とも DELU を含む（seed 38 は DELU+CHIV+FLAT、67 は DELU+CHIV、104 は SIMU+DELU+DFIX）。持ち主はこの差を記録して段階 2 を閉じると決めた（decisions D76、spec I-31）。
