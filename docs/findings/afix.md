# AFIX の扱い

## iotbx.shelx が扱うもの・扱わないもの

`iotbx.shelx.parsers.afix_parser` が constraint を作るのは m = 1, 2, 3, 4, 8, 9, 13, 14, 15, 16（riding/rotating の H）だけで、n は 7, 8 → rotating、4, 8 → stretching としか見ていない。次のものは**何もせずに読み飛ばす**（原子は自由に動く）:

- m = 0 のすべて（AFIX 1, 2, 3, 4, 6, 7, 8, 9 …）
- フィッティングで形を決める剛体基（AFIX 56, 66, 106, 109, 116 など）
- m = 12（乱れた CH3）と m > 16（FRAG）
- m = 0 の AFIX 行に書いた sof・U

## マニュアルの定義（n の意味）と takanawa での対応

| n | マニュアル | takanawa（`takanawa.shelx.build`） |
|---|---|---|
| 1 | 座標・sof・U を固定 | grad フラグを外す |
| 2 | sof・U を固定、座標は自由 | grad フラグを外す |
| 3 | 直前の riding でない原子に座標が乗る（m=0） | `rigid_riding_expandable_group`（sizeable=False） |
| 4 | n=3 ＋ X–H 距離が伸び縮み（m=0） | 同上、sizeable=True |
| 5 | 剛体基の従属原子（n=6/9 の後は自動） | 直前の剛体基に続ける |
| 6 | 次の原子を pivot とする剛体基。他の原子は pivot のまわりに回転し、並進は全原子に共通 | `rigid_rotatable_expandable_group(center=最初の原子)` |
| 7 | 直前の原子 X に乗り、Y–X 結合のまわりに回転。X は（その基の原子を除いて）ちょうど 1 つの原子 Y と結合 | `rigid_pivoted_rotatable_group` の派生（Y が対称操作で生成される原子でもよいように拡張） |
| 8 | n=7 ＋ X–H 距離が伸び縮み | 同上、sizeable=True |
| 9 | 伸び縮みする剛体基 | n=6 と同じクラスで sizeable=True |

そのほか（2026-10-11 のレビューを受けて）:

- n=5 は、riding（n=3, 4）や rotating（n=7, 8）の原子で中断された剛体基を再開する（`AFIX 6 / C2 C3 / AFIX 43 / H3 / AFIX 5 / C4`、剛体のメチル基の `AFIX 35`）。AFIX 0 や n=1, 2 の AFIX で剛体基は閉じる。
- n=0（m ≠ 0）は、最初のサイクルの前に形を整えるだけで、constraint はかけない。.res から始める場合は、座標をそのまま使い、原子は自由に動く（notes に出す）。
- n=1, 2 は m に関係なく、座標・sof・U（n=1）または sof・U（n=2）を固定する。
- AFIX の d が 0 なら既定値（マニュアルの `d[#]`）。
- n=3 の riding の pivot は「直前の riding でない原子」で、剛体基の原子でもよい。
- AFIX の sof・U は、次の AFIX 命令（n=5 を含む）までの原子に効く。
- m=12（乱れた CH3）は未対応。

m ≠ 0 で形をフィッティングする剛体基（AFIX 66 など）は、精密化済みの .res なら座標がすでにその形なので、今の座標のまま剛体として扱う。.ins で座標が理想化前の場合のフィッティングは未実装。

## smtbx の剛体クラスの回転中心（C++ を読んだ結果）

- `rotatable_expandable_group::linearise`（rigid.cpp）は、pivot と基の原子の重心 c を使って `r' = p_new + s·(r − p0)·R` を計算している。重心は打ち消し合うので、実質は pivot まわりの回転と pivot の並進。AFIX 6 の自由度（並進 3 ＋ 回転 3）と同じ。
- `pivoted_rotatable_group::linearise` は、X（pivot）に乗り、**現在の** Y→X 方向を軸に、初期の X→H ベクトルを azimuth だけ回す。SHELXL は各サイクルで「X と同じ並進 ＋ 接線方向の回転」を足していくので、軸が動いたときの合成のしかたに 2 次の差が出うるが、収束付近では無視できる。

## 以前の試作でずれた理由の推定

試作では m=0 の AFIX 6/7 をどちらも `rigid_rotatable_expandable_group`（回転 3 自由度）で代用していた。AFIX 7 は Y–X 軸まわりの 1 自由度なので、残りの 2 自由度の分だけ H が動けてしまい、大きくずれたと考えられる。

## 確認できたこと（CCDC 2506278）

ある O の後に AFIX 7（H 2 個）、AFIX 0 を挟まずに AFIX 6（O と H 2 個）が続く並びを含む。上の対応で組み立てると、精密化前の H 164 個が SHELXL の位置から分率 1e-5 の範囲で一致した（0.001 Å 未満）。精密化したあとの比較は `docs/findings/regression-results.md`。
