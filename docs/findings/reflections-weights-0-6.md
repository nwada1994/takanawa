# 反射と重み、EXTI、BASF の残りの形（0.6.0、issue #11）

公開の構造にあって takanawa が止まっていた形を、SHELXL 2025/1（`-t1`）の出力に合わせた調べ。調べの入力は合成
（`tests/shelxl/probe.py` とその非中心版、データは下の各節）と COD の CIF に入っている `.res` と hkl（番号だけを書く）。

## 1. `LIST 0`、数の無い `LIST`、`LIST 1`

指示では `LIST 0` の例とされた COD 4033323、2240596、4128130 の .ins は、`LIST`（数なし）である。
takanawa が数の無い `LIST` を「LIST 0」と名指して止めていた。

確かめたこと（合成の入力、`name.fcf` の list code を見た）:

| 入力の LIST（最後のものが効く） | ACTA なし | ACTA あり |
|---|---|---|
| 無し | 6 | 4 |
| `LIST 0`（`LIST 4`、`LIST 6` のあとでも） | 6 | 4 |
| `LIST`（`LIST 6` のあとでも） | 4 | 4 |
| `LIST 4`、`LIST 6` | その数 | その数 |

- **`LIST 0` は .fcf を書かないのではない**。何も書かないのと同じ（書かれる）。数の無い `LIST` は `LIST 4`。.res、.lst には行がそのまま写る。ほかの出力は変わらない。
- **`LIST 1`**: `LIST 6` と同じ行（Friedel の対を平均した類、代表の指数、(l, k, h) の順）で、1 行が
  `index h k l fobs F fcalc Fc 位相`（空白 1 つ区切り、F と Fc は小数 2 桁、位相は 1 桁）。F = √max(Fo'², 0)（Fo'² は `LIST 6` の値。負は `0.00`）、Fc = |F0|。**見出しも末尾の行も無い**。
  `LIST 1` でも ACTA の CIF と .lst は `LIST 4` と同じ（入力の写しの行だけが違う）。
- COD 4035151、4342381（`LIST 1`）: .fcf の行と指数は一致し、F と Fc の差は最大 0.01（印字の 1 単位）。4033323、4128130（`LIST`）: LIST 4 の .fcf が `fcf_check` で一致。
- `LIST 2、3、5、7、8、9` は止めたまま（issue #12）。`LIST 2` は `h k l Fo² σ 数` の見出しの無い形、`LIST 3` は別の見出しの CIF 形で、1 のように自然には出ない。
- 調べの中で見た、この変更の前からある CIF の差（main でも同じ）: COD 4342381 の K–C の結合と角が SHELXL の CIF にあって takanawa に無い。4128130 の `_diffrn_reflns_theta_min` が 3.130 と 3.123。
