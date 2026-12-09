# OMIT h k l：書かれた指数と代表の照合（1-2、2026-10-12）

spec §7 と D-24 の確かめ。shelxl 2025/1 を `-t1` で回し、takanawa と同じ入力で比べた。実装は `src/takanawa/reflections.py`（`prepare` の OMIT の部分と `representative`）、警告は `job.refine_files`。比べ合わせは `tests/shelxl/test_listing_compare.py` の OMIT の 3 件（slow）と `test_probe_with_omit_hkl_agrees_with_shelxl`。

## 規則

shelxl は、OMIT で書かれた指数を、その類の代表とだけ比べる。代表は、類（対称の同値。中心対称では Friedel 対も類に入る。MERG 2 の非中心では Friedel 対を含まない。MERG 3 では含む）の中で (l, k, h) が最大の指数で、.fcf の代表と同じ（I-23）。書かれた指数が代表でなければ、類があっても何も除かない。shelxl は何も言わない。

類を除くと、その類の同値な反射がすべて rejected に入る。Friedel 対の相手は残る（MERG 2 の非中心）。

## shelxl で確かめたこと

| 構造 | MERG | 書いた OMIT | shelxl の unique（何も除かない時） | 結果 |
|---|---|---|---|---|
| 2244206（P2₁2₁2₁、非中心） | 2 | `OMIT -10 3 4`（代表） | 3786 | 3785、rejected 90 → 94（類の 4 本） |
| 同 | 2 | `OMIT 10 3 -4`（同じ類で、代表ではない） | 3786 | 3786（何も除かない） |
| 同 | 2 | `OMIT -10 -3 -4`（同じ類で、代表ではない。takanawa の内部の添字） | 3786 | 3786（何も除かない） |
| 1573263（P2₁/c、中心対称） | 2（既定） | `OMIT -1 1 9`（代表） | 4816 | 4815、rejected 728 → 737 |
| 同 | 2 | `OMIT 1 1 -9`（同じ類で、代表ではない） | 4816 | 4816（何も除かない） |
| 同 | 2 | `OMIT -11 0 2`、`OMIT -11 0 4`（二つの代表）と `OMIT 11 0 -2`（代表ではない） | 4816 | 4814（類は 2 つ、各 5 本の raw。rejected 728 → 738）、takanawa も 4814、5 本ずつ |
| 同 | 2 | `OMIT 0 0 1`（系統的消滅の指数） | 4816 | 4816（何も除かない） |
| 2244034（P1、非中心） | 2 | `OMIT -8 -1 2`（Friedel 対の相手 (8, 1, -2) はデータにある） | 4420 | 4419、相手は残る（rejected 56 → 57） |
| 2244206（P2₁2₁2₁） | 3 | `OMIT 10 3 4`（MERG 3 の代表。Friedel 対を含む） | 2182 | 2181、rejected 90 → 98 |
| 同 | 3 | `OMIT -10 3 4`（MERG 2 の代表。MERG 3 では代表ではない） | 2182 | 2182（何も除かない） |

takanawa は、上の全部で unique が shelxl と一致した。

## 決めたこと（D-24 の実装）

- `reflections.prepare` は、書かれた指数が代表（`representative(h, sg, friedel=not anomalous)`）と一致するものだけ照合する。一致しないものは何も除かない。`anomalous` は MERG 2 の非中心だけ真なので、MERG 3 と中心対称は Friedel を含む類で代表を求める。
- 何も除かなかった OMIT 行には、`job.refine_files` が ` ** Warning: OMIT h k l removed no reflection (...) **` を出す（D-24。shelxl は出さない）。系統的消滅の指数も同じ。
- `representative` は `reflections.py` に移した（`fcf.py` は import する）。

## 注意

- 1573263 で、三つの OMIT を入れると GooF が shelxl 1.326、takanawa 1.325 になる（wR2 は 0.0725 で一致、Data と R1 は一致）。除いた反射の集合は一致している（類ごとの raw の数、5 本）。残りは I-1 と同じ、弱い反射の σ の末尾の桁の差。OMIT を入れない 1573263 は一致する。比べ合わせのテストは、この一つだけ `KNOWN_VALUES` に載せた。
