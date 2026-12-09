# 差フーリエの最近接原子の完全名

2026-10-23、spec §9.2。`stage1/map-labels`はmain 05064a6から分け、
数値切出し`stage1/map-extrema`とは独立に検証する。

## 原因と変更

計算用scattererは残基番号を除いた名前を持つため、Highest/Deepestの括弧内で
`C1_1`が`C1`になっていた。既存の`model.cif_labels`は原子順に完全名を保持する。
数値計算が終わってからscattererのコピーだけへ完全名を付け、最近接原子名の
出力へ使う。計算用モデルのラベル・数値を変えず、名前の一意性も仮定しない。

`output_structure`は原子数と、利用できる入力原子のindex/完全名/計算用名の
対応を検査し、不整合はValueErrorにする。開発用のSHELXL FCF再構成にも
同じ表示用コピーを渡す。面内cut・層軸寄与・極値補間・Q一覧・尺度は変更しない。

## 検証

- 関連単体121 passed（2.62秒）。Fourier・FCF比較・反射・格子・listingを含む。
- ラベル単体5 passed（0.94秒）。異残基同名、等方性/異方性U、占有率、
  原子順・単位格子・空間群の保持、元ラベルの独立性、不整合拒否を確認。
  製品とFCFの名前が完全名で一致し、同一入力を旧表示経路でも回して
  Highest/Deepestの高さ・位置・括弧距離が完全一致することを確かめた。
- 追加のSHELXL対照1 passed（2.57秒）。別々のSFACを持つ同名C1を
  3残基に分け、製品の2行と、SHELXL自身のFCFから再構成した2行が
  高さ・位置・括弧距離・完全名を含め既存の仕様基準内で一致した。
  `out/map-labels/residue-9c4740b.log`と同名basetempへ保存。
- 別モデルレビューは修正必須の指摘なし（05064a6..9c4740b）。
- 同HEADの通常全体777 passed・5 xfailed（382.81秒）。CCDC2件の回帰を含む。
- slow全体239 passed・21 xfailed（492.16秒）。コードは固定し、数値枝の結果を流用していない。

SHELXLは`dev.shelxl.run`の鍵経由、`-t1`、メモリ上限2gで実行する。
CCDCはmainの2ファイルへgit外symlinkを張り、全体試験に含める。
