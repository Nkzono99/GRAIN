# 半径分布

`[deposition]` で粒子を生成するとき、`[particles]` で半径の分布を指定します。
どの生成手順（`rain`、`settle`、`settle_then_adhere`）でも使えます。
値はすべて**半径** [m] です。直径の測定値を使う場合は 2 で割ってください。

## 分布の種類

| `distribution` | 分布（境界処理の前） | 決める値 |
|---|---|---|
| `fixed` | 全粒子が同じ半径 | `radius` |
| `uniform` | r が一様 | `radius_min`, `radius_max` |
| `normal` | r が正規分布 | `radius` = 平均、`radius_std` = 標準偏差 [m] |
| `lognormal` | ln r が正規分布 | `radius` = 中央値、`log_sigma` = ln r の標準偏差（既定 0.2） |
| `loguniform` | ln r が一様 | `radius_min`, `radius_max` |
| `histogram` | 区間ごとの粒子数の比 | `radius_edges`, `radius_weights` |

対数正規分布は ln r が釣鐘状で、r では大きい側に裾を持ちます。
対数一様分布は 10–20 µm と 20–40 µm のように同じ倍率の幅の区間に同じ確率を割り当てます。

## 上下限の扱い

`fixed` 以外では `0 < radius_min < radius_max` を指定します。

| `bounds_mode` | 範囲外の扱い |
|---|---|
| `truncate`（既定） | 範囲内の条件付き分布から抽出する。境界に確率が集まらない |
| `clip` | 抽出後に `max(radius_min, min(radius_max, r))` に丸める。範囲外の確率が上下限に集まる |

- 一様・対数一様は最初から範囲内なので、両者の結果は同じです。
- 正規・対数正規の平均・中央値・標準偏差は**境界処理の前**の値です。処理後の統計量とは一致しません。
- `truncate` では正規の平均・対数正規の中央値を範囲内に置きます。`clip` では範囲外でも構いません。
- `radius` は `uniform`、`loguniform`、`histogram` の抽出には使いませんが、入力は必要です。
  生成の格子と周期箱の検査には `radius_max` を使います。
- `settle` と `settle_then_adhere` の初期格子は `radius_max` に応じて変わります。
  上限を変えると、分布の変化に加えて、格子の列数・高さの変化も最終充填率に影響します。
  詳細は [堆積配置の作成](packing.md#生成手順を選ぶ) を参照してください。

## 設定例

中央値 35 µm、ln r の標準偏差 0.35 の対数正規分布を、20–60 µm に丸める例です。

```toml
[particles]
count = 80
density = 3000.0
radius = 3.5e-5
distribution = "lognormal"
log_sigma = 0.35
radius_min = 2e-5
radius_max = 6e-5
bounds_mode = "clip"
```

正規分布にするには `log_sigma` を消して次の 2 行に変えます（平均 35 µm、標準偏差 10 µm）。

```toml
distribution = "normal"
radius_std = 1e-5
```

一様・対数一様にするには `distribution` を `"uniform"`／`"loguniform"` にし、`log_sigma` と `radius_std` を消します。
単分散に戻すには `distribution = "fixed"` とし、上下限と `bounds_mode` も消します。

## 測定ヒストグラム

区間の境界と各区間の度数を並べます。度数の合計を 1 にする必要はありません。
次は 10–20、20–30、30–40、40–60、60–80 µm に粒子数の比 10:25:40:20:5 を割り当てる例です。

```toml
[particles]
count = 80
density = 3000.0
radius = 3.5e-5
distribution = "histogram"
radius_edges = [1e-5, 2e-5, 3e-5, 4e-5, 6e-5, 8e-5]
radius_weights = [10, 25, 40, 20, 5]
radius_min = 2e-5
radius_max = 6e-5
bounds_mode = "clip"
```

- 区間の中では r について一様に抽出します。重みは区間全体の粒子数の比で、確率密度の高さではありません。
- 重み 0 の区間は選ばれません。
- 質量・体積基準の分布は、粒子数基準に換算してから入力してください。
- `clip` では抽出後に丸めるので、上の例では 10% が最小半径、5% が最大半径になります。
  `truncate` では範囲外を除いて正規化し、境界が区間の途中にあれば残る幅に比例して重みを減らします。

上の数値は書き方の例で、月面試料の測定値ではありません。

## 分布だけを確かめる

[examples/radius_distribution.toml](../../examples/radius_distribution.toml)（対数正規）と
[examples/radius_histogram.toml](../../examples/radius_histogram.toml) は `steps = 0`・4096 粒子で、
疎な初期配置を書き出すだけです。`particles.csv` の `r` 列で抽出結果を確認できます。

```bash
mkdir -p work/radii
cp examples/radius_distribution.toml work/radii/grain.toml
grain work/radii/grain.toml
```

## 注意

- 同じ `seed`・設定・ビルドなら同じ粒径列になり、途中で再開しても連続実行と一致します。
  分布の設定を変えた再開は拒否します。
- 少数の粒子では指定した比から標本変動があります。
- 粒径を変えたら、最小の粒子に対して `dt` が十分小さいことと、静止の条件を確認してください
  （[時間刻みと剛性](packing.md#時間刻みと剛性)）。
