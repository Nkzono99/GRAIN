# 半径分布

`[particles]` で分布を指定すると、`rain`、`settle`、`settle_then_adhere` の
どの生成方法でも粒子ごとの半径を抽出します。全て **半径 [m]** の指定です。
直径の測定データを使う場合は、区間境界を 2 で割って入力してください。

| `distribution` | 境界処理前の分布 | 分布を決める値 |
|---|---|---|
| `fixed` | 全粒子が同じ半径 | `radius` |
| `uniform` | 半径 r が一様 | `radius_min`, `radius_max` |
| `normal` | r が正規分布 | `radius` = 平均、`radius_std` = 標準偏差 [m] |
| `lognormal` | ln(r) が正規分布 | `radius` = 中央値、`log_sigma` = 自然対数の標準偏差 |
| `loguniform` | ln(r) が一様 | `radius_min`, `radius_max` |
| `histogram` | 指定した区間ごとの粒子数比 | `radius_edges`, `radius_weights` |

「log の分布」は 2 種類を区別します。対数正規分布 `lognormal` では ln(r) が釣鐘状に分布し、
r では大きい半径側に裾を持ちます。対数一様分布 `loguniform` は、たとえば 10–20 µm と
20–40 µm のような同じ倍率幅の区間に同じ確率を割り当てます。
実測に合わせるときは、分布のパラメータを測定値から決めるか、`histogram` に度数を入力します。
下の数値例は設定方法の説明用で、月面試料の測定値ではありません。

## 最小値・最大値の扱い

`fixed` 以外は `0 < radius_min < radius_max` が必要です。

| `bounds_mode` | 範囲外の扱い | 境界での粒子数 |
|---|---|---|
| `clip` | `r = max(radius_min, min(radius_max, r_draw))` | 範囲外の確率が上下限に集まる |
| `truncate`（既定） | 範囲内の条件付き分布から抽出する | 境界に範囲外の確率を集めない |

一様・対数一様分布は最初から指定範囲に収まるので、両モードで結果は同じです。
正規・対数正規の平均・中央値・標準偏差は **境界処理前** の値です。
処理後の平均・標準偏差がそれらと一致するとは限りません。
`truncate` では正規の平均／対数正規の中央値を範囲内に置きます。
`clip` では範囲外の平均／中央値も扱えます。いずれも `radius` 自体は正の値が必要です。

従来の入力との互換性のため、省略時は `truncate` です。上下限に丸めたい場合は
`bounds_mode = "clip"` を明示します。

## 設定例

`examples/lunar80.toml` の `[particles]` を次で置き換えると、中央値 35 µm、
自然対数の標準偏差 0.35 の対数正規分布を、20–60 µm に clip して生成します。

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

正規分布なら `log_sigma` を取り除き、次の 2 行に変更します。
この例の境界処理前の平均は `radius` の 35 µm、標準偏差は 10 µm です。

```toml
distribution = "normal"
radius_std = 1e-5
```

一様分布は `distribution = "uniform"`、対数一様分布は `distribution = "loguniform"`
とし、`radius_std` と `log_sigma` は取り除きます。
固定半径なら `distribution = "fixed"` とし、上下限と `bounds_mode` も取り除きます。
`radius_std` は正規分布専用、`log_sigma` は対数正規分布専用です。
標準偏差はいずれも正の値にします。`log_sigma` の省略時は 0.2 です。

## 実測ヒストグラム

区間境界と各区間の度数をそのまま並べられます。度数の総和を 1 にする必要はありません。
次は 10–20、20–30、30–40、40–60、60–80 µm の各区間に、粒子数比 10:25:40:20:5
を割り当てる例です。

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

`radius_edges` は正で厳密に昇順、`radius_weights` はその要素数より 1 つ少なくします。
重みは非負で、少なくとも 1 区間に正の重みが必要です。重み 0 の区間は選びません。
各区間の中では **半径 r に関して一様** に抽出します。
重みは区間全体の粒子数比であり、確率密度の高さではありません。
幅が異なる区間にも同じ定義を使います。測定値が質量・体積基準の分布なら、
粒子数基準に換算してから入力してください。

`clip` では区間から抽出した後に上下限に丸めます。上の例では 10% が最小半径、
5% が最大半径に集まります。`truncate` では範囲外の部分を除き、残った度数を正規化します。
境界が区間の途中にある場合は、残る区間幅に比例して重みを減らします。
範囲内に正の確率が残らない `truncate` は入力エラーです。

現行スキーマでは `radius` は全ての分布で必要ですが、`uniform`、`loguniform`、
`histogram` の抽出結果には使いません。生成格子と周期箱の検査には `radius_max` を使います。
質量と慣性モーメントは、抽出した各粒子の半径から計算します。

## 分布だけを確認する

[対数正規の例](../examples/radius_distribution.toml) と
[ヒストグラムの例](../examples/radius_histogram.toml) は、`steps=0`、4096 粒子です。
疎な初期配置を出力するだけなので、静止した充填構造ではありません。
以下はローカル計算機または計算ノードで実行します。

```bash
mkdir -p work/radii
cp examples/radius_distribution.toml work/radii/pem3d.toml
fpm run --profile release -- work/radii/pem3d.toml
```

`work/radii/particles.csv` の `r` 列が抽出した半径です。
`deposition.seed` が同じなら同じ設定・ビルドで再現します。
各分布・境界処理の rain を途中再開した場合も、連続実行と同じ粒径列・粒子状態になります。
ヒストグラムの区間・重みを含む生成設定は checkpoint と照合し、変更した再開は拒否します。

少数粒子では指定した比率からの標本変動があります。粒径を変えて堆積させる際は、
最小粒子に対しても時間刻みが十分小さいことと、最終静止の条件を確認してください。
段階 4 の単分散 80 球の充填率は、多分散の計算結果を保証するものではありません。
分布形状・境界値・再開の検証条件は [検証記録](validation-radius-distributions.md) にまとめています。
