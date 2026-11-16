# 堆積配置を作る

x/y 周期境界の箱で球を床の上に堆積させ、静止した配置を作る手順です。
ここで作った `particles.csv` と `contacts.csv` を、解析や BEACH への受け渡しに使います。
キーの一覧は [入力ファイル](../reference/input.md)、式は [物理モデル](../reference/models.md) にあります。

## 出発点にする入力

| 入力 | 内容 | 用途 |
|---|---|---|
| [examples/lunar80.toml](../../examples/lunar80.toml) | 半径 35 µm の 80 球、350 × 350 µm、`settle_then_adhere` | BEACH に渡した検証済みの配置（[検証](../validation.md#月面条件の-80-球)） |
| `grain init grain.toml` | 半径 35 µm の 30 球、240 × 240 µm、無振動の待機窓つき、`kinetic_scope = "translation"` | 条件比較の雛形。runops も同じ雛形を使います |

どちらも月面重力 1.62 m/s²、密度 3000 kg/m³、E = 10⁸ Pa、Hertz＋Coulomb 摩擦 μ = 0.5、
EPSD 転がり μr = 0.2、一定付着 Fc = 0.17 µN です。
形状を準備するための条件で、特定の月面試料の粒形・粒度・堆積履歴を再現するものではありません。

```bash
mkdir -p work/lunar80
cp examples/lunar80.toml work/lunar80/grain.toml
grain work/lunar80/grain.toml       # 1 コアで約 8 分（物理時間 0.167 s で静止）
```

## 生成手順を選ぶ

| `deposition.mode` | 手順 | 付着 |
|---|---|---|
| `rain` | x/y を一様乱数で選び、現在の最上端から `height` 上の位置に `interval` 秒ごとに 1 球ずつ落とす | 最初から有効 |
| `settle` | 最大半径の約 2.5 倍の間隔の疎な格子に全粒子を置き、小さい乱数のずれを加えて落とす | 入力のとおり |
| `settle_then_adhere` | `settle` と同じ配置を付着なしで沈降させ、予備の静止条件を満たしたら付着を有効にして最終の静止まで計算する | 途中から有効 |

**月面の付着した層には `settle_then_adhere` を勧めます。**
80 球の試験では、付着を最初から有効にした `rain` は単一の接点にほぼ平行なスピンが残って静止判定に達しませんでした。
`settle_then_adhere` は付着前の沈降で形を決めてから付着を入れるので、予備沈降の条件で充填を調整でき、
0.167 s で静止しました（[検証](../validation.md#月面条件の-80-球)）。

- `rain` の投入高さは既存粒子の最上端から測るので、投入間隔が短いと投入面も上がります。
  柱状の配置になったら `interval`、`height`、粒子数を見直してください。
- 初期配置では粒子同士・床との重なりを作りません。
- 乱数は Park–Miller 法で、同じ設定・同じビルドなら初期配置と投入列を再現します。
  コンパイラが異なると、接触の分岐を経た後の座標までは一致しません。

## 粒径を決める

単分散（`fixed`）のほか、一様・正規・対数正規・対数一様・任意のヒストグラムを選べます。
月の土の中央粒径は直径 60〜80 µm 程度ですが、BEACH の要素数は球の数と小さい粒子の分割で決まるので、
BEACH に渡す配置では分布を切り詰めます（例: 半径 20〜60 µm）。
設定方法は [半径分布](radius-distributions.md) を参照してください。
粒径分布は充填率、BEACH の要素数、最小粒子で決まる時間刻みのすべてに効きます。
単分散の検証結果（充填率など）は多分散の配置には流用できないので、分布を変えたら確認し直してください。

## 接触モデルを選ぶ

| 項目 | 推奨 | 理由 |
|---|---|---|
| 法線 `contact.normal` | `hertz` | 弾性の Hertz 則。`linear` は参照食い込みで線形化した比較用 |
| 接線 `contact.tangential` | `mindlin` | 堆積では計算量の少ない単一ばねで十分。斜め衝突の部分滑りが問題なら `mdr` |
| 転がり `[rolling]` | `epsd` | 静止時に振動しない弾塑性ばね型。`constant` は比較用 |
| 付着 `[adhesion]` | `constant` | 粗さで決まる接点の付着力を粒径によらない Fc で与える。`jkr` は清浄で滑らかな面の参照 |

付着力の値は入力に明示します（既定値はありません）。
月の土の接点の付着力は真空中で 0.17〜0.59 µN と推定されており（Nagaashi et al. 2021）、
半径 35 µm の粒子の月面での重さ（約 0.87 nN）の 200〜700 倍です。

## 時間刻みと剛性

`dt` は固定で、自動調整はしません。実際の鉱物の Young 率（数十 GPa）では数十 µm の粒子の `dt` が
ns 以下になるため、Young 率を下げた柔らかい粒子で計算し、**静止時の食い込みが半径の 10⁻³ 以下**に
収まることを条件にします（`overlap_tolerance` の既定値）。

`dt` は接触の固有時間 `√(m*/kn')`（`kn' = 2 E* a` は釣合いでの微分剛性）を十分に分割する大きさにします。
80 球の例（R = 35 µm、E = 10⁸ Pa、Fc = 0.17 µN）では静止時の食い込みが約 7 nm、
固有時間が約 3 µs で、`dt = 10⁻⁷ s` はその約 1/30 です。
粒径や E を変えたら、`dt` を半分にした計算と結果が変わらないことを確認してください。

## 静止判定

全粒子の投入後、`min_steps` 以降に `check_interval` step ごとに次を調べ、
すべてを `quiet_checks` 回続けて満たすと停止します。

- 運動エネルギーが `kinetic_tolerance` 以下
- 残留力 `|F|/(mg)` と残留トルク `|T|/(mgr)` の最大値が `force_tolerance` 以下
- 最大食い込み `δ/min(Ri, Rj)`（床は `δ/Ri`）が `overlap_tolerance` 以下

衝突中に一時的に食い込みが閾値を超えても、それだけでは停止しません（連続回数が数え直しになるだけです）。
結果は `summary.json` の `status` に残ります。

| `status` | 意味 |
|---|---|
| `converged` | 並進＋回転のエネルギーで静止条件を満たした |
| `geometry_converged` | `kinetic_scope = "translation"` で、並進のエネルギーで静止条件を満たした |
| `max_steps` | 静止前に step 上限に達した。**静止した配置ではありません** |

### 形状だけの静止（`kinetic_scope = "translation"`）

GRAIN にはねじり抵抗がないため、接点の法線まわりの自転が減衰せずに残ることがあります。
真球の形状を BEACH に渡すだけなら、回転は形状を変えません。
`deposition.kinetic_scope = "translation"` にすると、エネルギーの条件（予備沈降と最終の両方）を並進だけに適用し、
合格を `geometry_converged` として完全な静止（`converged`）と区別します。
残留力・トルク・食い込み・連続回数の条件は変わらず、角速度と姿勢もそのまま保存します。
回転で形が変わる非球形粒子には使えません。

閾値を緩める前に、`diagnostics.csv` で並進と回転のエネルギー、力の残差を分けて確認してください。

### 付着を有効にする時点（`settle_then_adhere`）

予備沈降の判定には `pre_adhesion_kinetic_tolerance` と `pre_adhesion_force_tolerance` を使えます
（省略時は最終の閾値と同じ）。80 球の例では予備を 10⁻¹⁷ J・残差 0.5、最終を 10⁻²⁰ J・残差 10⁻³ としています。
付着のない疎な層に長く残る微小な揺らぎを待たずに付着へ移り、付着後の静止は厳しい条件で確認するためです。
予備の閾値も配置を決める条件なので、入力と一緒に記録してください。
`diagnostics.csv` の `adhesion_active` が 1 になった時刻で切替を確認できます。

## 結果を確かめる

1. `summary.json` の `status` が `converged` か `geometry_converged` であること。
2. `max_overlap_ratio` が 10⁻³ 以下であること（BEACH 出力はこれを超える配置を拒否します）。
3. `grain analyse` で充填率と配位数を確認すること（[解析と可視化](analysis.md)）。

充填率は内部の slab の値（`bulk_solid_fraction`）で比べます。
数層の層では床と自由表面の影響が大きく、全体の値は小さく出ます。
月面表層の目安 約 0.48（Carrier et al. 1991）と比べる場合も内部の値を使います。
この目安には粒子内の空隙も含まれるため、滑らかな球に課す目標値の選び方は研究上の判断です。

## 途中から再開する

`max_steps` で終わった計算や、長い計算の中断は checkpoint から延長します。
元の入力をコピーし、`run.steps`（**通算**の上限）と出力先、checkpoint の設定だけを変えます。

```toml
[run]
steps = 9000000            # 通算の上限

[checkpoint]
restart = "checkpoint.bin"
file = "continued.bin"
interval = 100000
```

checkpoint には接触履歴、乱数、投入時刻、付着の段階、連続静止のカウンタまで入っているので、
連続して計算した場合と同じ結果になります。物理条件を変えた再開は拒否します。
規則の詳細は [出力ファイル](../reference/output.md#checkpoint) を参照してください。
runops では `runo new --from RUN --continue` で同じことをします（[runops で運用する](runops.md)）。

## 箱を揺らす

沈降の途中に箱と床を振動させ、無振動の対照と比べる手順は [箱・床の振動](vibration.md) にあります。
