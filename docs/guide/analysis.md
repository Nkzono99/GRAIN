# 解析と可視化

## 充填率と配位数（`grain analyse`）

```bash
grain analyse work/lunar80/particles.csv \
  --config work/lunar80/grain.toml --contacts work/lunar80/contacts.csv \
  --output work/lunar80/analysis --plot
```

`--config` は計算に使った TOML です（箱の大きさ、周期軸、床の高さを読みます）。
水平な `+z` の床が必要です。`--bins`（既定 20）で高さ方向の分割数を変えられます。
`--output` のディレクトリに次を書きます。

| ファイル | 内容 |
|---|---|
| `statistics.json` | 全体の指標（下表） |
| `profile.csv` | 高さの区間ごとの体積率 `solid_fraction`、中心がその区間にある粒子数 `particle_count`、平均配位数 `coordination` |
| `packing.png` | 3D 図と高さ分布（`--plot` のとき。`[plot]` extra が必要） |

| `statistics.json` のキー | 定義 |
|---|---|
| `bed_height_m` | 床から最も高い球の上端までの高さ |
| `solid_fraction` | 全球の体積 /（箱の x/y 面積 × `bed_height_m`） |
| `bulk_bounds_m` | 床と最上端からそれぞれ最大直径 1 個分を除いた内部の slab。残らなければ `null` |
| `bulk_solid_fraction` | 内部の slab の体積率 |
| `mean_coordination` | 粒子間の接点数の平均（床との接点は含めない） |
| `bulk_coordination` | 中心が内部の slab にある粒子の平均配位数 |
| `rattlers_below_four_contacts` | 粒子間の接点が 4 未満の粒子数。付着や転がり抵抗で安定な粒子も含みます |
| `max_overlap_ratio` | 周期像と床を含む最大の食い込み比 |
| `nonoverlap_radius_scale` | 全粒子の重なりをなくす一律の半径倍率（BEACH 出力の `shrink` と同じ定義） |

体積は球と水平な slab の交差体積を解析的に積分して求めます。周期像を二重に数えず、
微小な食い込みの部分は体積の和に残ります。
数層の層では床と自由表面の影響が大きいので、全体の値と内部の値を両方報告してください。
`statistics.json` の配位数のキーは `--contacts` を指定したときだけ出力します（`profile.csv` の `coordination` 列は常にありますが、指定しないと意味を持ちません）。

## Python から読む

```python
from grain_dem import read_particles, read_contacts, read_snapshot

packing = read_particles("work/lunar80/particles.csv")   # Packing
packing.position     # (n, 3) [m]
packing.radius       # (n,)   [m]
packing.orientation  # (n, 4) [qw, qx, qy, qz]。姿勢のない旧形式では None

contacts = read_contacts("work/lunar80/contacts.csv")
packing, step, time_s = read_snapshot("work/run/snapshots/snapshot-000000005000.bin")
```

`Packing` は `ids`、`position`、`radius`、`velocity`、`omega`、`orientation` を持ちます。
解析の関数は `grain_dem.analysis`（`statistics`、`height_profile`、`coordination`、`overlap_metrics`）にあります。

## 図と動画

`tools/` に、保存した計算を細かい snapshot 間隔で計算し直して描画する道具があります。
`[visualization]` extra（matplotlib、plotly、imageio-ffmpeg）が必要です。

```bash
.venv/bin/pip install -e '.[visualization]'
# 1. 保存した計算を snapshot 付きで計算し直し、最終結果が元と一致することを確認する
.venv/bin/python tools/replay_for_visualization.py validation/stage4/lunar80 work/lunar80-replay \
  --executable .venv/bin/grain-sim --snapshot-interval 5000
# 2. 図・動画・HTML を作る
.venv/bin/python tools/visualize_packing.py work/lunar80-replay work/lunar80-figures
```

1 つ目の引数は `grain.toml`（または旧名の `pem3d.toml`）と最終出力を持つディレクトリで、
物理条件はそのままに出力と snapshot の設定だけを変えて計算し直します。
最終の CSV・summary・diagnostics が元と一致することを `replay-verification.json` に記録します。
出力先には新しいディレクトリを指定してください。

| 生成物 | 内容 |
|---|---|
| `packing-3d.png` | 最終状態の 3D 図と真上からの図 |
| `settling-stages.png` | 初期、途中、付着直前、最終の比較 |
| `convergence.png` | 運動エネルギー、力・トルクの残差、食い込みと停止閾値の時系列 |
| `settling.mp4`, `settling.gif` | 座標と診断値の動画 |
| `packing-interactive.html` | 回転・拡大、時刻のスライダー、再生ができる自己完結の 3D 表示 |
| `visualization.json` | フレームの時刻、描画条件、入力の SHA-256 |

`--skip-animation` で PNG と HTML だけ、`--only-animation` で動画だけを作ります。

描画の約束:

- 球は DEM の半径のまま描きます（BEACH 出力の半径縮小は適用しません）。
- x/y の主セルの粒子だけを描きます。周期境界を越えた粒子は反対側に現れます。
- 色は各粒子の初期の中心高さで固定し、層の混ざり方を追えるようにしています。
- 姿勢を保存したデータでは、白い印が粒子座標の +z、暗い印が +x を示して回転します。
  姿勢のない旧データでは印を付けません。新旧のフレームを混ぜた動画は作りません。
- 座標は補間しません。snapshot の間隔より短い接触や振動は滑らかには再現されません。

KUDPC では、計算し直しと描画を計算ノードで行います（[開発ガイド](../development.md#kudpc-で実行する)）。
80 球の例を描いた記録は [records/2026-11-10-lunar80-visualization.md](../records/2026-11-10-lunar80-visualization.md) にあります。
