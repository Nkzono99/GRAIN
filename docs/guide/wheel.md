# 車輪で層を走らせる

静止した粒子の層の上で剛体の車輪を転がし、轍、後ろへ飛ぶ粒子、沈下、牽引力、駆動トルクを調べるための機能です。
車輪は床と同じく質量無限大の壁として粒子に働き、前進速度と回転は入力で決めます。高さは固定するか、荷重で動かします。
真球、球集合の剛体（clump）、実測表面の距離場を使う剛体（level-set）の明示配置に対応します。
キーの一覧は [入力パラメータ一覧](../reference/input.md#wheel)、
接触の形と速度の式は [物理モデル](../reference/models.md#車輪) にあります。

## 例題

[examples/wheel.toml](../../examples/wheel.toml) は 1 コアで十数秒の小さな例です。
半径 100 µm の球 288 個を 6 層の格子に並べ、半径 1 mm・グローサー 8 枚の車輪（y の周期全体の幅）を
荷重 2×10⁻⁵ N で下ろし、2 ms から 2 ms かけて 0.05 m/s、滑り率 0.2 まで加速します。

```bash
mkdir -p work/wheel
cp examples/wheel.toml work/wheel/grain.toml
grain work/wheel/grain.toml        # 20000 step（0.02 s）
```

`work/wheel/wheel.csv` に 200 step ごとの車輪の位置・速度・力・トルクが出ます。
例題は形を小さくするために R/r = 10 と格子の層を使っています。研究では R/r = 30〜50 にし、静止させた層を使います。
密な格子の層にはグローサーが食い込まず、車輪は板の先端から次の先端へ乗り移りながら進むので、
中心の高さが `(R + h)(1 − cos(π/N))`（例題では約 70 µm）ほど上下します。
荷重が軽すぎると、回るグローサーが粒子を打つたびに車輪が跳ね上がり、層から離れて飛びます。
`wheel.csv` の `contacts` と `z_m` で、車輪が層に接したまま進んでいることを確かめてください。

## 層を用意する

車輪の計算は `[deposition]` と組み合わせられないので、層は別の計算で作って読み込みます。

**明示配置で読み込む。** 堆積の計算（[堆積配置を作る](packing.md)、[非球形剛体](rigid-clumps.md)）の
`particles.csv` を、車輪の入力の `[particles]` の配列に書き写します。球集合と level-set の剛体では、`particles.csv` の
位置は重心、`r` は体積等価半径（形状の倍率）で、形状の番号は隣の `particles.csv.shapes.csv` にあります。

```python
import csv
from pathlib import Path
from grain_dem import read_particles

bed = read_particles("work/bed/particles.csv")

def rows(values):
    return "[\n" + ",\n".join("  [" + ", ".join(repr(float(v)) for v in row) + "]" for row in values) + "\n]"

lines = [
    "positions = " + rows(bed.position),
    "velocities = " + rows(bed.velocity),
    "angular_velocities = " + rows(bed.omega),
    "orientations = " + rows(bed.orientation),
    "radii = [" + ", ".join(repr(float(r)) for r in bed.radius) + "]",
]
shapes = Path("work/bed/particles.csv.shapes.csv")      # 剛体の形状番号
if shapes.exists():
    with shapes.open() as stream:
        lines.append("shape_ids = [" + ", ".join(row["shape_id"] for row in csv.DictReader(stream)) + "]")
Path("work/wheel/particles.toml").write_text("\n".join(lines) + "\n")   # [particles] に貼る
```

`[particles]` の `radius`、`density`、剛体の `shape_file` または `shape_files`（同じ順）は堆積の入力から写し、
`count` と `[deposition]` は除きます。`repr` で書くので位置と姿勢はそのまま戻ります。
接点の履歴（接線ばね・転がり）は引き継がれないので、層は少し動いて落ち着き直します。
`start_time` を長めにとり、車輪を動かす前に落ち着かせてください。`dt`、材料、接触モデルは堆積の計算と揃えます。

**checkpoint で読み込む。** 車輪のない計算の checkpoint（真球の `PEM3DCK0004`、球集合と level-set の `GRAINRCK0001`）に
`[wheel]` を加えて再開すると、その step に車輪を置き、
接点の履歴を保ったまま続けます。物理設定は `[wheel]` 以外すべて同じにする必要があるので、
層の計算は明示配置（`[deposition]` なし）で落ち着かせたものに限ります。元の入力をコピーし、`[wheel]`、出力、
`run.steps`（通算）と `checkpoint.restart` を加えます。`start_time` は車輪を置いた step から数えます。

## 車輪を置く

```toml
[wheel]
radius = 3e-3                 # R [m]
width = 4e-3                  # 幅 [m]。0 で y の周期長さ全体にわたるリム（準 2 次元）
center = [10e-3, 5e-3, 6.1e-3] # 開始時の中心 [m]
grousers = 12
grouser_height = 3e-4
grouser_thickness = 1e-4
initial_angle = 0.2618        # rad。真下（π/2）に板が来ないように選ぶ
```

車輪の形は 2 通りです。

| `width` | 形 | 箱 | 用途 |
|---|---|---|---|
| 正 | 平らな側面と縁のある 3 次元の車輪 | y は周期でも非周期でもよい | 轍の断面、側方へ押しのけられる粒子、側面の抵抗まで含めた計算 |
| `0` | y の周期長さ全体にわたる側面のない無限円柱 | y の周期境界が必要 | 狭い y の周期箱と組み合わせた、粒子の数倍の厚さの準 2 次元の轍 |

- 有限幅の車輪では、粒子は側面（平面）、縁（側面とリムの境の円）、リムの円柱面、グローサーのそれぞれと接触します。
  グローサーは車輪の幅いっぱいに付き、その側面はリムの側面をそのまま外へ延ばします（[物理モデル](../reference/models.md#車輪)）。
- 周期的な x の長さは、グローサーを含む車輪の直径と最大半径の 4 倍の和より大きくします。
  車輪が 1 周期進むと自分の轍の上に戻ってくるので、乱れていない層の上を走らせたい距離より長い箱にします。
- 有限幅の車輪で y を周期にするときは、y の長さを `width` と最大半径の 4 倍の和より大きくします。
  側方へ押しのけられた粒子が隣の周期の車輪に届かないように、実際には車輪の幅の 2〜3 倍以上をとります。
  y を周期にしない場合は、層の側端から粒子が崩れるので、車輪の両側に十分な幅の層を置きます。
- 計算の費用は層の粒子数でほぼ決まり、車輪の接点の探索と力の和は車輪の近くの粒子だけを調べます。
  10⁵ 粒子での 1 step の時間は [車輪の記録](../records/2026-12-11-wheel.md) にあります。
- 開始時の車輪は、グローサーを含めて層の表面と床から離して置きます。粒子と大きく重なった状態で始めると、
  その粒子が大きな力で弾き飛ばされます。`vertical = "load"` で上から下ろすのが確実です。
  粒子の中心が車輪の中に入るとエラーで止まります。
- 車輪と床は接触しません。車輪（グローサーの先端を含む）が床に届くとエラーで止まるので、層は十分に厚くします。

## 動かす

```toml
speed = 0.05          # 前進速度 [m/s]
slip = 0.2            # 滑り率。ω = speed / (R (1 − slip))
start_time = 0.02     # この時刻まで静止（荷重のときは沈下だけ）
ramp_time = 0.01      # 速度と回転を線形に上げる時間
vertical = "load"
load = 2e-4           # 荷重 [N]（車輪の重さを含む）
mass = 2e-5           # 上下の運動の質量 [kg]
```

- 回転は `slip` か `angular_velocity` で与えます。正の角速度で前（+x）に転がり、滑りのない転がりは `ω = speed/radius` です。
  `angular_velocity = 0` と正の `speed` で、回らずに引きずられる車輪になります。
- `vertical = "fixed"` では高さが一定で、沈下は起こらず、層から受ける鉛直力が変わります。
  `vertical = "load"` では `mass` の質量が `load` で押し下げられ、層からの鉛直力と釣り合う深さまで沈みます。
- 接触の粘性は粒子の質量で決まるので、`mass` が粒子より桁違いに大きいと、車輪の上下の振動がなかなか減衰しません。
  上下の振動が問題になるときは、`mass` を小さくするか、`start_time` までの沈下の時間を長くします。
- 摩擦係数は `friction` で粒子間と別に指定できます。付着は `[adhesion]` のモデルを床と同じく使い、`adhesion = false` で切れます。
- 時間刻みは層の計算と同じ考え方で決めます。リムの表面の速さ `ωR = speed/(1 − slip)` での衝突でも食い込みが小さいことを確かめてください。

## 結果を読む

```python
from grain_dem import read_wheel

wheel = read_wheel("work/wheel/wheel.csv")
pull = wheel["fx_mean_n"]               # 牽引力（前向きが正）[N]
drive = -wheel["torque_y_mean_n_m"]     # 回転を保つ駆動トルク [N m]
sinkage = surface_z - wheel["rim_bottom_z_m"]
```

- 力とトルクは粒子から車輪に働く値です。`fx` が正なら層が車輪を前へ押し、負なら抵抗です。
  `fz` は荷重を支える力で、`vertical = "load"` で静止すると `load` に近づきます。
- 1 step ごとの力は接点の出入りで大きく揺れます。`*_mean_*` の列は前の行からの各 step の平均なので、牽引力やトルクにはこちらを使います。
- 沈下量は、層の表面の高さ（車輪の前方の乱れていない部分。`grain analyse` の高さ分布などで求めます）からリムの最下点を引いて求めます。
- `slip` 列は実際に与えた滑り率です。加速中も `slip` で指定したときは一定です。
- `contacts.csv` では車輪との接点が `j < 0`（リム `-1`、グローサー k が `-1-k`）です。`grain analyse` の配位数には数えません。
- snapshot には車輪の状態が入りません。`snapshot_interval` を `wheel_interval` の倍数にし、同じ step の `wheel.csv` の行と合わせます。

## 球集合の剛体の層

球集合の剛体（`GRAINCLUMP1` の形状ファイル）の層でも、同じ `[wheel]` を使えます。

- 剛体を作る代理球の一つひとつが、真球と同じ式でリムとグローサーに接触します。代理球の力とトルクは剛体の重心に集めます。
- 接触の有効質量は剛体の質量、有効半径は代理球の半径から決めます（[物理モデル](../reference/models.md#車輪)）。
- 一定付着では、一つの剛体の近い代理球の接点が同じ部品（リム、グローサー k）と接するとき、床と同じく引き剥がし力を分け合います。
- 球集合の制約（転がり抵抗なし、`mindlin`、一定付着のみ）はそのまま適用されます。
- 同梱の Apollo 11 の 24 形状では、代理球の和が元の形の体積の 37〜73%（平均 60%）しか覆いません。
  質量は元の形の体積で数え、層は代理球の形で詰まるので、同じ個数・同じ体積等価半径の真球より薄く重い層になります
  （[記録](../records/2026-12-11-wheel-clumps.md)）。真球の層と比べるときは、層の厚さか質量のどちらを揃えるかを決めてください。
- 周期軸の長さは、最大の代理球の半径を最大半径として上と同じ条件を満たす必要があります。
- 車輪の接点は `contacts.csv` に代理球番号 `i` と `j < 0` で書きます。
- 球集合は 1 ランクで計算します（MPI のランク分割は真球だけです）。OpenMP のスレッドは使えます。

## 実測表面の距離場を使う層

[実測形状の level-set 剛体](levelset-bodies.md) には、CT メッシュを変換した `GRAINLS1` を使います。
[小さな例題](../../examples/wheel-levelset.toml) は Apollo 11 の compact-01 を 24 個並べ、
有限幅の車輪を降ろして 11.3 ms から駆動します。着地と接触を確かめるための疎な配置です。

```bash
mkdir -p work/wheel-ls
grain models levelset compact-01 --output work/wheel-ls/shapes
cp examples/wheel-levelset.toml work/wheel-ls/grain.toml
OMP_NUM_THREADS=4 grain-sim work/wheel-ls/grain.toml
```

- 形状の変換には `pip install '.[shapes]'` で入る SciPy が要ります。変換は一度で済みます。
  複数形状を使う場合は `compact-01` を `all` に替え、入力に `shape_files` と `shape_ids` を指定します。
- 走行を調べるときは、同じ level-set 形状で堆積させた層を用意してください。
  球集合で詰めた配置の形状ファイルだけを替えると、外形が大きく重なり、開始時の反力に影響します。
- 各粒子に対してリムと各グローサーを個別に調べ、部品表面上で粒子の距離場が局所的に最も深くなる位置に
  接点を置きます。接点が複数あれば反力と車軸まわりのトルクにすべて寄与します。
  `contacts.csv` の `i` は剛体番号、`j` はリムで `-1`、グローサー k で `-1-k` です。
- 周期長の判定には、剛体の外接半径を使います（[入力の制約](../reference/input.md#wheel)）。
  転がり抵抗なし、接線は Mindlin、付着を使う場合は一定付着に限ります。1 MPI ランクで OpenMP を使えます。
- 鉛直反力を調べる場合は、標準出力の `contacts found late` と `largest offset / radius` も記録してください。
  遅れが大きければ、同じ短い区間を表面点間隔（`--spacing`）を狭めて比較します。
  生成物は別のディレクトリに置き、各解像度で元の入力から始めます。形状ファイルの異なる checkpoint は使えません。
  [実測粒子 24 形状での衝突試験](../records/2026-12-15-wheel-refinement.md)を参考に、
  表面点間隔と探索の余白を別々に変え、接触開始の時刻、最大反力、力積を比較してください。

### 車輪だけ探索の余白を広げる

粒子間と床の探索を変えずに、リム・グローサーに触れる細い突起の検出を調べるには、
既存の `[wheel]` に次の 1 行を加えます。長さの単位は各粒子の体積等価半径です。

```toml
levelset_search_margin = 0.05
```

省略時は `[levelset] search_margin`（既定値 0.02）を引き継ぎます。車輪のない同じ層の checkpoint から
別々の出力先で始められます。車輪を加えた後の checkpoint ではこの値を変更できません。
余白を広げると、より離れた表面点からも接点を探すため、反力と計算時間の両方が変わり得ます。
標準出力の遅れ件数には床と粒子間の接触も含まれます。車輪の接点は `contacts.csv` の
`j < 0` の行で `offset_m` を確認してください。

## 再開

checkpoint には車輪の状態と車輪との接点の履歴が入るので、`checkpoint.restart` でも `resume = "auto"` でも、
止めずに計算した場合と同じ軌跡と力になります。`[wheel]` の設定は変えられません。
`resume = "auto"` では `wheel.csv` も checkpoint の step までの行を残して追記します。
runops では `wheel.csv` も `work/` に出力し、continuation では `[wheel]` を物理設定として扱います（[runops で運用する](runops.md)）。

## 制限

- 真球、球集合、level-set の明示配置に対応します。`[deposition]`、`[vibration]`、`[tribocharging]` とは組み合わせられません。
- 車輪の横移動・傾き・回転の運動方程式はありません。回転は常に指定した値です。
- 車輪と床の接触はありません。
- 有効半径はリムの円柱面で `rR/(r+R)`、それ以外の面で `r` です（[物理モデル](../reference/models.md#車輪)）。
  有限幅のリムの縁とグローサーの継ぎ目では、接点の切り替わりで力が不連続になります。
- 真球の MPI 計算では他の接点と同じく全ランクが同じ車輪の状態を持ちます（[MPI ビルド](mpi.md)）。
