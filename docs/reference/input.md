# 入力ファイル

GRAIN は 1 回の計算につき 1 つの TOML ファイルを読みます。値はすべて SI 単位です。
完全な例は `grain init grain.toml` で作れる 30 球の雛形と、[examples/](../../examples/) にあります。

## 共通の規則

- 未知の節・キーと誤字はエラーです。型、配列の長さ、有限性（NaN と ±Inf を拒否）も検査します。
  入力エラーのときは計算も出力もせず、非ゼロで終了します。
- 実数の項目には整数リテラルも書けます。
- 無効にしたモデルに有効なパラメータを付けた設定はエラーです
  （例: `contact.normal = "none"` と `[material]`、`adhesion.model = "none"` と `pull_off_force`）。
- パスは絶対パスか、入力 TOML のあるディレクトリからの相対パスです。空のパスはエラーです。
  `~` や環境変数は展開せず、親ディレクトリも作りません。同名のファイルは上書きし、書けなければ非ゼロで終了します。
- 物理パラメータの既定値はハードコードしていません（付着力など）。必要な値は入力に明示します。

## 節の一覧

| 節 | 必須 | 内容 |
|---|---|---|
| [`[run]`](#run) | 必須 | 時間刻みと step 上限 |
| [`[domain]`](#domain) | | 重力、周期箱、床 |
| [`[particles]`](#particles) | 必須 | 粒子の配置または生成条件 |
| [`[material]`](#material) | 接触時 | 弾性定数 |
| [`[contact]`](#contact) | | 法線・接線の接触モデル |
| [`[rolling]`](#rolling) | | 転がり抵抗 |
| [`[adhesion]`](#adhesion) | | 付着 |
| [`[deposition]`](#deposition) | 生成時 | 堆積の手順と静止判定 |
| [`[vibration]`](#vibration) | | 箱・床の並進振動 |
| [`[output]`](#output) | | 出力ファイル |
| [`[checkpoint]`](#checkpoint) | | checkpoint の保存と再開 |

## [run]

| キー | 内容 | 既定値 |
|---|---|---|
| `dt` | 正の固定時間刻み [s]。自動調整はしません | 必須 |
| `steps` | step 数の上限（0 以上、32 bit 整数）。再開時も通算の値です | 必須 |

`steps = 0` は初期状態をそのまま書き出します。`dt` の決め方は
[堆積配置の作成](../guide/packing.md#時間刻みと剛性) を参照してください。

## [domain]

| キー | 内容 | 既定値 |
|---|---|---|
| `gravity` | `[gx, gy, gz]` [m/s²] | `[0, 0, -1.62]` |
| `lengths` | 箱の `[Lx, Ly, Lz]` [m]。周期軸以外の値は境界を作りません | `[0, 0, 0]` |
| `periodic_axes` | `[]`, `["x"]`, `["y"]`, `["x", "y"]` | `[]` |
| `floor_offset` | 床面 `n·x = offset` の offset [m]。指定すると床が有効になります | 床なし |
| `floor_normal` | 床から粒子側への法線。内部で単位化します。`floor_offset` が必要 | `[0, 0, 1]` |

- 周期軸の長さは最大半径の 4 倍より大きくします（JKR ではさらに引き離し距離の 2 倍を加えます）。
  接点を最小像で一意に決めるための制限で、粒子が自分の周期像や同じ相手の複数の像と同時に接触する配置は扱いません。
- 周期軸の座標は毎 step `[0, L)` に戻します。
- 床は固定された無限平面です。床を使うには有効な接触モデルが必要です。
  粒子中心が `n·x <= offset` になる入力や時間発展はエラーです。
  床の法線は各周期軸と直交させます（周期像の間で床がずれないようにするため）。
- 床がなければ `z < 0` も自由空間の座標です。

## [particles]

実験的な非球形剛体は `shape_file = "particle.clump"` で指定します。
複数形状は `shape_files = ["a.clump", "b.clump"]` と
粒子ごとの1始まりの `shape_ids = [1, 2, ...]` を使います。
`shape_ids` を省略すると形状を順に繰り返します。
パスはTOMLからの相対位置です。形状・質量・未対応機能については
[非球形剛体](../guide/rigid-clumps.md)を参照してください。

粒子の与え方は 2 通りです。

- **明示配置:** `positions` などで全粒子を並べます。自由落下や衝突の試験に使います。
- **生成:** `count` と半径分布を指定し、`[deposition]` で堆積させます。

両者のキーは併用できません。生成用のキーを `[deposition]` なしで書くとエラーです。

### 共通

| キー | 内容 | 既定値 |
|---|---|---|
| `radius` | 正の基準半径 [m]。意味は下記 | 必須 |
| `density` | 全粒子共通の正の密度 [kg/m³] | 必須 |

`radius` は明示配置と `fixed` では共通の半径、`normal` では平均、`lognormal` では中央値です
（いずれも境界処理の前）。`uniform`、`loguniform`、`histogram` では抽出に使いませんが、入力は必要です。

### 明示配置

| キー | 内容 | 既定値 |
|---|---|---|
| `positions` | `[[x1, y1, z1], [x2, y2, z2], ...]` [m]。行数が粒子数になります | 必須 |
| `velocities` | 各粒子の `[vx, vy, vz]` [m/s] | すべて 0 |
| `angular_velocities` | 各粒子の `[wx, wy, wz]` [rad/s]、空間座標系 | すべて 0 |
| `orientations` | 各粒子の単位クォータニオン `[qw, qx, qy, qz]` | すべて `[1, 0, 0, 0]` |
| `radii` | 各粒子の半径 [m] | すべて `radius` |

配列はすべて `positions` と同じ行数にします。
クォータニオンは `|q·q − 1| <= 1e-10` を満たす必要があり、丸め誤差だけを単位化します。
たとえば z 軸まわりに +90° 回した姿勢は `orientations = [[0.7071067811865476, 0, 0, 0.7071067811865476]]` です。
姿勢の規約は [物理モデル](models.md#姿勢) を参照してください。

### 生成

| キー | 内容 | 既定値 |
|---|---|---|
| `count` | 生成する粒子数（正） | 必須 |
| `distribution` | `fixed`, `uniform`, `normal`, `lognormal`, `loguniform`, `histogram` | `fixed` |
| `radius_min`, `radius_max` | 半径の下限・上限 [m]、`0 < min < max` | `fixed` 以外で必須 |
| `bounds_mode` | `truncate`: 範囲内の条件付き分布から抽出、`clip`: 範囲外を上下限に丸める | `truncate` |
| `radius_std` | 正規分布の標準偏差 [m]（境界処理の前） | `normal` で必須 |
| `log_sigma` | 対数正規分布の ln(r) の標準偏差 | `0.2` |
| `radius_edges` | ヒストグラムの区間境界の半径 [m]。正、厳密に昇順、2 要素以上 | `histogram` で必須 |
| `radius_weights` | 各区間の粒子数の重み。非負で 1 つ以上が正、要素数は `radius_edges` より 1 少ない | `histogram` で必須 |

- `fixed` に上下限や分布パラメータを付けるとエラーです。`radius_std` は `normal`、
  `log_sigma` は `lognormal`、`radius_edges`/`radius_weights` は `histogram` 専用です。
- `truncate` の `normal`/`lognormal` では `radius` を範囲内に置きます。
  `truncate` の `histogram` で、範囲内に正の重みが残らない設定はエラーです。
- 生成した粒子の速度・角速度は 0、姿勢は `[1, 0, 0, 0]` です。

分布の定義と設定例は [半径分布](../guide/radius-distributions.md) にあります。

## [material]

`[contact]` で接触を有効にしたときに必要です。

| キー | 内容 | 既定値 |
|---|---|---|
| `young_modulus` | 正の Young 率 [Pa] | 必須 |
| `poisson_ratio` | Poisson 比、`-1 < ν < 0.5` | `0.25` |
| `wall_young_modulus` | 床の Young 率 [Pa] | 粒子と同じ |
| `wall_poisson_ratio` | 床の Poisson 比 | 粒子と同じ |

## [contact]

節を省略すると `normal = "none"` となり、粒子は接触せずに運動します。

| キー | 内容 | 既定値 |
|---|---|---|
| `normal` | `"none"`, `"hertz"`, `"linear"` | 必須（節を省略したときだけ `"none"`） |
| `tangential` | `"mindlin"`（単一ばね）、`"mdr"`（部分滑りを解像する弾性床） | `"mindlin"` |
| `restitution` | 減衰係数を決める反発係数、`0 < e <= 1` | 接触時は必須 |
| `friction` | Coulomb 摩擦係数 μ（非負）。粒子間・床で共通 | 接触時は必須 |
| `reference_overlap_ratio` | 線形モデルの参照食い込み／平均半径（正） | `0.05` |
| `tangential_damping_ratio` | 接線粘性／法線粘性（非負） | `1.0` |

`restitution` は粘性係数を決める入力で、衝突で測る反発係数とは厳密には一致しません。
式は [物理モデル](models.md#法線力) を参照してください。

## [rolling]

| キー | 内容 | 既定値 |
|---|---|---|
| `model` | `"none"`, `"epsd"`, `"constant"` | 節あり: `"epsd"`、節なし: 無効 |
| `friction` | 転がり摩擦係数 μr（非負） | 有効時は必須 |
| `damping_ratio` | EPSD の粘性比 ηr（非負）。`epsd` 専用 | `0.3` |

接触が無効なときに `[rolling]` を書くとエラーです。ねじり抵抗はありません。

## [adhesion]

| キー | 内容 | 既定値 |
|---|---|---|
| `model` | `"none"`, `"constant"`, `"jkr"` | 節あり: `"constant"`、節なし: 無効 |
| `pull_off_force` | 一定付着の引き剥がし力 Fc > 0 [N]。`constant` 専用 | `constant` で必須 |
| `work_of_adhesion` | JKR の分離仕事 W > 0 [J/m²]（同種面では表面エネルギーの 2 倍）。`jkr` 専用 | `jkr` で必須 |

JKR は `normal = "hertz"` と組み合わせます。引き剥がし力は `1.5 π W R*` です。

## [deposition]

`[deposition]` があると、`[particles]` は生成の指定になります。
x/y 周期境界、`+z` を向いた水平の床、鉛直下向きの重力が必要です。
手順の選び方と静止判定の考え方は [堆積配置の作成](../guide/packing.md) にあります。

| キー | 内容 | 既定値 |
|---|---|---|
| `mode` | `rain`, `settle`, `settle_then_adhere` | 必須 |
| `seed` | Park–Miller 乱数の初期値、1〜2147483646 | `42` |
| `interval` | `rain` の投入間隔 [s] | `0.001` |
| `height` | `rain` で床または既存粒子の最上端から測る投入高さの余裕 [m] | `1e-4` |
| `speed` | 投入時の下向き速度 [m/s]（0 以上） | `0` |
| `kinetic_scope` | 静止判定に使う運動エネルギー。`total`: 並進＋回転、`translation`: 並進のみ | `"total"` |
| `kinetic_tolerance` | 静止判定の運動エネルギー閾値 [J] | `1e-20` |
| `force_tolerance` | 残留力 `\|F\|/(mg)` と残留トルク `\|T\|/(mgr)` の最大値の閾値 | `1e-3` |
| `overlap_tolerance` | 最大食い込み `δ/min(Ri, Rj)`（床は `δ/Ri`）の閾値 | `1e-3` |
| `pre_adhesion_kinetic_tolerance` | `settle_then_adhere` で付着を有効にする時点のエネルギー閾値 [J] | `kinetic_tolerance` |
| `pre_adhesion_force_tolerance` | 同じく付着を有効にする時点の力・トルク残差の閾値 | `force_tolerance` |
| `check_interval` | 判定と診断出力の間隔 [step] | `1000` |
| `quiet_checks` | 閾値を連続して満たす回数 | `20` |
| `min_steps` | 静止判定を始める最早の step | `0` |

- 閾値と `interval`、`height` は正、`speed` は 0 以上です。
- `settle_then_adhere` には `none` 以外の付着モデルが必要です。`pre_adhesion_*` はこの手順専用です。
- `[deposition]` がない明示配置の計算でも、診断 CSV は既定の 1000 step ごとに書きます。

## [vibration]

箱と床全体を並進させます。詳しくは [箱・床の振動](../guide/vibration.md) を参照してください。

| キー | 内容 | 既定値 |
|---|---|---|
| `amplitude` | 各軸の正弦変位の振幅 `[Ax, Ay, Az]` [m] | 必須 |
| `frequency_hz` | 周波数 [Hz]（正） | 必須 |
| `start_time` | 振動を始める時刻 [s]（0 以上） | `0` |
| `cycles` | 立ち上がり・立ち下がりを含む全周期数 | `10` |
| `ramp_cycles` | 両端それぞれの包絡線の周期数 | `2` |

`cycles` と `ramp_cycles` は 1 以上の整数で、`cycles >= 2 * ramp_cycles`、1 周期あたり 20 step 以上が必要です。`rain` とは組み合わせられません。

## [output]

| キー | 内容 | 既定値 |
|---|---|---|
| `particles_file` | 最終状態の粒子 CSV | `"particles.csv"` |
| `contacts_file` | 最終状態の接点 CSV | 出力しない |
| `diagnostics_file` | 診断の時系列 CSV | 出力しない |
| `summary_file` | 終了状態の JSON | 出力しない |
| `snapshot_prefix` | 途中の binary snapshot のファイル名の接頭辞 | 出力しない |
| `snapshot_interval` | snapshot の間隔 [step]。`snapshot_prefix` と同時に指定します | 出力しない |

出力ファイル名は互いに別のものにします。形式は [出力ファイル](output.md) にあります。

## [checkpoint]

| キー | 内容 | 既定値 |
|---|---|---|
| `file` | checkpoint の保存先 | 保存しない |
| `interval` | 途中で保存する間隔 [step]。`file` が必要です | 終了時のみ |
| `restart` | 読み込む既存の checkpoint | 新規計算 |

再開できる変更の範囲は [出力ファイル](output.md#checkpoint) と
[堆積配置の作成](../guide/packing.md#途中から再開する) を参照してください。
