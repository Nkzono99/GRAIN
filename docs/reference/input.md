# 入力パラメータ一覧

GRAIN の入力 TOML で指定できる全キーを、節ごとにまとめています。
キーの完全な名前は `run.dt` のように「節.キー」です。下の目次から節へ移動するか、
ページ内検索で `wall_young_modulus` のようにキー名を探せます。
入力ファイルの例は [examples/](../../examples/) にあり、`grain init grain.toml` でも作れます。

## 共通の規則

- 未知の節・キーと誤字はエラーです。型、配列の長さ、有限性（NaN と ±Inf を拒否）も検査します。
  入力エラーのときは計算も出力もせず、非ゼロで終了します。
- 数値は SI 単位で入力します。表の `—` は無次元または単位なしです。
  実数の項目には整数リテラルも書けます。文字列は引用符で囲みます。
- 「必須」は、表に示した節やモードを使うときに値を明示する項目です。
- 無効にしたモデルに有効なパラメータを付けた設定はエラーです
  （例: `contact.normal = "none"` と `[material]`、`adhesion.model = "none"` と `pull_off_force`）。
- パスは絶対パスか、入力 TOML のあるディレクトリからの相対パスです。空のパスはエラーです。
  `~` や環境変数は展開せず、親ディレクトリも作りません。同名のファイルは上書きし、書けなければ非ゼロで終了します。

## 節の一覧

| 節 | 指定する条件 | 内容 |
|---|---|---|
| [`[run]`](#run) | 必須 | 時間刻みと step 上限 |
| [`[domain]`](#domain) | 任意（粒子生成時は必須） | 重力、周期箱、床 |
| [`[particles]`](#particles) | 必須 | 粒子の配置または生成条件 |
| [`[material]`](#material) | 接触が有効なとき | 弾性定数 |
| [`[contact]`](#contact) | 任意（床を使う場合は必須） | 法線・接線の接触モデル |
| [`[rolling]`](#rolling) | 任意 | 転がり抵抗 |
| [`[adhesion]`](#adhesion) | 任意 | 付着 |
| [`[deposition]`](#deposition) | 粒子を生成するとき | 堆積の手順と静止判定 |
| [`[vibration]`](#vibration) | 任意 | 箱・床の並進振動 |
| [`[tribocharging]`](#tribocharging) | 任意 | 接触帯電 |
| [`[levelset]`](#levelset) | 任意（level-set 剛体のとき） | 接点のまとめ方、仮想接触球、候補の余白、表面点の一覧 |
| [`[wheel]`](#wheel) | 任意（真球・球集合・level-set の明示配置のとき） | 層の上を走らせる剛体の車輪 |
| [`[output]`](#output) | 任意 | 出力ファイル |
| [`[checkpoint]`](#checkpoint) | 任意 | checkpoint の保存と再開 |

## [run]

| キー | TOML 型 | 単位 | 既定値・必須条件 | 内容・制約 |
|---|---|---|---|---|
| `dt` | 実数 | s | 必須 | 正の固定時間刻み。自動調整はしません |
| `steps` | 整数 | step | 必須 | step 数の上限（0 以上、32 bit 整数）。再開時も通算の値です |

`steps = 0` は初期状態をそのまま書き出します。`dt` の決め方は
[堆積配置の作成](../guide/packing.md#時間刻みと剛性) を参照してください。

## [domain]

| キー | TOML 型 | 単位 | 既定値・必須条件 | 内容・制約 |
|---|---|---|---|---|
| `gravity` | 実数配列（3 要素） | m/s² | `[0, 0, -1.62]` | `[gx, gy, gz]` |
| `lengths` | 実数配列（3 要素） | m | `[0, 0, 0]` | 箱の `[Lx, Ly, Lz]`（非負）。周期軸に境界を作ります |
| `periodic_axes` | 文字列配列 | — | `[]` | 周期境界を有効にする軸名（`"x"` と `"y"`、重複なし） |
| `floor_offset` | 実数 | m | 床なし | 床面 `n·x = offset` の offset。指定すると床が有効になります |
| `floor_normal` | 実数配列（3 要素） | — | `[0, 0, 1]` | 床から粒子側への非ゼロの法線。内部で単位化します。`floor_offset` が必要 |

- 周期軸の長さは最大半径の 4 倍より大きくします（JKR ではさらに引き離し距離の 2 倍を加えます）。
  非球形剛体では、最大の clump 外接半径の 4 倍も上回る必要があります。
  接点を最小像で一意に決めるための制限で、粒子が自分の周期像や同じ相手の複数の像と同時に接触する配置は扱いません。
- 周期軸の座標は毎 step `[0, L)` に戻します。
- 床は固定された無限平面です。床を使うには有効な接触モデルが必要です。
  粒子中心が `n·x <= offset` になる入力や時間発展はエラーです。
  床の法線は各周期軸と直交させます（周期像の間で床がずれないようにするため）。
- 床がなければ `z < 0` も自由空間の座標です。

## [particles]

粒子の与え方は 2 通りです。

- **明示配置:** `positions` などで全粒子を並べます。自由落下や衝突の試験に使います。
- **生成:** `count` と半径分布を指定し、`[deposition]` で堆積させます。

両者のキーは併用できません。生成用のキーを `[deposition]` なしで書くとエラーです。

### 共通

| キー | TOML 型 | 単位 | 既定値・必須条件 | 内容・制約 |
|---|---|---|---|---|
| `radius` | 実数 | m | 必須 | 正の基準半径。意味は下記 |
| `density` | 実数 | kg/m³ | 必須 | 全粒子共通の正の密度 |

`radius` は明示配置と `fixed` では共通の半径、`normal` では平均、`lognormal` では中央値です
（いずれも境界処理の前）。`uniform`、`loguniform`、`histogram` では抽出に使いませんが、入力は必要です。

### 非球形剛体

| キー | TOML 型 | 単位 | 既定値・必須条件 | 内容・制約 |
|---|---|---|---|---|
| `shape_file` | 文字列（パス） | — | 未指定 | 全粒子で使う単一の形状ファイル（clump `GRAINCLUMP1` または level-set `GRAINLS1`）のパス |
| `shape_files` | 文字列配列 | — | 未指定 | 形状ライブラリを構成する形状ファイルのパス。1 件以上、解決後の各パスは最大 1024 文字。形式は先頭で判別し、clump と level-set は混ぜられない |
| `shape_ids` | 整数配列 | — | 形状番号を 1 から順に繰り返す | 粒子ごとの形状番号（1 からライブラリの形状数まで）。要素数は `positions` の行数または `count` |

非球形剛体を使うときは `shape_file` または `shape_files` の一方を指定します。
形状指定がなければ真球になります。`shape_ids` は非球形剛体で指定します。
非球形剛体での `radius` と `radii` は
clump 寸法に掛ける倍率 [m] で、同梱の実測 clump では体積等価半径に当たります。

非球形剛体は明示配置・`rain`・`settle`・`settle_then_adhere` に対応します。接線モデルは `"mindlin"`、
静止判定は `kinetic_scope = "total"` を使い、転がり抵抗は省略します。付着は `constant` だけです。
`[vibration]` は `settle` と明示配置で真球と同じく使えます。
設定例は [非球形剛体](../guide/rigid-clumps.md) にあります。
level-set 剛体（実測表面の距離場で接触する剛体）は同じキーで指定し、制約も clump と同じです
（付着は `constant`、`clump_merge_ratio` の代わりに `[levelset].patch_ratio`）。
[実測形状のまま接触させる](../guide/levelset-bodies.md) を参照してください。

### 明示配置

| キー | TOML 型 | 単位 | 既定値・必須条件 | 内容・制約 |
|---|---|---|---|---|
| `positions` | 実数配列の配列（各 3 要素） | m | 必須 | `[[x1, y1, z1], [x2, y2, z2], ...]`。行数が粒子数になります |
| `velocities` | 実数配列の配列（各 3 要素） | m/s | すべて 0 | 各粒子の `[vx, vy, vz]` |
| `angular_velocities` | 実数配列の配列（各 3 要素） | rad/s | すべて 0 | 各粒子の `[wx, wy, wz]`、空間座標系 |
| `orientations` | 実数配列の配列（各 4 要素） | — | すべて `[1, 0, 0, 0]` | 各粒子の単位クォータニオン `[qw, qx, qy, qz]` |
| `radii` | 実数配列 | m | すべて `radius` | 各粒子の正の半径 |

配列はすべて `positions` と同じ行数にします。
クォータニオンは `|q·q − 1| <= 1e-10` を満たす必要があり、丸め誤差だけを単位化します。
たとえば z 軸まわりに +90° 回した姿勢は `orientations = [[0.7071067811865476, 0, 0, 0.7071067811865476]]` です。
姿勢の規約は [物理モデル](models.md#姿勢) を参照してください。

### 生成

| キー | TOML 型 | 単位 | 既定値・必須条件 | 内容・制約 |
|---|---|---|---|---|
| `count` | 整数 | — | 必須 | 生成する粒子数（正） |
| `distribution` | 文字列 | — | `"fixed"` | `fixed`, `uniform`, `normal`, `lognormal`, `loguniform`, `histogram` |
| `radius_min` | 実数 | m | `fixed` 以外で必須 | 半径の下限。正で `radius_max` 未満 |
| `radius_max` | 実数 | m | `fixed` 以外で必須 | 半径の上限。`radius_min` より大きい値 |
| `bounds_mode` | 文字列 | — | `"truncate"` | `truncate` は範囲内の条件付き分布から抽出し、`clip` は範囲外を上下限に丸める |
| `radius_std` | 実数 | m | `normal` で必須 | 正規分布の正の標準偏差（境界処理の前） |
| `log_sigma` | 実数 | — | `0.2` | 対数正規分布の ln(r) の正の標準偏差。`lognormal` 専用 |
| `radius_edges` | 実数配列 | m | `histogram` で必須 | ヒストグラムの区間境界の半径。正、厳密に昇順、2 要素以上 |
| `radius_weights` | 実数配列 | — | `histogram` で必須 | 各区間の粒子数の重み。非負で 1 つ以上が正、要素数は `radius_edges` より 1 少ない |

- `fixed` に上下限や分布パラメータを付けるとエラーです。`radius_std` は `normal`、
  `log_sigma` は `lognormal`、`radius_edges`/`radius_weights` は `histogram` 専用です。
- `truncate` の `normal`/`lognormal` では `radius` を範囲内に置きます。
  `truncate` の `histogram` で、範囲内に正の重みが残らない設定はエラーです。
- 生成時は鉛直下向きに `deposition.speed` を与え、角速度は 0 です。
  初期姿勢は真球では `[1, 0, 0, 0]`、非球形剛体では乱数で決めます。

分布の定義と設定例は [半径分布](../guide/radius-distributions.md) にあります。

## [material]

`[contact]` で接触を有効にしたときに必要です。

| キー | TOML 型 | 単位 | 既定値・必須条件 | 内容・制約 |
|---|---|---|---|---|
| `young_modulus` | 実数 | Pa | 必須 | 正の Young 率 |
| `poisson_ratio` | 実数 | — | `0.25` | Poisson 比、`-1 < ν < 0.5` |
| `wall_young_modulus` | 実数 | Pa | 粒子と同じ | 床の正の Young 率 |
| `wall_poisson_ratio` | 実数 | — | 粒子と同じ | 床の Poisson 比、`-1 < ν < 0.5` |

## [contact]

節を省略すると `normal = "none"` となり、粒子は接触せずに運動します。

| キー | TOML 型 | 単位 | 既定値・必須条件 | 内容・制約 |
|---|---|---|---|---|
| `normal` | 文字列 | — | 必須（節を省略したときだけ `"none"`） | `"none"`, `"hertz"`, `"linear"` |
| `tangential` | 文字列 | — | `"mindlin"` | `"mindlin"`（単一ばね）、`"mdr"`（部分滑りを解像する弾性床） |
| `restitution` | 実数 | — | 接触時は必須 | 減衰係数を決める反発係数、`0 < e <= 1` |
| `friction` | 実数 | — | 接触時は必須 | Coulomb 摩擦係数 μ（非負）。粒子間・床で共通 |
| `reference_overlap_ratio` | 実数 | — | `0.05` | 線形モデルの参照食い込み／平均半径（正） |
| `tangential_damping_ratio` | 実数 | — | `1.0` | 接線粘性／法線粘性（非負） |

`restitution` は粘性係数を決める入力で、衝突で測る反発係数とは厳密には一致しません。
式は [物理モデル](models.md#法線力) を参照してください。

## [rolling]

| キー | TOML 型 | 単位 | 既定値・必須条件 | 内容・制約 |
|---|---|---|---|---|
| `model` | 文字列 | — | 節あり: `"epsd"`、節なし: 無効 | `"none"`, `"epsd"`, `"constant"` |
| `friction` | 実数 | — | 有効時は必須 | 転がり摩擦係数 μr（非負） |
| `damping_ratio` | 実数 | — | `0.3` | EPSD の粘性比 ηr（非負）。`epsd` 専用 |

接触が無効なときに `[rolling]` を書くとエラーです。ねじり抵抗はありません。

## [adhesion]

| キー | TOML 型 | 単位 | 既定値・必須条件 | 内容・制約 |
|---|---|---|---|---|
| `model` | 文字列 | — | 節あり: `"constant"`、節なし: 無効 | `"none"`, `"constant"`, `"jkr"` |
| `pull_off_force` | 実数 | N | `constant` で必須 | 一定付着の引き剥がし力 Fc > 0。`constant` 専用 |
| `work_of_adhesion` | 実数 | J/m² | `jkr` で必須 | JKR の分離仕事 W > 0（同種面では表面エネルギーの 2 倍）。`jkr` 専用 |
| `clump_merge_ratio` | 実数 | — | `0.3` | 球の集合の非球形剛体（clump）と `constant` 専用（level-set 剛体では `[levelset].patch_ratio`）。同じ剛体の組の代理球の接点が、この比 × 小さい方の剛体の `radius` より近ければ一つの接点として Fc を分け合う（0 以上、0 で代理球の接点ごとに Fc） |

JKR は `normal = "hertz"` と組み合わせます。引き剥がし力は `1.5 π W R*` です。

## [deposition]

`[deposition]` があると、`[particles]` は生成の指定になります。
x/y 周期境界、`+z` を向いた水平の床、鉛直下向きの重力が必要です。
手順の選び方と静止判定の考え方は [堆積配置の作成](../guide/packing.md) にあります。

| キー | TOML 型 | 単位 | 既定値・必須条件 | 内容・制約 |
|---|---|---|---|---|
| `mode` | 文字列 | — | 必須 | `rain`, `settle`, `settle_then_adhere` |
| `seed` | 整数 | — | `42` | Park–Miller 乱数の初期値、1〜2147483646 |
| `interval` | 実数 | s | `0.001` | `rain` の投入間隔 |
| `height` | 実数 | m | `1e-4` | `rain` では床または粒子の最上端からの投入余裕、`settle` 系では初期格子の高さの余裕 |
| `speed` | 実数 | m/s | `0` | 生成時の下向き速度（0 以上） |
| `kinetic_scope` | 文字列 | — | `"total"` | 静止判定に使う運動エネルギー。`total`: 並進＋回転、`translation`: 並進のみ |
| `kinetic_tolerance` | 実数 | J | `1e-20` | 静止判定の運動エネルギー閾値 |
| `force_tolerance` | 実数 | — | `1e-3` | 残留力 `\|F\|/(mg)` と残留トルク `\|T\|/(mgr)` の最大値の閾値 |
| `overlap_tolerance` | 実数 | — | `1e-3` | 最大食い込み `δ/min(Ri, Rj)`（床は `δ/Ri`）の閾値 |
| `pre_adhesion_kinetic_tolerance` | 実数 | J | `kinetic_tolerance` | `settle_then_adhere` で付着を有効にする時点のエネルギー閾値 |
| `pre_adhesion_force_tolerance` | 実数 | — | `force_tolerance` | 同じく付着を有効にする時点の力・トルク残差の閾値 |
| `check_interval` | 整数 | step | `1000` | 判定と診断出力の間隔（1 以上） |
| `quiet_checks` | 整数 | — | `20` | 閾値を連続して満たす回数（1 以上） |
| `min_steps` | 整数 | step | `0` | 静止判定を始める最早の step（0 以上） |

- 閾値と `interval`、`height` は正、`speed` は 0 以上です。
- `settle_then_adhere` には `none` 以外の付着モデルが必要です。`pre_adhesion_*` はこの手順専用です。
- `[deposition]` がない明示配置の計算でも、診断 CSV は既定の 1000 step ごとに書きます。

## [vibration]

箱と床全体を並進させます。詳しくは [箱・床の振動](../guide/vibration.md) を参照してください。

| キー | TOML 型 | 単位 | 既定値・必須条件 | 内容・制約 |
|---|---|---|---|---|
| `amplitude` | 実数配列（3 要素） | m | 必須 | 各軸の正弦変位の振幅 `[Ax, Ay, Az]` |
| `frequency_hz` | 実数 | Hz | 必須 | 周波数（正） |
| `start_time` | 実数 | s | `0` | 振動を始める時刻（0 以上） |
| `cycles` | 整数 | — | `10` | 立ち上がり・立ち下がりを含む全周期数 |
| `ramp_cycles` | 整数 | — | `2` | 両端それぞれの包絡線の周期数 |

`cycles` と `ramp_cycles` は 1 以上の整数で、`cycles >= 2 * ramp_cycles`、1 周期あたり 20 step 以上が必要です。`rain` とは組み合わせられません。

## [tribocharging]

接触による電荷移動を計算します。詳しくは [接触帯電](../guide/tribocharging.md) を参照してください。
真球専用で、有効な `contact.normal` が必要です。

| キー | TOML 型 | 単位 | 既定値・必須条件 | 内容・制約 |
|---|---|---|---|---|
| `model` | 文字列 | — | 必須 | `"none"`, `"donor_acceptor"` |
| `site_length` | 実数 | m | 必須 | サイトの一辺 l0（1e-11 以上） |
| `patch_length` | 実数 | m | `site_length` | 同じ種類のサイトが並ぶ長さ l。`site_length` 以上、その 1e4 倍以下 |
| `donor_fraction` | 実数 | — | 必須 | 担体を渡せるサイトの割合（0 以上） |
| `acceptor_fraction` | 実数 | — | 必須 | 担体を受け取れるサイトの割合（0 以上、`donor_fraction` との和は 1 以下） |
| `transfer_probability` | 実数 | — | 必須 | 向かい合った donor–acceptor で担体 1 個が移る確率（0〜1） |
| `carrier_sign` | 整数 | — | `-1` | 担体の電荷の符号。`-1`: 電子、`1`: 正の担体 |
| `area_scale` | 実数 | — | `1` | 帯電に使う接触面積 / DEM の接触面積（正） |
| `area_increment` | 文字列 | — | `"new_maximum"` | 交換に使う面積の数え方。`"new_maximum"`: その接点の過去最大を超えた分だけ、`"any_increase"`: 面積が増えるたび（Zhang et al. 2024 の式 11） |
| `repelling_field` | 実数 | V/m | `0` | 接点の電場による移動確率の増減の強さ E_r。`0` で電場の影響なし（0 以上） |
| `breakdown_field` | 実数 | V/m | `0` | 絶縁破壊の電場 E_bd。接点の電場がこれを超えると放電する。`0` で放電なし（0 以上） |
| `breakdown` | 文字列 | — | `"stochastic"` | 放電後の電荷。`"upper"`: 電場を E_bd に戻す、`"lower"`: 2 粒子で等分、`"stochastic"`: その間を一様乱数で決める。`breakdown_field` が正のとき指定可 |
| `field` | 文字列 | — | `"pair"` | 接点の電場。`"pair"`: 接触する 2 粒子の電荷のみ、`"local"`: `cutoff` 内のほかの粒子も点電荷として加える |
| `coulomb_force` | 真偽 | — | `false` | `true` で中心間距離 `cutoff` 以内の粒子間のクーロン力を運動方程式に加える |
| `cutoff` | 実数 | m | `0`（最大半径の 5 倍） | 電場とクーロン力の打ち切り距離（0 以上）。`field = "local"` か `coulomb_force = true` のとき指定可。周期軸の長さはこの 2 倍以上（`"local"` では最大半径を足した値の 2 倍以上） |
| `stochastic` | 真偽 | — | `true` | `false` で乱数を使わず期待値を移す |
| `seed` | 整数 | — | `1` | 乱数の種（0 以上） |
| `floor_exchange` | 真偽 | — | `true` | 床との電荷交換の有無 |
| `floor_donor_fraction` | 実数 | — | `donor_fraction` | 床の donor の割合。`floor_exchange = true` のとき指定可 |
| `floor_acceptor_fraction` | 実数 | — | `acceptor_fraction` | 床の acceptor の割合（床の二つの割合の和は 1 以下） |

`model = "none"` には他のキーを付けられません。

## [levelset]

level-set 剛体（`GRAINLS1` の形状ファイル）のときだけ指定できます。長さは剛体の `radius`（体積等価半径）を単位とします。

| キー | TOML 型 | 単位 | 既定値・必須条件 | 内容・制約 |
|---|---|---|---|---|
| `patch_ratio` | 実数 | — | `0.2` | 同じ組の接点がこの比 × 小さい方の半径より近ければ一つの接触として一定付着の Fc を分け合う。接線ばねの履歴は接点が `patch_ratio`/4 以内にとどまる間だけ引き継ぐ。正 |
| `contact_radius_ratio` | 実数 | — | `1.0` | 各接点の Hertz・Mindlin に使う仮想球の半径（この比 × 剛体の半径）。`search_margin` と、指定した場合は `wheel.levelset_search_margin` のそれぞれ 2 倍以上 |
| `search_margin` | 実数 | — | `0.02` | 相手の表面からこの比 × 小さい方の半径より近い表面点を接点の候補にする。正 |
| `list_skin` | 実数 | — | `0.01` | 組ごとの表面点の一覧を作り直すまでに許す2物体の相対的な動き（この比 × 小さい方の半径）。結果は変えず速さだけを変える。`0` で一覧を使わず毎 step すべての点を調べる。0 以上 |

## [wheel]

指定した速度と回転で層の上を転がる剛体の車輪です。軸は y 方向、進行方向は +x です。
使い方は [車輪で層を走らせる](../guide/wheel.md)、接触の幾何と速度は [物理モデル](models.md#車輪) にあります。

| キー | TOML 型 | 単位 | 既定値・必須条件 | 内容・制約 |
|---|---|---|---|---|
| `radius` | 実数 | m | 必須 | リムの半径 R（正） |
| `width` | 実数 | m | `0` | リムの幅（0 以上）。正なら中心 y の両側に `width/2` ずつの平らな側面を持つ 3 次元の車輪で、y は周期でも非周期でもよい。`0` はリムが y の周期長さ全体にわたり側面のない無限円柱になり、y の周期境界が必要 |
| `center` | 実数配列（3 要素） | m | 必須 | 開始時の車輪中心 `[x, y, z]` |
| `speed` | 実数 | m/s | 必須 | 前進速度の目標値（0 以上） |
| `slip` | 実数 | — | `slip` と `angular_velocity` の一方が必須 | 滑り率 s（`0 <= s < 1`）。回転の目標値を `ω = speed / (radius (1 − s))` にする |
| `angular_velocity` | 実数 | rad/s | 同上 | +y まわりの回転の目標値 ω。正で前に転がる（滑りのない転がりは `ω = speed/radius`） |
| `start_time` | 実数 | s | `0` | 車輪が動き始める時刻（0 以上）。車輪を置いた時点から数える |
| `ramp_time` | 実数 | s | `0` | 速度と回転を 0 から目標値まで線形に上げる時間（0 以上） |
| `vertical` | 文字列 | — | `"fixed"` | `"fixed"`: 高さを `center` の値に保つ。`"load"`: `mass` と `load` で高さが動く |
| `load` | 実数 | N | `"load"` で必須 | 車輪に下向きにかかる荷重（正）。車輪の重さを含み、重力は別に加えない |
| `mass` | 実数 | kg | `"load"` で必須 | 上下の運動の質量（正） |
| `friction` | 実数 | — | `contact.friction` | 車輪と粒子の Coulomb 摩擦係数（非負） |
| `adhesion` | 真偽 | — | `true` | 車輪と粒子の付着の有無。`[adhesion]` があるときに指定でき、付着のモデルとパラメータは床と同じ |
| `levelset_search_margin` | 実数 | — | `levelset.search_margin` | level-set 剛体専用。車輪だけ表面点を探す距離をこの比 × 剛体半径にする。正、`levelset.contact_radius_ratio` の半分以下。[使用例](../guide/wheel.md#車輪だけ探索の余白を広げる) |
| `grousers` | 整数 | — | `0` | 等間隔に並べるグローサー（板状の突起）の数（0〜360） |
| `grouser_height` | 実数 | m | `grousers > 0` で必須 | リムの外へ出る高さ h（正） |
| `grouser_thickness` | 実数 | m | `grousers > 0` で必須 | 周方向の厚さ t（正、`radius` 未満） |
| `initial_angle` | 実数 | rad | `0` | 開始時の回転角 θw。グローサー k（1〜N）は角度 `θw + 2πk/N` にある。角度 0 は +x、π/2 は −z の向き |

- 真球、球集合（`GRAINCLUMP1`）、level-set（`GRAINLS1`）の明示配置（`positions`）で使えます。`[deposition]`、`[vibration]`、`[tribocharging]`、
  `contact.normal = "none"` と組み合わせるとエラーです。
  別の計算で作った層は明示配置か checkpoint で読み込みます。
- 周期軸の長さは、1 個の粒子が車輪の像を 1 つだけ見るように、x では `2 × (グローサーを含む外半径) + 4 × 最大半径` より、
  `width > 0` の y では `width + 4 × 最大半径` より大きくします（JKR で車輪にも付着するときは引き離し距離の 2 倍を加えます）。
  球集合では最大の代理球の半径も同じ条件を満たす必要があります。
  level-set ではさらに、形状の外接半径の最大値を B（等価半径を 1 とした無次元値）、最大等価半径を r として、
  上の「4 × 最大半径」の部分を `r × max(4B, 2(B + m))` に置き換えた条件も満たす必要があります。
  m は `wheel.levelset_search_margin`、省略時は `levelset.search_margin` です。
- 床があるときは、開始時の車輪（グローサーを含む）が床から離れている必要があります。計算の途中で車輪が床に届いてもエラーで止まります。
  車輪と床の接触はありません。
- 車輪の y 方向の移動と傾きはありません。
- `[wheel]` の設定は checkpoint の照合で物理設定とは別に扱います。車輪のない checkpoint に車輪を加えて再開できます
  （[出力ファイル](output.md#checkpoint)）。

## [output]

| キー | TOML 型 | 単位 | 既定値・必須条件 | 内容・制約 |
|---|---|---|---|---|
| `particles_file` | 文字列（パス） | — | `"particles.csv"` | 最終状態の粒子 CSV |
| `contacts_file` | 文字列（パス） | — | 出力しない | 最終状態の接点 CSV |
| `diagnostics_file` | 文字列（パス） | — | 出力しない | 診断の時系列 CSV |
| `summary_file` | 文字列（パス） | — | 出力しない | 終了状態の JSON |
| `snapshot_prefix` | 文字列（パス） | — | 出力しない | 途中の binary snapshot のファイル名の接頭辞 |
| `snapshot_interval` | 整数 | step | 出力しない | snapshot の間隔（1 以上）。`snapshot_prefix` と同時に指定します |
| `wheel_file` | 文字列（パス） | — | 出力しない | 車輪の時系列 CSV。`[wheel]` が必要です |
| `wheel_interval` | 整数 | step | `1000` | 車輪の CSV の行の間隔（1 以上）。`wheel_file` が必要です |

出力ファイル名は互いに別のものにします。形式は [出力ファイル](output.md) にあります。

## [checkpoint]

| キー | TOML 型 | 単位 | 既定値・必須条件 | 内容・制約 |
|---|---|---|---|---|
| `file` | 文字列（パス） | — | 保存しない | checkpoint の保存先 |
| `interval` | 整数 | step | 終了時のみ | 途中で保存する間隔（1 以上）。`file` が必要です |
| `restart` | 文字列（パス） | — | 新規計算 | 読み込む既存の checkpoint |
| `resume` | 文字列 | — | `"off"` | `"off"` または `"auto"`。`"auto"` は `file` が既にあればそこから続けます。`file` が必要です |

`checkpoint.file` は CSV や JSON の出力先、剛体の形状ファイルと別のパスにします。
この節は真球・球集合・level-set 剛体で共通です。

`resume = "auto"` は、同じ入力で同じ出力先に再実行したときに、その run 自身の checkpoint から続けるための設定です
（ジョブの再投入、Slurm の requeue）。起動時に `file` があれば、`restart` より優先してそこから再開します。
なければ `"off"` と同じで、`restart` があればそこから、なければ step 0 から計算します。
`file` があっても読めない・壊れている・入力と合わない場合は、計算せずにエラーで止まり、ファイルはそのまま残ります。
途中で止まっても続けられるように、`interval` も指定します。
再開できる変更の範囲は [出力ファイル](output.md#checkpoint) と
[堆積配置の作成](../guide/packing.md#途中から再開する) を参照してください。
