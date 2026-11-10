# 入出力

箱・床の時間依存の並進は `[vibration]` で指定します。
amplitude、frequency_hz、start_time、cycles、ramp_cycles の定義と診断列は
[振動の設定](vibration.md) を参照してください。

`deposition.kinetic_scope="translation"` は並進だけでエネルギーの静止条件を判定し、
`summary.status="geometry_converged"` を出力します。既定値 `"total"` は従来どおり
並進＋回転を判定します。詳細は [静止判定](deposition.md#停止条件) を参照してください。

この入力スキーマは自由落下、接触運動、堆積生成を対象にします。
未対応の節・キーと誤字はエラーにします。値の型、配列長、
有限性を検査し、入力エラー時は計算と出力を行わず非ゼロで終了します。

| 節 | キー | 内容・単位 | 既定値 |
|---|---|---|---|
| `[run]` | `dt` | 正の時間刻み [s] | 必須 |
| | `steps` | 0 以上の整数。通常の 32 bit 整数範囲 | 必須 |
| `[domain]` | `gravity` | `[gx, gy, gz]` [m/s²] | `[0, 0, -1.62]` |
| | `lengths` | 周期箱の `[Lx,Ly,Lz]` [m]。非周期軸の値は境界を作らない | `[0,0,0]` |
| | `periodic_axes` | `[]`, `["x"]`, `["y"]`, `["x","y"]` | `[]` |
| | `floor_offset` | 床面 `n·x = offset` の offset [m]。指定すると床を有効化 | 床なし |
| | `floor_normal` | 床から粒子側への法線。内部で単位化 | `[0,0,1]` |
| `[particles]` | `radius` | 正の基準半径 [m]。単分散では共通半径、正規では平均、対数正規では中央値（境界処理前） | 必須 |
| | `density` | 全粒子共通の正の密度 [kg/m³] | 必須 |
| | `positions` | `[[x1,y1,z1], [x2,y2,z2], ...]` [m]。1 粒子以上 | 必須 |
| | `velocities` | 各粒子の `[vx,vy,vz]` [m/s] | 全て 0 |
| | `angular_velocities` | 各粒子の `[wx,wy,wz]` [rad/s] | 全て 0 |
| | `orientations` | 各粒子の単位クォータニオン `[qw,qx,qy,qz]`、粒子座標系→空間座標系 | 全て `[1,0,0,0]` |
| | `radii` | 明示配置での各粒子の半径 [m]。`positions` と同じ長さ | 共通 `radius` |
| `[output]` | `particles_file` | 最終状態の CSV パス | `"particles.csv"` |
| | `contacts_file` | 最終接点の CSV パス | 出力なし |

`[run]` と `[particles]` が必須です。粒子数は `positions` の行数で決まり、
速度・角速度・姿勢を指定する場合は同じ行数が必要です。実数項目には整数リテラルも使えます。
姿勢は `|sum(q*q)-1| <= 1e-10` を満たす必要があり、入力の丸め誤差だけを単位化します。
NaN と ±Inf は受け付けません。`steps = 0` は初期状態をそのまま書き出します。
床を指定しない場合、`z < 0` も自由空間の座標として有効です。

周期軸の長さは最大粒子半径の 4 倍より大きくする必要があります。
JKR ではさらに引き離し距離の 2 倍を加えます。
接触を最小像で一意に決めるための制限で、自己周期像・同一粒子対の複数像との同時接触は対象外です。
周期方向の座標は初期化時と各ステップで `[0,L)` に戻します。
床は固定された無限平面です。粒子の中心が `n·x <= offset` となる入力・時間発展はエラーにします。
周期方向に床が傾く設定は、周期像間で床の位置が不連続になるため拒否します。

## 接触・材料

`[contact]` を省略すると `normal = "none"` で、粒子は自由運動します。
接触を有効にするには次の設定が必要です。床も有効な接触モデルを必要とします。

```toml
[material]
young_modulus = 1e8       # Pa
poisson_ratio = 0.25

[contact]
normal = "hertz"         # または "linear"
restitution = 0.9
friction = 0.5
```

| 節 | キー | 内容 | 既定値 |
|---|---|---|---|
| `[material]` | `young_modulus` | 正の Young 率 [Pa] | 接触時は必須 |
| | `poisson_ratio` | Poisson 比、`-1 < ν < 0.5` | `0.25` |
| | `wall_young_modulus` | 床の Young 率 [Pa] | 粒子と同じ |
| | `wall_poisson_ratio` | 床の Poisson 比 | 粒子と同じ |
| `[contact]` | `normal` | `"none"`, `"hertz"`, `"linear"` | 節の省略時 `"none"` |
| | `tangential` | `"mindlin"`（単一ばね）、`"mdr"`（128 区間の部分滑り） | `"mindlin"` |
| | `restitution` | 減衰係数を決める `0 < e <= 1` | 接触時は必須 |
| | `friction` | 非負の摩擦係数 μ。粒子対・床共通 | 接触時は必須 |
| | `reference_overlap_ratio` | 線形法線剛性の参照食い込み／平均半径、正 | `0.05` |
| | `tangential_damping_ratio` | 接線粘性／法線粘性、非負 | `1.0` |

粘性込みの法線力を非負に制限するため、衝突で観測される反発係数は `restitution` と
厳密には一致しません。Hertz では Tsuji の近似式も使います。
`restitution = 1` では法線・接線の粘性が厳密に 0 になります。
力の式、参照食い込みの意味は [numerics.md](numerics.md) を参照してください。
`normal = "none"` と材料や有効接触パラメータを同時に指定する設定は拒否します。
付着と転がり抵抗は以下の独立した節で選びます。ねじり抵抗は無効です。

| 節 | キー | 内容 | 既定値 |
|---|---|---|---|
| `[rolling]` | `model` | `"none"`, `"epsd"`, `"constant"` | 節あり: `"epsd"`、節なし: 無効 |
| | `friction` | 転がり係数 μr ≥ 0 | 有効時必須 |
| | `damping_ratio` | EPSD の粘性比 ≥ 0、完全動員時には粘性を切る | `0.3` |
| `[adhesion]` | `model` | `"none"`, `"constant"`, `"jkr"` | 節あり: `"constant"`、節なし: 無効 |
| | `pull_off_force` | 一定付着の引き剥がし力 Fc > 0 [N] | `constant` 時必須 |
| | `work_of_adhesion` | JKR の付着仕事 W > 0 [J/m²]、単一表面エネルギーの 2 倍 | `jkr` 時必須 |

JKR の引き剥がし力は `1.5 π W R*` です。JKR は `normal="hertz"` と組み合わせます。
付着強度の既定の物理値はハードコードしません。月面例では一定 `Fc=1.7e-7 N` を明示しています。
無効なモデルに有効パラメータを付ける設定や、モデルの異なる物性の混在は拒否します。

時間刻みは固定です。自動調整は行いません。接触時間を十分細かく分割する `dt` を選び、
刻みを小さくした計算との収束を確認してください。

出力ファイルは絶対パス、または入力 TOML のディレクトリからの相対パスです。
空のパスはエラーです。環境変数や `~` の展開、親ディレクトリの自動作成は行いません。
同名ファイルを上書きします。開けない・書けない場合は非ゼロで終了します。

## 堆積生成と停止

`[deposition]` がある場合は `particles.positions/velocities/angular_velocities/orientations/radii` の代わりに
`particles.count` を指定します。x/y 周期境界、水平の +z 床、鉛直下向きの重力が必要です。
生成された粒子の初期姿勢は `[1,0,0,0]` です。雨降りの追加時にも、既存粒子の姿勢は保持します。

| 節 | キー | 内容・単位 | 既定値 |
|---|---|---|---|
| `[particles]` | `count` | 正の生成粒子数 | 生成時必須 |
| | `distribution` | `fixed`, `uniform`, `normal`, `lognormal`, `loguniform`, `histogram` | `fixed` |
| | `radius_min`, `radius_max` | 生成半径の下限・上限 [m]、0 < min < max | `fixed` 以外で必須 |
| | `bounds_mode` | `clip`: 範囲外を境界値に丸める、`truncate`: 範囲内の条件付き分布から生成 | `truncate` |
| | `radius_std` | 正規分布の境界処理前の標準偏差 [m]、正の値 | `normal` で必須 |
| | `log_sigma` | 対数正規分布の ln(r) の標準偏差 > 0 | `0.2` |
| | `radius_edges` | ヒストグラムの区間境界半径 [m]。正で厳密に昇順、2 要素以上 | `histogram` で必須 |
| | `radius_weights` | 各区間の粒子数基準の度数・確率。非負、少なくとも 1 要素が正、要素数は edges より 1 少ない | `histogram` で必須 |
| `[deposition]` | `mode` | `rain`, `settle`, `settle_then_adhere` | 必須 |
| | `seed` | Park–Miller の初期状態、1〜2147483646 | `42` |
| | `interval` | 雨降りの投入間隔 [s] | `0.001` |
| | `height` | 床／既存粒子の最上端からの投入余裕 [m] | `1e-4` |
| | `speed` | 初期下向き速度 [m/s]、0 以上 | `0` |
| | `kinetic_tolerance` | 並進＋回転の総運動エネルギー [J] | `1e-20` |
| | `force_tolerance` | 最大残留力／mg と残留トルク／mgr の閾値 | `1e-3` |
| | `pre_adhesion_kinetic_tolerance` | `settle_then_adhere` の付着開始判定に使うエネルギー閾値 [J] | `kinetic_tolerance` と同じ |
| | `pre_adhesion_force_tolerance` | 同じく付着開始判定に使う力・トルク残差の閾値 | `force_tolerance` と同じ |
| | `overlap_tolerance` | 最大 δ/min(Ri,Rj) の閾値。床では δ/Ri | `1e-3` |
| | `check_interval` | 診断・停止判定間隔 [step]、正の整数 | `1000` |
| | `quiet_checks` | 閾値を連続で満たす回数、正の整数 | `20` |
| | `min_steps` | 静止判定を許す最早 step | `0` |

`truncate` の正規・対数正規では `radius` を範囲内に置きます。`clip` では範囲外も指定できます。
`uniform`、`loguniform`、`histogram` の分布形状は `radius` に依存しませんが、入力項目としては必須です。
`fixed` に分布パラメータを付けたり、他の分布専用のパラメータを指定したりするとエラーです。
生成数だけでなく RNG と投入時刻も checkpoint に保持します。
分布の定義と設定例は [radius-distributions.md](radius-distributions.md)、
堆積・再開は [deposition.md](deposition.md) を参照してください。

## 診断・snapshot・checkpoint

| 節 | キー | 内容 | 既定値 |
|---|---|---|---|
| `[output]` | `diagnostics_file` | step, time_s, n, kinetic_energy_j, max_overlap_ratio, force_ratio, adhesion_active の CSV | 無効 |
| | `summary_file` | 終了状態、step、粒子数、接点数、静止指標の JSON | 無効 |
| | `snapshot_prefix` | binary snapshot のファイル名接頭辞 | 無効 |
| | `snapshot_interval` | snapshot 間隔 [step]。prefix と同時指定 | 無効 |
| `[checkpoint]` | `file` | 最終状態と接触履歴の保存先 | 無効 |
| | `interval` | 途中の保存間隔 [step]。file を必要とする | 最後のみ |
| | `restart` | 既存 checkpoint を読むパス | 無効 |

snapshot は `prefix` + 12 桁の step + `.bin`。Python の `read_snapshot` が
`(Packing, step, time_s)` を返します。12 byte の `PEM3DSNP0002`、int32 の endian marker
`0x01020304`、int32 粒子数、int64 step、float64 時刻に続き、int32 ID、float64 の半径、
位置・速度・角速度・姿勢を配列ごとに格納します。各ベクトルは粒子ごとの xyz 順、
姿勢は粒子ごとの qw,qx,qy,qz 順です。全長は `36 + 116*n` byte です。
Python は旧 `PEM3DSNP0001`（`36 + 84*n` byte）も読みます。
`Packing.orientation` は新形式では `(n,4)` の配列、旧形式では `None` です。
snapshot は描画用で、接触履歴を含まないため再開には使いません。

checkpoint は同じビルド環境用の native stream（現在 `PEM3DCK0004`）です。
姿勢も保存・復元します。姿勢を含まない旧 v3 からの再開は拒否し、初期入力からの再実行を案内します。
材料・境界・初期配置・堆積条件・dt を照合し、`run.steps`、出力先、checkpoint 設定のみ
変更できます。`run.steps` は再開後の追加 step 数ではなく通算の上限です。
Adler-32 による破損検出と、同じディレクトリの一時ファイルからの rename を使います。
再開時の診断 CSV は新しく書き直します。元の診断を残す場合は出力先を変えてください。

## particles.csv

1 行目がヘッダー、以降は初期入力順の粒子です。

```text
id,x,y,z,r,vx,vy,vz,wx,wy,wz,qw,qx,qy,qz
```

`id` は 1 から始まる整数、座標と半径は m、速度は m/s、角速度は rad/s です。
最後の4列は無次元の単位クォータニオンです。Python はこの4列を持たない旧 CSV も読み、
その場合 `Packing.orientation=None` とします。4列の一部だけを持つ CSV は拒否します。
浮動小数点値は倍精度を再読込できる桁数で書きます。
全行は終了した step の `t = dt * completed_steps` の状態であり、速度と座標の時刻は一致します。
時刻は標準出力にも表示します。周期軸の座標は箱内の値です。
周期を横切った回数は内部で保持しますが、この CSV には保存しません。
途中の状態は snapshot、接触履歴を含む再開状態は checkpoint に保存します。

## contacts.csv

`contacts_file` を指定すると、現在の接点を 1 接点 1 行で書きます。
JKR では幾何学的に離れていても、過去に接触し、まだ破断していない接点を含みます。
接点がなくてもヘッダーは出力します。

```text
i,j,sx,sy,sz,nx,ny,nz,overlap,fn,ftx,fty,ftz
```

粒子対は `i < j`、床は `j = 0` です。`sx,sy,sz` は整数で、粒子 j の箱内座標に
`[sx*Lx,sy*Ly,sz*Lz]` を加えた像を使います。法線はその像から i への単位ベクトルです。
床の場合は shift が 0、法線は床から粒子への向きです。
`overlap` は食い込み [m]（JKR の引張接点では負）、`fn` は粘性を含む符号付き法線力 [N]、
`ft*` は i に働く接線力 [N] です。`fn > 0` は反発、`fn < 0` は引張です。
力は整数時刻の速度で再評価した値であり、除荷時の粘性制限によって `fn = 0` の重なりも記録します。
