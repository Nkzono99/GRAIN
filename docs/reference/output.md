# 出力ファイル

出力先は [入力の `[output]` と `[checkpoint]`](input.md#output) で指定します。
値はすべて SI 単位です。浮動小数点は倍精度を再現できる桁数で書きます。

| ファイル | 内容 | 用途 |
|---|---|---|
| [`particles.csv`](#particlescsv) | 最終状態の粒子 | 解析、BEACH 出力 |
| [`contacts.csv`](#contactscsv) | 最終状態の接点 | 配位数、BEACH 出力の接点情報 |
| [`summary.json`](#summaryjson) | 終了理由と静止指標 | 収束の確認 |
| [`diagnostics.csv`](#diagnosticscsv) | 診断の時系列 | 静止までの経過、振動の確認 |
| [`wheel.csv`](#wheelcsv) | 車輪の時系列 | 沈下、牽引力、駆動トルク |
| [snapshot](#snapshot) | 途中の粒子状態（binary） | 可視化、時系列の解析 |
| [checkpoint](#checkpoint) | 接触履歴を含む再開用の状態 | 再開 |

位置・速度・角速度・姿勢はすべて同じ整数時刻 `t = dt × 完了 step 数` の値です。
振動を使う場合、位置と速度は床に追随する座標系の値です（[箱・床の振動](../guide/vibration.md#座標系)）。

## particles.csv

```text
id,x,y,z,r,vx,vy,vz,wx,wy,wz,qw,qx,qy,qz
```

| 列 | 内容 |
|---|---|
| `id` | 1 から始まる粒子番号。初期入力または生成の順 |
| `x, y, z` [m] | 中心。周期軸は箱内の値 |
| `r` [m] | 半径 |
| `vx, vy, vz` [m/s] | 速度 |
| `wx, wy, wz` [rad/s] | 角速度（空間座標系） |
| `qw, qx, qy, qz` | 姿勢の単位クォータニオン（[規約](models.md#姿勢)） |

周期境界を横切った回数は内部で保持しますが、この CSV には書きません。

[`[tribocharging]`](input.md#tribocharging) を使うと、末尾に次の 3 列が加わります。

| 列 | 内容 |
|---|---|
| `charge_c` [C] | 粒子の正味の電荷 |
| `donor_sites`, `acceptor_sites` | 残っている donor・acceptor のサイト数 |

## contacts.csv

`contacts_file` を指定すると、現在の接点を 1 接点 1 行で書きます。接点がなくてもヘッダーは書きます。

```text
i,j,sx,sy,sz,nx,ny,nz,overlap,fn,ftx,fty,ftz
```

| 列 | 内容 |
|---|---|
| `i, j` | 粒子対（`i < j`）。床との接点は `j = 0`、車輪との接点は `j < 0`（`-1` がリム、`-1-k` がグローサー k） |
| `sx, sy, sz` | 整数の周期像。粒子 j の箱内座標に `[sx Lx, sy Ly, sz Lz]` を加えた像と接触します。床では 0、車輪では車輪の中心に加えた像 |
| `nx, ny, nz` | j の像から i へ向かう単位法線。床と車輪では面から粒子への向き |
| `overlap` [m] | 食い込み。JKR の引張接点では負 |
| `fn` [N] | 粘性を含む符号付き法線力。正が反発、負が引張 |
| `ftx, fty, ftz` [N] | i に働く接線力 |

JKR では、幾何学的に離れていても過去に接触してまだ破断していない接点を含みます。
力は整数時刻の速度で評価し直した値なので、除荷時の粘性制限によって `fn = 0` の食い込みも記録されます。

level-set 剛体の接点には表面上の位置と力が立ち上がる食い込みを含め、次の列を使います。

```text
i,j,x_m,y_m,z_m,nx,ny,nz,overlap_m,fn_n,ftx_n,fty_n,ftz_n,offset_m
```

`i` は剛体の番号です。`j` は相手の剛体の番号、床の 0、リムの −1、グローサー k の −1−k です。
接点座標は箱内の剛体 i を基準とし、周期境界をまたいで箱の外に出ることがあります。
法線と力の向きは上表と同じです。`offset_m` は遅れて見つかった接点で力の計算から引く食い込み [m] です。

## summary.json

1 行の JSON です。

| キー | 内容 |
|---|---|
| `status` | 終了理由（下表） |
| `steps`, `time_s` | 完了した通算 step 数と時刻 [s] |
| `particles`, `contacts` | 粒子数と接点数（床と車輪を含む） |
| `kinetic_energy_j` | 並進＋回転の運動エネルギー [J] |
| `translational_kinetic_energy_j`, `rotational_kinetic_energy_j` | その内訳 [J] |
| `max_overlap_ratio` | 最大の `δ/min(Ri, Rj)`（床は `δ/Ri`） |
| `force_ratio` | 残留力 `\|F\|/(mg)` と残留トルク `\|T\|/(mgr)` の最大値 |
| `kinetic_scope` | 静止判定に使ったエネルギーの範囲 |
| `particle_charge_c`, `floor_charge_c` | `[tribocharging]` を使うときだけ。粒子の総電荷と床が受け取った電荷 [C]。和は 0 |
| `wheel_*` | `[wheel]` を使うときだけ。終了時の車輪の状態（下記） |

`[wheel]` を使うと、[`wheel.csv`](#wheelcsv) と同じ量の終了時の値を次のキーで加えます:
`wheel_x_m`, `wheel_y_m`, `wheel_z_m`, `wheel_vx_m_s`, `wheel_vz_m_s`, `wheel_angle_rad`, `wheel_omega_rad_s`,
`wheel_slip`, `wheel_travel_m`, `wheel_contacts`, `wheel_fx_n`, `wheel_fy_n`, `wheel_fz_n`,
`wheel_torque_x_n_m`, `wheel_torque_y_n_m`, `wheel_torque_z_n_m`, `wheel_rim_bottom_z_m`。

| `status` | 意味 |
|---|---|
| `completed` | 明示配置の計算が `run.steps` まで進んだ |
| `converged` | 堆積で、並進＋回転のエネルギーを含む静止条件を満たした |
| `geometry_converged` | 堆積で、`kinetic_scope = "translation"` の静止条件を満たした（自転は残り得る） |
| `max_steps` | 堆積で、静止する前に `run.steps` に達した。静止した配置ではありません |

`max_steps` でも最終 CSV と checkpoint は保存します。延長は[再開](../guide/packing.md#途中から再開する)で行います。

## diagnostics.csv

`deposition.check_interval` step ごと（明示配置では 1000 step ごと）に 1 行を書きます。

| 列 | 内容 |
|---|---|
| `step`, `time_s`, `n` | step、時刻 [s]、その時点の粒子数 |
| `kinetic_energy_j`, `translational_kinetic_energy_j`, `rotational_kinetic_energy_j` | 運動エネルギーと内訳 [J] |
| `max_overlap_ratio`, `force_ratio` | `summary.json` と同じ指標 |
| `adhesion_active` | `settle_then_adhere` の予備沈降中だけ 0、それ以外は 1（付着モデルがなくても 1）。付着への切替の確認に使います |
| `box_x_m`, `box_y_m`, `box_z_m` | 箱の変位 [m] |
| `box_vx_m_s`, `box_vy_m_s`, `box_vz_m_s` | 箱の速度 [m/s] |
| `box_ax_m_s2`, `box_ay_m_s2`, `box_az_m_s2` | 箱の加速度 [m/s²] |

振動がなければ箱の列はすべて 0 です。`checkpoint.restart` で再開すると診断 CSV は新しく書き直す
（再開した step より後の行だけになる）ので、元の時系列を残す場合は出力先を変えてください。
`checkpoint.resume = "auto"` で自分の checkpoint から続けた場合は、既存の行を残して追記します
（[同じ出力先での自動再開](#同じ出力先での自動再開)）。

## wheel.csv

`[output] wheel_file` を指定すると、`wheel_interval` step ごとに 1 行を書きます。
新しい計算と、車輪のない checkpoint に車輪を加えた再開では、車輪を置いた step の行から始めます。

```text
step,time_s,x_m,y_m,z_m,vx_m_s,vz_m_s,angle_rad,omega_rad_s,slip,fx_n,fy_n,fz_n,torque_x_n_m,torque_y_n_m,torque_z_n_m,
fx_mean_n,fy_mean_n,fz_mean_n,torque_x_mean_n_m,torque_y_mean_n_m,torque_z_mean_n_m,contacts,rim_bottom_z_m,travel_m
```

（実際は 1 行です。）

| 列 | 内容 |
|---|---|
| `step`, `time_s` | 通算の step と時刻 [s]（`dt × step`） |
| `x_m`, `y_m`, `z_m` | 車輪の中心 [m]。周期軸の x は箱内の値 |
| `vx_m_s`, `vz_m_s` | 中心の速度 [m/s] |
| `angle_rad`, `omega_rad_s` | +y まわりの回転角（積算、[rad]）と角速度 [rad/s] |
| `slip` | その時点の滑り率 `(ωR − v)/max(\|ωR\|, \|v\|)`。駆動側（`ωR > v`）では `1 − v/(ωR)`、静止中は 0 |
| `fx_n`, `fy_n`, `fz_n` | 粒子から車輪に働く力 [N]。`fx_n` が正なら前向き（牽引力）、`fz_n` が正なら上向き |
| `torque_x_n_m`, `torque_y_n_m`, `torque_z_n_m` | 粒子から車輪に働く中心まわりのトルク [N m]。回転を保つのに要る駆動トルクは `−torque_y_n_m` |
| `fx_mean_n` ほか `*_mean_*` | 前の行より後の各 step の終わりの力とトルクの平均。車輪を置いた行ではその時点の値 |
| `contacts` | 車輪の接点数（リムとグローサーの合計。角の粒子は 2 つ数える） |
| `rim_bottom_z_m` | リムの最下点の高さ `z − R` [m]。沈下量は層の表面の高さからこの値を引いて求める |
| `travel_m` | 車輪を置いてからの前進距離 [m]（周期境界を越えた分を含む） |

力・トルク・接点数は各 step の最後の力の評価（整数時刻の速度での評価）の値です。
`checkpoint.restart` で再開すると、再開した step より後の行だけを新しく書きます。
`checkpoint.resume = "auto"` では診断 CSV と同じく、checkpoint の step までの行を残して追記します。
Python では `grain_dem.read_wheel(path)` が列名をキーとする配列の辞書を返します。

## snapshot

`snapshot_prefix` + 12 桁の step + `.bin` の名前で、`snapshot_interval` step ごとに書きます。
可視化と時系列の解析のための形式で、接触履歴を含まないため再開には使えません。
Python では `grain_dem.io.read_snapshot(path)` が `(Packing, step, time_s)` を返します。

形式 v2 のレイアウト（全長 `36 + 116 n` byte）:

| 順 | 型 | 内容 |
|---|---|---|
| 1 | 12 byte の文字列 | 識別子 `PEM3DSNP0002` |
| 2 | int32 | endian の目印 `0x01020304` |
| 3 | int32 | 粒子数 n |
| 4 | int64 | step |
| 5 | float64 | 時刻 [s] |
| 6 | int32 × n | ID |
| 7 | float64 × n | 半径 |
| 8–10 | float64 × 3n ずつ | 位置、速度、角速度（粒子ごとに xyz の順） |
| 11 | float64 × 4n | 姿勢（粒子ごとに qw, qx, qy, qz の順） |

識別子は旧名 PEM3D のまま互換のために残しています。Python は姿勢のない旧形式 v1
（`PEM3DSNP0001`、`36 + 84 n` byte）も読み、その場合 `Packing.orientation` は `None` です。

`[tribocharging]` を使うと形式 v3（`PEM3DSNP0003`、全長 `36 + 124 n` byte）になり、
v2 の末尾に粒子の電荷 [C]（float64 × n）が続きます。`Packing.charge` で読めます。

snapshot には車輪の状態を入れません（既存の読み手が全長で形式を確かめているため）。
各 snapshot の車輪の位置と角度は、`snapshot_interval` を `wheel_interval` の倍数にして `wheel.csv` の同じ step の行から読みます。

## checkpoint

同じビルド環境で再開するための native stream 形式です。真球の識別子は `PEM3DCK0004` です。
粒子の状態と姿勢、接点の周期像キー、接線・MDR・転がりの履歴、乱数の状態、
次の投入時刻、付着の段階、連続静止のカウンタを保存します。
書き込みは同じディレクトリの一時ファイルからの rename で行い、Adler-32 で破損を検出します。
`[tribocharging]` を使うと、接点の後に識別子 `TRIBO001`、床の電荷、粒子の電荷と残りのサイト数、
接点ごとの使用済み接触面積を追加で保存します。使わない場合のファイルは従来と同じです。
`[wheel]` を使うと、最後に識別子 `WHEEL001`、`[wheel]` の設定の文字列、車輪を置いてからの step 数、
中心・周期を越えた回数・回転角・速度・角速度、直前の力とトルク、`wheel.csv` の平均のための途中の和を保存します。
車輪の接点（`j < 0`）の履歴は他の接点と同じ形で保存します。

球集合と level-set 剛体は `GRAINRCK0001` に角運動量と形状ファイルの照合情報も保存します。
球集合は代理球の接触履歴、level-set 剛体は接触パッチとその履歴を保存します。
球集合と level-set 剛体で `[wheel]` を使うと、真球と同じ車輪のブロックを最後に保存します。
剛体の形状ファイルは再開時にも必要です。level-set の候補ノード一覧は再開後に組み立て直します。

再開の規則:

- 変更できるのは `run.steps`（通算の上限）、出力先、checkpoint の設定だけです。
  材料・境界・初期配置・生成条件・振動・`dt` が異なる場合は拒否します。
- `[wheel]` は物理設定の照合から外し、車輪のブロックの設定の文字列で照合します。
  車輪のある checkpoint は同じ `[wheel]` でだけ再開でき、`[wheel]` のない入力では拒否します。
  車輪のない checkpoint に `[wheel]` を加えた入力で再開すると、その step に車輪を置き
  （`start_time` もそこから数えます）、車輪との接点を含めて力を計算し直してから進みます。
- 照合は toml-f で正規化した設定の文字列で行います。キーの並べ替えだけでも不一致になる場合があるため、
  元の入力をコピーして編集してください。
  明示配置の配列（`positions`、`velocities` など）が 2000 行を超える入力では、その配列だけ文字列の代わりに
  要素数と値のハッシュで照合します（10⁵ 行の配列の文字列化には数十分かかるため）。
  v0.5.1 のように大きな配列も文字列で保存した checkpoint を読むときは、初回だけ元の文字列を再構成して
  全体を照合するため時間がかかります。再開後に書く checkpoint は新しい形式になります。
- コンパイラ、実数・整数の ABI、checkpoint の版が異なる再開には対応しません。
  姿勢を含まない旧版 v3 からの再開は拒否します（初期入力から計算し直してください）。
- 収束済みの checkpoint を再開すると、その収束状態をそのまま出力します。

### 同じ出力先での自動再開

`checkpoint.resume = "auto"`（[入力](input.md#checkpoint)）で `checkpoint.file` から続けると、
各出力は途中で止まらずに計算した場合と同じ内容になります。
標準出力には `Resuming from <checkpoint.file> at step <N>` と書きます。

| 出力 | 再開時の扱い |
|---|---|
| checkpoint | 従来どおり `interval` ごとと終了時に、一時ファイル `<file>.tmp` からの rename で置き換えます。止まったときに残った `.tmp` は読みません |
| `diagnostics.csv` | 見出しと checkpoint の step までの行を残し、その後に追記します。止まる前に checkpoint より後に書いた行と途中で切れた行は除きます。見出しが今回の入力と合わなければエラーです |
| `wheel.csv` | `diagnostics.csv` と同じです |
| snapshot | checkpoint より後の step は書き直します。それまでのファイルはそのまま使います |
| 最終状態の CSV と `summary.json` | 終了時に書き直します |

- checkpoint を書く直前に診断 CSV と `wheel.csv` を flush するので、プロセスが止められても checkpoint の step までの行はそろいます。
  ノードの障害で書き込み前のデータが失われた場合は、行が欠けることがあります。
- checkpoint が読めない、壊れている、入力と合わない場合はエラーで止まり、checkpoint も他の出力も変えません。
  最初から計算し直すには、checkpoint を別の場所に移します。
- 終了済みの run を再実行すると、最終の checkpoint から計算を進めずに同じ出力を書き直します。
  `run.steps` を増やすと、同じ出力先のまま延長できます。

## 解析・BEACH 出力の生成物

Python の後処理が書くファイルは、それぞれのガイドで説明します。

| コマンド | 生成物 | 説明 |
|---|---|---|
| `grain analyse` | `statistics.json`, `profile.csv`, `packing.png` | [解析と可視化](../guide/analysis.md) |
| `grain export-beach` | BEACH の TOML と隣の `.export.json` | [BEACH への受け渡し](../guide/beach-export.md) |
