# 出力ファイル

出力先は [入力の `[output]` と `[checkpoint]`](input.md#output) で指定します。
値はすべて SI 単位です。浮動小数点は倍精度を再現できる桁数で書きます。

| ファイル | 内容 | 用途 |
|---|---|---|
| [`particles.csv`](#particlescsv) | 最終状態の粒子 | 解析、BEACH 出力 |
| [`contacts.csv`](#contactscsv) | 最終状態の接点 | 配位数、BEACH 出力の接点情報 |
| [`summary.json`](#summaryjson) | 終了理由と静止指標 | 収束の確認 |
| [`diagnostics.csv`](#diagnosticscsv) | 診断の時系列 | 静止までの経過、振動の確認 |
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
| `i, j` | 粒子対（`i < j`）。床との接点は `j = 0` |
| `sx, sy, sz` | 整数の周期像。粒子 j の箱内座標に `[sx Lx, sy Ly, sz Lz]` を加えた像と接触します。床では 0 |
| `nx, ny, nz` | j の像から i へ向かう単位法線。床では床から粒子への向き |
| `overlap` [m] | 食い込み。JKR の引張接点では負 |
| `fn` [N] | 粘性を含む符号付き法線力。正が反発、負が引張 |
| `ftx, fty, ftz` [N] | i に働く接線力 |

JKR では、幾何学的に離れていても過去に接触してまだ破断していない接点を含みます。
力は整数時刻の速度で評価し直した値なので、除荷時の粘性制限によって `fn = 0` の食い込みも記録されます。

## summary.json

1 行の JSON です。

| キー | 内容 |
|---|---|
| `status` | 終了理由（下表） |
| `steps`, `time_s` | 完了した通算 step 数と時刻 [s] |
| `particles`, `contacts` | 粒子数と接点数（床を含む） |
| `kinetic_energy_j` | 並進＋回転の運動エネルギー [J] |
| `translational_kinetic_energy_j`, `rotational_kinetic_energy_j` | その内訳 [J] |
| `max_overlap_ratio` | 最大の `δ/min(Ri, Rj)`（床は `δ/Ri`） |
| `force_ratio` | 残留力 `\|F\|/(mg)` と残留トルク `\|T\|/(mgr)` の最大値 |
| `kinetic_scope` | 静止判定に使ったエネルギーの範囲 |
| `particle_charge_c`, `floor_charge_c` | `[tribocharging]` を使うときだけ。粒子の総電荷と床が受け取った電荷 [C]。和は 0 |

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

振動がなければ箱の列はすべて 0 です。再開すると診断 CSV は新しく書き直すので、
元の時系列を残す場合は出力先を変えてください。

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

## checkpoint

同じビルド環境で再開するための native stream 形式です。真球の識別子は `PEM3DCK0004` です。
粒子の状態と姿勢、接点の周期像キー、接線・MDR・転がりの履歴、乱数の状態、
次の投入時刻、付着の段階、連続静止のカウンタを保存します。
書き込みは同じディレクトリの一時ファイルからの rename で行い、Adler-32 で破損を検出します。
`[tribocharging]` を使うと、接点の後に識別子 `TRIBO001`、床の電荷、粒子の電荷と残りのサイト数、
接点ごとの使用済み接触面積を追加で保存します。使わない場合のファイルは従来と同じです。

球集合と level-set 剛体は `GRAINRCK0001` に角運動量と形状ファイルの照合情報も保存します。
球集合は代理球の接触履歴、level-set 剛体は接触パッチとその履歴を保存します。
剛体の形状ファイルは再開時にも必要です。level-set の候補ノード一覧は再開後に組み立て直します。

再開の規則:

- 変更できるのは `run.steps`（通算の上限）、出力先、checkpoint の設定だけです。
  材料・境界・初期配置・生成条件・振動・`dt` が異なる場合は拒否します。
- 照合は toml-f で正規化した設定の文字列で行います。キーの並べ替えだけでも不一致になる場合があるため、
  元の入力をコピーして編集してください。
- コンパイラ、実数・整数の ABI、checkpoint の版が異なる再開には対応しません。
  姿勢を含まない旧版 v3 からの再開は拒否します（初期入力から計算し直してください）。
- 収束済みの checkpoint を再開すると、その収束状態をそのまま出力します。

## 解析・BEACH 出力の生成物

Python の後処理が書くファイルは、それぞれのガイドで説明します。

| コマンド | 生成物 | 説明 |
|---|---|---|
| `grain analyse` | `statistics.json`, `profile.csv`, `packing.png` | [解析と可視化](../guide/analysis.md) |
| `grain export-beach` | BEACH の TOML と隣の `.export.json` | [BEACH への受け渡し](../guide/beach-export.md) |
