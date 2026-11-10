# 30球・3 seed の振動前後比較

固定半径30球・3 seedについて、無振動と短い鉛直振動の計6ケースを計算しました。
全ケースが **形状の静止条件 `geometry_converged` に合格**しています。
今回の振動条件では3 seedとも層厚と表面高さのばらつきが減り、全体充填率と
平均配位数が増えました。規則的な結晶配列への整列を判定したものではありません。
BEACHの帯電計算は含みません。

## 結果

左から振動直前（付着なし、0.3 s）、無振動対照の静止後、振動後に再静止した配置です。
同じ粒子IDの色を揃えています。球が周期境界を跨ぐ場所は、隣の像を表示して主セルで切っています。

![3 seedの振動直前・無振動対照・振動後](comparison.png)

| seed | 層厚：対照→振動後 [µm] | 全体充填率：対照→振動後 | 平均配位数：対照→振動後 | 表面高さRMS：対照→振動後 [µm] |
|---|---:|---:|---:|---:|
| 42 | 227.26 → 220.92 | 0.4116 → 0.4234 | 2.93 → 3.47 | 41.17 → 37.36 |
| 73 | 225.06 → 200.39 | 0.4156 → 0.4668 | 2.87 → 2.93 | 45.51 → 33.91 |
| 109 | 232.38 → 216.68 | 0.4025 → 0.4317 | 3.00 → 3.20 | 49.15 → 39.85 |

層厚は直径70 µmの約2.9～3.3倍です。充填率は全球体積を「周期面積×層厚」で割った
全体の値で、内部slabの充填率とは異なります。充填率の増加は1.18～5.12 percentage points。
同じIDの粒子中心の対照との差はRMSで15.2～23.7 µmでした。
全体充填率は層厚と同じ情報を含みますが、表面RMSと接点数にも変化が見られます。
この3 seedでは圧密・平坦化を支持する結果です。振動強度・周波数・粒径・箱サイズへの
一般化や統計的な有意差の確定には追加比較が必要です。

![高さ別の充填率](profiles.png)

[seed 42 の3Dアニメーション（自己完結HTML）](../../work/vibration30/paired-geometry/viewer-seed42/packing-interactive.html)
は407フレームで、時刻選択・視点回転・姿勢マーカー付きです。座標補間はしていません。

## 計算コスト

各PEM3Dは **直列・1物理コア**、SysBの同一ノードで6ケースを並行実行しました。

| seed | 無振動の実時間 | 振動ありの実時間 |
|---|---:|---:|
| 42 | 8.72分 | 7.89分 |
| 73 | 8.25分 | 7.39分 |
| 109 | 8.67分 | 7.70分 |

- PEM3D単体の最大RSS: **3.65～3.82 MiB/ケース**。
- 6ケースの実CPU時間合計: **0.802 core-hours**。直列実行の所要時間換算は48.6分。
- 6コアを割り当てたjob全体: **8分59秒**（解析・図作成を含む、待ち行列を除く）。
  割当量では0.898 core-hoursです。Slurm AllocCPUS=12はSMTを含み、物理コア数は6です。
- 生の出力: 約3.12 MB/ケース、6ケース計18.76 MB。1 ms刻みのsnapshot・診断・checkpoint等を含み、
  別生成の図とHTMLは含みません。

上の数字は完成した6ケースのものです。探索段階の合計エネルギー判定による6ケースは
別途1.364 CPU core-hours、最初の1コア予備計算は8分上限でした。
ビルド・単体テスト・これらの探索を完成ケースの計算時間に混ぜていません。

この規模では、PEMによる複数seedの配置探索は軽い部類です。ただし実時間は粒子数だけでなく、
dt・指定した振動時間・沈降待機・静止判定で決まります。振動ありの方が今回短かった理由を
一般的な高速化と解釈しないでください。

## 保存データ

- [cases.csv](cases.csv): 全ケースの指標・実時間・CPU時間・最大RSS。
- [pairs.csv](pairs.csv): 同一seedの振動あり－無振動の差。
- [comparison.json](comparison.json)、[acceptance.json](acceptance.json): 精度を丸めない数値・受け入れ確認。
- `seed-<seed>-<control|shaken>/before.csv`: 振動直前0.3 sの位置・速度・角速度・姿勢。
- 同ディレクトリの `particles.csv`、`contacts.csv`、`summary.json`、`pem3d.toml`: 最終状態・接点・停止判定・全入力。
- 途中snapshot、checkpoint、箱の運動を含む診断時系列は下記の生データに保存。

全ケースで並進K≤6.3×10⁻²⁹ J、残差≤3.83×10⁻⁶、食い込み比≤2.47×10⁻⁴でした。
最後のsnapshotから終了までの最大中心変位は1.4×10⁻¹³ m以下です。
角速度は最大29.35 rad/s残るケースがあります。完全静止と形状静止を混同せず、
CSVの角速度とクォータニオンをそのまま利用してください。
入力・粒子数・半径・姿勢・同一seedの振動直前snapshot一致を検査しています。

## 比較条件

- seed: 42、73、109。各 seed から無振動対照 `control` と振動 `shaken` の2本。
- 30球、半径35 µm、密度3000 kg/m³、月面重力1.62 m/s²。
- x/y周期、240×240 µm、水平床、上端開放。一括配置後に沈降。
- Hertz、E=10⁸ Pa、ν=0.25、e=0.5、Coulomb μ=0.5。
- EPSD転がり抵抗 μr=0.2、減衰比0.3。付着は一定引き剥がし力1.7×10⁻⁷ N。
- dt=10⁻⁷ s。振動開始0.3 s、150 Hz、15周期=0.1 s、両端3周期ずつ五次包絡線。
- 振動の鉛直振幅3.5 µm（A/R=0.1）、中央の定振幅部の Γ=1.919。
  対照の振幅は0。他の物理条件・待機時間は同じです。
- `kinetic_scope="translation"`。振動終了後、並進K≤10⁻¹⁷ J、残差≤0.5、最大食い込み比≤10⁻³を
  0.1 ms間隔で20回連続して満たすと付着を有効化します。
- 最終的な形状の静止条件は並進K≤10⁻²⁰ J、残留力／mg・トルク／mgr≤10⁻³、
  最大食い込み比≤10⁻³を同じく20回連続。上限700万step=0.7 s。
- snapshotは1 ms間隔、診断は0.1 ms間隔、checkpointは10 ms間隔。
  姿勢・速度・角速度・粒子IDを保存します。

合格時は `geometry_converged` と記録します。回転は停止を強制せず、そのエネルギー・
角速度・姿勢を保存します。振動前の準静止状態は付着なしです。振動終了後、対照・振動とも同じ手順で
付着を加え再静止します。付着済みの月面試料をこの振動で再配列できると示す実験ではありません。
位置と速度は床に追随する座標系です。箱の並進は diagnostics.csv に別に保存します。

## 予備計算と判断

既存の80球例の粒子数を30、箱幅を240 µmに変えた seed 42 の予備計算
（job 26708619、1コア、8分上限）は、付着前の K≤10⁻¹⁷ J を満たさず時間上限で終了しました。
0.37 s の snapshot の内訳は、並進4.327×10⁻¹⁹ J、回転7.030×10⁻¹⁷ J、
最大並進速度4.01×10⁻⁵ m/s、層厚227.28 µmでした。内訳確認は job 26708652 です。
その後、合計エネルギーの予備基準10⁻¹⁶ J、最終基準10⁻²⁰ Jで6ケースを試しました
（job 26708666）。seed 42 の振動ありだけが完全静止し、残る5ケースは上限0.7 sまで
計算しました。うちseed 73の対照は付着開始にも至りませんでした。
この探索データは `work/vibration30/paired/` に残し、最終比較には混ぜません。

時系列を調べると、付着後には並進Kが10⁻²⁹ J以下、10 ms間の中心変位が数pm以下でも
自転が残る例がありました。接点法線まわりのねじり抵抗がないモデルのためです。
ユーザーの指定に従い、最終比較では形状の静止を判定する `kinetic_scope="translation"` を
全ケースに適用しました。エネルギー閾値は予備10⁻¹⁷ J、最終10⁻²⁰ Jに戻し、
残留力・トルク・食い込みの条件は維持しています。角速度をゼロにする処理は加えていません。

## 判定と限界

- 同一 seed の t=0.3 s snapshot がbyte単位で一致し、振動前の状態が共通であることを確認します。
- 全ケースで30球・半径35 µm・単位クォータニオン、終了状態と静止基準を確認します。
  `max_steps` は静止したケースとして扱いません。
- 主指標は層厚、全体充填率、平均配位数（床接点を除く）、表面高さのRMS。
  表面は128×128の周期平面格子から見える球面の最上端。球がない場所は床の高さです。
- 全seedで同方向の前後差が出れば、この振動条件での傾向の候補とします。
  3 seedだけで統計的な有意差、結晶化、一般的な振動強度依存を確定しません。
- 高さ方向の体積率は球とslabの交差体積から求めます。薄い層なので
  「内部充填率」は小さい中央領域の値に限られ、全体充填率と混同しません。

## 実行と再現

`tools/vibration_study.py` が条件生成・実行・解析を行います。
RunHandで選択した入力だけをコピーし、Lustreに合わせてsymlink方式で公開しました。
生データは `work/vibration30/paired-geometry/seed-<seed>-<control|shaken>/`、
実体は同じ親ディレクトリ内の `.runhand-run-*/tree` にあります。
リンクと隠し実体の両方を保持してください。`publication.json` に対応が記録されています。

```bash
# KUDPCログインノード: module/queue確認後に投入
module switch SysG/2022 SysB/2022
sbatch work/vibration30/paired-geometry/run-study.sh
```

本比較jobは26708714、<queue>、`--rsc p=1:t=6:c=6`、上限20分です。
1個のPython controllerが6個の直列PEM3Dを並行実行します。各PEM3Dは1物理コアです。
`/usr/bin/time` でケースごとの実時間・ユーザーCPU・system CPU・最大RSSを測ります。
コンパイル・待ち行列・解析時間はケースの実時間に含めません。

計算用実行ファイルは `work/vibration30/build-geometry/bin/pem3d-sim`。
`execution.json` にSHA256・job・host、`source/` と `implementation.patch` に実装を保存します。
Fortranはdebug/releaseとも8本、CLIは各34件、Pythonは19件に合格しました。
最終検証jobは26708705（debug Fortran）と26708708（debug CLI・release・Python）です。
ログは `build/verification/geometry-stop.log`、`geometry-stop-final.log`。
法線まわりに自由回転する1球を使い、totalでは停止せずtranslationでは形状静止と判定すること、
どちらでも角速度を保存することをCLIで検証しています。
床との連続接触を持つ線形ばねの強制振動の解析解・dt半減検証も、debug/releaseで
合格しました（job 26708674、`build/verification/vibration-contact.log`）。

最終の受け入れ確認・HTML生成はjob 26708758、<queue>、1コア・3分上限、終了コード0。
`verify_outputs.py` が生データと照合します。比較PNG・高さ分布PNGを目視確認し、
HTMLに埋め込んだ30粒子・407フレーム・姿勢・終了statusの一致を検証しました。
HTMLをブラウザで描画する確認は未実施です。

同じ条件を再実行する場合は、新しい出力先を使います。RunHand CLIがPATHにある環境で入力を作り、
後の2コマンドを計算ノード上で実行します（PEMの各プロセスは1コア、workers=6なら計6コア）。

```bash
.venv/bin/python tools/vibration_study.py prepare work/vibration30-repeat --kinetic-scope translation
.venv/bin/python tools/vibration_study.py run work/vibration30-repeat --executable .venv/bin/pem3d-sim --workers 6
.venv/bin/python tools/vibration_study.py analyse work/vibration30-repeat work/vibration30-repeat/report
```

RunHandがplugin同梱のみの場合はprepareに `--runhand-pythonpath <plugin-root>/src` を指定します。
