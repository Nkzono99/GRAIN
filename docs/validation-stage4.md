# 段階 2–4 と V2 残項目の検証（2026-11-09）

段階 0・1 の既存検証は [validation.md](validation.md) と
[validation-stage1.md](validation-stage1.md) を参照してください。
この記録は追加した接触モデル、堆積、Python products、BEACH 接続を扱います。
全ての計算・描画・preflight は System B の計算ノードで実施しています。
採用した80球の3D図・動画と、計算条件をまとめた説明は
[80球の静止配置と可視化](lunar80-visualization.md) を参照してください。
姿勢の積分・保存を追加した後の検証と、回転を表示する動画は
[粒子の姿勢](orientation.md#検証) に記録しています。

## 自動試験

| 対象 | 確認内容 |
|---|---|
| Fortran 7 プログラム | 既存 V1–V5、Maw の部分滑り、EPSD の静止、付着の引き剥がしと捕獲・反発 |
| 実行ファイル CLI 21 テスト | 入力の拒否、CSV、seed、分布、再開、付着 phase、停止条件、snapshot |
| Python 9 テスト | slab 体積積分、配位数、周期境界を含む重なり除去、可視率、snapshot、V9 |

debug は gfortran 8.5.0、`-Wall -Wextra -Wimplicit-interface -fcheck=all -fbacktrace`。
release は fpm 0.12.0 の `--profile release`。Python は 3.12 です。
予備沈降の切替条件まで含めた最終コードは、job `26682425` のクリーンビルドで
debug / release の各 Fortran 7 本・CLI 21 件、Python 9 件が合格しました。
途中の job `26682358` では release の古いテストオブジェクトと新しい接触型のレイアウトが
混在していました（接触 module は 19:17、該当テスト object は 16:42 のまま）。
既存の compiler 別ビルドディレクトリを退避して全て再コンパイルし、混在を除いた結果を採用しています。
配置生成側は新旧の 0.01 s snapshot が byte 完全一致することも確認しました。
CI の定義にも同じ短い検証を登録しています。ここで報告するのは計算ノード上の実行結果であり、
GitHub Actions サービス上の実行結果ではありません。

```bash
module switch SysG/2022 SysB/2022
tssrun -p <queue> -t 0:15:00 --rsc p=1:t=2:c=2 bash -lc '
  cd <work>/Github/PEM3D &&
  export OMP_NUM_THREADS=2 &&
  fpm test --compiler gfortran --profile debug --flag "-Wall -Wextra -Wimplicit-interface -fcheck=all -fbacktrace" &&
  fpm run --compiler gfortran --profile debug --flag "-Wall -Wextra -Wimplicit-interface -fcheck=all -fbacktrace" --runner "python3 tools/check_cli.py" &&
  .venv/bin/python -m unittest discover -s test/python -v
'
```

release は compiler/profile を同様に指定して実行します。実行ファイルのテストは
checkpoint 前後で粒子・接点 CSV の byte 完全一致を確認し、MDR と EPSD の履歴も含みます。
雨降りの途中で再開して、投入順・乱数列が連続実行と一致することも確認します。

## V2: Maw の斜め衝突

[Maw, Barber & Fawcett (1976), Fig. 2](https://websites.umich.edu/~jbarber/Wear1976.pdf) の
均質な中実球、ν=0.3 の曲線を読み取った値と比較します。
R=1 m、m=1 kg、E=10¹⁰ Pa、μ=0.2、法線入射速度 0.1 m/s、e=1。
`ψ=2(1−ν) vt/[μ(2−ν) vn]`、反発側の vt には接点速度 `vx−Rωy` を使います。
図の読取り誤差の目安は約 0.04 です。

| ψ 入射 | Maw 読取値 | PEM3D MDR |
|---:|---:|---:|
| 0.25 | 0.03 | 0.041731 |
| 0.50 | 0.06 | 0.048079 |
| 1.00 | −0.05 | −0.059464 |
| 1.50 | −0.45 | −0.428047 |
| 2.00 | −0.88 | −0.837266 |
| 2.50 | −1.18 | −1.162345 |
| 3.00 | −1.40 | −1.379725 |
| 3.50 | −1.48 | −1.477346 |
| 4.00 | −1.45 | −1.436498 |
| 4.50 | −1.22 | −1.217557 |
| 4.765 | −1.00 | −0.999620 |
| 5.50 | −0.265 | −0.264640 |

Hertz の接触時間を 2000 分割・4000 分割して差 0.003 以下。
読取値との差は最大 0.042734、合否の上限は 0.06 です。
単一ばねでは同じ基準に合格しないため、部分滑りを保持する MDR を追加しました。
堆積で既定の単一ばねを選ぶ場合のモデル誤差は [numerics.md](numerics.md) に明記しています。

## V3、V6: 転がりと付着

EPSD の斜面試験は θ=0.05 rad、μ=0.5、μr=0.2、ηr=0.5、e=0.6、g=1 m/s²。
6 s 後の速度は約 2.52×10⁻¹³ m/s。
斜面方向の摩擦力 `−mg sinθ` と、共通接点の腕を使う静止モーメントの釣合いを
それぞれ絶対誤差 2×10⁻⁶ で確認しました。
一定トルク型との上限比較、EPSD の静止履歴、法線方向にねじり抵抗がないことも検査します。

一定 Fc と JKR の準静的引き剥がしは、R=1、E=10⁵、ν=0.25、W=0.01 に対応する
Fc=0.0471238898 N を基準にします。
一定力は相対誤差 10⁻⁸、JKR の極小点は 10⁻¹⁰、安定枝を1000点で走査した極小は 0.1% 以内。
JKR は負の食い込みでの履歴保持、破断、未接触の粒子を吸着させないことを確認します。

捕獲・反発は実装したモデルごとの独立した基準を使います。

- **一定 Fc＋線形ばね＋粘性:** 無次元の減衰振動 `y''+2βy'+y=1` の厳密解から、
  引張上限への切替時刻を求め、その後の一定加速度での停止距離と比較します。
  m=1 kg、kn=1 N/m、Fc=10⁻³ N、e=0.5 で臨界速度は約 2.9003×10⁻³ m/s。
  その 0.8 倍は捕獲、1.2 倍は反発し、反発速度誤差は 3×10⁻⁶ m/s 以下。
  dt=10⁻³ s とその半分の差は 2×10⁻⁶ m/s 以下です。
- **弾性 JKR:** 安定枝の `∫F dδ` から接触生成・破断のエネルギー障壁を求めます。
  R=1、m=1、E=10⁵、ν=0.25、W=0.01 で臨界速度は約 2.1556×10⁻³ m/s。
  その 0.8 倍は捕獲、1.2 倍は反発し、反発速度が `sqrt(vin²−vcrit²)` と
  臨界速度の 0.3% 以内で一致します。

これは Thornton–Ning の弾塑性モデル全体の再現ではありません。
PEM3D は塑性変形を含まないため、V6 は一定力則と弾性 JKR の捕獲境界として検証しています。

## V7: 独立した LAMMPS との比較

`tools/compare_lammps.py` で、80 球・同一初期配置の凝集なし・転がり抵抗なしの堆積を比較しました。
半径 35 µm、ρ=3000 kg/m³、E=10⁸ Pa、ν=0.25、μ=0.5、g=1.62 m/s²、
x/y 周期箱 350×350 µm、dt=10⁻⁷ s、t=0.2 s、seed 42 と 73 です。
比較前に定めた許容値は内部充填率の差 0.05 以下、内部配位数の差 1.0 以下。
いずれも各 seed で満たしました（job `26681533`、診断追加 `26681971`）。

| seed | φ PEM3D | φ LAMMPS | 差 | Z PEM3D | Z LAMMPS | 差 |
|---:|---:|---:|---:|---:|---:|---:|
| 42 | 0.580839 | 0.567062 | 0.013778 | 4.571429 | 4.566038 | 0.005391 |
| 73 | 0.554229 | 0.603134 | 0.048906 | 4.672414 | 4.930233 | 0.257819 |

φ と Z の内部領域は [deposition.md](deposition.md) の定義です。
2 seed の薄い層の比較であり、無限系の 0.64・Z=6 の再現や、分布全体の同等性検定ではありません。
個々の粒子軌跡の一致は要求しません。時間積分、接触履歴の離散化、共通接点の腕の差が残ります。
PEM3D の最大残差は 6.20×10⁻⁸ / 1.95×10⁻⁵（力とトルク）、LAMMPS の力の最大残差は
1.90×10⁻¹⁵ / 7.34×10⁻⁷。転がり抵抗がないこの比較では拘束されない運動が残り、
総運動エネルギーは PEM3D 2.46×10⁻²⁰ / 1.78×10⁻²¹ J、LAMMPS 1.50×10⁻¹⁹ / 2.33×10⁻¹⁷ J です。
固定時間の V7 比較であり、後述の付着配置の厳しい静止判定とは区別します。

参照は LAMMPS 22 Jul 2025 Update 4（別途導入した GPL の検証ツール）です。
接線は `mindlin_rescale/force`。この版の `damping tsuji` は PEM3D の規約に対し √2 を含まないため、
`coeff_restitution` に解析的に換算した入力を与え、**法線粘性の係数そのものを一致**させています。
軌跡や充填率へのフィッティングは行っていません。換算式と使用値はスクリプトと `reference.json` に残します。
参照元は [LAMMPS の係数定義](https://docs.lammps.org/pair_granular.html)、
[使用版の減衰式](https://github.com/lammps/lammps/blob/stable_22Jul2025_update4/src/GRANULAR/gran_sub_mod_damping.cpp)、
[壁の有効弾性率](https://docs.lammps.org/fix_wall_gran.html) です。

V7 は約 15 分の独立比較なので、通常の `fpm test` とは分けます。
参照環境には `lammps==2025.7.22.4.0` と `mpich==5.0.2` を追加しました。
KUDPC で通常の直接起動が PMIx 非対応エラーになったため、確認後に `--mpi=pmi2` を使用しました。
これは PEM3D 自体の MPI 対応を意味しません。

```bash
# release のビルド済み実行ファイルを明示する。最大 2 個の直列 PEM3D を同時に実行する。
module switch SysG/2022 SysB/2022
tssrun -p <queue> -t 0:45:00 --rsc p=1:t=2:c=2 -sopt srun --mpi=pmi2 bash -lc '
  cd <work>/Github/PEM3D &&
  export OMP_NUM_THREADS=1 &&
  export LD_LIBRARY_PATH="$PWD/.venv/lib:$PWD/.venv/lib/mpich" &&
  .venv/bin/python tools/compare_lammps.py --executable /path/to/pem3d-sim --output work/v7
'
```

## 月面条件の配置と BEACH case

共通条件は N=80、R=35 µm、ρ=3000 kg/m³、g=1.62 m/s²、E=10⁸ Pa、ν=0.25、
反発係数入力 0.5、μ=0.5、EPSD 減衰比 0.3、Fc=0.17 µN、x/y 周期箱 350×350 µm、
dt=10⁻⁷ s、seed=42。半径を混ぜず、準備手順と転がり係数の影響を比較しました。
最終条件は K≤10⁻²⁰ J、最大力／mg・トルク／mgr≤10⁻³、δ/R≤10⁻³ を
1000 step ごとに 20 回連続して満たすことです。

| 手順 | μr | 内部 φ | 終了結果 |
|---|---:|---:|---|
| 雨降り、投入間隔 2 ms・余裕高さ 10 µm | 0.1 | 0.479318 | 0.5 s 上限。回転エネルギーが残り未収束 |
| 沈降→付着、予備条件も最終と同じ | 0.1 | 0.531863 | 0.2677 s で収束。目標より密 |
| 同上 | 0.2 | 0.497256 | 0.5 s 上限。付着前の揺らぎが残り未収束 |
| 同上 | 0.3 | 0.454106 | 0.5 s 上限。付着後も最終基準に未到達 |
| **沈降→付着、予備条件 K≤10⁻¹⁷ J・残差≤0.5** | **0.2** | **0.493129** | **0.1666 s で収束、採用** |

最初の2条件は job `26681094`、μr=0.2/0.3 の予備条件共通試験は job `26681741`、
最終採用条件はクリーンビルド後の job `26682425`（全体の終了コード 0）です。
雨降りでは、単接点にほぼ平行な拘束されないスピンが残りました。
並進エネルギーが約 10⁻²² J でも回転エネルギーが約 5.55×10⁻¹⁴ J あるため、
充填率だけを見て採用していません。各準備条件と結果は
[preparation/](../validation/stage4/preparation/) に保存しました。

予備沈降の条件を最終静止と分けたのは、付着前の疎な層の微小な揺らぎを待ち続けず、
形状の準備から付着の緩和へ移るためです。最終判定の閾値は変更していません。
付着開始は 0.1529 s。最終配置の値は次のとおりです。

| 指標 | 結果 |
|---|---:|
| 内部充填率 | 0.4931293587（採用範囲 0.46–0.50） |
| 全体充填率 | 0.3901194108 |
| 内部配位数（床を除く） | 3.736842 |
| 層の高さ | 300.6416 µm |
| 接点数（床を含む） | 149 |
| 最終運動エネルギー | 1.0412×10⁻²⁵ J |
| 最大の力・トルク残差 | 3.3572×10⁻⁴ |
| 最大 δ/R | 2.6004×10⁻⁴ |

これは充填率の目安に合わせた小規模な形状の準備例で、月面全体を代表する統計や、
μr を実測値へ同定した結果ではありません。1 seed・数層なので、力の分布を研究する際は
別 seed、粒度、mesh の感度を調べる必要があります。

正本は [validation/stage4/lunar80/](../validation/stage4/lunar80/)。
`tools/accept_packing.py` で最終20回の連続判定、接点の周期像と法線、φ、半径縮小後の
無重なり、中心保持、ID 対応まで **16 項目が合格**しました。
半径は一律 `0.9997923130938856` 倍で、中心を保持したまま床・周期像を含む重なりが 0 になります。
球の s3 が 71 個、s2 が 9 個、床が 800 panel、合計 **94,560 panel** です。

BEACH `1c3fe5628792` で `beachx lint --beach ...` と `beach --check-config` を実行し、
TOML / schema / Fortran semantic preflight が `status=ok`（job `26682826`、終了コード 0）。
V9 の規則配置の座標・半径一致も Python テストで合格しました。

```bash
# 計算ノードで実行する。テンプレートの電子・陽子はともに10 eV。
.venv/bin/pem3d export-beach validation/stage4/lunar80/particles.csv \
  --config validation/stage4/lunar80/pem3d.toml --contacts validation/stage4/lunar80/contacts.csv \
  --template examples/beach-regolith3-template.toml --output work/beach.toml
.venv/bin/python tools/accept_packing.py validation/stage4/lunar80
beachx lint work/beach.toml --beach /path/to/beach
```

KUDPC の preflight は `tssrun -p <queue> -t 0:05:00 --rsc p=1:t=2:c=2`、
payload 内で `module switch PrgEnvNvidia PrgEnvIntel/2023` としました。
最初の検査では PATH 上の別の BEACH が Intel runtime を見つけられなかったため、
以後は実行ファイルを明示し、対応する compiler 環境をロードしています。

納品先は `<work>/project_dust_charging/cases/irregular80-ico-pe/`。
`runo case new --from regolith3-ico-pe` で作成し、新しい `beach.toml` と対応表、
各 run へ引き継ぐ `input/pem3d/` に DEM 入力・CSV・静止判定・図を格納しました。
帯電の本計算はこの段階の範囲外で、資源見積り・mesh 感度・静電力の評価は次の作業です。
