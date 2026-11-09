# 段階 1 の検証

以下は段階 1 の初期実装時点の記録です。Maw の部分滑りを含む V2、EPSD を含む V3、
V6・V7・V9 の追加検証は [段階 2–4 の記録](validation-stage4.md) を参照してください。

自由落下の回帰に加えて、接触中核を `fpm test` から検証します。
テスト本体は `test/test_dem_dynamics.f90`、`test/test_contact_geometry.f90`、
入力検証は `test/test_config.f90`、実行ファイルと CSV の検証は `tools/check_cli.py` です。

## 物理比較の範囲と合格条件

| 項目 | 比較対象・条件 | 合格条件 |
|---|---|---|
| V1 弾性 Hertz 衝突 | 35 µm の等径 2 球、ρ=3000 kg/m³、E=1e8 Pa、ν=0.25、相対速度 0.02 m/s | 反発係数・最大食い込みの相対誤差 2e-5、接触時間 0.1% |
| V1 線形衝突 | 同じ粒子、δref/R=0.05。弾性解と非引張制限つき減衰解 | 弾性は上と同じ。減衰 e=0.8 は解析反発係数の絶対誤差 3e-4 |
| V1 減衰 Hertz 衝突 | Tsuji の近似、入力 e=0.9 | 実測反発係数の絶対差 0.01 以下 |
| V2 斜め衝突 | 弾性 Hertz 球と床の全滑り、半径 1 m、質量 1 kg、初速 (1,0,-0.1) m/s、μ=0.2 | Coulomb 力積からの vx の絶対誤差 1e-5 m/s、有限接触腕を含む ωy の誤差 2e-6 rad/s |
| V3 斜面の滑り | 30°、g=1 m/s²、μ=0.05、初速 1 m/s、転がり抵抗なし | 接線速度の誤差 2e-7 m/s、角速度 5e-7 rad/s |
| V3 純転がり | 30°、μ=0.5、転がり抵抗なし、静的に釣り合う法線変形と接線ばねから開始 | 上の速度誤差に加え、接点の滑り速度 2e-7 m/s 以下 |
| V4 減衰振動 | 線形床接触、入力 e=0.8。重力釣り合いのまわりで 10% 振幅、2.5 周期 | 変位は初期振幅、速度は初期振幅×固有角振動数で正規化し、最大誤差 3e-5 |
| V5 周期境界 | 荷重中の接点を保ったまま箱を横切る。並進運動を除いた内部エネルギー | 最大相対誤差 2e-7、履歴キー・力の連続性、分離／別像での履歴消去 |
| 接線振動 | 一定の法線荷重と接触腕で、並進・回転を結合したばねの厳密解 | ξ の誤差は振幅の 6e-6 以下 |
| セル探索 | 40 粒子、x/y 周期、周期軸 2 セルを含む。疎な開放軸も試す | 総当たりと接点集合が完全一致し、重複なし |
| 力・履歴 | 作用反作用、共通接点のトルク、90°・180°回転、共通の法線まわり回転、Coulomb 上限 | 接線性と回転時のばね長を保持し、内部合力・合トルクが丸め誤差内で 0 |

ここでの V2 は Maw 型の**全滑りの極限**に対応する力積の確認です。
この初期実装時点では固着・部分滑りの比較は残項目でした。
ここでの V3 の転がり抵抗係数は 0 です。現在の追加検証は上記の記録にまとめています。

## 独立な解析値

Hertz の法線力を `K δ^(3/2)` とすると、エネルギー保存から
`δmax = [5 m* vrel²/(4K)]^(2/5)`。
接触時間は `tc = (4/5) B(2/5,1/2) δmax/vrel` です。
正面衝突テストでは `dt=tc/4000` とし、弾性 e=1 の接触時間・食い込みと比較します。

線形法線力は負になった時点で 0 に制限するため、全振動半周期の反発係数とは異なります。
減衰比 β に対して、力が 0 になる位相は `π-2 asin β`、実測反発係数は
`exp[-β(π-2 asin β)/sqrt(1-β²)]` です。テストはこの値と比較します。

V2 の滑り力積は `Jt=-μJn`。トルクの腕が `R-δ` なので、弾性 Hertz 衝突では
力積で重みを付けた平均食い込み `δmean=δmax B(7/5,1/2)/2` を使い、
`Δωy=μJn(R-δmean)/I` と比較します。接点を半径 R に固定する近似との違いを含めています。

転がりでは接触腕 l の変形を含め、加速度を `g sinθ/[1+I/(m l²)]` とします。
接線振動の固有角振動数は `sqrt[kt(1/m+l²/I)]`。
これらの比較は、接触力の関数を呼んで期待値を生成する形にはしていません。

## 実行環境と記録

2026-11-09、gardenia13 のログインノードから SysB に切り替え、
`spartition` と `qgroup` で確認した `<queue>` に投入しました。
GNU Fortran 8.5.0、fpm 0.12.0、toml-f v0.5.1 を使用しています。
GitHub Actions は同じ Fortran／CLI テストを debug / release で実行する定義で、
GitHub サービス上ではまだ実行していません。

debug 検証（job `26674510`、xb0013）では Fortran 5 本と当時の CLI 13 件が合格しました。
得られた代表値は以下です。

| 測定量 | debug の結果 |
|---|---|
| 弾性 Hertz 接触時間 | 6.7633e-6 s |
| 弾性 Hertz 最大食い込み | 4.5958e-8 m |
| Hertz、入力 e=0.9 の実測反発係数 | 0.90220 |
| 線形、入力 e=0.8 の実測反発係数 | 0.80814 |
| V2 出射 vx、vz、ωy | 0.96000 m/s、0.10000 m/s、0.099974 rad/s |
| V4 正規化した最大変位／速度誤差 | 2.2209e-6 / 2.4298e-6 |
| V5 内部エネルギー最大相対誤差 | 9.6023e-13 |

最終検証（job `26675842`、xb0006、終了コード 0）では、接触無効化時の履歴消去と
床付き実行例全体も含め、**debug / release の両方で Fortran 5 本・CLI 14 件が全て合格**しました。
ビルドも成功し、debug の追加警告オプションで警告はありませんでした。
実行コマンドは次の通りです。

```bash
module switch SysG/2022 SysB/2022
tssrun -p <queue> -t 0:10:00 --rsc p=1:t=2:c=2 bash -lc '
  cd <work>/Github/PEM3D &&
  export OMP_NUM_THREADS=2 &&
  fpm test --compiler gfortran --profile debug \
    --flag "-Wall -Wextra -Wimplicit-interface -fcheck=all -fbacktrace" &&
  fpm run --compiler gfortran --profile debug \
    --flag "-Wall -Wextra -Wimplicit-interface -fcheck=all -fbacktrace" \
    --runner "python3 tools/check_cli.py" &&
  fpm test --compiler gfortran --profile release &&
  fpm run --compiler gfortran --profile release --runner "python3 tools/check_cli.py"
'
```

ログは `build/verification/stage1-verified.log` に保存しました（Git 管理対象外）。
