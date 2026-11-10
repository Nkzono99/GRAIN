# GRAIN 開発計画

3 次元の個別要素法（DEM）で、球形粒子を不規則に堆積させる simulator を新しく作る。
2 次元版 PEM と、その発展版である高橋さんの修士研究の DEM（`dem_valid.f90`）を出発点にする。

## 1. 目的

1. **不規則に堆積した粒子層の 3 次元配置を作り、BEACH の帯電計算の入力にする。** これが第一の目的。
2. 将来は、帯電で生じた静電力を外力として与え、粒子が離脱するかを DEM で解く。

なぜ要るか。規則配置（3 層の正方格子）の帯電計算では、真上からの照射で最上層の粒子の負の帯どうしが隣 1 個あたり約 0.5 µN で反発する。
しかし力は水平で、4 方向の隣から打ち消し合う（paper-dust-release、2026-11）。
配置が不規則なら打ち消されずに上向きの成分が残るか、が次の問いになる。不規則配置の空隙で反発を報告した計算（Gandhi et al. 2027）とも比べられる。
この問いに要るのは、月面の条件で堆積した粒子の中心・半径・接点の一覧であり、DEM はそれを作る道具である。

## 2. 出発点

| | PEM（2D） | 高橋さんの 2 次元 DEM |
|---|---|---|
| 場所 | github.com/CS12-Laboratory/PEM（公開） | 研究室内（非公開） |
| 本体 | `src/pem_simulator.f90`（Fortran 90、1 ファイル） | `src/dem_valid.f90`（Fortran 90、3919 行、1 ファイル） |
| License | **LICENSE ファイルなし** | **MIT**（Copyright (c) 2026 Shota Takahashi） |
| 検証 | 2 粒子の 1 次元弾性衝突 | 減衰振動、1 次元衝突、斜面の滑りと転がり、2 粒子のクーロン力（`validation/`） |

`dem_valid.f90` が持つもの:
- **接触:** Hertz から求めた法線剛性を参照食い込み量 δ_ref（平均半径の 5%）で線形化している。接線は増分ばね、粘性は反発係数から決める。引張になると接触を切り、付着力は無い。
- **摩擦:** Coulomb 摩擦と、一定トルク型の転がり摩擦 |M_r| = μ_r F_n R_eff。
- **時間積分と近傍探索:** leapfrog、セル法、OpenMP。
- **壁と手順:** 線分の壁と斜面、壁の引き抜き（安息角）、充填→崩落→再堆積の phase 管理。
- **電荷:** 粒子電荷のクーロン力（カットオフ、シフト力、セル法）。
- **入出力など:** 半径と電荷の分布（一様、正規、対数正規、指数、二峰、ファイル）、checkpoint、key-value 形式の入力ファイル。

**License の扱い。** GRAIN独自コードはMPL-2.0とし、本文を `LICENSE` に置く。
MITの `dem_valid.f90` から移した `src/grain_contact_force.f90` はMITを維持し、
元の著作権表示（Copyright (c) 2026 Shota Takahashi）と許諾本文を `LICENSES/MIT-Takahashi.txt` に残す。
移したファイルの先頭にも出典を書く。LICENSE の無い PEM（2D）のリポジトリからは直接コードを取らない。
高橋さんと研究室には、3D 化することと出典の書き方を一言伝えておく。

## 3. 2D から 3D で変わること

| 項目 | 2D（dem_valid） | 3D（GRAIN） |
|---|---|---|
| 状態量 | x, z, 回転角 1 個 | x, y, z、角速度ベクトル ω、姿勢の単位クォータニオン q（回転記録・可視化用） |
| 接線の履歴 | スカラーのばね力を粒子 i の接触スロットに保存 | 接平面内の **3 次元ベクトル**。法線が回転したら接平面へ射影し直して回す（Luding 2008）。**粒子対 (i, j, 周期像) をキーにして保存する** |
| 転がり抵抗 | 一定トルク型 | ベクトル。静止した充填を作るので、静止時に振動しない弾塑性ばね型（EPSD、Ai et al. 2011）を標準にする |
| ねじり抵抗 | なし | 任意（既定は無効） |
| 壁 | 線分、斜面 | 床（平面）、**x, y の周期境界**、任意の有限平面 |
| 近傍探索 | 2D セル | 3D セル + 周期像。必要なら Verlet list |
| 付着 | なし | **必須**（下記）。月面の 35 µm の粒子では付着力が重さの数百倍ある |
| 配列 | 最大粒子数を parameter で固定（ni_max 50000、粒子あたり接触 40） | allocatable。接触は粒子対の一覧（CSR 形式）にする |

付着を必須にする理由。半径 35 µm、密度 3000 kg/m³ の粒子の重さは月面で 0.87 nN である。
付着力（粗さで決まる接点）は 0.17〜0.59 µN で、重さの 200〜700 倍ある（Nagaashi et al. 2021、regolith-adhesion の基準値）。
付着の有無で充填の構造が変わる。

## 4. 物理モデル

全て SI 単位で扱う。モデルは入力で選べるようにし、既定値は最初の版で次に固定する。

- **法線:** 非線形 Hertz（F_n = 4/3 E* √R* δ^{3/2}）と、2D と同じ参照食い込みで線形化した型の 2 つを持つ。粘性は、Hertz 型では Tsuji et al. (1992) の形、線形型では反発係数からの形を使う。
- **接線:** Mindlin–Deresiewicz を簡略化した力履歴ばね（k_t = 8 G* √(R* δ)）に Coulomb の上限を付ける。
  固着・部分滑りが重要な衝突用に、MDR の弾性床で接触域内の履歴を持つ型も選べる。
  単一ばねは Maw の部分滑り曲線の合格基準を満たさないため、この選択肢を追加した。
- **転がり:** EPSD（Ai et al. 2011）、係数 μ_r。一定トルク型も比較のため残す。
- **付着:** 次の 3 つを用意し、最初の版では (a) を既定にする。
  - (a) **一定の引き剥がし力 F_c**（DMT 型）。粗さで決まる接点では F_c が粒径によらないので、regolith-adhesion の値（0.17〜0.59 µN）をそのまま入れられる。
  - (b) JKR（F_c = 3/2 π W R*、接触の履歴あり、Johnson et al. 1971）。W は分離仕事で、同種面の表面エネルギー γ の 2 倍。清浄な滑らかな面の参照用。
  - (c) 付着なし（2D と同じ）。
- **重力:** 入力で与える（月面 1.62 m/s²）。
- **外力:** 粒子ごとの力とトルクをファイルから与える口を作る（第 5 段階で BEACH の静電力を入れる）。
- **クーロン力:** 2D の点電荷のクーロン力は移すが、最初の版では使わない。帯電は粒子表面の分布なので、点電荷で代えると BEACH との対応が崩れる。

## 5. 堆積の手順

1. **雨降り堆積:** 周期境界の上空の一様な乱数の位置から粒子を一定の割合で落とし、床の上に積む。基本の手順。
2. **一括生成→沈降:** 2D の `fposit_sub` と同じく、緩い格子に乱数の半径で並べて落とす。
3. **付着なしで積んでから付着を入れる:** 充填率を目標に合わせるための手順。付着を入れたまま落とすと、低速で接した粒子がその場で止まって非常に緩い充填になる。

**止める条件:** 並進＋回転の運動エネルギー、残留力／mg・残留トルク／mgr、最大食い込み量の閾値を連続して満たすこと。
step 上限への到達と静止収束は区別する。

**目標の充填率:** 月の表層のバルク密度 約 1.5 g/cm³ と粒子密度 約 3.1 g/cm³ から、充填率 約 0.48（Lunar Sourcebook、Carrier et al. 1991）。
手順 1 と 3 のどちらでこの値に近づくかは、第 3 段階で試して決める。

**粒径分布:** 月の土の中央粒径は直径 60〜80 µm 程度。BEACH の要素数は球の数と小さい粒子の分割で決まるので、BEACH に渡す配置では分布を切り詰める（例: 半径 20〜60 µm）。

## 6. 時間刻みと計算量

- 実際のヤング率（数十 GPa）では時間刻みが ns 以下になる。静的な充填を作る目的なので、ヤング率を下げた柔らかい粒子で計算し、静止時の食い込み δ/R が 10⁻³ 以下であることを確認する。
- 目安（半径 35 µm、E* = 10⁸ Pa、δ/R = 10⁻³）: 法線剛性 約 150 N/m で、時間刻み 0.1√(m/k) ≈ 2×10⁻⁷ s。月面重力で 0.5 mm 落ちるのに 0.025 s、落ち着くまで含めて 0.1 s 程度なので、5×10⁵ 段程度になる。
- 粒子数は BEACH に渡す配置で 50〜100 個、統計を取る配置で 10³〜10⁴ 個。OpenMP の 1 ノードで足りる見込み。

## 7. 検証

dem_valid の `validation/` を 3D にした項目に、3D と付着に固有の項目を足す。
短い物理試験 V1–V6 は `fpm test`、V7 の独立 DEM 比較は `tools/compare_lammps.py`、
V9 は Python の product test で実行する。条件・合格基準は検証記録に残す。

| 番号 | 項目 | 比べる相手 |
|---|---|---|
| V1 | 2 粒子の正面衝突 | Hertz の接触時間、反発係数 |
| V2 | 斜め衝突（接線と回転） | Maw et al. (1976) の解析解、または実験（Kharaz et al. 2001） |
| V3 | 斜面の滑りと転がり（μ、μ_r） | 解析解（dem_valid の slope2d の 3D 版） |
| V4 | 減衰振動 | 解析解 |
| V5 | 周期境界 | 境界を横切る粒子と接点の連続性。減衰なしでのエネルギー保存 |
| V6 | 付着 | 準静的な引き剥がし力が F_c と一致。一定力則の減衰振動解と弾性 JKR のエネルギー障壁による捕獲速度。Thornton & Ning (1998) の塑性部分は対象外 |
| V7 | 充填の基準値 | 摩擦なしの単分散で充填率 約 0.64・配位数 約 6。摩擦ありで 0.55〜0.60・配位数 約 4〜4.5（Silbert et al. 2002、Song et al. 2008） |
| V8 | 2D との一致 | 粒子を y 方向に並べない単層の条件で、2D の安息角や充填と比べる（任意） |
| V9 | BEACH への受け渡し | 規則配置（regolith3）を GRAIN の出力形式で書き、BEACH の入力に変換して、今の case の球の位置と一致する |

V7 は既存の 3D DEM（LAMMPS の granular package など）で同じ条件を回して比べてもよい。

## 8. 入出力

- **入力:** TOML（toml-f、BEACH と同じ）。2D の key-value 形式は引き継がない。節の案は `[run]`、`[domain]`（箱、周期軸、床）、`[particles]`（数、半径分布、密度）、`[material]`、`[contact]`、`[adhesion]`、`[deposition]`、`[output]`、`[checkpoint]`。
- **出力:**
  - 最終状態: `particles.csv`（id、x, y, z、r、速度、角速度、姿勢 qw,qx,qy,qz）と `contacts.csv`（i、j、周期像のずれ、法線ベクトル、食い込み、法線力、接線力）。
  - 途中の snapshot は binary か HDF5 にする。
  - checkpoint（2D の仕組みを引き継ぐ）。
- **Python（`python/grain_dem/`）:** 読み込み、充填率と配位数の高さ分布、3D 表示、`grain export-beach`。

## 9. BEACH との接続で決めること

- **出力形式:** BEACH の入力は `[[mesh.parts]]` の `kind = "sphere"`（`radius`、`center`）、床の `kind = "plane"`、`[domain]` の `periodic_axes` と `boundary = "periodic2"`。GRAIN はこの形の TOML 断片を出す。
- **境界を横切る球:** 今の regolith3 の case でも球は周期境界を横切っている（中心 24.7 µm、半径 35 µm）。BEACH 側の扱いは既にある形のまま使える。
- **接点の扱い:** DEM の配置は接点で少し食い込む。BEACH には次のどちらかで渡す。接点まわりの分割が力に効くことは dust_charging の analysis/contact-mesh-convergence-20261104 にあるので、それを見て決める。
  - (a) 食い込みを 10⁻³ R 以下に抑えてそのまま渡す。
  - (b) 半径を一律にわずかに縮めて全ての接点を接するか離すかにする。
- **要素数:** icosphere s3（1 球 1280 要素）で 80 球なら 10 万要素。今の 3 層の計算（10880 要素）の約 10 倍なので、下の層は s2（320 要素）に落とすなどして抑える。
- **力の集計:** 不規則配置では「最上層」を高さで決められない。日の当たる割合などで表に出ている粒子を選び、力は分布として集計する。

## 10. 段階

| 段階 | 内容 | 終わりの基準 |
|---|---|---|
| 0 | リポジトリ、fpm、CI、LICENSE と出典。TOML の読み込み。自由落下 | `fpm test` が通る。自由落下が解析解と一致 |
| 1 | 3D の接触の中核（Hertz、粘性、接線ばねの回転、Coulomb 摩擦）、時間積分、周期境界つきの 3D セル法、床 | V1〜V5 |
| 2 | 転がり抵抗（EPSD）、付着（一定 F_c、JKR） | V3、V6 |
| 3 | 堆積の手順、静止判定、出力、Python の読み込みと図 | V7。月面の条件で目標の充填率の配置が作れる |
| 4 | BEACH への出力、食い込みの処理 | V9。50〜100 球の不規則配置を dust_charging に渡し、BEACH の case が 1 本作れる |
| 5（後） | BEACH の粒子ごとの静電力を外力として読み、離脱を判定する（準静的な判定と DEM の時間発展） | 規則配置で、regolith-adhesion の接点判定と同じ結論になる |

段階 4 までが第一の目的に要る範囲である。段階 5 と、非球形粒子・MPI・誘電分極は後回しにする。

### 実装状況（2026-11-09）

- **段階 0 完了:** Fortran + fpm + toml-f、TOML 検証、自由落下、CI 定義、MIT と出典。
  [検証記録](docs/validation.md)。
- **段階 1 完了:** 3D Hertz／線形接触、接線履歴、周期像、CSR 接点、3D セル法、床、時間積分。
  [既存 V1–V5 の記録](docs/validation-stage1.md) に加え、残っていた Maw の固着・部分滑りの
  12 条件を MDR で検証し、最大差 0.043（基準 0.06）、dt 半減差 0.003 以下で合格。
- **段階 2 完了:** EPSD／一定トルク、一定 Fc／JKR、付着履歴を実装。
  静止した斜面での力とトルクの釣合い、引き剥がし、モデルごとの捕獲・反発境界を検証。
- **段階 3 完了:** 3 通りの堆積、粒径分布、連続静止判定、snapshot、checkpoint、
  Python の充填率・配位数・3D 図を実装。LAMMPS との 2 seed の V7 比較は合格。
  予備沈降と最終静止の条件を分けた `settle_then_adhere` を採用し、80 球が 0.1666 s で収束。
  内部充填率 0.493129（目標 0.48±0.02）、最大食い込み 2.6004×10⁻⁴ R。
- **段階 4 完了:** periodic2 の床・球 TOML、半径の一律縮小、ID 対応表、
  provenance を実装。規則配置の V9 と、80 球 case の BEACH schema／Fortran preflight は合格。
  `project_dust_charging/cases/irregular80-ico-pe/` に 94,560 panel の case と DEM 原データを格納。
  [採用配置と受け入れ記録](validation/stage4/lunar80/) をリポジトリにも保存した。
  帯電の本計算・静電力の評価はこの段階には含めない。
- 追加の条件・許容誤差・結果・実行コマンドは [段階 2–4 の検証記録](docs/validation-stage4.md)。
  最終クリーンビルドでは debug / release の Fortran 7 本・CLI 21 件、Python 9 件が合格。
  原著者・研究室への連絡は未実施。これは計算コードの検証とは別の連絡事項として残す。
- 段階 5（BEACH 力の読込と離脱判定）、点電荷 Coulomb、ねじり抵抗、有限壁、OpenMP は未実装。

2026-11-10 追記: 半径分布に正規・対数一様・任意の粒子数ヒストグラムを追加し、
一様・対数正規も含めて上下限の `clip` / `truncate` を設定可能にした。
[設定方法](docs/radius-distributions.md) と [検証記録](docs/validation-radius-distributions.md) を参照。
段階 4 の単分散 80 球の検証結果は変更していない。

## 11. リポジトリの構成（案）

```
GRAIN/
├── fpm.toml
├── LICENSE                 MPL-2.0
├── LICENSES/MIT-Takahashi.txt  移植ファイルのMIT本文・著作権表示
├── app/grain.f90           実行ファイルの入口
├── src/
│   ├── grain_kinds.f90
│   ├── grain_config.f90    TOML の読み込みと検証
│   ├── grain_particles.f90 状態量（SoA、allocatable）
│   ├── grain_cells.f90     セル法と周期像
│   ├── grain_contacts.f90  粒子対の一覧と接線の履歴
│   ├── grain_contact_force.f90
│   ├── grain_adhesion.f90
│   ├── grain_walls.f90
│   ├── grain_integrator.f90
│   ├── grain_deposition.f90
│   ├── grain_io.f90
│   └── grain_checkpoint.f90
├── test/                   単体試験と V1〜V9
├── python/grain_dem/           読み込み、図、BEACH への出力
├── examples/
└── docs/
```

## 12. 決めておくこと

1. **道具立て:** Fortran + fpm + TOML で BEACH にそろえる（案）か、2D と同じく 1 ファイル + ifort で始めるか。
2. **付着の既定:** 一定 F_c（粗さで決まる接点）にするか、JKR にするか。
3. **目標の充填率と粒径分布:** 0.48 と、切り詰めた分布の範囲。
4. **出典の書き方:** 高橋さんと研究室への連絡。

リポジトリは github.com/Nkzono99/GRAIN（private）に置く（2026-11-09 決定）。

## 参考文献

- Ai, J., Chen, J.-F., Rotter, J. M., & Ooi, J. Y. (2011). Assessment of rolling resistance models in discrete element simulations. Powder Technology, 206, 269–282.
- Carrier, W. D., Olhoeft, G. R., & Mendell, W. (1991). Physical properties of the lunar surface. In Lunar Sourcebook, ch. 9.
- Cundall, P. A., & Strack, O. D. L. (1979). A discrete numerical model for granular assemblies. Géotechnique, 29, 47–65.
- Gandhi, K. P., et al. (2027). g4chargeit: Geant4-based kinetic Monte Carlo simulations of charging in dielectric materials. Journal of Computational Physics, 569, 115479.
- Johnson, K. L., Kendall, K., & Roberts, A. D. (1971). Surface energy and the contact of elastic solids. Proc. R. Soc. Lond. A, 324, 301–313.
- Kharaz, A. H., Gorham, D. A., & Salman, A. D. (2001). An experimental study of the elastic rebound of spheres. Powder Technology, 120, 281–291.
- Luding, S. (2008). Cohesive, frictional powders: contact models for tension. Granular Matter, 10, 235–246.
- Maw, N., Barber, J. R., & Fawcett, J. N. (1976). The oblique impact of elastic spheres. Wear, 38, 101–114.
- Nagaashi, Y., Aoki, T., & Nakamura, A. M. (2021). Cohesion of regolith: Measurements of meteorite powders. Icarus, 360, 114357.
- Silbert, L. E., Ertaş, D., Grest, G. S., Halsey, T. C., & Levine, D. (2002). Geometry of frictionless and frictional sphere packings. Physical Review E, 65, 031304.
- Song, C., Wang, P., & Makse, H. A. (2008). A phase diagram for jammed matter. Nature, 453, 629–632.
- Thornton, C., & Ning, Z. (1998). A theoretical model for the stick/bounce behaviour of adhesive, elastic-plastic spheres. Powder Technology, 99, 154–162.
- Tsuji, Y., Tanaka, T., & Ishida, T. (1992). Lagrangian numerical simulation of plug flow of cohesionless particles in a horizontal pipe. Powder Technology, 71, 239–250.
