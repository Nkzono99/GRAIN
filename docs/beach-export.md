# BEACH への形状受け渡し

```bash
grain export-beach particles.csv --config grain.toml --contacts contacts.csv \
  --template examples/beach-regolith3-template.toml --output beach.toml
beachx lint beach.toml --beach /path/to/beach
```

まず DEM の `summary.json` で `status="converged"` と静止指標を確認します。
export コマンドは幾何学の整合を検査しますが、CSV だけから静力学的な収束を保証しません。
BEACH の実行ファイルを明示すると、別バージョンを PATH から拾う事故を避けられます。
KUDPC では Fortran の preflight を含む lint も計算ノードで実行します。

## 出力と対応表

テンプレートを指定すると、BEACH の `domain` と `mesh.parts` を生成した形状に置き換え、
プラズマ、帯電、solver、出力などの条件を引き継いだ完全な case を作ります。
`photo_raycast` の上面は新しい箱全体に合わせ、periodic cache は相対パスにします。
旧形状の checkpoint を流用しないよう、`run.restart` を含むテンプレートは拒否します。
テンプレートなしでは、形状と periodic2 境界の TOML 断片だけを作ります。
断片には粒子種や計算条件がないため、そのまま完全な BEACH case としては実行できません。

`beach.export.json` には次を記録します。

- 元の入力・粒子 CSV・接点 CSV・テンプレートのパスと SHA-256。
- DEM 粒子 ID と BEACH object ID（床が 1、球が入力順に 2 以降）の対応。
- 元半径、変換後半径、全粒子共通の半径倍率。
- 上向き投影円盤の可視率、各球の分割数、推定 panel 数。

後の静電力の粒子ごとの集計にはこの ID 対応を使います。
接点の力学的な結合は元の `contacts.csv` で保持します。
変換後の球面間距離から接点を再推定すると、半径縮小で作った隙間を誤って非接触にできます。
BEACH の力を DEM に読み戻す処理は段階 5 の対象です。

## 重なりの処理

最終配置の最大 `δ/min(Ri,Rj)` が 10⁻³ を超えると出力を拒否します。
入力の E、dt、静止条件を確認し、まず DEM 配置を作り直してください。

既定の `--overlap shrink` は、周期境界を含む全粒子対と床について
`distance/(Ri+Rj)`、`floor_clearance/Ri` の最小を一律の半径倍率にします。
丸めに対する 10⁻¹⁰ の相対余裕も付けます。中心は保持し、x/y だけを周期箱へ wrap します。
`--overlap keep` は許容内の微小な重なりを残します。
球が自分自身の周期像と交差する箱は、どちらの方法でも拒否します。

球面を離すことは、接点近傍の静電力の収束を保証するものではありません。
dust_charging の `analysis/contact-mesh-convergence-20261104` が示すように、
接点付近の分割・球の向き・電荷分布に力が依存します。
実際の帯電計算では、分割数や隙間への感度を別途調べる必要があります。

## メッシュと照射

球は `tessellation="icosphere"`、床は周期箱全体を覆う insulator plane です。
既定では鉛直照射に少しでも露出する球を s3（1280 panel）、完全に隠れる球を
s2（320 panel）にします。床は 20×20 セルで 800 panel です。
`--fine-subdivisions`、`--coarse-subdivisions`、`--floor-cells` で変更できます。
薄い不規則層は下層にも隙間から照射が届くため、規則層ほど要素数が減らない場合があります。

可視率は各球の投影円盤を 128 点で面積一様に標本化する、メッシュ選択用の近似です。
BEACH 自身の photoelectron ray tracing を置き換える値ではありません。
垂直以外の照射に対する自動分割選択は未対応です。
`--headroom` は最上端から箱上端までの距離 [m]（既定は最大半径の 4 倍）です。

同梱テンプレートは `project_dust_charging/cases/regolith3-ico-pe` の
2026-11-09 時点の設定を基にし、電子・陽子とも 10 eV、密度 5 cm⁻³、
下向き 400 km/s、光電子 2.2 eV・4.5 µA/m²、zero-current sheath の条件です。
以前の陽子 0.1 eV 条件とは異なります。batch 数等はテンプレートの値を引き継ぐため、
この形状で本計算を投入する際の資源見積りは別に行います。

V9 はこのテンプレートの 6 球の位置・半径を GRAIN CSV に書き、`--overlap keep` で
再変換して全座標・半径の一致を検証します。
80 球の実配置と preflight の記録は [validation-stage4.md](validation-stage4.md) に残します。
