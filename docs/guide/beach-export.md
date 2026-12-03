# BEACH への受け渡し

静止した配置を、帯電計算コード BEACH の球と床の形状に変換します。

```bash
grain export-beach work/lunar80/particles.csv \
  --config work/lunar80/grain.toml --contacts work/lunar80/contacts.csv \
  --template examples/beach-regolith3-template.toml --output work/lunar80/beach.toml
beachx lint work/lunar80/beach.toml --beach /path/to/beach
```

1. 先に `summary.json` で `status` が `converged` か `geometry_converged` であることを確かめます。
   変換は幾何の整合を検査しますが、CSV だけからは静止したかどうかを判断できません。
2. 出力した case は BEACH の `beachx lint` で検査します。`--beach` で実行ファイルを明示すると、
   PATH 上の別の版を拾う事故を避けられます。KUDPC では Fortran の preflight を含む lint も計算ノードで実行します。

## テンプレートの有無

| 指定 | 出力 |
|---|---|
| `--template` あり | テンプレートの `domain` と `mesh.parts` を新しい形状に置き換え、プラズマ・帯電・solver・出力の条件を引き継いだ完全な case |
| `--template` なし | 形状と periodic2 境界だけの TOML 断片。粒子種や計算条件がないので、そのままでは実行できません |

テンプレートを使うとき、`photo_raycast` の上面は新しい箱全体に合わせ、periodic cache は相対パスにします。
次のテンプレートは拒否します。

- `run.restart` を含む（古い形状の checkpoint を使わないため）
- `mesh.groups` を使っている（展開してから渡します）
- `domain` を `box_origin`/`box_size` で書いている（`box_min`/`box_max` に書き換えます）
- `photo_raycast` の照射面が `z_high` 以外、または `region_*` で範囲を指定している（`pos_low`/`pos_high` を使います）

同梱の [examples/beach-regolith3-template.toml](../../examples/beach-regolith3-template.toml) は
dust_charging プロジェクトの `regolith3-ico-pe`（2026-11-09 時点）の設定です。
電子・陽子とも 10 eV、密度 5 cm⁻³、下向き 400 km/s、光電子 2.2 eV・4.5 µA/m²、zero-current sheath の条件です。
以前の陽子 0.1 eV の条件とは異なります。batch 数などもテンプレートの値を引き継ぐので、本計算の資源は別に見積もってください。

## 重なりの処理

最終配置の最大食い込み `δ/min(Ri, Rj)` が 10⁻³ を超えると変換を拒否します。
その場合は E、`dt`、静止条件を見直して DEM の配置を作り直します。

| `--overlap` | 処理 |
|---|---|
| `shrink`（既定） | 周期像と床を含めた全接点で `distance/(Ri + Rj)` と `floor_clearance/Ri` の最小値を一律の半径倍率にし（丸め用に 10⁻¹⁰ の相対余裕を足す）、すべての球を接するか離れた状態にする。中心は動かさない |
| `keep` | 許容内の微小な重なりをそのまま残す |

どちらでも x/y の中心は周期箱の中に戻します。球が自分自身の周期像と交わる箱は拒否します。

球面を離しても、接点付近の静電力の収束は保証されません。接点付近の分割、球の向き、電荷分布に力が依存するため
（dust_charging の `analysis/contact-mesh-convergence-20261104`）、帯電計算では分割数や隙間への感度を別に調べてください。

## メッシュの分割

球は `tessellation = "icosphere"`、床は箱全体を覆う insulator の平面です。

| オプション | 既定 | 内容 |
|---|---|---|
| `--fine-subdivisions` | 3 | 鉛直の照射に少しでも見える球の分割（s3 = 1280 panel） |
| `--coarse-subdivisions` | 2 | 完全に隠れる球の分割（s2 = 320 panel） |
| `--floor-cells` | 20 | 床の分割 20 × 20（800 panel） |
| `--headroom` | 最大半径の 4 倍 | 最上端から箱の上端までの距離 [m] |

分割数は `0 ≤ coarse ≤ fine ≤ 5` の範囲で指定します。
見え方は各球の投影円盤を 128 点で面積一様に標本化して判定します。分割を選ぶための近似で、
BEACH の光電子の ray tracing を置き換えるものではありません。鉛直以外の照射には対応していません。
薄い不規則な層では隙間から下の層にも光が届くため、規則配置ほど要素数は減りません。

## 対応表（`.export.json`）

出力 TOML の隣に、拡張子を `.export.json` にしたファイルを書きます。

- 元の入力・粒子 CSV・接点 CSV・テンプレートのパスと SHA-256
- DEM の粒子 ID と BEACH の object ID の対応（床が 1、球が入力順に 2 以降）
- [接触帯電](tribocharging.md) を使った配置では、粒子ごとの電荷 `contact_charge_c` [C]。BEACH の入力 TOML には反映しないので、初期電荷として使うときはこの値を読んでください
- 元の半径、変換後の半径、共通の半径倍率
- 各球の可視率、分割数、推定 panel 数

BEACH で求めた静電力を粒子ごとに集計するときは、この ID の対応を使います。
接点の力学的なつながりは元の `contacts.csv` を使ってください。
変換後の球面間の距離から接点を推定し直すと、半径の縮小で作った隙間を非接触と誤ります。
BEACH の力を DEM に戻して離脱を判定する機能はまだありません（[今後](../design.md#今後)）。

球は中心と半径から生成するので、BEACH のパネルの並びは GRAIN が記録した粒子の姿勢には追従しません。
姿勢は GRAIN の CSV と snapshot に残ります。
