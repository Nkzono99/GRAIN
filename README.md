# GRAIN

**Granular Regolith Assembly and Interaction Numerics** — 月面レゴリスのような微粒子の層を
3 次元の個別要素法（DEM）で堆積させ、帯電計算コード BEACH に渡す不規則な粒子配置を作るシミュレーターです。
旧称は PEM3D です。

- **接触モデル:** Hertz／線形の法線力、Coulomb 摩擦（単一ばね、または部分滑りを解像する MDR）、
  EPSD 転がり抵抗、一定の引き剥がし力／JKR の付着
- **堆積:** 雨降り、一括沈降、付着なしで沈降させてから付着を有効にする手順。6 種類の半径分布、箱・床の振動
- **境界:** x/y 周期境界と水平な床
- **出力:** 粒子・接点の CSV、静止判定の要約、途中の snapshot、再開用の checkpoint。粒子の姿勢も記録します
- **後処理:** 充填率と配位数の高さ分布、3D 図と動画、BEACH の球・床メッシュへの変換、runops での運用

粒子は解析的な真球で、計算は直列です。80 球の月面条件の配置を作って BEACH の case に変換するところまで検証しています
（[検証](docs/validation.md)）。

## インストール

Python 3.11 以上、Bash、Git、Fortran コンパイラ（gfortran または Intel ifx）が必要です。
pip が Python の CLI `grain` と Fortran の実行ファイル `grain-sim` をまとめてビルドします。

```bash
python3 -m venv .venv
INSTALL_PROFILE=generic .venv/bin/pip install \
  'grain-dem @ git+https://github.com/Nkzono99/GRAIN.git'
```

`INSTALL_PROFILE` でコンパイラと最適化を選びます（KUDPC では `laurel` など、[環境別ビルド](env/README.md)）。
source から開発する場合は [はじめての計算](docs/getting-started.md#source-から開発する) を参照してください。

## 使い方

入力はすべて 1 つの TOML ファイルに書きます（SI 単位）。以下は venv を有効にした状態の例です。
BEACH のテンプレートなどの例題は source の `examples/` にあります。

```bash
source .venv/bin/activate
grain init work/packing30/grain.toml      # 30 球の入力の雛形を書く
grain work/packing30/grain.toml           # 計算する（grain-sim でも同じ）
grain analyse work/packing30/particles.csv --config work/packing30/grain.toml \
  --contacts work/packing30/contacts.csv --output work/packing30/analysis
grain export-beach work/packing30/particles.csv --config work/packing30/grain.toml \
  --contacts work/packing30/contacts.csv --template examples/beach-regolith3-template.toml \
  --output work/packing30/beach.toml
```

KUDPC ではビルドと計算を計算ノードで行います。

## ドキュメント

| 目的 | 文書 |
|---|---|
| インストールして例題を動かす | [はじめての計算](docs/getting-started.md) |
| 堆積配置を作る | [堆積配置を作る](docs/guide/packing.md)、[半径分布](docs/guide/radius-distributions.md)、[箱・床の振動](docs/guide/vibration.md) |
| 結果を調べる・渡す | [解析と可視化](docs/guide/analysis.md)、[BEACH への受け渡し](docs/guide/beach-export.md)、[runops で運用する](docs/guide/runops.md) |
| 仕様を引く | [入力ファイル](docs/reference/input.md)、[出力ファイル](docs/reference/output.md)、[物理モデルと数値法](docs/reference/models.md) |
| 検証を確かめる | [検証](docs/validation.md)、[検証記録](docs/records/README.md) |
| 開発する | [開発ガイド](docs/development.md)、[環境別ビルド](env/README.md)、[設計と開発の経緯](docs/design.md) |

モデルと数値法を論文形式でまとめた原稿は [docs/manuscript/](docs/manuscript/README.md) にあります。

## ライセンス

GRAIN 独自のコードは [MPL-2.0](LICENSE) です。接触力のファイル `src/grain_contact_force.f90` は、
高橋さんの 2 次元 DEM（`src/dem_valid.f90`）からの移植で、
MIT と元の著作権表示（[LICENSES/MIT-Takahashi.txt](LICENSES/MIT-Takahashi.txt)）を保っています。
配布のライセンス表記は `MPL-2.0 AND MIT` です。出典と依存ライブラリは [NOTICE](NOTICE) を参照してください。
