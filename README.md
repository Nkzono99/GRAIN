# GRAIN

**Granular Regolith Assembly and Interaction Numerics** — 月面レゴリスのような微粒子の層を
3 次元の個別要素法（DEM）で堆積させ、帯電計算コード BEACH に渡す不規則な粒子配置を作るシミュレーターです。
旧称は PEM3D です。

- **接触モデル:** Hertz／線形の法線力、Coulomb 摩擦（単一ばね、または部分滑りを解像する MDR）、
  EPSD 転がり抵抗、一定の引き剥がし力／JKR の付着
- **堆積:** 雨降り、一括沈降、付着なしで沈降させてから付着を有効にする手順。6 種類の半径分布、箱・床の振動
- **境界:** x/y 周期境界と水平な床。層の上を指定した速度・滑り率で転がる剛体の車輪（グローサー付き）
- **出力:** 粒子・接点の CSV、静止判定の要約、姿勢付き snapshot。真球・球集合・level-set 剛体は [checkpoint から再開](docs/guide/packing.md#途中から再開する)できます
- **後処理:** 充填率と配位数の高さ分布、3D 図と動画、BEACH の球・床メッシュへの変換、runops での運用

標準の粒子は解析的な真球です。実験的に、[実測OBJ形状を球集合で近似する非球形剛体](docs/guide/rigid-clumps.md)と、
[CT 表面の距離場で接触させる level-set 剛体](docs/guide/levelset-bodies.md)の接触・回転にも対応します。
複数形状を同じ計算に混ぜ、実測形状のMP4とボクセル占有率を出力できます。
[実測形状の層と車輪の例題](docs/guide/wheel.md#実測表面の距離場を使う層)では、Apollo 11 粒子の距離場を作って有限幅の車輪を動かします。
80 球の月面条件の配置を作って BEACH の case に変換するところまで検証しています
（[検証](docs/validation.md)）。

## 堆積シミュレーション

![月重力下での堆積。左は真球、右はApollo 11の実測粒子。](docs/assets/deposition-comparison.gif)

月重力 1.62 m/s²、等価直径 70 µm、付着なしで、24粒ずつを同じ投入間隔で降らせた例です。
右はmicro-CT由来の外形を描画し、接触は各粒子を構成する球集合で計算しています。
表示は床付近の拡大です。真球の計算は 0.240 秒でステップ上限に達し、実測形状の計算は
0.214 秒で静止判定を満たしました。

## インストール

Python 3.11 以上、Bash、Git、Fortran コンパイラ（gfortran または Intel ifx）、C++ コンパイラ（g++）が必要です。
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
全キーの型・単位・既定値・指定条件は [入力パラメータ一覧](docs/reference/input.md) にあります。
BEACH のテンプレートなどの例題は source の `examples/` にあります。

既定は 1 スレッドです。粒子や接点の多い計算は `OMP_NUM_THREADS=4 grain-sim grain.toml` のように実行できます。
真球の接触探索を複数ランクに分担する場合は、[MPI ビルドと起動手順](docs/guide/mpi.md)を参照してください。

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
| 堆積配置を作る | [堆積配置を作る](docs/guide/packing.md)、[半径分布](docs/guide/radius-distributions.md)、[箱・床の振動](docs/guide/vibration.md)、[接触帯電](docs/guide/tribocharging.md) |
| 層を車輪で走らせる | [車輪で層を走らせる](docs/guide/wheel.md) |
| 結果を調べる・渡す | [解析と可視化](docs/guide/analysis.md)、[BEACH への受け渡し](docs/guide/beach-export.md)、[runops で運用する](docs/guide/runops.md) |
| 仕様を引く | [入力パラメータ一覧](docs/reference/input.md)、[出力ファイル](docs/reference/output.md)、[物理モデルと数値法](docs/reference/models.md) |
| 検証を確かめる | [検証](docs/validation.md)、[検証記録](docs/records/README.md) |
| 開発する | [開発ガイド](docs/development.md)、[環境別ビルド](env/README.md)、[設計と開発の経緯](docs/design.md) |

モデルと数値法を論文形式でまとめた原稿は [docs/manuscript/](docs/manuscript/README.md) にあります。

## ライセンス

GRAIN 独自のコードは [MPL-2.0](LICENSE) です。接触力の実装の一部は高橋さんの 2 次元 DEM（`src/dem_valid.f90`）から移植しました。
`src/grain_contact_law.f90` と `src/grain_contact_force.f90` は MIT と元の著作権表示を保っています。[LICENSES/MIT-Takahashi.txt](LICENSES/MIT-Takahashi.txt)
Apolloの実測形状にはNISTのデータ利用条件を適用します。
配布全体の表記は `MPL-2.0 AND MIT AND Apache-2.0 AND LicenseRef-NIST-Data` です。
出典と依存ライブラリは [NOTICE](NOTICE) を参照してください。

## 再利用できるレゴリスモデル

Apollo 11の実測24形状（compact・elongated・flat各8種）を、元STL・OBJ・接触用clump・
出典・利用条件とともにpipパッケージにも同梱しています。
Gitのチェックアウトには、151形状の[拡張ライブラリ](data/apollo-10084/README.txt)もあります。
各モデルの `particle.clump` を入力TOMLの `shape_file` または `shape_files` に指定できます。

```bash
grain models list
grain models export all --output work/apollo-models
grain models convert work/apollo-models/compact-01/original.stl.gz \
  --units um --spheres 64 --output work/refitted-grain
```

変換には `pip install 'grain-dem[shapes]'` が必要です。
使い方・座標系・近似の限界は[レゴリスモデル集](docs/guide/regolith-library.md)を参照してください。
