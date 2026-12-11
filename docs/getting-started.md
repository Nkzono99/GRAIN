# はじめての計算

GRAIN をインストールし、例題を動かして出力を確かめるまでの手順です。

## 必要なもの

- Python 3.11 以上、Bash、Git
- Fortran コンパイラ（gfortran または Intel ifx）と C++ コンパイラ（g++）
- source から開発する場合は [fpm](https://fpm.fortran-lang.org/) 0.12 以上

初回のビルドでは toml-f v0.5.1 と接触帯電用の pcg-cpp-fortran-bind を Git から取得するため、ネットワーク接続が必要です。
KUDPC ではビルドも計算もログインノードではなく計算ノードで行います（[開発ガイド](development.md#kudpc-で実行する)）。

## インストール

### pip で入れる

Python の CLI `grain` と Fortran の実行ファイル `grain-sim` を同じ環境に入れます。

```bash
python3 -m venv .venv
INSTALL_PROFILE=generic .venv/bin/pip install \
  'grain-dem @ git+https://github.com/Nkzono99/GRAIN.git'
```

`INSTALL_PROFILE` はコンパイラと最適化の選択です。既定の `auto` は、読み込んだ Sys module か hostname から選びます。
KUDPC では `laurel`、`camphor`、`cinnamon`、`gardenia` を選べます（[環境別ビルド](../env/README.md)）。

PyPI の `grain` は別のライブラリです。このシミュレーターの配布名は `grain-dem`、import 名は `grain_dem` です。

### source から開発する

```bash
git clone https://github.com/Nkzono99/GRAIN.git
cd GRAIN
python3 -m venv .venv
.venv/bin/pip install -e '.[plot]'        # Fortran もビルドして .venv/bin/grain-sim に入れる
make install INSTALL_PROFILE=generic      # Fortran を変更した後の更新
```

extra は用途に応じて選びます。`plot`（`grain analyse --plot`）、`visualization`（動画と HTML）、`runops`。

## 最初の計算

例題の入力は source の `examples/` にあります（pip で入れた場合は clone して使います）。
以下は source のディレクトリで実行します。

```bash
.venv/bin/grain examples/free_fall.toml
```

2 粒子を月面重力で 0.01 s 落とし、`examples/particles.csv` に最終状態を書きます。
初期高さ 0.5 mm で静止していた粒子は、高さ 0.419 mm、鉛直速度 −0.0162 m/s になります（解析解と一致）。

出力の相対パスは入力 TOML のあるディレクトリが基準です。
`grain CONFIG.toml` は同じ環境の `grain-sim CONFIG.toml` を呼ぶだけなので、どちらを使っても同じです。

接触を含む小さな例もあります。どちらも `examples/particles.csv` と `examples/contacts.csv` を上書きします。

| 入力 | 内容 |
|---|---|
| [two_spheres.toml](../examples/two_spheres.toml) | 2 球の弾性正面衝突。最終速度が反転する |
| [periodic_floor.toml](../examples/periodic_floor.toml) | 周期境界をまたいだ接触と床の動作確認（静止した充填ではない） |

格子に並べた 288 球の上でグローサー付きの車輪を走らせる例は [examples/wheel.toml](../examples/wheel.toml) です
（[車輪で層を走らせる](guide/wheel.md)）。

## 堆積配置を作る

80 球を沈降させ、付着を有効にして静止させる例です（1 コアで約 8 分）。

```bash
mkdir -p work/lunar80
cp examples/lunar80.toml work/lunar80/grain.toml
.venv/bin/grain work/lunar80/grain.toml
cat work/lunar80/summary.json                       # status が converged なら静止
.venv/bin/grain analyse work/lunar80/particles.csv \
  --config work/lunar80/grain.toml --contacts work/lunar80/contacts.csv \
  --output work/lunar80/analysis --plot
```

出力先のディレクトリは事前に作ります。同名のファイルは上書きされます。
続きは [堆積配置を作る](guide/packing.md) と [解析と可視化](guide/analysis.md) を参照してください。

## コマンド

| コマンド | 内容 |
|---|---|
| `grain CONFIG.toml`（`grain run CONFIG.toml`） | 計算する。実行ファイルは `grain run CONFIG.toml --executable PATH` か `GRAIN_EXECUTABLE` で指定できる |
| `grain init CONFIG.toml` | 30 球の完全な入力の雛形を書く（既存ファイルは上書きしない） |
| `grain analyse PARTICLES --config CONFIG --output DIR` | 充填率と配位数（[解析と可視化](guide/analysis.md)） |
| `grain export-beach PARTICLES --config CONFIG --output OUT` | BEACH の形状・case を書く（[BEACH への受け渡し](guide/beach-export.md)） |
| `grain-sim CONFIG.toml` | Fortran の実行ファイルを直接使う |

## 旧名 PEM3D からの移行

GRAIN は 2026-11-10 に PEM3D から改名しました。入力スキーマ、物理モデル、CSV の列、checkpoint の内容は変わっていません。

| 旧 | 新 |
|---|---|
| コマンド `pem3d` | `grain` |
| 実行ファイル `pem3d-sim` | `grain-sim`（旧名の実行ファイルは作りません） |
| Python `import pem3d` | `import grain_dem` |
| 環境変数 `PEM3D_EXECUTABLE` | `GRAIN_EXECUTABLE` |
| runops adapter `pem3d` | `grain` |

旧名の `pem3d` コマンド、import、環境変数、runops adapter は互換のために残しています。
入力ファイルの名前は任意なので、`grain old/pem3d.toml` も動きます。
snapshot と checkpoint の識別子（`PEM3DSNP…`、`PEM3DCK…`）も互換のため旧名のままです。
