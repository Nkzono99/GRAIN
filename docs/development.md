# 開発ガイド

GRAIN のコードを変更する人向けの説明です。設計の背景は [設計と開発の経緯](design.md) にあります。

## リポジトリの構成

| パス | 内容 |
|---|---|
| `app/grain.f90` | `grain-sim` の引数処理、MPI の初期化と終了、実行するソルバーの選択 |
| `src/` | Fortran のモジュール（下表） |
| `python/grain_dem/` | Python の CLI、読み込み、解析、BEACH 出力、runops adapter、入力の雛形、エージェント用の skill |
| `python/pem3d/` | 旧名の import の互換層 |
| `test/*.f90` | `fpm test` の Fortran テスト |
| `test/python/` | Python のテスト |
| `tools/` | CLI のテスト、配布・runops の検査、LAMMPS 比較、受け入れ検査、可視化 |
| `examples/` | 入力例と BEACH のテンプレート |
| `env/` | 環境別ビルドの設定（[env/README.md](../env/README.md)） |
| `validation/` | 検証に使った入力と小さな出力の保存先 |
| `docs/` | 文書（[文書の構成](#文書)） |

| モジュール | 役割 |
|---|---|
| `grain_kinds`, `grain_vectors` | 実数の種別、ベクトルの補助 |
| `grain_config` | TOML の読み込みと検査 |
| `grain_sphere_simulator`, `grain_clump_simulator` | 球 DEM と剛体の初期化、時間ループ、出力の制御 |
| `grain_particles` | 粒子の状態量（allocatable な配列） |
| `grain_domain`, `grain_walls` | 周期箱、最小像、wrap、床 |
| `grain_levelset` | 実測形状の距離場、接触候補の探索、表面上の接点と力、車輪への反力 |
| `grain_wheel` | 車輪（リムとグローサー）の形、指定した運動と荷重による上下動、反力 |
| `grain_cells`, `grain_contacts` | セル法による接触探索と履歴の引き継ぎ |
| `grain_contact_types`, `grain_clump_contacts` | 接点と接点一覧（CSR）の型、クランプ内の付着力配分 |
| `grain_contact_law`, `grain_contact_force` | 接触力の計算式、接点ごとの評価と力・トルクの集計（MIT） |
| `grain_parallel`, `grain_mpi`, `grain_contact_exchange` | スレッド数、MPI 通信、ランク間の接触履歴の交換 |
| `grain_microslip`, `grain_adhesion` | MDR の弾性床、JKR |
| `grain_integrator`, `grain_orientation`, `grain_vibration` | 時間積分、姿勢の更新、箱の運動 |
| `grain_deposition` | 粒子の生成、乱数、静止判定 |
| `grain_tribocharging`, `tribocharging` | 接触帯電の接点処理と乱数、電荷移動の核（tribocharging-fortran の写し。直すときは元を直して写す） |
| `grain_electrostatics` | 打ち切り距離内のクーロン力と接点の局所電場 |
| `grain_io`, `grain_checkpoint` | 診断と結果の書き出し、snapshot、checkpoint と再開 |

`src/grain_config.f90` の入力キーと検査を変えたら、[入力ファイル](reference/input.md) も同時に直します。

Fortran のモジュールを直接呼ぶ低水準の API は暫定で、検証済みの粒子の並びと形状の配列を前提にします。
呼び出す側は初期化の後に位置を wrap し、最初の力を `update_forces(..., dt=0)` で準備します。
`step_dem` は各 drift の後に自分で wrap します。

## ビルド

`build.sh` が Makefile と pip の共通の入口です。コンパイラと最適化は `INSTALL_PROFILE` で選びます（[env/README.md](../env/README.md)）。

```bash
make build INSTALL_PROFILE=generic
make run INSTALL_PROFILE=generic ARGS="-- examples/free_fall.toml"
make install INSTALL_PROFILE=generic PREFIX="$PWD/.venv"   # .venv/bin/grain-sim を更新
```

粒子や接点の derived type を変えたら、compiler 別のビルドディレクトリ（`build/<compiler>_*`）を退避してから
再ビルドしてください。古いテストのオブジェクトが新しい型と混ざり、誤った結果になった例があります。

## テスト

```bash
make test INSTALL_PROFILE=generic                       # fpm test（既定は debug）
make test INSTALL_PROFILE=generic PROFILE=release
fpm run --runner "python3 tools/check_cli.py"           # 実行ファイルと CSV の契約
.venv/bin/pip install -e '.[runops]'                     # Python テストと runops の検査に必要
make install INSTALL_PROFILE=generic PREFIX="$PWD/.venv"
.venv/bin/python -m unittest discover -s test/python -v
.venv/bin/python tools/check_runops.py build/runops-check-$(date +%s) .venv/bin/grain-sim
```

- debug の追加の検査には `--flag "-Wall -Wextra -Wimplicit-interface -fcheck=all -fbacktrace"` を使います。
- `tools/check_cli.py` は Python の標準ライブラリだけで動き、一時ディレクトリで実際の実行ファイルを起動します。
- 計算ノードでの実測形状と車輪の検査には、[距離場の作成](guide/levelset-bodies.md#形状ファイルを作る)の後で
  `python tools/check_levelset.py .venv/bin/grain-sim work/apollo-levelset -v` を実行します。
  24 形状を 2 姿勢、3 種の接触位置で比べるには、同じ形状ファイルを使って
  `python validation/levelset-wheel/impacts.py work/apollo-levelset .venv/bin/grain-sim > work/impacts.csv`
  を実行します。`-j N` で 1 スレッドの計算を最大 N 個同時に走らせます。
  `--wheel-search-margin 0.05` は車輪の探索だけ、`--search-margin 0.05` は全体の探索の余白を変えます。
- Python のテストが使う実行ファイルは `GRAIN_TEST_EXECUTABLE` で指定できます。
- `tools/check_runops.py` は既存のディレクトリを使わないので、毎回新しい出力先を渡します。
- 配布の検査は `python -m build --outdir build/package-dist` の後に `python tools/check_packaging.py build/package-dist` です。
- LAMMPS との比較（V7、約 15 分）は通常のテストと分けて `tools/compare_lammps.py` で行います。

CI の内容は [.github/workflows/ci.yml](../.github/workflows/ci.yml)、各テストが確かめる物理は [検証](validation.md) にあります。

## KUDPC で実行する

ビルド、テスト、計算、描画はログインノードではなく計算ノードで行います。
ログインノードで hostname、`module list`、`spartition`、`qgroup` を確認して利用できるキューを選び、`tssrun` か batch で投入します。
これまでの検証は System B の `<queue>` で行いました。

```bash
module switch SysG/2022 SysB/2022
tssrun -p <queue> -t 0:15:00 --rsc p=1:t=2:c=2 bash -lc '
  cd /path/to/GRAIN &&
  export OMP_NUM_THREADS=2 &&
  fpm test --compiler gfortran --profile release &&
  fpm run --compiler gfortran --profile release --runner "python3 tools/check_cli.py" &&
  fpm install --compiler gfortran --profile release --prefix .venv &&
  .venv/bin/python -m unittest discover -s test/python -v
'
```

`--compiler` と `--profile` は 1 回の検証の中で揃えます（fpm はコンパイラと profile ごとに別のビルドを持ちます）。
Intel の profile（`laurel` など）は `make test INSTALL_PROFILE=laurel` のように Makefile 経由で使うと、
`PrgEnvIntel` の読み込みまで行います。

OpenMP だけを使う場合は `--rsc p=1:t=4:c=4` と `OMP_NUM_THREADS=4` のように指定します。
複数ランクを割り当てる場合は [MPI ビルド](guide/mpi.md)を使います。複数の seed は別の run として投入できます。

## 文書

文書は読み手の目的ごとに分けています。変更を書くときは、次の 1 か所に書いて他からはリンクします。

| 書くこと | 置き場所 |
|---|---|
| 何ができるか、インストール、文書の入口 | [README.md](../README.md) |
| 手順（どう使うか、どれを選ぶか） | `docs/getting-started.md`、`docs/guide/` |
| 仕様（キー、ファイル形式、式） | `docs/reference/` |
| 何をどこまで検証したか | [docs/validation.md](validation.md) |
| 日付つきの作業・検証の記録（job、コマンド、ログの場所） | `docs/records/YYYY-MM-DD-*.md` |
| 目的、設計判断、今後 | [docs/design.md](design.md) |
| ビルド環境 | [env/README.md](../env/README.md) |
| 式の導出と文献の議論 | `docs/manuscript/` |

- ガイドとリファレンスは現在の実装を書きます。テストの件数や job 番号のようにすぐ古くなる値は records に書きます。
- records は記録した時点の内容を残します。当時の名前（PEM3D）やパスもそのままにし、後から書き換えません。
- 制約や適用範囲は、それが効く場所に一度だけ書きます。
- 入出力・物理モデルを変えたら、対応するリファレンス、ガイド、`python/grain_dem/agent_context/` の skill と参照文書、
  原稿の対応表（[docs/manuscript/README.md](manuscript/README.md)）を確認します。

## リリース

`fpm.toml` と `pyproject.toml` の `version` を揃えて上げ、リリースの commit に `vX.Y.Z` の tag を付けます。

## ライセンス

GRAIN 独自のコードは MPL-2.0 です。各ファイルの先頭に `SPDX-License-Identifier: MPL-2.0` を書きます。
`src/grain_contact_law.f90` と `src/grain_contact_force.f90` は移植元の MIT と著作権表示を保っています。経緯は [NOTICE](../NOTICE) にあります。
