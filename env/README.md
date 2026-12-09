# 環境別ビルド

`build.sh` が Makefile と pip に共通のビルドの入口です。コンパイラと最適化は `INSTALL_PROFILE` で選び、
その設定をこのディレクトリの `<profile>.env` に置いています。

## プロファイル

| `INSTALL_PROFILE` | コンパイラ | release の追加フラグ |
|---|---|---|
| `auto`（既定） | 読み込んだ `Sys*` module、hostname の順に下から選ぶ。どれでもなければ `generic` | |
| `generic` | gfortran | なし（fpm 標準の release 設定）。CPU 固有の命令を使わない |
| `native` | gfortran | `-O3 -march=native -mtune=native` |
| `camphor`, `laurel`, `cinnamon` | PrgEnvIntel の ifx | `-O3 -xCORE-AVX2 -fp-model precise` |
| `gardenia` | PrgEnvIntel の ifx | `-O3 -mavx2 -fp-model precise` |

`auto` の対応は SysA → `camphor`、SysB／SysCL → `laurel`、SysC → `cinnamon`、SysG → `gardenia` です。

- プロファイルは Slurm の Sys module を切り替えません。先に実行先の Sys module を選んでください。
- fpm がコンパイラの OpenMP ランタイムをリンクします。スレッド数は `OMP_NUM_THREADS` で指定します。
  直接実行時の既定は 1 です。MPI はネイティブの `MPI=1` ビルドで有効にします。
- 浮動小数点の精度を変える fast-math は使いません。
- `native` と Intel の最適化ビルドは、実行するのと同じ種類の CPU でビルドします。
  wheel の platform tag は AVX2 などの命令セットまでは区別しません。
- 読み込みやコンパイルに失敗したら停止します。`generic` での自動の再試行はしません。

## 使い方

```bash
# source checkout での開発
make build INSTALL_PROFILE=laurel
make test INSTALL_PROFILE=generic                    # test の既定は debug
make test INSTALL_PROFILE=laurel PROFILE=release
make run INSTALL_PROFILE=laurel ARGS="-- examples/free_fall.toml"
make install INSTALL_PROFILE=laurel PREFIX="$PWD/.venv"
make pip-install INSTALL_PROFILE=laurel              # editable の Python とネイティブの実行ファイル
make test-python

# make を使わず同じ経路でビルドする
INSTALL_PROFILE=generic FPM_ACTION=build bash build.sh

# clone せずに Python CLI と grain-sim を入れる
INSTALL_PROFILE=laurel python -m pip install --no-cache-dir \
  'grain-dem @ git+https://github.com/Nkzono99/GRAIN.git'
```

pip は wheel の `bin` に `grain-sim` を入れ、`grain` CLI と同じ Python 環境にインストールします。
wheel は `py3-none-<platform>` で、CPython の ABI には依存しません。sdist や editable install でも同じビルドを行います。
editable install でも Fortran はインストール時にビルドされるので、Fortran を変更したら `make install PREFIX=...` で更新します。
実行時にはビルドに使ったコンパイラの共有ライブラリの環境（KUDPC では PrgEnvIntel）が必要です。
プロファイルを変えて pip で入れ直すときは `--force-reinstall --no-cache-dir` を付けます。

pip の隔離ビルドでは fpm も build dependency として入ります。直接ビルドする場合は fpm 0.12 以上を用意します。
初回は toml-f を Git から取得するのでネットワーク接続が必要です。KUDPC ではビルドを計算ノードで行います。

## 上書きできる変数

環境変数で指定します（Makefile では同名の引数でも可）。

| 変数 | 内容 |
|---|---|
| `FPM_FC` | コンパイラ。Modules が設定する `FC` ではなくプロファイルのコンパイラが既定 |
| `MPI` | `1` で [MPI ビルド](../docs/guide/mpi.md)。既定は `0` |
| `FFLAGS`, `LDFLAGS` | 追加のフラグ。`FPM_FFLAGS`, `FPM_LDFLAGS` がさらに優先 |
| `PROFILE`（`FPM_PROFILE`） | `release` か `debug`。`test` だけ既定が `debug`。debug ではプロファイルの最適化を加えない（明示した `FFLAGS` は使う） |
| `USE_MODULES` | `0` で module の操作を省く。事前にコンパイラの環境を用意する場合に使う |
| `MODULES_TO_LOAD` | 読み込む module（空白区切り、既定 `PrgEnvIntel`） |
| `GRAIN_CPU_FLAGS` | Intel プロファイルの CPU オプション |
| `FPM` | fpm コマンドのパス |
| `PREFIX` | ネイティブのインストール先（make では `.venv`、`build.sh` 単体では `~/.local`） |

fpm 自身の profile のフラグも適用されます。

## プロファイルを追加する

`env/<name>.env` を追加し、`GRAIN_DEFAULT_FC` と `FFLAGS` などを設定します。このファイルは Bash として読み込まれます。
共通の設定は `common.env`、Intel の共通設定は `intel.env` にあります。
