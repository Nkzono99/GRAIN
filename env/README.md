# 環境別ビルド

`build.sh` が開発用Makefileとpipの共通入口です。Bash、Git、Fortranコンパイラが必要です。
pipの隔離ビルドではfpmをbuild dependencyとして導入します。直接ビルドする場合はfpm 0.12以上も用意します。
初回はtoml-fをGitから取得するためネットワーク接続が必要です。

| `INSTALL_PROFILE` | コンパイラ / release時の設定 |
| --- | --- |
| `auto`（既定） | loaded `Sys*` module、hostnameの順で判定。それ以外は`generic` |
| `generic` | gfortran、fpm標準のrelease設定。CPU固有命令を指定しない |
| `native` | gfortran、`-O3 -march=native -mtune=native` |
| `camphor`, `laurel`, `cinnamon` | PrgEnvIntel / ifx、`-O3 -xCORE-AVX2 -fp-model precise` |
| `gardenia` | PrgEnvIntel / ifx、`-O3 -mavx2 -fp-model precise` |

SysA→camphor、SysB/SysCL→laurel、SysC→cinnamon、SysG→gardeniaです。
プロファイルはSlurmのSys moduleを切り替えません。先に実行先のSys moduleを選んでください。
GRAINは直列CPUプログラムなのでMPI、OpenMP、GPUライブラリは不要です。
KUDPCでは計算ノード上でビルド・テスト・pip installを実行します。
`native`は実行先と同じCPUでビルドしてください。
最適化wheelは対象CPU用です。wheelのplatform tagはAVX2等の命令セットまでは区別しません。

```bash
# source checkoutでの開発
make build INSTALL_PROFILE=laurel
make test INSTALL_PROFILE=generic             # 既定はdebug
make test INSTALL_PROFILE=laurel PROFILE=release
make run INSTALL_PROFILE=laurel ARGS="-- examples/free_fall.toml"
make install INSTALL_PROFILE=laurel PREFIX="$PWD/.venv"
make pip-install INSTALL_PROFILE=laurel       # editable Python + native runner
make test-python

# makeを使わず同じ経路でビルド
INSTALL_PROFILE=generic FPM_ACTION=build bash build.sh

# clone操作なしでPython CLIとgrain-simを同時にインストール
INSTALL_PROFILE=laurel python -m pip install --no-cache-dir \
  'grain-dem @ git+https://github.com/Nkzono99/GRAIN.git'
```

pipはwheelの`bin`にネイティブの`grain-sim`を入れ、`grain`/`pem3d` CLIと同じPython環境へ
インストールします。wheelは`py3-none-<platform>`で、CPythonのABIには依存しません。
sdistからのインストールでも同じビルドを行います。editable installでもFortranは
インストール時にビルドされるため、Fortran変更後は`make install PREFIX=...`で更新してください。
実行時にはビルドで使用したコンパイラの共有ライブラリ環境（KUDPCではPrgEnvIntel）が必要です。

環境変数（Makefileでは同名の引数も可）で上書きできます。

- `FPM_FC`: コンパイラの上書き。Modulesが設定する`FC`には依存せず、プロファイルのコンパイラを使います。
- `FFLAGS`, `LDFLAGS`: 追加フラグ。`FPM_FFLAGS`, `FPM_LDFLAGS`がさらに優先。
- `FPM_PROFILE`または`PROFILE`: `release` / `debug`。`test`だけ既定が`debug`、他は`release`。
  debug時は環境別のrelease最適化を加えません。明示した`FFLAGS`はdebugでも使用します。
- `USE_MODULES=0`: module操作を省略。事前にコンパイラ環境を用意する場合に使います。
- `MODULES_TO_LOAD`: KUDPCでロードするmodule名（空白区切り、既定`PrgEnvIntel`）。
- `GRAIN_CPU_FLAGS`: IntelプロファイルのCPUオプション。
- `FPM`: fpmコマンドのパス。`PREFIX`: native install先（makeでは`.venv`、build.sh単体では`~/.local`）。

fpm自身のprofileフラグも適用されます。浮動小数点演算の精度を変えるfast-mathは既定に含めません。
プロファイルの読み込みやコンパイルに失敗した場合は停止し、genericへの自動再試行はしません。
プロファイルを変えてpipで再インストールするときは`--force-reinstall --no-cache-dir`を指定します。
独自環境は`env/<name>.env`を追加し、`GRAIN_DEFAULT_FC`/`FFLAGS`等を設定してください（Bashとして実行されます）。
