# 段階 0 の検証記録

以下は段階 0 時点の記録です。接触を追加した後の結果は
[段階 1 の検証](validation-stage1.md) を参照してください。

2026-11-09 に KUDPC System B の計算ノードで検証。
制御元は gardenia13（ログインノード）で、SysB に切り替えて実行した。
使用環境は GNU Fortran 8.5.0、fpm 0.12.0、toml-f v0.5.1
（`51a26158c6d52bbc59cb482bdd13f00d7fd032a3`）。

| 項目 | 合格基準 | 結果 |
|---|---|---|
| 初回 debug ビルド | 警告・コンパイルエラーなし | 合格、job `26673229`、xb0111 |
| `test_free_fall` | 1000 ステップ、月面重力・全軸重力・無重力で解析解と一致 | debug / release 合格 |
| `test_integrator` | 中実球の質量・慣性と全軸の一定力・一定トルクの応答 | debug / release 合格 |
| `test_config` | 既定値、SI 値、配列順、入力拒否、ファイル相対パス | debug / release 合格 |
| CLI 8 件 | 解析解、CSV 列、再現性、0 ステップ、help、入力・出力エラー、相対・絶対パス | debug / release 合格 |

自由落下は 2 粒子、`dt = 1e-5 s`、`t = 0.01 s`。
位置の絶対誤差は `1e-15 m` 以下、速度は `1e-13 m/s` 以下、
角速度は初期値と完全一致、機械的エネルギーの相対誤差は `2e-12` 以下を合格条件とする。
単なる終了確認ではなく、解析式 `x = x0 + v0 t + g t²/2`、`v = v0 + gt` と比較する。

本検証は段階 0 の自由落下だけを対象とする。PLAN.md の V1〜V9 は未検証。
GitHub Actions の workflow は追加済みだが、GitHub 側での実行結果はまだ無い。

## 実行コマンド

事前に `hostname -f`、`module list`、`spartition`、`qgroup` を確認した。
SysG / SysC では利用可能なキューが表示されず、SysB では `<queue>` が利用可能だった。
以下はその環境で実行したコマンドであり、今後もキューの利用可否を確認してから使う。

初回ビルド（終了コード 0）:

```bash
module switch SysG/2022 SysB/2022
tssrun -p <queue> -t 0:10:00 --rsc p=1:t=2:c=2 bash -lc '
  cd <work>/Github/PEM3D &&
  OMP_NUM_THREADS=2 fpm build --compiler gfortran --profile debug \
    --flag "-Wall -Wextra -Wimplicit-interface -fcheck=all -fbacktrace"
'
```

全検証（job `26673757`、xb0063、終了コード 0）:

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

ローカルの詳細ログは `build/verification/stage0.log` に保存した（Git 管理対象外）。

最後に、最大ステップ数でのループ終端の整数オーバーフローを避けるため、
CLI のループ変数を 64 bit に変更した。変更後に両 profile の CLI 8 件を再実行し、
全件合格した（job `26673771`、xb0236、終了コード 0）。コア・入力・Fortran テストは変更していない。

```bash
module switch SysG/2022 SysB/2022
tssrun -p <queue> -t 0:05:00 --rsc p=1:t=2:c=2 bash -lc '
  cd <work>/Github/PEM3D &&
  export OMP_NUM_THREADS=2 &&
  fpm run --compiler gfortran --profile debug \
    --flag "-Wall -Wextra -Wimplicit-interface -fcheck=all -fbacktrace" \
    --runner "python3 tools/check_cli.py" &&
  fpm run --compiler gfortran --profile release --runner "python3 tools/check_cli.py"
'
```

再確認のログは `build/verification/stage0-cli-final.log` に保存した。
