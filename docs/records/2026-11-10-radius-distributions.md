# 半径分布の検証（2026-11-10）

> 2026-11-10 の記録です。名称（PEM3D）、パス、テストの件数は記録時のままです。現在の仕様と手順は [文書の入口](../README.md) から辿ってください。

正規分布、対数一様分布、粒子数ヒストグラムと、上下限への `clip` を追加した。
既存の `fixed`、`uniform`、`lognormal` と既定の `truncate` を維持している。
設定の定義は [半径分布](../guide/radius-distributions.md) を参照。

## 条件と結果

`tools/check_cli.py` が実際の Fortran 実行ファイルを起動し、CSV の半径を検査する。
分布形状の比較は原則 4096 粒子、seed 42、積分なしで行い、解析的な累積確率と
複数点で比較する。累積確率と境界上の度数の絶対許容差は 0.025。

| 検査 | 結果 |
|---|---|
| 一様・対数一様の累積確率と上下限 | 合格。両分布では clip/truncate の生成結果も一致 |
| 正規の clip/truncate | 合格。境界への集積、非対称の切り詰め、広い・狭い範囲を検査 |
| 対数正規の clip と既存の truncate | 合格。対数上の累積確率／平均・標準偏差、境界への集積を検査 |
| 不等幅ヒストグラム | 合格。区間度数と密度高さを区別し、区間途中の切り詰めと境界への集積を検査 |
| 重み 0、非常に大きい度数、範囲外に支配的な度数 | 合格。正規化後に残る区間を正しく抽出 |
| 非常に大きい標準偏差と狭い上下限、範囲外の平均・中央値の clip | 合格。有限・範囲内の半径を制限時間内に生成 |
| 不正な型・値・配列長・順序、専用パラメータの誤用 | 合格。計算・出力前に非ゼロで終了 |
| 全 5 種の可変半径分布 × 両境界モードの rain | 合格。seed 再現性と、途中再開／連続実行の CSV の byte 一致 |
| 境界モード・ヒストグラム重みを変更した再開 | 合格。checkpoint の不一致として拒否 |
| 同梱の分布サンプリング用 TOML 2 本 | 合格。各 4096 粒子が 20–60 µm に収まる |

debug / release とも Fortran 7 本、CLI 28 件が合格し、Python の解析・BEACH 出力 9 件も合格した。
ログは [validation/radius-distributions/](../../validation/radius-distributions/) に保存した。
これは半径生成と既存機能の回帰検証であり、実測への分布の当てはめや、多分散配置の
充填率・静止までの検証は含まない。

## 実行環境とコマンド

KUDPC の `gardenia13` で host と Modules、`spartition`、`qgroup` を確認し、
`SysG/2022` から `SysB/2022` に切り替え、`<queue>` の計算ノードで実行した。
新しい型定義を反映するため、最初に compiler の build ディレクトリを退避して再ビルドした。
gfortran 8.5.0、fpm 0.12.0 を使用。

最終コードの debug Fortran は job **26698584** で合格した。
その後の CLI には、境界モード変更の拒否メッセージを限定しすぎたテスト側の失敗があった。
拒否自体は動作しており、checkpoint エラーとして検査するよう修正した。
job **26698592** で debug CLI、release Fortran/CLI、Python が全て合格、終了コードは 0。
同 job で `.venv/bin/pem3d-sim` を release ビルドに更新した。

job 26698584 は `-t 0:15:00`、26698592 は `-t 0:10:00`、
いずれも `--rsc p=1:t=2:c=2` と `OMP_NUM_THREADS=2` を指定した。
後者の実行コマンドは以下のとおり。

```bash
module switch SysG/2022 SysB/2022
tssrun -p <queue> -t 0:10:00 --rsc p=1:t=2:c=2 bash -lc '
  cd <work>/Github/PEM3D &&
  export OMP_NUM_THREADS=2 &&
  fpm run --compiler gfortran --profile debug \
    --flag "-Wall -Wextra -Wimplicit-interface -fcheck=all -fbacktrace" \
    --runner "python3 tools/check_cli.py" > build/verification/radii-cli-debug.log 2>&1 &&
  fpm test --compiler gfortran --profile release > build/verification/radii-unit-release.log 2>&1 &&
  fpm run --compiler gfortran --profile release --runner "python3 tools/check_cli.py" \
    > build/verification/radii-cli-release.log 2>&1 &&
  .venv/bin/python -m unittest discover -s test/python -v > build/verification/radii-python.log 2>&1 &&
  fpm install --compiler gfortran --profile release --prefix .venv > build/verification/radii-install.log 2>&1
'
```

debug の Fortran 単体検証コマンド（job 26698584 の payload 内）は次のとおり。

```bash
fpm test --compiler gfortran --profile debug \
  --flag "-Wall -Wextra -Wimplicit-interface -fcheck=all -fbacktrace" \
  > build/verification/radii-unit-debug.log 2>&1
```
