# 粒子の姿勢の検証（2026-11-10）

姿勢の積分・保存・再開と、回転を表示する可視化を追加したときの検証記録です。
名称（PEM3D）、パス、テストの件数は記録時のままです。
姿勢の規約は [物理モデル](../reference/models.md#姿勢)、保存形式は [出力ファイル](../reference/output.md) を参照してください。

Fortranでは世界座標系での回転の合成順、一定トルクでの中間角速度、一定角速度の多回転、
極小角速度、単位長の維持、雨降りの追加時の姿勢保持を検証します。
CLIでは初期姿勢、CSV/snapshot の一致、姿勢・MDR・転がり履歴を含む途中再開の完全一致、
checksum が正しくても不正な姿勢を含む checkpoint の拒否を検証します。
Pythonでは新旧 CSV、両 endian の snapshot v1/v2、回転規約、姿勢の欠落・不一致を検査します。

debug / release とも Fortran 7本・CLI 31件、Python 18件が合格しました。
KUDPC の `gardenia13`（ログインノード）でホストと Modules を確認し、
`SysB/2022` の `spartition` / `qgroup` で利用可能な `<queue>` を確認しました。
実行は計算ノードです。gfortran 8.5.0、fpm 0.12.0、Python 3.12 を使用しました。

| 検証 | Slurm job | ログ | 終了コード |
|---|---:|---|---:|
| debug、Fortran 7本・CLI 30件・Python 15件 | 26707151 | `build/verification/orientation-debug.log` | 0 |
| 最終版のdebug CLI 31件 | 26707886 | `build/verification/orientation-debug-cli.log` | 0 |
| release、Fortran 7本・CLI 31件・Python 18件、80球再計算・描画 | 26707543 | `build/verification/orientation-release.log` | 0 |
| 新旧データの描画 smoke | 26708141 | `build/verification/orientation-render-smoke.log` | 0 |
| 新旧 HTML の時刻操作・回転座標・目印 | 26708301 | `build/verification/orientation-html.log` | 0 |
| MP4 / GIF の全フレーム読戻し | 26708313 | `build/verification/orientation-artifacts.log` | 0 |

最初のdebug検証後に、破損姿勢の拒否・可視化・旧形式との比較のテストを追加しました。
release の検証と80球の再実行・描画は job 26707543、
`build/verification/orientation-release.log` に記録しました。
描画smoke・HTML・動画読戻しも `tssrun -p <queue> -t 0:03:00 --rsc p=1:t=2:c=2`
で計算ノード上に実行し、各ログに完全な投入コマンドを保存しています。

計算ノードでの検証・再実行は次のコマンドです。debugは `--profile debug` と
`--flag "-Wall -Wextra -Wimplicit-interface -fcheck=all -fbacktrace"` を付け、
`tssrun -t 0:15:00`、最後のCLI追加確認は `-t 0:03:00` で実行しました。
粒子型の変更に伴い、コンパイラ生成物を退避してから再構築しました。

```bash
module switch SysG/2022 SysB/2022
tssrun -p <queue> -t 0:20:00 --rsc p=1:t=2:c=2 bash -lc '
  cd <work>/Github/GRAIN &&
  export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 &&
  fpm test --compiler gfortran --profile release &&
  fpm run --compiler gfortran --profile release --runner "python3 tools/check_cli.py" &&
  .venv/bin/python -m unittest discover -s test/python -v &&
  fpm install --compiler gfortran --profile release --prefix .venv &&
  .venv/bin/python tools/replay_for_visualization.py validation/stage4/lunar80 work/lunar80-orientation-run \
    --executable .venv/bin/grain-sim --snapshot-interval 5000 &&
  .venv/bin/python tools/visualize_packing.py work/lunar80-orientation-run work/lunar80-orientation-visualization
'
```

実際の投入はこのpayloadとsnapshot比較をまとめた
`bash build/verification/orientation-release.sh` を上記 `tssrun` で起動しました。
再実行時は既存結果を保存するため、出力ディレクトリを新しい名前に変更してください。
80球の物理条件は [80 球の可視化の記録](2026-11-10-lunar80-visualization.md) と同じです。

今回の再計算では、0.5 ms 間隔の333 snapshotすべてで、旧計算の ID・半径・位置・速度・角速度と
数値配列が完全一致しました。最終 CSV も正本に存在する11列が文字列単位で一致し、
`contacts.csv`、`summary.json`、`diagnostics.csv` はbyte完全一致です。
新しい4列を加えたため `particles.csv` 全体のbyte一致はfalseですが、既存の状態量は変わっていません。

| 項目 | 結果 |
|---|---|
| 収束時刻 | 0.1666 s、1,666,000 step |
| 記録した snapshot | 333個、各9,316 byte |
| 初期・最終を含む描画フレーム | 335 |
| 回転を記録した粒子 | 80 / 80 |
| `max(abs(sum(q*q)-1))` | `4.440892098500626e-16`（全snapshot・全粒子） |
| 再計算の実時間 | 461.18 s |
| MP4 | 1200×720、25 fps、385フレーム、15.4 s、全フレーム読戻し成功 |
| GIF | 800×480、193フレーム、15.44 s、全フレーム読戻し成功 |

再計算の記録は `work/lunar80-orientation-run/replay-verification.json` と
`orientation-verification.json` にあります。元の検証配置と旧動画は保持しています。

新しい図・動画は `work/lunar80-orientation-visualization/` に保存しました。

- 操作できる3D HTML: `work/lunar80-orientation-visualization/packing-interactive.html`
- 回転を表示する MP4: `work/lunar80-orientation-visualization/settling.mp4`
- GIF: `work/lunar80-orientation-visualization/settling.gif`
- 最終配置の図: `work/lunar80-orientation-visualization/packing-3d.png`

`work/` と `build/verification/` は Git の管理対象外です。
HTMLの座標変換・目印・時刻操作は Node で確認しました。
計算ノードに対応ブラウザがないため、ブラウザでの WebGL 描画そのものは未確認です。
