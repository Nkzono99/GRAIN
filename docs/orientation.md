# 粒子の姿勢と保存

PEM3D の内部接触形状は、中心座標と半径で表す解析的な真球です。
メッシュの三角形を使って粒子同士の衝突を判定するモデルではありません。
表示用メッシュは可視化時に作り、BEACH には球・床の形状定義を渡して表面パネルを生成します。

粒子の姿勢は角速度から毎ステップ積分し、中心座標とは別に保存します。
均質な真球では姿勢が変わっても外形・慣性・接触力は変わりませんが、
表面の目印を追跡したり、回転を可視化したりするために保持します。

## 規約と初期値

- 成分順は **`[qw,qx,qy,qz]`**。スカラー成分が先です。
- 単位クォータニオンによる、粒子に固定した座標系から空間座標系への能動回転です。
- 粒子座標系の原点は球の中心（重心）です。
- 角速度 `[wx,wy,wz]` は空間座標系で、単位は rad/s です。
- 既定の姿勢は `[1,0,0,0]`。生成・雨降りで追加する粒子もこの姿勢から始めます。
- `q` と `-q` は同じ向きです。時間変化を連続に記録するため、`qw>=0` の強制はしません。

明示配置では `[particles]` に、位置と同じ行数の `orientations` を指定できます。
例えば z 軸まわりに +90° 回した1粒子の初期姿勢は次のとおりです。

```toml
[particles]
radius = 35e-6
density = 3000
positions = [[0,0,0.001]]
angular_velocities = [[0,0,10]]
orientations = [[0.7071067811865476,0,0,0.7071067811865476]]
```

入力のノルム二乗は1からの誤差 `1e-10` 以下を要求し、丸め誤差だけを正規化します。
0、非単位、NaN、Inf のクォータニオンは拒否します。
`[deposition]` と明示配列の併用はできません。

中間時刻の角速度から回転増分を作り、drift 中に一度だけ積分・単位化します。
詳しい式は [numerics.md](numerics.md#時間積分) にあります。
並進・角速度・接触履歴へのフィードバックは追加していません。

## 保存形式と旧データ

| 出力 | 姿勢の保存 |
|---|---|
| `particles.csv` | 末尾に `qw,qx,qy,qz` の4列 |
| snapshot v2 (`PEM3DSNP0002`) | 角速度配列の後に float64 の `(4,n)` 配列 |
| checkpoint v4 (`PEM3DCK0004`) | 接触履歴等と一緒に保存し、再開時にそのまま復元 |
| Python `Packing.orientation` | 粒子を行とする `(n,4)` 配列 |

snapshot の増分は **1粒子・1時刻あたり32 byte** です。
80粒子では1ファイルが6,756 byteから9,316 byteになります。
表面メッシュを毎時刻保存する必要はありません。
中心・速度・角速度・姿勢は全て同じ整数時刻の状態です。
配列の順序や endian marker は [inputs.md](inputs.md#診断snapshotcheckpoint) を参照してください。

旧 CSV / snapshot v1 は引き続き読めますが、`orientation=None` とします。
現在の角速度だけでは過去の回転履歴を復元できないため、未記録の姿勢を単位姿勢で代用しません。
旧 checkpoint v3 も姿勢を含まないので、現行版での再開は明示的に拒否します。
姿勢付きの時系列が必要な場合は初期入力から再実行してください。

可視化は新形式の姿勢を使って球のメッシュと表面の目印を回します。
白い印が粒子座標系の +z、暗い印が +x です。
HTMLでは描画のちらつき回避のため目印だけを半径の0.1%外側に重ねます。
DEMの粒径や統計値は変えません。旧形式では目印を付けず、姿勢未記録と表示します。
新旧形式のフレームを混在させた姿勢アニメーションは拒否します。
現在の BEACH 出力は中心・半径から球を生成するため、パネルの並びや表面の目印を
この姿勢へ追従させる出力ではありません。粒子の姿勢は PEM3D の CSV / snapshot に残します。

## 他の形状への適用範囲

この姿勢規約は、楕円体・多面体・粒子に固定したメッシュにもそのまま使えます。
将来の形状対応では、粒子座標系の形状を一度保存し、各時刻の中心 `x` と姿勢 `q` を保存すれば、
表面の点を `x_world = x + R(q) x_body` で再構成できます。
形状参照 ID や非球形の形状入力は、まだ公開スキーマに追加していません。

**現在の計算対象は真球です。** 非球形の接触点・接触法線の探索、異方的な慣性テンソル、
それに対応する回転運動方程式は別途実装が必要です。
姿勢保存の追加だけで非球形DEMが実装されたことにはなりません。

## 検証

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
  cd <work>/Github/PEM3D &&
  export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 &&
  fpm test --compiler gfortran --profile release &&
  fpm run --compiler gfortran --profile release --runner "python3 tools/check_cli.py" &&
  .venv/bin/python -m unittest discover -s test/python -v &&
  fpm install --compiler gfortran --profile release --prefix .venv &&
  .venv/bin/python tools/replay_for_visualization.py validation/stage4/lunar80 work/lunar80-orientation-run \
    --executable .venv/bin/pem3d-sim --snapshot-interval 5000 &&
  .venv/bin/python tools/visualize_packing.py work/lunar80-orientation-run work/lunar80-orientation-visualization
'
```

実際の投入はこのpayloadとsnapshot比較をまとめた
`bash build/verification/orientation-release.sh` を上記 `tssrun` で起動しました。
再実行時は既存結果を保存するため、出力ディレクトリを新しい名前に変更してください。
80球の物理条件は [lunar80-visualization.md](lunar80-visualization.md) と同じです。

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

- [操作できる3D HTML](../work/lunar80-orientation-visualization/packing-interactive.html)
- [回転を表示する MP4](../work/lunar80-orientation-visualization/settling.mp4)
- [GIF](../work/lunar80-orientation-visualization/settling.gif)
- [最終配置の図](../work/lunar80-orientation-visualization/packing-3d.png)

`work/` と `build/verification/` は Git の管理対象外です。
HTMLの座標変換・目印・時刻操作は Node で確認しました。
計算ノードに対応ブラウザがないため、ブラウザでの WebGL 描画そのものは未確認です。
