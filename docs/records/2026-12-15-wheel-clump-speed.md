# 車輪と実測形状の球集合の計算時間

基準は `feature/wheel-shapes` の f22fde7。[車輪と球集合の検証](2026-12-11-wheel-clumps.md) と同じ
Apollo 11 の 24 形状を使う。1 粒を 24 個の代理球で表す近似のまま、1 step の費用を下げる。

## 変更

- 剛体の姿勢と重心が変わるのは drift のとき。初期化、再開、粒子の追加、drift の後だけ代理球の位置、周期像、
  重心からの腕と小さい層の剛体対の候補表を更新する。速度と角速度は中点、予測、補正の各時点で計算する。
- 補正では剛体も車輪も動かないので、真球で使う `update_forces` の `reuse_geometry` を有効にする。
  予測で求めた接点、法線、腕、付着の配分を使い、補正後の速度で力と反力を評価する。
  粒子を追加したときや静止後に付着を有効にするときは、再探索する。
- 剛体ごとに代理球の位置、速度、力とトルクの集計を OpenMP で分担する。1 粒の代理球は同じスレッドが
  従来と同じ順に加算する。時間刻み、代理球数、形状データ、接触則、出力形式はそのまま。

## 検査方法

`make install INSTALL_PROFILE=generic PREFIX="$PWD/install"` で両版を作る。
`tools/check_clumps.py` に 1024 個のダンベルを使う検査を加えた。y 周期境界をまたぐ配置で、
床、回転するリム、一定付着を含む 10 step の出力と checkpoint を 1 と 4 スレッドで比較する。

性能測定は 4500 粒（代理球 108000 個）の堆積済みの帯で行う。x 10 mm、y 1.2 mm の周期箱、
半径 3 mm の車輪、グローサー 12 枚、荷重 1 mN、すべり率 0.2、dt = 1 µs。
旧版と変更版は同じ 1 ソケットを使い、OpenMP 32 スレッド、`OMP_PLACES=cores`、`OMP_PROC_BIND=close`。
100 step と 800 step の実行時間の差を 700 で割り、起動、入力、終端出力の固定費をおおむね除く。

## GRAND での結果

- scpu002、Xeon Gold 6548Y+、gfortran 11.4.1、fpm 0.12.0、`INSTALL_PROFILE=generic`。
  旧版のビルドは PBS 767325、変更版 21fed10 の検証は 767347。どちらも ec 1 ソケット。
- `make test INSTALL_PROFILE=generic PROFILE=release` と
  `fpm test --compiler gfortran --profile debug --flag "-Wall -Wextra -Wimplicit-interface -fcheck=all -fbacktrace"` が合格。
  `python3.11 tools/check_clumps.py install/bin/grain-sim -v` は 20 件、`python3.11 tools/check_cli.py install/bin/grain-sim` は 41 件合格。
  初回の 767332 では新しいテストの x 周期長が車輪直径と粒子半径 4 個の和に等しく、入力検査にかかった。
  一意な周期像を取れるようテストの長さを 64 から 66 に直した。
- 車輪を外した同じ帯に 84 nN の一定付着（clump_merge_ratio = 0.3）を加えた 12 step で、
  旧版 32 スレッドと変更版 1、32 スレッドの粒子、代理球、形状対応表、接点、要約、checkpoint の全バイトが一致した。

| 版 | 100 step (s) | 800 step (s) | 差分からの ms/step |
|---|---:|---:|---:|
| 基準 f22fde7 | 7.351 | 51.623 | 63.25 |
| 変更 21fed10 | 3.852 | 23.361 | 27.87 |

車輪ありで **2.27 倍**、1 step の時間は 55.9% 減った。100 step は基準→変更、800 step は変更→基準の順に各 1 回。
どちらの長さでも、上の 6 ファイルと wheel.csv の全バイトが両版で一致した。800 step で層を含めて 16165 接点。
計測区間の車輪出力 35 行のうち 8 行で車輪と層が接触し、同時接点は最大 1 個だった。
これは駆動開始直後、付着なしの準 2 次元の帯での単発比較。多数の車輪接点が続く走行、大規模な堆積、異なる代理球数、
CAD 表面を直接使う計算や level-set の速度比は測っていない。
