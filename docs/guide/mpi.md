# MPI で真球の計算を実行する

MPI は一つの真球 DEM 計算の接触探索を複数ランクで分担します。各ランクは同じ粒子状態と接触履歴を持ち、粒子番号の連続範囲を調べます。受理した接触ペアの粒子番号だけを `MPI_Allgatherv` で交換し、各ランクで最小周期像・接触幾何・履歴を組み立てます。接触順序は 1 ランクの計算とそろえます。

ランク 0 が CSV・JSON・スナップショット・チェックポイントを書きます。同じ MPI ビルドでランク数を変えて再開できます。入力と再開元は全ランクが同じ共有パスで読みます。

粒子と接触履歴を各ランクに複製するので、ランクを増やしても収容できる粒子数は増えません。力、接触帯電、時間積分は各ランクで計算し、OpenMP を併用できます。接点が多いケースでは全ランクでの再構築と通信の費用が増えます。球集合と level-set の剛体は 1 ランクで実行します。

## ビルドと起動

`MPI=1` はネイティブビルドで指定します。例えば KUDPC SysB では次のように別のインストール先に作ります。

```bash
make install INSTALL_PROFILE=laurel MPI=1 PREFIX="$PWD/.mpi"
```

`laurel` は `mpiifx`、`generic` は `mpifort` を選びます。別の MPI ラッパーを使う場合は `FPM_FC` で指定します。ビルドと実行では同じ MPI 環境を使います。一般的な MPI 環境では `mpiexec -n 4 .mpi/bin/grain-sim grain.toml` で起動できます。

KUDPC のバッチジョブでは例えば `--rsc p=4:t=2:c=2` を要求し、次のように起動します。

```bash
export OMP_NUM_THREADS=2
export OMP_PLACES=cores
export OMP_PROC_BIND=close
srun .mpi/bin/grain-sim grain.toml
```

性能を比較するときは同じ入力で 1 ランクと複数ランクを試します。接触探索以外の処理が支配的なら、1 ランクで OpenMP スレッド数を調整する方法も使えます。

ローカルの MPI 環境では `python3 tools/check_mpi.py .mpi/bin/grain-sim` で、出力の一致とランク数を変えた再開を確認できます。
