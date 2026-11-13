# runopsから使う

GRAINは `runops.adapters` の `grain` entry point と、ケース設計・出力解析の2つの
skillをPython packageに同梱します。runops本体への専用adapter追加は不要です。
GRAINのsource checkout、Git URL、またはそこから作ったwheelを使います。

## パラメータファイルで実行する

Fortran実行ファイルとPython packageを同じ仮想環境に入れます。KUDPCではビルド・計算を
計算ノード上で行ってください。

```bash
python3 -m venv .venv
.venv/bin/pip install -e '.[runops]'
.venv/bin/grain init work/packing30/grain.toml
# 上で作ったTOMLを編集する
.venv/bin/grain work/packing30/grain.toml
# Fortranを直接呼ぶ場合も同じ入力
.venv/bin/grain-sim work/packing30/grain.toml
```

`init` は既存ファイルを上書きしません。30球・固定半径35 µm・約3層・xy周期・月面重力の
[完全な雛形](../python/grain_dem/templates/packing30.toml)です。初期値は無振動対照で、
`vibration.amplitude = [0.0, 0.0, 3.5e-6]` とすれば比較実験の振動条件になります。
seed、半径分布、dt、step上限、静止判定、振動、出力、checkpoint再開をTOMLで指定します。
計算時の物理パラメータをCLIに分散させる必要はありません。

`grain` は同じPython環境の `bin/grain-sim` を探すので、仮想環境のactivateは不要です。
`GRAIN_EXECUTABLE` または互換の `run --executable` で明示した実行ファイルがあれば優先します。
`pip install`がFortranもビルドします。`INSTALL_PROFILE=laurel`等で環境を選べます。
設定・Git URLからのインストールは[環境別ビルド](../env/README.md)を参照してください。
Fortran変更後は`make install INSTALL_PROFILE=laurel PREFIX="$PWD/.venv"`で更新できます。

## projectの準備

runops 2.8以上で、新しい作業directoryから開始します。`/path/to/GRAIN` はこのcheckoutの
絶対パスに置き換えます。runopsのPythonもGRAINに合わせて3.11以上を使ってください。

```bash
runo init grain=/path/to/GRAIN
```

エージェントには「GRAINの30球ケースを作り、seed 42・73・109で無振動と振動を比較して」
と依頼できます。`runo init`/`runo update` が次をprojectへ展開します。

- `grain-case-design`: 条件の設計、TOML、対照実験、資源と再開。
- `grain-output-analysis`: 静止判定、形状の比較、姿勢、BEACH出力。
- `grain-references`: それぞれが使う入力・出力・runopsの説明。

再現性のため、`runops.toml` のsimulator設定はネイティブ実行ファイルを記録する
`local_source` を推奨します。

```toml
[simulators.grain]
adapter = "grain"
package = "/path/to/GRAIN"
resolver_mode = "local_source"
source_repo = "/path/to/GRAIN"
build_command = "make install INSTALL_PROFILE=generic PREFIX=./install"
executable = "install/bin/grain-sim"
```

`runo build grain` は計算ノードで実行します。runopsはsource、未コミット差分、build commandから
キャッシュを分け、実行ファイルhashをmanifestに残します。既存の実行ファイルを使う場合は
`resolver_mode="local_executable"` と `executable="/path/to/grain-sim"` にします。
Python launcherのhashだけを記録する構成より、ネイティブ本体を指定する構成が確実です。

KUDPCのsite presetにはMPI用moduleが入るため、`[site].modules` は実際のgfortran環境に合わせて
確認します。Slurm targetのSys moduleとpartitionも確認してください。GRAINは現在直列計算です。
caseの `[job]` は `processes=1, threads=1, cores=1`、検証済みpartitionを指定します。
30球の実測7～9分に対し、本計算のwalltimeは例えば15分から設定します。
実行時にも複数Slurm taskによる同じ出力の上書きを検出して停止します。

エージェントが内部で使う流れは次のとおりです。

```bash
runo doctor
runo case new packing30 --simulator grain
# cases/packing30/case.toml の資源と、grain.toml の条件を編集
runo new packing30 --set deposition.seed=42 --label control --why '30球の無振動対照'
runo new packing30 --set deposition.seed=42 --set vibration.amplitude.2=3.5e-6 --label shaken --why '同じseedの振動比較'
```

runopsの `--set` は凍結TOMLを生成する操作です。jobでの実際のコマンドは常に
`<grain-simのパス> input/grain.toml` です。生成したjobと入力を確認してから、依頼された範囲で投入します。

## 出力と再開

adapterは出力先を `work/particles.csv`, `contacts.csv`, `summary.json`, `diagnostics.csv`,
`checkpoint.bin`, `snapshots/snapshot-*.bin` に揃えます。TOMLには `../work/...` と記録されます。
出力名はadapterが管理し、出力間隔は入力で設定します。

堆積の `converged` と `geometry_converged` は指定したscopeと一致する場合に成功です。
`max_steps` はsolverがexit 0でもrunops上では失敗として扱い、未静止を完了としません。
明示配置の `completed` は指定step数の計算完了を意味します。summaryや最終粒子CSVが欠けても失敗です。
`runo sync` 後の `runo status` でrunopsの判定を確認し、`work/summary.json` の
`status` でsolverの停止理由を確認します。runops 2.9では `runo summarize` は廃止されています。
進捗は診断CSVの累積stepで、静止による早期終了は予測しません。

```bash
runo new --from RUN_ID --continue --set run.steps=9000000 --why '同じ物理条件で静止まで延長'
```

checkpointを `input/restart.bin` へコピーし、元パス・step・SHA256を記録します。
元runの移動や削除に依存しません。dt、材料、seed、振動条件などを変えた再開は拒否します。
`run.steps` は追加数ではなく通算上限です。すでに収束したcheckpointの延長では新たに振動しません。
runops tidyのkeep対象は最終状態、診断、checkpoint、ログです。snapshotを使う解析・動画は整理前に保存します。

## 検証記録（2026-11-10）

SysB・<queue>の計算ノードで、次の確認を行いました。

- releaseビルド、Python 28テスト、2 skillの検査、wheel/sdist生成: job 26709147。
- wheelのentry point・ライセンス文書、sdistのFortran source、activateなしの
  `grain <parameterfile>`: job 26709162、終了コード0。
- checkpointコピーの最終修正後、adapter/CLIの9テストと新しいwheelでのrunops実行・再開・
  状態同期: job 26709171、終了コード0。再開後の粒子CSVは連続実行とbyte単位で一致。

最終確認は `tssrun -p <queue> -t 0:03:00 --rsc p=1:t=1:c=1 bash work/runops-integration/final-check.sh`。
ログは `work/runops-integration/{verify,package-final,final-check}.log`、
結果は `work/runops-integration/final-project/verification.json` に保存しました。
この確認では小規模なtrajectoryを使い、30球の長時間比較は再実行していません。
再利用できる検証scriptは `tools/check_runops.py` で、実schedulerを呼ばず、呼出元の計算資源内で動きます。
