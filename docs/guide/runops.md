# runops で運用する

複数の seed や条件の計算を runops で管理する手順です。
GRAIN の Python パッケージは `runops.adapters` の entry point `grain` と、エージェント用の skill を同梱しています。
runops 本体に GRAIN 専用の変更は要りません。

## project を作る

runops 2.8 以上と Python 3.11 以上を使います。新しい作業ディレクトリで実行します。

```bash
runo init grain=/path/to/GRAIN      # GRAIN の checkout の絶対パス
runo doctor                         # entry point、実行ファイル、skill の展開を確認
```

`runo init` と `runo update` は次の skill を project に展開します。
エージェントに「GRAIN の 30 球ケースを作り、seed 42・73・109 で無振動と振動を比べて」のように依頼すると、これらを使います。

| skill | 内容 |
|---|---|
| `grain-case-design` | 条件の設計、TOML、対照実験、計算資源、再開 |
| `grain-output-analysis` | 静止判定の読み方、形状の比較、姿勢、BEACH 出力 |
| `grain-references` | 両者が参照する入出力と runops の説明 |

## 実行ファイルの指定

再現性のため、ネイティブの実行ファイルを source から作って hash を記録する `local_source` を勧めます。

```toml
[simulators.grain]
adapter = "grain"
package = "/path/to/GRAIN"
resolver_mode = "local_source"
source_repo = "/path/to/GRAIN"
build_command = "make install INSTALL_PROFILE=generic PREFIX=./install"
executable = "install/bin/grain-sim"
```

`runo build grain` でビルドします（KUDPC では計算ノードで）。runops は source、未コミットの差分、
build command ごとにキャッシュを分け、実行ファイルの hash を manifest に残します。
ビルド済みの実行ファイルを使う場合は `resolver_mode = "local_executable"`、
`executable = "/path/to/grain-sim"` とします。Python の launcher ではなく `grain-sim` 本体を指定してください。

KUDPC の site preset は MPI 用の module を読み込むので、`[site].modules` を実際の gfortran／ifx 環境に合わせます。
Slurm の対象の Sys module と partition も確認してください。
`INSTALL_PROFILE` は [環境別ビルド](../../env/README.md) を参照してください。

## case と run

```bash
runo case new packing30 --simulator grain
# cases/packing30/case.toml の資源と、grain.toml の条件を編集する
runo new packing30 --set deposition.seed=42 --label control --why '30 球の無振動対照'
runo new packing30 --set deposition.seed=42 --set vibration.amplitude.2=3.5e-6 \
  --label shaken --why '同じ seed の振動比較'
```

- `runo case new` は `grain init` と同じ 30 球の雛形を書きます。
- `--set` は配列の添字を含む dotted key で入力を書き換え、凍結した `input/grain.toml` を作ります。
  job が実行するのは常に `<grain-sim> input/grain.toml` です。
- case の `[job]` は `processes = 1` とします。粒子や接点の多い KUDPC 計算では `threads` と `cores` を同数にし、
  `pre_commands = ["export OMP_NUM_THREADS=4"]` のように実行時のスレッド数も指定します。
  30 球の例は SysB の 1 コアで 7〜9 分だったので、walltime は 15 分程度から始めます。
- 真球の MPI 計算では [MPI ビルド](mpi.md)で作った実行ファイルを runtime に指定し、`processes` にランク数を設定します。
  `pre_commands` に `"export GRAIN_MPI_RUN=1"` を加えます。`threads` と `cores` は 1 ランク当たりの指定です。

## 出力と成否

adapter は出力先を run の `work/` に揃えます（TOML には `../work/...` と書かれます）。

| パス | 内容 |
|---|---|
| `input/grain.toml` | 最終的な全設定 |
| `work/particles.csv`, `contacts.csv`, `summary.json`, `diagnostics.csv` | 最終状態と診断 |
| `work/checkpoint.bin` | 再開用 |
| `work/snapshots/snapshot-*.bin` | snapshot を設定したときだけ |
| `work/wheel.csv` | `[wheel]` があるときだけ |

出力名は adapter が管理し、出力間隔や物理条件は TOML で決めます。

| solver の `status` | runops での扱い |
|---|---|
| `converged`, `geometry_converged` | 指定した `kinetic_scope` と一致すれば成功 |
| `completed` | 明示配置で指定 step まで計算していれば成功 |
| `max_steps` | solver が exit 0 でも**失敗**（静止していないため） |

summary や最終の粒子 CSV が欠けても失敗です。`runo sync` の後に `runo status` で runops の判定を、
`work/summary.json` で solver の停止理由を確認します。
進捗は診断 CSV の通算 step から計算するので、静止による早期終了は予測に含まれません。

## 再開

```bash
runo new --from RUN_ID --continue --set run.steps=9000000 --why '同じ条件で静止まで延長'
```

checkpoint を新しい run の `input/restart.bin` にコピーし、元のパス・step・SHA-256 を `restart_source.json` に記録します。
元の run を移動・削除しても再開できます。`run.steps` は通算の上限で、checkpoint の step より大きくします。
球集合・level-set 剛体では、新しい run からも元と同じ形状ファイルを参照できるようにします。
物理条件・seed・`dt` を変えた再開は拒否します。

job の再実行（Slurm の requeue や、`runo retry` の後の再投入）で途中から続けるには、case の TOML に
`[checkpoint] resume = "auto"` を書きます。adapter は `checkpoint.file` を常に `../work/checkpoint.bin` にし、
job の前処理は `work/` を消さないので、再実行した job はその checkpoint から続けます。
`--continue` で作った run でも、自分の checkpoint ができた後は `input/restart.bin` よりそちらを優先します。

`runo tidy` の保持対象は最終状態、診断、checkpoint、ログです。
snapshot を使う解析や動画は、整理する前に作って保存してください。

## 旧名 `pem3d` の project

既存 project の `adapter = "pem3d"` も互換の entry point で動き、旧入力も読めます。
移行するときは package のインストール元とネイティブ実行ファイルを GRAIN の checkout に揃え、
`runo update --skills-only` と `runo doctor` で展開と解決を確認します。
