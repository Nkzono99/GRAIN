# PEM3DからGRAINへ

> 2026-11-10 の記録です。名称（PEM3D）、パス、テストの件数は記録時のままです。現在の仕様と手順は [文書の入口](../README.md) から辿ってください。

正式名称は **GRAIN — Granular Regolith Assembly and Interaction Numerics** です。

| 対象 | 新しい名前 |
|---|---|
| GitHub repository | `Nkzono99/GRAIN` |
| 通常の実行 | `grain grain.toml` |
| Fortran実行ファイル | `grain-sim grain.toml` |
| Python配布名 | `grain-dem` |
| Python import | `grain_dem` |
| runops adapter | `grain` |
| 同梱skill | `grain-case-design`, `grain-output-analysis` |

PyPIの [grain](https://pypi.org/project/grain/) は別のライブラリに使われているため、配布名とimport名を分けています。
`pip install grain` はこのシミュレーターをインストールする操作ではありません。
現在はこのsource checkoutから `pip install -e '.[runops]'` を使います。

## 入力と再開

入力スキーマ、物理モデル、CSV列とcheckpoint内容は変えていません。
パラメータファイルの名前は任意なので、`grain old/pem3d.toml` も動きます。
既存snapshot/checkpointの `PEM3DSNP...` / `PEM3DCK...` 識別子は互換性のため維持します。
過去の検証入力、実測ログ、provenanceと生成物も記録当時の名前で保存しています。

旧Python import `pem3d`、CLI `pem3d`、環境変数 `PEM3D_EXECUTABLE` は互換入口として残します。
新規コードでは `grain_dem` / `grain` / `GRAIN_EXECUTABLE` を使ってください。
可視化・解析ツールは `grain.toml` / `grain.log` を優先し、旧 `pem3d.toml` / `pem3d.log` も読みます。

## runops

新規projectは `runo init grain=/path/to/GRAIN` で作ります。詳細は [runops で運用する](../guide/runops.md)。
新しいrunの入力は `input/grain.toml` に保存されます。
既存projectの `adapter="pem3d"` も互換entry pointで解決でき、旧入力を読めます。
checkpoint再開では旧runを変更せず、新runへ状態をコピーします。
移行時はpackageのインストール元とネイティブ実行ファイルをGRAIN側へ揃え、
`runo update --skills-only` と `runo doctor` で展開と解決を確認してください。

## このworkspace

実体は `<work>/Github/GRAIN` に移動しました。
同じ親directoryの `PEM3D` は `GRAIN` への互換symlinkです。
既存IDE workspace、過去の絶対パス、実行記録を保つために残しています。
今後のworkspace登録にはGRAINのパスを使ってください。

## 検証（2026-11-10）

- GitHubは同じrepository IDのまま `Nkzono99/GRAIN` に改名し、originと説明文を更新しました。
- SysB/<queue>、job 26709460: debug/releaseのFortranテスト、CLI各34件、Python 31件が合格。
  旧PEM3Dの接触計算checkpointをGRAINで再開し、旧版の連続実行と粒子・接点CSVがbyte単位で一致しました。
  旧snapshotと、保存済み30球の407フレーム・姿勢データも読み込みました。
- job 26709498: wheelを別環境にインストールし、runopsのcase作成・skill展開・job実行・
  再開・状態同期、`grain` と旧 `pem3d` コマンド、両adapter entry pointが合格しました。
- ログと再開のhash記録は `work/rename-grain/`、runopsの結果は
  `work/rename-grain/wheel-project/verification.json` にあります。

検証は `tssrun -p <queue> -t 0:06:00 --rsc p=1:t=1:c=1 bash work/rename-grain/verify.sh` と
`tssrun -p <queue> -t 0:04:00 --rsc p=1:t=1:c=1 bash work/rename-grain/check-wheel.sh` で行いました。
