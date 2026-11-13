# GRAIN

**Granular Regolith Assembly and Interaction Numerics**（旧称PEM3D）。

球形粒子を 3 次元 DEM で堆積させ、BEACH の帯電計算へ不規則配置を渡すための
シミュレーターです。開発範囲と物理モデルは [PLAN.md](PLAN.md) にまとめています。

Hertz／線形接触、Coulomb 摩擦、EPSD 転がり抵抗、一定引き剥がし力／JKR 付着、
床、x/y 周期境界を持ちます。雨降り、一括沈降、沈降後の付着有効化から配置を生成し、
粒子・接点 CSV、途中の binary snapshot、再開用 checkpoint を出力します。
内部形状は中心と半径で表す真球です。姿勢も単位クォータニオンで積分・保存し、
再開時に復元します。保存規約・初期姿勢の指定は [粒子の姿勢](docs/orientation.md) を参照してください。
Python 層で高さ別の充填率・配位数と 3D 図を作り、BEACH の球・床メッシュへ変換できます。
段階 4 まで実装・検証済みです。内部充填率 0.493 の 80 球配置と、BEACH の検査を通した
94,560 panel の case を [validation/stage4/lunar80/](validation/stage4/lunar80/) に保存しています。
各段階の完了基準と範囲は [PLAN.md](PLAN.md)、数値・許容誤差は
[検証記録](docs/validation-stage4.md) を参照してください。

## ビルドと実行

コマンドは `grain`、Fortran実行ファイルは `grain-sim`、Python配布名は `grain-dem`、
import名は `grain_dem` です。旧名・保存データとの互換性は [改名と移行](docs/rename-grain.md) を参照してください。

Python 3.11以降、Bash、Git、Fortranコンパイラ（gfortranまたはIntel ifx）が必要です。
pipでPython CLIとFortran実行ファイルをまとめてビルド・インストールできます。
以下はローカル計算機または計算ノード上で実行します。

```bash
INSTALL_PROFILE=generic python -m pip install \
  'grain-dem @ git+https://github.com/Nkzono99/GRAIN.git'
# KUDPCの例: INSTALL_PROFILE=laurel（camphor/cinnamon/gardeniaも選択可）
```

`INSTALL_PROFILE=auto`が既定で、loaded Sys moduleまたはhostnameから環境を選びます。
`env/`でコンパイラと最適化を管理します。設定・上書き・CPU互換性は
[環境別ビルド](env/README.md)を参照してください。pipの隔離ビルドではfpmも導入されます。

source checkoutでの開発には[fpm](https://fpm.fortran-lang.org/) 0.12以上を用意します。
初回ビルドではtoml-f v0.5.1を取得します。

```bash
make build INSTALL_PROFILE=generic
make run INSTALL_PROFILE=generic ARGS="-- examples/free_fall.toml"
```

通常の実行形式は **`grain CONFIG.toml`**、Fortran単体なら **`grain-sim CONFIG.toml`** です。
物理条件・振動・停止条件・再開・出力はすべてTOMLで設定します。
例では 2 粒子を月面重力下で 0.01 s 積分し、
`examples/particles.csv` に書き出します。初期高さ 0.5 mm、初速度 0 の粒子は、
最終高さ 0.419 mm、鉛直速度 −0.0162 m/s になります。

接触を使う例も用意しています。

```bash
fpm run --profile release -- examples/two_spheres.toml
fpm run --profile release -- examples/periodic_floor.toml
```

前者は 2 球の弾性正面衝突、後者は周期境界越しの粒子接触と床の小規模な動作例です。
後者は静止した充填ではありません。両例とも `examples/particles.csv` と
`examples/contacts.csv` を上書きします。

全て SI 単位です。入力と CSV 列の定義は [docs/inputs.md](docs/inputs.md)、
積分の定義は [docs/numerics.md](docs/numerics.md) を参照してください。
出力の相対パスは TOML ファイルのディレクトリを基準にします。
親ディレクトリは事前に作成し、同名の出力ファイルは再実行時に上書きされます。

## 堆積と BEACH への出力

Python 3.11 以降と NumPy が必要です。描画には matplotlib を追加します。
pipでFortran実行ファイルとPython CLIを同じ環境へインストールします。

```bash
python3 -m venv .venv
.venv/bin/pip install -e '.[plot]'
mkdir -p work/lunar80
cp examples/lunar80.toml work/lunar80/grain.toml
.venv/bin/grain work/lunar80/grain.toml
.venv/bin/grain analyse work/lunar80/particles.csv \
  --config work/lunar80/grain.toml --contacts work/lunar80/contacts.csv \
  --output work/lunar80/analysis --plot
.venv/bin/grain export-beach work/lunar80/particles.csv \
  --config work/lunar80/grain.toml --contacts work/lunar80/contacts.csv \
  --template examples/beach-regolith3-template.toml --output work/lunar80/beach.toml
```

`summary.json` の `status="converged"` は、全粒子の投入後、運動エネルギー・残留力・
最大食い込みの条件を指定回数連続で満たしたことを表します。`max_steps` は未収束です。
真球の形状の静止を目的に `deposition.kinetic_scope="translation"` を指定した場合は、
回転を保存したまま並進エネルギーを判定し、`status="geometry_converged"` と区別して出力します。
同梱の堆積例は、予備沈降後に付着を有効化し、最終静止を厳しい閾値で別に判定します。
テンプレートなしの `export-beach` は形状断片を出力します。テンプレートを指定すると
プラズマ条件を引き継いだ完全な case を出力します。実行前に `beachx lint beach.toml` を通します。
堆積条件・再開は [docs/deposition.md](docs/deposition.md)、BEACH 接続は
[docs/beach-export.md](docs/beach-export.md) を参照してください。

半径分布は固定、一様、正規、対数正規、対数一様、任意のヒストグラムに対応します。
最小・最大半径を指定し、`bounds_mode="clip"` で範囲外を上下限に丸められます。
既定の `truncate` は範囲内の条件付き分布を使います。実測ヒストグラムの指定と
TOML の例は [半径分布の設定](docs/radius-distributions.md) を参照してください。

箱・床の滑らかな正弦振動と、同じ時間だけ待つ無振動対照も設定できます。
振動終了後に再沈降・付着・最終静止へ進む手順は [振動の設定](docs/vibration.md) を参照してください。
固定半径30球・3 seedの無振動／振動比較と、1コアあたり約7～9分の実測は
[30球の比較結果](validation/vibration30/README.md) にまとめています。

採用した80球を3D図・MP4/GIF・回転や時刻選択ができるHTMLで表示する手順と、
実際の計算条件は [80球の可視化](docs/lunar80-visualization.md) にまとめています。

## runopsでの運用

Python packageにrunops adapterとケース設計・出力解析skillを同梱しています。
30球の入力雛形は `.venv/bin/grain init work/packing30/grain.toml` で作れます。
runopsからも同じ雛形を使い、seedや振動条件を変えた入力をrunごとに保存します。
進捗、静止／未収束の判定、checkpointコピーによる再開に対応します。
インストール、Fortran build、1ケース1コアの設定は [runops利用ガイド](docs/runops.md) を参照してください。

## テスト

```bash
make test INSTALL_PROFILE=generic
fpm run --runner "python3 tools/check_cli.py"
.venv/bin/python -m unittest discover -s test/python -v
```

`fpm test` は自由落下、正面・斜め衝突、斜面運動、減衰振動、接線履歴、周期境界、
セル探索と総当たりの一致、JKR の履歴、EPSD の静止、TOML を検証します。
Maw の固着・部分滑りの比較は `contact.tangential="mdr"` で行います。
単一ばね `mindlin` のモデル誤差は [数値モデル](docs/numerics.md) に記載しています。
初期実装の物理比較の対象と合格基準は
[段階 1 の検証記録](docs/validation-stage1.md) にまとめています。
CLI テストは Python 3.8 以降の標準ライブラリだけで、実際の実行ファイルからの
CSV 出力、入力ファイル相対のパス、失敗時の終了コード、半径分布の生成頻度と境界処理、
各分布の途中再開などを一時ディレクトリで検証します。
GitHub Actions には debug / release の両方で同じチェックを登録しています。
半径分布の検証条件は [検証記録](docs/validation-radius-distributions.md)、
姿勢の積分・保存・再開と可視化の検証は [粒子の姿勢](docs/orientation.md) にまとめています。
姿勢追加後の debug / release は Fortran 7本・CLI 31件、Python は18件が合格しています。

KUDPC ではログインノードでテストを実行せず、利用可能なキューを確認して
`tssrun` または batch を使います。確認コマンドは検証記録に記載しています。

## 構成と出典

- `src/`: 入力、粒子状態、セル法、接触履歴・力、境界、積分器、CSV 出力。
- `app/grain.f90`: 実行ファイルの入口。
- `python/grain_dem/`: 読み込み、充填統計、描画、BEACH 変換。
- `test/`, `tools/check_cli.py`: Fortran、CLI、Python の検証。
- `examples/`: 自由落下、衝突、堆積、半径分布、BEACH テンプレート。

GRAIN独自コードは **MPL-2.0** です。本文は [LICENSE](LICENSE) を参照してください。
接触力の移植ファイル `src/grain_contact_force.f90` はMITを維持しています。移植元は高橋さんの
`Takahashi 2D DEM/src/dem_valid.f90` で、
元のMIT本文と著作権表示を [LICENSES/MIT-Takahashi.txt](LICENSES/MIT-Takahashi.txt) と
移植したモジュールに保持しています。配布メタデータは `MPL-2.0 AND MIT` です。
移植と依存ライブラリの扱いは [NOTICE](NOTICE) を参照してください。
