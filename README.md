# PEM3D

球形粒子を 3 次元 DEM で堆積させ、BEACH の帯電計算へ不規則配置を渡すための
シミュレーターです。開発範囲と物理モデルは [PLAN.md](PLAN.md) にまとめています。

現在は **段階 1 の接触中核** を実装しています。Hertz／線形法線力、粘性、
接線ばねと Coulomb 摩擦、床、x/y 周期境界、3D セル探索を使って球を運動させ、
粒子・接点を CSV に出力できます。自由落下の既存入力も使えます。
転がり抵抗、付着、粒子生成・堆積の制御、BEACH への変換は後続段階です。
斜め衝突の検証は全滑りの極限までで、Maw の全領域との比較は残っています。

## ビルドと実行

Fortran コンパイラ（gfortran）、[fpm](https://fpm.fortran-lang.org/)、Git が必要です。
初回ビルドでは toml-f v0.5.1 を取得します。以下はローカル計算機または計算ノード上で実行します。

```bash
fpm build --profile release
fpm run --profile release -- examples/free_fall.toml
```

`pem3d CONFIG.toml` が実行形式です。例では 2 粒子を月面重力下で 0.01 s 積分し、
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

## テスト

```bash
fpm test
fpm run --runner "python3 tools/check_cli.py"
```

`fpm test` は自由落下、正面・斜め衝突、斜面運動、減衰振動、接線履歴、周期境界、
セル探索と総当たりの一致、TOML を検証します。物理比較の対象と合格基準は
[段階 1 の検証記録](docs/validation-stage1.md) にまとめています。
CLI テストは Python 3.8 以降の標準ライブラリだけで、実際の実行ファイルからの
CSV 出力、入力ファイル相対のパス、失敗時の終了コードなどを一時ディレクトリで検証します。
GitHub Actions には debug / release の両方で同じチェックを登録しています。

KUDPC ではログインノードでテストを実行せず、利用可能なキューを確認して
`tssrun` または batch を使います。確認コマンドは検証記録に記載しています。

## 構成と出典

- `src/`: 入力、粒子状態、セル法、接触履歴・力、境界、積分器、CSV 出力。
- `app/pem3d.f90`: 実行ファイルの入口。
- `test/`, `tools/check_cli.py`: Fortran と CLI の検証。
- `examples/`: 小規模な入力例。

MIT ライセンスです。接触則の移植元は高橋さんの
`Takahashi 2D DEM/src/dem_valid.f90` で、
元の著作権表示を [LICENSE](LICENSE) と移植したモジュールに保持しています。
移植と依存ライブラリの扱いは [NOTICE](NOTICE) を参照してください。
