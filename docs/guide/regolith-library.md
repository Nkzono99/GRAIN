# 再利用できるレゴリスモデル集

GRAINはNISTの実測micro-CTから変換した **Apollo 11試料10084の24粒子** を同梱します。
compact・elongated・flatを各8種類選んだ幾何形状のライブラリです。
分類は長さ・幅・厚さの比によるもので、鉱物種や月面での存在比を表しません。
NISTデータセット全体ではなく、今回の36ケース比較で使った24形状すべてを収録しています。

Gitチェックアウトには、同じApollo 11試料から追加変換した127形状を含む
[151形状の拡張ライブラリ](../../data/apollo-10084/README.txt)があります。
各ディレクトリの `particle.clump` はそのままGRAINの入力に指定できます。
形状の一覧、元STL・派生ファイルのハッシュ、除外理由も同じ場所にあります。

## 一覧と取り出し

通常のpipインストールにもモデルを含めます。一覧・取り出し・既存clumpでのDEM実行は
`shapes` extraもネット接続も不要です。`pip install git+...` の場合も同じです。

```bash
grain models list
grain models list --json
grain models export compact-01 --output work/my-grain
grain models export all --output work/apollo-mixture/models
cp examples/apollo-mixture.toml work/apollo-mixture/grain.toml
grain work/apollo-mixture/grain.toml
```

例題のコピーはsource checkoutで実行します。pip環境からは同じ設定を作り、
`[particles]` の `shape_files` に取り出したclumpへの相対パスを列挙してください。
24形状の例題は `examples/apollo-mixture.toml` にあります。
既存の出力ディレクトリは上書きしません。

Pythonからも `from grain_dem.regolith import catalog, export_models` を使えます。
`catalog()` はメタデータのlist、`export_models(output, model="all")` は新しい出力先のPathを返します。
モデルは `python/grain_dem/data/regolith/` にあり、wheel・sdistにも同梱します。
インストール先のデータを直接編集せず、取り出したコピーを使ってください。

## ファイルと座標系

| ファイル | 内容 |
|---|---|
| `original.stl.gz` | NIST STLを無損失圧縮。展開後は取得時のバイト列、単位µm、元の面の向き |
| `particle_unit.obj` | 元の全表面。重心原点・右手系慣性主軸・体積等価半径1の無次元座標 |
| `particle_display.obj` | 同じ座標系の軽量表示用メッシュ（約400面） |
| `particle.clump` | 24個の接触代理球、元表面に基づく体積と一様密度での主慣性 |
| `occupancy.npz` | 充填率評価用の近似内部ボクセル。`matrix` と `transform` |
| `provenance.json` | 元ZIP内の名前、元STLと派生ファイルのSHA-256、変換・主軸・寸法・変更日 |
| `LICENSE.txt`, `CITATION.txt` | 再配布時に保持するNIST利用条件と出典。全体または単体exportに付属 |

OBJ自体に単位の規定はありません。正規化OBJに `particles.radius`（m）を掛けると
計算に使う実寸になります。元の粒径に戻す倍率は
`provenance.json` の `source_equivalent_radius_m` です。
元座標へ戻す式は、行ベクトルで
`x_m = x_unit * source_equivalent_radius_m @ principal_axes_columns.T + origin_shift_m`。

## 手元のSTLを変換する

変換時のみ追加依存が必要です。KUDPCでは計算ノードで実行します。

```bash
pip install 'grain-dem[shapes]'
grain models convert work/my-grain/original.stl.gz \
  --units um --spheres 64 --resolution 100 --output work/my-grain-64

# source checkout用の同じ変換スクリプト
python tools/convert_regolith.py input.stl --units mm --output work/converted \
  --source 'https://example.org/my-dataset' --license-file input-LICENSE.txt
```

入力単位は `m`・`mm`・`um` のいずれかを必ず指定します。
閉じた単一成分で整合した面の向きを持つSTLが必要です。全体が内向きなら反転します。
新規変換では上記ファイルに加え、元実寸・重心主軸座標の `particle_si.obj`（m）を出力します。
質量・慣性は重複する球の合計ではなく、元の閉表面から計算します。

入力と同じディレクトリのprovenanceは、展開後STLのSHA-256が一致する場合だけ継承します。
単位が矛盾する場合はエラーです。任意のSTLにNISTのライセンスを自動付与しません。
新しい入力には `--source` と `--license-file` でそのデータの出典・利用条件を指定できます。
変換日、変更内容、変換依存のバージョン、被覆率を新しいprovenanceへ記録します。

```bash
# 全24形状を同梱STLから再変換する（ダウンロード不要）
python tools/rebuild_regolith_library.py work/refitted --spheres 64 --resolution 100
```

既存のダウンロード用 `tools/prepare_apollo_library.py` も同じ変換処理を使用します。
同梱モデルを取り出したディレクトリに追加する場合は、次のように実行します。

```bash
grain models export all --output work/apollo-expanded
python tools/prepare_apollo_library.py work/apollo-expanded --all-candidates --workers 3
```

Apollo 11のmicro-CTから粒径と縦横比の条件に合う候補を調べ、変換できた形状を
`library.json`、除外理由を `rejected.json` に記録します。`--max-bound inf` を指定すると
外接半径の制限を解除できます。大きな形状を含める場合は、周期方向の長さを
最大外接半径（`bound * particles.radius`）の4倍より大きくしてください。

既に変換したNISTライブラリのOBJ・clumpを変更せず収録するには
`tools/vendor_regolith_library.py SOURCE --output DEST --modified-date YYYY-MM-DD` を使います。
この日付には実際の形状変換日を指定します。元STLのハッシュを検証してから収録します。
同梱形状は2026-11-18の比較実験用変換を保存したものです。
再変換では依存ライブラリ・代理球数などにより結果が変わり、バイト単位の一致は保証しません。

## 利用条件と近似の限界

出典は [NIST dataset DOI 10.18434/mds2-3043](https://doi.org/10.18434/mds2-3043) です。
NISTの [Data/Works利用条件](https://www.nist.gov/open/license) を
`LICENSES/LicenseRef-NIST-Data.txt` とモデルの `LICENSE.txt` に収録しています。
元STL・変換OBJ等はこのデータの条件、GRAINコードはMPL-2.0（既存例外MIT）です。
`LicenseRef-NIST-Data` は本パッケージで定義した識別子です。CC0やNISTソフトウェア用
ライセンスへの読み替えはしません。再配布時にはNISTの出典・利用条件・変更履歴を保持してください。

接触代理球の内部ボクセル被覆率は約33–69%で、実測外形の厳密な接触ではありません。
表示表面が床や他粒子と重なる場合があります。内部ボクセル体積も元表面の体積より
約5.7–14%大きく、精密な充填率には解像度依存の確認が必要です。
非球形DEMの仮定・制限は[剛体clumpガイド](rigid-clumps.md)を参照してください。
