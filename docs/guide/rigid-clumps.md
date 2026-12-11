# 実測粒子を非球形の剛体として降らせる（実験的機能）

`particles.shape_file` を指定すると、球の集合（clump）を一つの剛体として動かします。
各球の接触力を重心まわりの力・トルクに集約し、並進と非等方慣性による回転を積分します。
同じ剛体に属する球同士は接触しません。球を個別の粒子として結合ばねで繋ぐ方法ではありません。
外形そのもので接触させたいときは [level-set 剛体](levelset-bodies.md) を使います。

## Apollo 11 の実測形状

今回の比較に使った24形状は[モデル集](regolith-library.md)として同梱しています。
`grain models export all --output work/apollo-models` で元STL・OBJ・clump・利用条件を
オフラインで取り出せます。手元のSTLの変換には `grain models convert` を使います。

出典は NIST の [10084 / 14163 lunar regolith CT dataset](https://doi.org/10.18434/mds2-3043) です。
`tools/prepare_apollo_clump.py` は Apollo 11 試料10084の公開micro-CT STLから、
閉じた単一粒子を選び、必要なら面の向きを反転します。元の頂点形状は維持します。
元データの長さ単位は µm です。重心を原点、慣性主軸を座標軸に変換します。

```bash
pip install '.[shapes,visualization]'
python tools/prepare_apollo_clump.py work/apollo-input --spheres 64 --resolution 100
cp examples/apollo-rain.toml work/apollo-input/grain.toml
grain-sim work/apollo-input/grain.toml
python tools/export_clump_scene.py work/apollo-input/grain.toml \
  --mesh work/apollo-input/particle_display.obj --output work/apollo-input/view
```

上の補助スクリプトはsource checkoutの `tools/` にあります。
実行中の結果は `--snapshot work/apollo-input/snapshot-000000100000.bin` のように、
書き込み済みsnapshotを指定して別の出力先に取り出せます（実際のファイル名に合わせます）。

KUDPCでは取得・メッシュ処理・計算・可視化を計算ノードで実行します。
準備スクリプトはHTTP RangeでZIP内の必要な粒子だけを取得します。

- `original.stl`: 取得したSTL（元単位、元の面の向き）。SHA-256は `provenance.json` に保存。
- `particle_si.obj`: 実寸の表面メッシュ（m）、重心・主軸を揃えたもの。
- `particle_unit.obj`: 体積等価半径1の表面メッシュ。実行時の `radius` を掛けて使う。
- `particle_display.obj`: 同じ座標系の軽量表示用メッシュ（最大1200面）。
- `particle.clump`: 接触代理球と、実測メッシュから求めた体積・主慣性。
- `contact_proxy_unit.obj`: 接触代理球の重なった表面。合併メッシュではない。
- `view/packing.obj`: 最終配置、単位m。指定したメッシュの解像度を維持。
- `view/rain.html`: ネット接続不要の3Dアニメーション。

最終配置を元のCT解像度で出したい場合は `--mesh particle_unit.obj` を指定します。
30粒子で約260万面になるため、通常の閲覧には軽量メッシュを推奨します。
周期境界をまたぐ形状は中心のあるセルから連続して描き、周期複製は描きません。

## 接触近似と物理条件

代理球はボクセル化した内部の距離場から作り、覆える内部体積を増やすように選びます。
重なる代理球の体積を足して質量を計算しません。質量は元メッシュ体積×密度、
主慣性は元メッシュの一様密度体積積分です。出力 `r` は体積等価半径です。

接触はHertz/線形法線力とMindlin接線ばねを代理球ごとに評価します。
法線力の作用点の偏りも重心トルクに含めます。角運動量を世界座標で更新し、
非等方慣性から角速度を求め、単位四元数で姿勢を更新します。
接触点のダンパーには親剛体の並進有効質量を使います。回転を含む接触点有効質量による
反発係数の再較正はしていません。重複する代理球の多点接触にも依存します。

球の合併は実測表面の近似です。細かい突起は失われ、可視化した外形が床や隣の粒子と
重なる場合があります。ボクセルの体積被覆率は `provenance.json` に記録しますが、
表面誤差の上限ではありません。ボクセル化から作るため厳密な内接保証でもありません。
形状の解像度・代理球数・時間刻みへの依存性は本番の物性評価前に検討してください。

例題は同じ形状30個、等価直径70 µm（実測粒径から拡大縮小）、密度3000 kg/m³、
月重力1.62 m/s²、x/y周期240 µm、ランダム初期姿勢、付着なしです。
Young率10⁷ Paは計算用の軟化値です。元の真球例題の10⁸ Paとは異なります。
実月面の凝集性や粒形分布を再現したモデルという位置付けではありません。

## 入力・出力と制限

`shape_file` はTOMLからの相対パスです。形式は以下（空白区切り）です。

```text
GRAINCLUMP1
N
volume Ixx Iyy Izz bounding_radius
cx cy cz sphere_radius
... N lines ...
```

重心原点・慣性主軸座標、単位密度での慣性を指定します。寸法は `particles.radius` で
拡大縮小する無次元値です。体積等価半径として使う場合 `volume=4*pi/3` にします。
質量は `density*volume*radius**3`、慣性は `density*I*radius**5` です。
周期長は最大包絡半径の4倍を超える必要があります。

現状は `explicit`、`rain`、`settle`、`settle_then_adhere` と固定床のみです。転がり抵抗・MDR・JKR 付着は
未対応です（転がりは形そのものが止めます）。[checkpoint からの再開](packing.md#途中から再開する)には、元と同じ形状ファイルを使います。
`[vibration]` は真球と同じ[箱・床の振動](vibration.md)で、`settle` と明示配置に使えます。
座標は床に追随する箱座標のままで、各剛体の重心に `−m a_box(t)` を加えます（回転しない座標系なので
トルクは生じません）。振幅 0 の対照も含め、振動窓が終わるまで静止判定を保留します。
diagnostics の末尾に真球と同じ `box_*` 列（箱の変位・速度・加速度）を出力します。
静止判定は並進と回転の両方を含み、力残差にはトルクも含みます。
`max_steps` は静止を意味しません。

粒子CSVとsnapshotは剛体重心、体積等価半径、速度、角速度、姿勢を保存します。
`particles.csv.beads.csv` は接触代理球です。接点CSVの番号は**代理球番号**なので、
剛体番号は `particles.csv.shapes.csv` の代理球番号の範囲から求めます（床は `j=0`）。
全粒子の接触球数がNで同じ場合は `1 + (bead_id-1)//N` と一致します。
重なり率は代理球の半径を基準にしています。
`grain analyse` と `grain export-beach` は真球専用なのでclump入力を拒否します。
堆積させた clump の層の上で車輪を転がすには、明示配置に書き写して `[wheel]` を加えます（[車輪で層を走らせる](wheel.md#球集合の剛体の層)）。
OBJは形状を渡すものですが、BEACH用の周期切断・交差修正済みメッシュではありません。

## 付着（一定付着モデル）

`[adhesion] model = "constant"` を使えます。真球と同じく接点ごとに引き剥がし力 `pull_off_force` が働き、
接触している間だけ引き合います（食い込み 0 で離れる DMT 型）。JKR は引き剥がし力が接触半径に比例し、
代理球の大きさ（体積等価半径の約 0.15〜0.7 倍）で決まってしまうので対象外です。

一つの剛体の組（または剛体と床）が複数の代理球で接すると、代理球の接点ごとに Fc が働きます。
同じ組の接点どうしが `clump_merge_ratio`（既定 0.3）× 小さい方の剛体の `radius` より近ければ、
同じ一つの接点を重なった代理球が分けて表しているとみなし、つながった m 個の接点で Fc を m 等分します
（距離のつながりは推移的にたどります）。離れた接点はそれぞれ Fc を持ちます。`clump_merge_ratio = 0` は
代理球の接点ごとに Fc です。付着なしの Apollo 24 形状の 120 粒の層では、剛体の組の 78% が代理球 1 点で接し、
複数で接する組の接点間隔は中央値 0.78 × 体積等価半径でした（0.3 以下は 19%）。

`settle_then_adhere`（付着なしで沈降させ、静止したら付着を有効にして再び静止まで計算する）も真球と同じ判定です。
diagnostics の最後の列 `adhesion_active` が切り替わりを示します。
一定付着モデルで付着が衝突から奪う仕事は平衡の食い込みに比例し、Young 率を下げると増えます（E^(-2/3)）。
軟化した Young 率の結果は、同じ Young 率の真球と比べてください。

## 検証

`fpm test` の非等方自由回転・内部接触排除に加えて、
`python tools/check_clumps.py /path/to/grain-sim` で一球clumpと真球の一致、
自由落下と角運動量保存、偏心法線力による回転、未対応指定の拒否を検証します。

## 複数の実測形状を混ぜる

単一の `shape_file` に加え、`shape_files` と `shape_ids` を使えます。
`shape_file` と `shape_files` は排他的です。

```toml
[particles]
shape_files = ["shapes/a/particle.clump", "shapes/b/particle.clump"]
shape_ids = [1, 2, 1, 2]
count = 4
radius = 3.5e-5
density = 3000.0
```

`shape_ids` は1始まりで、明示配置の粒子数または生成する全粒子数に合わせます。
省略時は形状を1,2,...の順に繰り返します。ランダムな混合順が必要な場合は
外部の乱数seedで並べ替えた配列を保存してください。粒子ごとに接触球数が異なっても使えます。
質量・主慣性・接触球配置は各粒子に割り当てた形状から求めます。

新しい `particles.csv.shapes.csv` は `id,shape_id,first_bead,last_bead` を保存します。
接点CSVの代理球番号を剛体番号へ戻す際はこの範囲を使います。
従来の `1+(bead_id-1)//N` は全形状の球数が同じ場合にだけ成立します。
座標・四元数のsnapshot形式は変更せず、形状の識別情報はTOMLとこの対応表に保持します。

NISTの24形状ライブラリと比較ケースを作る補助スクリプト:

```bash
python tools/prepare_apollo_library.py work/apollo-library --per-group 8 --spheres 24
python tools/render_clumps.py work/my-case/grain.toml work/my-case/movie.mp4
python tools/analyse_clump_case.py work/my-case/grain.toml --spacing-um 3
```

MP4は記録済みsnapshotの姿勢を使い、全落下領域と床近傍を並べて表示します。
可変粒子数にも対応し、途中で終了した計算は `partial_run` と表示します。
形状データの隣に `particle_display.obj` が必要です。

充填率解析にはさらに `particle_unit.obj` と `occupancy.npz` が必要です。
床から実測外形の最高点までを評価領域とし、x/y周期境界を考慮した世界座標の
ボクセル中心で占有を判定します。実測外形の和・合併領域・接触代理球の合併領域を
別々に報告し、重なった代理球を体積として二重計上しません。
`ct_union_fraction` は実測メッシュの内部ボクセルをさらに世界座標で標本化した近似です。
元形状のボクセル化誤差もあり、世界座標の格子を細かくするだけでは消えません。
動いている配置の値は有限時刻の占有率であり、平衡充填率とは区別してください。

`tools/clump_study.py` は4形状構成×3投入条件×3seedの36ケースを準備・実行します。
並列worker数に対応するCPUを計算ノード上で確保してください。
