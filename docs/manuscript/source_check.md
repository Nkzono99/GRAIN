# 原典との照合記録（2026-11-10）

原稿の式と記述を、入手できた原典・一次資料と照合した記録です。
入手した PDF・文書は、著作権のある資料を含むため Git に入れず、次に置いています。

```
<work>/grain-manuscript-sources/<文献キー>/
```

## 入手した資料

| キー | 資料 | 入手先 |
| --- | --- | --- |
| Maw1976 | Maw, Barber & Fawcett, Wear 38 (1976) | 著者（Barber）のサイト |
| LyashenkoPopov2015 | Sci. Rep. 5, 8479 | 出版社（オープンアクセス） |
| PopovHess2014 | MDR user's handbook I, Facta Univ. Mech. Eng. 12 (2014) | 出版社（オープンアクセス） |
| Luding2008 | Granular Matter 10 (2008) | 出版社（オープンアクセス） |
| Nagaashi2021 | arXiv:2101.11837（Icarus 360 の投稿版） | arXiv |
| Carrier1991 | Lunar Sourcebook 第 9 章 | LPI の公開 PDF |
| Silbert2002 | arXiv:cond-mat/0111140（PRE 65 の投稿版） | arXiv |
| Song2008 | Nature 453 (2008) | 著者（Makse）のサイト |
| Scheeres2010 | arXiv:1002.2478（Icarus 210 の投稿版） | arXiv |
| LAMMPS_doc, LAMMPS_src | `pair_granular` の文書（2026-11-10 時点）、`stable_22Jul2025_update4` の `gran_sub_mod_*.cpp` | docs.lammps.org、GitHub |
| LIGGGHTS_doc, LIGGGHTS_src | `gran_rolling_friction_epsd(2)` の文書、`rolling_model_epsd.h`、`normal_model_hertz.h` | cfdem.com、GitHub |

LAMMPS の pull request #5113・#5116 の議論は `gh` で読みました（ファイルは保存していません）。
Wang 2016 と Zimmerman 2016 は出版社のサイトから取得できず、Crossref の abstract で確認しました。

入手できなかった資料：Tsuji 1992、Ai 2011、Marshall 2009、JKR 1971、Mindlin 1949、
Mindlin & Deresiewicz 1953、DMT 1975、Thornton & Ning 1998、Johnson 1985、Hertz 1882、Cundall & Strack 1979。
いずれも購読が必要で、オープンアクセスの版は見つかりませんでした。
特に **Ai 2011、Tsuji 1992、Marshall 2009** は式の根拠に関わるので、図書館経由で入手して確認してください。

## 照合結果

| 原稿の箇所 | 確認したこと | 結果 | 対応 |
| --- | --- | --- | --- |
| 式 (3.8) の多項式 | 出典 | 多項式は Marshall (2009) 式 53 の数値近似（LAMMPS 文書、PR #5113） | 出典を LAMMPS から Marshall に修正 |
| 式 (3.8) の √2 | 換算の根拠 | 有効質量で運動を解くと、必要な α は Marshall の多項式の √2 倍（LAMMPS 開発者が数値的に確認、Tsuji の Fig. 3 とも整合）。LAMMPS は PR #5116（2026-07-30）で修正し、文書に「2Sep2026 で変更」と記載 | 原稿に経緯を追記。GRAIN の実装と整合 |
| 式 (3.8) と JKR の組合せ | Tsuji 型の適用範囲 | LAMMPS は Tsuji 型を JKR・DMT と併用不可としている | GRAIN の拡張であると明記 |
| 式 (3.16) の付着時の荷重 | 出典 | LAMMPS の `F_n0 = |F_ne + 2F_pulloff|`、Marshall 式 43 と Thornton が根拠 | Marshall を引用に追加 |
| 単一ばねの力履歴 | LAMMPS `mindlin_rescale/force` との対応 | 載荷で力を保持、除荷で a/a_old 倍。増分の剛性だけ GRAIN は新旧の平均 | 変更なし |
| 式 (4.1) k_t = 8G*a | 出典 | Mindlin (1949) の初期剛性（LAMMPS 文書の G_eff 定義と一致） | 引用を Mindlin 1949 に変更 |
| 第 4.5 節 弾性床 | Lyashenko & Popov (2015) の範囲 | **滑りのない衝突だけ**を解いている。各ばねの Coulomb 則は Popov & Heß (2014) 式 31 | 原稿を「MDR の床 + 摩擦則の組合せ」と書き直し |
| 第 4.5 節 G* の規約 | MDR の G* | MDR は 1/G* = Σ(2−ν)/(4G)。GRAIN の G* の 4 倍で、区間剛性 8G*w は整合 | 対応関係を追記 |
| 第 4.5 節 適用条件 | 法線・接線の独立 | 弾性的に相似な材料に限る（Popov & Heß 2014 式 4） | 床に別の弾性定数を与えた場合の注意を追記 |
| 式 (5.2) 係数 2.25 | 出典 | LIGGGHTS 文書が「Ai に従い 3 次元で有効」と記載。Ai 本文は未確認（abstract では 2 次元の定式化） | 二次資料であることを明記 |
| 式 (5.2) の k_n | Hertz 則での剛性 | LIGGGHTS は割線剛性 4/3 E*a、GRAIN は微分剛性 2E*a。k_r が 1.5 倍異なる | 原稿に明記（実装の選択として） |
| 式 (5.6) 慣性の合成 | LIGGGHTS との対応 | `I + m l²` の調和合成、上限到達時に粘性を切る f=0。一致 | 変更なし |
| 第 4.4 節 ばねの輸送 | Luding (2008) 式 17 | Luding は射影して長さを保つよう再スケール。GRAIN は最小回転（同じく長さを保つ） | 変更なし |
| 第 10.3 節 Maw の比較 | ψ の定義、条件 | ψ = 2(1−ν)v_x/[μ(2−ν)v_z]（式 29）、v_x は接点の速度（式 20）、Fig. 2 は ν=0.3 の中実球。全滑りは ψ₁ > 4χ−1 = 4.765 | 変更なし |
| Hertz 接触時間 2.94 | 定数 | Maw の式 (23) の 2.9432 と一致 | 変更なし |
| JKR の δ_min、−8/9 F_c | 式 | δ_min = −(3/4)(π²W²R*/E*²)^{1/3} と等価、δ=0 で −8/9 F_c（式から導出して確認） | 変更なし |
| 第 1 章 月面のバルク密度 | Carrier (1991) | 表層 15 cm で 1.50±0.05 g/cm³、比重 3.1 推奨 | 数値を正確に記載 |
| 第 1 章 粒径 | Carrier (1991) | 中央粒径 40–130 µm、平均 70 µm（質量基準） | 「数十〜100 µm 程度」を修正 |
| 第 1 章 充填率 0.48 | 空隙の内訳 | **空隙率は粒子間と粒子内の空隙の合計**。粒子内空隙率は 21–32% と推定（最密状態の比較） | 第 1 章と第 11 章に注意を追記 |
| 第 1 章 付着力 | Nagaashi (2021) 表 6 | 真空中の推定 0.17–0.59 µN（大気中の測定値の約 10 倍）。粒径によらず接点の曲率で決まる | 数値を正確に記載、第 3 章の根拠に引用 |
| 第 1 章 充填の基準値 | Silbert (2002)、Song (2008) | 摩擦なし φ≈0.64・z=6。μ=0.5 で φ=0.59–0.61・z=4.7–4.9。RLP は 0.55–0.60 と報告、下限 0.536 | 数値を正確に記載。第 10 章の LAMMPS 比較の文も修正 |
| 第 1 章 Wang 2016、Zimmerman 2016 | 主張 | 微小な空隙での電子の放出と再吸収による強い負の帯電と反発（Wang）、粒子間の電荷差が古典的なシースの予測を大きく超える（Zimmerman） | 変更なし |

## GRAIN 本体への示唆（原稿の外）

原稿以外のファイルは変更していません。必要なら次を検討してください。

- `src/grain_microslip.f90` の冒頭と `docs/numerics.md` は MDR の出典を Lyashenko & Popov (2015) だけにしている。
  Coulomb の規則は Popov & Heß (2014) 式 31 に基づくことを書き足すと正確になる。
- `docs/validation-stage4.md` の V7 の記述（LAMMPS の Tsuji 型が √2 を含まない）は、
  LAMMPS 側の不具合として PR #5116 で修正されたことを追記できる。2Sep2026 以降の LAMMPS で再比較するなら、換算は不要になる。
- EPSD の剛性に微分剛性を使う選択は、LIGGGHTS（割線剛性）と異なる。どちらも Ai の線形ばねからの拡張であり、
  正否ではなく規約の違いだが、他コードと μr を共有するときは 1.5 倍の差に注意する。
- 目標の充填率 0.48 は粒子内空隙を含む値であり、滑らかな球に課すと実際より疎な層になる可能性がある。
  目標値をどう選ぶかは研究上の判断として残る。
