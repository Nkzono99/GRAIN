# GRAIN の物理モデルと数値アルゴリズム

GRAIN が採用するモデルとアルゴリズムをまとめた、日本語の論文・技術書形式の LaTeX 初稿です。
[grain_models.tex](grain_models.tex) が入口です。章別の本文は `sections/`、文献は
[references.bib](references.bib) にあります。日本語の概要と英語の abstract、目次、数式、
11 点の図、図目次、参考文献を含みます。

## 内容

1. 表面帯電と粒子の配置、月面表層の粒子層、個別要素法と接触モデルの系譜、本書の対象
2. 状態量、運動方程式、計算領域、接触の幾何と共通接点、接点の力とトルク、計算の流れ
3. 有効定数、Hertz 則、線形則、粘性減衰、一定の引き剥がし力、JKR 理論、摩擦と転がりに使う荷重
4. 単一ばねの力履歴モデル、Coulomb の上限、法線の回転に伴う履歴の輸送、部分滑りを解像する弾性床モデル
5. 弾塑性ばね型と一定トルク型の転がり抵抗、ねじりと拘束されない回転
6. セル法による近傍探索、周期像と接点のキー、履歴の引き継ぎと破棄
7. 予測子・修正子による 1 step、離散化の誤差、姿勢の更新、箱と床の並進振動、時間刻みの選び方
8. 三つの生成手順、半径の分布、乱数と再現性、静止の判定、付着を有効にする時点、充填率と配位数、再開
9. BEACH への形状の受け渡し（重なりの除去、要素の分割の選択、番号の対応）
10. 検証（解析解、Maw の斜め衝突、LAMMPS との比較、月面の条件の 80 球、検証していないこと）
11. 適用限界、離脱の評価への接続、論文に記載する事項、原稿作成に関する記載

## 説明図

図は TikZ で描いたベクトル図です。作図ソースは `figures/`、色と線の共通設定は
[figures/styles.tex](figures/styles.tex) です。図を編集して `make` を実行すると PDF に反映されます。
追加の作図ソフトや shell escape は不要です。

| 章 | 図の内容 | 作図ソース |
| --- | --- | --- |
| 2 | 計算領域 | [domain.tex](figures/domain.tex) |
| 2 | 接触の幾何と共通接点 | [contact_geometry.tex](figures/contact_geometry.tex) |
| 2 | 粒子層を生成する計算の流れ | [02_model.tex](sections/02_model.tex) の中 |
| 3 | 法線の弾性力の比較（解析式） | [normal_laws.tex](figures/normal_laws.tex) |
| 4 | 接線ばねの輸送と弾性床モデル | [tangential.tex](figures/tangential.tex) |
| 5 | 弾塑性ばね型の転がり抵抗 | [rolling.tex](figures/rolling.tex) |
| 6 | 周期像と接点のキー | [periodic_key.tex](figures/periodic_key.tex) |
| 7 | 1 step の時間積分 | [07_integration.tex](sections/07_integration.tex) の中 |
| 7 | 箱の振動の変位と包絡線（解析式） | [vibration.tex](figures/vibration.tex) |
| 8 | 三つの生成手順 | [deposition.tex](figures/deposition.tex) |
| 9 | 重なりの除去と分割の選択 | [export.tex](figures/export.tex) |

図は全て模式図か、本文の解析式をそのまま描いたものです。GRAIN の計算結果を描いた図はありません。
各図の根拠となる節・式と適用限界は [figures/figure_trace.yaml](figures/figure_trace.yaml) に記録しています。
80 球の配置の 3D 図と動画は [80 球の可視化の記録](../records/2026-11-10-lunar80-visualization.md) を参照してください。

## 書き方の方針

本文は、力学と数値計算の一般的な知識を前提に、モデルとアルゴリズムを原稿の中で完結させます。
入力キー、ソースのパス、出力ファイル名、テスト名、commit、計算機環境は本文に書きません。
手法の由来は文献で示します。実装との対応は次の表で管理します。

| 章 | 主な実装・文書 |
| --- | --- |
| 2 状態量・接触の幾何 | `src/grain_particles.f90`、`src/grain_domain.f90`、`src/grain_walls.f90`、`src/grain_contacts.f90`、`docs/reference/models.md` |
| 3 法線接触・付着 | `src/grain_contact_law.f90`（`contact_coefficients`、`evaluate_contact`）、`src/grain_adhesion.f90`、`docs/reference/models.md` |
| 4 接線接触 | `src/grain_contact_law.f90`、`src/grain_vectors.f90`、`src/grain_microslip.f90`、`docs/reference/models.md` |
| 5 転がり抵抗 | `src/grain_contact_law.f90`（`evaluate_contact` の後半）、`docs/reference/models.md` |
| 6 接点の探索・履歴 | `src/grain_cells.f90`、`src/grain_contacts.f90`、`src/grain_domain.f90`（`minimum_image`、`wrap_particles`） |
| 7 時間積分・姿勢・振動 | `src/grain_integrator.f90`、`src/grain_orientation.f90`、`src/grain_vibration.f90`、`docs/reference/models.md`、`docs/guide/vibration.md` |
| 8 堆積・静止判定・再開 | `src/grain_deposition.f90`、`src/grain_sphere_simulator.f90`、`src/grain_checkpoint.f90`、`python/grain_dem/analysis.py`、`docs/guide/packing.md`、`docs/guide/radius-distributions.md` |
| 9 BEACH への受け渡し | `python/grain_dem/export.py`、`python/grain_dem/analysis.py`（`overlap_metrics`、`vertical_exposure`）、`docs/guide/beach-export.md` |
| 10 検証 | `docs/validation.md`、`docs/records/`、`validation/stage4/` |
| 11 適用限界 | `docs/design.md`、`docs/reference/models.md` の「実装していないもの」「移植元との違い」、`NOTICE` |

## PDF の作成

XeLaTeX、BibTeX、`xeCJK`、標準的な LaTeX パッケージ、TeX Gyre と Noto CJK フォントが必要です。
本文は Noto Serif CJK JP、見出しは Noto Sans CJK JP を使います。
別のフォントを使う場合は `grain_models.tex` のフォント指定を変更してください。

ローカル PC または計算ノードの割当内で、次を実行します。

```bash
cd /path/to/GRAIN/docs/manuscript
make
```

生成物は `build/grain_models.pdf` です。補助ファイルも `build/` にまとめ、Git の追跡対象にしません
（このディレクトリの `.gitignore`）。LaTeX → BibTeX → LaTeX 2 回の順で引用と相互参照を解決します。

KUDPC のログインノードでは組版を直接実行せず、利用可能な Sys module、`spartition`、`qgroup` を確認して、
計算ノードへ投入します。

```bash
tssrun -p <queue> -t 0:15:00 --rsc p=1:t=1:c=1 \
  bash -lc 'cd /path/to/GRAIN/docs/manuscript && make'
```

### この環境での組版確認

2026 年 11 月 10 日、System B の計算ノード（`<queue>`、job 26708976）で、11 点の図を含む
45 ページの A4 PDF を生成しました。未解決の引用・参照、行のはみ出し、BibTeX の警告はありません。
図のページは PNG に変換して目視で確認しました。
KUDPC の TeX Live 2018 に不足する `xeCJK` と LaTeX3 バンドルは、BEACH の原稿のために
`BEACH/build/manuscript-tools/texmf2018/` に展開したものを `TEXINPUTS` で参照しました。
通常の TeX 環境では必要なパッケージを導入して上の `make` を使います。

```bash
module switch SysG/2022 SysB/2022
spartition
qgroup
tssrun -p <queue> -t 0:15:00 --rsc p=1:t=1:c=1 \
  bash -lc 'cd <work>/Github/GRAIN/docs/manuscript && TEXINPUTS=<work>/Github/BEACH/build/manuscript-tools/texmf2018/tex//: make'
```

## 原稿の根拠と更新

2026 年 11 月 10 日の作業ツリーを対象に作成しました。基点は commit
`3b1b6ae3bbf7c27b70a529097904368e21be2ec0` で、未 commit の箱・床の振動（`src/grain_vibration.f90`、
`docs/vibration.md`）を含みます。
第 10 章の数値は `docs/validation*.md`、`docs/orientation.md`、`docs/vibration.md` の検証記録から引用しており、
この原稿のために新しく計算した値はありません（これらの文書は 2026-11-16 に再構成し、現在は `docs/validation.md` と `docs/records/` にあります）。第 7 章の時間刻みの見積もり（食い込み 約 7 nm、固有時間 約 3 µs）は、
本文に示した式と 80 球の例の入力から手計算した目安です。

次の項目は、実装にはあっても本文に含めていません。

- 静止の判定で回転の運動エネルギーを除く選択肢（`deposition.kinetic_scope`）。作成時点で文書化されていないため。
- 30 球・3 seed の振動の比較（`validation/vibration30/`）。結果が確定していないため。
- 入出力の形式、CSV・snapshot・checkpoint のレイアウト。`docs/reference/input.md` と `docs/reference/output.md` を参照してください。
- 層の上を走らせる剛体の車輪（`src/grain_wheel.f90`、2026-12-11 追加）。原稿の作成より後の機能のため。
  式は `docs/reference/models.md` の「車輪」にあります。

実装を変更したときは、上の表の対応する章を確認してください。

文献の DOI、著者、題名、掲載情報は Crossref で照合しました（2026 年 11 月 10 日）。
DOI のない Lunar Sourcebook の章と MDR の handbook は、書誌を出版社の情報に合わせています。
同日、入手できた原典（Maw、Lyashenko & Popov、Popov & Heß、Luding、Nagaashi、Carrier、Silbert、Song、
LAMMPS と LIGGGHTS の文書・ソース）と式・記述を照合し、原稿を修正しました。
照合の内容、資料の保存場所、入手できなかった文献は [source_check.md](source_check.md) にまとめています。
全論文の全文精読を完了したとする原稿ではありません。特に次の 2 点は、購読が必要な原典で確認してください。

- 式 (3.8) の √2：Marshall (2009) 式 53 と Tsuji et al. (1992) の α の定義。LAMMPS 開発者の検討（PR #5113）による換算に従っています。
- 式 (5.2) の係数 2.25：Ai et al. (2011) の本文。現在は LIGGGHTS の文書による二次的な根拠です。

この初稿は Claude の支援で作成しています。著者・所属、貢献、研究費、利益相反は確定時に記入してください。
接触則の一部の移植元である 2 次元 DEM コードの著者への連絡は、`NOTICE` のとおり未実施です。
