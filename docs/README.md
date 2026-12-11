# GRAIN の文書

目的に合わせて読む文書を選んでください。

## 使う

| 文書 | 内容 |
|---|---|
| [はじめての計算](getting-started.md) | インストール、例題、コマンドの一覧、旧名 PEM3D からの移行 |
| [堆積配置を作る](guide/packing.md) | 生成手順と接触モデルの選び方、時間刻み、静止判定、再開 |
| [半径分布](guide/radius-distributions.md) | 6 種類の分布、上下限の扱い、測定ヒストグラム |
| [非球形剛体](guide/rigid-clumps.md) | Apollo CT形状のOBJ変換、球集合による接触と回転、降下アニメーション |
| [実測形状のまま接触させる](guide/levelset-bodies.md) | CT 表面の距離場による接触（level-set 剛体）、形状ファイルの作成、検査と制限 |
| [レゴリスモデル集](guide/regolith-library.md) | 同梱24形状の取り出し、STL再変換、座標系とデータ利用条件 |
| [箱・床の振動](guide/vibration.md) | 振動の設定、無振動の対照、座標系 |
| [接触帯電](guide/tribocharging.md) | donor–acceptor モデルの設定、粒径による極性、出力、制限 |
| [車輪で層を走らせる](guide/wheel.md) | 層の読み込み、車輪の置き方と駆動、牽引力・トルク・沈下の読み方、再開 |
| [解析と可視化](guide/analysis.md) | 充填率と配位数、Python からの読み込み、図・動画・HTML |
| [BEACH への受け渡し](guide/beach-export.md) | 重なりの処理、メッシュの分割、粒子 ID の対応 |
| [runops で運用する](guide/runops.md) | project の準備、case と run、成否の判定、再開 |

## 調べる

| 文書 | 内容 |
|---|---|
| [入力パラメータ一覧](reference/input.md) | TOML の全キー、型、単位、既定値、指定条件 |
| [出力ファイル](reference/output.md) | CSV・JSON の列、snapshot と checkpoint の形式、再開の規則 |
| [物理モデルと数値法](reference/models.md) | 接触力、付着、転がり、履歴、時間積分、姿勢、振動、車輪の式 |
| [検証](validation.md) | 各モデルを何と比べ、どこまで一致したか |
| [モデルと数値法の原稿](manuscript/README.md) | 導出と文献の議論をまとめた LaTeX 原稿 |

## 開発する

| 文書 | 内容 |
|---|---|
| [開発ガイド](development.md) | 構成、ビルド、テスト、KUDPC での実行、文書の置き場所 |
| [環境別ビルド](../env/README.md) | `INSTALL_PROFILE`、上書きできる変数 |
| [設計と開発の経緯](design.md) | 目的、設計の判断、開発の段階、今後 |
| [検証記録](records/README.md) | 日付つきの作業・検証の記録 |
