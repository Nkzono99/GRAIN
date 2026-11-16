# runops 連携の検証（2026-11-10）

runops adapter と同梱 skill を追加したときの検証記録です。現在の手順は [runops で運用する](../guide/runops.md) を参照してください。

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
