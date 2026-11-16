# 段階 4 の検証データ

このディレクトリは再実行用の入力と、受け入れ検証に使った小規模な最終出力を保持します。
数値モデルと条件・許容誤差は [検証の要約](../../docs/validation.md) と [段階 2–4 の記録](../../docs/records/2026-11-09-stage2-4.md) を参照してください。
途中 snapshot、native checkpoint、作業中の試行は `build/` に置き、ここには含めません。

`v7/` は LAMMPS との独立比較です。seed ごとに同じ `initial.csv` から開始しています。
`particles.csv` と `contacts.csv` が PEM3D、`lammps.csv` が参照出力、`reference.json` が
使用版と減衰係数の換算値です。`lammps.in` は実際に実行した入力なので、当時の出力パスを含みます。
再実行時は `tools/compare_lammps.py` から作業ディレクトリへ新しく生成してください。

`lunar80/` は BEACH へ渡した収束配置です。再計算はこのディレクトリを直接上書きせず、
`pem3d.toml` を別の作業ディレクトリへコピーして行います。
`acceptance.json` の各項目は `tools/accept_packing.py` で再検査できます。
BEACH の lint／Fortran preflight の検査は `beach-check.log` に記録します。
