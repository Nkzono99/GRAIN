# 物理モデルと数値法

GRAIN が解く式と、その離散化をまとめます。入力キーとの対応は [入力ファイル](input.md)、
導出・図・文献の詳しい議論は [モデルと数値法の原稿](../manuscript/README.md) を参照してください。

## 粒子と状態量

- 粒子は中心と半径で表す解析的な**真球**です。接触判定に表面メッシュは使いません。
- 中実球として質量 `m = (4π/3) ρ r³`、慣性モーメント `I = (2/5) m r²` を使います。
- 状態量は位置、速度、角速度（空間座標系）、姿勢の単位クォータニオンで、すべて倍精度の SI 単位です。
- 力の外場は重力（と振動時の箱の慣性力）だけです。外部電場は入っていません。
- [接触帯電](#接触帯電) を有効にすると、粒子ごとに電荷と表面サイトの残数を持ちます。電荷は既定では力に影響せず、
  `coulomb_force = true` のときだけ粒子間のクーロン力を加えます（[クーロン力](#クーロン力)）。

## 接触の幾何

法線 `n` は粒子 j の接触像から i に向けます。

```text
δ  = Ri + Rj − d                 # 食い込み
R* = Ri Rj / (Ri + Rj)           # 有効半径
m* = mi mj / (mi + mj)           # 有効質量
```

床では `δ = Ri − (n·xi − offset)`、`R* = Ri`、`m* = mi` です。車輪の部品も壁として扱います（[車輪](#車輪)）。
材料の有効定数は両側の値から計算します。

```text
1/E* = (1 − νi²)/Ei + (1 − νj²)/Ej
Gi   = Ei / [2 (1 + νi)]
1/G* = (2 − νi)/Gi + (2 − νj)/Gj
```

力とトルクは粒子対ごとに 1 つの**共通接点**で評価します。接点までの腕は
`li = d Ri/(Ri + Rj)`、`lj = d − li`（床では `li = n·xi − offset`）で、和が中心間距離に一致します。
接点の接線方向の相対速度は

```text
vt = vi − vj − vn n − (li ωi + lj ωj) × n,    vn = (vi − vj)·n
```

です。i には力 `Fn n + Ft` とトルク `−li n × Ft`、j には反力とトルク `−lj n × Ft` が働きます。
食い込みがあっても内部トルクの総和が保存されます。

## 法線力

| `contact.normal` | 弾性力 |
|---|---|
| `hertz` | `Fe = (4/3) E* √R* δ^(3/2)` |
| `linear` | `Fe = kn δ`、`kn = (4/3) E* √(R* δref)`、`δref = reference_overlap_ratio × 平均半径` |

粘性込みの法線力は `Fn = max(0, Fe − cn vn)` で、引張にはしません。

- 線形: `β = −ln e / √(π² + ln² e)`、`cn = 2β √(m* kn)`。
  引張を切るため、正面衝突で測る反発係数は `exp[−β(π − 2 asin β)/√(1 − β²)]` になり、入力 e より大きくなります。
- Hertz: `cn = α √(m* Fe/δ)`。α は Tsuji 型の多項式近似（Marshall 2009）を有効質量の規約に合わせて √2 倍したものです。

```text
α = √2 [1.2728 − 4.2783 e + 11.087 e² − 22.348 e³ + 27.467 e⁴ − 18.022 e⁵ + 4.8218 e⁶]
```

`e = 1` では近似式によらず `cn = 0` とします。
LAMMPS も同じ √2 を PR #5116 で補いました（2026 年 9 月 2 日版から）。経緯は原稿の第 3 章にあります。

## 付着

| `adhesion.model` | 法線力 |
|---|---|
| `constant` | 幾何学的な接触中だけ `Fn = max(−Fc, Fe − Fc − cn vn)` |
| `jkr` | Hertz の弾性力を JKR の関係に置き換え、引張の枝を持つ |

一定力モデルは、粗さで決まる接点の付着力 Fc を粒径によらない値として入れるためのものです。
離れた面の遠距離引力や粗さの分布は解きません。

JKR は分離仕事 W から接触半径 a を介して次を使います。

```text
δ  = a²/R* − √(2π W a / E*)
F  = 4 E* a³ / (3 R*) − √(8π W E* a³)
Fc = (3/2) π W R*
```

`x = √a` の方程式の安定な大きい根を二分法で解きます。過去に接触した対だけが負の δ でも引張を持ち、
`δ = −3 [(R*/4) √(2π W/E*)]^(4/3) / R*` で安定な枝が消えて破断します。
新しく近づく対は接触前には引き合いません。荷重制御での最大引張 `−Fc` と、変位制御で枝が消える点は別の点です。
粘性には同じ a での Hertz 剛性を使うので、粘性を含む瞬間の合力は準静的な引き剥がし荷重と一致するとは限りません。

付着があるとき、摩擦と転がりの上限に使う荷重は `L = max(0, Fe,net + 2Fc)` です（LAMMPS と同じ規約）。
塑性変形、粗さの発展、Thornton–Ning の弾塑性散逸は扱いません。

## 接線力

接線の全剛性は `kt = 8 G* a`（Hertz では `a = √(R* δ)`、Mindlin 1949）、
接線粘性は `ct = tangential_damping_ratio × cn` です。上限は `μ L`（付着がなければ `L = Fn`）です。

### 単一ばね（`mindlin`、既定）

接平面内の 3 次元ばね変位 ξ を 1 つ持つ力履歴モデルです。

- 載荷時は過去の接線力が接触面積の増加だけで増えないよう、旧 ξ を `kt_old/kt_new` 倍します。
  除荷時は ξ を保ち、弾性力を接触半径の比で減らします（LAMMPS の `mindlin_rescale/force` と同じ考え方）。
  新しい増分には新旧剛性の平均を使います。
- `Ft = −kt ξ − ct vt` を `μ L` で制限し、滑る場合は `ξ = −(Ft + ct vt)/kt` に戻します。
- 法線力が 0 になった接点や摩擦なしでは ξ と Ft を 0 にします。

斜め衝突の部分滑りは再現しません（Maw の比較で最大誤差約 0.43、[検証](../validation.md#v2-斜め衝突)）。
堆積のように多数の接点が準静的に動く用途では、計算量の少ないこのモデルを既定にしています。

### 部分滑りを解像する弾性床（`mdr`）

球の接触を一次元の弾性床に写す MDR（Lyashenko & Popov 2015）に、
各ばねの Coulomb 則（Popov & Heß 2014）を組み合わせたものです。

- 接触半幅の正側を 128 区間に分け、各区間に 3 次元のせん断変位を持ちます。
- 区間の剛性は `8 G* dx`（正負両側の寄与込み）、Coulomb の上限は `a² − x²` の区間積分に比例して配分します。
- 新しく接触した面積は過去のせん断応力を持ちません。区間ごとに return map を行い、合計を接線力にします。
- 接触域が保持範囲を越えたら格子幅を倍にし、履歴を補間します。

Maw et al. (1976) の固着・部分滑り・全滑りを含む 12 条件で検証しています。
検証は弾性 Hertz・付着なしの範囲で、付着・線形法線力・粘性への拡張は同じ荷重配分を使う近似です。
LAMMPS の法線モデル `mdr`（塑性接触）とは別物です。

## 転がり抵抗

EPSD（`rolling.model = "epsd"`、Ai et al. 2011）は接平面内のベクトルの弾塑性ばねとダッシュポットです。

```text
kn = 2 E* a                          # Hertz の微分剛性 dFe/dδ
kr = 2.25 kn μr² R*²
ΔMr,elastic = −kr Δθrelative,tangent
|Mr,elastic| ≤ μr L R*
Cr = 2 ηr √(Ieff kr)
```

`Ieff` は共通接点まわりの `I + m l²` の調和合成（床では粒子側のみ）です。
弾性モーメントが上限に達するとダッシュポットを切ります。ばねの履歴は静止中も保持し、
法線の回転と共通のスピンに追従します。線形法線モデルでは kn に参照食い込みでの剛性を使います。

`kn` に割線剛性 `(4/3) E* a` を使う実装（LIGGGHTS）とは kr が 1.5 倍異なります。
他のコードと μr を共有するときはこの規約の違いに注意してください。

比較用の `constant` は `−μr L R* unit(ωrelative,tangent)` で、相対回転が 0 なら 0 です。

**ねじり抵抗はありません。** 接点の法線まわりのスピンは減衰しないので、静止判定の回転エネルギーに残ることがあります。
形状だけの静止を判定する方法は [堆積配置の作成](../guide/packing.md#静止判定) を参照してください。

## 接点の探索と履歴

- セル幅は最大直径以上とし、周囲 27 セルを探索します。周期軸でセル数が 1 か 2 のときは重複する近傍を除きます。
  開放軸の範囲は粒子から決め、空セルが粒子数に比例する程度にセルを粗くします。
- 接点一覧は CSR 形式で、粒子対と周期像をキーにして前 step の履歴を引き継ぎます。
  粒子が箱を横切った回数 `ci, cj` を保持し、最小像のシフトを s として、キーの像成分を `s + ci − cj` とします。
  このキーは接点が境界を横切っても変わりません。
- 破断した接点と別の周期像への接触では履歴を破棄します。JKR の引張領域は探索範囲に加えます。
- 法線が回転したら、旧法線から新法線への最小回転で ξ を接平面に保ちます。
  粒子対に共通の法線まわりの回転でも ξ を回します（接触座標系の回転で、ねじり抵抗ではありません。Luding 2008）。
  固定床の接線座標系は回しません。車輪の部品の接線座標系は車輪とともに回します（[車輪](#車輪)）。

OpenMP はセルを使った接点探索、接点ごとの力と粒子対ごとのクーロン力の評価、真球の姿勢更新に使います。
接点探索とクーロン力の粒子対評価では、粒子番号の範囲を小さく区切り、空いたスレッドが順次処理します。
接点一覧は粒子番号順で組み立て、力・トルクの加算と接触帯電には直列実行と同じ順序を使います。
粒子数・接点数の少ない処理は 1 スレッドで実行します。
[MPI ビルド](../guide/mpi.md)では真球の接点探索を粒子番号の範囲で分担し、成立した接触ペアをランク順に交換します。
MDR の接点評価とばね履歴の更新は接点ごとの担当ランクが行います。
1 ランクの MDR では、接点探索が成功してから、継続している接点へ既存のばね配列を移します。

候補対数を探索負荷の目安にする考え方と、粒子番号の対をコンパクトに保持する設計は LAMMPS を参照しました。
継続接点の履歴を幾何と分けて扱う考え方は YADE の相互作用モデルとも共通します。
[LAMMPS の負荷分散](https://docs.lammps.org/fix_balance.html) ·
[LAMMPS の近傍リスト](https://docs.lammps.org/stable/Developer_par_neigh.html) ·
[YADE の相互作用モデル](https://yade-dem.org/doc/introduction.html#interactions)

## 時間積分

`dt` は固定です。接触がない場合は kick–drift–kick、接触がある場合は各 step を次の順で進めます。

1. 旧時刻の力で半 step の kick。中間の速度と角速度を保存する。
2. 中間速度で位置、中間角速度で姿勢を進め（drift）、周期境界を適用する。
3. 旧時刻の力でもう半 step の kick を行い、終端の速度を予測する。
4. 新しい接触形状を探す。接線変位は中間の速度と法線で 1 回だけ積分し、
   粘性は予測した終端速度で評価する。
5. 保存した中間速度に戻し、新しい力で最後の半 step の kick を行う。
6. 履歴の増分を 0 として、補正後の整数時刻の速度で力を評価し直す。

接触・滑りの開始と終了の時刻は step 内で補間しないため、`dt` を半分にした計算との収束確認が必要です。

## 姿勢

- 成分の順は `[qw, qx, qy, qz]`（スカラーが先）。粒子に固定した座標系から空間座標系への能動回転です。
- 粒子座標系の原点は球の中心です。角速度は空間座標系で表します。
- 既定の姿勢は `[1, 0, 0, 0]` です。`q` と `−q` は同じ向きですが、時系列を連続に保つため符号は揃えません。

更新は中間角速度から `h = dt ω / 2`、`a = |h|` として

```text
dq   = [cos a, sinc(a) h]
qnew = normalize(dq ⊗ qold)
```

です。空間座標系の角速度なので増分を左から掛けます。小さい a では `sinc(a) = 1 − a²/6` を使います。
一定角速度なら厳密、滑らかに変わる角速度では二次精度です。毎 step 単位化します。

均質な真球では姿勢は力にもトルクにも影響しません。表面の目印の追跡と回転の可視化のために保持しています。
非球形の粒子でも同じ規約で `x_world = x + R(q) x_body` と表面を再構成できますが、
非球形の接触判定・慣性テンソル・回転の運動方程式は実装していません。

## 箱の振動

`[vibration]` では箱と床全体を並進させ、粒子の状態は箱に固定した（回転しない）座標系で解きます。
体積力の加速度を `gravity − a_box(t)` に置き換え、最初の kick は旧時刻、最後の kick は新時刻の値を使います。

```text
u_box(t) = A S(env) sin[2π f (t − start_time)]
S(u)     = 10u³ − 15u⁴ + 6u⁵        # 両端の ramp_cycles 周期にかける包絡線
```

変位・速度・加速度は包絡線の微分も含めて解析的に計算するので、振動の開始と終了で連続に 0 になります。
慣性系の位置と速度は、保存した値に箱の変位と速度を足すと戻ります。

## 車輪

`[wheel]` の車輪は、指定した運動をする質量無限大の壁です。部品はリム（`j = −1`）とグローサー k（`j = −1−k`）で、
粒子と部品の組ごとに接点を作り、床と同じく接線・転がり・MDR の履歴を持ちます。
リムとグローサーの間の角にある粒子は、両方と接点を持ちます。車輪と床は接触しません。

### 形

軸は y 方向で、中心を `Xw = (x, y0, z)`、+y まわりの回転角を `θw` とします。
粒子の中心から車輪の中心（周期軸は最小像。x のほか、周期的な y でも）への差を `d` とし、`ρ = |(dx, dz)|` とします。

```text
リム（width = 0）  φ = ρ − R                         n = (dx, 0, dz)/ρ
リム（width = b）  qr = ρ − R,  qy = |dy| − b/2
                   qr > 0 かつ qy > 0:  φ = √(qr² + qy²)    縁（円）
                   それ以外:            φ = max(qr, qy)     円筒面（qr ≥ qy）か側面
グローサー k       θk = θw + 2πk/N,  er = (cos θk, 0, −sin θk),  et = ey × er
                   半径方向 R/2〜R+h、周方向 ±t/2、y 方向 ±b/2（width = 0 では制限なし）の直方体
```

`φ` は部品の表面までの符号つき距離、`n` はその最近点から粒子の中心への単位法線です（直方体の外では最近点の差の向き）。
`θ = 0` の板は +x、`θ = π/2` の板は −z を向きます。食い込みと腕は床と同じく `δ = Ri − φ`、`li = φ` で、
接点 `xc = xi − φ n` は部品の表面にあります。粒子の中心が部品の中に入る（`φ ≤ 0`）とエラーです。
探索では、中心が軸のまわりの外半径（グローサーの角まで）+ 粒子の半径（+ JKR の引き離し距離）の範囲にない粒子を先に除きます。
車輪に働く力の和も、同じ条件を満たす粒子の接点だけを読みます。

部品が重なる場所で同じ面と二重に接触しないように、次の接点は作りません。

- グローサーの最近点がリムの円柱の内側（軸からの距離が R 未満）にある接点。リムに埋まった板の部分は働きません。
- 有限幅のリムで、縁の最近点がグローサーの帯（周方向 ±t/2）の下にある接点。そこではグローサーの側面がリムの側面を外へ延ばします。

凹の角（リムの円柱面とグローサーの面の間）では 2 つの接点が両方働きます。
凸の継ぎ目（有限幅のリムの縁とグローサーの帯の境）では、接点が一方から他方へ切り替わるときに力が不連続になります。

有効半径は、リムの円柱面で `R* = Ri R/(Ri + R)`（半径 R の球と同じ値）、リムの側面・縁とグローサーの面・稜で `R* = Ri`（平面）です。
球と円柱の楕円接触の Hertz の等価半径は `√(Ri R*)` で、R/Ri = 30 では両者の差は約 1.6% です。
弾性定数は床と同じ `wall_young_modulus` と `wall_poisson_ratio`、有効質量は `mi`、摩擦係数は `wheel.friction` です。
付着は `wheel.adhesion = true` のとき床と同じモデルと引き剥がし力を使います。

### 面の速度

接点での車輪の面の速度を壁の速度とします。

```text
Vc = Vw + Ω ey × (xc − Xw),       ey × (lx, ly, lz) = (lz, 0, −lx)
vn = (vi − Vc)·n,   vt = vi − Vc − vn n − li ωi × n
相対スピン（転がり抵抗）: ωi − Ω ey
```

Ω > 0 で車輪の下端は −x に動き、上端は +x に動きます。滑りのない転がりは `Ω = v/R` です。
接線ばねと転がりばねは、法線の回転に加えて車輪とともに法線まわりに `Ω·n dt` 回します（側面でだけ 0 になりません）。
粒子の中間速度で履歴を積分するのと同じく、ばねの増分には各 step の平均の速度と角速度、粘性には step の終わりの値を使います。

### 運動と反力

前進速度と角速度は `v = speed f(t)`、`Ω = ω f(t)` です。`f` は `start_time` まで 0、そこから `ramp_time` で 1 まで線形に増えます。
`t` は車輪を置いてからの時間です。中心の x と回転角は、各 step でこの速度の厳密な積分だけ進めます（周期軸の x は箱内に戻します）。

`vertical = "load"` では、高さ z を粒子と同じ段階で積分します。

```text
M z'' = Fz − L
1. 旧時刻の Fz で半 step の kick、中間速度で z を進める
2. 旧時刻の Fz で終端速度を予測し、粒子の力の評価に使う
3. 新しい Fz で最後の半 step の kick、補正した速度で力を評価し直す
```

`L` は重さを含む荷重で、重力は別に加えません。`vertical = "fixed"` では z は変わりません。

車輪に働く力とトルクは、接点の力の反作用を接点の順に足したものです。

```text
Fw = −Σ (Fn n + Ft)
Tw = −Σ [(xc − Xw) × (Fn n + Ft) + Mr]       # 中心まわり
```

接点の一覧と力は全ランクで同じなので、車輪の状態はスレッド数とランク数によらず一致します。

## 接触帯電

`[tribocharging]` の `donor_acceptor` は、Zhang, Ozel & Hartzell (2024) の巨視的 donor–acceptor モデルです。
電荷移動の核は `src/tribocharging.f90`（tribocharging-fortran の写し）、接点との接続は `src/grain_tribocharging.f90` です。

粒子 i の表面積を `S_i = 4π r_i²`、サイト数を `S_i / l0²`、残っている donor と acceptor の割合を `p_i`、`s_i`
（論文の `σ_d/σ_tot`、`σ_a/σ_tot`）とします。新しく触れた面積 `ΔA` に対する電荷移動の平均は論文の式 11、
サイトの更新は式 13 です。

```text
A        = area_scale · π a²                           # a: 接触半径（Hertz または JKR）
ΔN_i→j   = α_i→j (ΔA / l0²) p_i s_j                    # i から j へ移る担体の数（式 11）
ΔN_j→i   = α_j→i (ΔA / l0²) p_j s_i
Δq_i     = e (ΔN_j→i − ΔN_i→j),   Δq_j = −Δq_i         # e: 担体の電荷（符号つき）
donor_i −= ΔN_i→j,  acceptor_i −= ΔN_j→i               # j はその逆（式 13）
```

接点の電場による移動確率の増減（式 12）と、絶縁破壊による放電（式 14–16）も論文のとおりです。

```text
E_ij   = (Q_j / R_j² − Q_i / R_i²) / (4π ε0)           # j から i への向きの成分（field = "pair"）
       + Σ_k Q_k (x_c − x_k)·n / (4π ε0 |x_c − x_k|³)  # field = "local": 接点 x_c から cutoff 内の粒子 k
α_i→j  = α [1 − sgn(e) E_ij / E_r],   α_j→i = α [1 + sgn(e) E_ij / E_r]
|E_ij| > E_bd のとき:
  upper:       Δq_i = 4π ε0 R_i² R_j² (E_ij ∓ E_bd) / (R_i² + R_j²)    # 電場を E_bd に戻す
  lower:       Δq_i = (Q_j − Q_i) / 2                                   # 等分
  stochastic:  upper + X (lower − upper),  X は [0,1) の一様乱数
```

放電では donor・acceptor の数は変わりません。`repelling_field = 0`、`breakdown_field = 0` でそれぞれ無効です。

### 論文との違い

- **確率的な移動を選べます（既定）。** 論文の巨視的モデルは決定論的で、ばらつきは放電と境界から生じます。
  `stochastic = true` では、論文の mesoscopic モデルと同じくサイトが一辺 `l` のパッチ（`n = round((l/l0)²)` サイト）
  単位でそろっているとし、`N = ΔA / l²` 個のパッチ対について

  ```text
  K+ , K−  ~ 多項分布(N; p_i s_j, p_j s_i)
  ΔN_i→j ~ 二項分布(n K+, α_i→j),   ΔN_j→i ~ 二項分布(n K−, α_j→i)
  ```

  と抽選します。平均は上の式 11 に一致します。論文の mesoscopic モデルは球面上のパッチを個別に追跡しますが、
  ここでは表面全体の割合から抽選します（球面のパッチを追う版はライブラリの `meso_exchange` にあり、2 粒子の検証用です）。
  `stochastic = false` が論文の巨視的モデルです。
- **面積の数え方の既定が異なります。** 論文は面積が増えた step すべてで交換します（`area_increment = "any_increase"`）。
  既定の `"new_maximum"` は接点ごとに過去の最大面積 `A_used` を持ち、それを超えた分だけ交換します。
  1 回の接近と分離では両者は同じ結果になります。静止した接点で荷重が揺らぐと、`"any_increase"` は同じ場所で交換を繰り返します。
- **確率的な移動では面積を整数個のパッチ単位で消費します。** `N = floor((A − A_used) / l²)`、`A_used += N l²` とし、
  端数は次の step に持ち越します。決定論的な移動は新しい面積をすべて使います。どちらも総量は時間刻みによらず、接触面積の履歴で決まります。
- **移動確率は 0〜1 に切ります。** 式 12 は電場が強いと負や 1 超になるためです。
- **電場に応じた分割。** `repelling_field > 0` のとき、1 step の面積を接点の電場が `0.1 E_r` ほど変わる量ごと
  （最大 64 分割）に分け、分割ごとに確率を評価し直します。論文は 1 step に 1 回だけ評価します。
- **電場は既定では 2 粒子だけ。** 論文の DEM は接点での全電場（近傍粒子の和）を使います。`field = "local"` で同じ扱いになります。
- **床は粒子ではありません。** 論文の壁は表面の 1 割だけが使える粒子（`f_A = 0.1`）で、サイトが減ります。
  GRAIN の床は `floor_donor_fraction`、`floor_acceptor_fraction` の割合を保つ無限の表面で、渡した電荷だけを積算します。
  床との接点の電場は粒子自身（と `"local"` では近傍）の電荷だけで評価し、`lower` の放電では粒子の電荷が 0 になります。
  床に渡った電荷はクーロン力にも電場にも寄与しません。

### クーロン力

`coulomb_force = true` のとき、論文の式 8–9 から遠方の寄与 `E_long` を除いた力を加えます。

```text
F_i = Σ_j  Q_i Q_j (x_i − x_j) / (4π ε0 |x_i − x_j|³),   |x_i − x_j| ≤ cutoff（周期軸は最小像）
```

- 電荷は粒子の中心にある点電荷（表面に一様に分布した球の外側の場）とみなし、分極は入れません。
- `cutoff` の既定は最大半径の 5 倍です。論文はこの距離で、外側の粒子からの力が重力の約 1% になると見積もっています。
- 力は各 step の力の更新（1 step に 2 回）で、その時点の電荷から計算します。電荷の更新は step の最後なので、
  帯電の変化が力に反映されるのは次の step からです。
- 静電エネルギーは運動エネルギーの診断量に含めません。

### 数値法

- 二項分布は、小さい側の期待値が 30 未満なら累積分布の逆変換、それ以上なら正規近似（丸めて範囲内に切る）で引きます。
- 一様乱数は `seed`、粒子 ID の対、周期像、step、分割番号で決まる PCG64 ストリームから引きます。
- 移動する担体の数は、渡す側の donor と受ける側の acceptor の残数を超えません。
- 帯電の更新は各 step の力の更新の後に 1 回だけ行います。初期配置に既にある接点は、計算の開始時に 1 回交換します。

## 実装していないもの

- ねじり抵抗、有限の壁（床以外の平面）、打ち切り距離より遠いクーロン力、BEACH の静電力の読み込み
- 接触帯電での滑り・転がりによる新しい表面の接触、表面上の電荷の位置と分極、非球形剛体の帯電
- 塑性変形、MPI による領域分割
- 車輪と床の接触、車輪の横方向の移動と傾き、車輪の質量・慣性を使った回転の運動（回転は常に指定）
- 非球形粒子は実験的な剛体だけです（[球集合の clump](../guide/rigid-clumps.md)、[level-set 剛体](../guide/levelset-bodies.md)）

今後の予定は [設計と開発の経緯](../design.md#今後) にあります。

## 移植元との違い

`src/grain_contact_law.f90` の線形化、反発係数からの減衰、摩擦の制限は、
高橋さんの 2 次元 DEM（`dem_valid.f90` の `actf_sub`）を出発点にしています（出典は [NOTICE](../../NOTICE)）。
GRAIN では両側の材料から有効弾性率を求め、剛性の固定下限を設けず、線形法線力も幾何学的な食い込みから計算します。
法線・接線の制限は粘性を含む合計に適用し、e < 1 なら減衰を有効にします。
3 次元の接線履歴、非線形 Hertz、周期像、共通接点のトルク、付着、転がり、MDR は新しい実装です。

## 参考文献

- Forward, K. M., Lacks, D. J., & Sankaran, R. M. (2009). Triboelectric charging of lunar regolith simulant. *J. Geophys. Res.*, 114, A10109. https://doi.org/10.1029/2009JA014559
- Grosjean, G., & Waitukaitis, S. (2023). Asymmetries in triboelectric charging: Generalizing mosaic models to different-material samples and sliding contacts. *Phys. Rev. Materials*, 7, 065601. https://doi.org/10.1103/PhysRevMaterials.7.065601
- Zhang, Y., Ozel, A., & Hartzell, C. M. (2024). A macroscopic donor–acceptor-based discrete element model for contact electrification of insulating granular materials. *Powder Technology*, 431, 119029. https://doi.org/10.1016/j.powtec.2023.119029

- Ai, J., Chen, J.-F., Rotter, J. M., & Ooi, J. Y. (2011). Assessment of rolling resistance models in discrete element simulations. *Powder Technology*, 206, 269–282. https://doi.org/10.1016/j.powtec.2010.09.030
- Johnson, K. L., Kendall, K., & Roberts, A. D. (1971). Surface energy and the contact of elastic solids. *Proc. R. Soc. Lond. A*, 324, 301–313. https://doi.org/10.1098/rspa.1971.0141
- Luding, S. (2008). Cohesive, frictional powders: contact models for tension. *Granular Matter*, 10, 235–246. https://doi.org/10.1007/s10035-008-0099-x
- Lyashenko, I. A., & Popov, V. L. (2015). Impact of an elastic sphere with an elastic half space revisited: Numerical analysis based on the method of dimensionality reduction. *Scientific Reports*, 5, 8479. https://doi.org/10.1038/srep08479
- Marshall, J. S. (2009). Discrete-element modeling of particulate aerosol flows. *Journal of Computational Physics*, 228, 1541–1561. https://doi.org/10.1016/j.jcp.2008.10.035
- Maw, N., Barber, J. R., & Fawcett, J. N. (1976). The oblique impact of elastic spheres. *Wear*, 38, 101–114. https://doi.org/10.1016/0043-1648(76)90201-5
- Mindlin, R. D. (1949). Compliance of elastic bodies in contact. *Journal of Applied Mechanics*, 16, 259–268. https://doi.org/10.1115/1.4009973
- Popov, V. L., & Heß, M. (2014). Method of dimensionality reduction in contact mechanics and friction: a users handbook. I. Axially-symmetric contacts. *Facta Universitatis, Series: Mechanical Engineering*, 12, 1–14.
- Tsuji, Y., Tanaka, T., & Ishida, T. (1992). Lagrangian numerical simulation of plug flow of cohesionless particles in a horizontal pipe. *Powder Technology*, 71, 239–250. https://doi.org/10.1016/0032-5910(92)88030-L
- LAMMPS `pair_style granular` の文書: https://docs.lammps.org/pair_granular.html
