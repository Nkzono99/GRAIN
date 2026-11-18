#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
"""Create a Japanese HTML report, CSV tables, figures and a PDF for a clump study."""
import argparse,csv,html,json
from pathlib import Path
import numpy as np
from render_clumps import read_snapshot
import trimesh
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

GROUPS=['compact','elongated','flat','mixed'];MODES=['low','high','rain']
GJP={'compact':'コンパクト','elongated':'細長い','flat':'扁平','mixed':'24形状混合'}
MJP={'low':'低所一括','high':'高所一括','rain':'逐次投入'}
COLORS=['#2f6a9a','#d28435','#6c8c58','#8d5fa3']


def body_coordination(case):
    with (case/'particles.csv.shapes.csv').open() as f: rows=list(csv.DictReader(f))
    owner={b:int(r['id']) for r in rows for b in range(int(r['first_bead']),int(r['last_bead'])+1)}
    pairs=set();floor=set()
    with (case/'contacts.csv').open() as f:
        for r in csv.DictReader(f):
            i,j=int(r['i']),int(r['j'])
            if j==0:floor.add(owner[i])
            else:pairs.add(tuple(sorted((owner[i],owner[j]))))
    return 2*len(pairs)/len(rows),len(floor)


def main(root,dt_check=None):
    root=root.resolve();assets=root/'report-assets';assets.mkdir(exist_ok=True)
    manifest=json.loads((root/'manifest.json').read_text());library=json.loads((root/'library/library.json').read_text())
    results=[];missing=[]
    for item in manifest:
        path=root/'cases'/item['name']/'result.json'
        if not path.exists():missing.append(item['name']);continue
        result=json.loads(path.read_text())
        if 'metrics' in result:
            coord,floor=body_coordination(path.parent)
            result['metrics'].update(mean_body_coordination=coord,floor_contact_bodies=floor)
        results.append(result)
    good=[r for r in results if r['process_status']=='completed' and 'metrics' in r]
    rows=[]
    for r in good:
        m=r['metrics'];s=m['solver_summary']
        initial=read_snapshot(root/'cases'/r['name']/'snapshot-000000000000.bin')[0]
        rows.append(dict(initial_particles=len(initial.ids),initial_highest_center_um=float(initial.position[:,2].max()*1e6),case=r['name'],group=r['group'],mode=r['mode'],seed=r['seed'],
            solver_status=m['status'],time_s=m['time_s'],particles=m['particles'],
            ct_union_fraction=m['ct_union_fraction'],ct_sum_fraction=m['ct_sum_fraction'],
            proxy_union_fraction=m['proxy_union_fraction'],nominal_fraction=m['nominal_fraction'],
            ct_overlap_fraction=m['ct_overlap_fraction_of_summed_volume'],bed_top_um=m['bed_top_um'],
            kinetic_energy_j=s.get('kinetic_energy_j'),force_ratio=s.get('force_ratio'),
            max_overlap_ratio=s.get('max_overlap_ratio'),mean_body_coordination=m['mean_body_coordination'],
            floor_contact_bodies=m['floor_contact_bodies'],recent_displacement_um=m['recent_rms_displacement_um'],
            rms_speed_m_s=m['rms_speed_m_s'],exterior_min_z_um=m['exterior_min_z_um'],
            solver_wall_seconds=r['solver_wall_seconds']))
    with (root/'summary.csv').open('w',newline='') as f:
        if rows:
            w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    grouped=[]
    for group in GROUPS:
        for mode in MODES:
            rr=[r for r in rows if r['group']==group and r['mode']==mode]
            if not rr:continue
            values=np.array([r['ct_union_fraction'] for r in rr])
            grouped.append(dict(group=group,mode=mode,n=len(rr),mean=values.mean(),sd=values.std(ddof=1) if len(rr)>1 else 0,
                minimum=values.min(),maximum=values.max(),height_mean=np.mean([r['bed_top_um'] for r in rr]),
                proxy_mean=np.mean([r['proxy_union_fraction'] for r in rr]),converged=sum(r['solver_status']=='converged' for r in rr)))
    with (root/'group_summary.csv').open('w',newline='') as f:
        if grouped:
            w=csv.DictWriter(f,fieldnames=list(grouped[0]));w.writeheader();w.writerows(grouped)
    # Parameter sensitivity uses matched shape composition, release mode and seed.
    validation={}
    if dt_check:
        check=Path(dt_check);coarse=next((r for r in rows if r['case']=='compact-low-s11'),None)
        finepath=check/'cases/compact-low-s11/analysis/metrics.json';gridpath=check/'fine-grid/metrics.json'
        if coarse and finepath.exists():
            fine=json.loads(finepath.read_text())
            validation.update(dt_half_ct_union=fine['ct_union_fraction'],
                dt_absolute_difference=abs(fine['ct_union_fraction']-coarse['ct_union_fraction']),
                dt_base_time_s=coarse['time_s'],dt_half_time_s=fine['time_s'],dt_half_status=fine['status'])
            if gridpath.exists():
                grid=json.loads(gridpath.read_text());validation['world_grid_absolute_difference']=abs(grid['ct_union_fraction']-fine['ct_union_fraction'])
    (root/'validation.json').write_text(json.dumps(validation,indent=2)+'\n')
    sensitivity=max(.03,validation.get('world_grid_absolute_difference',0),validation.get('dt_absolute_difference',0))
    contrasts=[]
    for mode in MODES:
        reference={r['seed']:r['ct_union_fraction'] for r in rows if r['group']=='compact' and r['mode']==mode}
        for group in GROUPS[1:]:
            other={r['seed']:r['ct_union_fraction'] for r in rows if r['group']==group and r['mode']==mode}
            seeds=sorted(set(reference)&set(other));diff=np.array([other[s]-reference[s] for s in seeds])
            robust=len(diff)==3 and (np.all(diff>sensitivity) or np.all(diff<-sensitivity))
            contrasts.append(dict(group=group,mode=mode,n=len(diff),paired_differences=diff.tolist(),
                                  mean_difference=float(diff.mean()) if len(diff) else None,consistent_large_difference=bool(robust)))
    (root/'contrasts.json').write_text(json.dumps(contrasts,indent=2)+'\n')
    figures=[]
    fig,axes=plt.subplots(1,3,figsize=(12,4),sharey=True)
    for ax,mode in zip(axes,MODES):
        for g,group in enumerate(GROUPS):
            vals=[r['ct_union_fraction'] for r in rows if r['group']==group and r['mode']==mode]
            if vals:
                ax.bar(g,np.mean(vals),color=COLORS[g],alpha=.6,yerr=np.std(vals,ddof=1) if len(vals)>1 else 0,capsize=4)
                ax.scatter(g+np.linspace(-.13,.13,len(vals)),vals,color='black',s=18,zorder=3)
        ax.set_xticks(range(4),GROUPS,rotation=25);ax.set_title(mode);ax.grid(axis='y',alpha=.2)
    axes[0].set_ylabel('CT occupied union fraction');fig.suptitle('Final finite-time occupancy: mean ± sample SD, 3 seeds')
    fig.tight_layout();fig.savefig(assets/'packing.png',dpi=160);figures.append(fig)
    fig,axes=plt.subplots(1,2,figsize=(12,4))
    for g,group in enumerate(GROUPS):
        rr=[r for r in rows if r['group']==group]
        axes[0].scatter([r['proxy_union_fraction'] for r in rr],[r['ct_union_fraction'] for r in rr],label=group,c=COLORS[g])
        axes[1].scatter([r['bed_top_um'] for r in rr],[max(r['kinetic_energy_j'],1e-30) for r in rr],label=group,c=COLORS[g])
    axes[0].plot([0,1],[0,1],'k--',alpha=.35);axes[0].set(xlabel='Contact-proxy union fraction',ylabel='CT exterior union fraction')
    axes[1].set(xlabel='Bed top [um]',ylabel='Total kinetic energy [J]',yscale='log');axes[1].axhline(1e-19,color='k',linestyle='--',alpha=.35)
    for ax in axes:ax.grid(alpha=.2);ax.legend(fontsize=8)
    fig.tight_layout();fig.savefig(assets/'model-and-motion.png',dpi=160);figures.append(fig)
    fig,axes=plt.subplots(1,3,figsize=(12,4),sharey=True)
    for ax,mode in zip(axes,MODES):
        for g,group in enumerate(GROUPS):
            curves=[];zz=np.arange(1.5,400,3)
            for r in rows:
                if r['group']!=group or r['mode']!=mode:continue
                data=np.genfromtxt(root/'cases'/r['case']/'analysis/profile.csv',delimiter=',',names=True)
                curves.append(np.interp(zz,np.atleast_1d(data['z_um']),np.atleast_1d(data['ct_union_fraction']),left=0,right=0))
            if curves:ax.plot(np.mean(curves,axis=0),zz,label=group,c=COLORS[g])
        ax.set_title(mode);ax.set_xlabel('CT occupied fraction');ax.set_ylim(0,300);ax.grid(alpha=.2)
    axes[0].set_ylabel('Height above floor [um]');axes[-1].legend(fontsize=8)
    fig.tight_layout();fig.savefig(assets/'profiles.png',dpi=160);figures.append(fig)
    fig=plt.figure(figsize=(14,10));source_bias=[]
    for k,meta in enumerate(library):
        ax=fig.add_subplot(4,6,k+1,projection='3d');directory=root/'library'/meta['directory']
        mesh=trimesh.load(directory/'particle_display.obj',force='mesh',process=False)
        coll=Poly3DCollection(mesh.triangles,facecolors=COLORS[GROUPS.index(meta['group'])],linewidths=0,shade=True)
        ax.add_collection3d(coll);ax.set(xlim=(-1.9,1.9),ylim=(-1.9,1.9),zlim=(-1.9,1.9));ax.set_box_aspect((1,1,1));ax.set_axis_off()
        ax.view_init(20,-55);ax.set_title(f"{meta['directory']}\nL/W {meta['L_over_W']:.2f}; W/T {meta['W_over_T']:.2f}\nproxy coverage {meta['fitting']['interior_voxel_coverage']:.0%}",fontsize=8)
        with np.load(directory/'occupancy.npz') as d:
            source_bias.append(float(d['matrix'].sum()*abs(np.linalg.det(d['transform'][:3,:3]))/meta['normalized_volume']-1))
    fig.suptitle('24 measured Apollo 11 grains (equal volume scale)');fig.tight_layout();fig.savefig(assets/'shapes.png',dpi=160);figures.append(fig)
    converged=sum(r['solver_status']=='converged' for r in rows)
    failures=[r for r in results if r['process_status']!='completed']
    with PdfPages(root/'report.pdf') as pdf:
        cover=plt.figure(figsize=(8.27,11.69));cover.text(.08,.92,'Apollo 11 rigid-grain study',fontsize=22)
        lines=[f'{len(rows)}/36 cases completed; {converged} satisfied strict rest criteria.',
               '24 measured shapes; 4 shape pools x 3 release modes x 3 seeds.',
               '24 bodies/case; equivalent diameter 70 um; lunar gravity 1.62 m/s².',
               'Hertz/Mindlin; E=1e7 Pa; density=3000 kg/m³; no adhesion.',
               '24 contact spheres/body; principal inertia from the measured CT mesh.',
               'Packing metric: occupied union / (periodic area x CT exterior bed height).',
               'Distinguish final finite-time occupancy from equilibrium packing.',
               f'Voxel grid3 um; source voxel volume bias {min(source_bias):.1%} to {max(source_bias):.1%}.',
               f'Proxy coverage: {min(m["fitting"]["interior_voxel_coverage"] for m in library):.1%} to '+
               f'{max(m["fitting"]["interior_voxel_coverage"] for m in library):.1%}.',
               'These approximations prevent calibrated lunar-material conclusions.',
               'See report.html for Japanese interpretation and all 36 MP4 links.',
               'Source: NIST DOI 10.18434/mds2-3043.']
        cover.text(.08,.83,'\n\n'.join(lines),fontsize=11,va='top',wrap=True);pdf.savefig(cover);plt.close(cover)
        for fig in figures:pdf.savefig(fig,bbox_inches='tight')
    for fig in figures:plt.close(fig)
    highest=max(grouped,key=lambda r:r['mean']) if grouped else None
    lowest=min(grouped,key=lambda r:r['mean']) if grouped else None
    robust_count=sum(c['consistent_large_difference'] for c in contrasts)
    def row_html(values):return '<tr>'+''.join('<td>'+html.escape(str(v))+'</td>' for v in values)+'</tr>'
    groups_html=''.join(row_html([GJP[g['group']],MJP[g['mode']],g['n'],f"{g['mean']:.3f} ± {g['sd']:.3f}",f"{g['proxy_mean']:.3f}",f"{g['height_mean']:.1f}",f"{g['converged']}/{g['n']}"]) for g in grouped)
    case_html=''
    for item in manifest:
        case=root/'cases'/item['name'];match=next((r for r in rows if r['case']==item['name']),None)
        text='未完了' if match is None else f"φ_CT={match['ct_union_fraction']:.3f}; φ_proxy={match['proxy_union_fraction']:.3f}; h={match['bed_top_um']:.1f} µm; {match['solver_status']}"
        video=f'<video controls preload="none" poster="cases/{item["name"]}/movie.png" src="cases/{item["name"]}/movie.mp4"></video>' if (case/'movie.mp4').exists() else '<p>動画未生成</p>'
        case_html+=f'<article><h3>{html.escape(item["name"])}</h3><p>{text}</p>{video}<p><a href="cases/{item["name"]}/grain.toml">入力</a> · <a href="cases/{item["name"]}/analysis/metrics.json">数値</a> · <a href="cases/{item["name"]}/movie.mp4">MP4</a></p></article>'
    coverage=[m['fitting']['interior_voxel_coverage'] for m in library]
    headline=(f"平均占有率の最大は{GJP[highest['group']]}・{MJP[highest['mode']]}の{highest['mean']:.3f}、"
              f"最小は{GJP[lowest['group']]}・{MJP[lowest['mode']]}の{lowest['mean']:.3f}でした。") if highest else '結果集計待ちです。'
    sensitivity_text=html.escape(json.dumps(validation,ensure_ascii=False,indent=2))
    document=f'''<!doctype html><html lang="ja"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Apollo実測粒子・36ケース比較</title><style>
body{{font:16px/1.75 system-ui,sans-serif;color:#213044;background:#f5f7fa;max-width:1200px;margin:auto;padding:32px}}
h1,h2,h3{{line-height:1.35}}h2{{margin-top:2.5em}}a{{color:#146aa5}}.lead,article{{background:white;border:1px solid #dde3eb;padding:22px;border-radius:12px}}
.grid{{display:grid;grid-template-columns:repeat(auto-fit,minmax(320px,1fr));gap:18px}}video,img{{max-width:100%;height:auto}}table{{border-collapse:collapse;width:100%;font-size:14px;background:white}}td,th{{padding:8px;border-bottom:1px solid #dde3eb;text-align:left}}code,pre{{background:#eaf0f6;padding:4px}}.scroll{{overflow:auto}}.note{{border-left:4px solid #d89a36;padding-left:16px}}
</style><h1>Apollo実測粒子の形状・投入条件比較</h1><p>作成日: 2026-11-18 · GRAINの非球形剛体モデル · <a href="report.pdf">図版PDF</a> · <a href="apollo-study-report.zip">報告書・動画一式ZIP</a> · <a href="summary.csv">全ケースCSV</a> · <a href="group_summary.csv">条件別CSV</a></p>
<div class="lead"><p><strong>{len(rows)}/36ケースの計算・解析・動画生成が完了。厳密な静止判定を満たしたのは{converged}ケースです。</strong></p><p>{headline}</p>
<p>これは選んだ形状・接触近似・有限粒子数での結果です。実測形状の接触代理球による内部被覆率が{min(coverage):.0%}–{max(coverage):.0%}と幅広く、実月面物質の平衡充填率や粒形だけの効果としては断定できません。</p></div>
<h2>1. 比較した条件</h2><p>NISTのApollo 11試料10084から、閉じた単一粒子のCT表面を24個取得しました。表のL/WとW/Tで、コンパクト（L/T&lt;1.6）、細長い（L/W&gt;1.45かつW/T&lt;1.55）、扁平（W/T&gt;1.5かつL/W&lt;1.45）に分け、各8形状を使用しています。鉱物や存在比の分類ではありません。元の等価直径20–110 µmの候補から選び、計算では全て等価直径70 µmに揃えました。</p>
<p>各形状群8個を各3粒子ずつ使う3条件と、全24形状を1粒子ずつ使う混合条件の計4構成です。各ケース24粒子。形状構成4条件×投入方式3条件×seed（11,42,73）3通り＝36ケースです。同じ構成内では形状の数を固定し、seedで挿入順・位置・姿勢を変えました。</p>
<table><tr><th>項目</th><th>設定</th></tr><tr><td>重力・密度</td><td>1.62 m/s²、3000 kg/m³（一様密度）</td></tr><tr><td>領域</td><td>x/y 280 µm周期、固定床、上方開放</td></tr><tr><td>接触</td><td>24球/剛体、Hertz/Mindlin、E=10⁷ Pa、ν=.25、反発係数.5、摩擦.5、付着なし</td></tr><tr><td>質量・回転</td><td>実測CT体積と主慣性。代理球の重複体積は質量に加算しない</td></tr><tr><td>低所／高所一括</td><td>包絡球で非重複配置、初期高さオフセット50／200 µm</td></tr><tr><td>逐次投入</td><td>2 ms間隔。既存粒子の最高包絡位置より50 µm上へ投入するため、固定高さのノズルではない</td></tr><tr><td>時間</td><td>dt=2 µs、最大0.24 s。静止判定を満たせば早期終了</td></tr></table>
<p class="note">初期配置は各形状群の最大包絡半径を使う格子生成です。24粒子の一括投入でも、上側の粒子は積層した初期格子に置かれます。50／200 µmは全粒子の高さではなく最下層のオフセットです。群ごとに包絡半径が違い、初期配置や逐次投入高さも変わるため、群間の差には粒形と初期配置の両方が含まれます。純粋な粒形効果を切り分けるには共通の初期配置で追加比較が必要です。</p>
<img src="report-assets/shapes.png" alt="24形状の等体積比較と代理球の被覆率">
<h2>2. 充填率とばらつき</h2><p>評価領域を床から実測外形の最高点までとし、その中の占有体積を周期セル面積×高さで割っています。飛翔粒子が残ると分母が大きくなるため、低い値が材料固有の疎な充填を意味するとは限りません。実測外形の合併（φ_CT）、外形の体積和、接触代理球の合併（φ_proxy）、元メッシュ体積からの名目値を別々に保存しました。</p>
<img src="report-assets/packing.png" alt="条件別の占有率、3seed平均と標準偏差"><div class="scroll"><table><tr><th>形状構成</th><th>投入</th><th>n</th><th>φ_CT 平均±標本SD</th><th>φ_proxy 平均</th><th>高さ平均 µm</th><th>静止</th></tr>{groups_html}</table></div>
<p>誤差棒は3seedの標本標準偏差であり、95%信頼区間ではありません。事前に絶対差0.03を小さな差の目安とし、格子・時間刻み感度も上回って3seed全てが同符号の差を示す場合だけ、一貫した条件差として扱いました。コンパクト群との比較9組のうち、この数値上の基準を満たしたのは{robust_count}組です。ただし接触近似の系統差があるため、物理的な粒形効果の確証とは扱いません。</p>
<img src="report-assets/profiles.png" alt="高さ方向の占有率分布">
<h2>3. 沈降状態とモデルの限界</h2><p>静止条件は全運動エネルギー≤10⁻¹⁹ J、力・トルク残差比≤0.01、代理球の最大重なり比≤0.01を10回連続で満たすことです。<code>max_steps</code>は最大時刻まで完走したことを表し、静止ではありません。CSVには末尾10 ms程度の重心変位、残留エネルギー、外形の床への侵入、剛体間の平均配位数も含めています。</p>
<img src="report-assets/model-and-motion.png" alt="接触モデルとの差と残留運動"><p class="note">代理球は実測外形の細かな突起を省略しているため、外形同士や床との交差が残ります。外形和と合併の差は交差量の指標です。Young率は軟化した計算用の値で、付着力は含めていません。24粒子・少数層・周期セルでの探索であり、実レゴリスの凝集性、粒径分布、鉱物組成、バルク極限を再現したものではありません。</p>
<h2>4. 検証と数値感度</h2><p>一球clumpと真球の一致、非等方自由回転、衝突時の全運動量・角運動量保存、可変球数を持つ混合形状、逐次投入時の形状ID保持、入力矛盾の拒否を確認しました。占有率解析は周期境界をまたぐ既知体積の球でも検証し、接触球合併の体積誤差は2%未満でした。</p>
<p>世界座標の標本格子は3 µmです。実測形状を予めボクセル化した段階でも体積差があり、このライブラリでは元メッシュ体積に対し{min(source_bias):+.1%}–{max(source_bias):+.1%}でした。世界座標格子を細かくしてもこの誤差は消えません。下記の単一条件の追加検証だけで全36条件の時間刻み独立性を保証するものではありません。</p><pre>{sensitivity_text}</pre>
<h2>5. 全ケースのMP4と入力</h2><p>色は形状IDです。左は全落下領域（軸の縮尺を変更）、右は床近傍です。記録済みsnapshotの姿勢を使い、フレーム間は直前の記録を保持しています。</p>
<p><a href="overview-seed42.mp4">seed42の12条件比較MP4（物理時間0–0.24秒を同期）</a></p><div class="grid">{case_html}</div>
<h2>6. 再現性・出典</h2><p>出典: <a href="https://doi.org/10.18434/mds2-3043">NIST 3D shape and size data for 10084 and 14163 lunar regolith particles</a>。元STLのSHA-256、面の反転、重心移動、慣性主軸、選定形状、接触近似は <a href="library/library.json">library.json</a> と各形状のprovenance.jsonに記録しています。各ケースのTOML、solver.log、CSV、snapshot、実行バイナリ、source、実行時スクリプトも同じ研究ディレクトリにあります。</p>
<p>ジョブ: 26975950。各ケースのプロセス上限600秒、12並列。RunHandで公開したディレクトリはシンボリックリンクのため、移動時は隠れたbackingディレクトリも保持するか、リンクを実体化してコピーしてください。</p>
<p>未完了: {html.escape(', '.join(missing) or 'なし')}。失敗: {html.escape('; '.join(r['name']+': '+r.get('error','') for r in failures) or 'なし')}。</p></html>'''
    (root/'report.html').write_text(document)
    print(json.dumps(dict(completed=len(rows),converged=converged,missing=missing,failures=len(failures),validation=validation),indent=2))

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('root',type=Path);p.add_argument('--dt-check',type=Path)
    a=p.parse_args();main(a.root,a.dt_check)
