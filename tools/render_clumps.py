#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
"""Render measured rigid-body shapes to MP4 from recorded orientations.

Supports shape_file and shape_files/shape_ids. A partial run is explicitly
labelled; no final CSV is needed. Use on a compute node.
"""
import argparse
import json
from pathlib import Path
import sys
import tomllib
import numpy as np
import trimesh
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'python'))
from grain_dem.io import read_snapshot, read_particles


def load_scene(config_path, mesh_override=None):
    config_path=Path(config_path).resolve();root=config_path.parent
    cfg=tomllib.loads(config_path.read_text())
    paths=cfg['particles'].get('shape_files') or [cfg['particles']['shape_file']]
    meshes=[]
    for path in paths:
        mesh_path=Path(mesh_override) if mesh_override else (root/path).parent/'particle_display.obj'
        meshes.append(trimesh.load(mesh_path,force='mesh',process=False))
    prefix=root/cfg['output'].get('snapshot_prefix','snapshot-')
    files=sorted(prefix.parent.glob(prefix.name+'*.bin'))
    frames=[read_snapshot(path) for path in files]
    if not frames: raise ValueError('No completed snapshots')
    summary_path=root/cfg['output'].get('summary_file','summary.json')
    summary=json.loads(summary_path.read_text()) if summary_path.exists() else {'status':'partial_run'}
    final_path=root/cfg['output']['particles_file']
    if summary_path.exists() and final_path.exists() and summary['time_s']>frames[-1][2]+1e-12:
        frames.append((read_particles(final_path),summary['steps'],summary['time_s']))
    ids=cfg['particles'].get('shape_ids')
    if ids is None: ids=[1+i%len(meshes) for i in range(max(len(f[0].ids) for f in frames))]
    return cfg,meshes,np.array(ids)-1,frames,summary


def triangles(meshes,shape_ids,packing):
    values=[];colors=[]
    for body_id,x,r,q in zip(packing.ids,packing.position,packing.radius,packing.orientation):
        shape_id=shape_ids[body_id-1];mesh=meshes[shape_id]
        rot=trimesh.transformations.quaternion_matrix(q)[:3,:3]
        v=(mesh.vertices@rot.T*r+x)*1e6
        values.append(v[mesh.faces]);colors.extend([shape_id]*len(mesh.faces))
    return np.concatenate(values),np.array(colors)


def render(config,output,mesh=None,fps=20,seconds=6):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.animation import FFMpegWriter
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection
    import imageio_ffmpeg
    plt.rcParams['animation.ffmpeg_path']=imageio_ffmpeg.get_ffmpeg_exe()
    cfg,meshes,shape_ids,frames,summary=load_scene(config,mesh)
    length=np.array(cfg['domain']['lengths'])*1e6
    floor=cfg['domain'].get('floor_offset',0)*1e6
    top=max((f[0].position[:,2]+f[0].radius*2).max()*1e6 for f in frames)
    bed_top=min(top,450)
    fig=plt.figure(figsize=(10,6),facecolor='#f6f7f9')
    full=fig.add_subplot(1,2,1,projection='3d');bed=fig.add_subplot(1,2,2,projection='3d')
    palette=plt.colormaps['tab20'](np.linspace(0,1,max(2,len(meshes))))
    collections=[]
    for ax,zmax in [(full,top),(bed,bed_top)]:
        ax.set(xlim=(-40,length[0]+40),ylim=(-40,length[1]+40),zlim=(floor-15,zmax),
               xlabel='x [um]',ylabel='y [um]',zlabel='z [um]')
        ax.set_box_aspect((1,1,1.25 if ax is full else 1))
        ax.view_init(24,-58);ax.tick_params(labelsize=7)
        ax.add_collection3d(Poly3DCollection([[[0,0,floor],[length[0],0,floor],[length[0],length[1],floor],[0,length[1],floor]]],
                           facecolors='#adb7c4',alpha=.3))
        coll=Poly3DCollection([],linewidths=0);ax.add_collection3d(coll);collections.append(coll)
    full.set_title('Full fall column (scaled axes)',fontsize=10)
    bed.set_title('Bed close-up',fontsize=10)
    title=fig.suptitle('',fontsize=12)
    fig.text(.5,.02,'Measured CT exterior; multi-sphere contacts; no adhesion. Color = shape ID.',ha='center',fontsize=9)
    fig.subplots_adjust(left=.01,right=.97,bottom=.08,top=.87,wspace=.12)
    times=np.array([f[2] for f in frames])
    targets=np.linspace(times[0],times[-1],max(2,round(seconds*fps)))
    selected=np.searchsorted(times,targets,side='right')-1
    output=Path(output);output.parent.mkdir(parents=True,exist_ok=True)
    writer=FFMpegWriter(fps=fps,codec='libx264',bitrate=2200,
                       extra_args=['-pix_fmt','yuv420p','-threads','1','-movflags','+faststart'])
    last=-1
    with writer.saving(fig,str(output),dpi=100):
        for index in selected:
            packing,step,t=frames[index]
            if index!=last:
                tris,cids=triangles(meshes,shape_ids,packing)
                # Simple directional lighting, recomputed from current triangles.
                normals=np.cross(tris[:,1]-tris[:,0],tris[:,2]-tris[:,0])
                normals/=np.maximum(np.linalg.norm(normals,axis=1)[:,None],1e-30)
                light=.42+.58*np.maximum(0,normals@np.array([-.4,-.4,.824621]))
                colors=palette[cids].copy();colors[:,:3]*=light[:,None]
                collections[0].set_verts(tris);collections[0].set_facecolor(colors)
                near=tris[:,:,2].min(axis=1)<=bed_top
                collections[1].set_verts(tris[near]);collections[1].set_facecolor(colors[near])
                title.set_text(f'{Path(config).parent.name}  |  t={t:.4f} s  |  N={len(packing.ids)}  |  {summary["status"]}')
                last=index
            writer.grab_frame()
    fig.savefig(output.with_suffix('.png'),dpi=120);plt.close(fig)
    receipt=dict(config=str(Path(config).resolve()),mp4=str(output.resolve()),fps=fps,frames=len(selected),
                 seconds=len(selected)/fps,last_simulation_time_s=float(times[-1]),status=summary['status'],
                 shapes=len(meshes),particles=len(frames[-1][0].ids),sampling='hold last recorded snapshot; no invented motion')
    output.with_suffix('.json').write_text(json.dumps(receipt,indent=2)+'\n')
    return receipt

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('config',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--mesh',type=Path);p.add_argument('--fps',type=int,default=20)
    p.add_argument('--seconds',type=float,default=6)
    a=p.parse_args()
    if a.fps<1 or a.seconds<=0: p.error('fps and seconds must be positive')
    print(json.dumps(render(a.config,a.output,a.mesh,a.fps,a.seconds),indent=2))
