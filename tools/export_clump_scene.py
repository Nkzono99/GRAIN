#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
"""Export a rigid clump run as OBJ, PNG and a self-contained HTML animation.

Supply an OBJ with equivalent-volume radius 1 in the clump principal frame.
Use particle_display.obj for compact scenes, particle_unit.obj for full CT detail.
Requires the shapes and visualization extras. Run on a compute node.
"""
import argparse
import json
from pathlib import Path
import sys
import tomllib

import numpy as np
import trimesh

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'python'))
from grain_dem.io import read_particles, read_snapshot


def scene_arrays(mesh, packing):
    if packing.orientation is None:
        raise ValueError('Body orientations are required')
    vertices, faces = [], []
    for i, (x, radius, q) in enumerate(zip(packing.position, packing.radius, packing.orientation)):
        rot = trimesh.transformations.quaternion_matrix(q)[:3, :3]
        vertices.append((mesh.vertices @ rot.T * radius + x))
        faces.append(mesh.faces + i * len(mesh.vertices))
    return np.concatenate(vertices), np.concatenate(faces)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('config', type=Path)
    parser.add_argument('--mesh', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--frames', type=int, default=70)
    parser.add_argument('--snapshot', type=Path, help='export a completed snapshot while the run continues')
    args = parser.parse_args()
    config = tomllib.loads(args.config.read_text())
    if not config.get('particles', {}).get('shape_file'):
        parser.error('config must specify particles.shape_file')
    if args.frames < 2:
        parser.error('--frames must be at least 2')
    root = args.config.resolve().parent
    output = config['output']
    preview_time = None
    if args.snapshot:
        packing, _, preview_time = read_snapshot(args.snapshot)
    else:
        packing = read_particles(root / output['particles_file'])
    mesh = trimesh.load(args.mesh, force='mesh', process=False)
    vertices, faces = scene_arrays(mesh, packing)
    args.output.mkdir(parents=True, exist_ok=True)
    trimesh.Trimesh(vertices, faces, process=False).export(args.output / 'packing.obj')
    prefix = root / output.get('snapshot_prefix', 'snapshot-')
    paths = sorted(prefix.parent.glob(prefix.name + '*.bin'))
    if args.snapshot:
        paths = [p for p in paths if p.name <= args.snapshot.name]
    selected = np.unique(np.linspace(0, len(paths)-1, min(args.frames-1, len(paths))).astype(int)) if paths else []
    states = []
    for i in selected:
        state, _, time = read_snapshot(paths[i])
        states.append((state, time))
    summary_path = root / output.get('summary_file', 'summary.json')
    summary = json.loads(summary_path.read_text()) if summary_path.exists() else {}
    if args.snapshot:
        summary = dict(status='snapshot_preview',time_s=preview_time,particles=len(packing.ids))
    states.append((packing, summary.get('time_s', config['run']['dt']*config['run']['steps'])))
    import plotly.graph_objects as go
    def trace(state):
        v, f = scene_arrays(mesh, state)
        return go.Mesh3d(x=v[:,0]*1e6, y=v[:,1]*1e6, z=v[:,2]*1e6,
                        i=f[:,0], j=f[:,1], k=f[:,2], color='#9b9183',
                        flatshading=False, lighting=dict(ambient=.45, diffuse=.8),
                        hoverinfo='skip', name='Apollo 11 CT shape')
    frames = [go.Frame(data=[trace(state)], traces=[0], name=str(i)) for i,(state,_) in enumerate(states)]
    lengths = np.array(config['domain']['lengths'])*1e6
    floor = config['domain'].get('floor_offset', 0)*1e6
    height = max((s.position[:,2]+s.radius*2).max()*1e6 for s,_ in states)
    figure = go.Figure(data=[trace(states[0][0]), go.Mesh3d(
        x=[0,lengths[0],lengths[0],0],y=[0,0,lengths[1],lengths[1]],z=[floor]*4,
        i=[0,0],j=[1,2],k=[2,3],color='#566473',opacity=.4,name='floor')], frames=frames)
    figure.update_layout(title='Apollo 11 measured grain: rigid clump deposition (no adhesion)',
        scene=dict(xaxis=dict(title='x [µm]',range=[-80,lengths[0]+80]),
                   yaxis=dict(title='y [µm]',range=[-80,lengths[1]+80]),
                   zaxis=dict(title='z [µm]',range=[floor-20,height]), aspectmode='data'),
        updatemenus=[dict(type='buttons',buttons=[
            dict(label='Play',method='animate',args=[None,dict(frame=dict(duration=80,redraw=True),fromcurrent=True,transition=dict(duration=0))]),
            dict(label='Pause',method='animate',args=[[None],dict(mode='immediate',frame=dict(duration=0,redraw=False))])])],
        sliders=[dict(steps=[dict(method='animate',args=[[str(i)],dict(mode='immediate',frame=dict(duration=0,redraw=True),transition=dict(duration=0))],
                                label=f'{time:.3f} s') for i,(_,time) in enumerate(states)])])
    figure.write_html(args.output/'rain.html',include_plotlyjs=True,auto_play=False)
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection
    fig=plt.figure(figsize=(8,7)); ax=fig.add_subplot(projection='3d')
    ax.add_collection3d(Poly3DCollection(vertices[faces]*1e6,facecolors='#a39989',linewidths=0,shade=True,
                                       lightsource=matplotlib.colors.LightSource(azdeg=135,altdeg=40)))
    ax.set(xlim=(-50,lengths[0]+50),ylim=(-50,lengths[1]+50),zlim=(floor,max(vertices[:,2])*1e6),
           xlabel='x [µm]',ylabel='y [µm]',zlabel='z [µm]',title=f'Apollo 11 CT shape · {len(packing.ids)} rigid grains')
    ax.set_box_aspect([lengths[0]+100,lengths[1]+100,max(vertices[:,2])*1e6-floor])
    fig.tight_layout(); fig.savefig(args.output/'packing.png',dpi=180); plt.close(fig)
    receipt=dict(particles=len(packing.ids),mesh=str(args.mesh.resolve()),obj_units='metre',
                 triangles_per_particle=len(mesh.faces),frames=len(states),summary=summary,
                 exterior_min_z_m=float(vertices[:,2].min()),
                 note='Measured exterior can extend beyond the inscribed-sphere contact proxy; periodic images are not duplicated.')
    (args.output/'export.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print(json.dumps(receipt,indent=2))

if __name__=='__main__':
    main()
