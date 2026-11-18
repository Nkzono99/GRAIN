#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
"""Prepare and execute a bounded 36-case Apollo clump study; use compute nodes."""
import argparse,concurrent.futures,csv,json,os,subprocess,time
from pathlib import Path
import numpy as np
from render_clumps import render
from analyse_clump_case import analyse


def prepare(root,dt=2e-6,end_time=.18):
    library=json.loads((root/'library/library.json').read_text())
    if len(library)!=24: raise ValueError('Study requires 24 measured shapes')
    manifest=[]
    for group in ['compact','elongated','flat','mixed']:
        shapes=[m for m in library if group=='mixed' or m['group']==group]
        for mode in ['low','high','rain']:
            for seed in [11,42,73]:
                name=f'{group}-{mode}-s{seed}';case=root/'cases'/name;case.mkdir(parents=True,exist_ok=False)
                files=['../../library/'+m['directory']+'/particle.clump' for m in shapes]
                ids=np.tile(np.arange(1,len(shapes)+1),24//len(shapes))
                np.random.default_rng(seed).shuffle(ids)
                height=2e-4 if mode=='high' else 5e-5
                config=f'''# 24 measured rigid grains; SI. See campaign PLAN.md.
[run]
dt={dt}
steps={round(end_time/dt)}
[domain]
gravity=[0.0,0.0,-1.62]
lengths=[0.00028,0.00028,0.0]
periodic_axes=["x","y"]
floor_offset=0.0
[particles]
shape_files={json.dumps(files)}
shape_ids={json.dumps(ids.tolist())}
count=24
radius=0.000035
density=3000.0
[material]
young_modulus=1e7
poisson_ratio=0.25
[contact]
normal="hertz"
tangential="mindlin"
restitution=0.5
friction=0.5
[rolling]
model="none"
[adhesion]
model="none"
[deposition]
mode="{'rain' if mode=='rain' else 'settle'}"
seed={seed}
height={height}
interval=0.002
kinetic_scope="total"
kinetic_tolerance=1e-19
force_tolerance=0.01
overlap_tolerance=0.01
check_interval=1000
quiet_checks=10
[output]
particles_file="particles.csv"
contacts_file="contacts.csv"
summary_file="summary.json"
diagnostics_file="diagnostics.csv"
snapshot_prefix="snapshot-"
snapshot_interval={round(.001/dt)}
'''
                (case/'grain.toml').write_text(config)
                item=dict(name=name,group=group,mode=mode,seed=seed,shape_directories=[m['directory'] for m in shapes],
                          source_native_radii_m=[m['source_equivalent_radius_m'] for m in shapes],dt=dt,end_time=end_time)
                (case/'case.json').write_text(json.dumps(item,indent=2)+'\n');manifest.append(item)
    (root/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')


def run_case(task):
    root,item,timeout=task;root=Path(root);case=root/'cases'/item['name'];start=time.monotonic()
    result=dict(**item,process_status='unknown')
    try:
        with (case/'solver.log').open('w') as log:
            r=subprocess.run([root/'bin/grain-sim',case/'grain.toml'],stdout=log,stderr=subprocess.STDOUT,timeout=timeout)
        result['returncode']=r.returncode;result['process_status']='completed' if r.returncode==0 else 'failed'
        result['solver_wall_seconds']=time.monotonic()-start
        if r.returncode==0:
            result['metrics']=analyse(case/'grain.toml')
            result['movie']=render(case/'grain.toml',case/'movie.mp4',fps=20,seconds=6)
        else: result['error']=(case/'solver.log').read_text()[-1500:]
    except subprocess.TimeoutExpired:
        result['process_status']='timeout';result['error']=f'Solver exceeded {timeout} seconds'
    except Exception as exc:
        result['process_status']='postprocess_failed';result['error']=repr(exc)
    result['wall_seconds']=time.monotonic()-start
    (case/'result.json').write_text(json.dumps(result,indent=2)+'\n')
    return result


def execute(root,workers,timeout):
    manifest=json.loads((root/'manifest.json').read_text())
    tasks=[(str(root.resolve()),item,timeout) for item in manifest]
    results=[]
    with concurrent.futures.ProcessPoolExecutor(max_workers=workers) as pool:
        for result in pool.map(run_case,tasks):
            results.append(result)
            print(result['name'],result['process_status'],round(result['wall_seconds'],1),flush=True)
            (root/'results.json').write_text(json.dumps(results,indent=2)+'\n')
    return results

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('action',choices=['prepare','run'])
    p.add_argument('root',type=Path);p.add_argument('--workers',type=int,default=12);p.add_argument('--timeout',type=int,default=600)
    p.add_argument('--dt',type=float,default=2e-6);p.add_argument('--end-time',type=float,default=.18)
    a=p.parse_args()
    if a.action=='prepare': prepare(a.root,a.dt,a.end_time)
    else: execute(a.root,a.workers,a.timeout)
