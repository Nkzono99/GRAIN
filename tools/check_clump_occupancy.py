#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
"""Check occupancy against a sphere crossing the periodic cell edge."""
import sys,tempfile,json,subprocess
from pathlib import Path
import numpy as np
import trimesh
sys.path.insert(0,str(Path(__file__).resolve().parent))
from analyse_clump_case import analyse
with tempfile.TemporaryDirectory() as d:
 p=Path(d);mesh=trimesh.creation.icosphere(subdivisions=3)
 mesh.export(p/'particle_unit.obj');mesh.export(p/'particle_display.obj')
 grid=mesh.voxelized(.025).fill();np.savez_compressed(p/'occupancy.npz',matrix=grid.matrix,transform=grid.transform)
 (p/'particle.clump').write_text(f'GRAINCLUMP1\n1\n{4*np.pi/3} {8*np.pi/15} {8*np.pi/15} {8*np.pi/15} 1\n0 0 0 1\n')
 (p/'grain.toml').write_text('''[run]
dt=0.000001
steps=0
[domain]
lengths=[0.0006,0.0006,0.0]
periodic_axes=["x","y"]
[particles]
shape_file="particle.clump"
radius=0.0001
density=1.0
positions=[[0.00002,0.0003,0.00015]]
[output]
particles_file="particles.csv"
summary_file="summary.json"
snapshot_prefix="snapshot-"
snapshot_interval=1
''')
 subprocess.run([str(Path(sys.argv[1]).resolve()),p/'grain.toml'],check=True)
 result=analyse(p/'grain.toml',2.0)
 expected=(4*np.pi/3)*.0001**3/(.0006**2*.00025)
 assert abs(result['proxy_union_fraction']/expected-1)<.02,result
 assert abs(result['ct_union_fraction']/expected-1)<.08,result
 assert result['ct_overlap_fraction_of_summed_volume']==0,result
 print('PASS analytic sphere volume, periodic boundary crossing, no double counting',result)
