"""Verify archived results against raw trajectories; run on a compute node."""
import json
from pathlib import Path
import shutil
import sys
import numpy as np
from pem3d.io import read_particles, read_snapshot

root = Path(__file__).resolve().parents[2]
raw = root/'work/vibration30/paired-geometry'
out = root/'validation/vibration30'
comparison = json.loads((out/'comparison.json').read_text())
checks = []
for row in comparison['cases']:
    assert row['status'] == 'geometry_converged', row
    assert row['translational_kinetic_energy_j'] <= 1e-20, row
    assert row['force_ratio'] <= 1e-3 and row['max_overlap_ratio'] <= 1e-3, row
    path = raw/f"seed-{row['seed']}-{row['condition']}"
    final = read_particles(path/'particles.csv')
    snapshots = sorted((path/'snapshots').glob('snapshot-*.bin'))
    previous, _, time = read_snapshot(snapshots[-1])
    displacement = final.position-previous.position
    displacement[:,:2] -= np.rint(displacement[:,:2]/240e-6)*240e-6
    maximum = float(np.max(np.linalg.norm(displacement,axis=1)))
    assert maximum <= 3.5e-9, (path, maximum)
    checks.append(dict(case=path.name, max_center_change_since_last_snapshot_m=maximum,
        last_interval_s=row['time_s']-time, max_spin_rad_s=float(np.linalg.norm(final.omega,axis=1).max()),
        data_bytes=sum(p.stat().st_size for p in path.rglob('*') if p.is_file())))
cost = dict(wall_seconds=[r['wall_seconds'] for r in comparison['cases']],
    total_cpu_seconds=sum(r['user_seconds']+r['system_seconds'] for r in comparison['cases']),
    serial_wall_seconds=sum(r['wall_seconds'] for r in comparison['cases']),
    max_rss_kib=[r['max_rss_kib'] for r in comparison['cases']], checks=checks)
(out/'acceptance.json').write_text(json.dumps(cost,indent=2)+'\n')
logs = out/'verification'
logs.mkdir(exist_ok=True)
for filename in ('geometry-stop.log','geometry-stop-final.log','vibration-contact.log','vibration-viewer.log'):
    shutil.copy2(root/'build/verification'/filename,logs/filename)
sys.path.insert(0,str(root/'tools'))
from visualize_packing import read_trajectory, render_html
viewer = raw/'viewer-seed42'
viewer.mkdir(exist_ok=True)
trajectory = read_trajectory(raw/'seed-42-shaken')
render_html(trajectory,viewer)
html = (viewer/'packing-interactive.html').read_text()
payload = html.split('<script id="trajectory" type="application/json">',1)[1].split('</script>',1)[0]
data = json.loads(payload)
assert data['summary']['status'] == 'geometry_converged'
assert len(data['ids']) == 30 and data['orientations'] is not None
assert len(data['positions']) == len(data['times'])
assert '__TRAJECTORY_JSON__' not in html and '__PLOTLY_JS__' not in html
print(json.dumps(cost,indent=2))
print('viewer:', viewer/'packing-interactive.html', 'frames:', len(data['times']))
