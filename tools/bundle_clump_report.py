#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
"""Archive the report, movies, input geometry and metrics without large snapshots."""
import argparse,hashlib,json,shutil,zipfile,sys
from pathlib import Path

def main(root):
    repo=Path(__file__).resolve().parents[1]
    sys.path.insert(0,str(repo/'python'))
    from grain_dem.regolith import catalog
    from grain_dem.shape_conversion import nist_metadata, write_nist_notices
    known={item['original_sha256']:item for item in catalog()}
    write_nist_notices(root/'library')
    library=[]
    for path in sorted((root/'library').glob('*/provenance.json')):
        meta=json.loads(path.read_text())
        if meta.get('dataset_doi')!='10.18434/mds2-3043':raise ValueError('Not the NIST dataset: '+str(path))
        date=meta.get('modification_date') or known.get(meta['original_sha256'],{}).get('modification_date')
        if not date:raise ValueError('Missing conversion date: '+str(path))
        meta=nist_metadata(meta,date)
        path.write_text(json.dumps(meta,indent=2)+'\n')
        library.append(dict(directory=path.parent.name,**meta))
    (root/'library/library.json').write_text(json.dumps(library,indent=2)+'\n')
    manifest=json.loads((root/'manifest.json').read_text())
    for item in manifest:
        case=root/'cases'/item['name'];result=json.loads((case/'result.json').read_text())
        if result['process_status']!='completed':raise ValueError('Unfinished case: '+item['name'])
        if not (case/'movie.mp4').stat().st_size>1000:raise ValueError('Missing video: '+item['name'])
    # The initial scripts/ snapshot is retained; latest report-only tools are separate.
    analysis_tools=root/'analysis-tools';analysis_tools.mkdir(exist_ok=True)
    for name in ['report_clump_study.py','montage_clump_study.py','analyse_clump_case.py','render_clumps.py','bundle_clump_report.py']:
        shutil.copy2(repo/'tools'/name,analysis_tools/name)
    for name in ['LICENSE','NOTICE']:
        shutil.copy2(repo/name,root/'source'/name)
    shutil.copytree(repo/'LICENSES',root/'source/LICENSES',dirs_exist_ok=True)
    (root/'READ_REPORT.txt').write_text('Apollo grain comparison, 2026-11-18\nOpen report.html after extracting this entire archive.\n'
        '36 movies are under cases/<case>/movie.mp4; overview-seed42.mp4 aligns 12 cases in physical time.\n'
        'summary.csv and group_summary.csv contain all measured occupancy metrics.\n'
        'Initial and last12 snapshots are included; full trajectories and the native executable remain in the full study directory.\n'
        'library/ contains normalized OBJ geometry, clump files and source provenance.\n'
        'Retain library/LICENSE.txt, library/CITATION.txt and provenance.json when reusing the models.\n'
        'Do not treat a max_steps result as a static equilibrium. Read the approximation limits in report.html.\n')
    names=['report.html','report.pdf','summary.csv','group_summary.csv','validation.json','contrasts.json',
           'manifest.json','PLAN.md','READ_REPORT.txt','overview-seed42.mp4','overview-seed42.json']
    files=[root/n for n in names]
    for subdir in ['report-assets','library','source','analysis-tools']:
        files.extend(p for p in (root/subdir).rglob('*') if p.is_file())
    for item in manifest:
        case=root/'cases'/item['name']
        files.extend(case/n for n in ['movie.mp4','movie.png','movie.json','grain.toml','case.json','result.json',
            'summary.json','solver.log','particles.csv','particles.csv.shapes.csv','contacts.csv','diagnostics.csv'])
        snapshots=sorted(case.glob('snapshot-*.bin'))
        files.extend(sorted(set(snapshots[:1]+snapshots[-12:])))
        files.extend(p for p in (case/'analysis').glob('*') if p.is_file())
    receipt={str(p.relative_to(root)):hashlib.sha256(p.read_bytes()).hexdigest() for p in files}
    (root/'report-sha256.json').write_text(json.dumps(receipt,indent=2)+'\n');files.append(root/'report-sha256.json')
    destination=root/'apollo-study-report.zip'
    with zipfile.ZipFile(destination,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=6) as z:
        for path in files:
            z.write(path,path.relative_to(root),compress_type=zipfile.ZIP_STORED if path.suffix=='.mp4' else zipfile.ZIP_DEFLATED)
    with zipfile.ZipFile(destination) as z:
        bad=z.testzip()
        if bad:raise ValueError('Archive CRC failure: '+bad)
    print(json.dumps(dict(archive=str(destination),bytes=destination.stat().st_size,files=len(files),cases=len(manifest)),indent=2))

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('root',type=Path);a=p.parse_args();main(a.root.resolve())
