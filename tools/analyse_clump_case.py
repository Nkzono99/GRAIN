#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
"""Voxel union occupancy for measured clumps, with periodic x/y and fixed floor.

Samples voxel centres in world coordinates; inverse-rotates into each measured
shape's filled voxel grid. Reports CT union, CT sum, and contact-proxy union
separately. This prevents double counting overlapping clump member spheres.
"""
import argparse,csv,json
from pathlib import Path
import numpy as np
import trimesh
from render_clumps import load_scene,triangles


def analyse(config,spacing_um=3.0,output=None):
    cfg,meshes,shape_ids,frames,summary=load_scene(config)
    root=Path(config).resolve().parent
    p=frames[-1][0];time=frames[-1][2]
    paths=cfg['particles'].get('shape_files') or [cfg['particles']['shape_file']]
    grids=[];proxies=[];volumes=[]
    for path in paths:
        directory=(root/path).parent
        with np.load(directory/'occupancy.npz') as data:
            grids.append((data['matrix'].copy(),np.linalg.inv(data['transform'])))
        values=(root/path).read_text().splitlines()
        props=np.fromstring(values[2],sep=' ');volumes.append(props[0])
        proxies.append(np.loadtxt(root/path,skiprows=3,ndmin=2))
    # Full measured mesh extents, not the display decimation, set the denominator.
    full=[]
    for path in paths: full.append(trimesh.load((root/path).parent/'particle_unit.obj',force='mesh',process=False))
    vertex_extents=[]
    for body_id,x,r,q in zip(p.ids,p.position,p.radius,p.orientation):
        m=full[shape_ids[body_id-1]];R=trimesh.transformations.quaternion_matrix(q)[:3,:3]
        v=m.vertices@R.T*r+x;vertex_extents.append((v.min(axis=0),v.max(axis=0)))
    floor=cfg['domain'].get('floor_offset',0);L=np.array(cfg['domain']['lengths'])
    top=max(v[1][2] for v in vertex_extents)
    nx,ny=np.ceil(L[:2]/(spacing_um*1e-6)).astype(int)
    dx,dy=L[0]/nx,L[1]/ny;dz=spacing_um*1e-6
    nz=max(1,int(np.ceil((top-floor)/dz)))
    if nx*ny*nz>150_000_000: raise ValueError('Voxel extent too large for bounded analysis')
    count=np.zeros((nx,ny,nz),dtype=np.uint16);proxy_count=np.zeros_like(count)
    for body_id,x,r,q,(lo,hi) in zip(p.ids,p.position,p.radius,p.orientation,vertex_extents):
        sid=shape_ids[body_id-1];matrix,inverse=grids[sid];beads=proxies[sid]
        R=trimesh.transformations.quaternion_matrix(q)[:3,:3]
        # Include both CT surface and proxy envelope.
        bc=beads[:,:3]@R.T*r+x;br=beads[:,3]*r
        lo=np.minimum(lo,(bc-br[:,None]).min(axis=0));hi=np.maximum(hi,(bc+br[:,None]).max(axis=0))
        lower=np.floor((lo-[0,0,floor])/[dx,dy,dz]).astype(int)-1
        upper=np.ceil((hi-[0,0,floor])/[dx,dy,dz]).astype(int)+1
        lower[2]=max(0,lower[2]);upper[2]=min(nz-1,upper[2])
        ix=np.arange(lower[0],upper[0]+1);iy=np.arange(lower[1],upper[1]+1);iz=np.arange(lower[2],upper[2]+1)
        if not len(iz): continue
        ii=np.stack(np.meshgrid(ix,iy,iz,indexing='ij'),axis=-1).reshape(-1,3)
        world=(ii+.5)*[dx,dy,dz]+[0,0,floor]
        local=(world-x)@R/r
        grid_index=np.rint(local@inverse[:3,:3].T+inverse[:3,3]).astype(int)
        valid=np.all((grid_index>=0)&(grid_index<np.array(matrix.shape)),axis=1)
        solid=np.zeros(len(ii),bool);solid[valid]=matrix[tuple(grid_index[valid].T)]
        proxy=np.zeros(len(ii),bool)
        for center,radius in zip(beads[:,:3],beads[:,3]):
            proxy|=np.sum((local-center)**2,axis=1)<=radius**2
        wrapped=ii.copy();wrapped[:,0]%=nx;wrapped[:,1]%=ny
        np.add.at(count,tuple(wrapped[solid].T),1)
        np.add.at(proxy_count,tuple(wrapped[proxy].T),1)
    # Last layer has its actual thickness, not a padded box denominator.
    zweights=np.minimum(dz,np.maximum(0,top-(floor+np.arange(nz)*dz)))
    union=(count>0).sum(axis=(0,1))*dx*dy
    summed=count.sum(axis=(0,1))*dx*dy
    proxy_union=(proxy_count>0).sum(axis=(0,1))*dx*dy
    area=L[0]*L[1];denom=area*(top-floor)
    union_volume=float(union@zweights);sum_volume=float(summed@zweights)
    proxy_volume=float(proxy_union@zweights)
    nominal=float(sum(volumes[shape_ids[pid-1]]*r**3 for pid,r in zip(p.ids,p.radius)))
    # Frame-to-frame motion is an additional finite-time diagnostic.
    prior=min(frames,key=lambda f:abs(f[2]-(time-.01)))
    displacement=None
    if len(prior[0].ids)==len(p.ids):
        d=p.position-prior[0].position
        for k in (0,1): d[:,k]-=np.rint(d[:,k]/L[k])*L[k]
        displacement=float(np.sqrt(np.mean(np.sum(d*d,axis=1)))*1e6)
    result=dict(status=summary['status'],time_s=time,particles=len(p.ids),shape_count=len(set(shape_ids)),
                voxel_spacing_um=spacing_um,bed_top_um=(top-floor)*1e6,
                ct_union_fraction=union_volume/denom,ct_sum_fraction=sum_volume/denom,
                proxy_union_fraction=proxy_volume/denom,nominal_fraction=nominal/denom,
                ct_overlap_fraction_of_summed_volume=(sum_volume-union_volume)/max(sum_volume,1e-30),
                ct_voxel_volume_to_nominal=sum_volume/nominal,
                exterior_min_z_um=min(v[0][2]-floor for v in vertex_extents)*1e6,
                rms_speed_m_s=float(np.sqrt(np.mean(np.sum(p.velocity**2,axis=1)))),
                rms_omega_rad_s=float(np.sqrt(np.mean(np.sum(p.omega**2,axis=1)))),
                recent_rms_displacement_um=displacement,
                quaternion_max_norm_error=float(np.max(np.abs(np.linalg.norm(p.orientation,axis=1)-1))),
                solver_summary=summary)
    mapping=root/(cfg['output']['particles_file']+'.shapes.csv')
    contact_path=root/cfg['output'].get('contacts_file','contacts.csv')
    if mapping.exists() and contact_path.exists():
        with mapping.open() as stream: owners=list(csv.DictReader(stream))
        owner={bead:int(row['id']) for row in owners
               for bead in range(int(row['first_bead']),int(row['last_bead'])+1)}
        pairs=set();floor_bodies=set();proxy_contacts=0
        with contact_path.open() as stream:
            for row in csv.DictReader(stream):
                i,j=int(row['i']),int(row['j']);proxy_contacts+=1
                if j==0: floor_bodies.add(owner[i])
                else: pairs.add(tuple(sorted((owner[i],owner[j]))))
        result.update(mean_body_coordination=2*len(pairs)/len(p.ids),
                      floor_contact_bodies=len(floor_bodies),proxy_contacts=proxy_contacts)
    target=Path(output) if output else root/'analysis'
    target.mkdir(parents=True,exist_ok=True)
    (target/'metrics.json').write_text(json.dumps(result,indent=2)+'\n')
    with (target/'profile.csv').open('w',newline='') as f:
        writer=csv.writer(f);writer.writerow(['z_um','ct_union_fraction','ct_sum_fraction','proxy_union_fraction'])
        writer.writerows(zip((np.arange(nz)+.5)*dz*1e6,union/area,summed/area,proxy_union/area))
    return result

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('config',type=Path)
    p.add_argument('--spacing-um',type=float,default=3);p.add_argument('--output',type=Path)
    a=p.parse_args()
    if a.spacing_um<=0:p.error('spacing must be positive')
    print(json.dumps(analyse(a.config,a.spacing_um,a.output),indent=2))
