#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
"""Make a 4x3 seed42 movie with a common physical timeline from 0 to 0.24 s."""
import argparse,json,subprocess
from pathlib import Path
import imageio_ffmpeg
from PIL import Image,ImageDraw,ImageFont
from matplotlib import font_manager

def main(root):
    groups=['compact','elongated','flat','mixed'];modes=['low','high','rain']
    cases=[f'{g}-{m}-s42' for m in modes for g in groups]
    command=[imageio_ffmpeg.get_ffmpeg_exe(),'-y','-v','error','-filter_complex_threads','1']
    filters=[];labels=Image.new('RGBA',(1280,1152),(0,0,0,0));draw=ImageDraw.Draw(labels)
    font=ImageFont.truetype(font_manager.findfont('DejaVu Sans'),15)
    for i,name in enumerate(cases):
        path=root/'cases'/name/'movie.mp4';meta=json.loads(path.with_suffix('.json').read_text())
        ratio=meta['last_simulation_time_s']/.24
        if not 0<ratio<=1.000001:raise ValueError('Unexpected physical time range')
        command+=['-threads','1','-i',str(path)]
        filters.append(f'[{i}:v]crop=iw/2:ih:iw/2:0,scale=320:384,setsar=1,setpts={ratio:.12g}*PTS,fps=20,tpad=stop_mode=clone:stop_duration={6*(1-ratio):.12g},trim=duration=6[v{i}]')
        x,y=320*(i%4),384*(i//4);draw.rectangle([x,y,x+320,y+34],fill=(250,250,250,245));draw.text((x+8,y+7),name,font=font,fill=(20,35,55,255))
    assets=root/'report-assets';assets.mkdir(exist_ok=True);label_path=assets/'montage-labels.png';labels.save(label_path)
    command+=['-loop','1','-i',str(label_path)]
    layout='|'.join(f'{320*(i%4)}_{384*(i//4)}' for i in range(12))
    filters.append(''.join(f'[v{i}]' for i in range(12))+f'xstack=inputs=12:layout={layout}[tiles]')
    filters.append('[tiles][12:v]overlay=0:0:shortest=1[out]')
    command+=['-filter_complex',';'.join(filters),'-map','[out]','-t','6','-r','20','-an',
              '-c:v','libx264','-threads','1','-pix_fmt','yuv420p','-crf','20','-movflags','+faststart',str(root/'overview-seed42.mp4')]
    subprocess.run(command,check=True)
    subprocess.run([imageio_ffmpeg.get_ffmpeg_exe(),'-v','error','-threads','1','-i',str(root/'overview-seed42.mp4'),'-f','null','-'],check=True)
    (root/'overview-seed42.json').write_text(json.dumps(dict(cases=cases,rows=modes,columns=groups,
        physical_time_s=[0,.24],video_seconds=6,fps=20,method='retime recorded movies to common physical time; hold after solver stops'),indent=2)+'\n')

if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('root',type=Path);a=p.parse_args();main(a.root.resolve())
