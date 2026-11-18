#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
"""Multi-shape mapping, different bead counts, rain growth and invalid input tests."""
import csv,json,subprocess,sys,tempfile
from pathlib import Path
import unittest
import numpy as np
EXE=Path(sys.argv.pop(1)).resolve()
class Mixed(unittest.TestCase):
 def setUp(self):
  self.tmp=tempfile.TemporaryDirectory();self.addCleanup(self.tmp.cleanup);self.root=Path(self.tmp.name)
  (self.root/'a.clump').write_text('GRAINCLUMP1\n1\n1 .4 .4 .4 1\n0 0 0 1\n')
  (self.root/'b.clump').write_text('GRAINCLUMP1\n2\n2 .5 1 1 1.5\n-.5 0 0 1\n.5 0 0 1\n')
 def run_case(self,extra='',ids='[2,1,2]',rain=False,success=True):
  source='count=3' if rain else 'positions=[[0.0,0.0,10.0],[10.0,0.0,10.0],[0.0,10.0,10.0]]'
  text=f'''[run]
dt=.001
steps=10
[particles]
radius=1.0
density=1.0
shape_files=["a.clump","b.clump"]
shape_ids={ids}
{source}
{extra}
[domain]
gravity=[0.0,0.0,-1.0]
lengths=[20.0,20.0,0.0]
periodic_axes=["x","y"]
floor_offset=0.0
[material]
young_modulus=10000.0
[contact]
normal="hertz"
restitution=0.5
friction=0.5
[output]
particles_file="particles.csv"
summary_file="summary.json"
snapshot_prefix="snap-"
snapshot_interval=3
'''.replace('dt=.001','dt=0.001')
  if rain: text+='''[deposition]
mode="rain"
interval=0.002
height=10.0
'''
  (self.root/'grain.toml').write_text(text)
  r=subprocess.run([EXE,self.root/'grain.toml'],capture_output=True,text=True)
  if not success:
   self.assertNotEqual(r.returncode,0);return r.stderr
  self.assertEqual(r.returncode,0,r.stderr+r.stdout)
  with (self.root/'particles.csv.shapes.csv').open() as f: rows=list(csv.DictReader(f))
  self.assertEqual([int(x['shape_id']) for x in rows],[2,1,2])
  self.assertEqual([int(x['first_bead']) for x in rows],[1,3,4])
  self.assertEqual([int(x['last_bead']) for x in rows],[2,3,5])
  self.assertTrue((self.root/'snap-000000000010.bin').exists())
  self.assertEqual(json.loads((self.root/'summary.json').read_text())['particles'],3)
  return rows
 def test_explicit_variable_members(self): self.run_case()
 def test_rain_insertion_keeps_shape_and_bead_ids(self): self.run_case(rain=True)
 def test_out_of_range_and_bad_lengths(self):
  self.assertIn('outside',self.run_case(ids='[3,1,2]',success=False))
  self.assertIn('one ID',self.run_case(ids='[1]',success=False))
 def test_conflicting_single_and_multi_inputs(self):
  self.assertIn('only one',self.run_case(extra='shape_file="a.clump"',success=False))
if __name__=='__main__':unittest.main()
