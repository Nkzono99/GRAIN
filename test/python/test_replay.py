# SPDX-License-Identifier: MPL-2.0
"""Cross-version replay verification must keep checking every original value."""
import importlib.util
from pathlib import Path
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[2]
SPEC = importlib.util.spec_from_file_location('replay', ROOT/'tools/replay_for_visualization.py')
replay = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(replay)


class Replay(unittest.TestCase):
    def test_only_new_orientation_columns_may_differ_from_legacy(self):
        with tempfile.TemporaryDirectory() as directory:
            before, after = (Path(directory)/name for name in ('before.csv', 'after.csv'))
            header = 'id,x,y,z,r,vx,vy,vz,wx,wy,wz'
            row = '1,0,0,1,1,0,0,0,0,0,1'
            before.write_text(header+'\n'+row+'\n')
            oriented = header+',qw,qx,qy,qz\n'+row+',1,0,0,0\n'
            after.write_text(oriented)
            self.assertTrue(replay.compare_particle_columns(before, after))
            after.write_text(oriented.replace(row, row.replace('1,0,0,1', '1,0,0,2')))
            self.assertFalse(replay.compare_particle_columns(before, after))
            before.write_text(oriented)
            after.write_text(oriented.replace(',1,0,0,0\n', ',0,0,0,1\n'))
            self.assertFalse(replay.compare_particle_columns(before, after))
            after.write_text(header+'\n'+row+'\n')
            self.assertFalse(replay.compare_particle_columns(before, after))
