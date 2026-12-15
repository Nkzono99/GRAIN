# SPDX-License-Identifier: MPL-2.0
import importlib.util
import math
from pathlib import Path
import tempfile
import unittest

import numpy as np

from grain_dem import levelset

HAVE_SCIPY = importlib.util.find_spec("scipy") is not None


def box(a, b, c):
    """Closed, outward-oriented box mesh centred at the origin."""
    v = np.array([[x, y, z] for x in (-a / 2, a / 2) for y in (-b / 2, b / 2) for z in (-c / 2, c / 2)])
    quads = [(0, 1, 3, 2), (4, 6, 7, 5), (0, 4, 5, 1), (2, 3, 7, 6), (0, 2, 6, 4), (1, 5, 7, 3)]
    f = []
    for p, q, r, s in quads:
        f += [(p, q, r), (p, r, s)]
    return v, np.array(f)


class LevelSetFiles(unittest.TestCase):
    def test_sphere_round_trip(self):
        shape = levelset.sphere(pitch=0.05, spacing=0.2)
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "s.levelset"
            levelset.write(path, shape)
            self.assertTrue(levelset.is_levelset(path))
            back = levelset.read(path)
        np.testing.assert_array_equal(back["phi"], shape["phi"])
        np.testing.assert_array_equal(back["nodes"], shape["nodes"])
        self.assertAlmostEqual(back["volume"], 4 * math.pi / 3)
        np.testing.assert_allclose(np.linalg.norm(back["nodes"], axis=1), 1, atol=1e-12)

    def test_box_mass_properties_and_closure(self):
        v, f = box(2.0, 1.0, 0.5)
        self.assertTrue(levelset.check_closed(f))
        self.assertFalse(levelset.check_closed(f[:-1]))
        volume, centroid, tensor = levelset.mass_properties(v, f)
        self.assertAlmostEqual(volume, 1.0)
        np.testing.assert_allclose(centroid, 0, atol=1e-12)
        np.testing.assert_allclose(np.diag(tensor), [(1 + 0.25) / 12, (4 + 0.25) / 12, (4 + 1) / 12], atol=1e-12)
        self.assertLess(levelset.mass_properties(v, f[:, ::-1])[0], 0)

    def test_point_triangle_distance_regions(self):
        a, b, c = np.array([0.0, 0, 0]), np.array([1.0, 0, 0]), np.array([0.0, 1, 0])
        p = np.array([[0.2, 0.2, 0.5], [-1.0, -1.0, 0.0], [0.5, -2.0, 0.0], [1.0, 1.0, 0.0]])
        d = levelset.point_triangle_distance(p, *(np.repeat(t[None], len(p), 0) for t in (a, b, c)))
        np.testing.assert_allclose(d, [0.5, math.sqrt(2), 2.0, math.sqrt(2) / 2])

    def test_surface_nodes_keep_the_first_sample_in_draw_order(self):
        v, f = box(2.0, 1.0, 0.5)
        # The box has 87,500 samples spanning two blocks. A second box
        # far away in all three directions exercises the sparse fallback.
        for vertices, faces in ((v, f), (np.vstack((v, v + 1e6)), np.vstack((f, f + len(v))))):
            spacing, seed = 0.04, 97
            actual, surface_area = levelset.surface_nodes(vertices, faces, spacing, seed)
            a, b, c = (vertices[faces[:, j]] for j in range(3))
            areas = np.linalg.norm(np.cross(b - a, c - a), axis=1) / 2
            self.assertEqual(surface_area, areas.sum())
            rng = np.random.default_rng(seed)
            n = math.ceil(20 * surface_area / spacing**2)
            t = rng.choice(len(faces), size=n, p=areas / surface_area)
            s, r = np.sqrt(rng.random(n)), rng.random(n)
            points = (1 - s)[:, None] * a[t] + (s * (1 - r))[:, None] * b[t] + (s * r)[:, None] * c[t]
            _, first = np.unique(np.floor(points / spacing), axis=0, return_index=True)
            np.testing.assert_array_equal(actual, points[np.sort(first)])

    @unittest.skipUnless(HAVE_SCIPY, "building needs scipy")
    def test_distance_chunks_and_small_mesh(self):
        v, f = box(2.0, 1.0, 0.5)
        points = np.random.default_rng(917).uniform(-1.5, 1.5, size=(317, 3))
        gap = np.abs(points) - [1.0, 0.5, 0.25]
        expected = np.linalg.norm(np.maximum(gap, 0), axis=1) - np.minimum(gap.max(axis=1), 0)
        d = levelset.unsigned_distance(v, f, points, k=len(f), chunk=31)
        np.testing.assert_allclose(d, expected, atol=1e-14)
        np.testing.assert_array_equal(d, levelset.unsigned_distance(v, f, points, k=24))
        # A one-triangle query has a 1-D cKDTree result, even at the
        # default k when the mesh itself contains just one triangle.
        one = levelset.unsigned_distance(v, f[:1], points, chunk=43)
        triangle = [np.repeat(v[i][None], len(points), axis=0) for i in f[0]]
        np.testing.assert_array_equal(one, levelset.point_triangle_distance(points, *triangle))

    @unittest.skipUnless(HAVE_SCIPY, "building needs scipy")
    def test_build_box(self):
        v, f = box(2.0, 1.0, 0.5)
        shape = levelset.build(v, f, pitch=0.05, margin=0.1, spacing=0.1)
        self.assertAlmostEqual(shape["grid_volume"], 1.0, delta=0.05)
        phi, origin, pitch = shape["phi"], shape["origin"], shape["pitch"]
        centre = tuple(int(round(-origin[k] / pitch)) for k in range(3))
        self.assertAlmostEqual(float(phi[centre]), -0.25, delta=1e-6)
        # Different extents distinguish the x-fastest output order from
        # the in-memory order of the xyz component grid.
        for axis in range(3):
            site = list(centre)
            site[axis] = 0
            self.assertAlmostEqual(float(phi[tuple(site)]), 0.1, delta=1e-6)
        self.assertAlmostEqual(float(phi[0, 0, 0]), math.sqrt(3) * 0.1, delta=1e-6)
        nodes = shape["nodes"]
        self.assertTrue(np.all(np.max(np.abs(nodes) / [1.0, 0.5, 0.25], axis=1) > 1 - 1e-9))
        with self.assertRaises(ValueError):
            levelset.build(v, f[:-1])


if __name__ == "__main__":
    unittest.main()
