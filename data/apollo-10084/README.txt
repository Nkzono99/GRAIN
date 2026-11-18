Apollo 11 sample 10084 micro-CT. 151 measured GRAIN models.
24 from the original study, 127 added.
Selection from 207 size/aspect-ratio candidates, 56 excluded (see rejected.json).
Group counts: {'compact': 66, 'elongated': 42, 'flat': 43}
For periodic axes use lengths > 4 * max(bound) * particles.radius.
Use each model's particle.clump in [particles].shape_file or shape_files.
Use particle_unit.obj for the full normalized exterior. Scale by your
equivalent-volume radius in metres (source_equivalent_radius_m for original size).

Groups are selected by aspect ratio, not mineralogy or population frequency.
original.stl.gz: unchanged NIST STL bytes after decompression; units micrometres.
particle_unit.obj: full surface, COM origin, right-handed principal axes,
  equivalent-volume radius 1. Multiply vertices by radius in metres for SI.
particle_display.obj: simplified surface in the same normalized frame.
particle.clump: 24 overlapping contact spheres, mesh-derived mass/inertia.
occupancy.npz: filled voxel grid (approximate geometry).
provenance.json: source member, SHA-256, transform, fit and dated modifications.
Retain LICENSE.txt, CITATION.txt and provenance.json when redistributing.
Contact proxies cover about 17%-75% of the interior voxels.
Visible surfaces may overlap each other/the floor during DEM simulation.
This is a reusable geometric subset, not a validated lunar soil model.
