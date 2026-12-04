"""Regression for issue #1292: union(..., r=) on text wrapped onto a sphere.

The sphere consists of many small tiles. The fillet feet have to cross tile
edges and corners near the seam; before the fix this left open edges,
notches and spikes. The result must be a closed, manifold mesh.
"""
from openscad import *

t = text("Py", size=5, fs=0.6, fa=1.0).scale([1, 1.4, 1]).linear_extrude(height=1.2).rotx(90).wrap(r=20).down(2.25).rotz(215)
s = sphere(r=21, fs=0.6, fa=1.0)
u = union(t, s, fn=2, r=0.19)

pts, faces = u.mesh(triangulate=True)
edges = {}
for f in faces:
    for i in range(len(f)):
        e = (f[i], f[(i + 1) % len(f)])
        edges[e] = edges.get(e, 0) + 1
bad = sum(1 for e, n in edges.items() if n != 1 or edges.get((e[1], e[0]), 0) != 1)
print("faces:", len(faces) > 1000)
print("non-manifold edges:", bad)
