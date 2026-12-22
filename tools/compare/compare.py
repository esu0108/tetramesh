#!/usr/bin/env python3
"""Compare tetramesh with TetGen and Gmsh on the same closed surfaces.

Needs the Python packages `tetgen` and `gmsh`. The quality of every result is
computed here, by the same code.

Usage:
  tetramesh_bench_refine --dump-shapes DIR
  python3 compare.py DIR path/to/tetramesh_bench_refine [cases...]
"""

import math
import subprocess
import sys
import tempfile
import time

import numpy as np


def read_off(path):
    with open(path) as f:
        words = f.read().split()
    assert words[0] == "OFF"
    nv, nf = int(words[1]), int(words[2])
    vals = words[4:]
    v = np.array(vals[: 3 * nv], dtype=float).reshape(nv, 3)
    f = np.array(vals[3 * nv : 3 * nv + 4 * nf], dtype=np.int64).reshape(nf, 4)[:, 1:]
    return v, f


def quality(nodes, tets):
    """min/max dihedral (degrees) and radius-edge ratio per tetrahedron."""
    p = nodes[tets]  # (m, 4, 3)
    faces = [(1, 2, 3), (0, 3, 2), (0, 1, 3), (0, 2, 1)]  # outward for positive orientation
    normals = []
    for a, b, c in faces:
        n = np.cross(p[:, b] - p[:, a], p[:, c] - p[:, a])
        normals.append(n / np.linalg.norm(n, axis=1, keepdims=True))
    dih = []
    for i in range(4):
        for j in range(i + 1, 4):
            cosang = -np.sum(normals[i] * normals[j], axis=1)
            dih.append(np.degrees(np.arccos(np.clip(cosang, -1, 1))))
    dih = np.stack(dih, axis=1)
    edges = [np.linalg.norm(p[:, i] - p[:, j], axis=1) for i in range(4) for j in range(i + 1, 4)]
    shortest = np.min(np.stack(edges, axis=1), axis=1)
    # circumradius
    a = p[:, 1] - p[:, 0]
    b = p[:, 2] - p[:, 0]
    c = p[:, 3] - p[:, 0]
    num = (np.sum(a * a, 1)[:, None] * np.cross(b, c) + np.sum(b * b, 1)[:, None] * np.cross(c, a)
           + np.sum(c * c, 1)[:, None] * np.cross(a, b))
    den = 2 * np.sum(a * np.cross(b, c), axis=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        r = np.linalg.norm(num, axis=1) / np.abs(den)
        ratio = r / shortest
    vol = np.sum(a * np.cross(b, c), axis=1) / 6
    return dih.min(1), dih.max(1), ratio, vol


def run_tetramesh(exe, off, h, ratio, opt):
    with tempfile.NamedTemporaryFile(suffix=".txt") as out:
        subprocess.run([exe, "--mesh", off, out.name, str(h), str(ratio), str(opt), "1"], check=True)
        words = open(out.name).read().split()
    n = int(words[1])
    nodes = np.array(words[2 : 2 + 3 * n], dtype=float).reshape(n, 3)
    k = 2 + 3 * n
    m = int(words[k + 1])
    tets = np.array(words[k + 2 : k + 2 + 4 * m], dtype=np.int64).reshape(m, 4)
    seconds = float(words[k + 3 + 4 * m])
    return nodes, tets, seconds


def run_tetgen(v, f, h, ratio, volume_scale=1.0):
    """The volume bound is volume_scale times that of the regular tetrahedron with
    edge h."""
    import tetgen

    sw = "pYQ"  # keeps the input triangles
    if ratio > 0:
        sw = "pq%gQ" % ratio  # may split the boundary
    if h > 0:
        sw += "a%g" % (volume_scale * h ** 3 / (6 * math.sqrt(2)))
    t0 = time.perf_counter()
    tg = tetgen.TetGen(v, f.astype(np.int32))
    nodes, tets, _, _ = tg.tetrahedralize(switches=sw)
    return nodes, tets.astype(np.int64), time.perf_counter() - t0, sw


def run_gmsh(v, f, h):
    """Keeps the input surface without a size, else remeshes it to the size first."""
    import gmsh

    t0 = time.perf_counter()
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add("m")
    s = gmsh.model.addDiscreteEntity(2)
    gmsh.model.mesh.addNodes(2, s, list(range(1, len(v) + 1)), v.ravel().tolist())
    gmsh.model.mesh.addElementsByType(s, 2, [], (f + 1).ravel().tolist())
    if h > 0:
        gmsh.model.mesh.classifySurfaces(40 * math.pi / 180, True, True, math.pi)
        gmsh.model.mesh.createGeometry()
        surfaces = [t for _, t in gmsh.model.getEntities(2)]
        gmsh.model.geo.addSurfaceLoop(surfaces, 1)
        gmsh.option.setNumber("Mesh.MeshSizeMax", h)
    else:
        gmsh.model.geo.addSurfaceLoop([s], 1)
    gmsh.model.geo.addVolume([1], 1)
    gmsh.model.geo.synchronize()
    gmsh.option.setNumber("Mesh.Algorithm3D", 1)  # Delaunay
    gmsh.option.setNumber("Mesh.Optimize", 1)
    try:
        gmsh.model.mesh.generate(3)
        tags, coords, _ = gmsh.model.mesh.getNodes()
        index = {int(t): i for i, t in enumerate(tags)}
        nodes = np.array(coords).reshape(-1, 3)
        _, etags = gmsh.model.mesh.getElementsByType(4)
        tets = np.array([index[int(t)] for t in etags], dtype=np.int64).reshape(-1, 4)
    finally:
        gmsh.finalize()
    return nodes, tets, time.perf_counter() - t0


def over_size(nodes, tets, h):
    """Percentage of tetrahedra whose longest edge exceeds h."""
    if h <= 0:
        return "-"
    p = nodes[tets]
    longest = np.max(np.stack([np.linalg.norm(p[:, i] - p[:, j], axis=1) for i in range(4) for j in range(i + 1, 4)], 1), 1)
    return "%.1f%%" % (100.0 * np.mean(longest > h))


def summarize(name, tool, nodes, tets, seconds, extra="", h=0):
    mn, mx, ratio, vol = quality(nodes, tets)
    # Orient consistently for the dihedral computation (tools differ).
    flip = vol < 0
    if flip.any():
        tets = tets.copy()
        tets[flip, 0], tets[flip, 1] = tets[flip, 1].copy(), tets[flip, 0].copy()
        mn, mx, ratio, vol = quality(nodes, tets)
    print("| %s | %s | %d | %d | %.3g° | %.1f° | %.3g | %d | %d | %s | %.3f s | %s |" % (
        name, tool, len(nodes), len(tets), mn.min(), mx.max(), np.nanmax(ratio), int(np.sum(mn < 10)),
        int(np.sum(ratio > 2.0 + 1e-9)), over_size(nodes, tets, h), seconds, extra))


CASES = {
    # name: (shape file, h, radius-edge bound, tetramesh optimization threshold)
    "cube_h0.2": ("cube", 0.2, 2.0, 30),
    "cube_h0.1": ("cube", 0.1, 2.0, 30),
    "cube_h0.05": ("cube", 0.05, 2.0, 30),
    "sphere_shape": ("sphere_20x40", 0, 2.0, 30),
    "sphere_h0.15": ("sphere_20x40", 0.15, 2.0, 30),
    "star_shape": ("star_prism_5", 0, 2.0, 30),
    "star200_shape": ("star_prism_200", 0, 2.0, 30),
    "slabs_shape": ("slabs_8", 0, 2.0, 30),
}


def main():
    shape_dir, exe = sys.argv[1], sys.argv[2]
    names = sys.argv[3:] or list(CASES)
    print("| case | tool | nodes | tets | min dihedral | max dihedral | max radius-edge | min dih < 10° | radius-edge > 2 | longest edge > h | time | notes |")
    print("|---|---|---|---|---|---|---|---|---|---|---|---|")
    for name in names:
        shape, h, ratio, opt = CASES[name]
        off = "%s/%s.off" % (shape_dir, shape)
        v, f = read_off(off)
        nodes, tets, s = run_tetramesh(exe, off, h, ratio, opt)
        summarize(name, "tetramesh", nodes, tets, s, "opt %g°, merge_coplanar_facets" % opt, h)
        # TetGen bounds the volume: 0.8 h gives about the density of tetramesh.
        for scale, label in ((1.0, ""), (0.8 ** 3, ", volume of edge 0.8 h")) if h > 0 else ((1.0, ""),):
            try:
                nodes, tets, s, sw = run_tetgen(v, f, h, ratio, scale)
                summarize(name, "TetGen", nodes, tets, s, "-" + sw + label, h)
            except Exception as e:  # noqa: BLE001
                print("| %s | TetGen | failed: %s |" % (name, e))
        try:
            nodes, tets, s = run_gmsh(v, f, h)
            summarize(name, "Gmsh", nodes, tets, s, "Delaunay + Optimize" + (", surface remeshed" if h > 0 else ""), h)
        except Exception as e:  # noqa: BLE001
            print("| %s | Gmsh | failed: %s |" % (name, e))


if __name__ == "__main__":
    main()
