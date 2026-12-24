"""Build the tetrahedral base graphs for A6, B4, D2 and D3.

The geometric parameters follow the ncm_metamaterial, contact_3d and
neural_operator_method_3d examples in Tatva's documentation (see cases.csv).
Connectivity alone determines the graph. All work is done in memory.
"""

from contextlib import contextmanager
from itertools import combinations, product

import gmsh
import numpy as np


@contextmanager
def _session(label, algorithm=1):
    if gmsh.isInitialized():
        raise RuntimeError("Use a fresh Gmsh session to regenerate the mesh.")
    gmsh.initialize([], readConfigFiles=False)
    try:
        if gmsh.option.getString("General.Version") != "4.15.2":
            raise RuntimeError("These meshes require Gmsh 4.15.2.")
        for name in (
            "General.NumThreads",
            "Mesh.MaxNumThreads1D",
            "Mesh.MaxNumThreads2D",
            "Mesh.MaxNumThreads3D",
            "Mesh.RandomSeed",
            "Mesh.Reproducible",
        ):
            gmsh.option.setNumber(name, 1)
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.option.setNumber("Mesh.Algorithm3D", algorithm)
        gmsh.model.add(label)
        yield gmsh.model.occ
    finally:
        gmsh.finalize()


def _prism(cad, polygon, height, size=0):
    """Extrude a polygon in the xy plane, retaining its first point."""
    points = [cad.addPoint(x, y, 0, size) for x, y in polygon]
    boundary = [cad.addLine(u, v) for u, v in zip(points, points[1:] + points[:1])]
    face = cad.addPlaneSurface([cad.addCurveLoop(boundary)])
    entities = cad.extrude([(2, face)], 0, 0, height)
    volume = next(item for item in entities if item[0] == 3)
    return volume, points[0]


def _mesh_edges(offset=0, walls=()):
    """Compact the used Gmsh nodes in mesh order, then connect each tetrahedron."""
    mesh = gmsh.model.mesh
    mesh.generate(3)
    tags = mesh.getNodes()[0]
    tetra = mesh.getElementsByType(4)[1].reshape(-1, 4)
    # A sizing field can leave an isolated CAD point. Do not number it.
    used = set(tetra.ravel())
    node = {t: i for i, t in enumerate((v for v in tags if v in used), offset)}
    pairs = set()
    for cell in tetra:
        pairs.update(combinations(sorted(node[t] for t in cell), 2))
    if walls:
        inner = {node[t] for face in walls for t in mesh.getElementsByType(2, face)[1]}
        if len(inner) != 244:
            raise ValueError(f"Expected 244 wall nodes, found {len(inner)}.")
        pairs.update(combinations(sorted(inner), 2))
    return pairs, len(node)


def _lattice():
    """A6. Cut a block with a staggered array of regular hexagonal prisms."""
    gap = 0.15
    root = np.sqrt(3.0)
    pitch_x, pitch_y = 1.5 + gap * root / 2, root + gap
    width, depth = 3 * pitch_x + 2 + 2 * gap, 5 * pitch_y + gap
    with _session("A6") as cad:
        solid = cad.addBox(0.1 * width, 0.1 * depth, 0, width, depth, 1)
        angles = np.deg2rad(np.arange(0, 360, 60))
        holes = []
        # Include the extra row and column clipping the block's boundary.
        for i, j in product(range(5), range(6)):
            x = i * pitch_x + 1 + gap
            y = j * pitch_y + root / 2 + gap - (i % 2) * pitch_y / 2
            polygon = zip(x + np.cos(angles), y + np.sin(angles))
            hole, _ = _prism(cad, polygon, 1, 0.2)
            holes.append(hole)
            cad.synchronize()
        remaining, _ = cad.cut([(3, solid)], holes)
        cad.synchronize()
        gmsh.model.addPhysicalGroup(3, [tag for _, tag in remaining], 100)
        gmsh.model.mesh.setSize(gmsh.model.getEntities(0), 0.2)
        return _mesh_edges()[0]


def _contact_part(cube, offset):
    """B4. Independently refine the two bodies near their common origin."""
    with _session("block" if cube else "octant", algorithm=4) as cad:
        if cube:
            _, corner = _prism(cad, [(0, 0), (1, 0), (1, 1), (0, 1)], -1)
            outer = 0.5
        else:
            r = 0.6
            ball = cad.addSphere(0, 0, r, r)
            box = cad.addBox(0, 0, 0, r, r, r)
            cad.intersect([(3, ball)], [(3, box)])
            cad.synchronize()
            corner = cad.addPoint(0, 0, 0)
            outer = 0.6 * r
        cad.synchronize()
        gmsh.option.setNumber("Mesh.MeshSizeMin", 0.002)
        gmsh.option.setNumber("Mesh.MeshSizeMax", 0.3)
        field = gmsh.model.mesh.field
        distance = field.add("Distance")
        field.setNumbers(distance, "PointsList", [corner])
        sizing = field.add("Threshold")
        for key, value in (
            ("InField", distance),
            ("SizeMin", 0.002),
            ("SizeMax", 0.3),
            ("DistMin", 0.02),
            ("DistMax", outer),
        ):
            field.setNumber(sizing, key, value)
        field.setAsBackgroundMesh(sizing)
        return _mesh_edges(offset)


def _through_hole(add_clique):
    """D2 and D3 share a 10 × 10 × 2 block with a square through-hole."""
    with _session("square opening") as cad:
        block = cad.addBox(-5, -5, 0, 10, 10, 2)
        hole = cad.addBox(-1.5, -1.5, -0.1, 3, 3, 2.2)
        volumes, _ = cad.cut([(3, block)], [(3, hole)])
        cad.synchronize()
        walls = []
        for surface in gmsh.model.getEntities(2):
            x, y, _ = cad.getCenterOfMass(*surface)
            if abs(max(abs(x), abs(y)) - 1.5) < 1e-6:
                walls.append(surface[1])
        if len(walls) != 4:
            raise ValueError("Expected four inner walls.")
        gmsh.model.addPhysicalGroup(3, [tag for _, tag in volumes])
        gmsh.model.addPhysicalGroup(2, walls)
        gmsh.option.setNumber("Mesh.MeshSizeMin", 0.4)
        gmsh.option.setNumber("Mesh.MeshSizeMax", 0.4)
        return _mesh_edges(walls=walls if add_clique else ())[0]


def build(case: str):
    """Return sorted zero-based base edges, with the smaller endpoint first."""
    if case == "A6":
        edges = _lattice()
    elif case == "B4":
        edges, count = _contact_part(True, 0)
        second, _ = _contact_part(False, count)
        edges.update(second)
    elif case in ("D2", "D3"):
        edges = _through_hole(case == "D2")
    else:
        raise ValueError(f"Unknown tetrahedral case {case!r}.")
    return sorted(edges)
