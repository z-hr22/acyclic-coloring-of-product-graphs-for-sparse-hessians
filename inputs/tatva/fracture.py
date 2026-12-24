"""Recreate the two Tatva fracture graphs in memory with Gmsh 4.15.2.

A4 couples the two cells adjoining each active interface quadrilateral.
D1 couples only the opposing quadrilaterals. Both meshes use the same
half-block geometry with a longitudinal split at the crack front.
"""

from itertools import combinations
from math import pi

import gmsh


def _half_block(h):
    # These physical values set the common length scale in the Tatva examples.
    young, poisson, strain, energy = 106000.0, 0.35, 0.1, 15.0
    shear = young / (2 * (1 + poisson))
    scale = 2 * shear * energy / (pi * (1 - poisson) * (strain * young) ** 2)
    geo = gmsh.model.geo

    # Entity insertion order determines the mesh numbering. The two
    # horizontal sections each have a six-edge rim and a dividing line.
    sections = []
    rims = []
    cuts = []
    for y in (0, scale):
        nodes = []
        for x in (0, 1.8 * scale, 10 * scale):
            spacing = h if y == 0 and x > 0 else 2 * h
            nodes.extend(geo.addPoint(x, y, z, spacing) for z in (0, scale))
        rim = [nodes[i] for i in (0, 2, 4, 5, 3, 1)]
        sections.append(rim)
        rims.append([geo.addLine(a, b) for a, b in zip(rim, rim[1:] + rim[:1])])
        cuts.append(geo.addLine(rim[1], rim[4]))

    uprights = [geo.addLine(a, b) for a, b in zip(*sections)]

    def panel(*curves):
        return geo.addPlaneSurface([geo.addCurveLoop(list(curves))])

    ends = []
    for rim, cut in zip(rims, cuts):
        ends.append((panel(rim[0], cut, *rim[4:]), panel(*rim[1:4], -cut)))

    def side(i):
        return panel(rims[0][i], uprights[(i + 1) % 6], -rims[1][i], -uprights[i])

    outer = {i: side(i) for i in (5, 2, 0, 1, 4, 3)}
    partition = panel(cuts[0], uprights[4], -cuts[1], -uprights[1])
    volumes = []
    for k, indices in enumerate(((5, 0, 4), (2, 1, 3))):
        faces = [ends[0][k], ends[1][k], *(outer[i] for i in indices), partition]
        volumes.append(geo.addVolume([geo.addSurfaceLoop(faces)]))
    geo.synchronize()
    gmsh.model.addPhysicalGroup(2, list(ends[0]), 1)
    gmsh.model.addPhysicalGroup(3, volumes, 2)
    gmsh.option.setNumber("Mesh.SubdivisionAlgorithm", 2)
    gmsh.model.mesh.generate(3)
    # The split puts exactly the uncracked interface on this one surface.
    return ends[0][1]


def _connectivity(case):
    if gmsh.isInitialized():
        raise RuntimeError("Build the fracture mesh in a fresh Gmsh session.")
    gmsh.initialize([], readConfigFiles=False)
    try:
        if gmsh.option.getString("General.Version") != "4.15.2":
            raise RuntimeError("The fracture graphs require Gmsh 4.15.2.")
        for key in (
            "General.NumThreads",
            "Mesh.MaxNumThreads1D",
            "Mesh.MaxNumThreads2D",
            "Mesh.MaxNumThreads3D",
            "Mesh.RandomSeed",
            "Mesh.Reproducible",
        ):
            gmsh.option.setNumber(key, 1)
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.model.add(case)
        interface = _half_block(0.004 if case == "A4" else 0.002)

        mesh = gmsh.model.mesh
        ids = {tag: i for i, tag in enumerate(sorted(mesh.getNodes()[0]))}

        def elements(kind, tag, width):
            flat = mesh.getElementsByType(kind, tag)[1]
            if not len(flat) or len(flat) % width:
                raise ValueError(
                    f"{case}: unexpected connectivity for element type {kind}"
                )
            return [tuple(ids[v] for v in row) for row in flat.reshape(-1, width)]

        return len(ids), elements(5, -1, 8), elements(3, interface, 4)
    finally:
        gmsh.finalize()


def build(case: str):
    """Return sorted zero-based base-graph edges for A4 or D1."""
    if case not in ("A4", "D1"):
        raise ValueError(f"Unknown fracture case {case}")
    n, cells, faces = _connectivity(case)
    edges = set()
    incident = [set() for _ in range(n)]
    for i, cell in enumerate(cells):
        for u in cell:
            incident[u].add(i)
        edges.update(combinations(sorted(cell), 2))

    # The reflected half has the same adjacency and disjoint node numbers.
    edges.update((u + n, v + n) for u, v in list(edges))
    for face in faces:
        if case == "A4":
            owners = set.intersection(*(incident[u] for u in face))
            if len(owners) != 1:
                raise ValueError("Expected exactly one parent cell per interface face.")
            support = cells[owners.pop()]
        else:
            support = face
        # Each side is already a clique. Add only the cross-interface pairs.
        edges.update((u, v + n) for u in support for v in support)
    return sorted(edges)
