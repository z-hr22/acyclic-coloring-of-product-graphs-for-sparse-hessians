"""Triangle graphs for seven geometries from the Tatva examples.

Case parameters follow tatva-docs at 3da9e88eb995feaccc52e7d4211a79e252758877.
The case catalog links each ID to its source notebook. Only geometric and
meshing parameters enter this construction. No field solve is required.
"""

from itertools import pairwise

import gmsh
import numpy as np


def _refine(curve, h_min, h_max, near, far, *, samples=None):
    """Set a linear transition in element size away from one curved edge."""
    fields = gmsh.model.mesh.field
    distance = fields.add("Distance")
    fields.set_numbers(distance, "CurvesList", [curve])
    if samples is not None:
        fields.set_number(distance, "Sampling", samples)
    size = fields.add("Threshold")
    parameters = dict(
        InField=distance, DistMin=near, DistMax=far, SizeMin=h_min, SizeMax=h_max
    )
    for option, value in parameters.items():
        fields.set_number(size, option, value)
    fields.set_as_background_mesh(size)


def _perforated_square(side, radius, h_min, h_max):
    cad = gmsh.model.occ
    plate = cad.add_rectangle(0, 0, 0, side, side)
    hole = cad.add_disk(side / 2, side / 2, 0, radius, radius)
    cad.cut([(2, plate)], [(2, hole)])
    cad.synchronize()
    (rim,) = (
        tag
        for dim, tag in gmsh.model.get_entities(1)
        if gmsh.model.get_type(dim, tag) == "Ellipse"
        or gmsh.model.get_type(dim, tag) == "Circle"
    )
    _refine(rim, h_min, h_max, 0, 2 * radius, samples=100)
    for source in ("ExtendFromBoundary", "FromPoints", "FromCurvature"):
        gmsh.option.set_number("Mesh.MeshSize" + source, 0)


def _notched_plate(radius, subdivisions, transition):
    # The creation order fixes the node tags. The arc center remains in
    # the base graph as an isolated vertex (index 6) in both B1 and B2.
    cad = gmsh.model.occ
    xy = [(0, -1), (1, -1), (1, 1), (0, 1), (0, -radius), (0, radius), (0, 0)]
    nodes = [cad.add_point(x, y, 0) for x, y in xy]
    arc = cad.add_circle_arc(nodes[5], nodes[6], nodes[4])
    chain = [cad.add_line(nodes[i], nodes[j]) for i, j in pairwise([0, 1, 2, 3, 5])]
    chain.extend([arc, cad.add_line(nodes[4], nodes[0])])
    cad.add_plane_surface([cad.add_curve_loop(chain)])
    cad.synchronize()
    h = 1 / subdivisions
    _refine(arc, h / 3, h, radius / 4, radius * transition)


def _rectangle(width, height, spacing):
    geo = gmsh.model.geo
    corners = [(0, 0), (width, 0), (width, height), (0, height)]
    tags = [geo.add_point(x, y, 0, spacing) for x, y in corners]
    sides = [geo.add_line(a, b) for a, b in pairwise(tags + tags[:1])]
    geo.add_plane_surface([geo.add_curve_loop(sides)])
    geo.synchronize()


def _geometry(case):
    if case == "A1":
        _perforated_square(1, 0.2, 0.01, 0.05)
    elif case == "B1":
        _notched_plate(0.05, 50, 3)
    elif case == "B2":
        _notched_plate(0.2, 30, 1.25)
    elif case == "B3":
        _rectangle(2, 2, 0.04)
    elif case == "C1":
        gmsh.model.occ.add_sphere(0, 0, 0, 1)
        gmsh.model.occ.synchronize()
        gmsh.option.set_number("Mesh.MeshSizeMax", 0.05)
    elif case == "C2":
        _perforated_square(100, 25, 1, 2)
    elif case == "C3":
        _rectangle(50, 4.9, 0.1)
    else:
        raise ValueError(f"Unknown triangle case {case!r}")


def build(case: str) -> list[tuple[int, int]]:
    """Return the undirected edges, numbered by increasing Gmsh node tag."""
    if gmsh.is_initialized():
        raise RuntimeError("Close the current Gmsh session before rebuilding graphs.")
    gmsh.initialize([], readConfigFiles=False)
    try:
        if gmsh.option.get_string("General.Version") != "4.15.2":
            raise RuntimeError("Rebuilding the study meshes requires Gmsh 4.15.2.")
        gmsh.option.set_number("General.Terminal", 0)
        gmsh.option.set_number("General.NumThreads", 1)
        gmsh.option.set_number("Mesh.RandomSeed", 1)
        for d in range(1, 4):
            gmsh.option.set_number(f"Mesh.MaxNumThreads{d}D", 1)
        gmsh.model.add(case)
        _geometry(case)
        mesh = gmsh.model.mesh
        mesh.generate(2)
        types, _, connectivity = mesh.get_elements(2)
        if list(types) != [2]:
            raise ValueError(f"{case}: expected first-order triangles only")
        node_tags = np.sort(mesh.get_nodes()[0])
        triangles = np.searchsorted(node_tags, connectivity[0]).reshape(-1, 3)
        if not np.array_equal(node_tags[triangles.ravel()], connectivity[0]):
            raise ValueError(f"{case}: unknown node in connectivity")
        triangles.sort(axis=1)
        edges = set()
        for a, b, c in triangles.tolist():
            edges.update(((a, b), (a, c), (b, c)))
        return sorted(edges)
    finally:
        gmsh.finalize()
