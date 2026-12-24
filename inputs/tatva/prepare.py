"""Build nodal edge sets, without solving the finite-element systems."""

# Run file (F5). Command-line arguments take precedence.
CASES = "all"       # Or a list, e.g. ["A2"]
REBUILD = False     # Reuse verified files and build only missing graphs.

from itertools import combinations
from pathlib import Path
import sys

if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from inputs.graphs import prepare_cli, store


def box(nx, ny, nz):
    """Split each cuboid into six tetrahedra along the same body diagonal."""
    pitch = nx + 1
    layer = pitch * (ny + 1)
    offset = (
        0,
        1,
        pitch,
        pitch + 1,
        layer,
        layer + 1,
        layer + pitch,
        layer + pitch + 1,
    )
    tetra = (
        (0, 1, 3, 7),
        (0, 1, 7, 5),
        (0, 5, 7, 4),
        (0, 3, 2, 7),
        (0, 2, 6, 7),
        (0, 6, 4, 7),
    )
    edges = set()
    for z in range(nz):
        for y in range(ny):
            for x in range(nx):
                first = x + y * pitch + z * layer
                for cell in tetra:
                    nodes = sorted(first + offset[i] for i in cell)
                    edges.update(combinations(nodes, 2))
    return sorted(edges)


def build(case):
    if case == "A2":
        return sorted(set(combinations((0, 1, 3), 2)) | set(combinations((0, 2, 3), 2)))
    if case == "A3":
        return [(i, i + 1) for i in range(20)]
    if case in ("A5", "B5"):
        return box(50, 5, 5) if case == "A5" else box(40, 3, 3)
    try:
        if case in ("A4", "D1"):
            from inputs.tatva import fracture as geometry
        elif case in ("A6", "B4", "D2", "D3"):
            from inputs.tatva import meshes3d as geometry
        else:
            from inputs.tatva import surfaces as geometry
    except (OSError, ImportError) as e:
        raise RuntimeError(
            f"{case} needs Gmsh to reconstruct the mesh. See inputs/tatva/README.md. {e}"
        ) from e
    return geometry.build(case)


def generate(items):
    for item in items:
        store(item, build(item["case"]))
        print("Built", item["case"], flush=True)


if __name__ == "__main__":
    prepare_cli("tatva", CASES, REBUILD)
