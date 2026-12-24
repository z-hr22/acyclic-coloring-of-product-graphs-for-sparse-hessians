# Tatva-derived graphs

All 17 base graphs in [graphs/](graphs/) can be used directly. The [catalog](cases.csv) links each graph to its example in [Tatva's documentation](https://github.com/smec-ethz/tatva-docs/tree/3da9e88eb995feaccc52e7d4211a79e252758877) and specifies the graph variant. The builders reconstruct the labeled graphs locally from geometry and connectivity rules. They do not download or execute notebooks. The package includes the resulting graph edges, with no upstream mesh files, private experiment archives or external coloring engine.

## Rebuild from geometry

From the package root, check all files or rebuild the four structured examples with the Python standard library.

```sh
python inputs/tatva/prepare.py --all
python inputs/tatva/prepare.py --case A2 A3 A5 B5 --rebuild
```

For all 17 reconstructions use Python 3.12, NumPy 2.5.5 and Gmsh 4.15.2. Install the optional dependencies in the same environment used for the experiments.

```sh
python -m pip install -r inputs/tatva/requirements-mesh.txt
python inputs/tatva/prepare.py --all --rebuild
```

The mesh builders were tested on x86-64 Linux. Some Linux installations also require the system library `libGLU.so.1`. Gmsh runs in memory with a fixed seed and one meshing thread. Mesh order can depend on the build or platform. If regeneration gives a different graph or numbering, the program stops before replacing that file. The supplied graphs remain usable without Gmsh. See the [input guide](../../README.md).

## What each builder constructs

| Cases | Construction | Implementation |
| --- | --- | --- |
| A2, A3, A5, B5 | Two triangles on a square, a beam chain, and two regular boxes split into tetrahedra | [prepare.py](prepare.py) |
| A1, B1, B2, B3, C1, C2, C3 | Planar and surface triangles. Each triangle contributes its three edges | [surfaces.py](surfaces.py) |
| A4, D1 | Hexahedra joined across an interface. A4 couples adjacent cells. D1 couples the paired faces | [fracture.py](fracture.py) |
| A6, B4, D2, D3 | Tetrahedral structures for the honeycomb, contact bodies and square through-hole | [meshes3d.py](meshes3d.py) |

B1 and B2 keep the isolated center point. B2 uses nodal displacements before multipoint-constraint elimination. B4 includes both bodies without contact edges. Cases C1–C3 apply an artificial twofold lift to scalar graphs. D2 adds a clique on the 244 inner-wall nodes of the D3 mesh. These experiments measure color counts on the specified graphs. The proxies do not directly determine the reduction in differentiation directions for a physical Hessian.

## Sources

The examples come from [Tatva](https://github.com/smec-ethz/tatva/tree/188bb15e1db51286095f6eb41fb1fce46a1e4a92) and its [documentation](https://github.com/smec-ethz/tatva-docs/tree/3da9e88eb995feaccc52e7d4211a79e252758877). The [documentation license](https://github.com/smec-ethz/tatva-docs/blob/3da9e88eb995feaccc52e7d4211a79e252758877/LICENSE) accompanies the upstream examples. [Gmsh](https://gmsh.info/) is installed separately for regeneration.
