# An Acyclic Coloring Method Using Product Structure for Sparse Hessian Computation

Haoran Zhang, Ziyou Zhang, and Qianchuan Zhao

This repository reproduces Tables 5.1–5.3. We study acyclic coloring for sparse Hessians whose variable graphs are lexicographic products of the form $G \circ K_m$ or admit a cover of this form.

[H](code/H.py) colors the product graph directly. [P](code/P.py) applies H to the base graph $G$ and lifts each color to a block of $m$ colors.

All 83 input graphs are included. Use Python 3.12 and run commands from the folder containing this README.

## Recalculate the tables from the archive

This uses the [1,328 saved runs](results/runs.csv) and the Python standard library.

```sh
python code/summarize.py --out work/tables
```

In Spyder, open [code/summarize.py](code/summarize.py) and press **F5** with no arguments. The default output goes to `work/recalculated/`.

## Run the experiments

Install the dependencies once in the Python environment you use for coloring.

```sh
python -m pip install -r requirements.txt
```

**Try two graphs.** Run `python code/run.py` or press **F5** in [code/run.py](code/run.py). The first run compiles the coloring routines. Each method runs eight times per graph.

| Graph | Initial P-1 | Initial H-1 | Final P-2 | Final H-2 |
| --- | ---: | ---: | ---: | ---: |
| 4601_goc | 8 | 7.875 | 6 | 7 |
| A2 | 6 | 6 | 6 | 6 |

Check `work/example/summary/` for the 32 records and these mean counts. Color vectors and logs go to `work/example/raw/`. Repeated runs create `example_2/`, `example_3/`, and so on.

**Run all 83 graphs.** In Spyder, set `CASES = "all"` in `code/run.py`. From a terminal, run both commands below. Each `--out` needs a fresh directory.

```sh
python code/run.py --all --jobs 4 --out work/full
python code/summarize.py --raw work/full --out work/full-summary
```

**Run H and P separately.** Press **F5** in [H.py](code/H.py) and [P.py](code/P.py). Combine the first default runs with the following command.

```sh
python code/summarize.py --raw work/H/raw work/P/raw --out work/paired
```

## Check the results

The summary checks new colorings against the graphs and compares the means with [results/](results/). It reports [Table 5.1](results/table_5_1.csv) only for a complete collection.

| Collection | Color counts | Mean final reduction | P uses fewer / equal / more colors |
| --- | --- | ---: | ---: |
| 66 PGLib graphs | [Table 5.2](results/table_5_2.csv) | 3.42% | 26 / 38 / 2 |
| 17 Tatva-derived graphs | [Table 5.3](results/table_5_3.csv) | 1.39% | 5 / 9 / 3 |

For each graph, calculate `100 × (H − P) / H` from the unrounded eight-run means. Average these percentages over all graphs in the collection with equal weights.

## Graphs and sources

The runner verifies the supplied graphs and builds only missing ones. Each `.txt.gz` file starts with the graph ID, vertex count, edge count and block size `m`, followed by zero-based edge pairs.

- [PGLib](inputs/pglib/README.md) downloads a fixed v23.07 archive when needed for rebuilding.
- [Tatva](inputs/tatva/README.md) reconstructs graphs locally. Gmsh is needed only to rebuild 13 of the 17 graphs. Some graphs are structural proxies, so their color counts do not directly measure savings in derivative directions for a physical Hessian.

## License and credits

The [MIT License](LICENSE) covers the original code and accompanying software documentation. The graph data and archived experiment results are outside this grant. Third-party materials retain their own terms.

- The [PGLib-OPF catalog](inputs/pglib/cases.csv) lists the sources and credits for all 66 graphs. It identifies 57 source cases under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) and nine in the public domain. See the [conversion and attribution notes](inputs/pglib/README.md#from-buses-to-edges) and [upstream license](inputs/pglib/PGLib-LICENSE.txt).
- The [Tatva catalog](inputs/tatva/cases.csv) links each graph to its example in the [Tatva documentation](https://github.com/smec-ethz/tatva-docs/tree/3da9e88eb995feaccc52e7d4211a79e252758877) (SMEC, ETH Zurich, [LGPL 2.1](https://github.com/smec-ethz/tatva-docs/blob/3da9e88eb995feaccc52e7d4211a79e252758877/LICENSE)). The [builders](inputs/tatva/README.md#what-each-builder-constructs) generate the graph edges locally. [Gmsh](https://gmsh.info/), by Christophe Geuzaine and Jean-François Remacle, is installed separately under [GPL version 2 or later with the Gmsh exception](https://gmsh.info/LICENSE.txt).
