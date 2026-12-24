# An Acyclic Coloring Method Using Product Structure for Sparse Hessian Computation

Haoran Zhang, Ziyou Zhang, and Qianchuan Zhao

This repository reproduces Tables 5.1–5.3. We study acyclic coloring for sparse Hessians whose variable graphs are lexicographic products of the form $G \circ K_m$ or admit a cover of this form.

We combine established techniques for greedy acyclic coloring into a method H for general graphs. H uses incidence-degree (ID) and smallest-last (SL) orderings. It keeps the best of several initial greedy colorings, then tries to reduce the color count by restarting with successively smaller fixed palettes.

We compare two ways of coloring the same product graph.

- **Direct H** ([H.py](code/H.py)) runs H on the product graph $G \circ K_m$.
- **P** ([P.py](code/P.py)) runs H on the base graph $G$ and lifts each base color to a complete block of $m$ colors.

Both methods use the same coloring rules and attempt budgets so we can study how exploiting the product structure affects the number of colors used.

All 83 input graphs are included. Use Python 3.12 and run the commands from the repository root.

## Recalculate the tables from the archive

Recalculate Tables 5.1–5.3 from the [1,328 archived runs](results/runs.csv) using only the Python standard library.

```sh
python code/summarize.py
```

The tables are saved in `work/recalculated/`.

## Run the experiments

Install the dependencies for coloring.

```sh
python -m pip install -r requirements.txt
```

### Run two examples

```sh
python code/run.py
```

The first run compiles the coloring routines. Each method runs eight times on each of the two graphs. The expected mean color counts are shown below.

| Graph | Initial P-1 | Initial H-1 | Final P-2 | Final H-2 |
| --- | ---: | ---: | ---: | ---: |
| 4601_goc | 8 | 7.875 | 6 | 7 |
| A2 | 6 | 6 | 6 | 6 |

Color vectors and logs are saved in `work/example/raw/`. The 32 run records and their summaries are saved in `work/example/summary/`.

### Run all 83 graphs

```sh
python code/run.py --all --jobs 4 --out work/full
```

This runs both methods with four worker processes and saves color vectors and logs in `work/full/`.

```sh
python code/summarize.py --raw work/full --out work/full-summary
```

The run records and Tables 5.1–5.3 are saved in `work/full-summary/`.

### Run H and P separately

```sh
python code/H.py
python code/P.py
```

Both commands use the same two examples as `code/run.py`. H saves its results in `work/H/` and P in `work/P/`. Combine the two sets of runs with the following command.

```sh
python code/summarize.py --raw work/H/raw work/P/raw --out work/paired
```

The combined results are saved in `work/paired/`.

Commands without arguments create a numbered directory on repeat runs (for example, `work/H_2/`). Use the corresponding paths when combining later runs. Each explicit `--out` path must be a new directory.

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
