# PGLib-OPF power-grid graphs

All 66 base graphs in [graphs/](graphs/) were derived from the 66 top-level MATPOWER cases in [PGLib-OPF v23.07](https://github.com/power-grid-lib/pglib-opf/tree/dc6be4b2f85ca0e776952ec22cbd4c22396ea5a3). The [catalog](cases.csv) identifies each source and table label. Variants in the `api` and `sad` subdirectories are excluded. The cases 30_as and 30_ieee have the same topology and separate records.

## Check or rebuild the graphs

From the package root, choose a case or the full collection.

```sh
python inputs/pglib/prepare.py --case 4601_goc
python inputs/pglib/prepare.py --all
```

These commands check existing files and generate only missing graphs. To regenerate all 66 even when cached, run

```sh
python inputs/pglib/prepare.py --all --rebuild
```

When a graph needs to be built, [prepare.py](prepare.py) uses `work/sources/pglib-v23.07.zip`. If absent, it automatically downloads the [pinned ZIP](https://codeload.github.com/power-grid-lib/pglib-opf/zip/dc6be4b2f85ca0e776952ec22cbd4c22396ea5a3) from GitHub. Both a single case and the full collection use this commit. The script checks the ZIP and reads the selected files in place. It parses the case data without executing MATLAB code.

If the network is unavailable or the saved archive is invalid, supply an intact copy of the same GitHub download. Substitute its local path below.

```sh
python inputs/pglib/prepare.py --all --rebuild --source /path/to/pglib-v23.07.zip
```

## From buses to edges

We numbered buses from zero in MATPOWER row order and joined the endpoints of each active branch with an undirected edge. We removed loops and merged parallel edges. The voltage angle and magnitude give two variables per bus. The [graph files](../../README.md) contain connectivity and block size only. Rebuilding them requires no power-flow solve.

## Sources and credits

The IEEE PES Task Force on Benchmarks for Validation of Emerging Power System Algorithms curates the [Power Grid Library](https://arxiv.org/abs/1908.02788). We used the release of 23 July 2023. The [catalog](cases.csv) gives the source credit, copyright notice where supplied, and license or public-domain status for each case. Its source links lead to the original case headers, including earlier modifications and reuse contacts. See the [upstream license](PGLib-LICENSE.txt) and [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Nine headers identify public-domain models. The RTE and PEGASE providers caution against using their test cases for grid operation or planning.

The [SNEM cases](https://arxiv.org/abs/2306.08176) `197_snem` and `1803_snem` build on S-NEM2300bus by F. Arraño-Vargas and G. Konstantinou ([paper 1](https://doi.org/10.1109/TII.2022.3178713), [paper 2](https://doi.org/10.1109/ISGTAsia49270.2021.9715654)).

### References requested by case providers

The numbers in the catalog refer to the following publications.

1. A. B. Birchfield, T. Xu, K. M. Gegner, K. S. Shetye and T. J. Overbye, “Grid Structural Characteristics as Validation Criteria for Synthetic Networks,” IEEE Transactions on Power Systems, 2017.
2. J. M. Snodgrass, “Tractable Algorithms for Constructing Electric Power Network Models,” PhD thesis, University of Wisconsin–Madison, 2021.
3. S. Fliscounakis, P. Panciatici, F. Capitanescu and L. Wehenkel, “Contingency ranking with respect to overloads in very large power systems taking into account uncertainty, preventive and corrective actions,” IEEE Transactions on Power Systems, 28(4), 4909–4917, 2013. https://doi.org/10.1109/TPWRS.2013.2251015
4. C. Josz, S. Fliscounakis, J. Maeght and P. Panciatici, “AC Power Flow Data in MATPOWER and QCQP Format: iTesla, RTE Snapshots, and PEGASE.” https://arxiv.org/abs/1603.01533
5. F. Villella, S. Leclerc, I. Erlich and S. Rapoport, “PEGASE pan-European test-beds for testing of algorithms on very large scale power systems,” IEEE PES ISGT Europe, 2012.
6. F. Capitanescu and L. Wehenkel, “Experiments with the interior-point method for solving large scale optimal power flow problems,” Electric Power Systems Research, 2013.
7. F. Capitanescu, “Suppressing ineffective control actions in optimal power flow problems,” IET Generation, Transmission & Distribution, 2020.
