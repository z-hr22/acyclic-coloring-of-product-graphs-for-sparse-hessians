"""Run P on the base graph and lift both colorings to the variable graph."""

# Run file (F5) for P only. Command-line arguments take precedence.
CASES = ["4601_goc", "A2"]    # Use "all" for all 83 graphs.
OUTPUT_DIR = "work/P"
N_JOBS = 1


def run_P(n, edges, m, batch):
    """Compute P-1 and P-2 from a single run on the n-vertex base graph."""
    from H import H, csr

    base_graph = csr(n, edges, 1)
    # A base vertex takes the smallest of its m component keys for vertex ties.
    initial, final, attempts = H(base_graph, batch, vertex_keys=m)
    return lift(initial, m), lift(final, m), attempts


def lift(colors, m):
    """Assign color m*colors[v] + a to variable (v, a), with 0 <= a < m."""
    import numpy as np

    return (m * colors[:, None] + np.arange(m, dtype=np.int32)).ravel()


if __name__ == "__main__":
    import sys
    from pathlib import Path

    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from run import main

    main("P", __doc__, cases=CASES, output_dir=OUTPUT_DIR, jobs=N_JOBS)
