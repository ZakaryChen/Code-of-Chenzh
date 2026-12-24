#!/usr/bin/env python
"""Convert the pySCENIC loom written by run_scenic_fly.R into the flat HDF5
input expected by basic_code/python/run_grnboost2_sync.py (dataset "data",
cells x genes, float32), plus genes/cells text files.

Only needed because `pyscenic grn` cannot use Dask in this environment.
"""

import argparse
import numpy as np
import h5py


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--loom", required=True)
    ap.add_argument("--h5", required=True)
    ap.add_argument("--genes", required=True)
    ap.add_argument("--cells", required=True)
    args = ap.parse_args()

    with h5py.File(args.loom, "r") as src:
        mat = src["matrix"]
        n_cells, n_genes = mat.shape
        genes = [g.decode() if isinstance(g, bytes) else str(g)
                 for g in src["row_attrs/Gene"][:]]
        cells = [c.decode() if isinstance(c, bytes) else str(c)
                 for c in src["col_attrs/CellID"][:]]
        print(f"loom: {n_cells} cells x {n_genes} genes; first genes: {genes[:3]}")

        with h5py.File(args.h5, "w") as dst:
            d = dst.create_dataset(
                "data", shape=(n_cells, n_genes), dtype=np.float32,
                chunks=(min(1000, n_cells), min(512, n_genes)),
                compression="gzip", compression_opts=1,
            )
            step = 2000
            for i in range(0, n_cells, step):
                j = min(i + step, n_cells)
                d[i:j, :] = np.asarray(mat[i:j, :], dtype=np.float32)

    with open(args.genes, "w") as fh:
        fh.write("\n".join(genes) + "\n")
    with open(args.cells, "w") as fh:
        fh.write("\n".join(cells) + "\n")
    print(f"wrote {args.h5}, {args.genes} ({len(genes)}), {args.cells} ({len(cells)})")


if __name__ == "__main__":
    main()
