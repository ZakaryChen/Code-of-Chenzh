#!/usr/bin/env python
"""Run the arboreto/pySCENIC GRNBoost2 core without Dask sockets.

The algorithm and SGBM defaults are those used by ``pyscenic grn``.  A
fork-based process pool replaces Dask only because local socket creation is
blocked in this execution environment.
"""

import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse
import csv
import multiprocessing as mp
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import h5py
import numpy as np
import pandas as pd

from arboreto.core import SGBM_KWARGS, infer_partial_network, to_tf_matrix

_X = None
_GENES = None
_TF_MATRIX = None
_TF_NAMES = None
_KWARGS = None
_SEED = 123
_EARLY_STOP = 25


def _read_lines(path):
    with open(path, "r", encoding="utf-8") as handle:
        return [line.rstrip("\n") for line in handle if line.rstrip("\n")]


def _log(message):
    print(f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {message}", flush=True)


def _infer_one(target_index):
    target = _GENES[target_index]
    started = time.time()
    try:
        links = infer_partial_network(
            "GBM", _KWARGS, _TF_MATRIX, _TF_NAMES,
            target, _X[:, target_index], False, _EARLY_STOP, _SEED,
        )
        if links is None or len(links) == 0:
            return target, time.time() - started, 0, None
        links = links[["TF", "target", "importance"]].copy()
        links = links.sort_values("importance", ascending=False)
        return target, time.time() - started, len(links), links
    except Exception as exc:  # keep the run going if one target is degenerate
        return target, time.time() - started, 0, str(exc)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--h5", required=True)
    parser.add_argument("--genes", required=True)
    parser.add_argument("--cells", required=True)
    parser.add_argument("--tfs", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--meta-out", required=True)
    parser.add_argument("--workers", type=int, default=64)
    parser.add_argument("--trees", type=int, default=1000)
    parser.add_argument("--seed", type=int, default=123)
    parser.add_argument("--max-targets", type=int, default=0)
    parser.add_argument("--links-per-target", type=int, default=0)
    args = parser.parse_args()

    global _X, _GENES, _TF_MATRIX, _TF_NAMES, _KWARGS, _SEED
    _SEED = args.seed
    _KWARGS = dict(SGBM_KWARGS)
    _KWARGS["n_estimators"] = args.trees

    _GENES = _read_lines(args.genes)
    cells = _read_lines(args.cells)
    _log(f"Loading expression matrix: {len(cells)} cells x {len(_GENES)} genes")
    with h5py.File(args.h5, "r") as h5:
        _X = np.asarray(h5["data"][:], dtype=np.float32)
    # hdf5r stores the R matrix in the opposite axis order as seen by h5py.
    # Both orientations are accepted so the exporter can be changed safely.
    if _X.shape == (len(_GENES), len(cells)):
        _X = _X.T
    if _X.shape != (len(cells), len(_GENES)):
        raise ValueError(f"Matrix shape {_X.shape} does not match genes/cells")

    tf_input = _read_lines(args.tfs)
    gene_to_upper = {g.upper(): g for g in _GENES}
    tf_names = []
    for tf in tf_input:
        hit = gene_to_upper.get(tf.upper())
        if hit is not None and hit not in tf_names:
            tf_names.append(hit)
    if len(tf_names) < 20:
        raise ValueError(f"Only {len(tf_names)} TF candidates matched expression genes")
    _TF_MATRIX, _TF_NAMES = to_tf_matrix(_X, _GENES, set(tf_names))
    _log(f"TF matrix: {_TF_MATRIX.shape[0]} cells x {_TF_MATRIX.shape[1]} TFs")

    variable = np.nanstd(_X, axis=0) > 0
    target_indices = [i for i in range(len(_GENES)) if variable[i]]
    if args.max_targets > 0:
        target_indices = target_indices[: args.max_targets]
    _log(f"Inferring {len(target_indices)} target genes with {args.workers} processes; "
         f"{args.trees} trees")

    meta_rows = []
    started = time.time()
    n_links = 0
    use_fork = "fork" in mp.get_all_start_methods()
    context = mp.get_context("fork") if use_fork else mp.get_context()
    with open(args.out, "w", newline="", encoding="utf-8") as out_handle:
        writer = csv.writer(out_handle, delimiter="\t")
        writer.writerow(["TF", "target", "importance"])
        out_handle.flush()
        with ProcessPoolExecutor(max_workers=args.workers, mp_context=context) as pool:
            for done, result in enumerate(pool.map(_infer_one, target_indices, chunksize=1), 1):
                target, seconds, n, payload = result
                meta_rows.append((target, seconds, n, "" if not isinstance(payload, str) else payload))
                if isinstance(payload, pd.DataFrame):
                    if args.links_per_target > 0 and len(payload) > args.links_per_target:
                        payload = payload.head(args.links_per_target)
                    for row in payload.itertuples(index=False, name=None):
                        writer.writerow(row)
                    n_links += len(payload)
                if done % 50 == 0 or done == len(target_indices):
                    elapsed = time.time() - started
                    rate = done / max(elapsed, 1e-9)
                    eta = (len(target_indices) - done) / max(rate, 1e-9) / 60.0
                    _log(f"{done}/{len(target_indices)} targets; {n_links} links; "
                         f"elapsed {elapsed/60:.1f} min; ETA {eta:.1f} min")

    meta = pd.DataFrame(meta_rows, columns=["target", "seconds", "n_links", "error"])
    meta.to_csv(args.meta_out, index=False)
    _log(f"Finished GRNBoost2: {n_links} links in {(time.time()-started)/60:.1f} min")


if __name__ == "__main__":
    main()

