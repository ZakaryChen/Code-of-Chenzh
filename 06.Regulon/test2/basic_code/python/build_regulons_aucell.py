#!/usr/bin/env python
"""Build co-expression modules and score them with pySCENIC AUCell."""

import argparse
import json
import os
import time

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import h5py
import numpy as np
import pandas as pd

from pyscenic.aucell import aucell
from pyscenic.utils import modules_from_adjacencies


def read_lines(path):
    with open(path, "r", encoding="utf-8") as handle:
        return [line.rstrip("\n") for line in handle if line.rstrip("\n")]


def log(message):
    print(f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {message}", flush=True)


def write_gmt(modules, path):
    with open(path, "w", encoding="utf-8") as handle:
        for module in modules:
            genes = sorted(module.genes)
            desc = module.metadata(field_separator=";")
            handle.write(module.name + "\t" + desc + "\t" + "\t".join(genes) + "\n")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--h5", required=True)
    parser.add_argument("--genes", required=True)
    parser.add_argument("--cells", required=True)
    parser.add_argument("--adjacencies", required=True)
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--auc-threshold", type=float, default=0.05)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--min-genes", type=int, default=20)
    parser.add_argument("--tf-map", default=None,
                        help="Optional TSV with bee_gene and fly_gene_name columns")
    args = parser.parse_args()

    genes = read_lines(args.genes)
    cells = read_lines(args.cells)
    tf_fly_map = {}
    if args.tf_map:
        tf_map = pd.read_csv(args.tf_map, sep="\t")
        for row in tf_map.itertuples(index=False):
            if getattr(row, "usable_for_ctx", False) and pd.notna(row.fly_gene_name):
                tf_fly_map[str(row.bee_gene)] = str(row.fly_gene_name)
    log(f"Loading expression: {len(cells)} cells x {len(genes)} genes")
    with h5py.File(args.h5, "r") as h5:
        X = np.asarray(h5["data"][:], dtype=np.float32)
    if X.shape == (len(genes), len(cells)):
        X = X.T
    if X.shape != (len(cells), len(genes)):
        raise ValueError(f"Matrix shape {X.shape} does not match genes/cells")
    ex_mtx = pd.DataFrame(X, index=cells, columns=genes)
    log("Loading GRNBoost2 adjacencies")
    adj = pd.read_csv(args.adjacencies, sep="\t")
    required = {"TF", "target", "importance"}
    if not required.issubset(adj.columns):
        raise ValueError(f"Adjacency columns must include {required}")
    adj = adj.dropna(subset=["TF", "target", "importance"]).copy()
    adj = adj[adj["TF"].isin(genes) & adj["target"].isin(genes)]
    log(f"Adjacencies retained: {len(adj):,} links; "
        f"{adj.TF.nunique()} TFs; {adj.target.nunique()} targets")

    log("Building modules with pyscenic.utils.modules_from_adjacencies")
    modules = modules_from_adjacencies(
        adj, ex_mtx,
        # Without cisTarget motif pruning, quantile-threshold and
        # top-regulator modules can become huge and non-specific. Restrict V2
        # to pySCENIC's per-TF top-target modules (typically <=51 genes
        # including the TF), which remain interpretable.
        thresholds=(),
        top_n_targets=(50,),
        top_n_regulators=(),
        min_genes=args.min_genes,
        absolute_thresholds=False,
        rho_dichotomize=True,
        keep_only_activating=True,
        rho_threshold=0.03,
        rho_mask_dropouts=False,
    )
    log(f"Modules before de-duplication: {len(modules)}")

    # One representative activating module per TF: largest gene set, then
    # largest summed weight. This avoids duplicate regulon names downstream.
    best = {}
    for module in modules:
        tf = module.transcription_factor
        key = (len(module.genes), sum(float(v) for v in module.weights))
        if tf not in best or key > best[tf][0]:
            best[tf] = (key, module)
    modules_best = [item[1].copy(name=f"{item[1].transcription_factor}(+)")
                    for item in best.values()]
    modules_best = sorted(modules_best, key=lambda m: m.transcription_factor)
    all_renamed = []
    seen_names = {}
    for module in modules:
        base = f"{module.transcription_factor}(+)_top{len(module.genes)}"
        seen_names[base] = seen_names.get(base, 0) + 1
        name = base if seen_names[base] == 1 else f"{base}#{seen_names[base]}"
        all_renamed.append(module.copy(name=name))
    log(f"Representative modules: {len(modules_best)}")

    os.makedirs(args.outdir, exist_ok=True)
    write_gmt(all_renamed, os.path.join(args.outdir, "regulons_all.gmt"))
    write_gmt(modules_best, os.path.join(args.outdir, "regulons.gmt"))

    rows = []
    for module in modules_best:
        for gene in sorted(module.genes):
            rows.append({
                "regulon": module.name,
                "TF": module.transcription_factor,
                "target": gene,
                "weight": float(module.gene2weight.get(gene, 1.0)),
                "n_genes": len(module.genes),
                "TF_fly": tf_fly_map.get(module.transcription_factor, ""),
            })
    pd.DataFrame(rows).to_csv(os.path.join(args.outdir, "tfs_target.tsv"),
                              sep="\t", index=False)

    summary = pd.DataFrame([
        {"TF": m.transcription_factor, "regulon": m.name,
         "n_genes": len(m.genes),
         "sum_weight": float(sum(m.weights)),
         "max_weight": float(max(m.weights)) if m.weights else 0.0,
         "TF_fly": tf_fly_map.get(m.transcription_factor, "")}
        for m in modules_best
    ]).sort_values("n_genes", ascending=False)
    summary.to_csv(os.path.join(args.outdir, "regulon_summary.csv"), index=False)

    log(f"Running AUCell for {len(modules_best)} regulons "
        f"(auc_threshold={args.auc_threshold})")
    auc = aucell(
        ex_mtx, modules_best, auc_threshold=args.auc_threshold,
        noweights=False, normalize=False, seed=123,
        num_workers=max(1, args.workers),
    )
    auc.index.name = "cell_id"
    auc.to_csv(os.path.join(args.outdir, "auc_mtx.csv"))
    log(f"AUCell matrix: {auc.shape[0]} cells x {auc.shape[1]} regulons")

    with open(os.path.join(args.outdir, "regulon_build_summary.json"), "w") as handle:
        json.dump({
            "adjacencies": int(len(adj)),
            "tfs_in_network": int(adj.TF.nunique()),
            "targets_in_network": int(adj.target.nunique()),
            "modules_all": int(len(modules)),
            "modules_representative": int(len(modules_best)),
            "module_rule": "top_n_targets=50 per TF; min_genes=20; no quantile thresholds; no top-regulator modules",
            "auc_cells": int(auc.shape[0]),
            "auc_regulons": int(auc.shape[1]),
            "auc_threshold": args.auc_threshold,
            "motif_pruned": False,
            "note": "co-expression modules; motif pruning is a separate ctx stage",
        }, handle, indent=2)
    log("Wrote regulons, TF-target table, AUCell matrix and summary")


if __name__ == "__main__":
    main()

