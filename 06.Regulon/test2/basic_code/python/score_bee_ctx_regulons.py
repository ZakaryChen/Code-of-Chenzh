#!/usr/bin/env python
"""Parse bee ctx results, map targets and TFs back to bee genes, and run AUCell."""

import argparse
import ast
import json
import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import h5py
import numpy as np
import pandas as pd

from ctxcore.genesig import GeneSignature
from pyscenic.aucell import aucell


def read_lines(path):
    with open(path, "r", encoding="utf-8") as handle:
        return [line.rstrip("\n") for line in handle if line.rstrip("\n")]


def parse_ctx_table(path):
    df = pd.read_csv(path, header=[0, 1])
    if df.shape[1] < 9:
        raise ValueError(f"Unexpected ctx table shape: {df.shape}")
    names = [
        "TF", "MotifID", "AUC", "NES", "MotifSimilarityQvalue",
        "OrthologousIdentity", "Annotation", "Context", "TargetGenes",
        "RankAtMax",
    ]
    df.columns = names[:df.shape[1]]
    if str(df.iloc[0, 0]).strip() == "TF":
        df = df.iloc[1:].copy()

    def targets(value):
        if not isinstance(value, str) or not value.strip():
            return []
        try:
            items = ast.literal_eval(value)
        except (ValueError, SyntaxError):
            return []
        if not isinstance(items, (list, tuple)):
            return []
        return [str(item[0]) if isinstance(item, (list, tuple)) else str(item)
                for item in items]

    modules = []
    for row in df.to_dict("records"):
        tf = str(row["TF"]).strip()
        genes = targets(row.get("TargetGenes", ""))
        if not tf or tf == "nan" or not genes:
            continue
        modules.append({
            "tf_fly": tf,
            "genes_fly": genes,
            "nes": float(row["NES"]) if pd.notna(row["NES"]) else float("nan"),
            "motif": "" if pd.isna(row.get("MotifID")) else str(row["MotifID"]),
        })
    return modules


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--h5", required=True)
    parser.add_argument("--genes", required=True)
    parser.add_argument("--cells", required=True)
    parser.add_argument("--ctx-file", required=True)
    parser.add_argument("--gene-map", required=True)
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--auc-threshold", type=float, default=0.05)
    parser.add_argument("--workers", type=int, default=8)
    args = parser.parse_args()

    genes = read_lines(args.genes)
    cells = read_lines(args.cells)
    with h5py.File(args.h5, "r") as h5:
        X = np.asarray(h5["data"][:], dtype=np.float32)
    if X.shape == (len(genes), len(cells)):
        X = X.T
    if X.shape != (len(cells), len(genes)):
        raise ValueError(f"Matrix shape {X.shape} does not match genes/cells")
    ex_mtx = pd.DataFrame(X, index=cells, columns=genes)

    map_df = pd.read_csv(args.gene_map, sep=None, engine="python")
    # When several object genes map to one ranking symbol, prefer the object
    # gene whose own symbol already equals the ranking symbol.  This avoids
    # replacing an already-converted gene by an arbitrary orthologue alias.
    bee_by_fly = {}
    bee_priority = {}
    for row in map_df.itertuples(index=False):
        ranking_gene = str(row.ranking_gene)
        object_gene = str(row.object_gene)
        if ranking_gene in ("", "nan") or object_gene in ("", "nan"):
            continue
        direct = object_gene.upper() == ranking_gene.upper()
        priority = 0 if direct else 1
        old = bee_priority.get(ranking_gene)
        if old is None or priority < old:
            bee_by_fly[ranking_gene] = object_gene
            bee_priority[ranking_gene] = priority
    modules = parse_ctx_table(args.ctx_file)
    print(f"ctx motif rows: {len(modules)}")

    grouped = {}
    for module in modules:
        tf_bee = bee_by_fly.get(module["tf_fly"], module["tf_fly"])
        target_bee = []
        for gene in module["genes_fly"]:
            bee_gene = bee_by_fly.get(gene, gene)
            if bee_gene in genes and bee_gene not in target_bee:
                target_bee.append(bee_gene)
        if len(target_bee) < 2:
            continue
        if tf_bee not in grouped:
            grouped[tf_bee] = {
                "tf_bee": tf_bee, "tf_fly": module["tf_fly"],
                "genes_bee": [], "best_module": module,
                "motifs": [], "n_motifs": 0,
            }
        entry = grouped[tf_bee]
        for gene in target_bee:
            if gene not in entry["genes_bee"]:
                entry["genes_bee"].append(gene)
        if module["motif"] and module["motif"] not in entry["motifs"]:
            entry["motifs"].append(module["motif"])
        entry["n_motifs"] += 1
        old_nes = entry["best_module"]["nes"]
        new_nes = module["nes"]
        if pd.isna(old_nes) or (not pd.isna(new_nes) and new_nes > old_nes):
            entry["best_module"] = module

    selected = []
    for entry in grouped.values():
        best = entry["best_module"]
        selected.append({
            "tf_bee": entry["tf_bee"], "tf_fly": entry["tf_fly"],
            "genes_bee": entry["genes_bee"], "nes": best["nes"],
            "motif": best["motif"], "motifs": entry["motifs"],
            "n_motifs": entry["n_motifs"],
        })
    selected.sort(key=lambda x: x["tf_fly"].upper())
    print(f"representative motif-pruned bee regulons: {len(selected)}")

    os.makedirs(args.outdir, exist_ok=True)
    gmt_path = os.path.join(args.outdir, "regulons.gmt")
    with open(gmt_path, "w", encoding="utf-8") as handle:
        for module in selected:
            name = f"{module['tf_bee']}(+)"
            desc = (f"tf={module['tf_bee']};tf_fly={module['tf_fly']};"
                    f"nes={module['nes']:.6g};n_motifs={module['n_motifs']};"
                    f"motif={module['motif']}")
            handle.write("\t".join([name, desc] + module["genes_bee"]) + "\n")

    rows = []
    summary = []
    signatures = []
    for module in selected:
        name = f"{module['tf_bee']}(+)"
        signatures.append(GeneSignature(name=name, gene2weight=module["genes_bee"]))
        for gene in module["genes_bee"]:
            rows.append({
                "regulon": name, "TF": module["tf_bee"],
                "TF_bee": module["tf_bee"], "TF_fly": module["tf_fly"],
                "target": gene, "weight": 1.0,
                "n_genes": len(module["genes_bee"]),
                "nes": module["nes"], "motif": module["motif"],
                "n_motifs": module["n_motifs"],
            })
        summary.append({
            "TF": module["tf_bee"], "TF_bee": module["tf_bee"],
            "TF_fly": module["tf_fly"], "regulon": name,
            "n_genes": len(module["genes_bee"]),
            "sum_weight": float(len(module["genes_bee"])),
            "max_weight": 1.0, "nes": module["nes"],
            "motif": module["motif"], "n_motifs": module["n_motifs"],
            "motifs": ";".join(module["motifs"]),
        })
    pd.DataFrame(rows).to_csv(os.path.join(args.outdir, "tfs_target.tsv"),
                              sep="\t", index=False)
    pd.DataFrame(summary).sort_values("nes", ascending=False).to_csv(
        os.path.join(args.outdir, "regulon_summary.csv"), index=False
    )

    print(f"Running AUCell for {len(signatures)} regulons")
    auc = aucell(
        ex_mtx, signatures, auc_threshold=args.auc_threshold,
        noweights=False, normalize=False, seed=123,
        num_workers=max(1, args.workers),
    )
    auc.index.name = "cell_id"
    auc.to_csv(os.path.join(args.outdir, "auc_mtx.csv"))
    with open(os.path.join(args.outdir, "regulon_build_summary.json"), "w") as handle:
        json.dump({
            "ctx_motif_rows": int(len(modules)),
            "motif_pruned_regulons": int(len(selected)),
            "auc_cells": int(auc.shape[0]),
            "auc_regulons": int(auc.shape[1]),
            "auc_threshold": args.auc_threshold,
            "motif_pruned": True,
            "namespace": "bee network; fly dm6 ctx via 1:1 orthologues",
        }, handle, indent=2)
    print(f"AUCell matrix: {auc.shape[0]} cells x {auc.shape[1]} regulons")


if __name__ == "__main__":
    main()
