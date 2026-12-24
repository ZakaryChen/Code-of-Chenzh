#!/usr/bin/env python
"""Parse motif-pruned ctx output, map genes back, and score with AUCell."""

import argparse
import ast
import json
import os
import re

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


def parse_gmt(path):
    modules = []
    with open(path, "r", encoding="utf-8") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 3:
                continue
            desc = fields[1]
            meta = {}
            for part in desc.split(";"):
                if "=" in part:
                    key, value = part.split("=", 1)
                    meta[key.strip()] = value.strip()
            tf = meta.get("tf") or re.sub(r"\(\+\)$", "", fields[0])
            nes = float(meta.get("nes", "nan")) if meta.get("nes", "nan") not in ("", "nan") else float("nan")
            modules.append({
                "name": fields[0], "description": desc, "genes": fields[2:],
                "tf": tf, "nes": nes, "motif": meta.get("motif", ""),
            })
    return modules


def parse_ctx_table(path):
    """Read pySCENIC's two-row CSV header without relying on its index labels."""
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

    def target_genes(value):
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
        if not tf or tf == "nan":
            continue
        genes = target_genes(row.get("TargetGenes", ""))
        if not genes:
            continue
        modules.append({
            "name": f"{tf}(+)", "description": "",
            "genes": genes, "tf": tf,
            "nes": float(row["NES"]) if pd.notna(row["NES"]) else float("nan"),
            "motif": "" if pd.isna(row.get("MotifID")) else str(row["MotifID"]),
            "n_motifs": 1,
        })
    return modules


def parse_ctx(path):
    if path.lower().endswith((".csv", ".tsv", ".txt")):
        return parse_ctx_table(path)
    return parse_gmt(path)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--h5", required=True)
    parser.add_argument("--genes", required=True)
    parser.add_argument("--cells", required=True)
    parser.add_argument("--ctx-file", "--ctx-gmt", dest="ctx_file", required=True)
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

    map_df = pd.read_csv(args.gene_map)
    object_by_ranking = {
        str(row.ranking_gene): str(row.object_gene)
        for row in map_df.itertuples(index=False) if str(row.ranking_gene) != "nan"
    }
    modules = parse_ctx(args.ctx_file)
    print(f"ctx modules: {len(modules)}")

    # Collapse all enriched motifs to one regulon per TF.  As in pySCENIC's
    # df2regulons, targets are the union across motifs; NES and motif metadata
    # come from the strongest motif.
    best = {}
    for module in modules:
        tf_ranking = module["tf"]
        genes_object = []
        for gene in module["genes"]:
            hit = object_by_ranking.get(gene, gene)
            if hit in genes and hit not in genes_object:
                genes_object.append(hit)
        if len(genes_object) < 2:
            continue
        if tf_ranking not in best:
            best[tf_ranking] = {
                "tf": tf_ranking, "genes_object": [],
                "best_module": module, "motifs": [], "n_motifs": 0,
            }
        entry = best[tf_ranking]
        for gene in genes_object:
            if gene not in entry["genes_object"]:
                entry["genes_object"].append(gene)
        if module["motif"] and module["motif"] not in entry["motifs"]:
            entry["motifs"].append(module["motif"])
        entry["n_motifs"] += 1
        old_nes = entry["best_module"]["nes"]
        new_nes = module["nes"]
        if pd.isna(old_nes) or (not pd.isna(new_nes) and new_nes > old_nes):
            entry["best_module"] = module

    selected = []
    for entry in best.values():
        best_module = entry["best_module"]
        selected.append({
            "tf": entry["tf"], "genes_object": entry["genes_object"],
            "nes": best_module["nes"], "motif": best_module["motif"],
            "motifs": entry["motifs"], "n_motifs": entry["n_motifs"],
        })
    selected.sort(key=lambda x: x["tf"])
    print(f"representative motif-pruned regulons: {len(selected)}")

    os.makedirs(args.outdir, exist_ok=True)
    gmt_path = os.path.join(args.outdir, "regulons.gmt")
    with open(gmt_path, "w", encoding="utf-8") as handle:
        for module in selected:
            name = f"{module['tf']}(+)"
            desc = (f"tf={module['tf']};nes={module['nes']:.6g};"
                    f"n_motifs={module['n_motifs']};motif={module['motif']}")
            handle.write("\t".join([name, desc] + module["genes_object"]) + "\n")

    rows = []
    summary = []
    signatures = []
    for module in selected:
        name = f"{module['tf']}(+)"
        signatures.append(GeneSignature(name=name, gene2weight=module["genes_object"]))
        for gene in module["genes_object"]:
            rows.append({
                "regulon": name, "TF": module["tf"], "target": gene,
                "weight": 1.0, "n_genes": len(module["genes_object"]),
                "nes": module["nes"], "motif": module["motif"],
                "n_motifs": module["n_motifs"],
            })
        summary.append({
            "TF": module["tf"], "regulon": name,
            "n_genes": len(module["genes_object"]),
            "sum_weight": float(len(module["genes_object"])),
            "max_weight": 1.0,
            "nes": module["nes"], "motif": module["motif"],
            "n_motifs": module["n_motifs"],
            "motifs": ";".join(module["motifs"]),
        })
    pd.DataFrame(rows).to_csv(os.path.join(args.outdir, "tfs_target.tsv"), sep="\t", index=False)
    pd.DataFrame(summary).sort_values("nes", ascending=False).to_csv(
        os.path.join(args.outdir, "regulon_summary.csv"), index=False
    )

    print(f"Running AUCell for {len(signatures)} regulons")
    auc = aucell(
        ex_mtx, signatures, auc_threshold=args.auc_threshold,
        noweights=False, normalize=False, seed=123, num_workers=max(1, args.workers),
    )
    auc.index.name = "cell_id"
    auc.to_csv(os.path.join(args.outdir, "auc_mtx.csv"))
    with open(os.path.join(args.outdir, "regulon_build_summary.json"), "w") as handle:
        json.dump({
            "ctx_modules": int(len(modules)),
            "motif_pruned_regulons": int(len(selected)),
            "auc_cells": int(auc.shape[0]),
            "auc_regulons": int(auc.shape[1]),
            "auc_threshold": args.auc_threshold,
            "motif_pruned": True,
        }, handle, indent=2)
    print(f"AUCell matrix: {auc.shape[0]} cells x {auc.shape[1]} regulons")


if __name__ == "__main__":
    main()

