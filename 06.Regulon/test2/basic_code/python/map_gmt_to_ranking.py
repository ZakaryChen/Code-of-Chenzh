#!/usr/bin/env python
"""Map V2 gene symbols to the case used by the dm6 cisTarget ranking."""

import argparse
import csv
import re

import pyarrow.feather as feather


def read_gmt(path):
    modules = []
    with open(path, "r", encoding="utf-8") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 3:
                continue
            modules.append((fields[0], fields[1], fields[2:]))
    return modules


def write_gmt(modules, path):
    with open(path, "w", encoding="utf-8") as handle:
        for name, desc, genes in modules:
            handle.write("\t".join([name, desc] + genes) + "\n")


def map_name(name, gene_map):
    base = re.sub(r"\(\+\)$", "", name)
    mapped = gene_map.get(base.upper())
    return f"{mapped}(+)" if mapped else name


def map_description(desc, gene_map):
    def repl(match):
        value = match.group(1)
        return "tf=" + (gene_map.get(value.upper(), value))

    return re.sub(r"tf=([^;]+)", repl, desc)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--ranking", required=True)
    parser.add_argument("--gmt", required=True)
    parser.add_argument("--out-gmt", required=True)
    parser.add_argument("--map-out", required=True)
    parser.add_argument("--summary-out", required=True)
    parser.add_argument("--min-genes", type=int, default=20)
    args = parser.parse_args()

    table = feather.read_table(args.ranking)
    ranking_genes = [c for c in table.column_names if c != "motifs"]
    gene_map = {}
    for gene in ranking_genes:
        key = gene.upper()
        if key not in gene_map:
            gene_map[key] = gene

    modules = read_gmt(args.gmt)
    mapped_modules = []
    kept_rows = []
    dropped_genes = set()
    for name, desc, genes in modules:
        out_genes = []
        for gene in genes:
            hit = gene_map.get(gene.upper())
            if hit is None:
                dropped_genes.add(gene)
            elif hit not in out_genes:
                out_genes.append(hit)
        if len(out_genes) < args.min_genes:
            continue
        mapped_modules.append((map_name(name, gene_map), map_description(desc, gene_map), out_genes))
        kept_rows.append((name, map_name(name, gene_map), len(genes), len(out_genes)))

    write_gmt(mapped_modules, args.out_gmt)
    with open(args.map_out, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["object_gene", "ranking_gene", "mapped"])
        for gene in sorted(dropped_genes.union({g for _, _, genes in modules for g in genes})):
            hit = gene_map.get(gene.upper(), "")
            writer.writerow([gene, hit, "yes" if hit else "no"])
    with open(args.summary_out, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["metric", "value"])
        writer.writerow(["ranking_genes", len(ranking_genes)])
        writer.writerow(["modules_input", len(modules)])
        writer.writerow(["modules_kept", len(mapped_modules)])
        writer.writerow(["unique_genes_input", len({g for _, _, genes in modules for g in genes})])
        writer.writerow(["unique_genes_dropped", len(dropped_genes)])

    print(f"ranking genes: {len(ranking_genes)}")
    print(f"modules: {len(modules)} -> {len(mapped_modules)}")
    print(f"genes dropped (not in ranking): {len(dropped_genes)}")


if __name__ == "__main__":
    main()

