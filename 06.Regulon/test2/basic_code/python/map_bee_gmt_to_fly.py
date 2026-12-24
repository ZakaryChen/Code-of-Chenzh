#!/usr/bin/env python
"""Map honeybee regulon genes to fly ranking symbols for cisTarget ctx.

The new honeybee object already uses orthologue symbols for most genes.  The
mapping therefore tries a direct, case-insensitive ranking match first and only
then falls back to the packaged one-to-one orthologue table.  The expression
matrix and the upstream co-expression modules remain in the object namespace.
"""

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


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--ranking", required=True)
    parser.add_argument("--gmt", required=True)
    parser.add_argument("--gene-map", required=True)
    parser.add_argument("--out-gmt", required=True)
    parser.add_argument("--map-out", required=True)
    parser.add_argument("--summary-out", required=True)
    parser.add_argument("--min-genes", type=int, default=20)
    args = parser.parse_args()

    table = feather.read_table(args.ranking)
    ranking_genes = [c for c in table.column_names if c != "motifs"]
    ranking_by_upper = {}
    for gene in ranking_genes:
        ranking_by_upper.setdefault(gene.upper(), gene)

    fallback_by_name = {}
    fallback_by_id = {}
    with open(args.gene_map, "r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            fly = (row.get("fly_gene_name_upper") or "").strip().upper()
            if not fly:
                continue
            bee_id = (row.get("bee_gene_id") or row.get("bee_gene") or "").strip()
            bee_name = (row.get("bee_gene_name") or "").strip()
            if bee_name:
                fallback_by_name.setdefault(bee_name.upper(), fly)
            if bee_id:
                fallback_by_id.setdefault(bee_id.upper(), fly)

    direct_genes = set()
    fallback_genes = set()
    unmapped_genes = set()

    def map_object_gene(gene):
        direct = ranking_by_upper.get(gene.upper())
        if direct is not None:
            direct_genes.add(gene)
            return direct
        fly_symbol = fallback_by_id.get(gene.upper())
        if fly_symbol is None:
            fly_symbol = fallback_by_name.get(gene.upper())
        if fly_symbol is None:
            unmapped_genes.add(gene)
            return None
        ranking_gene = ranking_by_upper.get(fly_symbol.upper())
        if ranking_gene is not None:
            fallback_genes.add(gene)
        else:
            unmapped_genes.add(gene)
        return ranking_gene

    modules = read_gmt(args.gmt)
    mapped_modules = []
    seen_genes = set()
    dropped_genes = set()
    skipped_tf = []
    for name, desc, genes in modules:
        bee_tf = re.sub(r"\(\+\)$", "", name)
        fly_tf = map_object_gene(bee_tf)
        if fly_tf is None:
            skipped_tf.append(bee_tf)
            continue

        out_genes = []
        for gene in genes:
            seen_genes.add(gene)
            ranking_gene = map_object_gene(gene)
            if ranking_gene is None:
                dropped_genes.add(gene)
            elif ranking_gene not in out_genes:
                out_genes.append(ranking_gene)
        if len(out_genes) < args.min_genes:
            continue

        score = "0"
        match = re.search(r"score=([^;]+)", desc or "")
        if match:
            score = match.group(1)
        mapped_desc = f"tf={fly_tf};bee_tf={bee_tf};score={score}"
        mapped_modules.append((f"{fly_tf}(+)", mapped_desc, out_genes))

    write_gmt(mapped_modules, args.out_gmt)

    with open(args.map_out, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["object_gene", "ranking_gene", "mapped", "mapping_source"])
        for gene in sorted(seen_genes):
            ranking_gene = map_object_gene(gene)
            if ranking_gene is None:
                source = "unmapped"
            elif gene in direct_genes:
                source = "direct_ranking_symbol"
            else:
                source = "one_to_one_orthologue"
            writer.writerow([gene, ranking_gene or "", "yes" if ranking_gene else "no", source])

    with open(args.summary_out, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["metric", "value"])
        writer.writerow(["ranking_genes", len(ranking_genes)])
        writer.writerow(["modules_input", len(modules)])
        writer.writerow(["modules_kept", len(mapped_modules)])
        writer.writerow(["modules_skipped_unmapped_tf", len(skipped_tf)])
        writer.writerow(["unique_genes_input", len(seen_genes)])
        writer.writerow(["unique_genes_dropped", len(dropped_genes)])
        writer.writerow(["direct_ranking_matches", len(direct_genes)])
        writer.writerow(["one_to_one_fallback_matches", len(fallback_genes)])
        writer.writerow(["bee_genes_with_fly_mapping", len(direct_genes) + len(fallback_genes)])

    print(f"ranking genes: {len(ranking_genes)}")
    print(f"modules: {len(modules)} -> {len(mapped_modules)}")
    print(f"unmapped TF modules skipped: {len(skipped_tf)}")
    print(f"genes dropped (no fly/ranking match): {len(dropped_genes)}")
    print(f"mapped genes: {len(direct_genes)} direct; {len(fallback_genes)} one-to-one fallback")


if __name__ == "__main__":
    main()
