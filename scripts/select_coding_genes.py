#!/usr/bin/env python3
"""select_coding_genes.py — choose the genes that enter differential expression.

A de novo catalogue also holds open reading frames that Prodigal predicts on
non-coding RNA (rRNA, tRNA/tmRNA, other ncRNAs) and on library artefacts. In
total-RNA libraries these can carry most of the counts of the filtered genes.

  --gene_set coding  keep the filtered genes with protein-level evidence: a hit
                     in the eggNOG-mapper annotations and, with --ncrna_hits, no
                     match to a structural ncRNA (screen_ncrna.py) (default)
  --gene_set all     copy the filtered matrix unchanged (behaviour before v1.1.0)

The selected matrix keeps the input's lines byte for byte (header plus the
selected rows), so the "all" mode output is identical to its input.

The JSON summary is written in both modes: genes and Salmon counts (NumReads)
in the filtered set and in its protein-evidence subset, overall and per sample,
and the genes and counts that the ncRNA screen removed.
"""
import argparse
import json
import os
import shutil
import sys

import pandas as pd

ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
ap.add_argument("--matrix", required=True,
                help="filtered matrix (transcript_abundance_quantification_table_filter.csv)")
ap.add_argument("--annotations", required=True, help="eggNOG-mapper .emapper.annotations")
ap.add_argument("--samplesheet", required=True, help="samplesheet with 'sample' and 'sra' columns")
ap.add_argument("--quant_dir", required=True, help="directory with <sra>_quant/quant.sf")
ap.add_argument("--gene_set", choices=["coding", "all"], default="coding")
ap.add_argument("--ncrna_hits", default=None,
                help="ncrna_hits.tsv from screen_ncrna.py: genes with an eggNOG-mapper hit that "
                     "match a structural ncRNA are not counted as protein-level evidence")
ap.add_argument("--ncrna_json", default=None, help="ncrna_screen.json (copied into the summary)")
ap.add_argument("--out_matrix", required=True)
ap.add_argument("--out_json", required=True)
a = ap.parse_args()


def annotated_ids(path):
    """Query IDs of the eggNOG-mapper annotation rows (comment lines start with '#')."""
    ids = set()
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            ids.add(line.split("\t", 1)[0].strip())
    return ids


def row_id(line):
    return line.split(",", 1)[0].strip().strip('"')


def ncrna_genes(path):
    """Genes listed in ncrna_hits.tsv, with the families each one matched."""
    genes = {}
    with open(path) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        gi, ti, fi, ai = (head.index(c) for c in ("gene", "tool", "family", "accession"))
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < len(head):
                continue
            tool = {"aragorn": "ARAGORN", "sortmerna": "SortMeRNA"}.get(p[ti], p[ti])
            label = f"{p[fi]} ({p[ai]})" if p[ti] == "cmscan" else f"{p[fi]} ({tool})"
            genes.setdefault(p[gi], set()).add(label)
    return genes


annot = annotated_ids(a.annotations)
ncrna = ncrna_genes(a.ncrna_hits) if a.ncrna_hits else {}

with open(a.matrix) as fh:
    header = fh.readline()
    rows = fh.readlines()
filtered = [row_id(r) for r in rows]
filtered_set = set(filtered)
eggnog_set = filtered_set & annot
excluded_set = {g for g in eggnog_set if g in ncrna}
coding_set = eggnog_set - excluded_set

if a.gene_set == "coding" and not eggnog_set:
    sys.exit("ERROR: no filtered gene has an eggNOG-mapper hit, so no gene would enter "
             "DESeq2. Check the eggNOG-mapper output, or set deseq2.gene_set: \"all\".")
if a.gene_set == "coding" and not coding_set:
    sys.exit("ERROR: every filtered gene with an eggNOG-mapper hit matches a structural "
             "ncRNA, so no gene would enter DESeq2. Check ncrna_screen.families, or set "
             "deseq2.gene_set: \"all\".")

os.makedirs(os.path.dirname(os.path.abspath(a.out_matrix)), exist_ok=True)
if a.gene_set == "all":
    shutil.copyfile(a.matrix, a.out_matrix)
    n_written = len(rows)
else:
    keep = [r for r, g in zip(rows, filtered) if g in coding_set]
    with open(a.out_matrix, "w") as fh:
        fh.write(header)
        fh.writelines(keep)
    n_written = len(keep)

# Salmon counts per sample, filtered set vs protein-evidence subset
ss = pd.read_csv(a.samplesheet)
per_sample = {}
tot_f = tot_c = tot_x = 0.0
for _, r in ss.iterrows():
    qf = os.path.join(a.quant_dir, f"{r['sra']}_quant", "quant.sf")
    q = pd.read_csv(qf, sep="\t", usecols=["Name", "NumReads"])
    q = q[q["Name"].isin(filtered_set)]
    f_counts = float(q["NumReads"].sum())
    c_counts = float(q.loc[q["Name"].isin(coding_set), "NumReads"].sum())
    x_counts = float(q.loc[q["Name"].isin(excluded_set), "NumReads"].sum())
    tot_f += f_counts
    tot_c += c_counts
    tot_x += x_counts
    per_sample[str(r["sample"])] = {
        "counts_filtered": round(f_counts, 1),
        "counts_with_protein_evidence": round(c_counts, 1),
        "pct_counts_with_protein_evidence": round(100 * c_counts / f_counts, 1) if f_counts else None,
    }

pcts = [v["pct_counts_with_protein_evidence"] for v in per_sample.values()
        if v["pct_counts_with_protein_evidence"] is not None]
screen = None
if a.ncrna_hits:
    by_family = {}
    for g in excluded_set:
        for label in ncrna[g]:
            by_family[label] = by_family.get(label, 0) + 1
    screen = {
        "n_excluded": len(excluded_set),
        "pct_of_eggnog_hit_genes": round(100 * len(excluded_set) / len(eggnog_set), 1)
                                   if eggnog_set else None,
        "counts_excluded": round(tot_x, 1),
        "pct_counts_excluded": round(100 * tot_x / tot_f, 1) if tot_f else None,
        "pct_of_eggnog_hit_counts": round(100 * tot_x / (tot_c + tot_x), 1) if tot_c + tot_x else None,
        "genes_by_family": dict(sorted(by_family.items(), key=lambda kv: (-kv[1], kv[0]))),
    }
    if a.ncrna_json and os.path.exists(a.ncrna_json):
        with open(a.ncrna_json) as fh:
            meta = json.load(fh)
        for k in ("models", "families_screened", "families_missing", "cmscan", "aragorn", "sortmerna"):
            if k in meta:
                screen[k] = meta[k]

summary = {
    "gene_set": a.gene_set,
    "evidence": ("eggNOG-mapper hit, no structural ncRNA match" if a.ncrna_hits
                 else "eggNOG-mapper hit"),
    "n_filtered": len(filtered_set),
    "n_eggnog_hit": len(eggnog_set),
    "n_with_protein_evidence": len(coding_set),
    "pct_genes_with_protein_evidence": round(100 * len(coding_set) / len(filtered_set), 1)
                                       if filtered_set else None,
    "n_genes_selected": n_written,
    "counts_filtered": round(tot_f, 1),
    "counts_with_protein_evidence": round(tot_c, 1),
    "pct_counts_with_protein_evidence": round(100 * tot_c / tot_f, 1) if tot_f else None,
    "pct_counts_min": min(pcts) if pcts else None,
    "pct_counts_max": max(pcts) if pcts else None,
    "ncrna_screen": screen,
    "per_sample": per_sample,
}
with open(a.out_json, "w") as fh:
    json.dump(summary, fh, indent=2)

print(f"Gene set '{a.gene_set}': {n_written:,} of {len(filtered_set):,} filtered genes enter DESeq2")
print(f"Filtered genes with protein-level evidence ({summary['evidence']}): {len(coding_set):,} "
      f"({summary['pct_genes_with_protein_evidence']}% of genes, "
      f"{summary['pct_counts_with_protein_evidence']}% of counts; per sample "
      f"{summary['pct_counts_min']}-{summary['pct_counts_max']}%)")
if screen:
    print(f"Left out by the ncRNA screen: {screen['n_excluded']:,} of {len(eggnog_set):,} genes with an "
          f"eggNOG-mapper hit ({screen['pct_counts_excluded']}% of the filtered-gene counts)")
