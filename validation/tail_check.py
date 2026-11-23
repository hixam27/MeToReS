#!/usr/bin/env python3
"""tail_check.py — how much of the protein-coding signal sits in genes that
fail the expression filter?

Under deseq2.gene_set: "coding" the tested genes hold a small share of the
reads. This check estimates the protein-coding share of the reads in the
"tail": the catalogue genes with Salmon counts that do not pass the
expression filter. It changes nothing in the pipeline.

  1. Total Salmon counts (NumReads, summed over samples) for every catalogue
     gene; the tail is every gene with counts > 0 that is not in the filtered
     matrix.
  2. --n draws from the tail with replacement, each gene drawn with
     probability proportional to its counts (seed --seed). The share of
     draws that land on a protein-coding gene estimates the protein-coding
     share of the tail's reads; the 95 % interval is the Wilson interval
     over the draws (draws are independent).
  3. The distinct genes drawn are translated (table 11) and run through
     eggNOG-mapper and the ncRNA screen with the settings in the config
     (eggnog_db, ncrna_screen, sortmerna), as in the pipeline. Protein-coding = an
     eggNOG-mapper hit and no structural ncRNA match, as for the tested genes.

Run from the MeToReS folder, metores environment (a few CPU hours):
  python validation/tail_check.py --results results_forhot \\
      --samplesheet examples/forhot/samplesheet_forhot.csv --group_col group \\
      --configfile config/config.yaml --threads 16 --out validation/forhot_tail_check

Outputs in --out: tail_check.md (the estimate and the read shares behind it),
tail_sample.tsv (one row per distinct gene drawn), and the eggNOG-mapper and
screen folders.
"""
import argparse
import glob
import json
import math
import os
import subprocess
import sys

import numpy as np
import pandas as pd
import yaml

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.dirname(HERE)


def wilson(k, n, z=1.96):
    if n == 0:
        return (float("nan"), float("nan"))
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (100 * (c - h), 100 * (c + h))


def run(cmd, **kw):
    print("+ " + " ".join(cmd), flush=True)
    subprocess.run(cmd, check=True, **kw)


def annotated_ids(path):
    ids = set()
    with open(path) as fh:
        for line in fh:
            if line.strip() and not line.startswith("#"):
                ids.add(line.split("\t", 1)[0].strip())
    return ids


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--results", required=True)
    ap.add_argument("--samplesheet", required=True)
    ap.add_argument("--group_col", default="group")
    ap.add_argument("--configfile", nargs="+", default=[os.path.join(BASE, "config", "config.yaml")],
                    help="config file(s) giving eggnog_db and ncrna_screen (later files override)")
    ap.add_argument("--n", type=int, default=10000, help="number of draws")
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    cfg = {}
    for f in a.configfile:
        with open(f) as fh:
            new = yaml.safe_load(fh) or {}
        for k, v in new.items():
            cfg[k] = {**cfg[k], **v} if isinstance(v, dict) and isinstance(cfg.get(k), dict) else v
    fmt = lambda x: x.format(base_dir=BASE) if isinstance(x, str) else x
    eggnog_db = fmt(cfg["eggnog_db"])
    sc = cfg.get("ncrna_screen", {}) or {}
    models = [fmt(m) for m in (sc.get("models") or [])]
    families = ",".join(str(f) for f in (sc.get("families") or []))

    # 1. counts of every catalogue gene
    ss = pd.read_csv(a.samplesheet)
    tot = None
    for s in ss["sra"]:
        q = pd.read_csv(os.path.join(a.results, "quant", f"{s}_quant", "quant.sf"), sep="\t",
                        usecols=["Name", "NumReads"], index_col="Name")["NumReads"]
        tot = q if tot is None else tot.add(q, fill_value=0)
    deg = os.path.join(a.results, "deg", f"{a.group_col}_deg_results")
    filtered = set(pd.read_csv(os.path.join(deg, "transcript_abundance_quantification_table_filter.csv"),
                               usecols=[0]).iloc[:, 0].astype(str))
    gs = json.load(open(os.path.join(deg, "gene_set_summary.json")))
    is_f = tot.index.isin(filtered)
    all_counts, f_counts = float(tot.sum()), float(tot[is_f].sum())
    tail = tot[~is_f & (tot > 0)]
    t_counts = float(tail.sum())
    print(f"catalogue genes {len(tot):,}; filtered {is_f.sum():,}; tail genes with counts {len(tail):,}")

    # 2. draws proportional to counts
    rng = np.random.default_rng(a.seed)
    draws = rng.choice(len(tail), size=a.n, replace=True, p=(tail / t_counts).to_numpy())
    drawn = pd.Series(draws).value_counts()
    genes = tail.index[drawn.index.to_numpy()]
    sample = pd.DataFrame({"gene": genes, "draws": drawn.to_numpy(), "counts": tail.iloc[drawn.index].to_numpy()})
    with open(os.path.join(a.out, "tail_ids.txt"), "w") as fh:
        fh.writelines(f"{g}\n" for g in sample["gene"])

    # 3. eggNOG-mapper and the ncRNA screen on the distinct genes drawn
    cat = os.path.join(a.results, "gene_catalog", "all_longest_orfs_cds_rmdup_id.fasta")
    cds = os.path.join(a.out, "tail_cds.fasta")
    prot = os.path.join(a.out, "tail_proteins.fasta")
    run(["seqkit", "grep", "-f", os.path.join(a.out, "tail_ids.txt"), cat, "-o", cds])
    with open(prot, "w") as fh:
        run(["seqkit", "translate", "--transl-table", "11", "--trim", cds], stdout=fh)
    em_dir = os.path.join(a.out, "emapper")
    os.makedirs(em_dir, exist_ok=True)
    ann = os.path.join(em_dir, "tail_emapper.emapper.annotations")
    if not os.path.exists(ann):
        run(["emapper.py", "-i", prot, "--output", "tail_emapper", "--output_dir", em_dir,
             "--data_dir", eggnog_db, "-m", "diamond", "--cpu", str(a.threads), "--override"])
    egg = annotated_ids(ann)
    with open(os.path.join(a.out, "tail_eggnog_ids.txt"), "w") as fh:
        fh.writelines(f"{g}\n" for g in sorted(egg))
    egg_fa = os.path.join(a.out, "tail_eggnog_genes.fasta")
    run(["seqkit", "grep", "-f", os.path.join(a.out, "tail_eggnog_ids.txt"), cds, "-o", egg_fa])
    nc_dir = os.path.join(a.out, "ncrna_screen")
    if sc.get("enabled", True) and models:
        run([sys.executable, os.path.join(BASE, "scripts", "screen_ncrna.py"), "--genes", egg_fa,
             "--models", *models, "--families", families, "--evalue", str(sc.get("evalue", 0.001)),
             *([] if sc.get("aragorn", True) else ["--no_aragorn"]),
             *(["--sortmerna_bin", fmt(cfg["sortmerna"]["bin"]), "--sortmerna_db", fmt(cfg["sortmerna"]["db"]),
                "--sortmerna_idx", fmt(cfg["sortmerna"]["idx_dir"])] if sc.get("sortmerna", True) else []),
             "--threads", str(a.threads), "--out_dir", nc_dir])
        hits = pd.read_csv(os.path.join(nc_dir, "ncrna_hits.tsv"), sep="\t", dtype=str)
        ncrna = set(hits["gene"])
    else:
        ncrna = set()

    sample["eggnog_hit"] = sample["gene"].isin(egg)
    sample["ncrna_match"] = sample["gene"].isin(ncrna)
    sample["protein_coding"] = sample["eggnog_hit"] & ~sample["ncrna_match"]
    sample.to_csv(os.path.join(a.out, "tail_sample.tsv"), sep="\t", index=False)

    k_pc = int(sample.loc[sample["protein_coding"], "draws"].sum())
    k_eg = int(sample.loc[sample["eggnog_hit"], "draws"].sum())
    pc, (lo, hi) = 100 * k_pc / a.n, wilson(k_pc, a.n)
    eg = 100 * k_eg / a.n
    f_share, t_share = 100 * f_counts / all_counts, 100 * t_counts / all_counts
    f_pc = gs.get("pct_counts_with_protein_evidence")
    # protein-coding reads overall, and the part of them in the filtered genes
    pc_all = (f_share * f_pc + t_share * pc) / 100 if f_pc is not None else float("nan")
    in_f = 100 * (f_share * f_pc / 100) / pc_all if pc_all else float("nan")

    L = ["# Tail check: protein-coding reads outside the expression filter", "",
         f"Run: `{a.results}`; {len(ss)} samples; draws {a.n:,} (seed {a.seed}), "
         f"{len(sample):,} distinct genes.", "",
         "| | Value |", "|---|---|",
         f"| Catalogue genes | {len(tot):,} |",
         f"| Genes passing the expression filter | {is_f.sum():,} ({f_share:.1f} % of the Salmon counts) |",
         f"| Tail: other genes with counts | {len(tail):,} ({t_share:.1f} % of the Salmon counts) |",
         f"| Tail reads in genes with an eggNOG-mapper hit | {eg:.1f} % |",
         f"| Tail reads in protein-coding genes (eggNOG-mapper hit, no structural ncRNA match) | "
         f"{pc:.1f} % (95 % CI {lo:.1f}–{hi:.1f}) |",
         f"| Filtered-gene reads in protein-coding genes (gene_set_summary.json) | {f_pc} % |",
         f"| All mapped reads in protein-coding genes (estimate) | {pc_all:.1f} % |",
         f"| Of these, in genes that pass the filter | {in_f:.0f} % |", "",
         "Protein-coding share of the tail reads: share of the draws (probability proportional",
         "to counts) that land on a gene with an eggNOG-mapper hit and no structural ncRNA",
         "match; Wilson interval over the draws. Overall share = filtered share × its",
         "protein-coding share + tail share × the tail estimate.", ""]
    with open(os.path.join(a.out, "tail_check.md"), "w") as fh:
        fh.write("\n".join(L))
    print("\n".join(L))


if __name__ == "__main__":
    main()
