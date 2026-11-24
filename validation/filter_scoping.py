#!/usr/bin/env python3
"""filter_scoping.py — what would a looser expression filter keep? (offline)

Applies the rule of scripts/filter_genes.R to an existing run's Salmon
output for a few threshold variants, without changing the pipeline:
a gene passes if, in at least one group, more than --cutoff of the samples
have at least --min_count estimated counts and (if a TPM threshold is set)
TPM >= that threshold. The TPM values are the run's own TPM matrix
(deg/<gc>_deg_results/transcript_abundance_quantification_table.csv), the
counts Salmon's NumReads, as in the pipeline. The first variant is the
pipeline's default and must reproduce the run's filtered gene set.

For each variant it reports the genes that pass, their share of the Salmon
counts, and the estimated share of the protein-coding reads they keep, from
the count-weighted draws of validation/tail_check.py (protein-coding = an
eggNOG-mapper hit and no structural ncRNA match). It also estimates how many
of the added genes would have an eggNOG-mapper hit and pass the ncRNA
screen (ratio estimator over the draws), and a rough run time for
eggNOG-mapper and the screen, scaled from the times given.

Run from the MeToReS folder (metores environment), after tail_check.py:
  python validation/filter_scoping.py --results results_forhot \\
      --samplesheet examples/forhot/samplesheet_forhot.csv --group_col group \\
      --tail validation/forhot_tail_check --out validation/forhot_filter_scoping.md
"""
import argparse
import json
import math
import os

import numpy as np
import pandas as pd


def wilson(k, n, z=1.96):
    if n == 0:
        return float("nan"), float("nan")
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return c - h, c + h


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--results", required=True)
    ap.add_argument("--samplesheet", required=True)
    ap.add_argument("--group_col", default="group")
    ap.add_argument("--tail", required=True, help="output folder of tail_check.py")
    ap.add_argument("--cutoff", type=float, default=0.5)
    ap.add_argument("--min_count", type=float, default=5.0)
    ap.add_argument("--variants", default="1,none,0.25",
                    help="TPM thresholds to try, comma-separated; 'none' = count rule only; "
                         "the first must be the pipeline's default (1)")
    ap.add_argument("--eggnog_hours", type=float, default=0.49,
                    help="eggNOG-mapper time of the run (h) for its filtered genes")
    ap.add_argument("--screen_hours", type=float, default=0.50,
                    help="ncRNA-screen time of the run (h) for its eggNOG-hit genes")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    gc = a.group_col
    D = os.path.join(a.results, "deg", f"{gc}_deg_results")

    ss = pd.read_csv(a.samplesheet)
    tpm = pd.read_csv(os.path.join(D, "transcript_abundance_quantification_table.csv"), index_col=0)
    tpm.index = tpm.index.astype(str)
    counts = pd.DataFrame(index=tpm.index)
    for _, r in ss.iterrows():
        q = pd.read_csv(os.path.join(a.results, "quant", f"{r['sra']}_quant", "quant.sf"), sep="\t",
                        usecols=["Name", "NumReads"], index_col="Name")["NumReads"]
        q.index = q.index.astype(str)
        counts[str(r["sample"])] = q.reindex(tpm.index).fillna(0.0)
    groups = {g: [str(s) for s in ss.loc[ss[gc] == g, "sample"] if str(s) in tpm.columns]
              for g in ss[gc].unique()}
    total = counts.sum(axis=1)
    T = float(total.sum())

    filt = set(pd.read_csv(os.path.join(D, "transcript_abundance_quantification_table_filter.csv"),
                           usecols=[0]).iloc[:, 0].astype(str))
    gs = json.load(open(os.path.join(D, "gene_set_summary.json")))
    f_pc = gs["pct_counts_with_protein_evidence"] / 100.0
    n_egg_run = gs.get("n_eggnog_hit")
    tail = pd.read_csv(os.path.join(a.tail, "tail_sample.tsv"), sep="\t")
    tail["gene"] = tail["gene"].astype(str)
    n_draws = int(tail["draws"].sum())

    is_f = total.index.isin(filt)
    f_share = float(total[is_f].sum()) / T
    t_counts = float(total[~is_f & (total > 0)].sum())
    t_share = t_counts / T
    p_all = float(tail.loc[tail["protein_coding"], "draws"].sum()) / n_draws
    pc_total = f_share * f_pc + t_share * p_all

    count_ok = {g: (counts[s] >= a.min_count).sum(axis=1) / len(s) > a.cutoff for g, s in groups.items()}
    rows = []
    for v in [x.strip() for x in a.variants.split(",")]:
        thr = None if v.lower() == "none" else float(v)
        keep = pd.Series(False, index=tpm.index)
        for g, s in groups.items():
            ok = count_ok[g]
            if thr is not None:
                ok = ok & ((tpm[s] >= thr).sum(axis=1) / len(s) > a.cutoff)
            keep |= ok
        kept = set(keep.index[keep])
        new = kept - filt
        # draws on tail genes that pass this variant
        tv = tail[tail["gene"].isin(new)]
        k_pc = int(tv.loc[tv["protein_coding"], "draws"].sum())
        lo, hi = wilson(k_pc, n_draws)
        kept_pc = (f_share * f_pc + t_share * k_pc / n_draws) / pc_total
        kept_lo = (f_share * f_pc + t_share * lo) / pc_total
        kept_hi = (f_share * f_pc + t_share * hi) / pc_total
        # ratio estimators (Horvitz-Thompson weights 1/counts) for the classes of the added genes
        w = tv["draws"] / tv["counts"]
        frac_egg = float(w[tv["eggnog_hit"]].sum() / w.sum()) if w.sum() else 0.0
        frac_pc = float(w[tv["protein_coding"]].sum() / w.sum()) if w.sum() else 0.0
        n_egg_new = frac_egg * len(new)
        n_pc_new = frac_pc * len(new)
        n_egg = (n_egg_run or 0) + n_egg_new
        rows.append({
            "variant": ("counts ≥ %g and TPM ≥ %g" % (a.min_count, thr)) if thr is not None
                       else "counts ≥ %g only" % a.min_count,
            "genes": len(kept), "new": len(new),
            "pct_counts": 100 * float(total[keep].sum()) / T,
            "kept_pc": 100 * kept_pc, "kept_lo": 100 * kept_lo, "kept_hi": 100 * kept_hi,
            "n_egg": n_egg, "n_pc": (gs.get("n_with_protein_evidence") or 0) + n_pc_new,
            "eggnog_h": a.eggnog_hours * len(kept) / len(filt),
            "screen_h": a.screen_hours * n_egg / n_egg_run if n_egg_run else float("nan"),
            "reproduces": (kept == filt) if thr == 1.0 else None,
        })

    L = ["# Expression-filter scoping (offline)", "",
         f"Run: `{a.results}`; {len(ss)} samples; groups: " +
         ", ".join(f"{g} ({len(s)})" for g, s in groups.items()) + "; rule as in `filter_genes.R`: "
         f"in at least one group, more than {a.cutoff:g} of the samples with ≥ {a.min_count:g} counts "
         "(and TPM ≥ the threshold, where one is set).", "",
         f"Catalogue genes {len(tpm):,}; mean TPM per gene {1e6 / len(tpm):.2f}. Pipeline filter: "
         f"{len(filt):,} genes, {100 * f_share:.1f} % of the Salmon counts, of which {100 * f_pc:.1f} % "
         f"protein-coding. Protein-coding reads overall (tail draws): {100 * pc_total:.1f} % of the counts.", ""]
    rep = rows[0]["reproduces"]
    L += [f"Check: the first variant reproduces the pipeline's filtered set: "
          f"{'yes' if rep else 'NO'} ({rows[0]['genes']:,} genes).", "",
          "| Filter | Genes passing | Added | % of Salmon counts | Protein-coding reads kept (95 % CI) | "
          "Genes with an eggNOG-mapper hit (est.) | Protein-evidence genes (est.) | eggNOG-mapper (h, est.) | "
          "ncRNA screen (h, est.) |",
          "|---|---|---|---|---|---|---|---|---|"]
    for r in rows:
        L.append(f"| {r['variant']} | {r['genes']:,} | {r['new']:,} | {r['pct_counts']:.1f} | "
                 f"{r['kept_pc']:.0f} % ({r['kept_lo']:.0f}–{r['kept_hi']:.0f}) | {r['n_egg']:,.0f} | "
                 f"{r['n_pc']:,.0f} | {r['eggnog_h']:.1f} | {r['screen_h']:.1f} |")
    L += ["",
          "Protein-coding reads kept: share of all protein-coding reads in genes that pass, from the "
          f"{n_draws:,} count-weighted tail draws (Wilson interval over the draws; the filtered genes' "
          "share is taken as exact). Gene numbers by class for the added genes: ratio estimator over the "
          "draws with weights 1/counts, so rough. Run times scale linearly from the run's "
          f"{a.eggnog_hours} h of eggNOG-mapper for {len(filt):,} genes and {a.screen_hours} h of screen "
          f"for {n_egg_run:,} eggNOG-hit genes (16 threads), so rough as well.", ""]
    with open(a.out, "w") as fh:
        fh.write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
