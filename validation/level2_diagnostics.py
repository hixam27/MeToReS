#!/usr/bin/env python3
"""level2_diagnostics.py — what lies behind the level-2 KO checks (post hoc).

compare_runs.py --tolerance level2 applies the criteria fixed before the
level-2 run. This script changes none of them. It shows, for two runs, the
detail behind two of the KO checks, so that a failed check can be described
in the paper as a labelled post-hoc diagnostic:

  top 20 KOs   the KOs in either run's top 20 by abundance (sum of DESeq2-
               normalised counts of the tested genes with that KO): rank and
               abundance in each run, the number of tested genes behind each,
               and the abundance at ranks 20 and 25
  flips        each KO×direction call made in one run (gene-level DEG, the
               fixed rule of compare_runs.py) that has adjusted P above 0.10,
               or no tested gene at all, in the other run. For the gene behind
               the call: its fold change and adjusted P; whether a gene with
               the identical sequence is in the other run's catalogue; and, if
               so, whether that gene passed the filter, was tested, carries the
               same KO, and its adjusted P there.

Gene IDs name the contigs of each run's own assembly, so genes are matched
across runs by their DNA sequence (MD5 of the catalogue sequence).

Run from the MeToReS folder (metores environment), after compare_runs.py:
  python validation/level2_diagnostics.py results_forhot /path/to/l2/results_forhot \\
      --group_col group --samplesheet examples/forhot/samplesheet_forhot.csv \\
      --out validation/forhot_level2_diagnostics.md
"""
import argparse
import hashlib
import os
import sys

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))

# Load the table functions of compare_runs.py (the file runs its own argparse
# at the end, so only the part before it is executed).
_src = open(os.path.join(HERE, "compare_runs.py")).read()
_cut = _src.index("\nap = argparse.ArgumentParser()")
CR = {"__name__": "compare_runs", "__file__": os.path.join(HERE, "compare_runs.py")}
exec(compile(_src[:_cut], "compare_runs.py", "exec"), CR)


def catalogue_md5(path, names=None, wanted=None):
    """With `names`: gene -> MD5 of its sequence, for those genes.
    With `wanted` (a set of MD5s): MD5 -> genes with that sequence."""
    out, name, seq = {}, None, []

    def flush():
        if name is None or (names is not None and name not in names):
            return
        h = hashlib.md5("".join(seq).upper().encode()).hexdigest()
        if wanted is None:
            out[name] = h
        elif h in wanted:
            out.setdefault(h, []).append(name)

    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                flush()
                name, seq = line[1:].split()[0], []
            else:
                seq.append(line.strip())
    flush()
    return out


def gene_results(R, gc):
    d = os.path.join(R, "deg", f"{gc}_deg_results")
    res = {}
    for f in sorted(CR["glob"].glob(os.path.join(d, "*", "deseq2_results_all.csv"))):
        c = os.path.basename(os.path.dirname(f))
        if "_vs_" in c:
            t = pd.read_csv(f)
            t = t[t["pvalue"].notna()].copy()
            t["padj_fixed"] = CR["bh"](t["pvalue"].to_numpy())
            res[c] = t.set_index(t["GeneID"].astype(str))
    filt = pd.read_csv(os.path.join(d, "transcript_abundance_quantification_table_filter.csv"), usecols=[0])
    return res, set(filt.iloc[:, 0].astype(str))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("before")
    ap.add_argument("after")
    ap.add_argument("--group_col", default="group")
    ap.add_argument("--samplesheet", required=True)
    ap.add_argument("--alpha", type=float, default=0.05)
    ap.add_argument("--fold_change", type=float, default=2.0)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    import math
    lfc = math.log2(a.fold_change)
    gc = a.group_col
    s = pd.read_csv(a.samplesheet)
    groups = dict(zip(s["sample"].astype(str), s[gc].astype(str)))
    runs = {"before": a.before, "after": a.after}
    T = {k: CR["level2_tables"](R, gc, groups, a.alpha, lfc) for k, R in runs.items()}
    G = {k: gene_results(R, gc) for k, R in runs.items()}
    L = ["# Level-2 diagnostics (post hoc)", "",
         f"- before: `{a.before}`", f"- after:  `{a.after}`", "",
         "Post-hoc description of two level-2 KO checks; the criteria themselves are in "
         "`compare_runs.py` and are not changed here.", ""]

    # ---- top 20 KOs --------------------------------------------------------
    N, W = CR["L2_TOP_N"], CR["L2_TOP_WINDOW"]
    tot = {k: T[k]["ko_total"].sort_values(ascending=False) for k in runs}
    rank = {k: pd.Series(range(1, len(v) + 1), index=v.index) for k, v in tot.items()}
    ngenes = {k: T[k]["ko_map"].explode().value_counts() for k in runs}
    union = list(dict.fromkeys(list(tot["before"].index[:N]) + list(tot["after"].index[:N])))
    L += [f"## Top {N} KOs by abundance", "",
          f"Abundance at rank {N} / {W}: before {tot['before'].iloc[N-1]:,.0f} / {tot['before'].iloc[W-1]:,.0f}; "
          f"after {tot['after'].iloc[N-1]:,.0f} / {tot['after'].iloc[W-1]:,.0f}.", "",
          "| KO | Rank before | Rank after | Abundance before | Abundance after | After / before | Tested genes before | after |",
          "|---|---|---|---|---|---|---|---|"]
    for k in sorted(union, key=lambda x: rank["before"].get(x, 1e9)):
        rb, ra = rank["before"].get(k), rank["after"].get(k)
        vb, va = tot["before"].get(k, 0.0), tot["after"].get(k, 0.0)
        mark = "" if (rb or 1e9) <= N and (ra or 1e9) <= N else " **"
        L.append(f"| {k}{mark} | {rb or '—'} | {ra or '—'} | {vb:,.0f} | {va:,.0f} | "
                 f"{(va / vb) if vb else float('nan'):.2f} | {ngenes['before'].get(k, 0)} | {ngenes['after'].get(k, 0)} |")
    L += ["", "** = in the top 20 of one run only.", ""]

    # ---- flips -------------------------------------------------------------
    rows = []
    for c in sorted(set(T["before"]["ko_deg"]) | set(T["after"]["ko_deg"])):
        for x, y in (("before", "after"), ("after", "before")):
            calls, qy = T[x]["ko_deg"].get(c, set()), T[y]["ko_padj"].get(c, {})
            res_x = G[x][0].get(c)
            for ko_, d in sorted(calls):
                q_other = qy.get((ko_, d))
                if q_other is not None and q_other <= CR["L2_FLIP_PADJ"]:
                    continue
                genes = [g for g, kos in T[x]["ko_map"].items() if ko_ in kos]
                sub = res_x.loc[res_x.index.intersection(genes)]
                sub = sub[(sub["padj_fixed"] < a.alpha) & (sub["log2FoldChange"].abs() > lfc) &
                          ((sub["log2FoldChange"] > 0) == (d == "up"))]
                g = sub["padj_fixed"].idxmin() if len(sub) else None
                rows.append({"contrast": c, "called_in": x, "other": y, "KO": ko_, "dir": d,
                             "q_other": q_other, "gene": g,
                             "lfc": sub.loc[g, "log2FoldChange"] if g else None,
                             "padj": sub.loc[g, "padj_fixed"] if g else None,
                             "baseMean": sub.loc[g, "baseMean"] if g and "baseMean" in sub else None,
                             "genes_x": len(genes),
                             "genes_y": sum(1 for gg, kos in T[y]["ko_map"].items() if ko_ in kos)})
    L += ["## Robust flips: KO×direction calls not confirmed in the other run", ""]
    if not rows:
        L += ["None.", ""]
    else:
        # match the genes behind the calls to the other run's catalogue by sequence
        cats = {k: os.path.join(R, "gene_catalog", "all_longest_orfs_cds_rmdup_id.fasta") for k, R in runs.items()}
        md5_of = {}
        for x in runs:
            need = {r["gene"] for r in rows if r["called_in"] == x and r["gene"]}
            if need:
                mx = catalogue_md5(cats[x], names=need)
                md5_of.update({(x, g): mx.get(g) for g in need})
        for y in runs:
            want = {md5_of.get((r["called_in"], r["gene"])) for r in rows if r["other"] == y and r["gene"]}
            want.discard(None)
            hit = catalogue_md5(cats[y], wanted=want) if want else {}
            for r in rows:
                if r["other"] != y or not r["gene"]:
                    continue
                m = hit.get(md5_of.get((r["called_in"], r["gene"])), [])
                r["twin"] = m[0] if m else None
        L += ["| Contrast | Called in | KO | Dir. | Gene behind the call (log2FC, padj, baseMean) | "
              "Best padj in the other run | Genes with the KO: this run / other | Identical gene in the other run |",
              "|---|---|---|---|---|---|---|---|"]
        for r in rows:
            y = r["other"]
            res_y, filt_y = G[y][0].get(r["contrast"]), G[y][1]
            tw = r.get("twin")
            if not r["gene"]:
                twin = "—"
            elif not tw:
                twin = "not in the catalogue"
            else:
                kos_y = T[y]["ko_map"].get(tw, [])
                if tw not in filt_y:
                    twin = f"{tw}: in the catalogue, fails the filter"
                elif res_y is None or tw not in res_y.index:
                    twin = f"{tw}: passes the filter, not tested"
                else:
                    q = res_y.loc[tw, "padj_fixed"]
                    twin = (f"{tw}: tested, log2FC {res_y.loc[tw, 'log2FoldChange']:.2f}, padj {q:.3g}"
                            + ("" if r["KO"] in kos_y else f"; KO {', '.join(kos_y) or 'none'}"))
            gtxt = (f"{r['gene']} ({r['lfc']:.2f}, {r['padj']:.2g}"
                    + (f", {r['baseMean']:.0f}" if r["baseMean"] is not None else "") + ")") if r["gene"] else "—"
            qtxt = f"{r['q_other']:.3g}" if r["q_other"] is not None else "no tested gene in that direction"
            L.append(f"| {r['contrast']} | {r['called_in']} | {r['KO']} | {r['dir']} | {gtxt} | {qtxt} | "
                     f"{r['genes_x']} / {r['genes_y']} | {twin} |")
        L += [""]
    with open(a.out, "w") as fh:
        fh.write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
