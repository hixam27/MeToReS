#!/usr/bin/env python3
"""count_only_benchmark.py — the ForHot benchmark on the count-only filtered set (post hoc).

The expression filter (scripts/filter_genes.R) keeps a gene if, in at least
one group, more than half of the samples have >= 5 counts and TPM >= 1.
filter_scoping.py showed that the count rule alone (no TPM threshold) would
keep about 20 % of the protein-coding reads instead of 6 %. This script asks
whether that would change the comparison with Söllinger et al. (2022):

  1. The genes that pass the count rule alone, from the run's TPM matrix and
     Salmon counts (as filter_scoping.py). The same rule with TPM >= 1 must
     reproduce the run's filtered set.
  2. eggNOG-mapper on all of them, and the ncRNA screen on those with a hit,
     with the commands and settings of the rules emapper_all_genes and
     ncrna_screen (as tail_check.py).
  3. validation/forhot_benchmark.R on KO counts built from them, twice: all
     genes with a KO, as the main benchmark, and with the screen hits left
     out, as table (g) of S5.
  4. Genes per KO for this set and, if --main_benchmark is given, for the
     run's.

It writes only to --out. The benchmark reads the run's Salmon output through
a symbolic link (quant/), and the run's folder is not changed. eggNOG-mapper
and the screen are skipped when their outputs exist, so a rerun after a late
failure repeats only what is missing.

Run from the MeToReS folder, metores environment (about 8 h with 32 threads):
  nohup python validation/count_only_benchmark.py --results results_forhot \\
      --samplesheet examples/forhot/samplesheet_forhot.csv --group_col group \\
      --published /path/to/HZBZQE --main_benchmark validation/forhot_benchmark \\
      --threads 32 --out validation/forhot_count_only > forhot_count_only.log 2>&1 &
"""
import argparse
import os
import subprocess
import sys

import pandas as pd
import yaml

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.environ.get("METORES_HOME", os.path.dirname(HERE))


def run(cmd, **kw):
    print("+ " + " ".join(str(c) for c in cmd), flush=True)
    subprocess.run([str(c) for c in cmd], check=True, **kw)


def load_config(files):
    cfg = {}
    for f in files:
        with open(f) as fh:
            new = yaml.safe_load(fh) or {}
        for k, v in new.items():
            cfg[k] = {**cfg[k], **v} if isinstance(v, dict) and isinstance(cfg.get(k), dict) else v
    return cfg


def annotated_ids(path):
    ids = set()
    with open(path) as fh:
        for line in fh:
            if line.strip() and not line.startswith("#"):
                ids.add(line.split("\t", 1)[0].strip())
    return ids


def genes_per_ko(bench_dir):
    """Genes behind each quantified KO (ko_gene_counts.tsv, ko_counts.tsv of forhot_benchmark.R)."""
    g = pd.read_csv(os.path.join(bench_dir, "ko_gene_counts.tsv"), sep="\t", usecols=["query", "KO"])
    k = set(pd.read_csv(os.path.join(bench_dir, "ko_counts.tsv"), sep="\t", usecols=["KO"])["KO"])
    n = g[g["KO"].isin(k)].groupby("KO")["query"].nunique()
    return {"kos": len(n), "median": float(n.median()), "single": int((n == 1).sum()),
            "pct_single": 100 * float((n == 1).mean()), "genes": int(g["query"].nunique())}


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--results", required=True)
    ap.add_argument("--samplesheet", required=True)
    ap.add_argument("--group_col", default="group")
    ap.add_argument("--published", required=True, help="folder with the DataverseNO HZBZQE files")
    ap.add_argument("--configfile", nargs="+", default=[os.path.join(BASE, "config", "config.yaml")],
                    help="config file(s) giving eggnog_db, ncrna_screen and sortmerna (later files override)")
    ap.add_argument("--main_benchmark", help="output folder of the run's forhot_benchmark.R, for genes per KO")
    ap.add_argument("--cutoff", type=float, default=0.5)
    ap.add_argument("--min_count", type=float, default=5.0)
    ap.add_argument("--threads", type=int, default=32)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    if not os.path.isdir(a.published):
        sys.exit(f"--published {a.published}: not a folder (the DataverseNO HZBZQE files)")
    out = os.path.abspath(a.out)
    os.makedirs(out, exist_ok=True)
    R = os.path.abspath(a.results)
    gc = a.group_col
    D = os.path.join(R, "deg", f"{gc}_deg_results")
    cfg = load_config(a.configfile)
    fmt = lambda x: x.format(base_dir=BASE) if isinstance(x, str) else x

    # 1. the count-only gene set ------------------------------------------------
    ss = pd.read_csv(a.samplesheet)
    tpm = pd.read_csv(os.path.join(D, "transcript_abundance_quantification_table.csv"), index_col=0)
    tpm.index = tpm.index.astype(str)
    counts = pd.DataFrame(index=tpm.index)
    for _, r in ss.iterrows():
        q = pd.read_csv(os.path.join(R, "quant", f"{r['sra']}_quant", "quant.sf"), sep="\t",
                        usecols=["Name", "NumReads"], index_col="Name")["NumReads"]
        q.index = q.index.astype(str)
        counts[str(r["sample"])] = q.reindex(tpm.index).fillna(0.0)
    groups = {g: [str(s) for s in ss.loc[ss[gc] == g, "sample"] if str(s) in tpm.columns]
              for g in ss[gc].unique()}
    count_ok = {g: (counts[s] >= a.min_count).sum(axis=1) / len(s) > a.cutoff for g, s in groups.items()}
    keep = pd.Series(False, index=tpm.index)
    keep_tpm1 = pd.Series(False, index=tpm.index)
    for g, s in groups.items():
        keep |= count_ok[g]
        keep_tpm1 |= count_ok[g] & ((tpm[s] >= 1).sum(axis=1) / len(s) > a.cutoff)
    filt = set(pd.read_csv(os.path.join(D, "transcript_abundance_quantification_table_filter.csv"),
                           usecols=[0]).iloc[:, 0].astype(str))
    if set(keep_tpm1.index[keep_tpm1]) != filt:
        sys.exit("the rule with TPM >= 1 does not reproduce the run's filtered set; stopping")
    genes = sorted(keep.index[keep])
    print(f"count rule only: {len(genes):,} genes ({len(set(genes) - filt):,} more than the run's "
          f"{len(filt):,}); the rule with TPM >= 1 reproduces the run's set", flush=True)
    del tpm, counts

    # pseudo results folder read by forhot_benchmark.R
    P = os.path.join(out, "results_count_only")
    Pd = os.path.join(P, "deg", f"{gc}_deg_results")
    Pe = os.path.join(P, f"emapper_{gc}")
    os.makedirs(Pd, exist_ok=True)
    os.makedirs(Pe, exist_ok=True)
    pd.DataFrame({"GeneID": genes}).to_csv(os.path.join(Pd, "transcript_abundance_quantification_table_filter.csv"),
                                           index=False)
    link = os.path.join(P, "quant")
    if not os.path.islink(link):
        os.symlink(os.path.join(R, "quant"), link)

    # 2. eggNOG-mapper and the ncRNA screen, as the pipeline ----------------------
    ids = os.path.join(Pe, "filtered_gene_ids.txt")
    with open(ids, "w") as fh:
        fh.writelines(f"{g}\n" for g in genes)
    cds = os.path.join(Pe, "filtered_cds.fasta")
    prot = os.path.join(Pe, "filtered_proteins.fasta")
    ann = os.path.join(Pe, "all_genes_emapper.emapper.annotations")
    if not os.path.exists(ann):
        run(["seqkit", "grep", "-f", ids, os.path.join(R, "gene_catalog", "all_longest_orfs_cds_rmdup_id.fasta"),
             "-o", cds])
        with open(prot, "w") as fh:
            run(["seqkit", "translate", "--transl-table", "11", "--trim", cds], stdout=fh)
        run(["emapper.py", "-i", prot, "--output", "all_genes_emapper", "--output_dir", Pe,
             "--data_dir", fmt(cfg["eggnog_db"]), "-m", "diamond", "--cpu", a.threads, "--override"])
    else:
        print("eggNOG-mapper output exists, skipped", flush=True)
    egg = annotated_ids(ann) & set(genes)
    nc_dir = os.path.join(Pe, "ncrna_screen")
    hits_f = os.path.join(nc_dir, "ncrna_hits.tsv")
    sc = cfg.get("ncrna_screen", {}) or {}
    if not os.path.exists(hits_f):
        egg_ids = os.path.join(Pe, "eggnog_hit_ids.txt")
        with open(egg_ids, "w") as fh:
            fh.writelines(f"{g}\n" for g in sorted(egg))
        egg_fa = os.path.join(Pe, "eggnog_hit_genes.fasta")
        run(["seqkit", "grep", "-f", egg_ids, cds, "-o", egg_fa])
        run([sys.executable, os.path.join(BASE, "scripts", "screen_ncrna.py"), "--genes", egg_fa,
             "--models", *[fmt(m) for m in sc.get("models") or []],
             "--families", ",".join(str(f) for f in sc.get("families") or []),
             "--evalue", sc.get("evalue", 0.001),
             *([] if sc.get("aragorn", True) else ["--no_aragorn"]),
             *(["--sortmerna_bin", fmt(cfg["sortmerna"]["bin"]), "--sortmerna_db", fmt(cfg["sortmerna"]["db"]),
                "--sortmerna_idx", fmt(cfg["sortmerna"]["idx_dir"])] if sc.get("sortmerna", True) else []),
             "--threads", min(a.threads, 16), "--out_dir", nc_dir])
    else:
        print("ncRNA screen output exists, skipped", flush=True)
    hits = set(pd.read_csv(hits_f, sep="\t", dtype=str)["gene"])
    excl = os.path.join(out, "screen_hits.txt")
    with open(excl, "w") as fh:
        fh.write("gene\n")
        fh.writelines(f"{g}\n" for g in sorted(hits))
    print(f"eggNOG-mapper hits: {len(egg):,}; screen hits among them: {len(hits):,}; "
          f"protein-evidence genes: {len(egg - hits):,}", flush=True)

    # 3. the benchmark, twice --------------------------------------------------------
    bench = os.path.join(HERE, "forhot_benchmark.R")
    b_all = os.path.join(out, "benchmark_all_ko_genes")
    b_scr = os.path.join(out, "benchmark_screen_hits_left_out")
    common = ["--results", P, "--samplesheet", os.path.abspath(a.samplesheet), "--published",
              os.path.abspath(a.published), "--group_col", gc]
    with open(os.path.join(out, "benchmark_all_ko_genes.log"), "w") as fh:
        run(["Rscript", bench, *common, "--out", b_all], stdout=fh, stderr=subprocess.STDOUT)
    with open(os.path.join(out, "benchmark_screen_hits_left_out.log"), "w") as fh:
        run(["Rscript", bench, *common, "--exclude_genes", excl, "--out", b_scr],
            stdout=fh, stderr=subprocess.STDOUT)

    # 4. summary -------------------------------------------------------------------
    rows = []
    if a.main_benchmark:
        rows.append(("Run's filter (counts >= 5 and TPM >= 1), all genes with a KO",
                     len(filt), genes_per_ko(a.main_benchmark)))
    rows.append(("Count rule only, all genes with a KO", len(genes), genes_per_ko(b_all)))
    rows.append(("Count rule only, screen hits left out", len(genes) - len(hits & set(genes)), genes_per_ko(b_scr)))
    L = ["# Benchmark on the count-only filtered set (post hoc)", "",
         f"Run: `{a.results}`. Count rule only (in at least one group, more than {a.cutoff:g} of the samples "
         f"with >= {a.min_count:g} counts, no TPM threshold): {len(genes):,} genes, against {len(filt):,} "
         f"with TPM >= 1 (reproduced exactly). eggNOG-mapper hits {len(egg):,}; ncRNA screen hits "
         f"{len(hits):,}; protein-evidence genes {len(egg - hits):,}.", "",
         "| Gene set | Genes | Genes with a KO | KOs quantified | Genes per KO (median) | KOs on a single gene |",
         "|---|---|---|---|---|---|"]
    for name, n, s in rows:
        L.append(f"| {name} | {n:,} | {s['genes']:,} | {s['kos']:,} | {s['median']:g} | "
                 f"{s['single']:,} ({s['pct_single']:.0f} %) |")
    L += ["", "The criteria C1–C4 for each set are in `benchmark_all_ko_genes/` and "
          "`benchmark_screen_hits_left_out/` (report of forhot_benchmark.R), for one more row of S5 (d).", ""]
    with open(os.path.join(out, "count_only_benchmark.md"), "w") as fh:
        fh.write("\n".join(L))
    print("\n".join(L))


if __name__ == "__main__":
    main()
