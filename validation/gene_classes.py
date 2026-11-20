#!/usr/bin/env python3
"""gene_classes.py — what the filtered genes of a MeToReS run are.

A de novo catalogue also holds open reading frames that Prodigal predicts on
non-coding RNA and on library artefacts. This script puts every filtered gene
in one class and reports each class's share of the filtered-gene counts and,
optionally, of the DEGs of a run with deseq2.gene_set: "all". It is the
analysis behind deseq2.gene_set: "coding" (MeToReS v1.1.0); it is not part of
the pipeline.

Each gene gets the first class that applies:
  1 Protein-coding          an eggNOG-mapper hit (the pipeline's own annotation)
  2 rRNA                    SortMeRNA hit against the default database, or
                            BLAST (dc-megablast, E <= 1e-10) hit against
                            SortMeRNA's sensitive database (SILVA SSU/LSU, Rfam 5S/5.8S)
  3 tRNA / tmRNA            ARAGORN (-t -m)
  4 Other known ncRNA       Infernal cmscan (--rfam -g, E <= 0.001) with the
                            bacterial Rfam ncRNA models shipped with barrnap 1.10.6
  5 Artefact signs          a poly(A) or poly(T) run of >= 15 nt, or an inverted
                            repeat of >= 20 nt, within the gene
  6 Unannotated, protein-coding pattern
                            GC differs by > 15 points between the three codon
                            positions (a screening heuristic: it misses some real
                            genes, so report rows 6 and 7 together if in doubt)
  7 Unannotated, no protein-coding pattern

Inputs from the results folder: the filtered matrix, the eggNOG-mapper
annotations, the filtered genes' sequences (written by the eggNOG-mapper rule)
and every sample's quant.sf (counts = Salmon NumReads summed over samples).

Tools: blastn/makeblastdb, aragorn, cmscan (see validation/gene_classes_env.yml)
and SortMeRNA (the pipeline's own binary and index can be reused, see Usage).

Usage (from the MeToReS folder):
  conda env create -f validation/gene_classes_env.yml       # once
  conda activate metores-gene-classes
  python validation/gene_classes.py --results results_forhot --group_col group \\
      --sortmerna_bin ~/miniconda3/envs/metores/bin/sortmerna \\
      --sortmerna_db databases/sortmerna/smr_v4.3_default_db.fasta \\
      --sortmerna_idx databases/sortmerna/idx_forhot \\
      --sensitive_db databases/sortmerna/smr_v4.3_sensitive_db.fasta \\
      --degs results_forhot_all/deg/group_deg_results/ET_vs_AT/differential_genes.csv \\
      --threads 8 --out validation/forhot_gene_classes
"""
import argparse
import glob
import hashlib
import os
import re
import shutil
import subprocess
import sys

import pandas as pd

ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
ap.add_argument("--results", required=True)
ap.add_argument("--group_col", default="group")
ap.add_argument("--sortmerna_bin", default="sortmerna")
ap.add_argument("--sortmerna_db", default=None, help="SortMeRNA default database (fasta)")
ap.add_argument("--sortmerna_idx", default=None,
                help="SortMeRNA index folder for --sortmerna_db (built in --out if not given)")
ap.add_argument("--rrna_ids", default=None,
                help="instead of running SortMeRNA: a file with the IDs of genes it already flagged")
ap.add_argument("--sensitive_db", required=True, help="SortMeRNA sensitive database (fasta), searched with BLAST")
ap.add_argument("--blast_db", default=None, help="existing BLAST database built from --sensitive_db (prefix)")
ap.add_argument("--rfam_cm", default=None,
                help="Infernal models [default: bac.ncRNA.cm of barrnap 1.10.6 in $CONDA_PREFIX]")
ap.add_argument("--degs", default=None, help="differential_genes.csv of a run with deseq2.gene_set: all")
ap.add_argument("--threads", type=int, default=4)
ap.add_argument("--out", required=True)
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)


def run(cmd, **kw):
    p = subprocess.run(cmd, capture_output=True, text=True, **kw)
    if p.returncode != 0:
        sys.exit(f"ERROR: {' '.join(cmd[:3])} … failed:\n{p.stderr[-2000:]}")
    return p


def need(tool):
    path = shutil.which(tool)
    if not path:
        sys.exit(f"ERROR: '{tool}' not found on PATH (see validation/gene_classes_env.yml)")
    return path


def version(cmd, pattern):
    """First output line of `cmd` that matches `pattern` (case-insensitive)."""
    try:
        p = subprocess.run(cmd, capture_output=True, text=True)
    except OSError:
        return "?"
    for l in (p.stdout + p.stderr).splitlines():
        if re.search(pattern, l, re.I):
            return l.strip().lstrip("# ").strip()
    return "?"


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


R, GC = a.results, a.group_col
deg_dir = os.path.join(R, "deg", f"{GC}_deg_results")
em_dir = os.path.join(R, f"emapper_{GC}")
filter_csv = os.path.join(deg_dir, "transcript_abundance_quantification_table_filter.csv")
annot = os.path.join(em_dir, "all_genes_emapper.emapper.annotations")
seqs = os.path.join(em_dir, "filtered_cds.fasta")
for f in (filter_csv, annot, seqs):
    if not os.path.exists(f):
        sys.exit(f"ERROR: missing {f}")

# ── genes, counts, annotations, sequences ───────────────────────────────
genes = pd.read_csv(filter_csv, usecols=[0]).iloc[:, 0].astype(str).tolist()
gset = set(genes)
total = pd.Series(0.0, index=genes)
qfiles = sorted(glob.glob(os.path.join(R, "quant", "*_quant", "quant.sf")))
for qf in qfiles:
    q = pd.read_csv(qf, sep="\t", usecols=["Name", "NumReads"])
    q = q[q["Name"].isin(gset)].set_index("Name")["NumReads"]
    total = total.add(q, fill_value=0)
annotated = set()
with open(annot) as fh:
    for line in fh:
        if line.strip() and not line.startswith("#"):
            annotated.add(line.split("\t", 1)[0].strip())
seq, cur = {}, None
with open(seqs) as fh:
    for line in fh:
        line = line.rstrip()
        if line.startswith(">"):
            cur = line[1:].split()[0]
            seq[cur] = []
        elif cur:
            seq[cur].append(line)
seq = {k: "".join(v).upper() for k, v in seq.items() if k in gset}
print(f"{len(genes):,} filtered genes; {len(seq):,} sequences; {len(qfiles)} samples; "
      f"{len(gset & annotated):,} with an eggNOG-mapper hit")

# ── 2a. SortMeRNA (default database) ────────────────────────────────────
rrna_smr = set()
if a.rrna_ids:
    rrna_smr = {l.strip() for l in open(a.rrna_ids) if l.strip()}
    smr_note = f"SortMeRNA hits taken from {a.rrna_ids}"
else:
    if not a.sortmerna_db:
        sys.exit("ERROR: give --sortmerna_db (and ideally --sortmerna_idx), or --rrna_ids")
    smr = shutil.which(a.sortmerna_bin) or a.sortmerna_bin
    wd = os.path.join(a.out, "sortmerna")
    shutil.rmtree(wd, ignore_errors=True)
    os.makedirs(wd)
    idx = a.sortmerna_idx or os.path.join(a.out, "sortmerna_idx")
    run([smr, "--ref", a.sortmerna_db, "--idx-dir", idx, "--reads", seqs, "--workdir", wd,
         "--aligned", os.path.join(wd, "rrna"), "--other", os.path.join(wd, "non_rrna"),
         "--fastx", "--threads", str(a.threads)])
    for f in glob.glob(os.path.join(wd, "rrna.f*")):
        with open(f) as fh:
            rrna_smr |= {l[1:].split()[0] for l in fh if l.startswith(">")}
    smr_note = (f"SortMeRNA ({version([smr, '--version'], r'SortMeRNA version')}) against "
                f"{os.path.basename(a.sortmerna_db)} (MD5 {md5(a.sortmerna_db)})")

# ── 2b. BLAST against the sensitive database ────────────────────────────
need("blastn")
bdb = a.blast_db
if not bdb:
    need("makeblastdb")
    bdb = os.path.join(a.out, "blastdb", "smr_sensitive")
    if not glob.glob(bdb + ".n*"):
        os.makedirs(os.path.dirname(bdb), exist_ok=True)
        run(["makeblastdb", "-in", a.sensitive_db, "-dbtype", "nucl", "-out", bdb])
bout = os.path.join(a.out, "blast_sensitive.tsv")
run(["blastn", "-task", "dc-megablast", "-query", seqs, "-db", bdb, "-evalue", "1e-10",
     "-max_target_seqs", "1", "-max_hsps", "1", "-num_threads", str(a.threads),
     "-outfmt", "6 qseqid sseqid pident length qlen evalue bitscore", "-out", bout])
rrna_blast = {l.split("\t")[0] for l in open(bout) if l.strip()}

# ── 3. ARAGORN ──────────────────────────────────────────────────────────
need("aragorn")
aout = os.path.join(a.out, "aragorn.txt")
with open(aout, "w") as fh:
    subprocess.run(["aragorn", "-t", "-m", "-w", seqs], stdout=fh, stderr=subprocess.DEVNULL)
trna, tmrna, cur = set(), set(), None
for line in open(aout):
    if line.startswith(">"):
        cur = line[1:].split()[0]
    elif cur and "tmRNA" in line:
        tmrna.add(cur)
    elif cur and "tRNA-" in line:
        trna.add(cur)

# ── 4. Infernal / Rfam ──────────────────────────────────────────────────
need("cmscan")
cm = a.rfam_cm
if not cm:
    prefix = os.environ.get("CONDA_PREFIX", "")
    found = glob.glob(os.path.join(prefix, "db", "bac", "bac.ncRNA.cm")) or \
        glob.glob(os.path.join(prefix, "**", "bac.ncRNA.cm"), recursive=True)
    cm = found[0] if found else os.path.join(prefix, "db", "bac", "bac.ncRNA.cm")
if not os.path.exists(cm):
    sys.exit(f"ERROR: Rfam models not found at {cm}; install barrnap 1.10.6 "
             f"(validation/gene_classes_env.yml) or give --rfam_cm")
tbl = os.path.join(a.out, "cmscan_ncRNA.tbl")
run(["cmscan", "--rfam", "-g", "--cpu", str(a.threads), "-E", "0.001", "--tblout", tbl,
     "--noali", "-o", os.devnull, cm, seqs])
rfam = {}
for line in open(tbl):
    if line.startswith("#"):
        continue
    p = line.split()
    q, e = p[2], float(p[15])
    if q not in rfam or e < rfam[q][1]:
        rfam[q] = (f"{p[0]} ({p[1]})", e)

# ── 5–6. Artefact signs and codon-position GC ───────────────────────────
COMP = str.maketrans("ACGT", "TGCA")
POLY = re.compile("A{15,}|T{15,}")


def inverted_repeat(s, k=20):
    rc = s.translate(COMP)[::-1]
    kmers = {s[i:i + k] for i in range(len(s) - k + 1)}
    return any(rc[i:i + k] in kmers for i in range(len(rc) - k + 1))


def gc_by_position(s):
    c = [[0, 0], [0, 0], [0, 0]]
    for i, b in enumerate(s[:len(s) // 3 * 3]):
        c[i % 3][1] += 1
        c[i % 3][0] += b in "GC"
    return [round(100 * x / n, 1) if n else None for x, n in c]


ORDER = ["Protein-coding (eggNOG-mapper hit)", "rRNA", "tRNA / tmRNA", "Other known ncRNA (Rfam)",
         "Artefact signs (poly(A/T) or inverted repeat)", "Unannotated, protein-coding pattern",
         "Unannotated, no protein-coding pattern"]
rows = []
for g in genes:
    s = seq.get(g, "")
    gc = gc_by_position(s) if s else [None, None, None]
    poly = bool(POLY.search(s)) if s else False
    ir = inverted_repeat(s) if s else False
    rng = (max(gc) - min(gc)) if None not in gc else None
    if g in annotated:
        c = ORDER[0]
    elif g in rrna_smr or g in rrna_blast:
        c = ORDER[1]
    elif g in trna or g in tmrna:
        c = ORDER[2]
    elif g in rfam:
        c = ORDER[3]
    elif poly or ir:
        c = ORDER[4]
    elif rng is not None and rng > 15:
        c = ORDER[5]
    else:
        c = ORDER[6]
    rows.append((g, total.get(g, 0.0), g in annotated, g in rrna_smr, g in rrna_blast, g in trna,
                 g in tmrna, rfam.get(g, ("", None))[0], poly, ir, *gc, c))
t = pd.DataFrame(rows, columns=["gene", "count", "eggnog_hit", "rrna_sortmerna", "rrna_blast", "trna",
                                "tmrna", "rfam", "polyA_T", "inverted_repeat", "gc1", "gc2", "gc3", "category"])
t.to_csv(os.path.join(a.out, "gene_classes.tsv"), sep="\t", index=False)

# ── summary ─────────────────────────────────────────────────────────────
T = t["count"].sum()
deg = None
if a.degs:
    d = pd.read_csv(a.degs)
    d["GeneID"] = d["GeneID"].astype(str)
    if "change" in d.columns:
        up = d["change"].astype(str).str.lower().str.startswith("up")
    else:
        up = d["log2FoldChange"] > 0
    deg = pd.DataFrame({"gene": d["GeneID"], "up": up.values}).merge(t[["gene", "category"]], on="gene", how="left")
    deg["category"] = deg["category"].fillna("not a filtered gene")

L = ["# Gene classes of the filtered genes", "",
     f"Results folder: `{os.path.abspath(R)}`; {len(genes):,} filtered genes; counts = Salmon NumReads "
     f"summed over the samples ({len(qfiles)}).", ""]
head = "| Class | Genes | % of filtered-gene counts |"
sep = "|---|---|---|"
if deg is not None:
    head += " DEGs | Up | Down | % of the class called DE |"
    sep += "---|---|---|---|"
L += [head, sep]


def row(label, sub):
    s = f"| {label} | {len(sub):,} | {100 * sub['count'].sum() / T:.1f} |"
    if deg is not None:
        dd = deg[deg["gene"].isin(set(sub["gene"]))]
        s += (f" {len(dd):,} ({100 * len(dd) / len(deg):.1f} %) | {int(dd['up'].sum()):,} | "
              f"{int((~dd['up']).sum()):,} | {100 * len(dd) / max(1, len(sub)):.0f} % |")
    return s


for c in ORDER:
    L.append(row(c, t[t["category"] == c]))
L.append(row("*Unannotated, both rows*", t[t["category"].isin(ORDER[5:])]))
L.append(row("*Not protein-coding (rows 2–7)*", t[t["category"] != ORDER[0]]))
if deg is not None:
    L += ["", f"DEGs from `{os.path.abspath(a.degs)}`: {len(deg):,} "
              f"({int(deg['up'].sum()):,} up, {int((~deg['up']).sum()):,} down)."]
fam = t[t["rfam"] != ""].groupby("rfam")["count"].sum().sort_values(ascending=False)
if len(fam):
    L += ["", "Rfam families, share of the filtered-gene counts (all genes with a hit, before the class order): "
              + ", ".join(f"{k} {100 * v / T:.1f} %" for k, v in fam.head(8).items()) + "."]
L += ["", "**Methods and versions**", "",
      f"- rRNA: {smr_note}; BLAST {version(['blastn', '-version'], r'blastn')} (dc-megablast, E <= 1e-10) against "
      f"{os.path.basename(a.sensitive_db)} (MD5 {md5(a.sensitive_db)}).",
      f"- tRNA / tmRNA: {version(['aragorn', '-h'], r'ARAGORN v')} (-t -m).",
      f"- Other ncRNA: {version(['cmscan', '-h'], r'INFERNAL')}, cmscan --rfam -g -E 0.001, models "
      f"{os.path.basename(cm)} (MD5 {md5(cm)}).",
      "- Artefact signs: poly(A/T) >= 15 nt or inverted repeat >= 20 nt within the gene.",
      "- Protein-coding pattern: GC range across the three codon positions > 15 points (heuristic).",
      "- Genes are assigned to the first class that applies, in the order of the table."]
with open(os.path.join(a.out, "gene_classes_summary.md"), "w") as fh:
    fh.write("\n".join(L) + "\n")
print("\n".join(L))
