#!/usr/bin/env python3
"""screen_ncrna.py — find genes that match a structural non-coding RNA.

Part of the protein-evidence gene set (deseq2.gene_set: "coding"). An
eggNOG-mapper hit alone is not proof of a protein: open reading frames that
Prodigal predicts on abundant structural RNAs (RNase P RNA, SRP RNA, tmRNA,
rRNA) can match unnamed orthologous groups. This script searches the genes
with an eggNOG-mapper hit for

  - the structural families listed with --families (Rfam accessions or
    names), taken from the covariance-model files given with --models (by
    default the Rfam 15 models shipped with barrnap 1.10.6), with Infernal
    cmscan --rfam -g (hits with E <= --evalue);
  - tRNA and tmRNA genes with ARAGORN (-t -m -l), because the barrnap models
    include no tRNA or standard tmRNA model (skip with --no_aragorn);
  - rRNA with SortMeRNA against the pipeline's rRNA database and index
    (--sortmerna_db, --sortmerna_idx), because glocal covariance-model search
    misses rRNA fragments inside a gene (skip by leaving --sortmerna_db out).

Cis-regulatory families (riboswitches, 5' leaders) belong outside the list:
they sit inside real mRNAs.

Outputs in --out_dir:
  ncrna_hits.tsv        one row per gene and hit: gene, tool, family,
                        accession, evalue, score (best hit per gene and family)
  ncrna_screen.json     models (with MD5), families found and missing, tool
                        versions, genes searched, genes with a hit per family
  structural_ncrna.cm   the selected models (pressed with cmpress), and the
                        raw cmscan.tbl and aragorn.txt
"""
import argparse
import glob
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def cm_records(path):
    """Yield (accession, name, text) for each model of an Infernal .cm file.

    Each model is a CM block followed by its filter HMM block; both end
    with a line starting with '//'."""
    rec, ends = [], 0
    with open(path) as fh:
        for line in fh:
            rec.append(line)
            if line.startswith("//"):
                ends += 1
                if ends == 2:
                    text = "".join(rec)
                    acc = name = None
                    for l in rec:
                        if acc is None and l.startswith("ACC "):
                            acc = l.split()[1]
                        elif name is None and l.startswith("NAME "):
                            name = l.split()[1]
                        if acc and name:
                            break
                    yield acc, name, text
                    rec, ends = [], 0
    if any(l.strip() for l in rec):
        raise ValueError(f"{path}: incomplete model at the end of the file")


def select_models(model_files, families):
    """Pick the requested families from the model files.

    families: Rfam accessions (RF00010) or names (RNaseP_bact_a). A family
    found in more than one file is kept once if the models are identical;
    different models under one accession is an error.
    Returns (records, found, missing) with records in the order of
    `families` and found = {requested: (accession, name, file)}."""
    wanted = list(dict.fromkeys(families))
    chosen, found = {}, {}
    for path in model_files:
        for acc, name, text in cm_records(path):
            for key in (acc, name):
                if key in wanted:
                    if key in chosen:
                        if chosen[key] != text:
                            raise ValueError(f"family {key}: different models in "
                                             f"{found[key][2]} and {path}")
                    else:
                        chosen[key] = text
                        found[key] = (acc, name, path)
    missing = [f for f in wanted if f not in chosen]
    seen, records = set(), []
    for f in wanted:
        if f in chosen and found[f][0] not in seen:   # a family asked for twice (name and accession)
            seen.add(found[f][0])
            records.append(chosen[f])
    return records, found, missing


def parse_tblout(path):
    """Best cmscan hit per (gene, family) from a --tblout file (default format)."""
    best = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            p = line.split()
            # target name, accession, query name, ..., score (p[14]), E-value (p[15])
            name, acc, gene = p[0], p[1], p[2]
            score, evalue = float(p[14]), float(p[15])
            k = (gene, acc)
            if k not in best or evalue < best[k][3]:
                best[k] = (gene, name, acc, evalue, score)
    return [{"gene": g, "tool": "cmscan", "family": n, "accession": a,
             "evalue": e, "score": s} for g, n, a, e, s in best.values()]


def parse_aragorn(path):
    """Genes with a tRNA or tmRNA from ARAGORN batch output (-w)."""
    hits, cur = set(), None
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                cur = line[1:].split()[0] if line[1:].split() else None
            elif cur:
                if "tmRNA" in line:
                    hits.add((cur, "tmRNA"))
                elif "tRNA-" in line:
                    hits.add((cur, "tRNA"))
    return [{"gene": g, "tool": "aragorn", "family": t, "accession": "-",
             "evalue": "-", "score": "-"} for g, t in sorted(hits)]


def parse_sortmerna(path):
    """Genes in SortMeRNA's aligned FASTA/FASTQ output."""
    genes = set()
    with open(path) as fh:
        for i, line in enumerate(fh):
            if line.startswith(">") or (line.startswith("@") and i % 4 == 0):
                genes.add(line[1:].split()[0])
    return [{"gene": g, "tool": "sortmerna", "family": "rRNA", "accession": "-",
             "evalue": "-", "score": "-"} for g in sorted(genes)]


TOOL_LABEL = {"aragorn": "ARAGORN", "sortmerna": "SortMeRNA"}


def hit_label(h):
    return (f"{h['family']} ({h['accession']})" if h["tool"] == "cmscan"
            else f"{h['family']} ({TOOL_LABEL.get(h['tool'], h['tool'])})")


def count_fasta(path):
    n = 0
    with open(path) as fh:
        for line in fh:
            n += line.startswith(">")
    return n


def version(cmd, pattern):
    try:
        p = subprocess.run(cmd, capture_output=True, text=True)
        m = re.search(pattern + r"[^\n]*", p.stdout + p.stderr)
        return m.group(0).strip() if m else "unknown"
    except OSError:
        return "not found"


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--genes", required=True, help="FASTA of the genes to screen")
    ap.add_argument("--models", required=True, nargs="+", help="Infernal .cm files")
    ap.add_argument("--families", required=True,
                    help="comma-separated Rfam accessions or names to screen for")
    ap.add_argument("--evalue", type=float, default=0.001)
    ap.add_argument("--no_aragorn", action="store_true", help="skip the ARAGORN tRNA/tmRNA search")
    ap.add_argument("--sortmerna_bin", default="sortmerna")
    ap.add_argument("--sortmerna_db", default=None, help="rRNA database (FASTA); leave out to skip SortMeRNA")
    ap.add_argument("--sortmerna_idx", default=None, help="index directory of that database")
    ap.add_argument("--threads", type=int, default=1)
    ap.add_argument("--out_dir", required=True)
    a = ap.parse_args()

    os.makedirs(a.out_dir, exist_ok=True)
    families = [f.strip() for f in a.families.split(",") if f.strip()]
    if not families:
        sys.exit("ERROR: no families given (ncrna_screen.families)")
    for m in a.models:
        if not os.path.exists(m):
            sys.exit(f"ERROR: model file not found: {m}\n"
                     f"Run installation/setup_databases.sh, or set ncrna_screen.models.")

    records, found, missing = select_models(a.models, families)
    if not records:
        sys.exit(f"ERROR: none of the families in ncrna_screen.families is in {a.models}")
    for f in missing:
        print(f"WARNING: family {f} is not in the model files; it is not screened", file=sys.stderr)

    cm = os.path.join(a.out_dir, "structural_ncrna.cm")
    with open(cm, "w") as fh:
        fh.writelines(records)
    subprocess.run(["cmpress", "-F", cm], check=True, stdout=subprocess.DEVNULL)

    n_genes = count_fasta(a.genes)
    tbl = os.path.join(a.out_dir, "cmscan.tbl")
    aout = os.path.join(a.out_dir, "aragorn.txt")
    hits = []
    if n_genes:
        subprocess.run(["cmscan", "--rfam", "-g", "--cpu", str(a.threads), "-E", str(a.evalue),
                        "--noali", "-o", os.devnull, "--tblout", tbl, cm, a.genes], check=True)
        hits += parse_tblout(tbl)
        if not a.no_aragorn:
            with open(aout, "w") as fh:
                subprocess.run(["aragorn", "-t", "-m", "-l", "-w", a.genes], stdout=fh,
                               stderr=subprocess.DEVNULL, check=True)
            hits += parse_aragorn(aout)
        if a.sortmerna_db:
            wd = os.path.join(a.out_dir, "sortmerna")
            shutil.rmtree(wd, ignore_errors=True)
            os.makedirs(wd)
            cmd = [a.sortmerna_bin, "--ref", a.sortmerna_db, "--reads", a.genes, "--workdir", wd,
                   "--aligned", os.path.join(wd, "rrna"), "--other", os.path.join(wd, "non_rrna"),
                   "--fastx", "--threads", str(a.threads)]
            if a.sortmerna_idx:
                cmd[3:3] = ["--idx-dir", a.sortmerna_idx]
            with open(os.path.join(wd, "sortmerna.out"), "w") as fh:
                subprocess.run(cmd, stdout=fh, stderr=subprocess.STDOUT, check=True)
            for f in sorted(glob.glob(os.path.join(wd, "rrna.f*"))):
                hits += parse_sortmerna(f)
            shutil.rmtree(os.path.join(wd, "kvdb"), ignore_errors=True)
    else:
        open(tbl, "w").close()
        open(aout, "w").close()

    hits.sort(key=lambda h: (h["gene"], h["tool"], h["family"]))
    with open(os.path.join(a.out_dir, "ncrna_hits.tsv"), "w") as fh:
        fh.write("gene\ttool\tfamily\taccession\tevalue\tscore\n")
        for h in hits:
            fh.write(f"{h['gene']}\t{h['tool']}\t{h['family']}\t{h['accession']}\t"
                     f"{h['evalue']}\t{h['score']}\n")

    by_family = {}
    for h in hits:
        by_family.setdefault(hit_label(h), set()).add(h["gene"])
    genes_hit = {h["gene"] for h in hits}
    summary = {
        "genes_searched": n_genes,
        "genes_with_hit": len(genes_hit),
        "genes_by_family": {k: len(v) for k, v in
                            sorted(by_family.items(), key=lambda kv: (-len(kv[1]), kv[0]))},
        "models": [{"file": m, "md5": md5(m)} for m in a.models],
        "families_requested": families,
        "families_screened": sorted({f"{v[1]} ({v[0]})" for v in found.values()}),
        "families_missing": missing,
        "cmscan": f"{version(['cmscan', '-h'], r'INFERNAL')}; cmscan --rfam -g -E {a.evalue}",
        "aragorn": ("not used" if a.no_aragorn
                    else f"{version(['aragorn', '-h'], r'ARAGORN v')}; aragorn -t -m -l"),
        "sortmerna": ("not used" if not a.sortmerna_db else
                      f"{version([a.sortmerna_bin, '--version'], r'SortMeRNA version')}; "
                      f"{os.path.basename(a.sortmerna_db)} (MD5 {md5(a.sortmerna_db)})"),
    }
    with open(os.path.join(a.out_dir, "ncrna_screen.json"), "w") as fh:
        json.dump(summary, fh, indent=2)
    print(f"ncRNA screen: {len(genes_hit):,} of {n_genes:,} genes match a structural ncRNA")


if __name__ == "__main__":
    main()
