#!/usr/bin/env python3
"""test_ncrna_screen.py — checks for scripts/screen_ncrna.py (the ncRNA screen
of the protein-evidence gene set) without running Infernal or ARAGORN.

Small synthetic inputs where the answer is known by construction:
  models   the requested families are taken from the model files, by Rfam
           accession or name; a family present in two files with identical
           models is kept once; different models under one accession stop
           with an error; families not in the files are reported as missing
  cmscan   the best hit per gene and family is kept from a --tblout file
  aragorn  genes with a tRNA or a tmRNA are read from ARAGORN batch output
  sortmerna genes in SortMeRNA's aligned output (FASTA or FASTQ) are rRNA

Usage (from the repository root):  python tests/test_ncrna_screen.py
Exits with status 1 if any check fails. Needs the Python standard library only.
"""
import importlib.util
import os
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
spec = importlib.util.spec_from_file_location("screen_ncrna", os.path.join(ROOT, "scripts", "screen_ncrna.py"))
sn = importlib.util.module_from_spec(spec)
spec.loader.exec_module(sn)
FAILS = []


def check(name, ok, detail=""):
    print(f"{'PASS' if ok else 'FAIL'}  {name}" + (f"  ({detail})" if detail and not ok else ""))
    if not ok:
        FAILS.append(name)


def model(name, acc, body="X"):
    """A minimal two-block model record (CM block, then its filter HMM block)."""
    return (f"INFERNAL1/a [1.1.5 | Sep 2023]\nNAME     {name}\nACC      {acc}\nCLEN     10\n{body}\n//\n"
            f"HMMER3/f [3.4 | Aug 2023]\nNAME  {name}\nACC   {acc}\n{body}\n//\n")


def main():
    with tempfile.TemporaryDirectory() as w:
        bac = os.path.join(w, "bac.cm")
        arc = os.path.join(w, "arc.cm")
        with open(bac, "w") as fh:
            fh.write(model("5S_rRNA", "RF00001") + model("RNaseP_bact_a", "RF00010") +
                     model("cspA", "RF01766"))
        with open(arc, "w") as fh:
            fh.write(model("5S_rRNA", "RF00001") + model("RNaseP_arch", "RF00373"))

        recs, found, missing = sn.select_models([bac, arc], ["RF00001", "RNaseP_bact_a", "RF00373", "RF00005"])
        names = [r.split("NAME", 1)[1].split()[0] for r in recs]
        check("families picked by accession or name, in the order asked",
              names == ["5S_rRNA", "RNaseP_bact_a", "RNaseP_arch"], str(names))
        check("an identical family in two files is kept once", names.count("5S_rRNA") == 1)
        check("cis-regulatory family not asked for is left out", "cspA" not in names)
        check("family not in the files is reported", missing == ["RF00005"], str(missing))
        check("found records give accession, name and file",
              found["RNaseP_bact_a"] == ("RF00010", "RNaseP_bact_a", bac), str(found.get("RNaseP_bact_a")))
        recs2, _, _ = sn.select_models([bac], ["RF00010", "RNaseP_bact_a"])
        check("a family asked for by accession and by name is written once", len(recs2) == 1, str(len(recs2)))
        each = all(r.count("\n//\n") == 2 and r.startswith("INFERNAL1") for r in recs)
        check("each record holds its CM and filter HMM blocks", each)

        bad = os.path.join(w, "bad.cm")
        with open(bad, "w") as fh:
            fh.write(model("5S_rRNA", "RF00001", body="Y"))
        try:
            sn.select_models([bac, bad], ["RF00001"])
            check("different models under one accession stop with an error", False)
        except ValueError as e:
            check("different models under one accession stop with an error", "different models" in str(e))

        tbl = os.path.join(w, "cmscan.tbl")
        with open(tbl, "w") as fh:
            fh.write("#target name accession query name accession mdl mdl from mdl to seq from seq to "
                     "strand trunc pass gc bias score E-value inc description of target\n")
            row = "{n} {a} {q} - cm 1 300 1 290 + no 1 0.55 0.0 {s} {e} ! desc\n"
            fh.write(row.format(n="RNaseP_bact_a", a="RF00010", q="g1", s="80.2", e="1.2e-15"))
            fh.write(row.format(n="RNaseP_bact_a", a="RF00010", q="g1", s="30.1", e="2e-04"))
            fh.write(row.format(n="SSU_rRNA_bacteria", a="RF00177", q="g1", s="25.0", e="5e-04"))
            fh.write(row.format(n="Bacteria_large_SRP", a="RF01854", q="g2", s="60.0", e="3e-10"))
        hits = sn.parse_tblout(tbl)
        got = sorted((h["gene"], h["accession"], h["evalue"], h["score"]) for h in hits)
        check("cmscan: best hit per gene and family",
              got == [("g1", "RF00010", 1.2e-15, 80.2), ("g1", "RF00177", 5e-04, 25.0),
                      ("g2", "RF01854", 3e-10, 60.0)], str(got))

        aout = os.path.join(w, "aragorn.txt")
        with open(aout, "w") as fh:
            fh.write(">g3 some description\n1 gene found\n1 tRNA-Leu [12,98] 35 (cag)\n"
                     ">g4\n1 gene found\n1 tmRNA c[3,360] 90,125 ANDENYALAA*\n"
                     ">g5\n0 genes found\n")
        ah = sn.parse_aragorn(aout)
        check("aragorn: tRNA and tmRNA genes",
              sorted((h["gene"], h["family"]) for h in ah) == [("g3", "tRNA"), ("g4", "tmRNA")], str(ah))

        fa = os.path.join(w, "rrna.fa")
        with open(fa, "w") as fh:
            fh.write(">g6 desc\nACGU\n>g7\nACGU\n")
        fq = os.path.join(w, "rrna.fq")
        with open(fq, "w") as fh:
            fh.write("@g8 x\nACGT\n+\n@@@@\n")
        sm = sn.parse_sortmerna(fa) + sn.parse_sortmerna(fq)
        check("sortmerna: genes in the aligned output",
              [(h["gene"], h["family"], h["tool"]) for h in sm] ==
              [("g6", "rRNA", "sortmerna"), ("g7", "rRNA", "sortmerna"), ("g8", "rRNA", "sortmerna")], str(sm))
        check("labels: Rfam accession for cmscan, tool name otherwise",
              [sn.hit_label(h) for h in (hits[0], ah[0], sm[0])] ==
              [f"{hits[0]['family']} ({hits[0]['accession']})", "tRNA (ARAGORN)", "rRNA (SortMeRNA)"])

    print(f"\n{'All checks passed' if not FAILS else f'{len(FAILS)} check(s) failed'}")
    sys.exit(1 if FAILS else 0)


if __name__ == "__main__":
    main()
