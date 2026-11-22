#!/usr/bin/env python3
"""test_gene_selection.py — checks for deseq2.gene_set (select_coding_genes.py)
and its reporting in safeguard S2 and the pipeline summary.

Small synthetic inputs where the answer is known by construction:
  coding  keeps exactly the filtered genes with an eggNOG-mapper hit, lines
          unchanged; counts shares overall and per sample are right
  ncRNA   with --ncrna_hits, eggNOG-hit genes that match a structural ncRNA
          are left out and reported (genes, counts, families); hits on genes
          without an eggNOG hit or outside the filter change nothing
  all     output is byte-identical to the filtered matrix; same shares reported
  none    no annotated gene: "coding" stops with an error, "all" still runs
  S2      the per-sample share appears in library_complexity.json and in
          SAFEGUARDS_SUMMARY.md, and does not flag anything
  summary PIPELINE_SUMMARY.md reports the share; with "all" also the share of
          DEGs per contrast with protein-level evidence

Usage (from the repository root):  python tests/test_gene_selection.py
Exits with status 1 if any check fails. Needs pandas only.
"""
import json
import os
import subprocess
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SCRIPTS = os.path.join(ROOT, "scripts")
FAILS = []


def check(name, ok, detail=""):
    print(f"{'PASS' if ok else 'FAIL'}  {name}" + (f"  ({detail})" if detail and not ok else ""))
    if not ok:
        FAILS.append(name)


def run(args, expect_ok=True):
    p = subprocess.run([sys.executable] + args, capture_output=True, text=True)
    if expect_ok and p.returncode != 0:
        sys.stderr.write(p.stdout + p.stderr)
        raise SystemExit(f"command failed: {' '.join(args)}")
    return p


def build(w, annotated):
    """Two samples, six filtered genes (g1-g6) plus one gene outside the filter (g7)."""
    os.makedirs(os.path.join(w, "deg"), exist_ok=True)
    with open(os.path.join(w, "samplesheet.csv"), "w") as fh:
        fh.write("sample,sra,group\nS1,R1,A\nS2,R2,B\n")
    rows = ['"GeneID","S1","S2"\n'] + [f'"g{i}",{i}.5,{2 * i}.25\n' for i in range(1, 7)]
    with open(os.path.join(w, "deg", "filter.csv"), "w") as fh:
        fh.writelines(rows)
    counts = {"R1": [10, 20, 30, 40, 50, 60, 1000], "R2": [5, 5, 5, 5, 5, 75, 1000]}
    for sra, c in counts.items():
        d = os.path.join(w, "quant", f"{sra}_quant")
        os.makedirs(os.path.join(d, "aux_info"), exist_ok=True)
        with open(os.path.join(d, "quant.sf"), "w") as fh:
            fh.write("Name\tLength\tEffectiveLength\tTPM\tNumReads\n")
            fh.writelines(f"g{i + 1}\t300\t250\t1.0\t{v}\n" for i, v in enumerate(c))
        with open(os.path.join(d, "aux_info", "meta_info.json"), "w") as fh:
            json.dump({"num_mapped": sum(c), "percent_mapped": 50.0}, fh)
    with open(os.path.join(w, "ann.emapper.annotations"), "w") as fh:
        fh.write("## emapper\n#query\tseed_ortholog\tKEGG_ko\n")
        fh.writelines(f"{g}\tseed\t-\n" for g in annotated)
        fh.write("## done\n")
    return rows


def select(w, mode, expect_ok=True, extra=(), tag=""):
    return run([os.path.join(SCRIPTS, "select_coding_genes.py"),
                "--matrix", os.path.join(w, "deg", "filter.csv"),
                "--annotations", os.path.join(w, "ann.emapper.annotations"),
                "--samplesheet", os.path.join(w, "samplesheet.csv"),
                "--quant_dir", os.path.join(w, "quant"), "--gene_set", mode,
                "--out_matrix", os.path.join(w, "deg", f"coding_{mode}{tag}.csv"),
                "--out_json", os.path.join(w, "deg", f"gene_set_{mode}{tag}.json")] + list(extra), expect_ok)


def ncrna_hits(w, rows, name="ncrna_hits.tsv"):
    path = os.path.join(w, name)
    with open(path, "w") as fh:
        fh.write("gene\ttool\tfamily\taccession\tevalue\tscore\n")
        fh.writelines(f"{g}\t{t}\t{f}\t{a}\t1e-10\t50.0\n" for g, t, f, a in rows)
    return path


def main():
    with tempfile.TemporaryDirectory() as w:
        # annotated: g2, g4, g6 in the filter; g7 annotated but not filtered
        rows = build(w, ["g2", "g4", "g6", "g7"])
        select(w, "coding")
        out = open(os.path.join(w, "deg", "coding_coding.csv")).readlines()
        check("coding keeps the annotated filtered genes, lines unchanged",
              out == [rows[0], rows[2], rows[4], rows[6]], f"got {out}")
        j = json.load(open(os.path.join(w, "deg", "gene_set_coding.json")))
        # S1: (20+40+60)/210 = 57.1 %; S2: (5+5+75)/100 = 85 %; overall 205/310 = 66.1 %
        check("coding JSON: genes", (j["n_filtered"], j["n_with_protein_evidence"], j["n_genes_selected"]) == (6, 3, 3), str(j))
        check("coding JSON: per-sample shares",
              (j["per_sample"]["S1"]["pct_counts_with_protein_evidence"],
               j["per_sample"]["S2"]["pct_counts_with_protein_evidence"]) == (57.1, 85.0), str(j["per_sample"]))
        check("coding JSON: overall share and range",
              (j["pct_counts_with_protein_evidence"], j["pct_counts_min"], j["pct_counts_max"]) == (66.1, 57.1, 85.0), str(j))
        check("genes outside the filter are ignored", j["counts_filtered"] == 310.0, str(j["counts_filtered"]))

        # ncRNA screen: g4 (eggNOG hit) matches RNase P RNA and a tRNA; g1 (no eggNOG
        # hit) and g7 (outside the filter) also have hits, which change nothing
        hits = ncrna_hits(w, [("g4", "cmscan", "RNaseP_bact_a", "RF00010"),
                              ("g4", "aragorn", "tRNA", "-"),
                              ("g1", "cmscan", "Bacteria_large_SRP", "RF01854"),
                              ("g7", "cmscan", "RNaseP_bact_a", "RF00010")])
        select(w, "coding", extra=["--ncrna_hits", hits], tag="_nc")
        out = open(os.path.join(w, "deg", "coding_coding_nc.csv")).readlines()
        check("ncRNA: the matching eggNOG-hit gene is left out, lines unchanged",
              out == [rows[0], rows[2], rows[6]], f"got {out}")
        jn = json.load(open(os.path.join(w, "deg", "gene_set_coding_nc.json")))
        sc = jn.get("ncrna_screen") or {}
        # g4 holds 40 + 5 = 45 of 310 filtered counts; 45 of the 205 eggNOG-hit counts
        check("ncRNA JSON: genes", (jn["n_eggnog_hit"], jn["n_with_protein_evidence"], jn["n_genes_selected"],
                                     sc.get("n_excluded")) == (3, 2, 2, 1), str(jn))
        check("ncRNA JSON: counts left out", (sc.get("counts_excluded"), sc.get("pct_counts_excluded"),
                                               sc.get("pct_of_eggnog_hit_counts")) == (45.0, 14.5, 22.0), str(sc))
        check("ncRNA JSON: families of the genes left out",
              sc.get("genes_by_family") == {"RNaseP_bact_a (RF00010)": 1, "tRNA (ARAGORN)": 1}, str(sc))
        check("ncRNA JSON: shares of the remaining set",
              (jn["pct_counts_with_protein_evidence"], jn["per_sample"]["S1"]["pct_counts_with_protein_evidence"])
              == (51.6, 38.1), str(jn))
        check("ncRNA JSON: evidence label", jn["evidence"] == "eggNOG-mapper hit, no structural ncRNA match",
              jn["evidence"])
        select(w, "all", extra=["--ncrna_hits", hits], tag="_nc")
        same = open(os.path.join(w, "deg", "filter.csv"), "rb").read() == \
            open(os.path.join(w, "deg", "coding_all_nc.csv"), "rb").read()
        jan = json.load(open(os.path.join(w, "deg", "gene_set_all_nc.json")))
        check("ncRNA, all: output unchanged, screened share reported",
              same and jan["pct_counts_with_protein_evidence"] == 51.6 and jan["n_genes_selected"] == 6, str(jan))
        allhit = ncrna_hits(w, [(g, "cmscan", "RNaseP_bact_a", "RF00010") for g in ("g2", "g4", "g6")],
                            name="ncrna_hits_all.tsv")
        p = select(w, "coding", expect_ok=False, extra=["--ncrna_hits", allhit], tag="_nc2")
        check("ncRNA: every eggNOG-hit gene matching stops with an error",
              p.returncode != 0 and "matches a structural ncRNA" in p.stderr, p.stderr)
        check("without --ncrna_hits the JSON has no screen", j.get("ncrna_screen") is None, str(j.get("ncrna_screen")))

        select(w, "all")
        same = open(os.path.join(w, "deg", "filter.csv"), "rb").read() == \
            open(os.path.join(w, "deg", "coding_all.csv"), "rb").read()
        check("all: output byte-identical to the filtered matrix", same)
        ja = json.load(open(os.path.join(w, "deg", "gene_set_all.json")))
        check("all: same shares reported, every gene selected",
              ja["pct_counts_with_protein_evidence"] == 66.1 and ja["n_genes_selected"] == 6, str(ja))

        # S2 reports the per-sample share and flags nothing because of it
        for sra in ("R1", "R2"):
            os.makedirs(os.path.join(w, "assembly", sra), exist_ok=True)
            with open(os.path.join(w, "assembly", sra, "orfs.fasta"), "w") as fh:
                fh.write(">o1\nATG\n>o2\nATG\n")
        sg = os.path.join(w, "safeguards"); os.makedirs(sg, exist_ok=True)
        run([os.path.join(SCRIPTS, "safeguard_library_complexity.py"),
             "--samplesheet", os.path.join(w, "samplesheet.csv"),
             "--matrix", os.path.join(w, "deg", "coding_coding.csv"),
             "--gene_set_json", os.path.join(w, "deg", "gene_set_coding.json"),
             "--assembly_dir", os.path.join(w, "assembly"), "--quant_dir", os.path.join(w, "quant"),
             "--default_libtype", "IU", "--out_tsv", os.path.join(sg, "lc.tsv"),
             "--out_json", os.path.join(sg, "lc.json"), "--out_mqc", os.path.join(sg, "lc_mqc.yaml")])
        s2 = json.load(open(os.path.join(sg, "lc.json")))
        pe = s2.get("protein_evidence", {})
        check("S2 JSON carries the per-sample share",
              pe.get("per_sample") == {"S1": 57.1, "S2": 85.0} and pe.get("gene_set") == "coding", str(pe))
        check("S2 does not flag on the share", s2["n_flagged"] == 0, str(s2["flagged"]))
        run([os.path.join(SCRIPTS, "safeguards_summary.py"), "--jsons", os.path.join(sg, "lc.json"),
             "--out", os.path.join(sg, "SAFEGUARDS_SUMMARY.md")])
        md = open(os.path.join(sg, "SAFEGUARDS_SUMMARY.md")).read()
        check("SAFEGUARDS_SUMMARY.md shows the share",
              "protein-level evidence" in md and "| S1 | 57.1 |" in md and "66.1% of the filtered-gene counts" in md)

        # Pipeline summary, "all" mode: share of DEGs with protein-level evidence
        res = os.path.join(w, "results"); dr = os.path.join(res, "deg", "group_deg_results")
        os.makedirs(os.path.join(dr, "B_vs_A"), exist_ok=True)
        os.makedirs(os.path.join(res, "emapper_group"), exist_ok=True)
        os.replace(os.path.join(w, "ann.emapper.annotations"),
                   os.path.join(res, "emapper_group", "all_genes_emapper.emapper.annotations"))
        os.replace(os.path.join(w, "deg", "gene_set_all.json"), os.path.join(dr, "gene_set_summary.json"))
        with open(os.path.join(dr, "all_contrasts_summary.csv"), "w") as fh:
            fh.write("Contrast,Total_DEGs,Upregulated,Downregulated,Genes_tested\nB_vs_A,4,3,1,6\n")
        with open(os.path.join(dr, "B_vs_A", "differential_genes.csv"), "w") as fh:
            fh.write('"GeneID","baseMean"\n"g1",1\n"g2",1\n"g3",1\n"g4",1\n')
        run([os.path.join(SCRIPTS, "generate_pipeline_summary.py"), "--results_dir", res,
             "--group_col", "group", "--out_file", os.path.join(res, "PIPELINE_SUMMARY.md")])
        ps = open(os.path.join(res, "PIPELINE_SUMMARY.md")).read()
        check("summary reports the protein-evidence share",
              "with protein-level evidence: 3 (50.0% of genes, 66.1% of counts; per sample 57.1-85.0%)" in ps, ps[:600])
        check("summary, all mode: share of DEGs with protein-level evidence",
              "50.0% with protein-level evidence" in ps, ps)
        # same, with the ncRNA screen: g4 no longer counts (1 of the 4 DEGs left)
        os.makedirs(os.path.join(res, "emapper_group", "ncrna_screen"), exist_ok=True)
        os.replace(hits, os.path.join(res, "emapper_group", "ncrna_screen", "ncrna_hits.tsv"))
        os.replace(os.path.join(w, "deg", "gene_set_all_nc.json"), os.path.join(dr, "gene_set_summary.json"))
        run([os.path.join(SCRIPTS, "generate_pipeline_summary.py"), "--results_dir", res,
             "--group_col", "group", "--out_file", os.path.join(res, "PIPELINE_SUMMARY.md")])
        ps = open(os.path.join(res, "PIPELINE_SUMMARY.md")).read()
        check("summary reports what the ncRNA screen left out",
              "Left out by the ncRNA screen: 1 of 3 genes with an eggNOG-mapper hit (22.0% of their counts, "
              "14.5% of the filtered-gene counts): RNaseP_bact_a (RF00010) 1; tRNA (ARAGORN) 1" in ps, ps[:900])
        check("summary, all mode with the screen: matching genes do not count as evidence",
              "25.0% with protein-level evidence" in ps, ps)

        # No annotated filtered gene
        build(w, ["g7"])
        p = select(w, "coding", expect_ok=False)
        check("coding with no annotated gene stops with an error",
              p.returncode != 0 and "no filtered gene has an eggNOG-mapper hit" in p.stderr, p.stderr)
        p = select(w, "all", expect_ok=False)
        check("all with no annotated gene still runs", p.returncode == 0, p.stderr)

    print(f"\n{'All checks passed' if not FAILS else f'{len(FAILS)} check(s) failed'}")
    sys.exit(1 if FAILS else 0)


if __name__ == "__main__":
    main()
