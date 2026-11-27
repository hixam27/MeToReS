# Validation scripts

Scripts behind the validation reported in the MeToReS paper. They read
results folders and published files; none of them changes pipeline outputs.
Run them from the MeToReS folder with the `metores` environment active.

| Script | What it does |
|---|---|
| `compare_runs.py` | Compares two results folders metric by metric and table by table. `--mode reproducibility` with `--tolerance exact` (level 1a: re-run from fixed Salmon output; tables from gene selection onward must be identical byte for byte), `1b` (re-run from the fixed catalogue; small Salmon differences within set limits) or `level2` (end to end from the raw reads, on another machine or a separate installation; genes compared through their KEGG orthologues, criteria listed at the top of the script and fixed before the level-2 run). |
| `paper_numbers.py` | Prints every number the manuscript takes from one run; with Snakemake log files, also wall-clock time per rule. |
| `forhot_benchmark.R` | Compares the ForHot run with the published read-based analysis (Söllinger *et al.*, 2022) at the KO level: the comparison criteria, their sensitivity to normalisation and design, and the assembly-origin diagnostics. |
| `forhot_checks.R` | Checks on the ForHot run: sample mapping against the published per-sample KO counts, rRNA and taxonomy of the filtered genes, and the share of reads they hold. |
| `level2_diagnostics.py` | Post hoc, after `compare_runs.py --tolerance level2`: the detail behind two KO checks. The top-20 KOs with ranks, abundances and gene counts in both runs; each KO×direction call not confirmed in the other run, with the gene behind it and its identical-sequence twin in the other run's catalogue. The criteria are not changed. |
| `filter_scoping.py` | Offline, after `tail_check.py`: applies the expression-filter rule of `filter_genes.R` to the run's own Salmon output for other TPM thresholds (or none), and reports the genes that pass, the estimated share of protein-coding reads they keep, and rough eggNOG-mapper and screen times. The first variant must reproduce the run's filtered set. |
| `tail_check.py` | Estimates the protein-coding share of the reads in the genes that fail the expression filter: draws genes in proportion to their counts and runs eggNOG-mapper and the ncRNA screen on them, with the config's settings. Changes nothing in the pipeline. |
| `count_only_benchmark.py` | Post hoc: the ForHot benchmark on the genes that pass the count rule of the expression filter alone (no TPM threshold). Runs eggNOG-mapper and the ncRNA screen on them as the pipeline does, then `forhot_benchmark.R` twice (all genes with a KO; screen hits left out), and reports genes per KO. Writes only to `--out`. About 8 h with 32 threads. |
| `peak_memory.py` | For the resource table: runs eggNOG-mapper, Kaiju, MEGAHIT and SortMeRNA on one sample (by default the one with the most read pairs after trimming) with the commands and threads of their rules, outside Snakemake, and records elapsed and CPU time and peak resident memory; also the size on disk of each database in the config. About a day for the largest ForHot sample. |
| `gene_classes.py` | Puts every filtered gene in one class (protein-coding, rRNA, tRNA/tmRNA, other ncRNA, artefact signs, unannotated with or without a protein-coding pattern) and reports each class's share of the counts and, given a run with `deseq2.gene_set: "all"`, of the DEGs. The analysis behind `gene_set: "coding"`. Needs the tools in `gene_classes_env.yml`. |

**Published ForHot files** (DataverseNO doi:10.18710/HZBZQE, CC0) used by the
two R scripts: `001_metadata.txt`, `002a_KO_tax_table_raw.txt`,
`005a/b/c_DGE_Analysis_*.txt` and `006a_proteinBS_oxidP_mapping_file.txt`.

**Examples**

```bash
# Level 1a, 1b and 2 (second run in results_forhot_1a, _1b, or from a separate installation)
python validation/compare_runs.py results_forhot results_forhot_1a \
    --mode reproducibility --tolerance exact --group_col group --out validation/forhot_level1a.md
python validation/compare_runs.py results_forhot results_forhot_1b \
    --mode reproducibility --tolerance 1b --group_col group \
    --samplesheet examples/forhot/samplesheet_forhot.csv --out validation/forhot_level1b.md
python validation/compare_runs.py results_forhot /path/to/second_installation/results_forhot \
    --mode reproducibility --tolerance level2 --group_col group \
    --samplesheet examples/forhot/samplesheet_forhot.csv --formula "~ gradient + group" \
    --out validation/forhot_level2.md

# Gene classes (the DEGs come from a run with deseq2.gene_set: "all")
conda activate metores-gene-classes
python validation/gene_classes.py --results results_forhot --group_col group \
    --sortmerna_bin ~/miniconda3/envs/metores/bin/sortmerna \
    --sortmerna_db databases/sortmerna/smr_v4.3_default_db.fasta \
    --sortmerna_idx databases/sortmerna/idx_forhot \
    --sensitive_db databases/sortmerna/smr_v4.3_sensitive_db.fasta \
    --degs results_forhot_all/deg/group_deg_results/ET_vs_AT/differential_genes.csv \
    --threads 8 --out validation/forhot_gene_classes

# What lies behind the level-2 KO checks (post hoc)
python validation/level2_diagnostics.py results_forhot /path/to/second_installation/results_forhot \
    --group_col group --samplesheet examples/forhot/samplesheet_forhot.csv \
    --out validation/forhot_level2_diagnostics.md

# Protein-coding reads outside the expression filter (metores environment, a few CPU hours)
python validation/tail_check.py --results results_forhot \
    --samplesheet examples/forhot/samplesheet_forhot.csv --group_col group \
    --configfile config/config.yaml --threads 16 --out validation/forhot_tail_check

# Comparison without the genes that the ncRNA screen left out
Rscript validation/forhot_benchmark.R --results results_forhot \
    --samplesheet examples/forhot/samplesheet_forhot.csv \
    --published /path/to/HZBZQE --out validation/forhot_benchmark_screened \
    --exclude_genes results_forhot/emapper_group/ncrna_screen/ncrna_hits.tsv

# Numbers for the paper
python validation/paper_numbers.py results_forhot group > validation/paper_numbers.txt

# Comparison with the published analysis
Rscript validation/forhot_benchmark.R --results results_forhot \
    --samplesheet examples/forhot/samplesheet_forhot.csv \
    --published /path/to/HZBZQE --out validation/forhot_benchmark
```

Outputs written into `validation/` are ignored by git; only the scripts, the
environment file and this README are tracked.
