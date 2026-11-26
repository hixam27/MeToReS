# =============================================================================
# MeToReS — Snakefile
# =============================================================================

import pandas as pd
import os
import sys

configfile: "config/config.yaml"

# =============================================================================
# Base paths
# =============================================================================
BASE_DIR    = os.environ.get("METORES_HOME", workflow.basedir)
SCRIPTS_DIR = f"{BASE_DIR}/scripts"


def resolve_path(value):
    if isinstance(value, str):
        return value.format(base_dir=BASE_DIR)
    if isinstance(value, list):
        return [resolve_path(v) for v in value]
    if isinstance(value, dict):
        return {k: resolve_path(v) for k, v in value.items()}
    return value


config = resolve_path(config)

# SortMeRNA keeps about 1,000 files open on libraries above ~150 M read pairs;
# with the common default limit of 1,024 it fails with "Could not open output
# file". Warn early; raise the limit with `ulimit -n 65536` before running.
try:
    import resource
    _nofile = resource.getrlimit(resource.RLIMIT_NOFILE)[0]
    if _nofile != resource.RLIM_INFINITY and _nofile < 4096:
        print(f"WARNING: the open-files limit is {_nofile}. SortMeRNA can need more on large "
              f"libraries; run `ulimit -n 65536` before snakemake (see README).", file=sys.stderr)
except (ImportError, ValueError, OSError):
    pass


R_DESEQ2         = f"{SCRIPTS_DIR}/DEG_analysis.r"
R_FILTER         = f"{SCRIPTS_DIR}/filter_genes.R"
R_DOWNSTREAM     = f"{SCRIPTS_DIR}/downstream_analysis.R"
R_CONSTRAINED    = f"{SCRIPTS_DIR}/constrained_ordination.R"
PY_DEG           = f"{SCRIPTS_DIR}/DEG_analysis.py"
PY_ASSEMBLY_QC   = f"{SCRIPTS_DIR}/assembly_qc.py"
PY_KAIJU         = f"{SCRIPTS_DIR}/kaiju_process.py"
PY_MERGE_TAX     = f"{SCRIPTS_DIR}/merge_taxonomy.py"
PY_PIPELINE_SUMMARY = f"{SCRIPTS_DIR}/generate_pipeline_summary.py"
PY_SELECT_GENES  = f"{SCRIPTS_DIR}/select_coding_genes.py"
PY_SCREEN_NCRNA  = f"{SCRIPTS_DIR}/screen_ncrna.py"

if not os.path.exists(config["samplesheet"]):
    sys.exit(
        f"ERROR: samplesheet not found: {config['samplesheet']}\n"
        f"Create it from samplesheets/samplesheet_template.csv, or set 'samplesheet'\n"
        f"in config/config.yaml (or pass your own file with --configfile)."
    )
samples_df      = pd.read_csv(config["samplesheet"])
SAMPLES         = samples_df["sample"].tolist()
SRAS            = samples_df["sra"].tolist()

GROUP_COL = config.get("group_col", "group")
if GROUP_COL not in samples_df.columns:
    raise ValueError(
        f"ERROR: Column '{GROUP_COL}' not found in samplesheet.\n"
        f"Available columns: {samples_df.columns.tolist()}\n"
        f"Set 'group_col' in config.yaml to one of the above."
    )

# ── DESeq2-specific grouping (decoupled from GROUP_COL) ──────────────────
# GROUP_COL above drives folder naming (emapper_{GROUP_COL}, etc.) and the
# community-level analyses (constrained_ordination, chemical_ordination,
# partial_correlation, maaslin2) — none of which actually read GROUP_COL as
# a variable; they take their grouping/covariate columns as independent,
# explicitly-configured strings (e.g. constrained_ordination.variables,
# maaslin2.random_effects), so they are unaffected by anything below.
#
# DEG_analysis, filter_genes, and resistance_deg_report, however, need to
# build/report on CONTRASTS, and sometimes a finer-grained grouping is
# needed there than the one used for community-level analyses — e.g. one
# site needs to be split into two DESeq2-level groups (treated and untreated
# plots) without splitting it everywhere else. config["deseq2"]["group_col"]/["ref_level"] override
# GROUP_COL/ref_level for exactly that purpose; if unset, both fall back to
# the global values, so this has no effect unless explicitly configured.
DESEQ2_CONFIG   = config.get("deseq2", {})
DESEQ_GROUP_COL = DESEQ2_CONFIG.get("group_col") or GROUP_COL
DESEQ_REF_LEVEL = DESEQ2_CONFIG.get("ref_level") or config.get("ref_level")
# Genes tested: "coding" = filtered genes with an eggNOG-mapper hit and no
# structural ncRNA match (ncrna_screen; default); "all" = every filtered gene
# (behaviour before v1.1.0).
DESEQ_GENE_SET  = str(DESEQ2_CONFIG.get("gene_set", "coding")).lower()
if DESEQ_GENE_SET not in ("coding", "all"):
    raise ValueError(f"ERROR: deseq2.gene_set must be \"coding\" or \"all\", not {DESEQ_GENE_SET!r}")

# ncRNA screen (part of the protein-evidence gene set; see ncrna_screen: in config.yaml)
NCRNA_CONFIG   = config.get("ncrna_screen", {}) or {}
NCRNA_ENABLED  = bool(NCRNA_CONFIG.get("enabled", True))
NCRNA_MODELS   = NCRNA_CONFIG.get("models", []) or []
NCRNA_MODELS   = [NCRNA_MODELS] if isinstance(NCRNA_MODELS, str) else list(NCRNA_MODELS)
NCRNA_FAMILIES = [str(f) for f in (NCRNA_CONFIG.get("families", []) or [])]
if NCRNA_ENABLED:
    if not NCRNA_MODELS or not NCRNA_FAMILIES:
        raise ValueError("ERROR: ncrna_screen.models and ncrna_screen.families must be set "
                         "when ncrna_screen.enabled is true")
    _missing_models = [m for m in NCRNA_MODELS if not os.path.exists(m)]
    if _missing_models:
        sys.exit("ERROR: ncRNA screen models not found:\n  " + "\n  ".join(_missing_models) +
                 "\nRun `SKIP_KAIJU=1 SKIP_CARD=1 SKIP_EGGNOG=1 SKIP_SORTMERNA=1 bash "
                 "installation/setup_databases.sh` to fetch them, or set ncrna_screen.models.")

if DESEQ_GROUP_COL not in samples_df.columns:
    raise ValueError(
        f"ERROR: Column '{DESEQ_GROUP_COL}' (deseq2.group_col) not found in "
        f"samplesheet.\nAvailable columns: {samples_df.columns.tolist()}\n"
        f"Set 'deseq2.group_col' in config.yaml to one of the above, or "
        f"remove it to fall back to 'group_col'."
    )

DESEQ_GROUPS = samples_df[DESEQ_GROUP_COL].unique().tolist()
if DESEQ_REF_LEVEL not in DESEQ_GROUPS:
    raise ValueError(
        f"ERROR: deseq2 ref_level '{DESEQ_REF_LEVEL}' not found among "
        f"'{DESEQ_GROUP_COL}' values: {DESEQ_GROUPS}"
    )

comparison_name = "_vs_".join(sorted(DESEQ_GROUPS))
NON_REF_LEVELS  = [lvl for lvl in DESEQ_GROUPS if lvl != DESEQ_REF_LEVEL]
CONTRASTS       = [f"{lvl}_vs_{DESEQ_REF_LEVEL}" for lvl in NON_REF_LEVELS]
wildcard_constraints:
    direction = "up|down"

output_dir       = config["output_dir"]
fastq_dir        = config["fastq_dir"]

qc_dir           = f"{output_dir}/qc"
assembly_qc_dir  = f"{qc_dir}/assembly_qc"
multiqc_dir      = f"{qc_dir}/multiqc"

reads_dir        = f"{output_dir}/reads"
assembly_dir     = f"{output_dir}/assembly"
catalog_dir      = f"{output_dir}/gene_catalog"
kaiju_dir        = f"{output_dir}/kaiju"
smr_index_dir    = f"{output_dir}/smr_index"

quant_dir        = f"{output_dir}/quant"
deg_dir          = f"{output_dir}/deg"
emapper_dir      = f"{output_dir}/emapper_{GROUP_COL}"
downstream_dir   = f"{output_dir}/downstream_{GROUP_COL}"
DEG_RESULTS      = f"{deg_dir}/{GROUP_COL}_deg_results"
# Matrix of the genes that enter DESeq2 and everything built on it (VST,
# ordinations, MaAsLin2, partial correlation, downstream summaries, S1-S4).
FILTER_MATRIX    = f"{DEG_RESULTS}/transcript_abundance_quantification_table_filter.csv"
TESTED_MATRIX    = f"{DEG_RESULTS}/transcript_abundance_quantification_table_filter_coding.csv"
GENE_SET_JSON    = f"{DEG_RESULTS}/gene_set_summary.json"
NCRNA_DIR        = f"{emapper_dir}/ncrna_screen"
NCRNA_HITS       = f"{NCRNA_DIR}/ncrna_hits.tsv"
NCRNA_JSON       = f"{NCRNA_DIR}/ncrna_screen.json"

CLEAN_FASTQ1 = f"{reads_dir}/{{sra}}/rmrRNA/{{sra}}_rmrRNA.fastq.1.gz"
CLEAN_FASTQ2 = f"{reads_dir}/{{sra}}/rmrRNA/{{sra}}_rmrRNA.fastq.2.gz"


constrained_dir = f"{output_dir}/constrained_ordination_{GROUP_COL}"
CO_CONFIG       = config.get("constrained_ordination", {})
CO_ENABLED      = CO_CONFIG.get("enabled", False)
CO_VARIABLES    = CO_CONFIG.get("variables", [])
CO_DISTANCE     = CO_CONFIG.get("distance", "euclidean")   # also used by envfit (chemical_ordination)
CO_CONDITIONED  = CO_CONFIG.get("conditioned", [])
CO_PERMUTATIONS = CO_CONFIG.get("permutations", 999)

RES_CONFIG    = config.get("resistance", {})
RES_ENABLED   = RES_CONFIG.get("enabled", False)
resistance_dir = f"{output_dir}/resistance_{GROUP_COL}"

# RGI lives in its own conda environment (see installation/environment-rgi.yml).
# It is located when rgi_card runs, not when the Snakefile is parsed, so a dry
# run (or any run with resistance disabled) does not need conda on PATH.
# Set resistance.rgi_bin to an explicit path to skip the conda lookup.
RGI_ENV_NAME = RES_CONFIG.get("rgi_env_name", "metores-rgi")
RGI_BIN_CFG  = RES_CONFIG.get("rgi_bin", "") or ""

PY_PARSE_CARD   = f"{SCRIPTS_DIR}/parse_card.py"
PY_PARSE_BACMET = f"{SCRIPTS_DIR}/parse_bacmet.py"
PY_MERGE_RES    = f"{SCRIPTS_DIR}/merge_resistance.py"
PY_RES_COVERAGE = f"{SCRIPTS_DIR}/resistome_coverage_report.py"
R_RES_REPORT    = f"{SCRIPTS_DIR}/resistance_deg_report.R"

# ── Resistome summary plots (top ARG/MRG families, faceted by group_col) ──
# Only meaningful if resistance annotation is enabled — reuses its outputs.
RESPLOT_CONFIG  = config.get("resistome_summary_plots", {})
RESPLOT_ENABLED = RESPLOT_CONFIG.get("enabled", False) and RES_ENABLED
RESPLOT_TOP_N   = RESPLOT_CONFIG.get("top_n", 10)
resistome_plot_dir = f"{resistance_dir}/summary_plots"
R_RESISTOME_PLOTS  = f"{SCRIPTS_DIR}/resistome_summary_plots.R"

CHEM_CONFIG   = config.get("chemical", {})
CHEM_ENABLED  = CHEM_CONFIG.get("enabled", False)
CHEM_FRACTION = CHEM_CONFIG.get("fraction", "bioavailable")

# All fraction *output filenames* are derived from this string.
CHEM_FRACTIONS_RAW   = CHEM_CONFIG.get("fractions", "I:bioavailable,PT:pseudototal")
CHEM_FRACTION_NAMES  = [pair.split(":")[1].strip()
                        for pair in CHEM_FRACTIONS_RAW.split(",") if pair.strip()]

chemical_dir       = f"{output_dir}/chemical"
chemical_ord_dir   = f"{output_dir}/chemical_{GROUP_COL}"

PY_PARSE_CHEM   = f"{SCRIPTS_DIR}/parse_chemical_data.py"
R_CHEM_ORD      = f"{SCRIPTS_DIR}/chemical_ordination.R"
R_CHEM_RES_CORR = f"{SCRIPTS_DIR}/resistance_chemical_correlation.R"

# ── Co-selection heatmap (top ARG/MRG families vs. chemical elements) ──
# Only meaningful if both resistance annotation and chemical integration
# are enabled — needs outputs from both.
COSEL_CONFIG   = config.get("coselection_heatmap", {})
COSEL_ENABLED  = COSEL_CONFIG.get("enabled", False) and RES_ENABLED and CHEM_ENABLED
COSEL_TOP_N    = COSEL_CONFIG.get("top_n", 20)
COSEL_ENVFIT_ALPHA = COSEL_CONFIG.get("envfit_alpha", 0.05)
COSEL_CORR_ALPHA   = COSEL_CONFIG.get("corr_alpha", 0.05)
coselection_dir = f"{chemical_ord_dir}/coselection"
R_COSELECTION  = f"{SCRIPTS_DIR}/coselection_heatmap.R"

KAIJU_TAXON = (config["kaiju"].get("taxon_filter") or "none").strip() or "none"
if (KAIJU_TAXON.lower() != "none"
        and "progenomes" in str(config["kaiju"]["db"]).lower()
        and KAIJU_TAXON.lower() in ("eukaryota", "streptophyta", "viridiplantae",
                                    "fungi", "metazoa", "chordata")):
    print(f"WARNING: kaiju.taxon_filter is '{KAIJU_TAXON}', but the proGenomes index "
          f"contains only prokaryotes, so this filter will never match anything. "
          f"Use a eukaryote-inclusive index (e.g. nr_euk) or set taxon_filter: none.",
          file=sys.stderr)
KAIJU_RANK  = config["kaiju"]["rank"]
# The proGenomes index alone needs ~102 GB of RAM when loaded; declare enough
# that the scheduler never starts a Kaiju job on a node that cannot hold it.
KAIJU_MEM_MB = int(config["kaiju"].get("mem_mb", 110000))


BIO_CONFIG   = config.get("bioindicators", {})
BIO_ENABLED  = BIO_CONFIG.get("enabled", False)
BIO_FRACTION = BIO_CONFIG.get("fraction", "bioavailable")
bioindic_dir = f"{output_dir}/bioindicators_{GROUP_COL}"
R_PARTIAL_CORR = f"{SCRIPTS_DIR}/partial_correlation.R"

ML_CONFIG   = config.get("maaslin2", {})
ML_ENABLED  = ML_CONFIG.get("enabled", False)
ML_FRACTION = ML_CONFIG.get("fraction", "bioavailable")
maaslin_dir = f"{output_dir}/maaslin2_{GROUP_COL}"
R_MAASLIN2  = f"{SCRIPTS_DIR}/run_maaslin2.R"

# ── High-confidence bioindicators (MaAsLin2 ∩ ppcor per element) ────────
# Only meaningful, and only wired into rule all, if BOTH bioindicators
# (ppcor) and maaslin2 are enabled — the intersection needs both methods'
# significant-gene tables to exist.
BIOVENN_CONFIG   = config.get("bioindicator_venn", {})
BIOVENN_ENABLED  = BIOVENN_CONFIG.get("enabled", False) and BIO_ENABLED and ML_ENABLED
BIOVENN_ELEMENTS = BIOVENN_CONFIG.get("elements") or ""
biovenn_dir      = f"{output_dir}/bioindicators_{GROUP_COL}/venn"
R_BIOVENN        = f"{SCRIPTS_DIR}/bioindicator_venn.R"

# ── Safeguards (S1–S4) ──────────────────────────────────────────────────
# Generic checks for patterns that, at low replication, make site or sample
# differences look like biological effects. All report by default and change
# no result; only safeguards.prevalence.apply_filter changes what is tested.
SG_CONFIG      = config.get("safeguards", {})
SG_ENABLED     = SG_CONFIG.get("enabled", True)
SG_LC          = SG_CONFIG.get("library_complexity", {})
SG_PREV        = SG_CONFIG.get("prevalence", {})
SG_PREV_MIN    = SG_PREV.get("min_fraction", 0.5)
SG_PREV_APPLY  = SG_ENABLED and SG_PREV.get("apply_filter", True) and (ML_ENABLED or BIO_ENABLED)
SG_PREV_GROUP  = SG_PREV.get("group_col") or GROUP_COL
SG_PREV_RULE   = (f"--min_fraction {SG_PREV_MIN} --samplesheet {config['samplesheet']} "
                  f"--group_col {SG_PREV_GROUP} --min_in_group {SG_PREV.get('min_in_group', 3)}")
SG_SING        = SG_CONFIG.get("singular_fits", {})
SG_AO          = SG_CONFIG.get("assembly_origin", {})
safeguard_dir  = f"{output_dir}/safeguards"
PY_SG_LC       = f"{SCRIPTS_DIR}/safeguard_library_complexity.py"
PY_SG_PREV     = f"{SCRIPTS_DIR}/safeguard_prevalence.py"
R_SG_SING      = f"{SCRIPTS_DIR}/safeguard_singular_fits.R"
PY_SG_AO       = f"{SCRIPTS_DIR}/safeguard_assembly_origin.py"
PY_SG_SUMMARY  = f"{SCRIPTS_DIR}/safeguards_summary.py"
# The matrix whose genes feed DESeq2 / VST, used for detection counts.
SG_MATRIX      = TESTED_MATRIX
# Grouping used to summarise the origin of MaAsLin2 hits: its first random
# effect if that is a samplesheet column, otherwise group_col.
_ml_re = (ML_CONFIG.get("random_effects") or "").split()
SG_ML_GROUP    = _ml_re[0] if _ml_re and _ml_re[0] in samples_df.columns else GROUP_COL


def safeguard_jsons():
    if not SG_ENABLED:
        return []
    j = [f"{safeguard_dir}/library_complexity.json",
         f"{safeguard_dir}/assembly_origin_enrichment.json"]
    if ML_ENABLED:
        j += [f"{safeguard_dir}/maaslin2_hits_prevalence.json",
              f"{safeguard_dir}/maaslin2_singular_fits.json"]
    if BIO_ENABLED:
        j += [f"{safeguard_dir}/ppcor_hits_prevalence.json"]
    return j


rule all:
    input:
        f"{multiqc_dir}/fastqc/multiqc_report.html",
        expand(f"{assembly_dir}/{{sra}}/final.contigs.fa", sra=SRAS),
        expand(f"{assembly_dir}/{{sra}}/orfs.fasta",       sra=SRAS),
        f"{catalog_dir}/all_longest_orfs_cds_rmdup_id.fasta",
        f"{assembly_qc_dir}/assembly_qc_summary.json",
        f"{assembly_qc_dir}/assembly_qc_report.txt",
        f"{assembly_qc_dir}/length_dist.pdf",
        f"{assembly_qc_dir}/gc_dist.pdf",
        f"{assembly_qc_dir}/assembly_qc_mqc.yaml",
        f"{assembly_qc_dir}/individual_assembly_stats.tsv",
        f"{kaiju_dir}/kaiju_gene_taxonomy.tsv",
        f"{kaiju_dir}/kaiju_summary.json",
        f"{kaiju_dir}/kaiju_mqc.yaml",
        f"{kaiju_dir}/taxonomy_barplot_{KAIJU_RANK}.pdf",
        expand(f"{kaiju_dir}/{{sra}}_kaiju_summary.tsv", sra=SRAS),
        f"{DEG_RESULTS}/transcript_abundance_quantification_table_filter_taxonomy.csv",
        f"{DEG_RESULTS}/samples_PCA.pdf",
        f"{DEG_RESULTS}/vst_normalised_counts.csv",
        f"{DEG_RESULTS}/deseq2_dispersion.pdf",
        f"{DEG_RESULTS}/all_contrasts_summary.csv",
        expand(f"{DEG_RESULTS}/{{contrast}}/differential_genes.csv",
               contrast=CONTRASTS),
        expand(f"{DEG_RESULTS}/{{contrast}}/differential_genes_volcano.pdf",
               contrast=CONTRASTS),
        expand(f"{DEG_RESULTS}/{{contrast}}/upregulated_genes_id.txt",
               contrast=CONTRASTS),
        expand(f"{DEG_RESULTS}/{{contrast}}/downregulated_genes_id.txt",
               contrast=CONTRASTS),
        f"{emapper_dir}/all_genes_emapper.emapper.annotations",
        f"{multiqc_dir}/final/multiqc_report.html",
        f"{downstream_dir}/gene_pcoa.pdf",
        f"{downstream_dir}/anosim_result.csv",
        f"{downstream_dir}/upset_all_DEGs.pdf",
        f"{downstream_dir}/upset_upregulated.pdf",
        f"{downstream_dir}/all_contrast_DEG_counts.pdf",
        f"{downstream_dir}/kaiju_community_barplot.pdf",
        expand(f"{downstream_dir}/per_contrast/{{contrast}}/cog.pdf",
               contrast=CONTRASTS),
        expand(f"{downstream_dir}/per_contrast/{{contrast}}/go_rich_bar.pdf",
               contrast=CONTRASTS),
        expand(f"{downstream_dir}/per_contrast/{{contrast}}/ko_rich_bar.pdf",
               contrast=CONTRASTS),
        expand(f"{downstream_dir}/per_contrast/{{contrast}}/DEG_up_heatmap.pdf",
               contrast=CONTRASTS),
        expand(f"{downstream_dir}/per_contrast/{{contrast}}/DEG_down_heatmap.pdf",
               contrast=CONTRASTS),
        *([f"{constrained_dir}/dbrda_anova_results.csv",
           f"{constrained_dir}/variance_explained.csv"] if CO_ENABLED else []),
        *([f"{resistance_dir}/resistance_annotation.tsv",
           f"{resistance_dir}/abundance_with_resistance.csv",
           f"{resistance_dir}/arg_abundance_by_aro.csv",
           f"{resistance_dir}/arg_abundance_by_family.csv",
           f"{resistance_dir}/mrg_abundance_by_compound.csv",
           f"{resistance_dir}/resistome_coverage.csv",
           f"{resistance_dir}/resistant_DEGs_annotated.tsv",
           f"{resistance_dir}/arg_expression_heatmap.pdf",
           f"{resistance_dir}/mrg_expression_heatmap.pdf"] if RES_ENABLED else []),
        *([f"{resistome_plot_dir}/resistome_ARG_barplot.pdf",
           f"{resistome_plot_dir}/resistome_MRG_barplot.pdf"] if RESPLOT_ENABLED else []),
        *([f"{coselection_dir}/coselection_heatmap.pdf"] if COSEL_ENABLED else []),
        *([f"{chemical_dir}/chemical_data_{CHEM_FRACTION}.csv",
           f"{chemical_ord_dir}/envfit_results.csv",
           f"{chemical_ord_dir}/chemical_pca.pdf"] if CHEM_ENABLED else []),
        # Element–resistance correlations need the resistance tables, so they
        # are requested only when both modules are on.
        *([f"{chemical_ord_dir}/full_correlation_matrix.csv",
           f"{chemical_ord_dir}/element_compound_correlations.csv"]
          if (CHEM_ENABLED and RES_ENABLED) else []),
        *([f"{bioindic_dir}/partial_correlations_significant.csv"] if BIO_ENABLED else []),
        *([f"{maaslin_dir}/maaslin2_significant.tsv"] if ML_ENABLED else []),
        *([f"{biovenn_dir}/high_confidence_bioindicators_summary.csv"] if BIOVENN_ENABLED else []),
           f"{output_dir}/PIPELINE_SUMMARY.md",
        *([f"{safeguard_dir}/SAFEGUARDS_SUMMARY.md"] if SG_ENABLED else []),


rule prefetch_sra2fastq:
    output:
        fastq1 = f"{fastq_dir}/{{sra}}_1.fastq.gz",
        fastq2 = f"{fastq_dir}/{{sra}}_2.fastq.gz"
    params:
        sra_id    = "{sra}",
        fastq_dir = fastq_dir
    resources:
        mem_mb  = 8000,
        runtime = 180
    threads: 4
    shell:
        """
        set -e
        mkdir -p {params.fastq_dir}
        SRA={params.sra_id}

        # This rule only runs when {params.fastq_dir}/{params.sra_id}_1/_2.fastq.gz
        # are missing. If the 'sra' value is not a run accession there is
        # nothing to download: stop with a clear message instead of trying.
        if ! echo "$SRA" | grep -Eq '^[SED]RR[0-9]{{6,}}$'; then
            echo "ERROR: FASTQ files for '$SRA' were not found:" >&2
            echo "         {output.fastq1}" >&2
            echo "         {output.fastq2}" >&2
            echo "       and '$SRA' is not an SRA/ENA/DDBJ run accession" \
                 "(SRR/ERR/DRR + digits), so they cannot be downloaded." >&2
            echo "       Put the files at those paths, or set the samplesheet" \
                 "'sra' column to the run accession." >&2
            exit 1
        fi

        SRA_LEN=${{#SRA}}

        if   [ $SRA_LEN -eq 9  ]; then ENA_URL="ftp://ftp.sra.ebi.ac.uk/vol1/fastq/${{SRA:0:6}}/${{SRA}}"
        elif [ $SRA_LEN -eq 10 ]; then DIR="0${{SRA: -2}}"  && ENA_URL="ftp://ftp.sra.ebi.ac.uk/vol1/fastq/${{SRA:0:6}}/${{DIR}}/${{SRA}}"
        elif [ $SRA_LEN -eq 11 ]; then DIR="${{SRA: -3}}"    && ENA_URL="ftp://ftp.sra.ebi.ac.uk/vol1/fastq/${{SRA:0:6}}/${{DIR}}/${{SRA}}"
        else                           DIR="00${{SRA: -1}}"  && ENA_URL="ftp://ftp.sra.ebi.ac.uk/vol1/fastq/${{SRA:0:6}}/${{DIR}}/${{SRA}}"
        fi

        echo "SRA: ${{SRA}} | ENA URL: ${{ENA_URL}}"

        if wget --tries=3 --retry-connrefused --waitretry=5 \
               -O {output.fastq1} "${{ENA_URL}}/${{SRA}}_1.fastq.gz" 2>/dev/null; then
            wget --tries=3 --retry-connrefused --waitretry=5 \
                 -O {output.fastq2} "${{ENA_URL}}/${{SRA}}_2.fastq.gz"
            echo "Downloaded ${{SRA}} from ENA."
        else
            echo "ENA failed — trying NCBI SRA Toolkit..."
            rm -f {output.fastq1} {output.fastq2}
            rm -rf {params.fastq_dir}/${{SRA}}
            rm -f {params.fastq_dir}/${{SRA}}_1.fastq \
                  {params.fastq_dir}/${{SRA}}_2.fastq

            # TLS verification is left at the SRA Toolkit default (on). The
            # resolver line is only added if it is not already there.
            mkdir -p ~/.ncbi
            RESOLVER='/repository/remote/main/SDL.2/resolver-cgi = "https://locate.ncbi.nlm.nih.gov/sdl/2/retrieve"'
            grep -qxF "$RESOLVER" ~/.ncbi/user-settings.mkfg 2>/dev/null || \
                echo "$RESOLVER" >> ~/.ncbi/user-settings.mkfg

            prefetch ${{SRA}} -O {params.fastq_dir}/ --max-size 50G || \
            prefetch ${{SRA}} -O {params.fastq_dir}/ --max-size 50G -t http

            fasterq-dump {params.fastq_dir}/${{SRA}}/${{SRA}}.sra \
                -O {params.fastq_dir}/ -e {threads} --split-files

            gzip -f {params.fastq_dir}/${{SRA}}_1.fastq
            gzip -f {params.fastq_dir}/${{SRA}}_2.fastq
            rm -rf {params.fastq_dir}/${{SRA}}/
            echo "Downloaded ${{SRA}} from NCBI SRA."
        fi
        """


rule QC_test:
    input:
        fastq1 = f"{fastq_dir}/{{sra}}_1.fastq.gz",
        fastq2 = f"{fastq_dir}/{{sra}}_2.fastq.gz"
    output:
        qc_dir_out = directory(f"{qc_dir}/{{sra}}_qc")
    params:
        max_duplication_pct = config.get("qc_warnings", {}).get("max_duplication_pct", 75)
    resources:
        mem_mb  = 4000,
        runtime = 60
    threads: 2
    shell:
        """
        mkdir -p {output.qc_dir_out}
        fastqc -t {threads} -o {output.qc_dir_out} --nogroup \
            {input.fastq1} {input.fastq2}

        # ── QC warning: sequence duplication (informational only; does
        # not affect the run). Per-sample rules see one sample at a time,
        # so this uses a fixed threshold rather than a cross-sample statistic
        # (the cross-sample check is safeguard S2). ──
        # FastQC's "Total Deduplicated Percentage" is the % of the library
        # remaining after removing duplicates — i.e. HIGH value = LOW
        # duplication. Duplication% = 100 - that value. Checked on both
        # read directions; whichever is worse gets reported.
        for r in 1 2; do
            ZIP=$(ls {output.qc_dir_out}/*_${{r}}_fastqc.zip 2>/dev/null | head -1)
            if [ -n "$ZIP" ]; then
                DEDUP=$(unzip -p "$ZIP" '*/fastqc_data.txt' 2>/dev/null \
                    | grep "Total Deduplicated Percentage" \
                    | awk -F'\t' '{{print $2}}')
                if [ -n "$DEDUP" ]; then
                    DUP=$(awk -v d="$DEDUP" 'BEGIN{{printf "%.1f", 100-d}}')
                    OVER=$(awk -v dup="$DUP" -v t="{params.max_duplication_pct}" \
                        'BEGIN{{print (dup>t)?1:0}}')
                    if [ "$OVER" -eq 1 ]; then
                        echo "QC_WARNING: {wildcards.sra} read${{r}} duplication ${{DUP}}% exceeds threshold {params.max_duplication_pct}% (FastQC) — may indicate low-input/degraded library"
                    fi
                fi
            fi
        done
        """


rule multiqc_fastqc:
    input:
        fastqc_dirs = expand(f"{qc_dir}/{{sra}}_qc", sra=SRAS)
    output:
        html = f"{multiqc_dir}/fastqc/multiqc_report.html",
        data = directory(f"{multiqc_dir}/fastqc/multiqc_report_data")
    params:
        outdir = f"{multiqc_dir}/fastqc",
        title  = config["multiqc"]["title_fastqc"]
    resources:
        mem_mb  = 8000,
        runtime = 30
    threads: 1
    shell:
        """
        mkdir -p {params.outdir}
        multiqc {qc_dir} \
            --outdir {params.outdir} \
            --title "{params.title}" \
            --filename multiqc_report \
            --module fastqc \
            --force --no-ansi \
        || echo "WARNING: MultiQC Run 1 completed with warnings"
        """


rule sortmerna_index:
    input:
        # Declared as an input so that replacing or updating the rRNA
        # database triggers a rebuild of the index.
        db = config["sortmerna"]["db"]
    output:
        done = touch(f"{smr_index_dir}/.index_done")
    params:
        smr_bin = config["sortmerna"]["bin"],
        smr_idx = config["sortmerna"]["idx_dir"],
        workdir = f"{smr_index_dir}/wd"
    resources:
        mem_mb  = 16000,
        runtime = 240
    threads: 16
    shell:
        """
        set -e
        mkdir -p {params.smr_idx} {params.workdir}
        rm -rf {params.workdir}/kvdb

        {params.smr_bin} \
            --ref     {input.db} \
            --idx-dir {params.smr_idx} \
            --workdir {params.workdir} \
            --task 5 \
            --threads {threads}

        echo "SortMeRNA index ready:"
        ls -la {params.smr_idx}
        """


rule QC_rmrRNA:
    input:
        fastq1    = f"{fastq_dir}/{{sra}}_1.fastq.gz",
        fastq2    = f"{fastq_dir}/{{sra}}_2.fastq.gz",
        qc_done   = f"{qc_dir}/{{sra}}_qc",
        smr_index = f"{smr_index_dir}/.index_done"
    output:
        qc_control   = directory(f"{reads_dir}/{{sra}}/trimmed"),
        rmrna_dir    = directory(f"{reads_dir}/{{sra}}/rmrRNA"),
        clean_fastq1 = CLEAN_FASTQ1,
        clean_fastq2 = CLEAN_FASTQ2,
        smr_log      = f"{reads_dir}/{{sra}}/rmrRNA/{{sra}}_sortmerna.log"
    log:
        # Trimmomatic's run summary (input pairs, surviving, dropped);
        # read by MultiQC's Trimmomatic module.
        trim = f"{reads_dir}/{{sra}}/{{sra}}_trimmomatic.log"
    params:
        adapter_path = config["adapter_path"],
        smr_bin = config["sortmerna"]["bin"],
        smr_db       = config["sortmerna"]["db"],
        smr_idx      = config["sortmerna"]["idx_dir"],
        phred        = config["phred"],
        quality      = config["quality_cutoff"],
        min_len      = config["min_len"],
        workdir      = lambda w: f"{reads_dir}/{w.sra}/smr_wd",
        max_rrna_pct = config.get("qc_warnings", {}).get("max_rrna_pct", 15)
    resources:
        mem_mb  = 64000,
        runtime = 1440
    threads: 14
    shell:
        """
        set -e
        mkdir -p {output.qc_control} {output.rmrna_dir}

        trimmomatic -Xmx8g PE -threads {threads} {params.phred} \
            {input.fastq1} {input.fastq2} \
            {output.qc_control}/{wildcards.sra}_clean_forward_paired.fastq.gz \
            {output.qc_control}/{wildcards.sra}_clean_forward_unpaired.fastq.gz \
            {output.qc_control}/{wildcards.sra}_clean_reverse_paired.fastq.gz \
            {output.qc_control}/{wildcards.sra}_clean_reverse_unpaired.fastq.gz \
            ILLUMINACLIP:{params.adapter_path}-PE-2.fa:2:30:10 \
            LEADING:5 TRAILING:5 \
            SLIDINGWINDOW:{params.quality} MINLEN:{params.min_len} \
            2> {log.trim} || {{ cat {log.trim} >&2; exit 1; }}
        grep -E "Input Read Pairs|Completed" {log.trim} || true

        rm -rf {params.workdir}
        mkdir -p {params.workdir}

        {params.smr_bin} \
            --ref     {params.smr_db} \
            --reads   {output.qc_control}/{wildcards.sra}_clean_forward_paired.fastq.gz \
            --reads   {output.qc_control}/{wildcards.sra}_clean_reverse_paired.fastq.gz \
            --workdir {params.workdir} \
            --idx-dir {params.smr_idx} \
            --index 0 \
            --aligned {params.workdir}/rRNA \
            --other   {params.workdir}/non_rRNA \
            --fastx --paired_in --out2 \
            --threads {threads}

        FWD=$(ls {params.workdir}/non_rRNA_fwd.* 2>/dev/null | head -1)
        REV=$(ls {params.workdir}/non_rRNA_rev.* 2>/dev/null | head -1)
        if [ -z "$FWD" ] || [ -z "$REV" ]; then
            echo "ERROR: SortMeRNA output not found in {params.workdir}" >&2
            ls -la {params.workdir} >&2
            exit 1
        fi
        case "$FWD" in *.gz) mv "$FWD" {output.clean_fastq1} ;;
                       *)    gzip -c "$FWD" > {output.clean_fastq1} ;; esac
        case "$REV" in *.gz) mv "$REV" {output.clean_fastq2} ;;
                       *)    gzip -c "$REV" > {output.clean_fastq2} ;; esac

        if [ -f {params.workdir}/rRNA.log ]; then
            cp {params.workdir}/rRNA.log {output.smr_log}
        else
            touch {output.smr_log}
        fi

        # ── QC warning: rRNA content (informational only; does not affect
        # the run) ── uses the rRNA% SortMeRNA reports ("Total reads passing
        # E-value threshold = N (X.XX)"). High residual rRNA usually points
        # to a low-input or degraded library.
        RRNA_PCT=$(grep -oP "passing E-value threshold\s*=\s*\d+\s*\(\K[0-9.]+" \
            {output.smr_log} 2>/dev/null | head -1)
        if [ -n "$RRNA_PCT" ]; then
            OVER=$(awk -v r="$RRNA_PCT" -v t="{params.max_rrna_pct}" \
                'BEGIN{{print (r>t)?1:0}}')
            if [ "$OVER" -eq 1 ]; then
                echo "QC_WARNING: {wildcards.sra} rRNA content ${{RRNA_PCT}}% exceeds threshold {params.max_rrna_pct}% (SortMeRNA) — may indicate low-input/degraded library"
            fi
        fi

        rm -rf {params.workdir}

        echo "rRNA removal complete for {wildcards.sra}"
        """


rule individual_assembly:
    input:
        fastq1 = CLEAN_FASTQ1,
        fastq2 = CLEAN_FASTQ2
    output:
        contigs = f"{assembly_dir}/{{sra}}/final.contigs.fa",
        orfs    = f"{assembly_dir}/{{sra}}/orfs.fasta",
        prots   = f"{assembly_dir}/{{sra}}/proteins.fasta"
    params:
        outdir = f"{assembly_dir}/{{sra}}"
    resources:
        mem_mb  = 100000,
        runtime = 720
    threads: 14
    shell:
        """
        set -e
        mkdir -p {params.outdir}
        rm -rf {params.outdir}/megahit_output

        echo "Running MEGAHIT assembly for sample {wildcards.sra}..."
        megahit \
            -1 {input.fastq1} \
            -2 {input.fastq2} \
            -o {params.outdir}/megahit_output \
            --min-contig-len 200 \
            --k-min 21 --k-max 141 --k-step 12 \
            -t {threads} --memory 100e9

        cp {params.outdir}/megahit_output/final.contigs.fa {output.contigs}

        echo "Predicting ORFs with Prodigal..."
        prodigal \
            -i {output.contigs} \
            -d {output.orfs} \
            -a {output.prots} \
            -p meta -q

        sed -i "s/^>/>{wildcards.sra}_/" {output.orfs}
        sed -i "s/^>/>{wildcards.sra}_/" {output.prots}

        echo "Assembly of {wildcards.sra} complete."
        echo "  Contigs : $(grep -c '>' {output.contigs})"
        echo "  ORFs    : $(grep -c '>' {output.orfs})"
        """


rule pool_gene_catalog:
    input:
        orfs = expand(f"{assembly_dir}/{{sra}}/orfs.fasta", sra=SRAS)
    output:
        merged    = f"{catalog_dir}/all_orfs_merged.fasta",
        catalog   = f"{catalog_dir}/all_longest_orfs_cds_rmdup_id.fasta",
        clusters  = f"{catalog_dir}/all_longest_orfs_cds_rmdup_id.fasta.clstr"
    params:
        outdir      = catalog_dir,
        num_samples = len(SRAS),
        min_len     = config.get("gene_catalog", {}).get("min_orf_len", 150)
    resources:
        mem_mb  = 64000,
        runtime = 480
    threads: 16
    shell:
        """
        set -e
        mkdir -p {params.outdir}

        echo "Pooling ORFs from {params.num_samples} samples (minimum length {params.min_len} bp)..."
        # Very short ORFs are mostly fragments at contig ends: they inflate the
        # catalogue, are rarely annotated, and split reads between near-copies.
        for f in {input.orfs}; do
            ALL=$(grep -c '>' "$f" || true)
            KEPT=$(seqkit seq -m {params.min_len} "$f" | grep -c '>' || true)
            echo "  $(basename $(dirname "$f")): $KEPT of $ALL ORFs kept (>= {params.min_len} bp)"
        done
        cat {input.orfs} | seqkit seq -m {params.min_len} > {output.merged}
        echo "  Total ORFs kept (with redundancy): $(grep -c '>' {output.merged})"

        echo "Removing redundancy with CD-HIT-EST (95% identity)..."
        cd-hit-est \
            -i {output.merged} \
            -o {output.catalog} \
            -c 0.95 -n 10 -M 32000 -T {threads}

        echo "Non-redundant gene catalog:"
        echo "  Unique genes: $(grep -c '>' {output.catalog})"
        """


rule assembly_qc:
    input:
        contigs            = f"{catalog_dir}/all_longest_orfs_cds_rmdup_id.fasta",
        individual_contigs = expand(
            f"{assembly_dir}/{{sra}}/final.contigs.fa", sra=SRAS
        )
    output:
        json_summary     = f"{assembly_qc_dir}/assembly_qc_summary.json",
        text_report      = f"{assembly_qc_dir}/assembly_qc_report.txt",
        mqc_yaml         = f"{assembly_qc_dir}/assembly_qc_mqc.yaml",
        seqkit_tsv       = f"{assembly_qc_dir}/seqkit_stats.tsv",
        length_plot      = f"{assembly_qc_dir}/length_dist.pdf",
        gc_plot          = f"{assembly_qc_dir}/gc_dist.pdf",
        metaquast_dir    = directory(f"{assembly_qc_dir}/metaquast"),
        individual_stats = f"{assembly_qc_dir}/individual_assembly_stats.tsv"
    params:
        output_dir   = assembly_qc_dir,
        assembly_dir = assembly_dir,
        sras         = " ".join(SRAS),
        references   = config["assembly_qc"]["references"],
        min_contig   = config["assembly_qc"]["min_contig"],
        warn_n50     = config["assembly_qc"]["warn_n50"],
        warn_total   = config["assembly_qc"]["warn_total_bp"],
        warn_contigs = config["assembly_qc"]["warn_contigs"],
    resources:
        mem_mb  = 32000,
        runtime = 240
    threads: 8
    shell:
        """
        set -e
        mkdir -p {params.output_dir}

        python {PY_ASSEMBLY_QC} \
            -i {input.contigs} \
            -o {params.output_dir} \
            -r "{params.references}" \
            -t {threads} \
            --min_contig    {params.min_contig} \
            --warn_n50      {params.warn_n50} \
            --warn_total_bp {params.warn_total} \
            --warn_contigs  {params.warn_contigs}

        echo "Generating per-sample assembly statistics..."
        seqkit stats -T -a \
            {params.assembly_dir}/*/final.contigs.fa \
            > {output.individual_stats}.raw

        awk -v assembly_dir="{params.assembly_dir}" 'BEGIN{{FS=OFS="\\t"}}
            NR==1 {{ $1="sample"; print; next }}
            {{
                n = split($1, parts, "/")
                $1 = parts[n-1]
                print
            }}' {output.individual_stats}.raw > {output.individual_stats}
        rm -f {output.individual_stats}.raw

        echo "Per-sample assembly stats:"
        cat {output.individual_stats}
        """


rule kaiju_catalog:
    input:
        orfs       = f"{catalog_dir}/all_longest_orfs_cds_rmdup_id.fasta",
        qc_summary = f"{assembly_qc_dir}/assembly_qc_summary.json"
    output:
        gene_tax   = f"{kaiju_dir}/kaiju_gene_taxonomy.tsv",
        contam_ids = f"{kaiju_dir}/contamination_ids.csv",
        summary    = f"{kaiju_dir}/kaiju_summary_{KAIJU_RANK}.tsv",
        json_out   = f"{kaiju_dir}/kaiju_summary.json",
        mqc_yaml   = f"{kaiju_dir}/kaiju_mqc.yaml",
        krona_in   = f"{kaiju_dir}/krona_input.txt",
        barplot    = f"{kaiju_dir}/taxonomy_barplot_{KAIJU_RANK}.pdf"
    params:
        output_dir   = kaiju_dir,
        kaiju_db     = config["kaiju"]["db"],
        nodes        = config["kaiju"]["nodes"],
        names        = config["kaiju"]["names"],
        taxon_filter = KAIJU_TAXON,
        rank         = KAIJU_RANK,
        top_n        = config["kaiju"]["top_n"],
    resources:
        mem_mb  = KAIJU_MEM_MB,
        runtime = 480
    threads: 24
    shell:
        """
        set -e
        mkdir -p {params.output_dir}
        python {PY_KAIJU} catalog \
            -i  {input.orfs} \
            -o  {params.output_dir} \
            -db {params.kaiju_db} \
            -n  {params.nodes} \
            -nm {params.names} \
            -t  {threads} \
            -f  {params.taxon_filter} \
            -r  {params.rank} \
            --top_n {params.top_n}
        """


rule kaiju_per_sample:
    input:
        fastq1 = CLEAN_FASTQ1,
        fastq2 = CLEAN_FASTQ2
    output:
        kaiju_out = f"{kaiju_dir}/{{sra}}_kaiju.out",
        summary   = f"{kaiju_dir}/{{sra}}_kaiju_summary.tsv"
    params:
        output_dir   = kaiju_dir,
        kaiju_db     = config["kaiju"]["db"],
        nodes        = config["kaiju"]["nodes"],
        names        = config["kaiju"]["names"],
        rank         = KAIJU_RANK,
    resources:
        mem_mb  = KAIJU_MEM_MB,
        runtime = 720
    threads: 14
    shell:
        """
        set -e
        mkdir -p {params.output_dir}
        python {PY_KAIJU} sample \
            -1  {input.fastq1} \
            -2  {input.fastq2} \
            -s  {wildcards.sra} \
            -o  {params.output_dir} \
            -db {params.kaiju_db} \
            -n  {params.nodes} \
            -nm {params.names} \
            -t  {threads} \
            -r  {params.rank}
        """


rule transcript_index:
    input:
        contigs    = f"{catalog_dir}/all_longest_orfs_cds_rmdup_id.fasta",
        qc_summary = f"{assembly_qc_dir}/assembly_qc_summary.json",
        kaiju_done = f"{kaiju_dir}/kaiju_summary.json"
    output:
        index = directory(f"{quant_dir}/catalog_index")
    resources:
        mem_mb  = 64000,
        runtime = 480
    threads: 16
    shell:
        """
        echo "Building Salmon index on pooled gene catalog..."
        salmon index -t {input.contigs} -i {output.index} -k 31
        echo "Salmon index built!"
        """


def salmon_libtype(sra):
    """Salmon library type for one sample: the samplesheet column 'libtype'
    when present and filled, else config salmon.libtype."""
    default = config.get("salmon", {}).get("libtype", "ISR")
    if "libtype" in samples_df.columns:
        v = samples_df.loc[samples_df["sra"] == sra, "libtype"]
        if len(v) and pd.notna(v.iloc[0]) and str(v.iloc[0]).strip():
            return str(v.iloc[0]).strip()
    return default


rule gene_expression_quant:
    input:
        fastq1 = CLEAN_FASTQ1,
        fastq2 = CLEAN_FASTQ2,
        index  = f"{quant_dir}/catalog_index"
    output:
        quant      = directory(f"{quant_dir}/{{sra}}_quant"),
        quant_file = f"{quant_dir}/{{sra}}_quant/quant.sf"
    params:
        libtype = lambda wc: salmon_libtype(wc.sra),
        min_salmon_mapped_pct = config.get("qc_warnings", {}).get("min_salmon_mapped_pct", 20)
    resources:
        mem_mb  = 64000,
        runtime = 720
    threads: 14
    shell:
        """
        echo "Quantifying {wildcards.sra}..."
        salmon quant \
            -i {input.index} -l {params.libtype} \
            -1 {input.fastq1} -2 {input.fastq2} \
            -o {output.quant} \
            --threads {threads} \
            --rangeFactorizationBins 4 \
            --seqBias --gcBias
        echo "Quantification complete for {wildcards.sra}!"

        # ── QC warning: mapping rate (informational only; does not affect
        # the run) ── a low mapping rate to the catalogue can indicate
        # contamination, a poorly assembled sample or a reference mismatch.
        MAPPED_PCT=$(grep -o '"percent_mapped"[: ]*[0-9.]*' \
            {output.quant}/aux_info/meta_info.json 2>/dev/null \
            | grep -o '[0-9.]*$')
        if [ -n "$MAPPED_PCT" ]; then
            UNDER=$(awk -v m="$MAPPED_PCT" -v t="{params.min_salmon_mapped_pct}" \
                'BEGIN{{print (m<t)?1:0}}')
            if [ "$UNDER" -eq 1 ]; then
                echo "QC_WARNING: {wildcards.sra} Salmon mapping rate ${{MAPPED_PCT}}% below threshold {params.min_salmon_mapped_pct}% — check for contamination or reference mismatch"
            fi
        fi
        """


# S2 helper — library-type check. Salmon's own compatible-fragment ratio in
# lib_format_counts.json is not reliable in every Salmon version (it can read
# 1.0 whatever the library type), so the declared type is compared with
# Salmon's auto-detection (-l A) on a read subsample instead. Takes about a
# minute per sample; report only (see safeguard S2).
SALMON_CFG    = config.get("salmon", {})
LIBTYPE_CHECK = SALMON_CFG.get("check_libtype", True)
probe_dir     = f"{safeguard_dir}/libtype_probe"

rule salmon_libtype_probe:
    input:
        fastq1 = CLEAN_FASTQ1,
        fastq2 = CLEAN_FASTQ2,
        index  = f"{quant_dir}/catalog_index"
    output:
        detected = f"{probe_dir}/{{sra}}.txt"
    params:
        n_reads = SALMON_CFG.get("probe_reads", 500000),
        workdir = lambda w: f"{probe_dir}/{w.sra}_tmp"
    resources:
        mem_mb  = 64000,
        runtime = 60
    threads: 8
    shell:
        """
        rm -rf {params.workdir} && mkdir -p {params.workdir}
        seqkit head -n {params.n_reads} {input.fastq1} -o {params.workdir}/r1.fq
        seqkit head -n {params.n_reads} {input.fastq2} -o {params.workdir}/r2.fq
        salmon quant -i {input.index} -l A \
            -1 {params.workdir}/r1.fq -2 {params.workdir}/r2.fq \
            -o {params.workdir}/salmon --threads {threads} \
            > {params.workdir}/salmon.log 2>&1
        python -c "import json,sys; print(json.load(open(sys.argv[1]))['expected_format'])" \
            {params.workdir}/salmon/lib_format_counts.json > {output.detected}
        rm -rf {params.workdir}
        """


rule filter_genes:
    input:
        quant_files = expand(
            f"{quant_dir}/{{sra}}_quant/quant.sf", sra=SRAS
        ),
        samplesheet = config["samplesheet"]
    output:
        raw_matrix      = f"{DEG_RESULTS}/transcript_abundance_quantification_table.csv",
        filtered_matrix = FILTER_MATRIX
    params:
        quant_dir  = quant_dir,
        output_dir = DEG_RESULTS,
        group_col = DESEQ_GROUP_COL
    resources:
        mem_mb  = 16000,
        runtime = 60
    threads: 2
    shell:
        """
        set -e
        mkdir -p {params.output_dir}

        echo "Step 1: Building TPM abundance matrix..."
        python {PY_DEG} \
            -i {params.quant_dir} \
            -s {input.samplesheet} \
            -o {params.output_dir} \
            --group_col {params.group_col} \
            --matrix_only

        echo "Step 2: Dual-mode filtering (TPM + counts)..."
        Rscript {R_FILTER} \
            -i {output.raw_matrix} \
            -q {params.quant_dir} \
            -s {input.samplesheet} \
            -o {output.filtered_matrix} \
            -g {params.group_col}

        echo "Genes after filtering: $(tail -n +2 {output.filtered_matrix} | wc -l)"
        """


# ncRNA screen of the filtered genes with an eggNOG-mapper hit: Infernal
# (structural Rfam families, ncrna_screen.families), ARAGORN (tRNA, tmRNA) and
# SortMeRNA (rRNA; the database and index of the read filter).
# Open reading frames predicted on abundant structural RNAs (RNase P, SRP,
# tmRNA, rRNA) can match unnamed orthologous groups; select_coding_genes
# leaves the genes with a hit out of the protein-evidence set.
rule ncrna_screen:
    input:
        reference   = f"{catalog_dir}/all_longest_orfs_cds_rmdup_id.fasta",
        annotations = f"{emapper_dir}/all_genes_emapper.emapper.annotations",
        models      = NCRNA_MODELS,
        smr_index   = (f"{smr_index_dir}/.index_done" if NCRNA_CONFIG.get("sortmerna", True) else [])
    output:
        hits    = NCRNA_HITS,
        summary = NCRNA_JSON
    params:
        out_dir   = NCRNA_DIR,
        families  = ",".join(NCRNA_FAMILIES),
        evalue    = NCRNA_CONFIG.get("evalue", 0.001),
        aragorn   = "" if NCRNA_CONFIG.get("aragorn", True) else "--no_aragorn",
        sortmerna = (f"--sortmerna_bin {config['sortmerna']['bin']} "
                     f"--sortmerna_db {config['sortmerna']['db']} "
                     f"--sortmerna_idx {config['sortmerna']['idx_dir']}"
                     if NCRNA_CONFIG.get("sortmerna", True) else "")
    resources:
        mem_mb  = 16000,
        runtime = 480
    threads: 16
    shell:
        """
        set -e
        mkdir -p {params.out_dir}
        {{ grep -v '^#' {input.annotations} || true; }} | cut -f1 | sed '/^$/d' \
            > {params.out_dir}/eggnog_hit_ids.txt
        seqkit grep -f {params.out_dir}/eggnog_hit_ids.txt {input.reference} \
            -o {params.out_dir}/eggnog_hit_genes.fasta
        python {PY_SCREEN_NCRNA} \
            --genes    {params.out_dir}/eggnog_hit_genes.fasta \
            --models   {input.models} \
            --families {params.families} \
            --evalue   {params.evalue} {params.aragorn} {params.sortmerna} \
            --threads  {threads} \
            --out_dir  {params.out_dir}
        """


# Genes that enter DESeq2 (deseq2.gene_set). "coding" keeps the filtered genes
# with protein-level evidence (an eggNOG-mapper hit and, with ncrna_screen
# enabled, no structural ncRNA match); "all" copies the filtered matrix, so
# the DAG is the same in both modes. The JSON reports the share of genes and
# counts with protein-level evidence, and what the screen removed, in either mode.
rule select_coding_genes:
    input:
        filtered_matrix = FILTER_MATRIX,
        annotations     = f"{emapper_dir}/all_genes_emapper.emapper.annotations",
        ncrna_hits      = (NCRNA_HITS if NCRNA_ENABLED else []),
        ncrna_json      = (NCRNA_JSON if NCRNA_ENABLED else []),
        quant_files     = expand(f"{quant_dir}/{{sra}}_quant/quant.sf", sra=SRAS),
        samplesheet     = config["samplesheet"]
    output:
        matrix  = TESTED_MATRIX,
        summary = GENE_SET_JSON
    params:
        gene_set = DESEQ_GENE_SET,
        ncrna    = (f"--ncrna_hits {NCRNA_HITS} --ncrna_json {NCRNA_JSON}" if NCRNA_ENABLED else "")
    resources:
        mem_mb  = 16000,
        runtime = 60
    threads: 1
    shell:
        """
        python {PY_SELECT_GENES} \
            --matrix      {input.filtered_matrix} \
            --annotations {input.annotations} {params.ncrna} \
            --samplesheet {input.samplesheet} \
            --quant_dir   {quant_dir} \
            --gene_set    {params.gene_set} \
            --out_matrix  {output.matrix} \
            --out_json    {output.summary}
        """


rule merge_taxonomy:
    input:
        filtered_matrix = TESTED_MATRIX,
        gene_taxonomy   = f"{kaiju_dir}/kaiju_gene_taxonomy.tsv"
    output:
        annotated_matrix = f"{DEG_RESULTS}/transcript_abundance_quantification_table_filter_taxonomy.csv",
        merge_summary    = f"{DEG_RESULTS}/taxonomy_merge_summary.json"
    params:
        output_dir = DEG_RESULTS
    resources:
        mem_mb  = 8000,
        runtime = 30
    threads: 1
    shell:
        """
        set -e
        echo "Merging Kaiju taxonomy into abundance matrix..."
        python {PY_MERGE_TAX} \
            -m {input.filtered_matrix} \
            -t {input.gene_taxonomy} \
            -o {params.output_dir}
        echo "Taxonomy merge complete!"
        """


rule DEG_analysis:
    input:
        filtered_matrix = TESTED_MATRIX,
        quant_files     = expand(
            f"{quant_dir}/{{sra}}_quant/quant.sf", sra=SRAS
        ),
        samplesheet = config["samplesheet"],
        reference   = f"{catalog_dir}/all_longest_orfs_cds_rmdup_id.fasta"
    output:
        pca_plot      = f"{DEG_RESULTS}/samples_PCA.pdf",
        vst_matrix    = f"{DEG_RESULTS}/vst_normalised_counts.csv",
        dispersion    = f"{DEG_RESULTS}/deseq2_dispersion.pdf",
        dds_rdata     = f"{DEG_RESULTS}/dds_object.RData",
        summary       = f"{DEG_RESULTS}/all_contrasts_summary.csv",
        contrast_csvs = expand(
            f"{DEG_RESULTS}/{{contrast}}/differential_genes.csv",
            contrast=CONTRASTS),
        contrast_all  = expand(
            f"{DEG_RESULTS}/{{contrast}}/deseq2_results_all.csv",
            contrast=CONTRASTS),
        contrast_volc = expand(
            f"{DEG_RESULTS}/{{contrast}}/differential_genes_volcano.pdf",
            contrast=CONTRASTS),
        contrast_up   = expand(
            f"{DEG_RESULTS}/{{contrast}}/upregulated_genes_id.txt",
            contrast=CONTRASTS),
        contrast_down = expand(
            f"{DEG_RESULTS}/{{contrast}}/downregulated_genes_id.txt",
            contrast=CONTRASTS),
        contrast_up_fasta = expand(
            f"{DEG_RESULTS}/{{contrast}}/upregulated_genes.fasta",
            contrast=CONTRASTS),
        contrast_down_fasta = expand(
            f"{DEG_RESULTS}/{{contrast}}/downregulated_genes.fasta",
            contrast=CONTRASTS)
    params:
        pvalue           = config["pvalue"],
        fold_change      = config["fold_change"],
        formula          = config["deseq2"]["formula"],
        ref_level        = DESEQ_REF_LEVEL,
        ref_level_filter = DESEQ2_CONFIG.get("ref_level_filter", ""),
        min_count        = config["deseq2"]["min_count"],
        sf_type          = config["deseq2"].get("sf_type", "poscounts"),
        indep_filter     = str(config["deseq2"].get("independent_filtering", True)).lower(),
        output_dir       = DEG_RESULTS,
        group_col        = DESEQ_GROUP_COL
    resources:
        mem_mb  = 32000,
        runtime = 360
    threads: 4
    shell:
        """
        set -e
        echo "Running DESeq2: {params.group_col} (ref: {params.ref_level})"
        echo "Formula: {params.formula}"

        Rscript {R_DESEQ2} \
            -q {quant_dir} \
            -i {input.filtered_matrix} \
            -s {input.samplesheet} \
            -o {params.output_dir} \
            --group_col   "{params.group_col}" \
            --formula     "{params.formula}" \
            -p {params.pvalue} \
            -f {params.fold_change} \
            --ref_level   "{params.ref_level}" \
            --ref_level_filter "{params.ref_level_filter}" \
            --min_count   {params.min_count} \
            --sf_type     {params.sf_type} \
            --independent_filtering {params.indep_filter}

        echo "DESeq2 multi-contrast analysis complete!"
        cat {params.output_dir}/all_contrasts_summary.csv

        echo "Extracting sequences per contrast..."
        for contrast_dir in {params.output_dir}/*/; do
            contrast=$(basename "$contrast_dir")
            echo "  Processing: $contrast"

            if [ -s "$contrast_dir/upregulated_genes_id.txt" ]; then
                seqkit grep -f "$contrast_dir/upregulated_genes_id.txt" \
                    {input.reference} \
                    -o "$contrast_dir/upregulated_genes_dna.fasta"
                seqkit translate --transl-table 11 --trim "$contrast_dir/upregulated_genes_dna.fasta" \
                    > "$contrast_dir/upregulated_genes.fasta"
            else
                touch "$contrast_dir/upregulated_genes_dna.fasta"
                touch "$contrast_dir/upregulated_genes.fasta"
            fi

            if [ -s "$contrast_dir/downregulated_genes_id.txt" ]; then
                seqkit grep -f "$contrast_dir/downregulated_genes_id.txt" \
                    {input.reference} \
                    -o "$contrast_dir/downregulated_genes_dna.fasta"
                seqkit translate --transl-table 11 --trim "$contrast_dir/downregulated_genes_dna.fasta" \
                    > "$contrast_dir/downregulated_genes.fasta"
            else
                touch "$contrast_dir/downregulated_genes_dna.fasta"
                touch "$contrast_dir/downregulated_genes.fasta"
            fi
        done

        echo "Sequence extraction complete!"
        """


rule emapper_all_genes:
    input:
        reference       = f"{catalog_dir}/all_longest_orfs_cds_rmdup_id.fasta",
        filtered_matrix = FILTER_MATRIX
    output:
        annotations = f"{emapper_dir}/all_genes_emapper.emapper.annotations"
    params:
        eggnog_db   = config["eggnog_db"],
        emapper_dir = emapper_dir
    resources:
        mem_mb  = 32000,
        runtime = 1440
    threads: 32
    shell:
        """
        set -e
        mkdir -p {params.emapper_dir}

        echo "Extracting filtered gene IDs..."
        tail -n +2 {input.filtered_matrix} | cut -d',' -f1 | tr -d '"' \
            > {params.emapper_dir}/filtered_gene_ids.txt

        echo "Extracting CDS sequences..."
        seqkit grep -f {params.emapper_dir}/filtered_gene_ids.txt \
            {input.reference} \
            -o {params.emapper_dir}/filtered_cds.fasta

        echo "Translating to protein..."
        # Bacterial/archaeal code (table 11), as for the resistance screen;
        # --trim drops the trailing stop codon.
        seqkit translate --transl-table 11 --trim {params.emapper_dir}/filtered_cds.fasta \
            > {params.emapper_dir}/filtered_proteins.fasta

        echo "Running eggNOG-mapper on ALL filtered genes..."
        emapper.py \
            -i {params.emapper_dir}/filtered_proteins.fasta \
            --output all_genes_emapper \
            --output_dir {params.emapper_dir} \
            --data_dir {params.eggnog_db} \
            -m diamond \
            --cpu {threads} \
            --override
        """


# MultiQC configuration: the multiqc: block of config.yaml (minus the two
# pipeline-only title keys) written out as a MultiQC config file, so that
# module_order, fn_clean_exts, ignore patterns, etc. actually take effect.
MULTIQC_CFG = {k: v for k, v in config.get("multiqc", {}).items()
               if k not in ("title_fastqc", "title_final")}


rule multiqc_config:
    output:
        yaml_cfg = f"{multiqc_dir}/multiqc_config.yaml"
    params:
        cfg = MULTIQC_CFG
    run:
        import yaml
        os.makedirs(os.path.dirname(output.yaml_cfg), exist_ok=True)
        with open(output.yaml_cfg, "w") as fh:
            yaml.safe_dump(dict(params.cfg), fh, sort_keys=False, allow_unicode=True)


rule multiqc_final:
    input:
        fastqc_dirs  = expand(f"{qc_dir}/{{sra}}_qc",            sra=SRAS),
        smr_logs     = expand(
            f"{reads_dir}/{{sra}}/rmrRNA/{{sra}}_sortmerna.log",  sra=SRAS
        ),
        kaiju_tables = expand(f"{kaiju_dir}/{{sra}}_kaiju_summary.tsv", sra=SRAS),
        quant_files  = expand(
            f"{quant_dir}/{{sra}}_quant/quant.sf",                sra=SRAS
        ),
        assembly_mqc = f"{assembly_qc_dir}/assembly_qc_mqc.yaml",
        kaiju_mqc    = f"{kaiju_dir}/kaiju_mqc.yaml",
        deg_done     = f"{DEG_RESULTS}/all_contrasts_summary.csv",
        emapper_all  = f"{emapper_dir}/all_genes_emapper.emapper.annotations",
        mqc_config   = f"{multiqc_dir}/multiqc_config.yaml",
        safeguard_lc = ([f"{qc_dir}/library_complexity_mqc.yaml"] if SG_ENABLED else []),
    output:
        html = f"{multiqc_dir}/final/multiqc_report.html",
        data = directory(f"{multiqc_dir}/final/multiqc_report_data")
    params:
        outdir = f"{multiqc_dir}/final",
        title  = config["multiqc"]["title_final"],
        # reads/ holds the SortMeRNA logs (and, once captured, Trimmomatic's);
        # kaiju/ holds the per-sample kaiju2table summaries and kaiju_mqc.yaml.
        search = f"{qc_dir} {quant_dir} {reads_dir} {kaiju_dir}"
    resources:
        mem_mb  = 16000,
        runtime = 60
    threads: 1
    shell:
        """
        mkdir -p {params.outdir}
        multiqc {params.search} \
            -c {input.mqc_config} \
            --outdir {params.outdir} \
            --title "{params.title}" \
            --filename multiqc_report \
            --force --no-ansi \
        || echo "WARNING: MultiQC Run 2 completed with warnings"
        echo "Full pipeline MultiQC report: {output.html}"
        """


rule downstream_analysis:
    input:
        matrix      = TESTED_MATRIX,
        emapper_all = f"{emapper_dir}/all_genes_emapper.emapper.annotations",
        kaiju_cats  = expand(
            f"{kaiju_dir}/{{sra}}_kaiju_summary.tsv", sra=SRAS
        ),
        multiqc     = f"{multiqc_dir}/final/multiqc_report.html"
    output:
        pcoa        = f"{downstream_dir}/gene_pcoa.pdf",
        anosim      = f"{downstream_dir}/anosim_result.csv",
        upset_all   = f"{downstream_dir}/upset_all_DEGs.pdf",
        upset_up    = f"{downstream_dir}/upset_upregulated.pdf",
        deg_counts  = f"{downstream_dir}/all_contrast_DEG_counts.pdf",
        kaiju_bar   = f"{downstream_dir}/kaiju_community_barplot.pdf",

        cog         = expand(
            f"{downstream_dir}/per_contrast/{{contrast}}/cog.pdf",
            contrast=CONTRASTS),
        heatmap_up   = expand(
            f"{downstream_dir}/per_contrast/{{contrast}}/DEG_up_heatmap.pdf",
            contrast=CONTRASTS),
        heatmap_down = expand(
            f"{downstream_dir}/per_contrast/{{contrast}}/DEG_down_heatmap.pdf",
            contrast=CONTRASTS),
        go_bar      = expand(
            f"{downstream_dir}/per_contrast/{{contrast}}/go_rich_bar.pdf",
            contrast=CONTRASTS),
        ko_bar      = expand(
            f"{downstream_dir}/per_contrast/{{contrast}}/ko_rich_bar.pdf",
            contrast=CONTRASTS)
    params:
        workdir      = lambda wildcards: os.path.abspath(downstream_dir),
        deg_dir      = lambda wildcards: os.path.abspath(DEG_RESULTS),
        matrix_name  = os.path.basename(TESTED_MATRIX),
        kaiju_dir    = lambda wildcards: os.path.abspath(kaiju_dir),
        emapper_dir  = lambda wildcards: os.path.abspath(emapper_dir),
        contrasts    = " ".join(CONTRASTS),
        taxon_filter = KAIJU_TAXON,
        samplesheet  = lambda wildcards: os.path.abspath(config["samplesheet"]),
        heatmap_min  = config.get("downstream_heatmap_min_sum", 50),
        top_n_kaiju  = config.get("downstream_top_n_kaiju", 15),
        cog_funclass = f"{BASE_DIR}/databases/cog_funclass.tab",
        group_col    = GROUP_COL
    resources:
        mem_mb  = 32000,
        runtime = 120
    threads: 4
    shell:
        """
        set -e
        mkdir -p {params.workdir}

        python3 - <<PYEOF
import pandas as pd, sys
df = pd.read_csv("{params.samplesheet}")
gcol = "{params.group_col}"
if "sample" not in df.columns or gcol not in df.columns:
    sys.exit(f"ERROR: samplesheet must have 'sample' and '{{gcol}}' columns")
out = df.rename(columns={{gcol: "group"}})[["sample", "group"]]
out.to_csv("{params.workdir}/sample_group.csv", index=False)
print(f"sample_group.csv written: {{len(out)}} samples, "
      f"{{out['group'].nunique()}} groups (from column '{{gcol}}')")
PYEOF

        Rscript {R_DOWNSTREAM} \
            --workdir      {params.workdir} \
            --deg_dir      {params.deg_dir} \
            --matrix       {params.matrix_name} \
            --kaiju_dir    {params.kaiju_dir} \
            --emapper_dir  {params.emapper_dir} \
            --contrasts    "{params.contrasts}" \
            --taxon_filter {params.taxon_filter} \
            --heatmap_min_sum {params.heatmap_min} \
            --top_n_kaiju  {params.top_n_kaiju} \
            --cog_funclass {params.cog_funclass} \
            --samplesheet  {params.samplesheet}

        echo "Downstream analysis complete: {params.workdir}"
        """


rule constrained_ordination:
    input:
        vst         = f"{DEG_RESULTS}/vst_normalised_counts.csv",
        samplesheet = config["samplesheet"]
    output:
        summary = f"{constrained_dir}/dbrda_anova_results.csv",
        varexp  = f"{constrained_dir}/variance_explained.csv"
    params:
        workdir     = lambda wildcards: os.path.abspath(constrained_dir),
        vst         = lambda wildcards: os.path.abspath(f"{DEG_RESULTS}/vst_normalised_counts.csv"),
        samplesheet = lambda wildcards: os.path.abspath(config["samplesheet"]),
        variables   = " ".join(CO_VARIABLES),
        distance    = CO_DISTANCE,
        conditioned = " ".join(CO_CONDITIONED),
        permutations = CO_PERMUTATIONS
    resources:
        mem_mb  = 16000,
        runtime = 60
    threads: 2
    shell:
        """
        set -e
        mkdir -p {params.workdir}
        Rscript {R_CONSTRAINED} \
            --vst          {params.vst} \
            --samplesheet  {params.samplesheet} \
            --workdir      {params.workdir} \
            --variables    "{params.variables}" \
            --distance     {params.distance} \
            --conditioned  "{params.conditioned}" \
            --permutations {params.permutations}
        echo "Constrained ordination complete: {params.workdir}"
        """

rule catalog_proteins:
    input:
        catalog = f"{catalog_dir}/all_longest_orfs_cds_rmdup_id.fasta"
    output:
        faa = f"{resistance_dir}/catalog_proteins.faa"
    resources:
        mem_mb = 8000, runtime = 60
    threads: 4
    shell:
        """
        set -e
        mkdir -p {resistance_dir}
        seqkit translate --transl-table 11 --trim {input.catalog} > {output.faa}
        echo "Translated proteins: $(grep -c '>' {output.faa})"
        """


rule rgi_card:
    input:
        faa = f"{resistance_dir}/catalog_proteins.faa"
    output:
        rgi_txt = f"{resistance_dir}/card_rgi.txt",
        parsed  = f"{resistance_dir}/card_annotations.tsv",
        other   = f"{resistance_dir}/card_annotations_other_models.tsv"
    params:
        card_json   = RES_CONFIG.get("card_json"),
        outbase     = "card_rgi",
        keep        = RES_CONFIG.get("rgi_keep", "Perfect,Strict"),
        models      = RES_CONFIG.get("rgi_models", "protein homolog model"),
        min_pident  = RES_CONFIG.get("rgi_min_pident", 0),
        rgi_bin      = RGI_BIN_CFG,
        rgi_env_name = RGI_ENV_NAME
    resources:
        mem_mb = 32000, runtime = 240
    threads: 32
    shell:
        """
        set -e
        RGI="{params.rgi_bin}"
        if [ -z "$RGI" ]; then
            if ! command -v conda >/dev/null 2>&1; then
                echo "ERROR: resistance is enabled but conda is not on PATH, so the" \
                     "'{params.rgi_env_name}' environment cannot be located." \
                     "Activate conda, or set resistance.rgi_bin in config.yaml." >&2
                exit 1
            fi
            PREFIX=$(conda info --envs --json | python -c 'import json, os, sys
name = sys.argv[1]
hits = [p for p in json.load(sys.stdin)["envs"] if os.path.basename(p) == name]
print(hits[0] if hits else "")' "{params.rgi_env_name}")
            if [ -z "$PREFIX" ]; then
                echo "ERROR: conda environment '{params.rgi_env_name}' not found." \
                     "Create it with: conda env create -f installation/environment-rgi.yml" >&2
                exit 1
            fi
            RGI="$PREFIX/bin/rgi"
        fi
        if [ ! -x "$RGI" ]; then
            echo "ERROR: RGI executable not found at $RGI" >&2
            exit 1
        fi
        export PATH="$(dirname "$RGI"):$PATH"

        cd {resistance_dir}
        "$RGI" load --card_json {params.card_json} --local
        "$RGI" main \
            --input_sequence catalog_proteins.faa \
            --output_file {params.outbase} \
            --input_type protein \
            --alignment_tool DIAMOND \
            -n {threads} \
            --local --clean
        python {PY_PARSE_CARD} \
            --rgi {params.outbase}.txt \
            --keep "{params.keep}" \
            --models "{params.models}" \
            --min_pident {params.min_pident} \
            --out card_annotations.tsv \
            --out_other card_annotations_other_models.tsv
        """


rule bacmet_search:
    input:
        faa = f"{resistance_dir}/catalog_proteins.faa"
    output:
        dmnd   = temp(f"{resistance_dir}/bacmet_exp.dmnd"),
        hits   = f"{resistance_dir}/bacmet_hits.tsv",
        parsed = f"{resistance_dir}/bacmet_annotations.tsv"
    params:
        bacmet_fasta = RES_CONFIG.get("bacmet_exp"),
        bacmet_map   = RES_CONFIG.get("bacmet_map"),
        pid          = RES_CONFIG.get("min_pid", 80),
        qcov         = RES_CONFIG.get("min_qcov", 80),
        evalue       = RES_CONFIG.get("evalue", "1e-10")
    resources:
        mem_mb = 32000, runtime = 120
    threads: 32
    shell:
        """
        set -e
        mkdir -p {resistance_dir}
        diamond makedb --in {params.bacmet_fasta} --db {output.dmnd}
        diamond blastp \
            --query {input.faa} \
            --db {output.dmnd} \
            --outfmt 6 qseqid sseqid pident length qcovhsp evalue bitscore \
            --id {params.pid} \
            --query-cover {params.qcov} \
            --evalue {params.evalue} \
            --max-target-seqs 1 \
            --threads {threads} \
            --out {output.hits}
        python {PY_PARSE_BACMET} \
            --hits {output.hits} \
            --mapping {params.bacmet_map} \
            --out {output.parsed}
        """


rule merge_resistance:
    input:
        card     = f"{resistance_dir}/card_annotations.tsv",
        bacmet   = f"{resistance_dir}/bacmet_annotations.tsv",
        matrix   = f"{DEG_RESULTS}/transcript_abundance_quantification_table.csv",
        taxonomy = f"{kaiju_dir}/kaiju_gene_taxonomy.tsv",
        emapper  = f"{emapper_dir}/all_genes_emapper.emapper.annotations"
    output:
        annotation  = f"{resistance_dir}/resistance_annotation.tsv",
        ann_matrix  = f"{resistance_dir}/abundance_with_resistance.csv",
        by_aro      = f"{resistance_dir}/arg_abundance_by_aro.csv",
        by_family   = f"{resistance_dir}/arg_abundance_by_family.csv",
        by_compound = f"{resistance_dir}/mrg_abundance_by_compound.csv"
    resources:
        mem_mb = 16000, runtime = 30
    threads: 2
    shell:
        """
        set -e
        python {PY_MERGE_RES} \
            --matrix    {input.matrix} \
            --card      {input.card} \
            --bacmet    {input.bacmet} \
            --taxonomy  {input.taxonomy} \
            --emapper   {input.emapper} \
            --out_annotation {output.annotation} \
            --out_matrix     {output.ann_matrix} \
            --out_by_aro     {output.by_aro} \
            --out_by_family  {output.by_family} \
            --out_by_compound {output.by_compound}
        """


# How much of each annotated resistance category is actually expressed,
# using the same detection floor as the resistance–chemistry correlations.
rule resistome_coverage:
    input:
        ann_matrix  = f"{resistance_dir}/abundance_with_resistance.csv",
        samplesheet = config["samplesheet"]
    output:
        csv = f"{resistance_dir}/resistome_coverage.csv"
    params:
        min_det = RES_CONFIG.get("min_detected_samples", 4)
    resources:
        mem_mb = 8000, runtime = 15
    threads: 1
    shell:
        """
        python {PY_RES_COVERAGE} \
            --abundance_with_resistance {input.ann_matrix} \
            --samplesheet {input.samplesheet} \
            --min_detected_samples {params.min_det} \
            --out_csv {output.csv}
        """


rule resistance_deg_report:
    input:
        annotation  = f"{resistance_dir}/resistance_annotation.tsv",
        by_aro      = f"{resistance_dir}/arg_abundance_by_aro.csv",
        by_compound = f"{resistance_dir}/mrg_abundance_by_compound.csv",
        deg         = expand(f"{DEG_RESULTS}/{{contrast}}/differential_genes.csv",
                             contrast=CONTRASTS),
        samplesheet = config["samplesheet"]
    output:
        table       = f"{resistance_dir}/resistant_DEGs_annotated.tsv",
        arg_heatmap = f"{resistance_dir}/arg_expression_heatmap.pdf",
        mrg_heatmap = f"{resistance_dir}/mrg_expression_heatmap.pdf"
    params:
        deg_dir   = lambda wildcards: os.path.abspath(DEG_RESULTS),
        contrasts = " ".join(CONTRASTS),
        group_col = DESEQ_GROUP_COL,
        top_n     = RES_CONFIG.get("heatmap_top_n", 50),
        padj      = config.get("pvalue", 0.05)
    resources:
        mem_mb = 8000, runtime = 30
    threads: 2
    shell:
        """
        set -e
        Rscript {R_RES_REPORT} \
            --annotation     {input.annotation} \
            --deg_dir        {params.deg_dir} \
            --contrasts      "{params.contrasts}" \
            --by_aro         {input.by_aro} \
            --by_compound    {input.by_compound} \
            --samplesheet    {input.samplesheet} \
            --group_col      {params.group_col} \
            --out_table      {output.table} \
            --out_arg_heatmap {output.arg_heatmap} \
            --out_mrg_heatmap {output.mrg_heatmap} \
            --top_n          {params.top_n} \
            --padj           {params.padj}
        """


# =============================================================================
# Rule — Resistome summary plots (top ARG/MRG families, faceted by group_col)
# =============================================================================
rule resistome_summary_plots:
    input:
        abundance_with_resistance = f"{resistance_dir}/abundance_with_resistance.csv",
        samplesheet = config["samplesheet"]
    output:
        arg_barplot = f"{resistome_plot_dir}/resistome_ARG_barplot.pdf",
        mrg_barplot = f"{resistome_plot_dir}/resistome_MRG_barplot.pdf"
    params:
        out_dir   = lambda w: os.path.abspath(resistome_plot_dir),
        top_n     = RESPLOT_TOP_N,
        group_col = GROUP_COL
    resources:
        mem_mb = 8000, runtime = 30
    threads: 2
    shell:
        """
        set -e
        Rscript {R_RESISTOME_PLOTS} \
            --abundance_with_resistance {input.abundance_with_resistance} \
            --samplesheet {input.samplesheet} \
            --group_col   {params.group_col} \
            --top_n       {params.top_n} \
            --out_dir     {params.out_dir}
        """


# =============================================================================
# Rule — Co-selection heatmap (top ARG/MRG families vs. chemical elements)
# =============================================================================
rule coselection_heatmap:
    input:
        full_corr     = f"{chemical_ord_dir}/full_correlation_matrix.csv",
        envfit        = f"{chemical_ord_dir}/envfit_results.csv",
        arg_abundance = f"{resistance_dir}/arg_abundance_by_aro.csv",
        mrg_abundance = f"{resistance_dir}/mrg_abundance_by_compound.csv"
    output:
        heatmap = f"{coselection_dir}/coselection_heatmap.pdf",
        data    = f"{coselection_dir}/coselection_heatmap_data.csv"
    params:
        out_dir       = lambda w: os.path.abspath(coselection_dir),
        top_n         = COSEL_TOP_N,
        envfit_alpha  = COSEL_ENVFIT_ALPHA,
        corr_alpha    = COSEL_CORR_ALPHA,
        selection     = COSEL_CONFIG.get("element_selection", "all"),
        annotate_on   = COSEL_CONFIG.get("annotate_on", "padj")
    resources:
        mem_mb = 8000, runtime = 30
    threads: 2
    shell:
        """
        set -e
        Rscript {R_COSELECTION} \
            --full_corr      {input.full_corr} \
            --envfit         {input.envfit} \
            --arg_abundance  {input.arg_abundance} \
            --mrg_abundance  {input.mrg_abundance} \
            --top_n          {params.top_n} \
            --envfit_alpha   {params.envfit_alpha} \
            --corr_alpha     {params.corr_alpha} \
            --element_selection {params.selection} \
            --annotate_on    {params.annotate_on} \
            --out_dir        {params.out_dir}
        """

rule parse_chemical_data:
    input:
        xlsx        = CHEM_CONFIG.get("xlsx_file"),
        samplesheet = config["samplesheet"]
    output:
        fraction_files = expand(f"{chemical_dir}/chemical_data_{{fraction}}.csv",
                                fraction=CHEM_FRACTION_NAMES),
        combined = f"{chemical_dir}/chemical_data_combined.csv",
        report   = f"{chemical_dir}/sample_matching_report.txt"
    params:
        sheet     = CHEM_CONFIG.get("sheet") or "",
        rename    = CHEM_CONFIG.get("rename_map") or "",
        fractions = CHEM_FRACTIONS_RAW
    resources:
        mem_mb = 4000, runtime = 15
    threads: 1
    shell:
        """
        set -e
        mkdir -p {chemical_dir}
        python {PY_PARSE_CHEM} \
            --xlsx        {input.xlsx} \
            --sheet       "{params.sheet}" \
            --samplesheet {input.samplesheet} \
            --rename      "{params.rename}" \
            --fractions   "{params.fractions}" \
            --out_dir     {chemical_dir}
        """


rule chemical_ordination:
    input:
        vst      = f"{DEG_RESULTS}/vst_normalised_counts.csv",
        chemical = f"{chemical_dir}/chemical_data_{CHEM_FRACTION}.csv"
    output:
        envfit_csv = f"{chemical_ord_dir}/envfit_results.csv",
        biplot     = f"{chemical_ord_dir}/envfit_biplot.pdf",
        chem_pca   = f"{chemical_ord_dir}/chemical_pca.pdf",
        loadings   = f"{chemical_ord_dir}/chemical_pca_loadings.csv"
    params:
        workdir  = lambda wildcards: os.path.abspath(chemical_ord_dir),
        vst      = lambda wildcards: os.path.abspath(f"{DEG_RESULTS}/vst_normalised_counts.csv"),
        chemical = lambda wildcards: os.path.abspath(f"{chemical_dir}/chemical_data_{CHEM_FRACTION}.csv"),
        fraction = CHEM_FRACTION,
        perms    = CHEM_CONFIG.get("envfit_permutations", 999),
        distance = CO_DISTANCE
    resources:
        mem_mb = 8000, runtime = 30
    threads: 2
    shell:
        """
        set -e
        Rscript {R_CHEM_ORD} \
            --vst            {params.vst} \
            --chemical       {params.chemical} \
            --workdir        {params.workdir} \
            --fraction_label {params.fraction} \
            --permutations   {params.perms} \
            --distance       {params.distance}
        """


rule resistance_chemical_correlation:
    input:
        by_aro      = f"{resistance_dir}/arg_abundance_by_aro.csv",
        by_compound = f"{resistance_dir}/mrg_abundance_by_compound.csv",
        chemical    = f"{chemical_dir}/chemical_data_{CHEM_FRACTION}.csv"
    output:
        direct = f"{chemical_ord_dir}/element_compound_correlations.csv",
        full   = f"{chemical_ord_dir}/full_correlation_matrix.csv",
        heat   = f"{chemical_ord_dir}/correlation_heatmap.pdf"
    params:
        out_dir  = lambda wildcards: os.path.abspath(chemical_ord_dir),
        chemical = lambda wildcards: os.path.abspath(f"{chemical_dir}/chemical_data_{CHEM_FRACTION}.csv"),
        fraction = CHEM_FRACTION,
        method   = CHEM_CONFIG.get("correlation_method", "spearman"),
        min_det  = RES_CONFIG.get("min_detected_samples", 4)
    resources:
        mem_mb = 8000, runtime = 30
    threads: 2
    shell:
        """
        set -e
        Rscript {R_CHEM_RES_CORR} \
            --by_aro         {input.by_aro} \
            --by_compound    {input.by_compound} \
            --chemical       {params.chemical} \
            --fraction_label {params.fraction} \
            --method         {params.method} \
            --min_detected_samples {params.min_det} \
            --out_dir        {params.out_dir}
        """


rule partial_correlation:
    input:
        vst         = f"{DEG_RESULTS}/vst_normalised_counts.csv",
        chemical    = f"{chemical_dir}/chemical_data_{BIO_FRACTION}.csv",
        samplesheet = config["samplesheet"],
        prevalent   = ([f"{safeguard_dir}/prevalent_genes.txt"] if SG_PREV_APPLY else [])
    output:
        sig = f"{bioindic_dir}/partial_correlations_significant.csv",
        all = f"{bioindic_dir}/partial_correlations_all.csv"
    params:
        out_dir    = lambda w: os.path.abspath(bioindic_dir),
        vst        = lambda w: os.path.abspath(f"{DEG_RESULTS}/vst_normalised_counts.csv"),
        chemical   = lambda w: os.path.abspath(f"{chemical_dir}/chemical_data_{BIO_FRACTION}.csv"),
        covariates = BIO_CONFIG.get("covariates") or "",
        transform  = BIO_CONFIG.get("transform", "log10_zscore"),
        top_genes  = BIO_CONFIG.get("top_var_genes", 2000),
        method     = BIO_CONFIG.get("method", "spearman"),
        r_thr      = BIO_CONFIG.get("r_threshold", 0.6),
        padj_thr   = BIO_CONFIG.get("padj_threshold", 0.05),
        min_n      = BIO_CONFIG.get("min_samples", 10),
        prev_arg   = lambda w, input: (f"--prevalent_genes {os.path.abspath(input.prevalent[0])}"
                                       if input.prevalent else "")
    resources:
        mem_mb = 16000, runtime = 60
    threads: 4
    shell:
        """
        set -e
        Rscript {R_PARTIAL_CORR} \
            --vst {params.vst} --chemical {params.chemical} \
            --samplesheet {input.samplesheet} --out_dir {params.out_dir} \
            --covariates "{params.covariates}" --transform {params.transform} \
            --top_var_genes {params.top_genes} --method {params.method} \
            --r_threshold {params.r_thr} --padj_threshold {params.padj_thr} \
            --min_samples {params.min_n} {params.prev_arg}
        """


rule maaslin2:
    input:
        vst         = f"{DEG_RESULTS}/vst_normalised_counts.csv",
        chemical    = f"{chemical_dir}/chemical_data_{ML_FRACTION}.csv",
        samplesheet = config["samplesheet"],
        prevalent   = ([f"{safeguard_dir}/prevalent_genes.txt"] if SG_PREV_APPLY else [])
    output:
        sig = f"{maaslin_dir}/maaslin2_significant.tsv",
        all = f"{maaslin_dir}/maaslin2_all_elements.tsv",
        log = f"{maaslin_dir}/maaslin2_elements_tested.tsv"
    params:
        rbin      = ML_CONFIG.get("rscript_bin", "Rscript"),
        out_dir   = lambda w: os.path.abspath(maaslin_dir),
        vst       = lambda w: os.path.abspath(f"{DEG_RESULTS}/vst_normalised_counts.csv"),
        chemical  = lambda w: os.path.abspath(f"{chemical_dir}/chemical_data_{ML_FRACTION}.csv"),
        elements  = ML_CONFIG.get("elements", ""),
        random    = (ML_CONFIG.get("random_effects") or ""),
        fixcov    = ML_CONFIG.get("fixed_covariates", ""),
        transform = ML_CONFIG.get("transform", "log10_zscore"),
        topgenes  = ML_CONFIG.get("top_var_genes", 2000),
        maxsig    = ML_CONFIG.get("max_significance", 0.05),
        minsamp   = ML_CONFIG.get("min_samples", 10),
        minfrac   = ML_CONFIG.get("min_fraction", 0.7),
        combfdr   = str(ML_CONFIG.get("combine_fdr", True)).upper(),
        prev_arg  = lambda w, input: (f"--prevalent_genes {os.path.abspath(input.prevalent[0])}"
                                      if input.prevalent else "")
    resources:
        mem_mb = 32000, runtime = 180
    threads: 4
    shell:
        """
        set -e
        {params.rbin} {R_MAASLIN2} \
            --vst {params.vst} --chemical {params.chemical} \
            --samplesheet {input.samplesheet} --out_dir {params.out_dir} \
            --elements "{params.elements}" \
            --random_effects "{params.random}" \
            --fixed_covariates "{params.fixcov}" \
            --transform {params.transform} \
            --top_var_genes {params.topgenes} \
            --max_significance {params.maxsig} \
            --min_samples {params.minsamp} \
            --min_fraction {params.minfrac} \
            --combine_fdr {params.combfdr} \
            --cores {threads} \
            {params.prev_arg}
        """


# =============================================================================
# Rule — High-confidence bioindicators (MaAsLin2 ∩ ppcor per element)
# =============================================================================
rule bioindicator_venn:
    input:
        maaslin2     = f"{maaslin_dir}/maaslin2_significant.tsv",
        partial_corr = f"{bioindic_dir}/partial_correlations_significant.csv"
    output:
        summary = f"{biovenn_dir}/high_confidence_bioindicators_summary.csv"
    params:
        out_dir  = lambda w: os.path.abspath(biovenn_dir),
        elements = BIOVENN_ELEMENTS
    resources:
        mem_mb = 4000, runtime = 15
    threads: 1
    shell:
        """
        set -e
        Rscript {R_BIOVENN} \
            --maaslin2     {input.maaslin2} \
            --partial_corr {input.partial_corr} \
            --elements     "{params.elements}" \
            --out_dir      {params.out_dir}
        """

# =============================================================================
# Rule — Pipeline summary
# =============================================================================
# Consolidates key pipeline metrics (gene catalogue size, N50, mapping
# rate, DEG counts, Kaiju classification, dominant phyla, significant
# envfit elements, significant expression-concentration correlations)
# into one human-readable file. Every number is read from an existing
# pipeline output — this rule recomputes nothing, it only aggregates and presents.
rule pipeline_summary:
    input:
        f"{assembly_qc_dir}/assembly_qc_summary.json",
        GENE_SET_JSON,
        f"{kaiju_dir}/kaiju_summary.json",
        f"{DEG_RESULTS}/all_contrasts_summary.csv",
        f"{multiqc_dir}/final/multiqc_report.html",
        *([f"{chemical_ord_dir}/envfit_results.csv"] if CHEM_ENABLED else []),
        *([f"{bioindic_dir}/partial_correlations_significant.csv"] if BIO_ENABLED else []),
        *([f"{maaslin_dir}/maaslin2_significant.tsv"] if ML_ENABLED else []),
        *([f"{chemical_ord_dir}/element_compound_correlations.csv"]
          if (RES_ENABLED and CHEM_ENABLED) else [])
    output:
        summary = f"{output_dir}/PIPELINE_SUMMARY.md"
    params:
        results_dir = lambda w: os.path.abspath(output_dir),
        group_col   = GROUP_COL,
        gene_set_json = lambda w: os.path.abspath(GENE_SET_JSON)
    resources:
        mem_mb = 4000, runtime = 15
    threads: 1
    shell:
        """
        set -e
        python {PY_PIPELINE_SUMMARY} \
            --results_dir {params.results_dir} \
            --group_col   {params.group_col} \
            --gene_set_json {params.gene_set_json} \
            --out_file    {output.summary}
        """


# =============================================================================
# Safeguards (S1–S4) — see the safeguards: block in config.yaml
# =============================================================================
# S2 — low-complexity libraries: genes detected (among the tested genes,
# deseq2.gene_set), ORFs assembled and reads mapped per sample, relative to the
# run median. Also reports each sample's share of counts with protein evidence.
rule safeguard_library_complexity:
    input:
        samplesheet = config["samplesheet"],
        matrix      = SG_MATRIX,
        gene_set    = GENE_SET_JSON,
        orfs        = expand(f"{assembly_dir}/{{sra}}/orfs.fasta", sra=SRAS),
        quant       = expand(f"{quant_dir}/{{sra}}_quant/quant.sf", sra=SRAS),
        probes      = (expand(f"{probe_dir}/{{sra}}.txt", sra=SRAS) if LIBTYPE_CHECK else [])
    output:
        tsv  = f"{safeguard_dir}/library_complexity.tsv",
        json = f"{safeguard_dir}/library_complexity.json",
        mqc  = f"{qc_dir}/library_complexity_mqc.yaml"
    params:
        warn      = SG_LC.get("warn_fraction_of_median", 0.25),
        libtype   = config.get("salmon", {}).get("libtype", "ISR"),
        probe_arg = (f"--probe_dir {probe_dir}" if LIBTYPE_CHECK else ""),
        contrasts = " ".join(CONTRASTS)
    resources:
        mem_mb = 8000, runtime = 30
    threads: 1
    shell:
        """
        python {PY_SG_LC} \
            --samplesheet {input.samplesheet} --matrix {input.matrix} \
            --gene_set_json {input.gene_set} \
            --assembly_dir {assembly_dir} --quant_dir {quant_dir} \
            --warn_fraction {params.warn} \
            --default_libtype {params.libtype} {params.probe_arg} \
            --deseq_group_col {DESEQ_GROUP_COL} --contrasts "{params.contrasts}" \
            --out_tsv {output.tsv} --out_json {output.json} --out_mqc {output.mqc}
        """


# S1 — prevalence. Gene list used as the input filter when apply_filter
# is true (the default).
rule safeguard_prevalent_genes:
    input:
        matrix      = SG_MATRIX,
        samplesheet = config["samplesheet"]
    output:
        genes = f"{safeguard_dir}/prevalent_genes.txt"
    params:
        rule = SG_PREV_RULE
    resources:
        mem_mb = 8000, runtime = 15
    threads: 1
    shell:
        """
        python {PY_SG_PREV} genes --matrix {input.matrix} \
            {params.rule} --out {output.genes}
        """


# S1 — prevalence of the genes behind each method's significant hits.
SG_PREV_HITS = {
    "maaslin2": (f"{maaslin_dir}/maaslin2_significant.tsv", "feature", "MaAsLin2"),
    "ppcor":    (f"{bioindic_dir}/partial_correlations_significant.csv", "gene", "partial_correlation"),
}


rule safeguard_hit_prevalence:
    input:
        matrix = SG_MATRIX,
        hits   = lambda w: SG_PREV_HITS[w.method][0],
        samplesheet = config["samplesheet"]
    output:
        tsv  = f"{safeguard_dir}/{{method}}_hits_prevalence.tsv",
        json = f"{safeguard_dir}/{{method}}_hits_prevalence.json"
    wildcard_constraints:
        method = "maaslin2|ppcor"
    params:
        gene_col     = lambda w: SG_PREV_HITS[w.method][1],
        label        = lambda w: SG_PREV_HITS[w.method][2],
        rule         = SG_PREV_RULE,
        applied      = "--filter_applied" if SG_PREV_APPLY else ""
    resources:
        mem_mb = 8000, runtime = 15
    threads: 1
    shell:
        """
        python {PY_SG_PREV} annotate --matrix {input.matrix} --hits {input.hits} \
            --gene_col {params.gene_col} --label {params.label} \
            {params.rule} {params.applied} \
            --out_tsv {output.tsv} --out_json {output.json}
        """


# S3 — singular random-effect fits behind MaAsLin2 hits (refits every model).
rule safeguard_singular_fits:
    input:
        maaslin_all = f"{maaslin_dir}/maaslin2_all_elements.tsv",
        vst         = f"{DEG_RESULTS}/vst_normalised_counts.csv",
        chemical    = f"{chemical_dir}/chemical_data_{ML_FRACTION}.csv",
        samplesheet = config["samplesheet"]
    output:
        tsv  = f"{safeguard_dir}/maaslin2_singular_fits.tsv",
        json = f"{safeguard_dir}/maaslin2_singular_fits.json"
    params:
        rbin      = ML_CONFIG.get("rscript_bin", "Rscript"),
        random    = (ML_CONFIG.get("random_effects") or ""),
        fixcov    = ML_CONFIG.get("fixed_covariates", ""),
        transform = ML_CONFIG.get("transform", "log10_zscore"),
        alpha     = ML_CONFIG.get("max_significance", 0.05),
        ratio     = SG_SING.get("warn_ratio", 2.0),
        wb        = "--within_between" if SG_SING.get("within_between", False) else ""
    resources:
        mem_mb = 16000, runtime = 120
    threads: 8
    shell:
        """
        {params.rbin} {R_SG_SING} \
            --maaslin_all {input.maaslin_all} --vst {input.vst} \
            --chemical {input.chemical} --samplesheet {input.samplesheet} \
            --random_effects "{params.random}" --fixed_covariates "{params.fixcov}" \
            --transform {params.transform} --alpha {params.alpha} \
            --warn_ratio {params.ratio} {params.wb} --cores {threads} \
            --out_tsv {output.tsv} --out_json {output.json}
        """


# S4 — assembly-origin enrichment of DESeq2 and MaAsLin2 hit sets.
rule safeguard_assembly_origin:
    input:
        samplesheet = config["samplesheet"],
        degs        = expand(f"{DEG_RESULTS}/{{contrast}}/differential_genes.csv",
                             contrast=CONTRASTS),
        deg_all     = expand(f"{DEG_RESULTS}/{{contrast}}/deseq2_results_all.csv",
                             contrast=CONTRASTS),
        maaslin_all = ([f"{maaslin_dir}/maaslin2_all_elements.tsv"] if ML_ENABLED else []),
        matrix      = SG_MATRIX
    output:
        tsv  = f"{safeguard_dir}/assembly_origin_enrichment.tsv",
        json = f"{safeguard_dir}/assembly_origin_enrichment.json"
    params:
        contrasts   = " ".join(CONTRASTS),
        ml_arg      = lambda w, input: (f"--maaslin_all {input.maaslin_all[0]} "
                                        f"--maaslin_group_col {SG_ML_GROUP}"
                                        if input.maaslin_all else ""),
        alpha       = SG_AO.get("alpha", 0.05),
        min_or      = SG_AO.get("min_odds_ratio", 2.0),
        matched     = lambda w, input: (f"--matrix {input.matrix}"
                                        if SG_AO.get("matched_null", True) else "")
    resources:
        mem_mb = 8000, runtime = 30
    threads: 1
    shell:
        """
        python {PY_SG_AO} \
            --samplesheet {input.samplesheet} \
            --deg_dir {DEG_RESULTS} --contrasts "{params.contrasts}" \
            --deg_group_col {DESEQ_GROUP_COL} \
            {params.ml_arg} \
            --alpha {params.alpha} --min_odds_ratio {params.min_or} \
            {params.matched} \
            --out_tsv {output.tsv} --out_json {output.json}
        """


rule safeguards_summary:
    input:
        jsons = safeguard_jsons()
    output:
        md = f"{safeguard_dir}/SAFEGUARDS_SUMMARY.md"
    resources:
        mem_mb = 2000, runtime = 10
    threads: 1
    shell:
        """
        python {PY_SG_SUMMARY} --jsons {input.jsons} --out {output.md}
        """
