# ForHot test dataset

A small dataset to check that MeToReS runs end to end on your installation.
It holds six of the sixteen ForHot samples (Söllinger *et al.*, 2022,
*Sci Adv* 8:eabm3230; SRA BioProject PRJNA663238): the site warmed for more
than 50 years (LTW), gradients 1–3, ambient (AT) and warmed (ET). Each sample
is subsampled to 10,000,000 read pairs, 6.8 GB in all.

The reads are archived at Zenodo ([DOI]) with their MD5 sums. They were made
from the raw ENA reads (`examples/forhot/download_forhot.sh`) with
`make_test_subset.sh`: seqtk 1.4, seed 11, the same seed for both mates so
the pairs stay matched, and `gzip -n`, so the files can be re-created byte
for byte.

| File | What it is |
|---|---|
| `make_test_subset.sh` | Re-creates the test reads from the full ForHot reads, and checks that every pair is matched |
| `samplesheet_test.csv` | The six samples |
| `config_test.yaml` | The settings that differ from `config/config.yaml` and `examples/forhot/config_forhot.yaml` |

**Running it.** With the databases installed (see the main README):

```bash
# download the 12 test files from Zenodo into /path/to/test/fastq, or make them:
#   bash examples/forhot_test/make_test_subset.sh /path/to/forhot/fastq /path/to/test/fastq
# set fastq_dir in examples/forhot_test/config_test.yaml to /path/to/test/fastq
ulimit -n 65536
snakemake --cores 40 --keep-going --configfile config/config.yaml \
    examples/forhot/config_forhot.yaml examples/forhot_test/config_test.yaml
```

The run takes [ ] h on 40 cores and writes about [ ] GB to `results_forhot_test/`.

**What it shows.** Every stage runs with the default settings, including the
protein-evidence gene set (`deseq2.gene_set: "coding"`), the ncRNA screen, the
integration layer (db-RDA, envfit, MaAsLin2, partial correlation, Venn) and
the safeguards S1–S4. `config_test.yaml` changes only what one site and six
samples require: warming is the only grouping variable in the db-RDA and the
only covariate of the partial correlation, and MaAsLin2 tests variables
measured in six samples.

**What it does not show.** Anything biological. With three samples per group:

- the permutation tests (ANOSIM, db-RDA) cannot give P below 0.1, because six
  samples split into two groups of three in only ten distinct ways;
- MaAsLin2 runs only because `config_test.yaml` lowers `maaslin2.min_samples`
  to 6, and most of its fits are singular (S3);
- partial correlation runs, but no test enters the significant table: below
  `bioindicators.min_samples` (10) its P-values are unreliable, and the log
  says so;
- S4 flags both sets of differentially expressed genes: with per-sample
  assemblies, genes higher in warmed soil are mostly assembled from warmed
  samples.

**Expected values** (MeToReS v1.2.1): catalogue [ ] genes; [ ] genes pass the
expression filter, [ ] of them with protein-level evidence; DESeq2 tests [ ]
genes and reports [ ] as differentially expressed. Small differences between
installations are expected (assembly and DIAMOND are not bit-for-bit
reproducible across inputs; see `validation/README.md`).
