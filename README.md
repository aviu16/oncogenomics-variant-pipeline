# OncoVariant Pipeline

A dependency-light computational genomics project that retrieves public somatic
mutation data from the cBioPortal API, normalizes variant records, calculates
quality and recurrence metrics, and generates a reproducible research report.

The default analysis uses the TCGA Breast Invasive Carcinoma PanCancer Atlas
study and a focused panel of breast-cancer genes: `TP53`, `PIK3CA`, `BRCA1`,
`BRCA2`, `ESR1`, `ERBB2`, `PTEN`, and `AKT1`.

## What it demonstrates

- Reproducible ingestion from a real biomedical API with retries and local caching
- Normalization of nested genomic JSON into analysis-ready CSV
- Variant allele fraction calculation with missing-data handling
- Mutation burden, consequence, recurrence, and per-gene summaries
- Deterministic bootstrap confidence intervals for median allele fraction
- Machine-readable JSON, a Markdown research report, and standalone SVG figures
- Unit tests, a command-line interface, Docker packaging, and GitHub Actions CI

## Run

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -e .
oncovariant run --output-dir outputs
```

Or run without installing:

```bash
PYTHONPATH=src python -m oncogenomics run --output-dir outputs
```

Use `--refresh` to bypass the local API cache or provide a different study and
gene panel:

```bash
oncovariant run \
  --study-id brca_tcga_pan_can_atlas_2018 \
  --genes TP53:7157 PIK3CA:5290 BRCA1:672 BRCA2:675 \
  --output-dir outputs \
  --refresh
```

## Outputs

- `mutations.csv`: normalized variant-level records
- `summary.json`: analysis results for programmatic use
- `report.md`: methods, key findings, and interpretation notes
- `index.html`: responsive, dependency-free results dashboard
- `mutation_counts_by_gene.svg`: gene-level mutation counts
- `mutation_consequences.svg`: mutation consequence distribution
- `raw/`: cached API responses with request metadata

## Verified TCGA run

The checked pipeline run on August 3, 2026 analyzed 1,084 study samples and
normalized 932 mutation records across the eight-gene panel. It identified 199
high-impact consequences, calculated gene-level bootstrap confidence intervals
for median variant allele fraction, and tested all 28 gene pairs using
two-sided Fisher exact tests with Benjamini-Hochberg correction. The strongest
adjusted association in the selected panel was mutual exclusion between
`PIK3CA` and `TP53` (odds ratio 0.54; FDR q = 0.000752).

The most recurrent protein changes were `PIK3CA H1047R` (129 records),
`PIK3CA E545K` (65), `PIK3CA E542K` (43), `AKT1 E17K` (25), and
`TP53 R175H` (21). These counts describe records in this selected-gene analysis
and are not clinical prevalence estimates.

## Tests

```bash
PYTHONPATH=src python -m unittest discover -s tests -v
```

## Data and limitations

Data come from the public cBioPortal web API. The pipeline analyzes variants
returned for a selected gene panel, so counts are not whole-exome mutation
burden. Variant allele fractions are calculated only when tumour reference and
alternate read counts are present. Results are for research and portfolio use,
not clinical decision-making.
