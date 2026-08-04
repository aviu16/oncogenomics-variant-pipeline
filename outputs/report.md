# OncoVariant analysis report

## Scope

- Study: `brca_tcga_pan_can_atlas_2018`
- Selected genes: TP53, PIK3CA, BRCA1, BRCA2, ESR1, ERBB2, PTEN, AKT1
- Study samples: 1084
- Normalized variant records: 932
- Samples with at least one selected-panel mutation: 684
- High-impact consequences in selected genes: 199

## Methods

The pipeline queried the public cBioPortal API separately for each Entrez gene,
cached the raw JSON responses, normalized nested mutation records, calculated
tumour variant allele fraction as `alt / (alt + ref)` when read counts were
available, and summarized selected-panel mutation burden, consequence classes,
recurrent protein changes, and gene-level VAF distributions. Gene-level median
VAF confidence intervals use 2,000 deterministic bootstrap resamples. Pairwise
gene associations use two-sided Fisher exact tests across all study samples with
Benjamini-Hochberg false-discovery-rate correction.

## Mutation counts by gene

| Gene | Variant records |
|---|---:|
| PIK3CA | 387 |
| TP53 | 353 |
| PTEN | 64 |
| ERBB2 | 33 |
| BRCA2 | 32 |
| AKT1 | 27 |
| BRCA1 | 27 |
| ESR1 | 9 |

## Consequence distribution

| Consequence | Records |
|---|---:|
| Missense_Mutation | 702 |
| Frame_Shift_Del | 78 |
| Nonsense_Mutation | 67 |
| Splice_Site | 33 |
| In_Frame_Del | 28 |
| Frame_Shift_Ins | 21 |
| Splice_Region | 2 |
| In_Frame_Ins | 1 |

## Recurrent protein changes

- PIK3CA H1047R: 129 records
- PIK3CA E545K: 65 records
- PIK3CA E542K: 43 records
- AKT1 E17K: 25 records
- TP53 R175H: 21 records
- PIK3CA N345K: 18 records
- PIK3CA H1047L: 13 records
- TP53 R273H: 13 records
- PIK3CA E726K: 10 records
- TP53 R196*: 8 records

## Pairwise gene associations

| Gene A | Gene B | Both | Odds ratio | P value | FDR q value | Direction |
|---|---|---:|---:|---:|---:|---|
| PIK3CA | TP53 | 81 | 0.54 | 2.69e-05 | 0.000752 | mutual-exclusion |
| BRCA1 | ESR1 | 3 | 23.11 | 0.00105 | 0.0121 | co-occurrence |
| BRCA2 | ESR1 | 3 | 21.33 | 0.0013 | 0.0121 | co-occurrence |
| AKT1 | PIK3CA | 2 | 0.20 | 0.00535 | 0.0375 | mutual-exclusion |
| BRCA2 | ERBB2 | 4 | 6.86 | 0.007 | 0.0392 | co-occurrence |
| ESR1 | PTEN | 3 | 9.90 | 0.00971 | 0.0453 | co-occurrence |
| BRCA1 | TP53 | 15 | 2.71 | 0.0114 | 0.0454 | co-occurrence |
| ERBB2 | ESR1 | 2 | 12.25 | 0.0236 | 0.0827 | co-occurrence |
| ESR1 | PIK3CA | 6 | 3.99 | 0.0342 | 0.107 | co-occurrence |
| AKT1 | TP53 | 4 | 0.40 | 0.0599 | 0.167 | mutual-exclusion |

## Interpretation limits

This is a selected-gene analysis, not whole-exome mutation burden. Counts may
include multiple variants per sample and should not be interpreted as clinical
prevalence. The project is for reproducible research-software demonstration and
does not provide medical advice.
