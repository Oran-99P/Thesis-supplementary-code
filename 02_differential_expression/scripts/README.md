# DESeq2 scripts — centralized final versions

This directory holds the six final, authoritative DESeq2 scripts for the
Grumpy PCF and BSF differential-expression comparisons. They were selected
by reading every `.R` script previously scattered under `../PCF/` and
`../BSF/`, matching each script's actual output filenames against the
files that exist in the corresponding comparison result folders (e.g.
`../PCF/OE vs WT/`, `../BSF/M16 vs OE/`), and keeping only the version
whose output naming and logic is the one those result folders were
actually produced by. Superseded/duplicate copies (including
`DESeq2_WT_vs_Muts_Dec2025.R`, see below) were removed from `PCF/`/`BSF/`
after being backed up outside this git repository — they are **not**
reproduced here.

All six scripts were written for an R environment with `DESeq2`,
`ggplot2`, `ggrepel`, `dplyr`, and (for the two `*_OE_vs_WT.R` and the
`*_KO_vs_2913Cas9.R` scripts) `openxlsx` installed. Each script hardcodes
a Windows-style `base_dir` path from the original analysis machine
(`C:/Users/p8ora/OneDrive/.../Grumpy_WIS...`) — update `base_dir` (and, if
needed, the `counts_file`/`coldata_file` names) to a valid local path
before re-running any of them; nothing else needs to change.

## Scripts and comparisons

| Script | Life stage | Comparison(s) | Reference level |
|---|---|---|---|
| `DESeq2_PCF_OE_vs_WT.R` | PCF | OE vs WT | `WT` |
| `DESeq2_PCF_mutants_vs_WT.R` | PCF | OE_mut15, OE_mut16, OE_mut17 — each vs WT | `WT` |
| `DESeq2_PCF_KO_vs_2913Cas9.R` | PCF | Grumpy KO vs 2913_CAS9 control (coded as `KO` vs `WT`) | `WT` (= 2913_CAS9) |
| `DESeq2_BSF_OE_vs_WT.R` | BSF | OE vs WT | `WT` |
| `DESeq2_BSF_mutants_vs_WT.R` | BSF | OE_mut15, OE_mut16, OE_mut17 — each vs WT | `WT` |
| `DESeq2_BSF_mutants_vs_OE.R` | BSF | OE_mut15, OE_mut16, OE_mut17 — each vs OE | `OE` |

These six scripts collectively cover every comparison that has a result
folder under `../PCF/` and `../BSF/`:
- PCF: `OE vs WT`, `M15 vs WT`, `M16 vs WT`, `M17 vs WT`, `KO vs 2913Cas9`
  (5 result folders — the mutants script runs all three M15/M16/M17
  contrasts in one file).
- BSF: `OE vs WT`, `M15 vs WT`, `M16 vs WT`, `M17 vs WT`, `M15 vs OE`,
  `M16 vs OE`, `M17 vs OE` (7 result folders — the two mutants scripts
  each run all three M15/M16/M17 contrasts in one file).

No comparison exists without a script, and no script covers a comparison
that isn't reflected in an existing result folder.

### Per-script detail

**`DESeq2_PCF_OE_vs_WT.R`**
- Input: featureCounts matrix `Grumpy_Dec2025_UMI_OE_vs_PS_featureCounts.txt`
  (first 6 columns `Geneid,Chr,Start,End,Strand,Length`) + `colData_GRUMPY.txt`
  (columns `SampleID`, `Condition`, levels `OE`/`WT`).
- Design: `~ Condition`, reference releveled to `WT`.
- Low-count filter: keep genes with `rowSums(counts(dds)) >= 10`.
- Contrast: `results(dds, contrast = c("Condition", "OE", "WT"))`.
- Significance: `padj <= 0.05`; UP = `FC >= 1.5`, DOWN = `FC <= -1.5`
  (`FC` here is a *signed linear* fold-change: `sign(log2FC) * 2^|log2FC|`,
  not `|log2FC| >= log2(1.5)` — same convention in all six scripts).
- No replicate exclusions coded in the script itself.
- Outputs (into `DESeq2_Results_OE_vs_WT_Dec2025/` under `base_dir`):
  `PCA_OE_vs_WT_Dec2025.png`, `Dec2025_OE_vs_WT-results-with-normalized.csv`,
  `Dec2025_OE_vs_WT-results_UP.xlsx`, `Dec2025_OE_vs_WT-results_DOWN.xlsx`,
  `sessionInfo.txt`.
- Run: `Rscript DESeq2_PCF_OE_vs_WT.R`

**`DESeq2_PCF_mutants_vs_WT.R`**
- Runs three independent analyses (WT vs OE_mut15, WT vs OE_mut16, WT vs
  OE_mut17), each with its **own** counts/colData files and its own
  `base_dir` (`WT vs Mut15`, `WT vs Mut16`, `WT vs Mut17` folders).
- Inputs: `Grumpy_Dec2025_UMI_PS_vs_M15_featureCounts_noR3.txt` +
  `colData_mut15.txt`; `Grumpy_Dec2025_UMI_PS_vs_M16_featureCounts_noR1.txt`
  + `colData_mut16.txt`; `Grumpy_Dec2025_UMI_PS_vs_M17_featureCounts.txt` +
  `colData_mut17.txt`.
- **Replicate exclusions coded via the counts filename itself**: the
  mut15 comparison uses a `_noR3` counts file (replicate 3 excluded), the
  mut16 comparison uses a `_noR1` counts file (replicate 1 excluded), and
  the mut17 comparison uses the full, unexcluded counts file. This is the
  key reason this script (not `DESeq2_WT_vs_Muts_Dec2025.R`, which used a
  single combined all-mutants counts file) was chosen as the final
  version — its output filenames (`PCA_WT_vs_OE_mut15/16/17.png`, etc.)
  are the ones actually present in `../PCF/M15 vs WT/`, `M16 vs WT/`,
  `M17 vs WT/`.
- Design: `~ Condition`, reference releveled to `WT` per sub-analysis.
- Low-count filter: `rowSums(counts(dds)) >= 10` (per sub-analysis).
- Contrast: `results(dds, contrast = c("Condition", mut_level, "WT"))`.
- Significance: same `padj <= 0.05`, `FC >= 1.5` / `FC <= -1.5` convention.
- Outputs per mutant (into `DESeq2_results_WT_vs_MutNN/` under each
  mutant's own `base_dir`): `PCA_WT_vs_OE_mutNN.png`,
  `OE_mutNN_vs_WT_results-with-normalized.csv`,
  `Results_OE_mutNN_vs_WT/OE_mutNN_vs_WT_{UP,DOWN}.csv` +
  `_summary.txt`, `sessionInfo_WT_vs_MutNN.txt`.
- Run: `Rscript DESeq2_PCF_mutants_vs_WT.R` (loops all three internally).

**`DESeq2_PCF_KO_vs_2913Cas9.R`**
- Input: `grumpy_counts_KO_vs_CAS9_v68.txt` + `colData_GRUMPY.txt`
  (`Condition` levels coded as `KO`/`WT` in the script; `WT` here
  represents the `2913_CAS9` control line).
- Includes extra sample-name cleanup not present in the other five
  scripts: strips `\r` and leading/trailing whitespace from count-matrix
  column names, colData row names, `SampleID`, and `Condition` values
  before aligning the two tables.
- Design: `~ Condition`, reference releveled to `WT` (2913_CAS9).
- Low-count filter: `rowSums(counts(dds)) >= 10`.
- Contrast: `results(dds, contrast = c("Condition", "KO", "WT"))`.
- Significance: same `padj <= 0.05`, `FC >= 1.5` / `FC <= -1.5` convention.
- No replicate exclusions coded in the script itself.
- Outputs (into `DESeq2_Results_KO_vs_Cas9_v68/`): `PCA_KO_vs_WT_Dec2025.png`,
  `Dec2025_KO_vs_WT-results-with-normalized.csv`,
  `Dec2025_KO_vs_WT-results_UP.xlsx`, `Dec2025_KO_vs_WT-results_DOWN.xlsx`,
  `sessionInfo.txt`. Note: the `../PCF/KO vs 2913Cas9/` result folder
  contains both a `BIU/` copy matching these filenames exactly and a
  `WIS/` copy with extra `_with_annotations` xlsx files — the annotation
  step is a downstream post-processing step not implemented in this
  script (no separate annotation `.R` script was found in `PCF/`/`BSF/`
  to include here).
- Run: `Rscript DESeq2_PCF_KO_vs_2913Cas9.R`

**`DESeq2_BSF_OE_vs_WT.R`**
- Input: `Grumpy_Feb26_UMI_PS_vs_OE_featureCounts.txt` + `colData_GRUMPY.txt`
  (`Condition` levels `OE`/`WT`).
- Design: `~ Condition`, reference releveled to `WT`.
- Low-count filter: `rowSums(counts(dds)) >= 10`.
- Contrast: `results(dds, contrast = c("Condition", "OE", "WT"))`.
- Significance: same `padj <= 0.05`, `FC >= 1.5` / `FC <= -1.5` convention.
- No replicate exclusions coded in the script itself.
- Outputs (into `DESeq2_Results_OE_vs_WT_Fev26/`): `PCA_OE_vs_WT_Feb26.png`,
  `Feb26_OE_vs_WT-results-with-normalized.csv`,
  `Feb26_OE_vs_WT-results_UP.xlsx`, `Feb26_OE_vs_WT-results_DOWN.xlsx`,
  `sessionInfo.txt`.
- Run: `Rscript DESeq2_BSF_OE_vs_WT.R`

**`DESeq2_BSF_mutants_vs_WT.R`**
- Runs three independent analyses (WT vs OE_mut15/16/17), each with its
  own counts/colData files and its own `base_dir`
  (`WT vs Mut15/16/17` folders).
- Inputs: `Grumpy_Feb26_UMI_PS_vs_M15_featureCounts.txt` + `colData_mut15.txt`;
  `..._M16_featureCounts.txt` + `colData_mut16.txt`;
  `..._M17_featureCounts.txt` + `colData_mut17.txt` — no `_noR*`-style
  filename exclusion for any of the three BSF mutant comparisons (unlike
  the PCF mutants script).
- Design: `~ Condition`, reference releveled to `WT` per sub-analysis.
- Low-count filter: `rowSums(counts(dds)) >= 10`.
- Contrast: `results(dds, contrast = c("Condition", mut_level, "WT"))`.
- Significance: same `padj <= 0.05`, `FC >= 1.5` / `FC <= -1.5` convention.
- Outputs per mutant (into `DESeq2_results_WT_vs_MutNN/`):
  `PCA_WT_vs_OE_mutNN.png`, `OE_mutNN_vs_WT_results-with-normalized.csv`,
  `Results_OE_mutNN_vs_WT/OE_mutNN_vs_WT_{UP,DOWN}.csv` + `_summary.txt`,
  `sessionInfo_WT_vs_MutNN.txt`.
- Run: `Rscript DESeq2_BSF_mutants_vs_WT.R`

**`DESeq2_BSF_mutants_vs_OE.R`**
- Runs three independent analyses (OE vs OE_mut15/16/17), each with its
  own counts/colData files and its own `base_dir`
  (`OE vs M15/16/17` folders).
- Inputs: `Grumpy_Feb26_UMI_OE_vs_M15_featureCounts.txt` +
  `colData_mut15_OE.txt`; `..._M16_featureCounts.txt` +
  `colData_mut16_OE.txt`; `..._M17_featureCounts.txt` +
  `colData_mut17_OE.txt`.
- Design: `~ Condition`, reference releveled to **`OE`** (not `WT` — this
  is the one script of the six where the reference level is the
  overexpression line rather than wild-type, since the comparison itself
  is mutant-vs-OE).
- Low-count filter: `rowSums(counts(dds)) >= 10`.
- Contrast: `results(dds, contrast = c("Condition", mut_level, "OE"))`.
- Significance: same `padj <= 0.05`, `FC >= 1.5` / `FC <= -1.5` convention.
- No replicate exclusions coded in the script itself.
- Outputs per mutant (into `DESeq2_results_OE_vs_MutNN/`):
  `PCA_OE_vs_OE_mutNN.png`, `OE_mutNN_vs_OE_results-with-normalized.csv`,
  `Results_OE_mutNN_vs_OE/OE_mutNN_vs_OE_{UP,DOWN}.csv` + `_summary.txt`,
  `sessionInfo_OE_vs_MutNN.txt`.
- Run: `Rscript DESeq2_BSF_mutants_vs_OE.R`

## Common conventions across all six scripts

- **Low-count filter**: `keep <- rowSums(counts(dds)) >= 10; dds <- dds[keep, ]`
  applied identically before `DESeq(dds)` in every script.
- **Significance thresholds**: `padj <= 0.05` for "significant"; within
  that, UP = `FC >= 1.5`, DOWN = `FC <= -1.5`, where `FC` is the signed
  linear fold-change `sign(log2FoldChange) * 2^abs(log2FoldChange)`
  (equivalent to `|log2FoldChange| >= log2(1.5) ≈ 0.585`). A separate
  `FoldChange` column (always `>= 1`, unsigned magnitude) is also written
  to the full results CSV for reference but is not itself the filter used
  for UP/DOWN splitting.
- **Reference/control levels**: `WT` in every script except
  `DESeq2_BSF_mutants_vs_OE.R`, which uses `OE` as the reference.
- **Counts input format**: featureCounts output with the standard 6
  annotation columns (`Geneid,Chr,Start,End,Strand,Length`) followed by
  one column of raw counts per sample; `Geneid` becomes the row name.
- **Metadata (colData) format**: tab-separated file with at minimum
  `SampleID` and `Condition` columns; `SampleID` values must match the
  counts matrix's sample column names (after alignment via
  `intersect()`), and `Condition` must include the reference level used
  by that script.
- **VST + PCA**: every script computes a blind VST (`vst(dds, blind = TRUE)`)
  and a `plotPCA`-based scatter plot before running the contrast(s).
- **Session info**: every script writes an R `sessionInfo()` capture
  alongside its results for reproducibility.

## Replicate exclusions summary

The only comparisons with a replicate excluded via a distinct input
counts file are the two PCF mutant contrasts in
`DESeq2_PCF_mutants_vs_WT.R`:
- PCF OE_mut15 vs WT — replicate 3 excluded (`_featureCounts_noR3.txt`).
- PCF OE_mut16 vs WT — replicate 1 excluded (`_featureCounts_noR1.txt`).
- PCF OE_mut17 vs WT — no exclusion (full counts file).

No other script in this directory encodes a replicate exclusion in its
counts filename; whether any samples were dropped further inside the
referenced `colData_*.txt` files cannot be determined here, since those
input files are not present in this repository (only the DESeq2 scripts
and their already-generated result folders are tracked here) — check the
original `colData_*.txt` alongside each script's `base_dir` if that level
of detail is needed.

## Excluded script (not included here)

`DESeq2_WT_vs_Muts_Dec2025.R` (previously in `../PCF/`) implements the
same PCF WT-vs-mutants (M15/M16/M17) comparison as
`DESeq2_PCF_mutants_vs_WT.R`, but from a single combined
`Grumpy_Dec2025_UMI_PS_vs_AllMutants_featureCounts.txt` counts file
covering all conditions at once (subsetting to WT+each mutant internally
for each contrast) rather than three separate per-mutant featureCounts
runs. It was excluded from this directory because it overlaps with
`DESeq2_PCF_mutants_vs_WT.R`, and its own output filenames
(`OE_mutNN_vs_WT-results-with-normalized_NEW.csv`, note the trailing
`_NEW`) do not match what's actually present in
`../PCF/M15 vs WT/`, `M16 vs WT/`, `M17 vs WT/` — confirming
`DESeq2_PCF_mutants_vs_WT.R` (with its per-mutant `_noR3`/`_noR1`
exclusion files) is the script that actually produced those results. It
was also used to generate the standalone combined
`PCA_all_samples.png`/per-mutant PCA plots for a pre-filtering, all-
mutants-together QC check. A copy is preserved in the outside-repo backup
described in the project's script-organization request; it is not
reproduced in this repository at all (per explicit instruction).
