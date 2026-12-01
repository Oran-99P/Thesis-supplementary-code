# Thesis-supplementary-code
Supplementary code for transcriptomic and functional analyses of Grumpy and related snoRNAs in Trypanosoma brucei.

## Local reference paths

Reference genomes, annotations, and software installations are not assumed to
live at a machine-specific location. Set the relevant environment variables
before running a workflow:

| Variable | Used by |
|---|---|
| `FASTQC_HOME` | RNA-seq FastQC scripts |
| `SMALT_INDEX` | RNA-seq SMALT alignment scripts |
| `TBRUCEI_GENOME`, `TBRUCEI_BED`, `TBRUCEI_GFF` | Antisense analysis and GO/overlap scripts |
| `GTF` | featureCounts scripts |
| `GLD_GFF`, `GLD_COUNT_GTF`, `GLD_LEGACY_DIR` | Gene-length analysis |
| `EXT_GFF` | Overlap extension (falls back to `TBRUCEI_GFF`) |
| `ANNOT_DIR` | Single-end library-composition workflow |
| `CONDA_SH`, `UMI_ENV` | UMI deduplication workflow |

For example, set each variable to the location of the corresponding file or
tool on your machine (`export NAME=/your/reference/path`). Executables such as
`samtools`, `smalt`, `featureCounts`, `bedtools`, and `multiqc` are found on
`PATH` by default; their environment variables can instead name an executable
path. Files already included in the repository are resolved relative to the
project scripts.
