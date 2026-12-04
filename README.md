# miRNA Differential Expression Analysis (DESeq2)

R workflow for differential expression analysis (DEA) of small RNA-seq (miRNA) count data. The script compares two cell lines (`CELL1` vs `CELL2`) with DESeq2. It starts from a merged miRNA count table and sample metadata and produces normalized counts, DE result tables, dispersion plots and an interactive HTML report.

## Overview

1. **Load metadata.** It reads the sample annotation, sets the `Batch`, `Adapter` and `Index` factors, and merges the annotation with the per-sample statistics table.
2. **Select samples.** It removes water (negative-control) samples and keeps only the relevant annotation columns (Batch, Adapter, Techrep, Cellline, CellCulture, miRNA input).
3. **Load and clean counts.** It reads the merged mature miRNA count table, removes mouse (`mmu`) and rat (`rno`) entries, simplifies sample names, and computes relative frequencies.
4. **Match samples.** It subsets and reorders count columns to match the metadata rows and strips the `hsa-` prefix from miRNA names.
5. **Filter features.** It keeps miRNAs with more than 10 counts in at least 10% of samples (`genefilter::pOverA(0.10, 10)`).
6. **Run DESeq2.** It uses design `~ Cellline`, parametric dispersion fit, and DESeq2's own size factors (no external size factors and no control genes). Outlier replacement is effectively off (`minReplicatesForReplace = 2000`).
7. **Extract results.** It extracts the `CELL1` vs `CELL2` contrast, sorted by adjusted p-value.
8. **Write the report.** It builds an HTML report with per-miRNA plots using ReportingTools.

## Requirements

- R (≥ 4.0 recommended)
- **Bioconductor:** `DESeq2`, `sva`, `genefilter`, `ReportingTools`
- **CRAN:** `pheatmap`, `dplyr`, `tibble`, `data.table`, `ggrepel`, `scales`

```r
install.packages(c("pheatmap", "dplyr", "tibble", "data.table", "ggrepel", "scales"))
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("DESeq2", "sva", "genefilter", "ReportingTools"))
```

## Expected directory structure

```
<working directory>/            # set via setwd("...") at the top of the script
├── Metadata/
│   └── FILE1.csv               # sample annotation + merged stats (row/ID column: ShortID)
├── Tables/
│   └── mature.total.merged.txt # merged miRNA count table (first row = sample file paths)
├── color_assignments/
│   ├── adapter.col  batch.col  index.col
│   ├── FILE1.col    Cellline.col  Techrep.col   # tab-separated: level <TAB> colour
└── DEA/                        # created by the script (output)
```

### Required metadata columns
`ShortID`, `SeqBatch`, `SeqAda`, `SeqIdx`, `Techrep`, `Cellline`, `CellCulture`, `miRNAp100ng.amol.`, `miRNA`.
Numeric columns may contain commas as thousands separators; the script removes them.

## Usage

1. Set the working directory in `setwd("")`.
2. Adjust the file names if needed (`myannotation`, `myfile`, `mtables`).
3. Make sure the factor used in `results(..., contrast = c(<factor>, "CELL1", "CELL2"))` matches a column in the design. For the current design, it must be `Cellline`.

## Outputs

| File | Location | Content |
|---|---|---|
| `mature.total.mergedDEA.csv` / `DEA.fr.csv` | `Tables/` | Raw counts / relative frequencies (all samples) |
| `mature.total.mergedDEA.sel.csv` / `DEA.fr.sel_selsamples.csv` | `Tables/` | Counts / frequencies for selected samples |
| `mature.total.mergedDEA.meta.sel.csv` | `Metadata/` | Metadata of selected samples (for data deposition) |
| `*_noc_dt10ct10p.csv` | `DEA/` | Logical vector of miRNAs passing the expression filter |
| `*_noc_nc.csv` | `DEA/` | DESeq2-normalized counts |
| `*_noc_norm.pdf` | `DEA/` | Dispersion estimate plot |
| `*_noc_CELL1_vs_CELL2.csv` | `DEA/` | DE results (log2FC, p-value, padj), ordered by padj |
| `*_noc_CELL1_vs_CELL2/` | `DEA/` | ReportingTools HTML report (open the `.html` file) |
