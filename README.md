# KEGG Inflammatory Pathway Enrichment

This project runs KEGG pathway enrichment on a combined list of up-regulated and down-regulated genes, then filters enriched pathways to inflammation-related terms and extracts the genes contributing to those pathways.

The example here is for GSE28829. Change the up/downregulated gene lists for different datasets. Also keep track of which datasets are human datasets, and which ones are mouse (line 33):

```{r}
# change species parameter to "mouse" if using mouse data, otherwise keep as "human"
species <- "human"
```

## What the script does

The workflow in `analysis.r` performs the following steps:

1. Defines `up_list` and `down_list` gene inputs.
2. Combines both into one list (`combined_list`) for enrichment.
3. Cleans symbols by:
	 - removing `NA`
	 - trimming whitespace
	 - splitting entries containing `///` into separate genes
4. Optionally deduplicates symbols (`use_unique_genes`).
5. Maps gene symbols to Entrez IDs using organism-specific annotation.
6. Runs KEGG enrichment once on the combined Entrez set.
7. Filters enriched pathways using inflammation-related keywords.
8. Extracts contributor genes for filtered pathways.
9. Optionally writes CSV outputs to disk.

## Requirements

- R (recommended 4.2+)
- Internet access for KEGG queries
- Bioconductor/CRAN packages:
	- `clusterProfiler`
	- `AnnotationDbi`
	- `org.Hs.eg.db` (human) or `org.Mm.eg.db` (mouse)

## Install required packages

Run this once in R:

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("clusterProfiler", "AnnotationDbi", "org.Hs.eg.db", "org.Mm.eg.db"))
```

## Configure analysis

Open `analysis.r` and set these options near the top:

- `species <- "human"` or `species <- "mouse"`
- `use_unique_genes <- TRUE` to deduplicate symbols before enrichment
- `save_csv_outputs <- TRUE` to export results as CSV files

You can also adjust `inflammation_keywords` if you want a stricter or broader definition of inflammatory pathways.

## Run the script

From R/RStudio:

```r
source("analysis.r")
```

Or from terminal in this folder:

```powershell
Rscript analysis.r
```

## Main in-memory outputs

After running:

- `enriched_kegg`: all enriched KEGG pathways
- `inflammatory_pathways`: enriched pathways matching inflammatory keywords
- `pathway_gene_long`: long table of pathway-to-gene contributors
- `inflammatory_contributor_genes`: unique gene symbols contributing to inflammatory pathways
- `unmapped_symbols`: symbols that did not map to Entrez IDs

## Optional output files

If `save_csv_outputs <- TRUE`, the script writes:

- `kegg_enrichment_all.csv`
- `kegg_enrichment_inflammatory.csv`
- `kegg_inflammatory_pathway_gene_map.csv`
- `kegg_inflammatory_contributing_genes.csv`

## Notes and troubleshooting

- If you get `Missing package` errors, install the listed package(s).
- If no pathways are returned, you may have low mappability or strict thresholds.
- If no inflammatory pathways match, refine `inflammation_keywords`.
- Gene symbols are case-sensitive and species-specific; ensure symbols match the selected species.
