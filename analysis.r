# R script for identifying enriched pathways.

auto_install_packages <- FALSE

# load packages: 
core_packages <- c("clusterProfiler", "AnnotationDbi")
species_packages <- c("org.Hs.eg.db", "org.Mm.eg.db")
required_packages <- c(core_packages, species_packages)

missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]

if (length(missing_packages) > 0) {
	if (!auto_install_packages) {
		stop(
			"Missing package(s): ",
			paste(missing_packages, collapse = ", "),
			". Set auto_install_packages <- TRUE to install automatically."
		)
	}

	if (!requireNamespace("BiocManager", quietly = TRUE)) {
		install.packages("BiocManager")
	}

	BiocManager::install(missing_packages, ask = FALSE, update = FALSE)
}

# list of DEGs, separated into 2 lists
up_list <- list("ANGPTL1", "TMEM35A", "BTC", "BAG2", "ANGPTL1", "SLMAP", "MBNL1-AS1", "ATP1A2", "MBNL1-AS1", "SLMAP", "PIP5K1B", "C3orf70", "SH3BGR", "CNTN4", "SLMAP", "SBSPON", "LOC286191", "CAB39L", "ANGPTL1", "ACADL", "CFL2", "ACADL", "ACTN2", "NEXN", NA, "PDZRN3", "NEXN", "ATP1A2", "PLD5", "SBSPON", "SLC22A3", "LOC101926951///PCDH20", "KCNMA1", "TTLL7", "BAMBI", "PPP1R1A", "REEP1", "NTN1", "AMIGO2", "RGS5", "APCDD1", "MYBL1", "CNN1", "PCDH11Y///PCDH11X", "RBP4", "ZEB1", "TOX2", "CNTN1", "LGR6", "SYNC")
down_list <- list("C2", "DENND2D", "ADAP2", "JAK3", "SLAMF8", "LOC101928634///SNORA67///CD68", "LINC01094", "SERPINA1", NA, "VAMP8", "SERPINA1", "C3AR1", "CD84", "CD52", "LCP2", "AMPD3", "CTSB", "CD84", "CTSC", "CTSB", "CD84", "ADAP2", "CCR1", "IFI30///PIK3R2", "FCGBP", "LAPTM5", "FCGR1B", "PIK3AP1", "CTSB", "ITGB2", "CD48", "CD14", "SLAMF8", "C1QB", "PLTP", "APOE", "CTSB", "FCGR1CP///FCGR1B///FCGR1A", "MYO1F", "KYNU", "CD52", "FERMT3", "ITGB2", "DOK3", "AIF1", "CTSS", "GALNT6", "MARCH1", "KCNJ5", "LOC101060835///HLA-DQB1")

# change species parameter to "mouse" if using mouse data, otherwise keep as "human"
species <- "human"
use_unique_genes <- TRUE
save_csv_outputs <- FALSE

# key words for inflammation-related pathways; may need to be adapted 
inflammation_keywords <- c(
	"inflamm",
	"cytokine",
	"chemokine",
	"tnf",
	"nf-kappa",
	"interleukin",
	"\\bil\\b",
	"toll-like",
	"\\btlr\\b",
	"\\bnod\\b",
	"jak-stat",
	"immune",
	"complement",
	"leukocyte",
	"phagosome",
	"antigen",
	"chemotaxis",
	"fc gamma",
	"\\bt cell\\b",
	"\\bb cell\\b"
)

clean_gene_symbols <- function(gene_items) {
	genes <- unlist(gene_items, use.names = FALSE)
	genes <- genes[!is.na(genes)]
	genes <- trimws(genes)
	genes <- genes[nzchar(genes)]
	genes <- unlist(strsplit(genes, "///", fixed = TRUE), use.names = FALSE)
	genes <- trimws(genes)
	genes[nzchar(genes)]
}

species_key <- tolower(species)
species_config <- switch(
	species_key,
	"human" = list(kegg_code = "hsa", org_db_package = "org.Hs.eg.db"),
	"mouse" = list(kegg_code = "mmu", org_db_package = "org.Mm.eg.db"),
	stop("species must be 'human' or 'mouse'.")
)

if (!requireNamespace(species_config$org_db_package, quietly = TRUE)) {
	stop("Missing package: ", species_config$org_db_package, ". Install it before running this script.")
}

org_db <- getExportedValue(species_config$org_db_package, species_config$org_db_package)

# Merge up/down genes into one KEGG input list.
combined_list <- c(up_list, down_list)
up_symbols <- clean_gene_symbols(up_list)
down_symbols <- clean_gene_symbols(down_list)

direction_raw <- rbind(
	data.frame(SYMBOL = up_symbols, Regulation = "Up", stringsAsFactors = FALSE),
	data.frame(SYMBOL = down_symbols, Regulation = "Down", stringsAsFactors = FALSE)
)

direction_lookup <- stats::aggregate(
	Regulation ~ SYMBOL,
	data = direction_raw,
	FUN = function(x) {
		labels <- unique(x)
		if (length(labels) > 1) "Both" else labels
	}
)

combined_symbols <- clean_gene_symbols(combined_list)
if (use_unique_genes) {
	combined_symbols <- unique(combined_symbols)
}

mapping <- AnnotationDbi::select(
	org_db,
	keys = combined_symbols,
	keytype = "SYMBOL",
	columns = c("SYMBOL", "ENTREZID")
)

mapping <- mapping[!is.na(mapping$SYMBOL) & !is.na(mapping$ENTREZID), , drop = FALSE]
mapping <- mapping[!duplicated(mapping[, c("SYMBOL", "ENTREZID")]), , drop = FALSE]

entrez_ids <- unique(mapping$ENTREZID)
unmapped_symbols <- setdiff(unique(combined_symbols), unique(mapping$SYMBOL))

message("Input symbols: ", length(combined_symbols))
message("Mapped Entrez IDs: ", length(entrez_ids))
message("Unmapped symbols: ", length(unmapped_symbols))

if (length(entrez_ids) == 0) {
	stop("No symbols mapped to Entrez IDs. Cannot run KEGG enrichment.")
}

kegg_result <- clusterProfiler::enrichKEGG(
	gene = entrez_ids,
	organism = species_config$kegg_code,
	keyType = "kegg",
	pvalueCutoff = 0.05,
	qvalueCutoff = 0.2
)

if (is.null(kegg_result) || nrow(as.data.frame(kegg_result)) == 0) {
	enriched_kegg <- data.frame()
	inflammatory_pathways <- data.frame()
	pathway_gene_long <- data.frame()
	inflammatory_contributor_genes <- character(0)
	message("No KEGG pathways were enriched at current thresholds.")
} else {
	enriched_kegg <- as.data.frame(kegg_result)
	keyword_pattern <- paste(inflammation_keywords, collapse = "|")

	inflammatory_pathways <- enriched_kegg[
		grepl(keyword_pattern, enriched_kegg$Description, ignore.case = TRUE, perl = TRUE),
		,
		drop = FALSE
	]

	if (nrow(inflammatory_pathways) == 0) {
		pathway_gene_long <- data.frame()
		inflammatory_contributor_genes <- character(0)
		message("No enriched pathways matched inflammatory keywords.")
	} else {
		member_ids <- strsplit(inflammatory_pathways$geneID, "/", fixed = TRUE)
		pathway_gene_long <- data.frame(
			PathwayID = rep(inflammatory_pathways$ID, lengths(member_ids)),
			Pathway = rep(inflammatory_pathways$Description, lengths(member_ids)),
			ENTREZID = unlist(member_ids, use.names = FALSE),
			stringsAsFactors = FALSE
		)

		id_to_symbol <- setNames(mapping$SYMBOL, mapping$ENTREZID)
		pathway_gene_long$SYMBOL <- unname(id_to_symbol[pathway_gene_long$ENTREZID])
		pathway_gene_long <- merge(
			pathway_gene_long,
			direction_lookup,
			by = "SYMBOL",
			all.x = TRUE,
			sort = FALSE
		)
		pathway_gene_long <- pathway_gene_long[, c("PathwayID", "Pathway", "ENTREZID", "SYMBOL", "Regulation")]

		inflammatory_contributor_genes <- unique(
			pathway_gene_long$SYMBOL[!is.na(pathway_gene_long$SYMBOL)]
		)

		message("Inflammatory pathways found: ", nrow(inflammatory_pathways))
		message("Contributing genes found: ", length(inflammatory_contributor_genes))
	}
}

if (save_csv_outputs) {
	write.csv(enriched_kegg, "kegg_enrichment_all.csv", row.names = FALSE)
	write.csv(inflammatory_pathways, "kegg_enrichment_inflammatory.csv", row.names = FALSE)
	write.csv(pathway_gene_long, "kegg_inflammatory_pathway_gene_map.csv", row.names = FALSE)
	write.csv(
		data.frame(SYMBOL = inflammatory_contributor_genes),
		"kegg_inflammatory_contributing_genes.csv",
		row.names = FALSE
	)
}
