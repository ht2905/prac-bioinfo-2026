#!/usr/bin/env -S Rscript --no-init-file
# Differential gene expression analysis (Control vs. 0.2% Bile) for PRJNA964723
# using DESeq2 on the featureCounts gene count matrix from 07_count_features.sh.

suppressPackageStartupMessages({
    library(DESeq2)
    library(ggplot2)
    library(ggrepel)
    library(pheatmap)
    library(RColorBrewer)
})

# Anchor all paths to this script's location so it works from any working directory
script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_dir <- dirname(normalizePath(sub("^--file=", "", script_arg[1])))
project_dir <- dirname(script_dir)

COUNTS_FILE <- file.path(project_dir, "counts", "group-04_featurecounts.tsv")
GTF_FILE <- file.path(project_dir, "ref", "genomic.gtf")
OUT_DIR <- file.path(project_dir, "dge")

MIN_TOTAL_COUNTS <- 10
PADJ_CUTOFF <- 0.05
LFC_CUTOFF <- 1.0
TOP_VOLCANO_LABELS <- 15
TOP_HEATMAP_GENES <- 30

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Extract gene_id -> gene symbol and CDS product descriptions from RefSeq GTF
parse_gtf_annotations <- function(gtf_path) {
    gtf_lines <- readLines(gtf_path)
    gtf_lines <- gtf_lines[!startsWith(gtf_lines, "#")]
    fields <- strsplit(gtf_lines, "\t", fixed = TRUE)
    feat_type <- vapply(fields, `[`, character(1), 3)
    attrs <- vapply(fields, `[`, character(1), 9)

    extract_attr <- function(text, key) {
        pattern <- paste0('.*', key, ' "([^"]+)".*')
        matched <- grepl(pattern, text)
        out <- rep(NA_character_, length(text))
        out[matched] <- sub(pattern, "\\1", text[matched])
        out
    }

    gene_rows <- feat_type == "gene"
    gene_df <- data.frame(
        gene_id = extract_attr(attrs[gene_rows], "gene_id"),
        gene_symbol = extract_attr(attrs[gene_rows], "gene"),
        gene_biotype = extract_attr(attrs[gene_rows], "gene_biotype"),
        stringsAsFactors = FALSE
    )

    cds_rows <- feat_type == "CDS"
    cds_df <- data.frame(
        gene_id = extract_attr(attrs[cds_rows], "gene_id"),
        product = extract_attr(attrs[cds_rows], "product"),
        stringsAsFactors = FALSE
    )
    cds_df <- cds_df[!duplicated(cds_df$gene_id), ]

    annot <- merge(gene_df, cds_df, by = "gene_id", all.x = TRUE, sort = FALSE)
    annot$label <- ifelse(!is.na(annot$gene_symbol), annot$gene_symbol, annot$gene_id)
    annot
}

# 1. Load featureCounts matrix and align columns to experimental metadata
raw_tbl <- read.delim(COUNTS_FILE, comment.char = "#", check.names = FALSE)
count_mat <- as.matrix(raw_tbl[, 7:ncol(raw_tbl)])
rownames(count_mat) <- raw_tbl$Geneid
colnames(count_mat) <- sub("\\.sorted\\.bam$", "", basename(colnames(count_mat)))

# PRJNA964723 design: 3 Control (MRS broth) vs. 3 Bile Stress (0.2% bovine bile)
col_data <- data.frame(
    srr_id = c(
        "SRR24376036", "SRR24376035", "SRR24376033",
        "SRR24376032", "SRR24376034", "SRR24376031"
    ),
    sample_name = c(
        "Ljn_CNTRL_01", "Ljn_CNTRL_02", "Ljn_CNTRL_03",
        "Ljn_BILE_01", "Ljn_BILE_02", "Ljn_BILE_03"
    ),
    # Set control as the reference level so positive log2FC = upregulated in bile
    condition = factor(
        c("control", "control", "control", "bile", "bile", "bile"),
        levels = c("control", "bile")
    ),
    row.names = c(
        "SRR24376036", "SRR24376035", "SRR24376033",
        "SRR24376032", "SRR24376034", "SRR24376031"
    ),
    stringsAsFactors = FALSE
)

count_mat <- count_mat[, rownames(col_data)]

# 2. Fit DESeq2 negative binomial model (bile vs. control)
dds <- DESeqDataSetFromMatrix(
    countData = count_mat,
    colData = col_data,
    design = ~ condition
)
# Drop near-zero genes before dispersion fitting to improve power and speed
dds <- dds[rowSums(counts(dds)) >= MIN_TOTAL_COUNTS, ]
dds <- DESeq(dds)

res <- results(dds, contrast = c("condition", "bile", "control"), alpha = PADJ_CUTOFF)
res_df <- as.data.frame(res)
res_df$gene_id <- rownames(res_df)

annot_df <- parse_gtf_annotations(GTF_FILE)
res_df <- merge(annot_df, res_df, by = "gene_id", all.y = TRUE, sort = FALSE)
res_df$direction <- ifelse(
    !is.na(res_df$padj) & res_df$padj < PADJ_CUTOFF & res_df$log2FoldChange >= LFC_CUTOFF,
    "Up",
    ifelse(
        !is.na(res_df$padj) & res_df$padj < PADJ_CUTOFF & res_df$log2FoldChange <= -LFC_CUTOFF,
        "Down",
        "NS"
    )
)
res_df <- res_df[order(res_df$padj, -abs(res_df$log2FoldChange)), ]

sig_df <- res_df[res_df$direction != "NS", ]

# Use full varianceStabilizingTransformation (safer than vst's nsub=1000 on bacterial genomes)
vsd <- varianceStabilizingTransformation(dds, blind = FALSE)
vst_mat <- assay(vsd)
colnames(vst_mat) <- col_data$sample_name

# 3. Export tables
all_out <- file.path(OUT_DIR, "group-04_deseq2_results.tsv")
sig_out <- file.path(OUT_DIR, "group-04_deseq2_significant.tsv")
vst_out <- file.path(OUT_DIR, "group-04_vst_counts.tsv")

write.table(res_df, all_out, sep = "\t", quote = FALSE, row.names = FALSE)
write.table(sig_df, sig_out, sep = "\t", quote = FALSE, row.names = FALSE)
write.table(
    cbind(gene_id = rownames(vst_mat), as.data.frame(round(vst_mat, 4))),
    vst_out,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

# 4. PCA plot (sample-level separation)
pca_data <- plotPCA(vsd, intgroup = "condition", returnData = TRUE)
pct_var <- round(100 * attr(pca_data, "percentVar"), 1)
pca_data$sample_name <- col_data[rownames(pca_data), "sample_name"]

pca_plot <- ggplot(pca_data, aes(x = PC1, y = PC2, color = condition, label = sample_name)) +
    geom_point(size = 4) +
    geom_text_repel(size = 3.5, show.legend = FALSE) +
    scale_color_manual(
        values = c(control = "#2b6cb0", bile = "#c53030"),
        labels = c(control = "Control", bile = "0.2% Bile")
    ) +
    labs(
        title = "PCA of L. johnsonii N6.2 Transcriptomes (PRJNA964723)",
        x = sprintf("PC1: %.1f%% variance", pct_var[1]),
        y = sprintf("PC2: %.1f%% variance", pct_var[2]),
        color = "Condition"
    ) +
    theme_bw(base_size = 12) +
    theme(panel.grid.minor = element_blank(), legend.position = "top")

pca_file <- file.path(OUT_DIR, "pca_control_vs_bile.png")
ggsave(pca_file, pca_plot, width = 7, height = 5.5, dpi = 300)

# 5. Volcano plot
volc_df <- res_df[!is.na(res_df$padj), ]
volc_df$neg_log10_padj <- -log10(pmax(volc_df$padj, 1e-300))
top_labels <- head(volc_df[volc_df$direction != "NS", ], TOP_VOLCANO_LABELS)

volc_plot <- ggplot(volc_df, aes(x = log2FoldChange, y = neg_log10_padj, color = direction)) +
    geom_point(alpha = 0.75, size = 1.8) +
    geom_vline(xintercept = c(-LFC_CUTOFF, LFC_CUTOFF), linetype = "dashed", color = "grey45") +
    geom_hline(yintercept = -log10(PADJ_CUTOFF), linetype = "dashed", color = "grey45") +
    geom_text_repel(
        data = top_labels,
        aes(label = label),
        size = 3.2,
        max.overlaps = 20,
        show.legend = FALSE
    ) +
    scale_color_manual(
        values = c(Up = "#c53030", Down = "#2b6cb0", NS = "grey70"),
        breaks = c("Up", "Down", "NS"),
        labels = c(
            sprintf("Up in Bile (%d)", sum(res_df$direction == "Up")),
            sprintf("Down in Bile (%d)", sum(res_df$direction == "Down")),
            sprintf("Not Significant (%d)", sum(res_df$direction == "NS"))
        )
    ) +
    labs(
        title = "Differential Expression: 0.2% Bile vs. Control",
        subtitle = sprintf("L. johnsonii N6.2 | padj < %.2f, |log2FC| >= %.1f", PADJ_CUTOFF, LFC_CUTOFF),
        x = expression(log[2]("Fold Change (Bile / Control)")),
        y = expression(-log[10]("Adjusted p-value")),
        color = NULL
    ) +
    theme_bw(base_size = 12) +
    theme(panel.grid.minor = element_blank(), legend.position = "top")

volc_file <- file.path(OUT_DIR, "volcano_control_vs_bile.png")
ggsave(volc_file, volc_plot, width = 8, height = 6, dpi = 300)

# 6. Heatmap of top 30 differentially expressed genes
top_ids <- head(volc_df$gene_id, TOP_HEATMAP_GENES)
hm_mat <- vst_mat[top_ids, , drop = FALSE]
rownames(hm_mat) <- volc_df$label[match(top_ids, volc_df$gene_id)]

annot_col <- data.frame(
    Condition = ifelse(col_data$condition == "bile", "0.2% Bile", "Control"),
    row.names = col_data$sample_name
)
annot_colors <- list(Condition = c(Control = "#2b6cb0", "0.2% Bile" = "#c53030"))

hm_file <- file.path(OUT_DIR, "heatmap_top30_degs.png")
pheatmap(
    hm_mat,
    scale = "row",
    color = colorRampPalette(rev(brewer.pal(9, "RdBu")))(100),
    annotation_col = annot_col,
    annotation_colors = annot_colors,
    clustering_distance_rows = "euclidean",
    clustering_distance_cols = "euclidean",
    fontsize_row = 8,
    fontsize_col = 10,
    main = sprintf("Top %d DEGs (Row Z-Score of VST Counts)", TOP_HEATMAP_GENES),
    filename = hm_file,
    width = 7.5,
    height = 8
)

cat(sprintf("\n=== DESeq2 Summary (Bile vs. Control) ===\n"))
cat(sprintf("Genes tested       : %d\n", nrow(res_df)))
cat(sprintf("Significant DEGs   : %d (padj < %.2f, |log2FC| >= %.1f)\n", nrow(sig_df), PADJ_CUTOFF, LFC_CUTOFF))
cat(sprintf("  Up in Bile       : %d\n", sum(res_df$direction == "Up")))
cat(sprintf("  Down in Bile     : %d\n", sum(res_df$direction == "Down")))
cat(sprintf("\nResults table      : %s\n", all_out))
cat(sprintf("Significant table  : %s\n", sig_out))
cat(sprintf("VST matrix         : %s\n", vst_out))
cat(sprintf("PCA plot           : %s\n", pca_file))
cat(sprintf("Volcano plot       : %s\n", volc_file))
cat(sprintf("Heatmap            : %s\n", hm_file))
