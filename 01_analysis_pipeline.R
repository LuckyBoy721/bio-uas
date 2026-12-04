# ==============================================================================
# Proyek UAS Bioinformatika - Kelompok 4 (Anggota 1: Alur Kerja Bioinformatika)
# Topik : Disfungsi Pulau Langerhans Pankreas pada Diabetes Melitus Tipe 2
# Data  : NCBI GEO GSE164416 (Wigger et al., 2021, Nature Metabolism)
# Perbandingan: Type 2 Diabetes (T2D) vs Non-Diabetic Kontrol Sehat (ND)
# ==============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(ggplot2)
  library(ggrepel)
  library(pheatmap)
  library(dplyr)
  library(tibble)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
})

dir.create("data", showWarnings = FALSE, recursive = TRUE)
dir.create("output", showWarnings = FALSE, recursive = TRUE)

counts_path <- "data/GSE164416_DP_htseq_counts.txt.gz"
matrix_path <- "data/GSE164416_series_matrix.txt.gz"

if (!file.exists(counts_path)) {
  download.file(
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE164nnn/GSE164416/suppl/GSE164416_DP_htseq_counts.txt.gz",
    destfile = counts_path, mode = "wb"
  )
}
if (!file.exists(matrix_path)) {
  download.file(
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE164nnn/GSE164416/matrix/GSE164416_series_matrix.txt.gz",
    destfile = matrix_path, mode = "wb"
  )
}

# 1. Baca metadata dari series matrix
cat("[1/6] Membaca metadata sampel GSE164416...\n")
matrix_lines <- readLines(gzfile(matrix_path), warn = FALSE)
title_line <- matrix_lines[grepl("^!Sample_title\\t", matrix_lines)][1]
geo_line   <- matrix_lines[grepl("^!Sample_geo_accession\\t", matrix_lines)][1]

parse_geo_row <- function(line) {
  parts <- strsplit(line, "\t")[[1]][-1]
  gsub('^"|"$', "", parts)
}

sample_titles <- parse_geo_row(title_line)
sample_gsm    <- parse_geo_row(geo_line)

# Format title: Islets_DP003_T2D -> sample_id = DP003, condition = T2D
meta_all <- tibble(
  gsm = sample_gsm,
  title = sample_titles,
  sample_id = sub("^Islets_([^_]+)_.*$", "\\1", sample_titles),
  condition = sub("^Islets_[^_]+_(.+)$", "\\1", sample_titles)
)

# Fokus Kelompok 4: T2D vs ND (Kontrol Sehat)
coldata <- meta_all %>%
  filter(condition %in% c("ND", "T2D")) %>%
  mutate(condition = factor(condition, levels = c("ND", "T2D"))) %>%
  as.data.frame()
rownames(coldata) <- coldata$sample_id

cat("Jumlah sampel terpilih -> ND:", sum(coldata$condition == "ND"),
    "| T2D:", sum(coldata$condition == "T2D"), "\n")

# 2. Baca matriks raw counts HTSeq
cat("[2/6] Membaca matriks raw counts...\n")
raw_dt <- read.delim(gzfile(counts_path), sep = "\t", header = TRUE, check.names = FALSE, stringsAsFactors = FALSE)
gene_ids <- raw_dt[[1]]
count_mat <- as.matrix(raw_dt[, -1])
rownames(count_mat) <- gene_ids

# Hapus baris ringkasan HTSeq jika ada (diawali "__")
count_mat <- count_mat[!grepl("^__", rownames(count_mat)), , drop = FALSE]

# Cocokkan urutan kolom dengan coldata
common_samples <- intersect(rownames(coldata), colnames(count_mat))
coldata <- coldata[common_samples, , drop = FALSE]
count_mat <- count_mat[, common_samples, drop = FALSE]
stopifnot(all(colnames(count_mat) == rownames(coldata)))

# 3. Prapemrosesan & Pemodelan DESeq2 (Binomial Negatif + Uji Wald + FDR)
cat("[3/6] Menjalankan DESeq2...\n")
keep_genes <- rowSums(count_mat >= 10) >= 10
count_mat_filt <- count_mat[keep_genes, , drop = FALSE]
cat("Gen lolos filter (>=10 counts pada >=10 sampel):", nrow(count_mat_filt), "\n")

dds <- DESeqDataSetFromMatrix(
  countData = count_mat_filt,
  colData   = coldata,
  design    = ~ condition
)
dds <- DESeq(dds)

res <- results(dds, contrast = c("condition", "T2D", "ND"), alpha = 0.05)
res_df <- as.data.frame(res) %>%
  rownames_to_column("ensembl_id")

# Anotasi Ensembl ID -> HGNC Gene Symbol
symbols <- mapIds(
  org.Hs.eg.db,
  keys = res_df$ensembl_id,
  column = "SYMBOL",
  keytype = "ENSEMBL",
  multiVals = "first"
)
res_df$gene_symbol <- unname(symbols[res_df$ensembl_id])
res_df <- res_df %>%
  mutate(
    label_id = ifelse(is.na(gene_symbol) | gene_symbol == "", ensembl_id, gene_symbol),
    regulation = case_when(
      !is.na(padj) & padj < 0.05 & log2FoldChange >= 1  ~ "Upregulated",
      !is.na(padj) & padj < 0.05 & log2FoldChange <= -1 ~ "Downregulated",
      TRUE ~ "Tidak Signifikan"
    )
  ) %>%
  arrange(padj, desc(abs(log2FoldChange)))

cat("Ringkasan DEG (padj < 0.05, |log2FC| >= 1):\n")
print(table(res_df$regulation))

# 4. Transformasi VST & Visualisasi 1: PCA Plot
cat("[4/6] Membuat Plot PCA...\n")
vsd <- vst(dds, blind = FALSE)
pca_data <- plotPCA(vsd, intgroup = "condition", returnData = TRUE)
percentVar <- round(100 * attr(pca_data, "percentVar"), 1)

p_pca <- ggplot(pca_data, aes(x = PC1, y = PC2, color = condition, shape = condition)) +
  geom_point(size = 3.2, alpha = 0.88) +
  stat_ellipse(level = 0.95, linetype = "dashed", linewidth = 0.7) +
  scale_color_manual(
    values = c("ND" = "#1D4ED8", "T2D" = "#DC2626"),
    labels = c("ND" = "Non-Diabetic (ND)", "T2D" = "Type 2 Diabetes (T2D)")
  ) +
  scale_shape_manual(
    values = c("ND" = 16, "T2D" = 17),
    labels = c("ND" = "Non-Diabetic (ND)", "T2D" = "Type 2 Diabetes (T2D)")
  ) +
  labs(
    title = "PCA Transkriptom Pulau Pankreas (GSE164416)",
    subtitle = paste0("Sampel: ND (n=", sum(coldata$condition == "ND"),
                      ") vs T2D (n=", sum(coldata$condition == "T2D"), ")"),
    x = paste0("PC1: ", percentVar[1], "% variansi"),
    y = paste0("PC2: ", percentVar[2], "% variansi"),
    color = "Kelompok",
    shape = "Kelompok"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold"),
    legend.position = "bottom"
  )

ggsave("output/01_pca_plot.png", p_pca, width = 8, height = 6, dpi = 300)

# 5. Visualisasi 2: Volcano Plot
cat("[5/6] Membuat Volcano Plot...\n")
volcano_df <- res_df %>%
  filter(!is.na(padj), !is.na(log2FoldChange)) %>%
  mutate(neg_log10_padj = -log10(pmax(padj, 1e-300)))

top_labels <- volcano_df %>%
  filter(regulation != "Tidak Signifikan", !is.na(gene_symbol)) %>%
  slice_head(n = 15)

p_volcano <- ggplot(volcano_df, aes(x = log2FoldChange, y = neg_log10_padj, color = regulation)) +
  geom_point(alpha = 0.65, size = 1.8) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "#374151") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "#374151") +
  geom_text_repel(
    data = top_labels,
    aes(label = gene_symbol),
    size = 3.2,
    max.overlaps = 20,
    show.legend = FALSE
  ) +
  scale_color_manual(values = c(
    "Upregulated" = "#DC2626",
    "Downregulated" = "#1D4ED8",
    "Tidak Signifikan" = "#9CA3AF"
  )) +
  labs(
    title = "Volcano Plot Ekspresi Diferensial (T2D vs ND)",
    subtitle = "Ambang batas: |log2FC| >= 1 dan padj < 0.05 (15 gen teratas berlabel)",
    x = "log2 Fold Change (T2D / ND)",
    y = "-log10(padj)",
    color = "Status Regulasi"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold"),
    legend.position = "bottom"
  )

ggsave("output/02_volcano_plot.png", p_volcano, width = 8.5, height = 6.5, dpi = 300)

# 6. Visualisasi 3: Clustered Heatmap (Top 40 DEG)
cat("[6/6] Membuat Clustered Heatmap & menyimpan .rds...\n")
top40 <- res_df %>%
  filter(!is.na(padj)) %>%
  slice_head(n = 40)

vst_mat <- assay(vsd)
heat_mat <- vst_mat[top40$ensembl_id, , drop = FALSE]
rownames(heat_mat) <- make.unique(top40$label_id)

ann_col <- data.frame(Kondisi = coldata$condition)
rownames(ann_col) <- rownames(coldata)
ann_colors <- list(Kondisi = c("ND" = "#1D4ED8", "T2D" = "#DC2626"))

png("output/03_clustered_heatmap.png", width = 2600, height = 2200, res = 300)
pheatmap(
  heat_mat,
  scale = "row",
  clustering_method = "ward.D2",
  annotation_col = ann_col,
  annotation_colors = ann_colors,
  show_colnames = FALSE,
  fontsize_row = 8,
  main = "Clustered Heatmap 40 Gen Diferensial Teratas (T2D vs ND)"
)
dev.off()

# Simpan tabel & objek .rds untuk Anggota 2 (PPI) & Anggota 3 (R Shiny)
write.csv(res_df, "output/kel4_all_genes.csv", row.names = FALSE)
write.csv(
  res_df %>% filter(!is.na(padj), padj < 0.05),
  "output/kel4_deg_significant.csv",
  row.names = FALSE
)

shiny_bundle <- list(
  res_df = res_df,
  vst_mat = vst_mat,
  pca_df = pca_data,
  percentVar = percentVar,
  coldata = coldata,
  dataset_info = list(
    accession = "GSE164416",
    title = "Multi-omics profiling of living human pancreatic islet donors reveals heterogeneous beta cell trajectories toward type 2 diabetes",
    citation = "Wigger L, Barovic M, Brunner AD, et al. Nature Metabolism. 2021;3(7):1017-1031.",
    comparison = "Type 2 Diabetes (T2D, n=39) vs Non-Diabetic (ND, n=18)"
  )
)
saveRDS(shiny_bundle, "output/kel4_deseq2_results.rds")

cat("Selesai! Seluruh keluaran tersimpan di folder output/.\n")
