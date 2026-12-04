# Proyek UAS Bioinformatika - Kelompok 4 (Anggota 1)

**Topik:** Disfungsi Pulau Langerhans Pankreas pada Diabetes Melitus Tipe 2 (SDG 3: Kehidupan Sehat dan Sejahtera)  
**Dataset:** NCBI GEO `GSE164416` (Wigger et al., 2021, *Nature Metabolism*, 3(7):1017-1031)  
**Perbandingan:** Type 2 Diabetes (`T2D`, n = 39) vs Non-Diabetic Kontrol Sehat (`ND`, n = 18)

## Struktur Berkas

- `01_analysis_pipeline.R` — Skrip utama akuisisi data, prapemrosesan, pemodelan `DESeq2`, anotasi `org.Hs.eg.db`, pembuatan 3 visualisasi wajib, dan ekspor `.rds` + `.csv`.
- `data/GSE164416_DP_htseq_counts.txt.gz` — Matriks *raw counts* HTSeq dari NCBI GEO.
- `data/GSE164416_series_matrix.txt.gz` — Metadata klinis sampel `GSE164416`.
- `output/01_pca_plot.png` — Plot PCA (PC1: 41.3%, PC2: 14.5%).
- `output/02_volcano_plot.png` — Volcano Plot (`|log2FC| >= 1`, `padj < 0.05`).
- `output/03_clustered_heatmap.png` — Clustered Heatmap 40 DEG teratas (`ward.D2`).
- `output/kel4_deseq2_results.rds` — Objek terkompresi untuk Anggota 2 (PPI) dan Anggota 3 (`app.R` R Shiny).
- `output/kel4_deg_significant.csv` & `output/kel4_all_genes.csv` — Tabel hasil lengkap.

## Cara Pakai untuk Anggota 2 & Anggota 3

```r
bundle <- readRDS("output/kel4_deseq2_results.rds")
# bundle$res_df      -> data.frame DEG (ensembl_id, gene_symbol, log2FoldChange, padj, regulation)
# bundle$vst_mat     -> matriks ekspresi VST untuk Clustered Heatmap dinamis di Shiny
# bundle$pca_df      -> koordinat PCA (PC1, PC2, condition)
# bundle$percentVar  -> persentase variansi PC1 & PC2
# bundle$coldata     -> metadata sampel (ND vs T2D)
# bundle$dataset_info -> nomor aksesi & sitasi untuk halaman utama Shiny (SDG 12)
```
