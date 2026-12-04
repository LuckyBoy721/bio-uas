# Proyek UAS Bioinformatika — Kelompok 4

Status saat ini: **Alur kerja Anggota 1 (`DESeq2`) dan Anggota 2 (`Deteksi Komunitas Jaringan PPI Louvain/Leiden`) sudah selesai dan seluruh berkas `.rds` siap diintegrasikan oleh Anggota 3 ke R Shiny (`app.R`).**

---

## 1. Ringkasan Proyek & Dataset

- **Topik:** Disfungsi Pulau Langerhans Pankreas pada Diabetes Melitus Tipe 2 (mendukung **SDG 3: Kehidupan Sehat dan Sejahtera** & **SDG 12: Etika Sains Terbuka**).
- **Sumber Data:** NCBI GEO **`GSE164416`** (Wigger et al., 2021, *Nature Metabolism*, 3(7):1017–1031) & **STRING v12** (*Homo sapiens*, Taxon `9606`).
- **Kelompok yang Dibandingkan:**
  - **T2D (Type 2 Diabetes):** 39 sampel
  - **ND (Non-Diabetic / Kontrol Sehat):** 18 sampel

---

## 2. Bagian Anggota 1 — Alur Kerja Inti Transkriptomik (`DESeq2`)

Seluruh proses analisis ekspresi diferensial disatukan di skrip [`01_analysis_pipeline.R`](01_analysis_pipeline.R) (detail teknis di [`README_Anggota1.md`](README_Anggota1.md)):

1. **Akuisisi & Pembersihan Data (`data/`):** Mengunduh *raw counts* HTSeq & metadata `GSE164416`, menyaring sampel `ND` (n = 18) dan `T2D` (n = 39), serta mempertahankan **20.430 gen** (`>= 10` *counts* pada minimal `10` sampel).
2. **Pemodelan `DESeq2` & Anotasi:** Uji Wald dengan koreksi FDR (`padj < 0.05`) dan konversi Ensembl ID ke HGNC Gene Symbol (`org.Hs.eg.db`).
   - **2.342 gen** signifikan pada `padj < 0.05`.
   - **615 DEG ketat** (`padj < 0.05` & `|log2FoldChange| >= 1`): **580 Upregulated** (mis. *DKK3*, *KCNAB2*, *HSD17B13*, *ALDOB*, *SAA1*) dan **35 Downregulated** (mis. *ARG2*, *CLTRN*, *RNF6*, *SLC2A2*, *PIGA*).
3. **3 Visualisasi Inti Wajib (`output/`):**
   - `output/01_pca_plot.png` (PC1: 41,3%, PC2: 14,5%)
   - `output/02_volcano_plot.png`
   - `output/03_clustered_heatmap.png` (Top 40 DEG, `ward.D2`)

---

## 3. Bagian Anggota 2 — Deteksi Komunitas Jaringan PPI & Modul Metabolik

Seluruh analitik graf jaringan biologis disatukan di [`02_ppi_community_analysis.Rmd`](02_ppi_community_analysis.Rmd) dan [`02_ppi_community_analysis.R`](02_ppi_community_analysis.R) (detail lengkap di [`README_Anggota2.md`](README_Anggota2.md)):

1. **Konstruksi Jaringan PPI (`STRING v12`, skor $\ge 0.40$):**
   - Pengayaan interaksi PPI sangat signifikan (**3.117 interaksi teramati** vs **837 ekspektasi acak**, $p = 1 \times 10^{-64}$).
   - Komponen terhubung terbesar (**LCC**) memuat **403 protein** dan **3.113 interaksi**.
2. **Klasterisasi Komunitas (`Louvain` vs `Leiden`) & Validasi Statistik (500x Permutasi):**
   - **Leiden (Terpilih Utama):** **13 komunitas** (9 modul utama $\ge 5$ protein), Modularitas **$Q = 0.4707$** ($Z = 86.26$, $p = 0.001996$).
   - **Louvain:** **11 komunitas**, Modularitas **$Q = 0.4622$** ($Z = 83.97$, $p = 0.001996$).
   - Konsistensi antar-metode tinggi (**NMI = 0.8037**, **ARI = 0.7746**).
3. **Sentralitas & Modul Protein Metabolik yang Terganggu pada T2D:**
   - Teridentifikasi **17 protein Hub-Bottleneck** (`PTPRC`, `FN1`, `COL1A1`, `CSF1R`, `ITGB2`, `CCL5`, `CD74`, `AGT`, `C1QA`, `MMP2`, dll.).
   - Pengayaan jalur (`KEGG`, `Reactome`, `WikiPathways`, `GO Process`, `FDR < 0.05`) menghasilkan **1.246 istilah signifikan** (132 jalur terkait metabolisme/islet), mengungkap gangguan utama pada:
     - **Modul 1 (n=99):** Inflamasi makrofag pulau Langerhans (*insulitis*), sinyal *PI3K-Akt-mTOR*, & metabolisme lipid-aterosklerosis.
     - **Modul 2 (n=93):** Sinyal hormon pulau pankreas (`IAPP`, `ADIPOQ`, `AGT`), transpor glukosa sel beta (`SLC2A2`/GLUT2) & asam amino (`CLTRN`), serta metabolisme taurin/eikosanoid.
     - **Modul 3 (n=92):** *Remodeling* matriks ekstraseluler (ECM) & fibrosis pulau pankreas (`FN1`, `COL1A1`, `MMP2`).
     - **Modul 4 (n=40) & Modul 5 (n=22):** Kaskade komplemen (`C1QA/B/C`), stres oksidatif (`DUOX2`), dan regenerasi pankreas (`REG3A/G`).
4. **4 Visualisasi Ekstensi Graf (`output/`):**
   - `output/04_ppi_community_network.png`
   - `output/05_ppi_modularity_validation.png`
   - `output/06_ppi_hub_centrality.png`
   - `output/07_ppi_module_enrichment.png`

---

## 4. Struktur Folder Saat Ini

```text
bio-uas/
├── 01_analysis_pipeline.R                  # Skrip utama DESeq2 (Anggota 1)
├── 02_ppi_community_analysis.Rmd           # Notebook R Markdown PPI & Komunitas (Anggota 2)
├── 02_ppi_community_analysis.R             # Skrip R PPI & Komunitas (Anggota 2)
├── README.md                               # Dokumentasi utama tim
├── README_Anggota1.md                      # Catatan teknis Anggota 1
├── README_Anggota2.md                      # Catatan teknis Anggota 2
├── data/
│   ├── GSE164416_DP_htseq_counts.txt.gz
│   ├── GSE164416_series_matrix.txt.gz
│   └── string_*.tsv                        # Cache lokal STRING v12 API (Anggota 2)
└── output/
    ├── 01_pca_plot.png
    ├── 02_volcano_plot.png
    ├── 03_clustered_heatmap.png
    ├── 04_ppi_community_network.png
    ├── 05_ppi_modularity_validation.png
    ├── 06_ppi_hub_centrality.png
    ├── 07_ppi_module_enrichment.png
    ├── kel4_all_genes.csv
    ├── kel4_deg_significant.csv
    ├── kel4_ppi_nodes_centrality.csv
    ├── kel4_ppi_edges.csv
    ├── kel4_ppi_module_summary.csv
    ├── kel4_ppi_module_enrichment.csv
    ├── kel4_ppi_validation_stats.csv
    ├── kel4_deseq2_results.rds             # Bundel DESeq2 untuk R Shiny
    └── kel4_ppi_results.rds                # Bundel Jaringan PPI & Komunitas untuk R Shiny
```

---

## 5. Panduan Pakai untuk Anggota 3 (Dashboard R Shiny `app.R`)

Seluruh komputasi berat (`DESeq2`, tata letak jaringan PPI, klasterisasi Louvain/Leiden, permutasi modularitas, dan pengayaan jalur) **sudah selesai dihitung sebelumnya**. Di awal `app.R`, cukup muat kedua berkas `.rds` berikut agar aplikasi ringan dan bebas *timeout* di `shinyapps.io`:

```r
deseq_bundle <- readRDS("output/kel4_deseq2_results.rds")
ppi_bundle   <- readRDS("output/kel4_ppi_results.rds")
```

### Isi `deseq_bundle` (`kel4_deseq2_results.rds`):
- `deseq_bundle$dataset_info` → nomor aksesi (`GSE164416`), judul, sitasi Wigger et al. (2021), dan perbandingan sampel (untuk halaman utama Etika Sains Terbuka / SDG 12).
- `deseq_bundle$pca_df` & `deseq_bundle$percentVar` → koordinat & variansi PCA.
- `deseq_bundle$res_df` → hasil lengkap 20.430 gen untuk *slider* dinamis `log2FoldChange` & `padj` pada Volcano Plot dan tabel pencarian gen.
- `deseq_bundle$vst_mat` & `deseq_bundle$coldata` → matriks ekspresi VST untuk *Clustered Heatmap* dinamis.

### Isi `ppi_bundle` (`kel4_ppi_results.rds`):
- `ppi_bundle$nodes_df` → `data.frame` 403 protein LCC lengkap dengan koordinat tata letak (`x`, `y`), `community_id`, `community_label`, `degree`, `strength`, `betweenness`, `closeness`, `eigenvector`, dan `peran_topologi` (*Hub-Bottleneck*, *Hub*, *Bottleneck*, *Reguler*).
- `ppi_bundle$edges_df` → `data.frame` 3.113 interaksi lengkap dengan koordinat garis (`x_from`, `y_from`, `x_to`, `y_to`) dan status `intra_module` (bisa langsung di-plot dengan `ggplot2` / `plotly` / `visNetwork` dan difilter per modul!).
- `ppi_bundle$module_summary` → tabel ringkasan komunitas/modul beserta 5 *hub genes* dan jalur utama.
- `ppi_bundle$module_enrichment` → tabel 1.246 jalur signifikan (`KEGG`, `Reactome`, `WikiPathways`, `GO Process`) yang dapat difilter per `community_id` atau `category`.
- `ppi_bundle$validation_summary` & `ppi_bundle$perm_null_df` → metrik validasi Louvain vs Leiden ($Q$, $Z$-score, $p$-value, NMI, ARI).
- `ppi_bundle$pal_modules` → palet warna standar tiap modul komunitas.
