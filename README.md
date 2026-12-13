# IsletScreen-T2D | Proyek UAS Bioinformatika, Kelompok 4

**Disfungsi Pulau Langerhans Pankreas pada Diabetes Melitus Tipe 2** (mendukung **SDG 3: Kehidupan Sehat dan Sejahtera** dan **SDG 12: Etika Sains Terbuka**).

## Aplikasi Daring

**https://isletscreen.shinyapps.io/islet/**

Aplikasi R Shiny interaktif untuk menelusuri ekspresi gen diferensial, jaringan interaksi protein (PPI), modul komunitas, dan interpretasi biologisnya tanpa pemrograman.

| | |
|---|---|
| **Aplikasi (shinyapps.io)** | https://isletscreen.shinyapps.io/islet/ |
| **Dataset** | NCBI GEO [GSE164416](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE164416) |
| **Prodi / Kampus** | S1 Sains Data, FMIPA, Universitas Negeri Surabaya (UAS Bioinformatika 2026/2027) |

**Tim:** Muhammad Radifan Asyauri (23031554114), Eko Hadi Prasetiyo (23031554121), Dafanov Dixie Einkinderen (23031554201).

**Status:** alur kerja DESeq2 (Anggota 1), deteksi komunitas jaringan PPI (Anggota 2), dan aplikasi R Shiny (Anggota 3) sudah selesai dan aplikasi telah dipublikasikan.

---

## 1. Ringkasan Proyek dan Dataset

- **Sumber data:** NCBI GEO **GSE164416** (Wigger et al., 2021, *Nature Metabolism*, 3(7):1017-1031) dan **STRING v12** (*Homo sapiens*, taxon 9606).
- **Kelompok yang dibandingkan:**
  - **T2D (Type 2 Diabetes):** 39 sampel
  - **ND (Non-Diabetic / kontrol sehat):** 18 sampel
- **Lisensi dan penggunaan data:** data publik dari repositori NCBI GEO, digunakan untuk tujuan akademik sesuai kebijakan penggunaan data NCBI/GEO dengan menyertakan sitasi publikasi asli. Hak cipta data tetap pada penyedia asli.

**Sitasi:** Wigger, L., Barovic, M., Brunner, A. D., Marzetta, F., Schöniger, E., Mehl, F., ... & Solimena, M. (2021). Multi-omics profiling of living human pancreatic islet donors reveals heterogeneous beta cell trajectories towards type 2 diabetes. *Nature Metabolism*, 3(7), 1017-1031.

---

## 2. Bagian Anggota 1: Alur Kerja Inti Transkriptomik (DESeq2)

Seluruh proses analisis ekspresi diferensial ada di [`01_analysis_pipeline.R`](01_analysis_pipeline.R) (detail teknis di [`README_Anggota1.md`](README_Anggota1.md)):

1. **Akuisisi dan pembersihan data (`data/`):** mengunduh *raw counts* HTSeq dan metadata GSE164416, memilih sampel ND (n = 18) dan T2D (n = 39), serta mempertahankan **20.430 gen** (cacah >= 10 pada minimal 10 sampel).
2. **Pemodelan DESeq2 dan anotasi:** model Binomial Negatif dengan desain `~ condition`, kontras T2D vs ND, uji Wald dengan koreksi FDR Benjamini-Hochberg, dan pemetaan Ensembl ID ke simbol HGNC (`org.Hs.eg.db`).
   - **2.342 gen** signifikan pada padj < 0,05.
   - **615 DEG** (padj < 0,05 dan |log2FC| >= 1): **580 upregulated** (mis. *DKK3*, *KCNAB2*, *HSD17B13*, *ALDOB*, *SAA1*) dan **35 downregulated** (mis. *ARG2*, *CLTRN*, *RNF6*, *SLC2A2*, *PIGA*).
3. **Tiga visualisasi inti wajib (`output/`):**
   - `output/01_pca_plot.png` (PC1: 41,3%, PC2: 14,5%)
   - `output/02_volcano_plot.png`
   - `output/03_clustered_heatmap.png` (40 gen teratas berdasarkan padj, `ward.D2`)

---

## 3. Bagian Anggota 2: Deteksi Komunitas Jaringan PPI

Analitik graf jaringan biologis ada di [`02_ppi_community_analysis.Rmd`](02_ppi_community_analysis.Rmd) dan [`02_ppi_community_analysis.R`](02_ppi_community_analysis.R) (detail di [`README_Anggota2.md`](README_Anggota2.md)):

1. **Konstruksi jaringan PPI (STRING v12, skor gabungan >= 0,40):**
   - Pengayaan interaksi PPI sangat signifikan: **3.117 interaksi teramati** vs **837 diharapkan secara acak** (p = 1 x 10^-64).
   - Komponen terhubung terbesar (LCC) memuat **403 protein** dan **3.113 interaksi**.
2. **Klasterisasi komunitas (Louvain vs Leiden) dan validasi (500 permutasi *degree-preserving*):**
   - **Leiden (terpilih, Q tertinggi):** 13 komunitas (9 modul utama >= 5 protein), modularitas **Q = 0,4707**, z-score **86,26**.
   - **Louvain:** 11 komunitas, **Q = 0,4622**, z-score **83,97**.
   - Nilai p permutasi 0,001996 adalah batas terkecil yang dapat dicapai dengan 500 permutasi (1/501).
   - Kesesuaian kedua partisi tinggi (**NMI = 0,8037**, **ARI = 0,7746**).
3. **Sentralitas dan modul:**
   - Teridentifikasi **17 protein Hub-Bottleneck** (mis. *PTPRC*, *FN1*, *COL1A1*, *CSF1R*, *ITGB2*, *CCL5*, *CD74*, *AGT*, *C1QA*, *MMP2*).
   - Pengayaan jalur (KEGG, Reactome, WikiPathways, GO Process; FDR < 0,05) menghasilkan **1.246 istilah signifikan**. Sebanyak 132 di antaranya ditandai "terkait metabolisme/islet" oleh pencocokan **kata kunci** pada deskripsi jalur (mis. insulin, glucose, diabetes, secretion, transport, collagen, inflammatory, extracellular matrix), sehingga penanda ini tidak spesifik untuk sekresi insulin.
   - Ringkasan modul berdasarkan pengayaan jalur:
     - **Modul 1 (n=99):** sinyal imun/makrofag dan peradangan, sinyal PI3K-Akt-mTOR, metabolisme lipid dan aterosklerosis.
     - **Modul 2 (n=93):** sinyal hormon pulau pankreas (*IAPP*, *ADIPOQ*, *AGT*), transpor glukosa (*SLC2A2*/GLUT2) dan asam amino (*CLTRN*), metabolisme taurin/eikosanoid.
     - **Modul 3 (n=92):** remodeling matriks ekstraseluler dan fibrosis (*FN1*, *COL1A1*, *MMP2*).
     - **Modul 4 (n=40) dan Modul 5 (n=22):** kaskade komplemen (*C1QA/B/C*), stres oksidatif (*DUOX2*), dan regenerasi pankreas (*REG3A/G*).
   - Hub dan jalur utama didominasi sinyal imun dan matriks ekstraseluler. Hal ini dapat mencerminkan peradangan islet atau perubahan komposisi sel pada data *bulk*, sehingga perlu dibaca sebagai petunjuk asosiatif.
4. **Empat visualisasi ekstensi graf (`output/`):**
   - `output/04_ppi_community_network.png`
   - `output/05_ppi_modularity_validation.png`
   - `output/06_ppi_hub_centrality.png`
   - `output/07_ppi_module_enrichment.png`

---

## 4. Bagian Anggota 3: Aplikasi R Shiny, Laporan Teknis, dan Salindia

Anggota 3 bertanggung jawab atas tiga luaran:

1. **Aplikasi R Shiny** ([`app.R`](app.R)), dipublikasikan di https://isletscreen.shinyapps.io/islet/
2. **Laporan teknis** ([`laporan.Rmd`](laporan.Rmd)), di-*knit* menjadi PDF dengan sistematika pendahuluan dan SDGs, dataset dan metodologi, analisis visual dan interpretasi biologis, arsitektur Shiny dan nilai Edu-Technoecopreneurship, simpulan, dan daftar pustaka. Seluruh angka dan grafik pada laporan dihitung langsung dari berkas `.rds`.
3. **Salindia presentasi** (`salindia.pptx`, diekspor ke PDF), memuat rumusan masalah, alur metodologi, temuan visual utama, dan panduan demonstrasi aplikasi.

### Aplikasi

Aplikasi hanya memuat dua berkas `.rds` hasil komputasi sehingga ringan dan terhindar dari *timeout* di shinyapps.io. Menu aplikasi:

| Menu | Isi |
|---|---|
| **Beranda** | Ringkasan data, nilai Edu-Technoecopreneurship, aksesi GEO, sitasi, dan lisensi data |
| **Ekspresi Gen** | Volcano plot, clustered heatmap, PCA, dan tabel gen dengan slider padj dan |log2FC| waktu nyata, penyorotan gen, serta unduhan PNG/CSV |
| **Jaringan PPI** | Graf jaringan, ringkasan modul dan pengayaan jalur, tabel sentralitas, serta filter modul komunitas |
| **Interpretasi Biologis** | Ringkasan terpadu gen diferensial, hub PPI, dan jalur fungsional yang mengikuti ambang pilihan pengguna |
| **Metodologi** | Ringkasan metode statistik dan graf |

### Isi `deseq_bundle` (`kel4_deseq2_results.rds`)
- `dataset_info`: nomor aksesi, judul, sitasi Wigger et al. (2021), dan perbandingan sampel.
- `pca_df` dan `percentVar`: koordinat dan variansi PCA.
- `res_df`: hasil lengkap 20.430 gen untuk slider `log2FoldChange` dan `padj`.
- `vst_mat` dan `coldata`: matriks ekspresi VST dan metadata sampel untuk heatmap.

### Isi `ppi_bundle` (`kel4_ppi_results.rds`)
- `nodes_df`: 403 protein LCC beserta koordinat tata letak (`x`, `y`), `community_id`, `community_label`, `degree`, `strength`, `betweenness`, `closeness`, `eigenvector`, dan `peran_topologi` (Hub-Bottleneck, Hub, Bottleneck, Reguler).
- `edges_df`: 3.113 interaksi beserta koordinat garis dan status `intra_module`.
- `module_summary`: ringkasan modul, 5 hub teratas, dan jalur utama.
- `module_enrichment`: tabel jalur signifikan yang dapat difilter per `community_id` atau `category`.
- `validation_summary` dan `perm_null_df`: metrik validasi Louvain vs Leiden (Q, z-score, p, NMI, ARI).
- `pal_modules` dan `graph_lcc`: palet warna modul dan objek graf LCC.

---

## 5. Cara Mereproduksi

**Prasyarat:** R >= 4.4 dan koneksi internet (unduh data GEO dan akses API STRING pada eksekusi pertama).

```r
# 1. Pasang paket
install.packages(c("shiny", "bslib", "DT", "ggplot2", "ggrepel", "pheatmap", "dplyr",
                   "tibble", "tidyr", "igraph", "httr", "RColorBrewer", "knitr", "rmarkdown"))
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("DESeq2", "org.Hs.eg.db", "AnnotationDbi"))

# 2. Jalankan dari folder proyek (urutan penting)
source("01_analysis_pipeline.R")        # DESeq2, PCA, volcano, heatmap -> output/kel4_deseq2_results.rds
source("02_ppi_community_analysis.R")   # PPI, komunitas, validasi, pengayaan -> output/kel4_ppi_results.rds

# 3. Jalankan aplikasi secara lokal
shiny::runApp("app.R")
```

Catatan:
- Skrip 02 menyimpan cache respons STRING di `data/string_*.tsv`; eksekusi ulang memakai cache tersebut dan tidak memanggil API lagi.
- Hasil acak memakai `set.seed(42)`.
- Untuk *deploy* ke shinyapps.io, yang diperlukan hanya `app.R` dan folder `output/` yang memuat kedua berkas `.rds`.
- Laporan teknis dapat dibuat ulang dengan men-*knit* [`laporan.Rmd`](laporan.Rmd) dari folder proyek (memerlukan LaTeX untuk keluaran PDF).

---

## 6. Struktur Folder

```text
bio-uas/
├── 01_analysis_pipeline.R                  # Skrip DESeq2 (Anggota 1)
├── 02_ppi_community_analysis.Rmd           # Notebook PPI dan komunitas (Anggota 2)
├── 02_ppi_community_analysis.R             # Skrip PPI dan komunitas (Anggota 2)
├── app.R                                   # Aplikasi R Shiny (Anggota 3)
├── laporan.Rmd                             # Laporan teknis (Anggota 3, knit ke PDF)
├── salindia.pptx                           # Salindia presentasi (Anggota 3, diekspor ke PDF)
├── README.md                               # Dokumentasi utama tim
├── README_Anggota1.md                      # Catatan teknis Anggota 1
├── README_Anggota2.md                      # Catatan teknis Anggota 2
├── data/
│   ├── GSE164416_DP_htseq_counts.txt.gz
│   ├── GSE164416_series_matrix.txt.gz
│   └── string_*.tsv                        # Cache lokal STRING v12 API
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
    └── kel4_ppi_results.rds                # Bundel PPI dan komunitas untuk R Shiny
```

---

## 7. Batasan

Hasil bersifat eksploratif dan bukan alat diagnosis klinis. Desain DESeq2 `~ condition` tidak menyesuaikan kovariat donor, data RNA-Seq *bulk* tidak membedakan tipe sel, dan jaringan PPI hanya dibangun dari DEG sehingga pengayaan jalur mencerminkan komposisi DEG. Perubahan ekspresi dan posisi hub merupakan petunjuk asosiatif, bukan bukti sebab-akibat.
