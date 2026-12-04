# Proyek UAS Bioinformatika — Kelompok 4

Halo teman-teman! 👋  
Saya sebagai **Anggota 1** (bagian *Alur Kerja Bioinformatika & Analisis Ekspresi Diferensial*) sudah menyelesaikan tahap awal pengolahan data proyek kita. README ini saya buat supaya kalian—terutama **Anggota 2** dan **Anggota 3**—bisa langsung paham apa saja yang sudah saya kerjakan, file apa saja yang tersedia, dan bagaimana cara memakai hasilnya untuk bagian kalian masing-masing tanpa harus mengulang dari nol.

---

## 1. Ringkasan Proyek & Dataset

- **Topik:** Disfungsi Pulau Langerhans Pankreas pada Diabetes Melitus Tipe 2 (mendukung **SDG 3: Kehidupan Sehat dan Sejahtera**).
- **Sumber Data:** NCBI GEO **`GSE164416`** (Wigger et al., 2021, *Nature Metabolism*, 3(7):1017–1031).
- **Kelompok yang Dibandingkan:**
  - **T2D (Type 2 Diabetes):** 39 sampel
  - **ND (Non-Diabetic / Kontrol Sehat):** 18 sampel

---

## 2. Apa Saja yang Sudah Saya Kerjakan?

Seluruh proses analisis sudah saya satukan di skrip [`01_analysis_pipeline.R`](01_analysis_pipeline.R) dan sudah saya jalankan sampai selesai. Secara berurutan, ini yang dilakukan di dalam skrip tersebut:

1. **Akuisisi Data Otomatis (`data/`):**
   - Mengunduh matriks *raw counts* HTSeq (`GSE164416_DP_htseq_counts.txt.gz`) dan metadata klinis sampel (`GSE164416_series_matrix.txt.gz`) dari NCBI GEO.
   - File mentah sudah tersimpan di folder `data/`, jadi kalau skrip dijalankan ulang tidak perlu mengunduh lagi.

2. **Pembersihan & Pencocokan Sampel:**
   - Memfilter metadata untuk mengambil sampel kondisi **`ND`** (n = 18) dan **`T2D`** (n = 39).
   - Membersihkan baris ringkasan HTSeq (yang diawali `__`) dan menyamakan urutan kolom matriks *counts* dengan metadata sampel.

3. **Filtering & Pemodelan `DESeq2`:**
   - Menyaring gen dengan ekspresi rendah (hanya mempertahankan gen dengan `>= 10` *counts* pada minimal `10` sampel) → tersisa **20.430 gen**.
   - Menjalankan analisis ekspresi diferensial `DESeq2` (`design = ~ condition`, kontras `T2D` vs `ND`, uji Wald + koreksi FDR `padj < 0.05`).

4. **Anotasi Gen:**
   - Mengonversi **Ensembl ID** menjadi **HGNC Gene Symbol** menggunakan `org.Hs.eg.db`.
   - Memberi label status regulasi (`Upregulated`, `Downregulated`, atau `Tidak Signifikan`) dengan ambang batas `padj < 0.05` dan `|log2FoldChange| >= 1`.

5. **Pembuatan 3 Visualisasi Wajib (`output/`):**
   - **PCA Plot** (`output/01_pca_plot.png`) — menunjukkan pemisahan profil transkriptom antara `ND` dan `T2D` (PC1: 41,3%, PC2: 14,5%) setelah transformasi VST.
   - **Volcano Plot** (`output/02_volcano_plot.png`) — memvisualisasikan distribusi gen naik/turun beserta label 15 gen paling signifikan.
   - **Clustered Heatmap** (`output/03_clustered_heatmap.png`) — menampilkan 40 DEG teratas dengan normalisasi baris (*row scaling*) dan metode klastering `ward.D2`.

6. **Ekspor Hasil Siap Pakai (`output/`):**
   - Menyimpan seluruh tabel hasil dalam format `.csv` dan satu bundel objek `.rds` yang siap langsung dipakai oleh Anggota 2 dan Anggota 3.

---

## 3. Ringkasan Hasil Analisis

Dari **20.430 gen** yang lolos *filtering*:
- **2.342 gen** signifikan secara statistik pada `padj < 0.05` (tersimpan di `output/kel4_deg_significant.csv`).
- Dari jumlah tersebut, terdapat **615 gen** yang juga memenuhi ambang perubahan ekspresi ketat (`|log2FoldChange| >= 1` dan `padj < 0.05`):
  - **Upregulated (naik pada T2D):** **580 gen** (contoh teratas: *DKK3*, *KCNAB2*, *HSD17B13*, *PCOLCE2*, *PRIMA1*)
  - **Downregulated (turun pada T2D):** **35 gen** (contoh teratas: *ARG2*, *CLTRN*, *RNF6*, *SLC2A2*, *PIGA*)
- **19.815 gen** sisanya berstatus `Tidak Signifikan`.

---

## 4. Struktur Folder Saat Ini

```text
kel4_bioinfo_uas/
├── 01_analysis_pipeline.R              # Skrip utama analisis Anggota 1
├── README.md                           # Dokumentasi ini (untuk seluruh tim)
├── README_Anggota1.md                  # Catatan ringkas teknis Anggota 1
├── data/
│   ├── GSE164416_DP_htseq_counts.txt.gz
│   └── GSE164416_series_matrix.txt.gz
└── output/
    ├── 01_pca_plot.png
    ├── 02_volcano_plot.png
    ├── 03_clustered_heatmap.png
    ├── kel4_all_genes.csv              # Semua 20.430 gen hasil DESeq2
    ├── kel4_deg_significant.csv        # 2.342 gen dengan padj < 0.05
    └── kel4_deseq2_results.rds         # Bundel data siap pakai untuk R / Shiny
```

---

## 5. Panduan Pakai untuk Teman-Teman (Anggota 2 & Anggota 3)

Kalian **tidak perlu** menjalankan `DESeq2` lagi. Langsung saja muat file `output/kel4_deseq2_results.rds` di R:

```r
bundle <- readRDS("output/kel4_deseq2_results.rds")
```

Isi di dalam `bundle`:
- `bundle$res_df` → `data.frame` hasil DEG lengkap (`ensembl_id`, `gene_symbol`, `label_id`, `baseMean`, `log2FoldChange`, `lfcSE`, `stat`, `pvalue`, `padj`, `regulation`).
- `bundle$vst_mat` → matriks ekspresi hasil transformasi VST (baris = `ensembl_id`, kolom = `sample_id`). Cocok untuk membuat *Clustered Heatmap* dinamis di Shiny.
- `bundle$pca_df` → koordinat PCA (`PC1`, `PC2`, `condition`, `name`) untuk plot PCA interaktif.
- `bundle$percentVar` → persentase variansi `PC1` (`41.3`) dan `PC2` (`14.5`).
- `bundle$coldata` → metadata 57 sampel (`gsm`, `title`, `sample_id`, `condition`).
- `bundle$dataset_info` → informasi aksesi (`GSE164416`), judul paper, sitasi, dan ringkasan perbandingan (`T2D n=39 vs ND n=18`).

### Untuk Anggota 2 (Analisis Jaringan PPI / Pengayaan Fungsional)
- Jika ingin mengambil daftar gen DEG berlabel simbol gen yang valid (untuk STRING-db, `clusterProfiler`, dll.), bisa langsung filter dari `bundle$res_df` atau `output/kel4_deg_significant.csv`:
  ```r
  deg_ppi <- subset(
    bundle$res_df,
    regulation != "Tidak Signifikan" & !is.na(gene_symbol)
  )
  ```
- Kalau butuh semua gen dengan `padj < 0.05` tanpa batas `|log2FC| >= 1`, bisa langsung baca `output/kel4_deg_significant.csv`.

### Untuk Anggota 3 (Dashboard R Shiny `app.R`)
- Cukup panggil `bundle <- readRDS("output/kel4_deseq2_results.rds")` di awal `app.R` (atau `global.R`).
- Semua komponen yang dibutuhkan untuk menampilkan ringkasan dataset (`dataset_info`), plot PCA (`pca_df` & `percentVar`), Volcano Plot (`res_df`), tabel DEG (`res_df`), dan Heatmap dinamis (`vst_mat` + `coldata`) sudah tersedia di dalam satu file `.rds` tersebut.

---

## 6. Jika Ingin Menjalankan Ulang Skrip

Pastikan *working directory* R berada di dalam folder `kel4_bioinfo_uas/`, lalu jalankan:

```r
source("01_analysis_pipeline.R")
```

Paket R yang dibutuhkan: `DESeq2`, `ggplot2`, `ggrepel`, `pheatmap`, `dplyr`, `tibble`, `org.Hs.eg.db`, dan `AnnotationDbi`.

Kalau ada bagian yang masih membingungkan atau ada kolom tambahan yang kalian butuhkan dari data `DESeq2`-nya, kabari saja ya!
