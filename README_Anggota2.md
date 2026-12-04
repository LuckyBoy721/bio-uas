# Proyek UAS Bioinformatika - Kelompok 4 (Anggota 2: Analitik Graf Jaringan PPI)

**Penulis:** Eko Hadi Prasetiyo  
**Topik:** Disfungsi Pulau Langerhans Pankreas pada Diabetes Melitus Tipe 2 (SDG 3: Kehidupan Sehat dan Sejahtera)  
**Dataset:** Hasil `DESeq2` NCBI GEO `GSE164416` (`T2D` n = 39 vs `ND` n = 18) + Jaringan Interaksi Protein **STRING v12** (*Homo sapiens*, NCBI Taxon `9606`)  
**Modul Ekstensi (Pertemuan 13):** Deteksi komunitas (klasterisasi **Louvain & Leiden**) pada jaringan PPI untuk mengungkap modul protein metabolik yang mengalami gangguan.

---

## 1. Ringkasan Metodologi & Validasi Statistik

1. **Pemetaan & Konstruksi Jaringan PPI (`STRING v12` + `igraph`):**
   - Menyaring gen diferensial signifikan (`padj < 0.05` dan `|log2FoldChange| >= 1`) berlabel simbol HGNC valid dari `output/kel4_deseq2_results.rds`.
   - Mengakuisisi interaksi fungsional protein manusia dengan skor kepercayaan menengah-tinggi (`score >= 0.400`).
   - **Validasi Pengayaan Interaksi PPI Global:** Terbentuk **3.117 interaksi** di antara protein terpetakan (dibandingkan ekspektasi acak **837 interaksi**, $p = 1 \times 10^{-64}$), membuktikan bahwa gen-gen diferensial T2D berinteraksi secara biologis jauh melebihi peluang acak.
   - Mengekstraksi **Largest Connected Component (LCC)** yang terdiri atas **403 protein (node)** dan **3.113 interaksi (edge)**.

2. **Deteksi Komunitas (`Louvain` vs `Leiden`) & Uji Permutasi Modularitas:**
   - **Louvain:** Menghasilkan **11 komunitas** dengan skor Modularitas **$Q = 0.4622$** ($Q_{\text{null}} = 0.1945 \pm 0.0032$, $Z = 83.97$, $p = 0.001996$).
   - **Leiden (Terpilih Utama):** Menghasilkan **13 komunitas** (9 modul utama $\ge 5$ protein) dengan skor Modularitas lebih tinggi **$Q = 0.4707$** ($Q_{\text{null}} = 0.2057 \pm 0.0031$, $Z = 86.26$, $p = 0.001996$ pada 500x *degree-preserving rewiring*).
   - **Konsistensi Partisi:** Kesesuaian sangat kuat antara Louvain dan Leiden (**NMI = 0.8037**, **Adjusted Rand Index / ARI = 0.7746**).

3. **Analisis Sentralitas Jaringan (*Hub & Bottleneck*):**
   - Menghitung *Degree*, *Weighted Strength*, *Normalized Betweenness* (bobot jarak $1/w_{ij}$), *Normalized Closeness*, dan *Eigenvector Centrality*.
   - Menggunakan ambang persentil ke-90, teridentifikasi **17 protein Hub-Bottleneck** (teratas: `PTPRC`, `FN1`, `COL1A1`, `CSF1R`, `ITGB2`, `CCL5`, `CD74`, `AGT`, `C1QA`, `MMP2`), **26 protein Hub**, dan **24 protein Bottleneck**.

4. **Pengayaan Fungsional & Modul Metabolik (`KEGG`, `Reactome`, `WikiPathways`, `GO Process`):**
   - Ditemukan **1.246 istilah jalur signifikan** (`FDR < 0.05`), termasuk **132 jalur** yang berkaitan langsung dengan metabolisme, transpor glukosa/asam amino, sinyal hormon pulau pankreas, remodeling matriks ekstraseluler, dan inflamasi T2D:
     - **Modul 1 ($n=99$, Hub: `PTPRC`, `CSF1R`, `ITGB2`, `CCL5`):** Infiltrasi imun/makrofag pulau Langerhans (*insulitis*), *PI3K-Akt-mTOR signaling*, dan dislipidemia inflamasi (*Lipid and atherosclerosis*).
     - **Modul 2 ($n=93$, Hub: `AGT`, `EDN1`, `ADIPOQ`, mencakup `SLC2A2`, `IAPP`, `CLTRN`, `GAD1`):** Disregulasi sinyal hormon pulau pankreas (*Hormone signaling*), transpor glukosa sel beta (`SLC2A2`/GLUT2) & asam amino (`CLTRN`, `SLC7A7`), serta metabolisme taurin/hipotaurin dan eikosanoid.
     - **Modul 3 ($n=92$, Hub: `FN1`, `COL1A1`, `COL1A2`, `MMP2`, `COL3A1`):** *Remodeling* matriks ekstraseluler (ECM), pencernaan/absorpsi protein, dan fibrosis pulau pankreas.
     - **Modul 4 ($n=40$, Hub: `C1QA`, `C1QB`, `C1QC`, `C3`):** Aktivasi kaskade komplemen dan koagulasi pada kerusakan jaringan pulau Langerhans.
     - **Modul 5 ($n=22$, Hub: `DUOX2`, `PLA2G2A`, `MUC13`, `REG3G`, `REG3A`):** Stres oksidatif, sinyal hormon metabolik perifer, dan respons regenerasi pankreas (`REG3A`/`REG3G`).

---

## 2. Struktur Berkas Luaran Anggota 2

- `02_ppi_community_analysis.Rmd` & `02_ppi_community_analysis.R` — Buku catatan R Markdown dan skrip R reprodusibel analitik jaringan PPI.
- `data/string_*.tsv` — *Cache* lokal pemetaan ID, interaksi PPI, statistik pengayaan PPI, dan pengayaan jalur per komunitas dari STRING v12.
- `output/04_ppi_community_network.png` — Visualisasi graf jaringan PPI LCC berwarna per komunitas Leiden.
- `output/05_ppi_modularity_validation.png` — Histogram uji permutasi modularitas *degree-preserving* (Louvain vs Leiden).
- `output/06_ppi_hub_centrality.png` — Pemetaan sentralitas *Degree* vs *Betweenness* (*Hub & Bottleneck*).
- `output/07_ppi_module_enrichment.png` — Dotplot jalur metabolik & biologis teratas tiap modul komunitas.
- `output/kel4_ppi_nodes_centrality.csv`, `kel4_ppi_edges.csv`, `kel4_ppi_module_summary.csv`, `kel4_ppi_module_enrichment.csv`, `kel4_ppi_validation_stats.csv` — Tabel hasil lengkap.
- `output/kel4_ppi_results.rds` — Objek terkompresi siap muat untuk aplikasi R Shiny (`app.R` Anggota 3).

---

## 3. Cara Pakai `kel4_ppi_results.rds` untuk Anggota 3 (R Shiny)

```r
ppi <- readRDS("output/kel4_ppi_results.rds")

# ppi$best_method        -> Metode klasterisasi terbaik ("Leiden")
# ppi$nodes_df           -> Tabel 403 protein LCC + koordinat (x, y), komunitas, sentralitas, & peran topologi
# ppi$edges_df           -> Tabel 3.113 interaksi + koordinat (x_from, y_from, x_to, y_to) untuk plot jaringan cepat
# ppi$module_summary     -> Ringkasan tiap komunitas/modul, jumlah gen naik/turun, hub genes, & jalur utama
# ppi$module_enrichment  -> Tabel 1.246 jalur signifikan (KEGG, Reactome, WikiPathways, GO Process, FDR < 0.05)
# ppi$validation_summary -> Statistik modularitas Q Louvain vs Leiden, Z-score, p-value permutasi, NMI, & ARI
# ppi$perm_null_df       -> Distribusi Q_null 500 permutasi untuk plot validasi di Shiny
# ppi$pal_modules        -> Named vector palet warna tiap modul agar tampilan warna konsisten
# ppi$graph_lcc          -> Objek igraph LCC jika ingin operasi graf lanjutan
```
