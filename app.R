library(shiny)
library(bslib)
library(ggplot2)
library(ggrepel)
library(pheatmap)
library(DT)
library(dplyr)

# 1. MEMUAT DATA TERPROSES (hasil 01_analysis_pipeline.R dan skrip PPI)
f_deseq <- "output/kel4_deseq2_results.rds"
f_ppi   <- "output/kel4_ppi_results.rds"
stopifnot("File RDS tidak ditemukan. Pastikan folder output/ ikut ter-deploy." =
            file.exists(f_deseq) && file.exists(f_ppi))

deseq_bundle <- readRDS(f_deseq)
ppi_bundle   <- readRDS(f_ppi)

res_df      <- deseq_bundle$res_df
vst_mat     <- deseq_bundle$vst_mat
pca_df      <- deseq_bundle$pca_df
percentVar  <- deseq_bundle$percentVar
coldata     <- deseq_bundle$coldata
nodes_df    <- ppi_bundle$nodes_df
edges_df    <- ppi_bundle$edges_df
mod_summary <- ppi_bundle$module_summary
mod_enrich  <- ppi_bundle$module_enrichment
val_summary <- ppi_bundle$validation_summary
best_method <- ppi_bundle$best_method
pal_modules <- ppi_bundle$pal_modules   # palet modul dari skrip PPI (boleh NULL)

# Jumlah sampel dihitung dari data (bukan ditulis manual)
n_cond <- table(coldata$condition)
n_t2d  <- unname(n_cond["T2D"]); n_nd <- unname(n_cond["ND"])

COL_COND <- c(ND = "#2980B9", T2D = "#C0392B")
COL_REG  <- c(Upregulated = "#C0392B", Downregulated = "#2980B9", `Tidak Signifikan` = "grey75")

# Pembantu: kotak "cara membaca" di bawah tiap visualisasi
caption <- function(...) {
  div(class = "alert alert-secondary small mt-2 mb-0",
      strong("Cara membaca: "), ...)
}

# Pembantu untuk bagian interpretasi
klasifikasi <- function(padj, lfc, padj_thr, lfc_thr) {
  case_when(
    !is.na(padj) & padj < padj_thr & lfc >=  lfc_thr ~ "Upregulated",
    !is.na(padj) & padj < padj_thr & lfc <= -lfc_thr ~ "Downregulated",
    TRUE ~ "Tidak Signifikan")
}

is_yes <- function(x) tolower(trimws(as.character(x))) %in% c("true", "ya", "yes", "1", "t", "y")

gabung_nama <- function(x) {
  x <- unique(as.character(x)); x <- x[!is.na(x) & x != ""]
  if (length(x) <= 1) return(paste(x, collapse = ""))
  paste0(paste(x[-length(x)], collapse = ", "), " dan ", x[length(x)])
}

daftar_gen <- function(df) {
  if (nrow(df) == 0) return(p(class = "text-muted", "Tidak ada gen."))
  tags$ol(lapply(seq_len(nrow(df)), function(i) {
    tags$li(strong(as.character(df$gene_symbol[i])),
            span(class = "text-muted",
                 paste0(" (log2FC = ", round(df$log2FoldChange[i], 3), ")")))
  }))
}

APP_CSS <- "
.navbar-brand{font-size:1.05rem;font-weight:600}
.navbar-collapse{justify-content:center}
.navbar .nav-link{padding:.5rem .9rem;white-space:nowrap}
.tab-content>.tab-pane{max-width:1180px;margin-left:auto;margin-right:auto}
.card-body{padding:.7rem .9rem}
.card-header{padding:.45rem .9rem;font-weight:600}
.bslib-value-box .value-box-title{font-size:.78rem}
.bslib-value-box .value-box-value{font-size:1.35rem}
.bslib-value-box p{margin:0;font-size:.78rem}
.alert{padding:.4rem .7rem}
h5{font-size:1.05rem} h6{font-size:.95rem}
.shiny-plot-output{margin:0 auto}
.dataTables_wrapper{font-size:.85rem}
"

# 2. UI
ui <- page_navbar(
  title = "IsletScreen-T2D",
  window_title = "IsletScreen-T2D | Bioinformatika Kelompok 4",
  theme = bs_theme(version = 5, bootswatch = "flatly", primary = "#1B4F72",
                   `font-size-base` = "0.9rem"),
  fillable = FALSE, collapsible = TRUE,
  header = tags$head(tags$style(HTML(APP_CSS))),
  
  # Beranda
  nav_panel(
    "Beranda",
    layout_column_wrap(
      width = 1/3, heights_equal = "row", gap = "0.75rem",
      value_box("Gen Teranalisis", format(nrow(res_df), big.mark = ".", decimal.mark = ","),
                showcase = icon("dna"), theme = "primary",
                p("Lolos filter: cacah >= 10 pada minimal 10 sampel")),
      value_box("Sampel Islet", paste0(nrow(coldata), " Sampel"),
                showcase = icon("vials"), theme = "info",
                p(n_t2d, " T2D vs ", n_nd, " Kontrol (ND)")),
      value_box("Jaringan PPI",
                paste0(nrow(nodes_df), " protein, ", nrow(mod_summary), " modul"),
                showcase = icon("project-diagram"), theme = "success",
                p("Komunitas optimal: ", best_method))
    ),
    layout_columns(
      col_widths = c(7, 5), gap = "0.75rem",
      card(
        card_header("Nilai Edu-Technoecopreneurship & SDG 3"),
        card_body(
          h5("Disfungsi Pulau Langerhans Pankreas pada Diabetes Melitus Tipe 2"),
          p("Purwarupa web interaktif untuk penapisan biomarker molekuler dan edukasi patofisiologi T2D, mendukung ",
            strong("SDG 3: Kehidupan Sehat dan Sejahtera"), "."),
          tags$ul(
            tags$li(strong("Nilai edukatif:"), " perubahan ekspresi gen dan jejaring protein islet dapat dieksplorasi mahasiswa dan peneliti tanpa pemrograman."),
            tags$li(strong("Nilai techno-preneurship:"), " penapisan panel gen kandidat diagnostik/target terapi dari data transkriptomik.")
          ),
          hr(),
          h6("Alur kerja analitik:"),
          tags$ol(
            tags$li("DESeq2 (Binomial Negatif, uji Wald, FDR) pada RNA-Seq islet."),
            tags$li("Jaringan PPI STRING (REST API v12), komponen terhubung terbesar, dan deteksi komunitas ",
                    strong(best_method), " (perbandingan Louvain dan Leiden)."),
            tags$li("Visualisasi reaktif dengan R Shiny.")
          )
        )
      ),
      card(
        card_header("Sains Terbuka & Sitasi (SDG 12)"),
        card_body(
          p(strong("Aksesi: "),
            a(href = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE164416",
              target = "_blank", tags$code("NCBI GEO GSE164416"))),
          p(strong("Publikasi asli: "),
            "Wigger, L., Barovic, M., Brunner, A. D., Marzetta, F., Schöniger, E., Mehl, F., ... & Solimena, M. (2021). ",
            em("Multi-omics profiling of living human pancreatic islet donors reveals heterogeneous beta cell trajectories towards type 2 diabetes."),
            " Nature Metabolism, 3(7), 1017-1031."),
          p(strong("Lisensi & penggunaan data: "),
            "Data publik dari repositori NCBI GEO, digunakan untuk tujuan akademik sesuai kebijakan penggunaan data NCBI/GEO dengan menyertakan sitasi publikasi asli. Hak cipta data tetap pada penyedia asli."),
          p(strong("Tim: "), "Kelompok 4, S1 Sains Data, FMIPA Universitas Negeri Surabaya (2026).")
        )
      )
    )
  ),
  
  # DESeq2
  nav_panel(
    "Ekspresi Gen",
    layout_sidebar(
      sidebar = sidebar(
        title = "Ambang Batas", width = 260,
        sliderInput("padj_thresh", "Batas padj:",
                    min = 0.001, max = 0.10, value = 0.05, step = 0.005),
        sliderInput("lfc_thresh", "Batas |log2 Fold Change|:",
                    min = 0.5, max = 3.0, value = 1.0, step = 0.25),
        sliderInput("top_n_heatmap", "Gen teratas heatmap:",
                    min = 10, max = 60, value = 35, step = 5),
        selectizeInput("hl_genes", "Sorot gen (Volcano):", choices = NULL,
                       multiple = TRUE, options = list(placeholder = "Ketik simbol gen...")),
        hr(),
        uiOutput("deg_summary_ui")
      ),
      navset_card_tab(
        nav_panel("Volcano",
                  plotOutput("volcano_plot", height = "430px"),
                  caption("sumbu-x adalah log2 fold change (positif = lebih tinggi pada T2D), sumbu-y adalah -log10 padj (makin tinggi makin signifikan). Merah = upregulated, biru = downregulated, abu-abu = tidak signifikan menurut ambang pada slider."),
                  downloadButton("dl_volcano", "Unduh PNG", class = "btn-sm mt-2")),
        nav_panel("Heatmap",
                  plotOutput("heatmap_plot", height = "470px"),
                  caption("tiap baris adalah gen DEG teratas (berdasarkan padj), tiap kolom adalah sampel. Warna menunjukkan z-score ekspresi VST per gen (merah = tinggi, biru = rendah). Jika sampel T2D dan ND mengelompok terpisah, profil gen tersebut membedakan kedua kondisi.")),
        nav_panel("PCA",
                  plotOutput("pca_plot", height = "400px"),
                  caption("tiap titik adalah satu sampel. Jarak antartitik mencerminkan kemiripan profil transkriptom; persentase pada sumbu menunjukkan proporsi variansi yang dijelaskan. Tumpang tindih kelompok menandakan heterogenitas antardonor yang besar.")),
        nav_panel("Tabel Gen",
                  DTOutput("deg_table"),
                  downloadButton("dl_deg", "Unduh CSV", class = "btn-sm mt-2"))
      )
    )
  ),
  
  # PPI
  nav_panel(
    "Jaringan PPI",
    layout_sidebar(
      sidebar = sidebar(
        title = "Filter Komunitas", width = 260,
        selectInput("selected_comm", "Modul komunitas:",
                    choices = c("Semua Komunitas", sort(unique(nodes_df$community_label)))),
        hr(),
        p(strong("Validasi klasterisasi:")),
        tableOutput("val_mini_table"),
        p(class = "small text-muted",
          "Modularitas tinggi dan z-score besar berarti struktur komunitas jauh lebih kuat dibanding jaringan acak.")
      ),
      navset_card_tab(
        nav_panel("Graf",
                  plotOutput("ppi_network_plot", height = "450px"),
                  caption("titik = protein, garis = interaksi STRING. Ukuran titik menunjukkan degree (jumlah interaksi), warna menunjukkan modul komunitas. Gen berlabel adalah hub dengan degree tertinggi.")),
        nav_panel("Modul & Jalur",
                  h5("Ringkasan komunitas protein"), DTOutput("mod_summary_table"),
                  hr(),
                  h5("Pengayaan jalur fungsional"), DTOutput("mod_enrich_table")),
        nav_panel("Sentralitas",
                  DTOutput("ppi_nodes_table"),
                  caption("degree tinggi = hub (banyak interaksi); betweenness tinggi = bottleneck (penghubung antarmodul); eigenvector tinggi = terhubung ke protein penting lainnya."),
                  downloadButton("dl_nodes", "Unduh CSV", class = "btn-sm mt-2"))
      )
    )
  ),
  
  # Interpretasi (satu tab terpadu)
  nav_panel(
    "Interpretasi Biologis",
    card(
      card_header("Interpretasi Biologis Terpadu"),
      card_body(
        p(class = "text-muted",
          "Menghubungkan gen diferensial, hub jaringan PPI, dan jalur fungsional modul. ",
          "Isi mengikuti ambang padj dan log2FC pada menu Ekspresi Gen, dan selalu mencakup seluruh komunitas PPI."),
        uiOutput("bio_interpretation_ui")
      )
    )
  ),
  
  # Metodologi
  nav_panel(
    "Metodologi",
    card(card_body(
      h5("Ringkasan Metode"),
      tags$ul(
        tags$li(strong("Ekspresi diferensial:"), " DESeq2 (model Binomial Negatif), desain ~ condition, kontras T2D vs ND, uji Wald; log2FC tanpa shrinkage. Gen disaring: cacah >= 10 pada minimal 10 sampel."),
        tags$li(strong("Koreksi multiplisitas:"), " Benjamini-Hochberg (FDR), dilaporkan sebagai padj."),
        tags$li(strong("Transformasi:"), " VST (variance stabilizing transformation) untuk PCA dan heatmap."),
        tags$li(strong("Jaringan PPI:"), " STRING v12 (REST API), skor kepercayaan >= 0,4, hanya komponen terhubung terbesar (LCC); analisis graf dengan igraph."),
        tags$li(strong("Deteksi komunitas:"), " Louvain dan Leiden dibandingkan berdasarkan modularitas dan z-score terhadap 500 jaringan acak (degree-preserving rewiring); terpilih ", strong(best_method), "."),
        tags$li(strong("Sentralitas:"), " degree (hub), betweenness (bottleneck), closeness, dan eigenvector; hub dan bottleneck didefinisikan sebagai persentil ke-90."),
        tags$li(strong("Pengayaan jalur:"), " layanan enrichment STRING per komunitas (>= 5 protein) pada KEGG, Reactome, WikiPathways, dan GO Biological Process, FDR < 0,05.")
      ),
      p(class = "text-muted small",
        "Catatan: hasil bersifat eksploratif dan bukan alat diagnosis klinis.")
    ))
  )
)

# 3. SERVER
server <- function(input, output, session) {
  
  updateSelectizeInput(session, "hl_genes",
                       choices = sort(unique(na.omit(res_df$gene_symbol))), server = TRUE)
  
  reactive_deg <- reactive({
    res_df %>% mutate(status_dinamis = case_when(
      !is.na(padj) & padj < input$padj_thresh & log2FoldChange >=  input$lfc_thresh ~ "Upregulated",
      !is.na(padj) & padj < input$padj_thresh & log2FoldChange <= -input$lfc_thresh ~ "Downregulated",
      TRUE ~ "Tidak Signifikan"))
  })
  
  output$deg_summary_ui <- renderUI({
    df <- reactive_deg()
    n_up <- sum(df$status_dinamis == "Upregulated")
    n_dn <- sum(df$status_dinamis == "Downregulated")
    tagList(
      p(strong("Hasil filter saat ini:")),
      tags$ul(
        tags$li(span(style = "color:#C0392B;font-weight:bold;", paste("Upregulated:", n_up, "gen"))),
        tags$li(span(style = "color:#2980B9;font-weight:bold;", paste("Downregulated:", n_dn, "gen"))),
        tags$li(paste("Total DEG:", n_up + n_dn, "gen"))))
  })
  
  # Volcano (fungsi plot dipakai ulang untuk unduhan)
  volcano_gg <- reactive({
    df <- reactive_deg() %>% filter(!is.na(padj))
    top_labels <- df %>% filter(status_dinamis != "Tidak Signifikan") %>%
      arrange(padj) %>% head(15)
    hl <- df %>% filter(gene_symbol %in% input$hl_genes)
    
    # pmax mencegah -log10(0) = Inf yang membuat titik hilang dari plot
    p <- ggplot(df, aes(log2FoldChange, -log10(pmax(padj, 1e-300)), color = status_dinamis)) +
      geom_point(alpha = 0.65, size = 1.8) +
      scale_color_manual(values = COL_REG) +
      geom_vline(xintercept = c(-input$lfc_thresh, input$lfc_thresh), linetype = "dashed", color = "grey30") +
      geom_hline(yintercept = -log10(input$padj_thresh), linetype = "dashed", color = "grey30") +
      geom_text_repel(data = top_labels, aes(label = label_id), size = 3.5,
                      max.overlaps = 15, show.legend = FALSE)
    if (nrow(hl) > 0) {
      p <- p +
        geom_point(data = hl, shape = 21, size = 4, stroke = 1.2, fill = NA, color = "black") +
        geom_label_repel(data = hl, aes(label = gene_symbol), color = "black",
                         fontface = "bold", size = 3.8, show.legend = FALSE)
    }
    p + labs(title = "Volcano Plot Ekspresi Diferensial (T2D vs ND)",
             subtitle = paste0("padj < ", input$padj_thresh, " dan |log2FC| >= ", input$lfc_thresh),
             x = "log2 Fold Change (T2D / ND)", y = "-log10 padj", color = "Regulasi") +
      theme_minimal(base_size = 13) + theme(legend.position = "top")
  })
  output$volcano_plot <- renderPlot(volcano_gg())
  output$dl_volcano <- downloadHandler(
    filename = function() "volcano_T2D_vs_ND.png",
    content  = function(file) ggsave(file, volcano_gg(), width = 9, height = 6.5, dpi = 300))
  
  # Heatmap
  output$heatmap_plot <- renderPlot({
    df <- reactive_deg() %>% filter(status_dinamis != "Tidak Signifikan") %>%
      arrange(padj) %>% head(input$top_n_heatmap)
    df <- df %>% filter(ensembl_id %in% rownames(vst_mat))
    validate(need(nrow(df) >= 2,
                  "Minimal 2 gen signifikan diperlukan. Longgarkan filter pada slider."))
    
    samp <- intersect(colnames(vst_mat), coldata$sample_id)
    mat_sub <- vst_mat[df$ensembl_id, samp, drop = FALSE]
    rownames(mat_sub) <- make.unique(as.character(df$label_id))
    
    ann_col <- data.frame(Kondisi = coldata$condition[match(samp, coldata$sample_id)],
                          row.names = samp)
    pheatmap(mat_sub, scale = "row", clustering_method = "ward.D2",
             annotation_col = ann_col, annotation_colors = list(Kondisi = COL_COND),
             show_colnames = FALSE, fontsize_row = 8.5,
             main = paste("Clustered Heatmap Top", nrow(df), "Gen Signifikan (VST, z-score)"))
  })
  
  # PCA
  output$pca_plot <- renderPlot({
    ggplot(pca_df, aes(PC1, PC2, color = condition)) +
      geom_point(size = 3.5, alpha = 0.85) +
      stat_ellipse(level = 0.90, linetype = "dashed") +
      scale_color_manual(values = COL_COND) +
      labs(title = "PCA Transkriptom Pulau Pankreas",
           x = paste0("PC1: ", percentVar[1], "% variansi"),
           y = paste0("PC2: ", percentVar[2], "% variansi"), color = "Kelompok") +
      theme_minimal(base_size = 13) + theme(legend.position = "top")
  })
  
  # Tabel DEG
  deg_tbl <- reactive({
    reactive_deg() %>%
      select(Simbol_Gen = gene_symbol, Ensembl_ID = ensembl_id, BaseMean = baseMean,
             log2FC = log2FoldChange, P_Value = pvalue, Padj = padj, Status = status_dinamis) %>%
      arrange(Padj)
  })
  output$deg_table <- renderDT({
    datatable(deg_tbl(), filter = "top", rownames = FALSE,
              options = list(pageLength = 10, scrollX = TRUE)) %>%
      formatRound(c("BaseMean", "log2FC"), 3) %>% formatSignif(c("P_Value", "Padj"), 3)
  })
  output$dl_deg <- downloadHandler(
    filename = function() "DEG_T2D_vs_ND.csv",
    content  = function(file) write.csv(deg_tbl(), file, row.names = FALSE))
  
  # PPI
  output$val_mini_table <- renderTable({
    val_summary %>% select(Metode = metode, Komunitas = jumlah_komunitas,
                           Modularitas = modularity_obs, Z_Score = z_score)
  }, digits = 3)
  
  nodes_sel <- reactive({
    if (input$selected_comm == "Semua Komunitas") nodes_df
    else filter(nodes_df, community_label == input$selected_comm)
  })
  
  output$ppi_network_plot <- renderPlot({
    nodes_plot <- nodes_sel()
    validate(need(nrow(nodes_plot) > 0, "Tidak ada protein pada komunitas ini."))
    
    # edges_df sudah membawa koordinat (x_from, y_from, x_to, y_to), jadi tidak perlu join lagi
    edges_coords <- edges_df %>%
      filter(from %in% nodes_plot$name, to %in% nodes_plot$name)
    top_hubs <- nodes_plot %>% arrange(desc(degree)) %>% head(15)
    
    g <- ggplot() +
      geom_segment(data = edges_coords, aes(x = x_from, y = y_from, xend = x_to, yend = y_to),
                   color = "grey80", alpha = 0.35, linewidth = 0.3) +
      geom_point(data = nodes_plot, aes(x, y, size = degree, color = community_label), alpha = 0.88) +
      geom_text_repel(data = top_hubs, aes(x, y, label = gene_symbol),
                      size = 3.5, fontface = "bold", max.overlaps = 15) +
      scale_size_continuous(range = c(2, 8), name = "Degree") +
      labs(title = paste("Jaringan PPI, klasterisasi", best_method),
           subtitle = paste(nrow(nodes_plot), "protein dan", nrow(edges_coords), "interaksi"),
           color = "Komunitas") +
      theme_void(base_size = 13) + theme(legend.position = "right")
    # Warna modul sama dengan hasil skrip PPI bila palet tersedia
    if (!is.null(pal_modules)) g <- g + scale_color_manual(values = pal_modules)
    g
  }) %>% bindCache(input$selected_comm)
  
  output$mod_summary_table <- renderDT({
    mod_summary %>%
      select(Modul = modul_label, Jumlah_Protein = jumlah_protein, Up = upregulated,
             Down = downregulated, Rata2_log2FC = rata2_log2FC, Top_Hub_Genes = top_hub_genes,
             Jalur_Utama = jalur_utama_deskripsi, FDR = jalur_utama_fdr) %>%
      datatable(options = list(pageLength = 7, scrollX = TRUE), rownames = FALSE) %>%
      formatRound("Rata2_log2FC", 2) %>% formatSignif("FDR", 3)
  })
  
  output$mod_enrich_table <- renderDT({
    df_enr <- mod_enrich
    if (input$selected_comm != "Semua Komunitas") {
      ids <- unique(nodes_df$community_id[nodes_df$community_label == input$selected_comm])
      df_enr <- df_enr %>% filter(as.character(community_id) %in% as.character(ids))
    }
    df_enr %>%
      select(Komunitas_ID = community_id, Kategori = category, Term = term,
             Deskripsi = description, Jumlah_Gen = number_of_genes, FDR = fdr,
             Terkait_Islet = terkait_metabolik_islet) %>%
      arrange(FDR) %>%
      datatable(options = list(pageLength = 7, scrollX = TRUE), rownames = FALSE) %>%
      formatSignif("FDR", 3)
  })
  
  nodes_tbl <- reactive({
    nodes_sel() %>%
      select(Simbol_Gen = gene_symbol, Komunitas = community_label, Peran = peran_topologi,
             Degree = degree, Betweenness = betweenness, Eigenvector = eigenvector,
             log2FC = log2FoldChange, Padj = padj) %>%
      arrange(desc(Degree))
  })
  output$ppi_nodes_table <- renderDT({
    datatable(nodes_tbl(), filter = "top", rownames = FALSE,
              options = list(pageLength = 10, scrollX = TRUE)) %>%
      formatRound(c("Betweenness", "Eigenvector", "log2FC"), 3) %>% formatSignif("Padj", 3)
  })
  output$dl_nodes <- downloadHandler(
    filename = function() "sentralitas_PPI.csv",
    content  = function(file) write.csv(nodes_tbl(), file, row.names = FALSE))
  
  # Interpretasi biologis terpadu (seluruh komunitas, ambang dari slider)
  output$bio_hub_table <- renderTable({
    nodes_df %>% arrange(desc(degree)) %>% head(10) %>%
      transmute(
        Gen = as.character(gene_symbol),
        Modul = as.character(community_label),
        Degree = round(degree, 2),
        log2FC = round(log2FoldChange, 2),
        Padj = format(signif(padj, 3), scientific = TRUE),
        Status = klasifikasi(padj, log2FoldChange, input$padj_thresh, input$lfc_thresh))
  }, digits = 2, striped = TRUE, na = "-")
  
  output$bio_interpretation_ui <- renderUI({
    df_deg  <- reactive_deg()
    up      <- df_deg %>% filter(status_dinamis == "Upregulated") %>% arrange(padj)
    down    <- df_deg %>% filter(status_dinamis == "Downregulated") %>% arrange(padj)
    n_up <- nrow(up); n_down <- nrow(down); n_deg <- n_up + n_down
    
    hubs_deg <- nodes_df %>% arrange(desc(degree)) %>% head(10) %>%
      filter(klasifikasi(padj, log2FoldChange, input$padj_thresh, input$lfc_thresh) != "Tidak Signifikan")
    
    enr <- mod_enrich %>%
      mutate(fdr_num = suppressWarnings(as.numeric(as.character(fdr)))) %>%
      filter(!is.na(fdr_num), fdr_num < 0.05) %>% arrange(fdr_num)
    enr_islet <- enr %>% filter(is_yes(terkait_metabolik_islet))
    
    mod_top <- mod_summary %>%
      mutate(fdr_num = suppressWarnings(as.numeric(as.character(jalur_utama_fdr)))) %>%
      arrange(desc(abs(rata2_log2FC))) %>% head(3)
    
    tagList(
      h5("1. Temuan Ekspresi Diferensial"),
      p("Pada ambang padj < ", strong(input$padj_thresh), " dan |log2FC| >= ", strong(input$lfc_thresh),
        ", terdapat ", strong(n_deg), " gen diferensial dari ", strong(nrow(df_deg)),
        " gen yang dianalisis: ", strong(n_up), " upregulated dan ", strong(n_down),
        " downregulated pada T2D dibanding ND."),
      if (n_deg == 0) {
        div(class = "alert alert-warning",
            "Tidak ada gen yang memenuhi kriteria. Longgarkan ambang pada menu Ekspresi Gen.")
      } else {
        layout_columns(
          col_widths = c(6, 6),
          card(card_header("Top 5 Upregulated"), card_body(daftar_gen(head(up, 5)))),
          card(card_header("Top 5 Downregulated"), card_body(daftar_gen(head(down, 5)))))
      },
      hr(),
      
      h5("2. Temuan Jaringan PPI"),
      p("Jaringan memuat ", strong(nrow(nodes_df)), " protein dalam ", strong(nrow(mod_summary)),
        " modul (", best_method, "). Berikut 10 hub dengan degree tertinggi beserta status ekspresinya."),
      tableOutput("bio_hub_table"),
      hr(),
      
      h5("3. Temuan Modul dan Jalur Fungsional"),
      if (nrow(enr) == 0) {
        p("Tidak ditemukan jalur dengan FDR < 0,05.")
      } else {
        p("Terdapat ", strong(nrow(enr)), " hasil pengayaan dengan FDR < 0,05, ",
          strong(nrow(enr_islet)), " di antaranya ditandai kata kunci metabolik/islet pada pipeline ",
          "(penanda ini juga mencakup peradangan dan matriks ekstraseluler, sehingga perlu dibaca hati-hati). ",
          "Jalur terkuat: ", gabung_nama(head(enr$description, 3)), ".")
      },
      if (nrow(mod_top) > 0) {
        tagList(
          p("Modul dengan pergeseran ekspresi rata-rata terbesar:"),
          tags$ul(lapply(seq_len(nrow(mod_top)), function(i) {
            tags$li(strong(as.character(mod_top$modul_label[i])),
                    paste0(": ", mod_top$jumlah_protein[i], " protein (",
                           mod_top$upregulated[i], " up, ", mod_top$downregulated[i],
                           " down), rata-rata log2FC ", round(mod_top$rata2_log2FC[i], 2),
                           "; jalur utama ", as.character(mod_top$jalur_utama_deskripsi[i]),
                           " (FDR ", ifelse(is.na(mod_top$fdr_num[i]), "-", signif(mod_top$fdr_num[i], 3)), ")."))
          })))
      },
      hr(),
      
      h5("4. Sintesis Biologis"),
      tags$ul(
        tags$li(
          if (nrow(hubs_deg) > 0) {
            paste0(nrow(hubs_deg), " dari 10 hub utama juga merupakan gen diferensial (",
                   gabung_nama(hubs_deg$gene_symbol),
                   "), sehingga menjadi kandidat prioritas untuk ditelusuri lebih lanjut.")
          } else {
            "Tidak ada dari 10 hub utama yang tergolong gen diferensial pada ambang ini; posisi sentral dalam jaringan tidak selalu disertai perubahan ekspresi."
          }),
        tags$li(
          if (nrow(enr_islet) > 0) {
            paste0("Jalur yang ditandai pada pipeline meliputi ",
                   gabung_nama(head(enr_islet$description, 3)),
                   ". Periksa apakah jalur tersebut benar-benar metabolik islet atau mencerminkan peradangan dan remodeling matriks ekstraseluler.")
          } else {
            "Belum ada jalur signifikan yang ditandai terkait metabolisme islet; interpretasi fungsional perlu bertumpu pada anotasi dan literatur."
          })
      ),
      div(class = "alert alert-secondary",
          strong("Batasan interpretasi: "),
          "perubahan ekspresi dan posisi hub adalah petunjuk asosiatif, bukan bukti sebab-akibat terhadap T2D. ",
          "Data RNA-Seq bulk tidak membedakan tipe sel, desain tidak menyesuaikan kovariat donor, dan log2FC tidak disusutkan, sehingga kenaikan gen imun dapat mencerminkan perubahan komposisi sel. ",
          "Kandidat perlu divalidasi eksperimental dan didukung literatur.")
    )
  })
}

shinyApp(ui, server)