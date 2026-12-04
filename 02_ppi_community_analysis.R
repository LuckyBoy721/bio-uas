## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(
  echo = TRUE,
  warning = FALSE,
  message = FALSE,
  fig.align = "center"
)


## ----load-packages------------------------------------------------------------
required_pkgs <- c(
  "igraph", "ggplot2", "ggrepel", "dplyr",
  "tibble", "tidyr", "httr", "RColorBrewer", "knitr"
)
missing_pkgs <- required_pkgs[!sapply(required_pkgs, requireNamespace, quietly = TRUE)]
if (length(missing_pkgs) > 0) {
  cat("Menginstal paket yang belum tersedia:", paste(missing_pkgs, collapse = ", "), "\n")
  install.packages(missing_pkgs, repos = "https://cloud.r-project.org")
}

suppressPackageStartupMessages({
  library(igraph)
  library(ggplot2)
  library(ggrepel)
  library(dplyr)
  library(tibble)
  library(tidyr)
  library(httr)
  library(RColorBrewer)
  library(knitr)
})

set.seed(42)
dir.create("data", showWarnings = FALSE, recursive = TRUE)
dir.create("output", showWarnings = FALSE, recursive = TRUE)

# Fungsi pembantu untuk memanggil STRING v12 REST API (TSV) dengan aman
query_string_tsv <- function(method, params) {
  url <- paste0("https://string-db.org/api/tsv/", method)
  resp <- httr::POST(url, body = params, encode = "form", httr::timeout(120))
  httr::stop_for_status(resp)
  txt <- httr::content(resp, as = "text", encoding = "UTF-8")
  if (is.null(txt) || nchar(trimws(txt)) == 0) return(data.frame())
  df <- read.delim(
    text = txt,
    sep = "\t",
    header = TRUE,
    quote = "",
    comment.char = "",
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  colnames(df) <- sub("^#", "", colnames(df))
  df
}


## ----load-deseq2--------------------------------------------------------------
rds_path <- "output/kel4_deseq2_results.rds"
if (!file.exists(rds_path)) {
  stop("File output/kel4_deseq2_results.rds tidak ditemukan! Pastikan working directory berada di folder bio-uas.")
}

deseq_bundle <- readRDS(rds_path)
res_df <- deseq_bundle$res_df

deg_df <- res_df %>%
  filter(
    regulation != "Tidak Signifikan",
    !is.na(gene_symbol),
    gene_symbol != ""
  ) %>%
  arrange(padj, desc(abs(log2FoldChange))) %>%
  distinct(gene_symbol, .keep_all = TRUE)

cat(
  "Jumlah DEG unik berlabel HGNC Symbol:", nrow(deg_df),
  "\n - Upregulated  :", sum(deg_df$regulation == "Upregulated"),
  "\n - Downregulated:", sum(deg_df$regulation == "Downregulated"), "\n"
)


## ----fetch-string-ppi---------------------------------------------------------
map_cache      <- "data/string_mapped_ids.tsv"
edge_cache     <- "data/string_ppi_edges.tsv"
ppi_stat_cache <- "data/string_ppi_enrichment_stat.tsv"

# 2a. Pemetaan Gene Symbol -> STRING Identifier
if (!file.exists(map_cache)) {
  mapped_df <- query_string_tsv(
    "get_string_ids",
    list(
      identifiers     = paste(deg_df$gene_symbol, collapse = "\r"),
      species         = 9606,
      limit           = 1,
      echo_query      = 1,
      caller_identity = "unesa_sainsdata_kel4"
    )
  )
  write.table(mapped_df, map_cache, sep = "\t", row.names = FALSE, quote = FALSE)
} else {
  mapped_df <- read.delim(map_cache, sep = "\t", quote = "", comment.char = "", stringsAsFactors = FALSE)
}

mapped_df <- mapped_df %>% distinct(stringId, .keep_all = TRUE)

deg_mapped <- deg_df %>%
  inner_join(
    mapped_df %>% dplyr::select(queryItem, stringId, preferredName, annotation),
    by = c("gene_symbol" = "queryItem")
  ) %>%
  distinct(preferredName, .keep_all = TRUE)

cat("Gen berhasil dipetakan ke STRING:", nrow(deg_mapped), "protein\n")

# 2b. Ambil interaksi PPI (Confidence Score >= 0.400)
score_cutoff <- 400
if (!file.exists(edge_cache)) {
  ppi_raw <- query_string_tsv(
    "network",
    list(
      identifiers     = paste(deg_mapped$stringId, collapse = "\r"),
      species         = 9606,
      required_score  = score_cutoff,
      network_type    = "functional",
      caller_identity = "unesa_sainsdata_kel4"
    )
  )
  write.table(ppi_raw, edge_cache, sep = "\t", row.names = FALSE, quote = FALSE)
} else {
  ppi_raw <- read.delim(edge_cache, sep = "\t", quote = "", comment.char = "", stringsAsFactors = FALSE)
}

# 2c. Uji Statistik Pengayaan Interaksi PPI Global (STRING PPI Enrichment)
if (!file.exists(ppi_stat_cache)) {
  ppi_enrichment_stat <- query_string_tsv(
    "ppi_enrichment",
    list(
      identifiers     = paste(deg_mapped$stringId, collapse = "\r"),
      species         = 9606,
      required_score  = score_cutoff,
      caller_identity = "unesa_sainsdata_kel4"
    )
  )
  write.table(ppi_enrichment_stat, ppi_stat_cache, sep = "\t", row.names = FALSE, quote = FALSE)
} else {
  ppi_enrichment_stat <- read.delim(ppi_stat_cache, sep = "\t", quote = "", comment.char = "", stringsAsFactors = FALSE)
}

# Bersihkan pasangan edge tak-berarah agar unik
edges_clean <- ppi_raw %>%
  filter(preferredName_A != preferredName_B) %>%
  mutate(
    node1 = pmin(preferredName_A, preferredName_B),
    node2 = pmax(preferredName_A, preferredName_B)
  ) %>%
  group_by(node1, node2) %>%
  summarise(
    weight = max(as.numeric(score), na.rm = TRUE),
    escore = max(as.numeric(escore), na.rm = TRUE),
    dscore = max(as.numeric(dscore), na.rm = TRUE),
    .groups = "drop"
  ) %>%
  filter(node1 %in% deg_mapped$preferredName & node2 %in% deg_mapped$preferredName)

kable(ppi_enrichment_stat, caption = "Hasil Uji Pengayaan Interaksi PPI Global (STRING v12)")


## ----build-graph--------------------------------------------------------------
vertices_in_edges <- unique(c(edges_clean$node1, edges_clean$node2))
vertex_meta <- deg_mapped %>%
  filter(preferredName %in% vertices_in_edges) %>%
  dplyr::select(
    name = preferredName,
    gene_symbol,
    ensembl_id,
    stringId,
    log2FoldChange,
    padj,
    regulation,
    annotation
  )

g_full <- igraph::graph_from_data_frame(
  d = edges_clean,
  vertices = vertex_meta,
  directed = FALSE
)
g_full <- igraph::simplify(g_full, remove.multiple = TRUE, remove.loops = TRUE, edge.attr.comb = "max")

comp   <- igraph::components(g_full)
lcc_id <- which.max(comp$csize)
g_lcc  <- igraph::induced_subgraph(g_full, vids = which(comp$membership == lcc_id))

# Bobot jarak untuk sentralitas jalur terpendek (semakin kuat interaksi = jarak semakin pendek)
igraph::E(g_lcc)$distance <- 1 / igraph::E(g_lcc)$weight

cat("Graf PPI Penuh -> Node:", igraph::vcount(g_full), "| Edge:", igraph::ecount(g_full), "\n")
cat("Graf PPI LCC   -> Node:", igraph::vcount(g_lcc),  "| Edge:", igraph::ecount(g_lcc),  "\n")


## ----community-detection-validation-------------------------------------------
# 4a. Klasterisasi Louvain
set.seed(42)
comm_louvain <- igraph::cluster_louvain(g_lcc, weights = igraph::E(g_lcc)$weight)
mod_louvain  <- igraph::modularity(g_lcc, igraph::membership(comm_louvain), weights = igraph::E(g_lcc)$weight)

# 4b. Klasterisasi Leiden
set.seed(42)
comm_leiden <- igraph::cluster_leiden(
  g_lcc,
  objective_function = "modularity",
  weights = igraph::E(g_lcc)$weight,
  n_iterations = 10
)
mod_leiden <- igraph::modularity(g_lcc, igraph::membership(comm_leiden), weights = igraph::E(g_lcc)$weight)

# Kesesuaian partisi Louvain vs Leiden
nmi_score <- igraph::compare(igraph::membership(comm_louvain), igraph::membership(comm_leiden), method = "nmi")
ari_score <- igraph::compare(igraph::membership(comm_louvain), igraph::membership(comm_leiden), method = "adjusted.rand")

# Pilih metode dengan skor Modularitas Q tertinggi sebagai partisi utama
if (mod_leiden >= mod_louvain) {
  best_method         <- "Leiden"
  best_membership_raw <- as.integer(igraph::membership(comm_leiden))
  best_mod_obs        <- mod_leiden
} else {
  best_method         <- "Louvain"
  best_membership_raw <- as.integer(igraph::membership(comm_louvain))
  best_mod_obs        <- mod_louvain
}

# Urutkan nomor komunitas berdasarkan ukuran anggota (Modul 1 = terbesar, dst.)
comm_sizes   <- sort(table(best_membership_raw), decreasing = TRUE)
rank_map     <- setNames(seq_along(comm_sizes), names(comm_sizes))
ordered_comm <- unname(rank_map[as.character(best_membership_raw)])

igraph::V(g_lcc)$community_id <- ordered_comm
igraph::V(g_lcc)$louvain_raw  <- as.integer(igraph::membership(comm_louvain))
igraph::V(g_lcc)$leiden_raw   <- as.integer(igraph::membership(comm_leiden))

# 4c. Uji Permutasi Degree-Preserving Rewiring (500 iterasi)
n_perm <- 500
null_mod_louvain <- numeric(n_perm)
null_mod_leiden  <- numeric(n_perm)

set.seed(42)
for (i in seq_len(n_perm)) {
  g_rand <- igraph::rewire(g_lcc, with = igraph::keeping_degseq(niter = igraph::ecount(g_lcc) * 5))
  igraph::E(g_rand)$weight <- sample(igraph::E(g_lcc)$weight)
  cl_lv <- igraph::cluster_louvain(g_rand, weights = igraph::E(g_rand)$weight)
  cl_ld <- igraph::cluster_leiden(
    g_rand, objective_function = "modularity",
    weights = igraph::E(g_rand)$weight, n_iterations = 3
  )
  null_mod_louvain[i] <- igraph::modularity(g_rand, igraph::membership(cl_lv), weights = igraph::E(g_rand)$weight)
  null_mod_leiden[i]  <- igraph::modularity(g_rand, igraph::membership(cl_ld), weights = igraph::E(g_rand)$weight)
}

z_louvain <- (mod_louvain - mean(null_mod_louvain)) / sd(null_mod_louvain)
p_louvain <- (1 + sum(null_mod_louvain >= mod_louvain)) / (n_perm + 1)

z_leiden  <- (mod_leiden - mean(null_mod_leiden)) / sd(null_mod_leiden)
p_leiden  <- (1 + sum(null_mod_leiden >= mod_leiden)) / (n_perm + 1)

validation_summary <- tibble(
  metode = c("Louvain", "Leiden"),
  jumlah_komunitas = c(
    length(unique(igraph::membership(comm_louvain))),
    length(unique(igraph::membership(comm_leiden)))
  ),
  modularity_obs = round(c(mod_louvain, mod_leiden), 4),
  modularity_null_mean = round(c(mean(null_mod_louvain), mean(null_mod_leiden)), 4),
  modularity_null_sd = round(c(sd(null_mod_louvain), sd(null_mod_leiden)), 4),
  z_score = round(c(z_louvain, z_leiden), 2),
  p_value_permutation = signif(c(p_louvain, p_leiden), 4),
  nmi_louvain_vs_leiden = round(nmi_score, 4),
  ari_louvain_vs_leiden = round(ari_score, 4),
  string_ppi_expected_edges = ppi_enrichment_stat$expected_number_of_edges[1],
  string_ppi_observed_edges = ppi_enrichment_stat$number_of_edges[1],
  string_ppi_pvalue = ppi_enrichment_stat$p_value[1]
)

kable(validation_summary, caption = "Perbandingan & Validasi Statistik Klasterisasi Komunitas Louvain vs Leiden")


## ----centrality-metrics-------------------------------------------------------
deg_vec   <- igraph::degree(g_lcc)
str_vec   <- igraph::strength(g_lcc, weights = igraph::E(g_lcc)$weight)
betw_vec  <- igraph::betweenness(g_lcc, directed = FALSE, weights = igraph::E(g_lcc)$distance, normalized = TRUE)
close_vec <- igraph::closeness(g_lcc, weights = igraph::E(g_lcc)$distance, normalized = TRUE)
eig_vec   <- igraph::eigen_centrality(g_lcc, directed = FALSE, weights = igraph::E(g_lcc)$weight)$vector

set.seed(42)
coords <- igraph::layout_with_fr(g_lcc, weights = igraph::E(g_lcc)$weight, niter = 1000)

deg_thresh  <- quantile(deg_vec, 0.90, na.rm = TRUE)
betw_thresh <- quantile(betw_vec, 0.90, na.rm = TRUE)

nodes_df <- igraph::as_data_frame(g_lcc, what = "vertices") %>%
  mutate(
    degree        = as.integer(deg_vec[name]),
    strength      = round(str_vec[name], 3),
    betweenness   = round(betw_vec[name], 5),
    closeness     = round(close_vec[name], 5),
    eigenvector   = round(eig_vec[name], 5),
    x             = coords[, 1],
    y             = coords[, 2],
    peran_topologi = case_when(
      degree >= deg_thresh & betweenness >= betw_thresh ~ "Hub-Bottleneck",
      degree >= deg_thresh                              ~ "Hub",
      betweenness >= betw_thresh                        ~ "Bottleneck",
      TRUE                                              ~ "Reguler"
    )
  ) %>%
  arrange(desc(degree), desc(betweenness))

kable(
  nodes_df %>%
    dplyr::select(name, regulation, log2FoldChange, community_id, degree, strength, betweenness, eigenvector, peran_topologi) %>%
    slice_head(n = 15),
  digits = 4,
  caption = "15 Protein dengan Sentralitas Tertinggi pada Jaringan PPI Pulau Pankreas T2D"
)


## ----module-enrichment--------------------------------------------------------
enrich_cache <- "data/string_module_enrichment.tsv"

major_modules <- nodes_df %>%
  count(community_id, name = "n_genes") %>%
  filter(n_genes >= 5) %>%
  arrange(community_id)

if (!file.exists(enrich_cache)) {
  enrich_list <- list()
  for (cid in major_modules$community_id) {
    mod_genes <- nodes_df %>%
      filter(community_id == cid) %>%
      pull(stringId)

    Sys.sleep(0.4)
    enr_df <- tryCatch(
      query_string_tsv(
        "enrichment",
        list(
          identifiers     = paste(mod_genes, collapse = "\r"),
          species         = 9606,
          caller_identity = "unesa_sainsdata_kel4"
        )
      ),
      error = function(e) data.frame()
    )

    if (nrow(enr_df) > 0) {
      enr_df$community_id <- cid
      enrich_list[[as.character(cid)]] <- enr_df
    }
  }
  module_enrichment_raw <- bind_rows(enrich_list)
  write.table(module_enrichment_raw, enrich_cache, sep = "\t", row.names = FALSE, quote = FALSE)
} else {
  module_enrichment_raw <- read.delim(enrich_cache, sep = "\t", quote = "", comment.char = "", stringsAsFactors = FALSE)
}

metabolic_keywords <- paste(
  c("metabol", "insulin", "glucose", "glycoly", "gluconeogen", "diabetes",
    "pancrea", "secretion", "lipid", "fatty acid", "amino acid", "fructose",
    "aldolase", "hormone", "transport", "calcium", "camp", "ampk", "pi3k",
    "extracellular matrix", "collagen", "inflammatory", "vesicle", "exocytosis"),
  collapse = "|"
)

if (nrow(module_enrichment_raw) > 0) {
  module_enrichment <- module_enrichment_raw %>%
    mutate(
      fdr = as.numeric(fdr),
      p_value = as.numeric(p_value),
      number_of_genes = as.integer(number_of_genes)
    ) %>%
    filter(
      category %in% c("KEGG", "Reactome", "WikiPathways", "Process"),
      !is.na(fdr),
      fdr < 0.05
    ) %>%
    mutate(
      terkait_metabolik_islet = grepl(metabolic_keywords, description, ignore.case = TRUE)
    ) %>%
    arrange(community_id, fdr, desc(number_of_genes))
} else {
  module_enrichment <- tibble()
}

module_summary <- nodes_df %>%
  group_by(community_id) %>%
  summarise(
    jumlah_protein = n(),
    upregulated    = sum(regulation == "Upregulated"),
    downregulated  = sum(regulation == "Downregulated"),
    rata2_log2FC   = round(mean(log2FoldChange, na.rm = TRUE), 3),
    top_hub_genes  = paste(head(name[order(-degree, -betweenness)], 5), collapse = ", "),
    .groups = "drop"
  ) %>%
  left_join(
    module_enrichment %>%
      mutate(cat_prio = ifelse(category %in% c("KEGG", "Reactome", "WikiPathways"), 1, 2)) %>%
      arrange(community_id, cat_prio, fdr) %>%
      group_by(community_id) %>%
      slice_head(n = 1) %>%
      ungroup() %>%
      dplyr::select(
        community_id,
        jalur_utama_kategori = category,
        jalur_utama_id = term,
        jalur_utama_deskripsi = description,
        jalur_utama_fdr = fdr
      ),
    by = "community_id"
  ) %>%
  mutate(
    modul_label = ifelse(
      jumlah_protein >= 5,
      paste0("Modul ", community_id, " (n=", jumlah_protein, ")"),
      "Modul Kecil (<5 protein)"
    ),
    jalur_utama_deskripsi = ifelse(
      is.na(jalur_utama_deskripsi),
      "Belum ada jalur signifikan (FDR < 0.05)",
      jalur_utama_deskripsi
    )
  )

label_lookup <- setNames(module_summary$modul_label, module_summary$community_id)
nodes_df$community_label <- unname(label_lookup[as.character(nodes_df$community_id)])

node_coords <- nodes_df %>% dplyr::select(name, x, y, community_id, community_label)
edges_plot_df <- igraph::as_data_frame(g_lcc, what = "edges") %>%
  left_join(node_coords, by = c("from" = "name")) %>%
  rename(x_from = x, y_from = y, comm_from = community_id, label_from = community_label) %>%
  left_join(node_coords, by = c("to" = "name")) %>%
  rename(x_to = x, y_to = y, comm_to = community_id, label_to = community_label) %>%
  mutate(intra_module = comm_from == comm_to)

kable(
  module_summary %>%
    filter(jumlah_protein >= 5) %>%
    dplyr::select(community_id, jumlah_protein, upregulated, downregulated, top_hub_genes, jalur_utama_kategori, jalur_utama_deskripsi, jalur_utama_fdr),
  digits = 4,
  caption = "Ringkasan Komunitas/Modul Protein Utama beserta Jalur Biologis/Metabolik Teratas"
)


## ----plot-ppi-network, fig.width=11, fig.height=8-----------------------------
unique_labels <- unique(module_summary$modul_label)
major_labels  <- unique_labels[unique_labels != "Modul Kecil (<5 protein)"]
n_major       <- length(major_labels)
base_pal      <- colorRampPalette(brewer.pal(min(max(n_major, 3), 12), "Paired"))(max(n_major, 1))
pal_modules   <- setNames(base_pal[seq_len(n_major)], major_labels)
if ("Modul Kecil (<5 protein)" %in% unique_labels) {
  pal_modules["Modul Kecil (<5 protein)"] <- "#9CA3AF"
}

hub_labels_df <- nodes_df %>%
  filter(community_label != "Modul Kecil (<5 protein)") %>%
  group_by(community_id) %>%
  slice_head(n = 2) %>%
  ungroup() %>%
  bind_rows(
    nodes_df %>% filter(name %in% c("SLC2A2", "ALDOB", "ARG2", "DKK3", "SAA1", "CHL1"))
  ) %>%
  distinct(name, .keep_all = TRUE)

p_net <- ggplot() +
  geom_segment(
    data = edges_plot_df,
    aes(x = x_from, y = y_from, xend = x_to, yend = y_to, alpha = intra_module),
    color = "#94A3B8",
    linewidth = 0.35,
    show.legend = FALSE
  ) +
  scale_alpha_manual(values = c("TRUE" = 0.55, "FALSE" = 0.18)) +
  geom_point(
    data = nodes_df,
    aes(x = x, y = y, fill = community_label, size = degree, shape = regulation),
    color = "#1E293B",
    stroke = 0.35,
    alpha = 0.92
  ) +
  scale_fill_manual(values = pal_modules) +
  scale_shape_manual(values = c("Upregulated" = 21, "Downregulated" = 24)) +
  scale_size_continuous(range = c(2.2, 8.5)) +
  geom_label_repel(
    data = hub_labels_df,
    aes(x = x, y = y, label = name),
    size = 2.9,
    fontface = "bold",
    fill = alpha("white", 0.85),
    box.padding = 0.35,
    max.overlaps = 30,
    show.legend = FALSE
  ) +
  guides(
    fill = guide_legend(override.aes = list(shape = 21, size = 4.2), order = 1),
    shape = guide_legend(override.aes = list(size = 3.8, fill = "#475569"), order = 2),
    size = guide_legend(order = 3)
  ) +
  labs(
    title = paste0("Deteksi Komunitas Jaringan PPI Pulau Pankreas T2D (Metode ", best_method, ")"),
    subtitle = sprintf(
      "LCC: %d protein, %d interaksi (STRING >= 0.4) | Modularitas Q = %.3f (Z = %.2f, p = %.4g)",
      igraph::vcount(g_lcc), igraph::ecount(g_lcc),
      best_mod_obs,
      ifelse(best_method == "Leiden", z_leiden, z_louvain),
      ifelse(best_method == "Leiden", p_leiden, p_louvain)
    ),
    fill = "Komunitas / Modul",
    shape = "Regulasi T2D",
    size = "Degree"
  ) +
  theme_void(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 13, hjust = 0.5, margin = margin(t = 8, b = 3)),
    plot.subtitle = element_text(size = 10, hjust = 0.5, color = "#334155", margin = margin(b = 8)),
    legend.position = "right",
    plot.background = element_rect(fill = "white", color = NA),
    plot.margin = margin(10, 12, 10, 12)
  )

ggsave("output/04_ppi_community_network.png", p_net, width = 11, height = 8, dpi = 300)
p_net


## ----plot-modularity-validation, fig.width=9.5, fig.height=5------------------
perm_df <- bind_rows(
  tibble(Metode = "Louvain", Q_null = null_mod_louvain),
  tibble(Metode = "Leiden",  Q_null = null_mod_leiden)
)
obs_lines <- tibble(
  Metode = c("Louvain", "Leiden"),
  Q_obs  = c(mod_louvain, mod_leiden),
  label  = c(
    sprintf("Q_obs = %.3f\n(Z = %.1f, p = %.3g)", mod_louvain, z_louvain, p_louvain),
    sprintf("Q_obs = %.3f\n(Z = %.1f, p = %.3g)", mod_leiden,  z_leiden,  p_leiden)
  )
)

p_val <- ggplot(perm_df, aes(x = Q_null, fill = Metode)) +
  geom_histogram(bins = 30, alpha = 0.75, color = "white") +
  geom_vline(data = obs_lines, aes(xintercept = Q_obs), color = "#DC2626", linetype = "dashed", linewidth = 1) +
  geom_text(
    data = obs_lines,
    aes(x = Q_obs, y = Inf, label = label),
    hjust = 1.08, vjust = 1.5, size = 3.4, fontface = "bold", color = "#991B1B"
  ) +
  facet_wrap(~ Metode, ncol = 2, scales = "free_y") +
  scale_fill_manual(values = c("Louvain" = "#2563EB", "Leiden" = "#0D9488")) +
  labs(
    title = "Validasi Statistik Modularitas Jaringan PPI (Uji Permutasi Degree-Preserving)",
    subtitle = sprintf(
      "Distribusi Null (%d jaringan acak berderajat setara) vs Modularitas Aktual | NMI = %.3f, ARI = %.3f",
      n_perm, nmi_score, ari_score
    ),
    x = "Skor Modularitas (Q)",
    y = "Frekuensi Jaringan Acak"
  ) +
  theme_bw(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold"),
    legend.position = "none",
    strip.background = element_rect(fill = "#F1F5F9")
  )

ggsave("output/05_ppi_modularity_validation.png", p_val, width = 9.5, height = 5, dpi = 300)
p_val


## ----plot-hub-centrality, fig.width=9.5, fig.height=6.5-----------------------
top25_hubs <- nodes_df %>% slice_head(n = 25)

p_hub <- ggplot(nodes_df, aes(x = degree, y = betweenness, color = community_label, shape = regulation)) +
  geom_vline(xintercept = deg_thresh, linetype = "dotted", color = "#64748B") +
  geom_hline(yintercept = betw_thresh, linetype = "dotted", color = "#64748B") +
  geom_point(aes(size = abs(log2FoldChange)), alpha = 0.85) +
  geom_text_repel(
    data = top25_hubs,
    aes(label = name),
    size = 3.1,
    fontface = "bold",
    max.overlaps = 25,
    show.legend = FALSE
  ) +
  scale_color_manual(values = pal_modules) +
  scale_shape_manual(values = c("Upregulated" = 16, "Downregulated" = 17)) +
  scale_size_continuous(range = c(2, 6)) +
  labs(
    title = "Pemetaan Sentralitas Protein pada Jaringan PPI (Hub vs Bottleneck)",
    subtitle = "Garis putus-putus menandai persentil ke-90 Degree (Hub) dan Betweenness Centrality (Bottleneck)",
    x = "Degree Centrality (Jumlah Interaksi Langsung)",
    y = "Normalized Betweenness Centrality",
    color = "Komunitas / Modul",
    shape = "Regulasi",
    size = "|log2FC|"
  ) +
  theme_bw(base_size = 11) +
  theme(plot.title = element_text(face = "bold"))

ggsave("output/06_ppi_hub_centrality.png", p_hub, width = 9.5, height = 6.5, dpi = 300)
p_hub


## ----plot-module-enrichment, fig.width=11, fig.height=7.5---------------------
if (nrow(module_enrichment) > 0) {
  top_enr_plot <- module_enrichment %>%
    mutate(
      cat_prio = ifelse(category %in% c("KEGG", "Reactome", "WikiPathways"), 1, 2),
      neg_log10_fdr = -log10(pmax(fdr, 1e-300)),
      modul_nama = paste0("Modul ", community_id),
      term_short = ifelse(
        nchar(description) > 52,
        paste0(substr(description, 1, 49), "..."),
        description
      ),
      term_label = paste0("[", category, "] ", term_short)
    ) %>%
    arrange(community_id, cat_prio, fdr) %>%
    group_by(community_id) %>%
    slice_head(n = 4) %>%
    ungroup()

  p_enr <- ggplot(
    top_enr_plot,
    aes(x = neg_log10_fdr, y = reorder(term_label, neg_log10_fdr), color = category, size = number_of_genes)
  ) +
    geom_point(alpha = 0.9) +
    facet_grid(modul_nama ~ ., scales = "free_y", space = "free_y") +
    scale_color_brewer(palette = "Dark2") +
    scale_size_continuous(range = c(3, 8)) +
    labs(
      title = "Pengayaan Fungsional & Modul Protein Metabolik per Komunitas PPI",
      subtitle = "Empat jalur teratas (KEGG / Reactome / WikiPathways / GO Biological Process, FDR < 0.05) tiap modul",
      x = "-log10(FDR)",
      y = NULL,
      color = "Basis Data",
      size = "Jumlah Gen"
    ) +
    theme_bw(base_size = 10.5) +
    theme(
      plot.title = element_text(face = "bold"),
      strip.text.y = element_text(angle = 0, face = "bold"),
      strip.background = element_rect(fill = "#F1F5F9")
    )

  ggsave("output/07_ppi_module_enrichment.png", p_enr, width = 11, height = 7.5, dpi = 300)
  print(p_enr)
}


## ----export-outputs-----------------------------------------------------------
write.csv(nodes_df,           "output/kel4_ppi_nodes_centrality.csv",  row.names = FALSE)
write.csv(edges_plot_df,      "output/kel4_ppi_edges.csv",             row.names = FALSE)
write.csv(module_summary,     "output/kel4_ppi_module_summary.csv",    row.names = FALSE)
write.csv(module_enrichment,  "output/kel4_ppi_module_enrichment.csv", row.names = FALSE)
write.csv(validation_summary, "output/kel4_ppi_validation_stats.csv",  row.names = FALSE)

ppi_bundle <- list(
  best_method        = best_method,
  nodes_df           = nodes_df,
  edges_df           = edges_plot_df,
  module_summary     = module_summary,
  module_enrichment  = module_enrichment,
  validation_summary = validation_summary,
  perm_null_df       = perm_df,
  pal_modules        = pal_modules,
  graph_lcc          = g_lcc
)
saveRDS(ppi_bundle, "output/kel4_ppi_results.rds")

cat("Seluruh berkas CSV, PNG (300 DPI), dan output/kel4_ppi_results.rds berhasil disimpan!\n")

