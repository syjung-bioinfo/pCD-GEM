#!/usr/bin/env Rscript

# Key master regulators: CD regulators in the top 25% of |NES| among the top 200 Open Targets
# CD genes (global score) present in the CD network.

suppressMessages({ library(jsonlite); library(dplyr) })

GRN <- "data/grn"

JSON_CD <- "gene_regulatory_network/data/open_targets_CD.json"
NET_CD <- file.path(GRN, "network_CD.txt")

NES_CD <- file.path(GRN, "msviper_results_CD_vs_Control.csv")

HUB_CD <- file.path(GRN, "outputs/hub_CD.csv")
HUB_CONTROL <- file.path(GRN, "outputs/hub_Control.csv")

TARGET_FILE_CD <- file.path(GRN, "filtered_top200_CD_targets_in_network.csv")

HIGH_NES_CD <- file.path(GRN, "high_nes_regulators_top200_targets_CD.csv")

prepare_targets <- function(json_file, network_file, output_file, top_n=200) {
  cat(paste("\n[Part 1] Processing", json_file, "...\n"))

  if(!file.exists(json_file)) { stop(paste("File not found:", json_file)) }
  if(!file.exists(network_file)) { stop(paste("File not found:", network_file)) }

  data <- fromJSON(json_file)
  df <- as.data.frame(data)

  if(!"globalScore" %in% colnames(df)) { stop("globalScore column missing in JSON data") }

  df <- df %>% arrange(desc(globalScore))
  top_targets <- head(df, top_n)

  cat(paste("  Top", top_n, "targets loaded.\n"))

  net_df <- read.table(network_file, header=TRUE, sep="\t", stringsAsFactors=FALSE)
  if(!"Regulator" %in% colnames(net_df)) { stop("Regulator column missing in network file") }

  net_regs <- unique(net_df$Regulator)
  cat(paste("  Network regulators loaded:", length(net_regs), "\n"))

  filtered_df <- top_targets %>% filter(symbol %in% net_regs)
  cat(paste("  Targets remaining after filtering for network regulators:", nrow(filtered_df), "\n"))

  write.csv(filtered_df, output_file, row.names=FALSE)
  cat(paste("  Saved to", output_file, "\n"))
}

consolidate_data <- function(target_file, nes_file, hub_control_file, hub_dis_file, disease_name, output_file) {
  cat(paste("\n[Part 2] Consolidating Data for", disease_name, "...\n"))

  if(!file.exists(target_file)) stop("Target file not found")
  df <- read.csv(target_file, stringsAsFactors = FALSE)

  if("symbol" %in% colnames(df)) {
      df$Regulator <- df$symbol
  } else if (!"Regulator" %in% colnames(df)) {
      stop("Column 'symbol' or 'Regulator' missing.")
  }

  if(!file.exists(nes_file)) stop(paste("NES file not found:", nes_file))
  nes_full <- read.csv(nes_file, stringsAsFactors = FALSE)
  nes_subset <- nes_full %>% select(Regulator, NES)

  df <- merge(df, nes_subset, by="Regulator", all.x=TRUE)

  hub_control <- read.csv(hub_control_file, stringsAsFactors = FALSE) %>%
            select(Regulator, n_targets) %>%
            rename(outdegree_Control = n_targets)

  hub_dis <- read.csv(hub_dis_file, stringsAsFactors = FALSE) %>%
             select(Regulator, n_targets) %>%
             rename(outdegree_Disease = n_targets)

  df <- merge(df, hub_control, by="Regulator", all.x=TRUE)
  df <- merge(df, hub_dis, by="Regulator", all.x=TRUE)

  df$outdegree_Control[is.na(df$outdegree_Control)] <- 0
  df$outdegree_Disease[is.na(df$outdegree_Disease)] <- 0

  df$outdegree_diff <- df$outdegree_Disease - df$outdegree_Control

  df$Disease <- disease_name

  final_cols <- c("Disease", "Regulator", "globalScore", "NES", "outdegree_Control", "outdegree_Disease", "outdegree_diff")
  final_df <- df[, final_cols]

  write.csv(final_df, output_file, row.names=FALSE)
  cat(paste("  Consolidated data saved to:", output_file, "\n"))
}

filter_high_nes <- function(input_file, ref_nes_file, output_file, top_percent=0.25) {
  cat(paste("\n[Part 3] Filtering High NES (Top", top_percent*100, "% |NES| of Global Distribution) for", input_file, "...\n"))

  if(!file.exists(input_file)) { stop(paste("Input file not found:", input_file)) }
  if(!file.exists(ref_nes_file)) { stop(paste("Reference NES file not found:", ref_nes_file)) }

  df <- read.csv(input_file, stringsAsFactors = FALSE)
  ref_df <- read.csv(ref_nes_file, stringsAsFactors = FALSE)

  if(!"NES" %in% colnames(df)) { stop(paste("NES column missing in", input_file)) }
  if(!"NES" %in% colnames(ref_df)) { stop(paste("NES column missing in", ref_nes_file)) }

  ref_count <- nrow(ref_df)
  cat(paste("  Reference NES Regulators:", ref_count, "\n"))

  # Threshold by rank, so that exactly the top 25% are kept without quantile interpolation
  n_top <- ceiling(ref_count * top_percent)
  sorted_abs_nes <- sort(abs(ref_df$NES), decreasing = TRUE)
  threshold <- sorted_abs_nes[n_top]

  input_count <- nrow(df)

  df_filtered <- df %>% filter(abs(NES) >= threshold)
  output_count <- nrow(df_filtered)

  cat(paste("  Global Threshold (Top", top_percent*100, "% |NES|):", round(threshold, 4), "\n"))
  cat(paste("  (Corresponds to rank", n_top, "of", ref_count, "in reference)\n"))
  cat(paste("  Input:", input_count, "-> Filtered:", output_count, "\n"))

  write.csv(df_filtered, output_file, row.names=FALSE)
  cat(paste("  Saved high NES regulators to", output_file, "\n"))
}

prepare_targets(JSON_CD, NET_CD, TARGET_FILE_CD)

consolidate_data(TARGET_FILE_CD, NES_CD, HUB_CONTROL, HUB_CD, "CD", TARGET_FILE_CD)

filter_high_nes(TARGET_FILE_CD, NES_CD, HIGH_NES_CD)

cat("\nPipeline Completed Successfully.\n")
