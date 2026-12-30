#!/usr/bin/env Rscript
# msVIPER: regulator activity in CD vs Control on the CD regulon, with NES averaged over
# 100 bootstrap signatures.

cat("Loading required libraries...\n")

required_packages <- c("viper", "Biobase", "dplyr")

for (pkg in required_packages) {
  if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
    stop(sprintf("Package '%s' is required but not installed. Please install it first.", pkg))
  }
}

cat("All required libraries loaded successfully.\n\n")

GRN <- "data/grn"
cat(sprintf("Loading data from %s...\n", GRN))

check_file <- function(filepath) {
  if (!file.exists(filepath)) {
    stop(sprintf("Required file not found: %s", filepath))
  }
  return(TRUE)
}

load_expression_matrix <- function(filename) {
  tryCatch({
    check_file(filename)
    data <- read.table(filename, header = TRUE, sep = "\t", row.names = 1, check.names = FALSE)
    cat(sprintf("  Loaded %s: %d genes x %d samples\n", filename, nrow(data), ncol(data)))
    return(as.matrix(data))
  }, error = function(e) {
    stop(sprintf("Error loading %s: %s", filename, e$message))
  })
}

load_regulon <- function(filename) {
  tryCatch({
    check_file(filename)
    regulon <- readRDS(filename)
    cat(sprintf("  Loaded %s: %d regulons\n", filename, length(regulon)))
    return(regulon)
  }, error = function(e) {
    stop(sprintf("Error loading %s: %s", filename, e$message))
  })
}

expr_Control <- load_expression_matrix(file.path(GRN, "tpm_matrix_Control.txt"))
expr_CD <- load_expression_matrix(file.path(GRN, "tpm_matrix_CD.txt"))

regulon_CD <- load_regulon(file.path(GRN, "outputs/regulon_CD.rds"))

cat("\nData loading completed successfully.\n\n")

cat("Integrating data for comparisons...\n")

integrate_data <- function(expr_disease, expr_control, disease_name = "Disease") {
  common_genes <- intersect(rownames(expr_disease), rownames(expr_control))

  if (length(common_genes) == 0) {
    stop("No common genes found between disease and control samples")
  }

  expr_disease_subset <- expr_disease[common_genes, , drop = FALSE]
  expr_control_subset <- expr_control[common_genes, , drop = FALSE]

  expr_combined <- cbind(expr_disease_subset, expr_control_subset)

  phenotype <- c(rep("Disease", ncol(expr_disease_subset)),
                 rep("Control", ncol(expr_control_subset)))
  names(phenotype) <- colnames(expr_combined)

  cat(sprintf("  %s vs Control: %d common genes, %d disease samples, %d control samples\n",
              disease_name, length(common_genes),
              ncol(expr_disease_subset), ncol(expr_control_subset)))

  return(list(expr = expr_combined, phenotype = phenotype))
}

cd_data <- integrate_data(expr_CD, expr_Control, "CD")
expr_cd_vs_control <- cd_data$expr
phenotype_cd <- cd_data$phenotype

cat("\nData integration completed.\n\n")

run_msviper_analysis <- function(expr_matrix, phenotype, regulon,
                                  comparison_name, n_bootstrap = 100) {

  cat(sprintf("\n========== Running msVIPER Analysis: %s ==========\n", comparison_name))

  # 1. Bootstrap t-statistic signatures, resampling samples with replacement
  cat("Step 1: Generating bootstrap signatures...\n")

  disease_idx <- which(phenotype == "Disease")
  control_idx <- which(phenotype == "Control")

  tryCatch({
    pdata <- data.frame(
      condition = phenotype,
      row.names = colnames(expr_matrix)
    )
    phenoData <- new("AnnotatedDataFrame", data = pdata)
    eset <- ExpressionSet(assayData = expr_matrix, phenoData = phenoData)

    bootstrap_sigs <- lapply(1:n_bootstrap, function(i) {
      boot_idx <- sample(ncol(expr_matrix), replace = TRUE)
      boot_expr <- expr_matrix[, boot_idx, drop = FALSE]
      boot_pheno <- phenotype[boot_idx]

      colnames(boot_expr) <- paste0("boot", i, "_sample", seq_len(ncol(boot_expr)))

      boot_pdata <- data.frame(
        condition = boot_pheno,
        row.names = colnames(boot_expr)
      )
      boot_phenoData <- new("AnnotatedDataFrame", data = boot_pdata)
      boot_eset <- ExpressionSet(assayData = boot_expr, phenoData = boot_phenoData)

      sig <- rowTtest(boot_eset, "condition", "Disease", "Control")$statistic
      names(sig) <- rownames(expr_matrix)
      return(sig)
    })

    main_signature <- rowTtest(eset, "condition", "Disease", "Control")$statistic
    names(main_signature) <- rownames(expr_matrix)

    signature <- list(
      signature = main_signature,
      bootstrap = bootstrap_sigs
    )

    cat(sprintf("  Generated %d bootstrap signatures\n", length(signature$bootstrap)))
  }, error = function(e) {
    stop(sprintf("Error in signature generation: %s", e$message))
  })

  # 2. Permutation null signatures (not used for the P values below)
  cat("Step 2: Generating null model via permutation...\n")

  tryCatch({
    null_sigs <- lapply(1:n_bootstrap, function(i) {
      perm_pheno <- sample(phenotype)

      perm_expr <- expr_matrix
      colnames(perm_expr) <- paste0("perm", i, "_", colnames(expr_matrix))

      perm_pdata <- data.frame(
        condition = perm_pheno,
        row.names = colnames(perm_expr)
      )
      perm_phenoData <- new("AnnotatedDataFrame", data = perm_pdata)
      perm_eset <- ExpressionSet(assayData = perm_expr, phenoData = perm_phenoData)

      sig <- rowTtest(perm_eset, "condition", "Disease", "Control")$statistic
      names(sig) <- rownames(expr_matrix)
      return(sig)
    })

    cat(sprintf("  Generated %d null model permutations\n", length(null_sigs)))
  }, error = function(e) {
    stop(sprintf("Error in null model generation: %s", e$message))
  })

  # 3. VIPER on each bootstrap signature
  cat("Step 3: Running VIPER on bootstrap signatures...\n")

  tryCatch({
    viper_results_list <- lapply(1:length(signature$bootstrap), function(i) {
      viper(
        signature$bootstrap[[i]],
        regulon,
        minsize = 10,
        verbose = FALSE,
        pleiotropy = TRUE,
        eset.filter = FALSE
      )
    })

    cat(sprintf("  Completed VIPER on %d bootstrap samples\n", length(viper_results_list)))
  }, error = function(e) {
    stop(sprintf("Error in VIPER: %s", e$message))
  })

  # 4. Mean and SD of NES over the bootstraps
  cat("Step 4: Aggregating bootstrap results...\n")

  tryCatch({
    all_nes <- do.call(cbind, viper_results_list)

    mean_nes <- rowMeans(all_nes, na.rm = TRUE)
    sd_nes <- apply(all_nes, 1, sd, na.rm = TRUE)

    integrated_results <- list(
      es = list(
        nes = all_nes,
        mean_nes = mean_nes,
        sd_nes = sd_nes
      ),
      regulon = regulon,
      signature = signature$signature,
      phenotype = phenotype
    )

    cat(sprintf("  Aggregated results for %d regulators\n", length(mean_nes)))
  }, error = function(e) {
    stop(sprintf("Error in bootstrap aggregation: %s", e$message))
  })

  return(integrated_results)
}

cat(paste0("\n", strrep("=", 80), "\n"))
cat("ANALYSIS: CD vs Control\n")
cat(paste0(strrep("=", 80), "\n"))

msviper_cd <- run_msviper_analysis(
  expr_matrix = expr_cd_vs_control,
  phenotype = phenotype_cd,
  regulon = regulon_CD,
  comparison_name = "CD vs Control",
  n_bootstrap = 100
)

perform_shadow_analysis <- function(msviper_result, top_n = 25, comparison_name) {
  cat(sprintf("\nPerforming shadow analysis for %s...\n", comparison_name))

  tryCatch({
    shadow_result <- shadow(
      msviper_result,
      regulators = top_n,
      verbose = FALSE
    )
    cat(sprintf("  Shadow analysis completed: %d master regulators identified\n",
                length(shadow_result$regulon)))
    return(shadow_result)
  }, error = function(e) {
    cat(sprintf("  Warning: Shadow analysis failed: %s\n", e$message))
    cat("  Returning original msVIPER results without shadow correction\n")
    return(msviper_result)
  })
}

shadow_cd <- perform_shadow_analysis(msviper_cd, top_n = 25, "CD vs Control")

extract_results <- function(msviper_result, shadow_result, comparison_name) {
  cat(sprintf("\nExtracting results for %s...\n", comparison_name))

  nes_matrix <- msviper_result$es$nes

  mean_nes <- msviper_result$es$mean_nes
  sd_nes <- msviper_result$es$sd_nes

  # P from the ratio of mean NES to its bootstrap SD, two-sided normal (Methods)
  z_scores <- mean_nes / (sd_nes + 1e-10)  # Add small constant to avoid division by zero
  p_values <- 2 * pnorm(-abs(z_scores))  # Two-tailed test

  fdr <- p.adjust(p_values, method = "fdr")

  results_df <- data.frame(
    Regulator = names(mean_nes),
    NES = mean_nes,
    SD = sd_nes,
    Z_score = z_scores,
    p.value = p_values,
    FDR = fdr,
    row.names = NULL
  )

  results_df <- results_df[order(abs(results_df$NES), decreasing = TRUE), ]

  results_df$Status <- ifelse(results_df$NES > 0, "Activated", "Repressed")

  cat(sprintf("  Extracted %d regulators\n", nrow(results_df)))
  cat(sprintf("  Activated: %d, Repressed: %d\n",
              sum(results_df$Status == "Activated"),
              sum(results_df$Status == "Repressed")))

  return(results_df)
}

results_cd <- extract_results(msviper_cd, shadow_cd, "CD vs Control")

save_results <- function(results_df, msviper_result, comparison_name) {
  cat(sprintf("\nSaving results for %s...\n", comparison_name))

  csv_file <- file.path(GRN, sprintf("msviper_results_%s.csv", gsub(" ", "_", comparison_name)))

  tryCatch({
    write.csv(results_df, file = csv_file, row.names = FALSE, quote = FALSE)
    cat(sprintf("  Saved CSV: %s\n", csv_file))
  }, error = function(e) {
    cat(sprintf("  Error saving CSV: %s\n", e$message))
  })

  cat("  Results saved successfully\n")
}

save_results(results_cd, msviper_cd, "CD vs Control")

cat(paste0("\n", strrep("=", 80), "\n"))
cat("ANALYSIS SUMMARY\n")
cat(paste0(strrep("=", 80), "\n\n"))

cat("CD vs Control Analysis:\n")
cat(sprintf("  Total regulators: %d\n", nrow(results_cd)))
cat(sprintf("  Activated (NES > 0): %d\n", sum(results_cd$NES > 0)))
cat(sprintf("  Repressed (NES < 0): %d\n", sum(results_cd$NES < 0)))
if (!all(is.na(results_cd$FDR))) {
  cat(sprintf("  Significant (FDR < 0.05): %d\n", sum(results_cd$FDR < 0.05, na.rm = TRUE)))
}
cat("\n  Top 10 Master Regulators:\n")
print(head(results_cd[, c("Regulator", "NES", "Z_score", "p.value", "FDR", "Status")], 10))

cat(paste0("\n", strrep("=", 80), "\n"))
cat("Analysis completed successfully!\n")
cat(sprintf("Output files generated in: %s\n", GRN))
cat("\nGenerated files:\n")
cat("  - msVIPER results: msviper_results_*.csv\n")
cat(paste0(strrep("=", 80), "\n"))

