# CD and Control regulons from the ARACNe-AP networks, and regulator out-degree (hubs).

GRN <- "data/grn"
dir.create(file.path(GRN, "outputs"), showWarnings = FALSE)

load_aracne_network <- function(file_path) {
    cat("Loading network from:", file_path, "\n")
    data <- read.table(file_path, header = TRUE, sep = "\t",
                      stringsAsFactors = FALSE)
    return(data)
}

network_Control <- load_aracne_network(file.path(GRN, "network_Control.txt"))
network_CD <- load_aracne_network(file.path(GRN, "network_CD.txt"))

cat("\nNetwork structure:\n")
head(network_Control)

cat("\nNetwork sizes:\n")
cat("Control:", nrow(network_Control), "edges\n")
cat("CD:", nrow(network_CD), "edges\n")

# Mode of regulation is the sign of the Spearman correlation between regulator and target;
# likelihood is the MI.
aracne_to_regulon <- function(network_df, expr_matrix, likelihood_threshold = 0) {

    regulators <- unique(network_df$Regulator)
    regulon <- list()

    for (reg in regulators) {
        targets_df <- network_df[network_df$Regulator == reg, ]
        tfmode_values <- numeric(nrow(targets_df))
        likelihood_values <- numeric(nrow(targets_df))
        target_names <- character(nrow(targets_df))

        for (i in 1:nrow(targets_df)) {
            target <- targets_df$Target[i]

            if (reg %in% rownames(expr_matrix) && target %in% rownames(expr_matrix)) {
                cor_value <- cor(as.numeric(expr_matrix[reg, ]),
                                as.numeric(expr_matrix[target, ]),
                                method = "spearman")
                tfmode_values[i] <- ifelse(cor_value > 0, 1, -1)
                likelihood_values[i] <- targets_df$MI[i]
                target_names[i] <- target
            }
        }

        valid_idx <- target_names != ""
        if (sum(valid_idx) > 0) {
            regulon[[reg]] <- list(
                tfmode = setNames(tfmode_values[valid_idx], target_names[valid_idx]),
                likelihood = setNames(likelihood_values[valid_idx], target_names[valid_idx])
            )
        }
    }

    cat("Created regulon with", length(regulon), "regulators\n")

    n_activation <- sum(sapply(regulon, function(x) sum(x$tfmode == 1)))
    n_repression <- sum(sapply(regulon, function(x) sum(x$tfmode == -1)))
    cat("Total edges:", n_activation + n_repression,
        "(Activation:", n_activation, ", Repression:", n_repression, ")\n")

    return(regulon)
}

expr_Control <- read.table(file.path(GRN, "tpm_matrix_Control.txt"), header = TRUE, row.names = 1)
expr_CD <- read.table(file.path(GRN, "tpm_matrix_CD.txt"), header = TRUE, row.names = 1)

regulon_Control <- aracne_to_regulon(network_Control, expr_Control)
regulon_CD <- aracne_to_regulon(network_CD, expr_CD)

saveRDS(regulon_Control, file.path(GRN, "outputs/regulon_Control.rds"))
saveRDS(regulon_CD, file.path(GRN, "outputs/regulon_CD.rds"))

get_network_stats <- function(network_df, name) {
    n_edges <- nrow(network_df)
    n_regulators <- length(unique(network_df$Regulator))
    n_targets <- length(unique(network_df$Target))
    n_genes <- length(unique(c(network_df$Regulator, network_df$Target)))
    avg_mi <- mean(network_df$MI)

    reg_counts <- table(network_df$Regulator)
    avg_targets_per_reg <- mean(reg_counts)

    cat("\n===", name, "Network Statistics ===\n")
    cat("Total edges:", n_edges, "\n")
    cat("Unique regulators:", n_regulators, "\n")
    cat("Unique targets:", n_targets, "\n")
    cat("Total unique genes:", n_genes, "\n")
    cat("Average MI:", round(avg_mi, 4), "\n")
    cat("Average targets per regulator:", round(avg_targets_per_reg, 2), "\n")

    return(list(
        name = name,
        edges = n_edges,
        regulators = n_regulators,
        targets = n_targets,
        genes = n_genes,
        avg_mi = avg_mi,
        avg_targets = avg_targets_per_reg,
        reg_counts = reg_counts
    ))
}

stats_Control <- get_network_stats(network_Control, "Control")
stats_CD <- get_network_stats(network_CD, "CD")

identify_hub_regulators <- function(network_df, top_n = NULL) {
    reg_counts <- table(network_df$Regulator)
    sorted_counts <- sort(reg_counts, decreasing = TRUE)

    if (is.null(top_n)) {
        top_hubs <- sorted_counts
    } else {
        top_hubs <- sorted_counts[1:min(top_n, length(sorted_counts))]
    }
    return(data.frame(
        Regulator = names(top_hubs),
        n_targets = as.numeric(top_hubs),
        row.names = NULL
    ))
}

hubs_Control <- identify_hub_regulators(network_Control)
hubs_CD <- identify_hub_regulators(network_CD)

write.csv(hubs_Control, file = file.path(GRN, "outputs/hub_Control.csv"), row.names=FALSE)
write.csv(hubs_CD, file = file.path(GRN, "outputs/hub_CD.csv"), row.names=FALSE)
