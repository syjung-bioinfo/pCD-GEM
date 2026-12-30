# Per-donor pseudobulk log2 CPM of the seven candidate genes by cell type (Supplementary
# Fig. 6), built as for the voom test in pseudobulk_comparison.R. Values are not batch
# corrected; the test carried batch as a covariate. Cell types that fail the testing rules are
# kept with tested = FALSE, using every donor with MIN_CELLS cells and an expression filter on
# group alone.
suppressMessages({ library(Seurat); library(edgeR) })
RES <- "data/singlecell/results"
MIN_CELLS <- 10
GENES <- c("TPI1", "GAPDH", "PGK1", "GK", "PHGDH", "PSAT1", "PSPH")

o  <- readRDS("data/input_data/rectum_treatment_naive_CD.rds")
md <- o@meta.data
md$group <- factor(ifelse(md$macro_IF == "IF" & md$micro_IF == "IF", "Inflamed",
                   ifelse(md$macro_IF == "NI" & md$micro_IF == "NI", "Non-inflamed", NA)),
                   levels = c("Non-inflamed", "Inflamed"))
keep <- !is.na(md$group)
CNT  <- GetAssayData(o, assay = "RNA", layer = "counts")[, keep]
md   <- md[keep, ]

one <- function(ct) {
  idx <- which(md$cell_typev2 == ct)
  d   <- droplevels(factor(md$donor[idx]))
  idx <- idx[d %in% names(which(table(d) >= MIN_CELLS))]
  d   <- droplevels(factor(md$donor[idx]))
  mm  <- Matrix::sparse.model.matrix(~ 0 + d); colnames(mm) <- levels(d)
  mat <- round(as.matrix(CNT[, idx, drop = FALSE] %*% mm))
  cd  <- md[match(colnames(mat), md$donor), c("group", "batch")]
  cd$group <- droplevels(cd$group); cd$batch <- droplevels(factor(cd$batch))
  if (ncol(mat) < 2) return(NULL)
  tested <- FALSE
  if (nlevels(cd$group) == 2 && min(table(cd$group)) >= 3) {
    design <- model.matrix(~ group + batch, data = cd)
    q <- qr(design); design <- design[, q$pivot[seq_len(q$rank)], drop = FALSE]
    tested <- "groupInflamed" %in% colnames(design) && nrow(design) - ncol(design) >= 2
  }
  y <- DGEList(mat)
  y <- if (tested) y[filterByExpr(y, design), , keep.lib.sizes = FALSE]
       else y[filterByExpr(y, group = cd$group), , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y)
  lc <- cpm(y, log = TRUE)
  g  <- intersect(GENES, rownames(lc))
  if (!length(g)) return(NULL)
  data.frame(ct22 = ct, gene = rep(g, ncol(lc)), donor = rep(colnames(lc), each = length(g)),
             logCPM = as.vector(lc[g, , drop = FALSE]),
             group = rep(as.character(cd$group), each = length(g)), tested = tested)
}
out <- do.call(rbind, lapply(sort(unique(md$cell_typev2)), function(k)
  tryCatch(one(k), error = function(e) NULL)))

# The cell type x gene pairs must match the voom test table.
ref <- read.csv(file.path(RES, "pseudobulk_voom_ct22.csv"))
ref <- unique(ref[ref$gene %in% GENES, c("ct22", "gene")])
mine <- unique(out[out$tested, c("ct22", "gene")])
cat(sprintf("pairs: here %d, test table %d, in both %d\n", nrow(mine), nrow(ref),
            nrow(merge(mine, ref))))
write.csv(out, file.path(RES, "pseudobulk_logCPM_module.csv"), row.names = FALSE)
cat("wrote", nrow(out), "rows\n")
