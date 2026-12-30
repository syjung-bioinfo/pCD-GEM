# Per-donor GSVA scores of glycolysis and fatty acid oxidation for all 22 cell types
# (Supplementary Fig. 7). Cell types that meet the testing rules of pseudobulk_comparison.R
# (>= 3 donors per group, residual df with ~ group + batch) are scored as there and flagged
# tested = TRUE. The others use every donor with >= MIN_CELLS cells and an expression filter
# on group alone, and are not tested.
suppressMessages({
  library(Seurat); library(edgeR); library(limma); library(GSVA)
  library(org.Hs.eg.db); library(AnnotationDbi)
})
RES <- "data/singlecell/results"
MIN_CELLS <- 10

o  <- readRDS("data/input_data/rectum_treatment_naive_CD.rds")
md <- o@meta.data
md$group <- factor(ifelse(md$macro_IF == "IF" & md$micro_IF == "IF", "Inflamed",
                   ifelse(md$macro_IF == "NI" & md$micro_IF == "NI", "Non-inflamed", NA)),
                   levels = c("Non-inflamed", "Inflamed"))
keep <- !is.na(md$group)
CNT  <- GetAssayData(o, assay = "RNA", layer = "counts")[, keep]
md   <- md[keep, ]
genes <- rownames(CNT)

go_set <- function(id) sort(intersect(unique(na.omit(suppressMessages(AnnotationDbi::select(
  org.Hs.eg.db, keys = id, keytype = "GOALL", columns = "SYMBOL"))$SYMBOL)), genes))
GLYCOLYSIS <- intersect(c("HK1", "HK2", "HK3", "GCK", "GPI", "PFKL", "PFKM", "PFKP",
  "ALDOA", "ALDOB", "ALDOC", "TPI1", "GAPDH", "PGK1", "PGAM1", "PGAM2", "ENO1", "ENO2",
  "ENO3", "PKM", "PKLR"), genes)
# The five sets of pseudobulk_comparison.R, kept identical so that the scores match it.
SETS <- list(Glycolysis = GLYCOLYSIS, FAO = go_set("GO:0006635"),
             Serine = c("PHGDH", "PSAT1", "PSPH"),
             `IFN-γ response` = go_set("GO:0034341"), `TNF response` = go_set("GO:0034612"))

score_ct <- function(ct) {
  idx <- which(md$cell_typev2 == ct)
  d   <- droplevels(factor(md$donor[idx]))
  idx <- idx[d %in% names(which(table(d) >= MIN_CELLS))]
  if (!length(idx)) return(NULL)
  d   <- droplevels(factor(md$donor[idx]))
  if (nlevels(d) < 2) return(NULL)
  mm  <- Matrix::sparse.model.matrix(~ 0 + d); colnames(mm) <- levels(d)
  mat <- round(as.matrix(CNT[, idx, drop = FALSE] %*% mm))
  cd  <- md[match(colnames(mat), md$donor), c("group", "batch")]
  cd$group <- droplevels(cd$group); cd$batch <- droplevels(factor(cd$batch))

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
  es <- gsva(gsvaParam(cpm(y, log = TRUE, prior.count = 3), SETS,
                       minSize = 5, kcdf = "Gaussian"), verbose = FALSE)
  es <- es[intersect(c("Glycolysis", "FAO"), rownames(es)), , drop = FALSE]
  if (!nrow(es)) return(NULL)
  data.frame(ct22 = ct, donor = rep(colnames(es), each = nrow(es)),
             set = rep(rownames(es), ncol(es)), score = as.vector(es),
             group = rep(as.character(cd$group), each = nrow(es)), tested = tested)
}

out <- do.call(rbind, lapply(sort(unique(md$cell_typev2)), function(k)
  tryCatch(score_ct(k), error = function(e) { message("[skip] ", k, ": ", conditionMessage(e)); NULL })))

ref <- read.csv(file.path(RES, "GSVA_scores_donor.csv"))
m <- merge(ref, out[out$tested, ], by = c("ct22", "donor", "set"))
cat(sprintf("tested rows: here %d, reference %d, matched %d, max |diff| %.2e\n",
            sum(out$tested), nrow(ref), nrow(m), max(abs(m$score.x - m$score.y))))
print(table(out$ct22[!duplicated(out[, c("ct22", "donor")])],
            out$group[!duplicated(out[, c("ct22", "donor")])]))
write.csv(out, file.path(RES, "GSVA_scores_donor_allcelltypes.csv"), row.names = FALSE)
