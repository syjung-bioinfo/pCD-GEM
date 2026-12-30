# Per-donor GSVA scores of glycolysis and fatty acid oxidation per cell type, and the
# batch-adjusted group difference with its 95% CI (Fig. 6G, H). The scoring repeats
# pseudobulk_comparison.R and is checked against its GSVA_ct22.csv.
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

gsva_ct <- function(ct) {
  idx <- which(md$cell_typev2 == ct)
  d   <- droplevels(factor(md$donor[idx]))
  idx <- idx[d %in% names(which(table(d) >= MIN_CELLS))]
  d   <- droplevels(factor(md$donor[idx]))
  mm  <- Matrix::sparse.model.matrix(~ 0 + d); colnames(mm) <- levels(d)
  mat <- round(as.matrix(CNT[, idx, drop = FALSE] %*% mm))
  cd  <- md[match(colnames(mat), md$donor), c("group", "batch")]
  cd$group <- droplevels(cd$group); cd$batch <- droplevels(factor(cd$batch))
  if (nlevels(cd$group) < 2 || min(table(cd$group)) < 3) return(NULL)
  design <- model.matrix(~ group + batch, data = cd)
  q <- qr(design); design <- design[, q$pivot[seq_len(q$rank)], drop = FALSE]
  if (!"groupInflamed" %in% colnames(design) || nrow(design) - ncol(design) < 2) return(NULL)
  y <- DGEList(mat); y <- y[filterByExpr(y, design), , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y)
  es <- gsva(gsvaParam(cpm(y, log = TRUE, prior.count = 3), SETS,
                       minSize = 5, kcdf = "Gaussian"), verbose = FALSE)
  if (nrow(es) < 1) return(NULL)
  tt <- topTable(eBayes(lmFit(es, design)), coef = "groupInflamed", number = Inf,
                 sort.by = "none", confint = 0.95)
  list(stat  = data.frame(ct22 = ct, set = rownames(tt), diff = tt$logFC, P = tt$P.Value,
                          CI.L = tt$CI.L, CI.R = tt$CI.R),
       score = data.frame(ct22 = ct, donor = rep(colnames(es), each = nrow(es)),
                          set = rep(rownames(es), ncol(es)), score = as.vector(es),
                          group = rep(as.character(cd$group), each = nrow(es))))
}

gv <- lapply(sort(unique(md$cell_typev2)), function(k)
  tryCatch(gsva_ct(k), error = function(e) NULL))
gv <- gv[!vapply(gv, is.null, logical(1))]
stat  <- do.call(rbind, lapply(gv, `[[`, "stat"))
score <- do.call(rbind, lapply(gv, `[[`, "score"))

ref <- read.csv(file.path(RES, "GSVA_ct22.csv"))
m <- merge(ref, stat, by = c("ct22", "set"), suffixes = c("_ref", "_new"))
cat(sprintf("matched %d of %d reference rows; max |diff| %.2e, max |P| %.2e\n",
            nrow(m), nrow(ref), max(abs(m$diff_ref - m$diff_new)), max(abs(m$P_ref - m$P_new))))
stopifnot(nrow(m) == nrow(ref), max(abs(m$diff_ref - m$diff_new)) < 1e-6)

# BH across cell types within each set.
eff <- stat[stat$set %in% c("Glycolysis", "FAO"), ]
eff$FDR <- ave(eff$P, eff$set, FUN = function(p) p.adjust(p, "BH"))
write.csv(eff, file.path(RES, "GSVA_effects.csv"), row.names = FALSE)

out <- score[score$set %in% c("Glycolysis", "FAO"), ]
write.csv(out, file.path(RES, "GSVA_scores_donor.csv"), row.names = FALSE)
cat("wrote", nrow(out), "rows\n")
