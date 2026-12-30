# GSE290695 rectum: donor pseudobulk voom/limma per cell type, GSVA pathway scores and
# cell-type composition, Inflamed vs Non-inflamed.

options(verbose = FALSE)

suppressMessages({library(Seurat)
                  library(dplyr)})

# Treatment-naive pediatric CD, 32 donors, 81,469 cells.
BASE <- "data/singlecell"
RDS  <- "data/input_data/rectum_treatment_naive_CD.rds"
rec <- readRDS(RDS)

# The active assay is the integrated one (2,000 features); differential expression needs all
# genes.
DefaultAssay(rec) <- "RNA"
rec

# Donor-level labels: macro_IF is endoscopic and micro_IF histological inflammation.

md <- rec@meta.data

donor_tab <- unique(md[, c("donor", "macro_IF", "micro_IF", "sex", "ancestry", "batch")])
donor_tab <- donor_tab[order(as.integer(sub("donor", "", donor_tab$donor))), ]
donor_tab$n_cells <- as.integer(table(md$donor)[as.character(donor_tab$donor)])

cat("donor", nrow(donor_tab), "| cell", nrow(md), "| tissue", unique(md$tissue), "\n\n")
print(donor_tab, row.names = FALSE)

cat("\n=== donor-level macro_IF x micro_IF ===\n")
print(table(macro = donor_tab$macro_IF, micro = donor_tab$micro_IF))

cat("\n=== cell_typev2 ===\n")
print(table(md$cell_typev2))

# Only donors whose endoscopic and histological labels agree are kept: Inflamed = IF in both,
# Non-inflamed = NI in both. The five discordant donors are dropped.
md <- rec@meta.data
rec$infl_group <- factor(case_when(md$macro_IF == "IF" & md$micro_IF == "IF" ~ "Inflamed",
                                   md$macro_IF == "NI" & md$micro_IF == "NI" ~ "Non-inflamed",
                                   TRUE ~ "discordant"),
                         levels = c("Inflamed", "Non-inflamed", "discordant"))
rec <- subset(rec, cells = colnames(rec)[rec$infl_group != "discordant"])
rec$infl_group <- droplevels(rec$infl_group)
rec$donor      <- droplevels(factor(rec$donor))

donor_grp <- unique(rec@meta.data[, c("donor", "infl_group")])
print(table(donor_grp$infl_group))
stopifnot(sum(donor_grp$infl_group == "Inflamed") == 7, sum(donor_grp$infl_group == "Non-inflamed") == 20)

# Cell-type order (cell_typev2, 22 types).
CT22 <- c("Stem Cell", "TA Cell", "Colonocyte", "Mature Colonocyte", "Goblet Cell",
          "Tuft Cell", "Enteroendocrine Cell",
          "Macrophage", "Monocyte", "Mast Cell",
          "CD4 T Cell", "CD8 T Cell", "NK/CD8 T Cell", "Ambig. T Cell", "ILC3",
          "Naive B Cell", "Memory B Cell", "Cycling B Cell", "Ambig. B Cell", "Plasma Cell",
          "Mesenchymal Cell", "Endothelial Cell")

rec$ct22 <- factor(as.character(rec$cell_typev2), levels = CT22)
stopifnot(!anyNA(rec$ct22))

# IF (7 donors) vs NI (20 donors). The donor is the unit of analysis, since cell counts are
# heavily skewed between donors. Cell types stay at the 22-type resolution: merging lineages
# would let differences in subtype composition appear as differences in expression.
MIN_CELLS <- 10          # minimum cells for a donor to enter the test
OUT       <- file.path(BASE, "results")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# Non-inflamed is the reference level, so a positive logFC means higher in IF.
rec$group <- factor(rec$infl_group, levels = c("Non-inflamed", "Inflamed"))

# Candidate genes of the knockdown screen
GLYCO_TARGET <- c("TPI1", "GAPDH", "PGK1")
SERINE       <- c("PHGDH", "PSAT1", "PSPH")
GENES        <- c(GLYCO_TARGET, "GK", SERINE)

# Embden-Meyerhof trunk only; transporters and LDH are left out.
GLYCOLYSIS <- intersect(
  c("HK1", "HK2", "HK3", "GCK", "GPI", "PFKL", "PFKM", "PFKP",
    "ALDOA", "ALDOB", "ALDOC", "TPI1", "GAPDH", "PGK1",
    "PGAM1", "PGAM2", "ENO1", "ENO2", "ENO3", "PKM", "PKLR"),
  rownames(rec[["RNA"]]))

# Mitochondrial fatty acid beta-oxidation: the full GO:0006635 set, with only the genes absent
# from the data removed, so that the set is not chosen after seeing the result.
suppressMessages({library(org.Hs.eg.db); library(AnnotationDbi)})
FAO <- sort(intersect(
  unique(na.omit(suppressMessages(AnnotationDbi::select(
    org.Hs.eg.db, keys = "GO:0006635", keytype = "GOALL", columns = "SYMBOL"))$SYMBOL)),
  rownames(rec[["RNA"]])))
stopifnot(length(FAO) > 40)

# Response signatures: targets induced in the receiving cell, not the cytokine itself.
go_set <- function(id) sort(intersect(
  unique(na.omit(suppressMessages(AnnotationDbi::select(
    org.Hs.eg.db, keys = id, keytype = "GOALL", columns = "SYMBOL"))$SYMBOL)),
  rownames(rec[["RNA"]])))
IFNG_RESP <- go_set("GO:0034341")   # response to interferon-gamma
TNF_RESP  <- go_set("GO:0034612")   # response to tumor necrosis factor

cat("contrast: Inflamed vs Non-inflamed (reference)\n")
cat("glycolysis module:", length(GLYCOLYSIS), "genes (21/21 contained in GO:0006096)\n")
cat("FAO (GO:0006635 beta-oxidation):", length(FAO), "genes\n")
cat("all target genes present:", all(GENES %in% rownames(rec[["RNA"]])), "\n\n")

cat("=== donor counts ===\n")
print(table(unique(rec@meta.data[, c("donor", "group")])$group, useNA = "ifany"))

cat("\n=== cell type x group (cells) ===\n")
print(table(rec$ct22, rec$group, useNA = "ifany"))

# Differential expression per cell type: donor pseudobulk, filterByExpr and TMM, then
# voom/limma on ~ group + batch. The source study used dreamlet, which reduces to this model
# without a random effect. group comes first so that it survives when QR pivoting drops
# batch columns that are collinear within a cell type.
suppressMessages({library(edgeR); library(limma)})

dl_keep <- !is.na(rec$ct22) & !is.na(rec$group)
CNT22   <- GetAssayData(rec, assay = "RNA", layer = "counts")[, dl_keep]
M22     <- rec@meta.data[dl_keep, ]

voom_de <- function(ct) {
  idx <- which(M22$ct22 == ct)
  d   <- droplevels(factor(M22$donor[idx]))
  idx <- idx[d %in% names(which(table(d) >= MIN_CELLS))]
  d   <- droplevels(factor(M22$donor[idx]))

  mm  <- Matrix::sparse.model.matrix(~ 0 + d); colnames(mm) <- levels(d)
  mat <- round(as.matrix(CNT22[, idx, drop = FALSE] %*% mm))

  cd <- M22[match(colnames(mat), M22$donor), c("group", "batch")]
  cd$group <- droplevels(cd$group)
  cd$batch <- droplevels(factor(cd$batch))
  if (nlevels(cd$group) < 2 || min(table(cd$group)) < 3) {
    message(sprintf("[skip] %-22s donor %d (Inflamed %d / Non-inflamed %d)", ct, ncol(mat),
                    sum(cd$group == "Inflamed"), sum(cd$group == "Non-inflamed"))); return(NULL)
  }

  design <- model.matrix(~ group + batch, data = cd)
  q <- qr(design); design <- design[, q$pivot[seq_len(q$rank)], drop = FALSE]
  if (!"groupInflamed" %in% colnames(design) || nrow(design) - ncol(design) < 2) {
    message(sprintf("[skip] %-22s too few df (samples %d, coef %d)",
                    ct, nrow(design), ncol(design))); return(NULL)
  }

  y <- DGEList(mat)
  y <- y[filterByExpr(y, design), , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y)
  fit <- eBayes(lmFit(voom(y, design), design))
  tt  <- topTable(fit, coef = "groupInflamed", number = Inf, sort.by = "none")

  message(sprintf("[ok]   %-22s donor %2d (Inflamed %2d / Non-inflamed %2d)  batch df %d  tested %d",
                  ct, nrow(design), sum(cd$group == "Inflamed"), sum(cd$group == "Non-inflamed"),
                  ncol(design) - 2, nrow(tt)))
  # AveExpr is kept because logFC is not shrunk: a large logFC from a lowly expressed gene is
  # unreliable.
  data.frame(ct22 = ct, gene = rownames(tt), logFC = tt$logFC, AveExpr = tt$AveExpr,
             P.Value = tt$P.Value, FDR = tt$adj.P.Val, row.names = NULL)
}

dl <- do.call(rbind, lapply(levels(M22$ct22), voom_de))
write.csv(dl, file.path(OUT, "pseudobulk_voom_ct22.csv"), row.names = FALSE)

cat("\ngenes at FDR<0.05 per cell type\n")
print(as.data.frame(dl %>% group_by(ct22) %>%
        summarise(tested = n(), sig = sum(FDR < 0.05), .groups = "drop") %>%
        arrange(desc(sig))), row.names = FALSE)

# Candidate genes: logFC (IF / NI) and FDR within each cell type.
tgt <- dl %>%
  filter(gene %in% GENES) %>%
  mutate(gene = factor(gene, levels = GENES),
         ct22 = factor(ct22, levels = levels(rec$ct22))) %>%
  arrange(gene, ct22)

for (g in GENES) {
  cat(sprintf("\n[%s]%s\n", g,
              ifelse(g %in% SERINE, "  (serine, negative control)", "")))
  d <- tgt[tgt$gene == g, ]
  for (i in seq_len(nrow(d))) {
    cat(sprintf("  %-20s logFC %+6.2f   p %8.2g   FDR %8.2g %s\n",
                as.character(d$ct22[i]), d$logFC[i], d$P.Value[i], d$FDR[i],
                ifelse(!is.na(d$FDR[i]) && d$FDR[i] < 0.05, "*", "")))
  }
}

# Pathway scores: GSVA on the same donor pseudobulk, tested with limma on ~ group + batch.
# GSVA is not run on single cells, where the excess of zeros breaks its kernel estimate.
suppressMessages({library(edgeR); library(limma); library(GSVA)})

SETS <- list(Glycolysis = GLYCOLYSIS, FAO = FAO, Serine = SERINE,
             `IFN-γ response` = IFNG_RESP, `TNF response` = TNF_RESP)
CNTG <- GetAssayData(rec, assay = "RNA", layer = "counts")
MG   <- rec@meta.data

gsva_ct <- function(ct) {
  idx <- which(MG$ct22 == ct)
  d   <- droplevels(factor(MG$donor[idx]))
  idx <- idx[d %in% names(which(table(d) >= MIN_CELLS))]
  d   <- droplevels(factor(MG$donor[idx]))
  mm  <- Matrix::sparse.model.matrix(~ 0 + d); colnames(mm) <- levels(d)
  mat <- round(as.matrix(CNTG[, idx, drop = FALSE] %*% mm))

  cd <- MG[match(colnames(mat), MG$donor), c("group", "batch")]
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
  fit <- eBayes(lmFit(es, design))
  tt  <- topTable(fit, coef = "groupInflamed", number = Inf, sort.by = "none")
  list(stat  = data.frame(ct22 = ct, set = rownames(tt), diff = tt$logFC, P = tt$P.Value),
       score = data.frame(ct22 = ct, donor = rep(colnames(es), each = nrow(es)),
                          set = rep(rownames(es), ncol(es)), score = as.vector(es),
                          group = rep(as.character(cd$group), each = nrow(es))))
}

gv <- lapply(levels(MG$ct22), function(k)
  tryCatch(gsva_ct(k), error = function(e) { message("[skip] ", k, ": ", conditionMessage(e)); NULL }))
gv <- gv[!vapply(gv, is.null, logical(1))]

gsva_res <- do.call(rbind, lapply(gv, `[[`, "stat")) %>%
  group_by(set) %>% mutate(FDR = p.adjust(P, "BH")) %>% ungroup()
gsva_score <- do.call(rbind, lapply(gv, `[[`, "score")) %>%
  mutate(group = factor(group, levels = c("Inflamed", "Non-inflamed")))
# minSize applies per set, so the tested cell types are tracked per set, not as one union.
CT_TESTED <- intersect(CT22, unique(gsva_res$ct22))
ct_of  <- function(s) intersect(CT22, unique(gsva_res$ct22[gsva_res$set == s]))
gsva_res   <- gsva_res   %>% mutate(ct22 = factor(ct22, levels = CT_TESTED))
gsva_score <- gsva_score %>% mutate(ct22 = factor(ct22, levels = CT_TESTED))
stopifnot(nlevels(gsva_score$ct22) > 10, !anyNA(gsva_score$score))
write.csv(gsva_res, file.path(OUT, "GSVA_ct22.csv"), row.names = FALSE)

# Whole-tissue pseudobulk: all cell types of a donor pooled, as in bulk RNA-seq. Cell
# composition enters this score.
dA <- droplevels(factor(MG$donor))
mmA <- Matrix::sparse.model.matrix(~ 0 + dA); colnames(mmA) <- levels(dA)
matA <- round(as.matrix(CNTG %*% mmA))
cdA <- MG[match(colnames(matA), MG$donor), c("group", "batch")]
cdA$group <- droplevels(cdA$group); cdA$batch <- droplevels(factor(cdA$batch))
desA <- model.matrix(~ group + batch, data = cdA)
qA <- qr(desA); desA <- desA[, qA$pivot[seq_len(qA$rank)], drop = FALSE]
yA <- DGEList(matA); yA <- yA[filterByExpr(yA, desA), , keep.lib.sizes = FALSE]
yA <- calcNormFactors(yA)
esA <- gsva(gsvaParam(cpm(yA, log = TRUE, prior.count = 3), SETS,
                      minSize = 5, kcdf = "Gaussian"), verbose = FALSE)
ttA <- topTable(eBayes(lmFit(esA, desA)), coef = "groupInflamed", number = Inf, sort.by = "none")
gsva_all_res <- data.frame(set = rownames(ttA), diff = ttA$logFC, P = ttA$P.Value)
gsva_all <- data.frame(donor = rep(colnames(esA), each = nrow(esA)),
                       set   = rep(rownames(esA), ncol(esA)),
                       score = as.vector(esA),
                       group = factor(rep(as.character(cdA$group), each = nrow(esA)),
                                      levels = c("Inflamed", "Non-inflamed")))
cat("whole-tissue pseudobulk — donors", ncol(yA), "| genes tested", nrow(yA),
    "| residual df", nrow(desA) - ncol(desA), "\n")
print(gsva_all_res, row.names = FALSE, digits = 3)

cat("\ncell types tested (union):", length(CT_TESTED), "\n")
for (s in names(SETS)) cat(sprintf("  %-16s %2d\n", s, length(ct_of(s))))
cat("cell types dropped:", paste(setdiff(CT22, CT_TESTED), collapse = ", "), "\n\n")
for (s in names(SETS)) {
  cat(sprintf("=== %s ===\n", s))
  print(as.data.frame(gsva_res %>% filter(set == s) %>% arrange(P) %>%
          transmute(ct22, diff = round(diff, 3), P = signif(P, 2), FDR = signif(FDR, 2)) %>%
          head(6)), row.names = FALSE)
}

# Cell-type fractions per donor (27 donors). .drop = FALSE keeps zero counts, so a rare cell
# type is averaged over all donors rather than only those that have it.
prop <- rec@meta.data %>%
  count(donor, ct22, .drop = FALSE) %>%
  group_by(donor) %>%
  mutate(prop = n / sum(n)) %>%
  ungroup() %>%
  left_join(distinct(rec@meta.data[, c("donor", "group")]), by = "donor") %>%
  mutate(group = factor(group, levels = c("Inflamed", "Non-inflamed")))

stopifnot(nlevels(prop$donor) == 27, nlevels(prop$ct22) == 22,
          !anyNA(prop$prop), !anyNA(prop$group))

write.csv(prop, file.path(OUT, "celltype_proportion_donor.csv"), row.names = FALSE)

# Group mean of the donor fractions, with the standard error over donors.
grp_prop <- prop %>%
  mutate(group = factor(group, levels = c("Non-inflamed", "Inflamed"))) %>%
  group_by(ct22, group) %>%
  summarise(n_donor = n(), mean = mean(prop),
            se = sd(prop) / sqrt(n()), .groups = "drop")

write.csv(grp_prop, file.path(OUT, "celltype_proportion_group.csv"), row.names = FALSE)
