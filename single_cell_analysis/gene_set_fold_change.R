# Mean voom log2 fold change (inflamed / non-inflamed) of the glycolysis and fatty acid
# oxidation genes per cell type (Fig. 6F), from pseudobulk_voom_ct22.csv. A gene
# counts only in cell types where it passed the expression filter. Descriptive; the set-level
# test is GSVA + limma.
suppressMessages({ library(org.Hs.eg.db); library(AnnotationDbi) })
RES <- "data/singlecell/results"
de <- read.csv(file.path(RES, "pseudobulk_voom_ct22.csv"))
GLYCOLYSIS <- c("HK1", "HK2", "HK3", "GCK", "GPI", "PFKL", "PFKM", "PFKP", "ALDOA",
  "ALDOB", "ALDOC", "TPI1", "GAPDH", "PGK1", "PGAM1", "PGAM2", "ENO1", "ENO2", "ENO3",
  "PKM", "PKLR")
FAO <- unique(na.omit(suppressMessages(AnnotationDbi::select(
  org.Hs.eg.db, keys = "GO:0006635", keytype = "GOALL", columns = "SYMBOL"))$SYMBOL))
out <- do.call(rbind, lapply(split(de, de$ct22), function(d) data.frame(
  ct22 = d$ct22[1],
  gly = mean(d$logFC[d$gene %in% GLYCOLYSIS]), n_gly = sum(d$gene %in% GLYCOLYSIS),
  fao = mean(d$logFC[d$gene %in% FAO]), n_fao = sum(d$gene %in% FAO))))
write.csv(out, file.path(RES, "glycolysis_vs_FAO_voom.csv"), row.names = FALSE)
cat("org.Hs.eg.db", as.character(packageVersion("org.Hs.eg.db")), "| GO source date:",
    subset(metadata(org.Hs.eg.db), name == "GOSOURCEDATE")$value, "| FAO genes", length(FAO), "\n")
print(out[order(-out$gly), ], row.names = FALSE, digits = 2)
