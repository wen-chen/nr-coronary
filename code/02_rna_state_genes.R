# Step 2c: genes that separate contractile from modulated smooth muscle cells, for an independent state axis (step 10).
# Counts are summed by donor and cell type; donors with at least 20 nuclei of both types are compared in pairs.
#
# Usage:  Rscript code/02_rna_state_genes.R <GSE328800_coronary_RNA_annotated.rds> <output directory>
# Output: rna_state_genes.csv  (log2_fc: modulated minus contractile; share_up: fraction of donors with a positive difference)
suppressMessages(library(Matrix))
args <- commandArgs(TRUE)
obj <- readRDS(args[1]); md <- attr(obj, "meta.data"); assay <- attr(obj, "assays")[[1]]
cnt <- attr(assay, "counts")
if (is.null(cnt) || !nrow(cnt)) {                                   # Seurat v5 layers
  ly <- attr(assay, "layers"); cnt <- ly[[grep("^counts", names(ly))[1]]]
  rownames(cnt) <- attr(assay, "features")@.Data
}
rm(obj, assay)
type <- as.character(md$cell.type); keep <- type %in% c("SMC", "modSMC")
g <- factor(paste(type, md$sample, sep = "|")[keep]); cnt <- cnt[, keep]
P <- as.matrix(cnt %*% sparseMatrix(i = seq_along(g), j = as.integer(g), x = 1, dims = c(length(g), nlevels(g))))
colnames(P) <- levels(g)
P <- P[, table(g)[colnames(P)] >= 20]; P <- P[rowSums(P) >= 200, ]
L <- log2(t(t(P) / colSums(P)) * 1e6 + 1)
donor <- function(t) sub(".*\\|", "", grep(paste0("^", t, "\\|"), colnames(L), value = TRUE))
u <- intersect(donor("SMC"), donor("modSMC"))
D <- L[, paste0("modSMC|", u)] - L[, paste0("SMC|", u)]
p <- apply(D, 1, function(x) suppressWarnings(wilcox.test(x)$p.value))
out <- data.frame(gene = rownames(L), log2_fc = signif(rowMeans(D), 6), share_up = signif(rowMeans(D > 0), 6),
                  p = signif(p, 6), q = signif(p.adjust(p, "BH"), 6))
write.csv(out, file.path(args[2], "rna_state_genes.csv"), row.names = FALSE, quote = FALSE)
cat(length(u), "donors,", nrow(out), "genes\n")
