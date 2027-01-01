# Step 2a (Figure 2): detection of hormone receptors and steroid-metabolizing enzymes by cell type.
# The readout is the detection rate of each gene as a percentile among 200 genes of similar overall
# abundance, because low-abundance transcripts are often missed in single-nucleus data.
#
# Usage:  Rscript code/02_rna_detection.R <GSE328800_coronary_RNA_annotated.rds> <output directory>
# Needs:  R >= 4.4 with Matrix and SeuratObject (about 7 GB of memory)
# Output: rna_detection.csv, rna_donor_level.csv, rna_donors.csv
suppressMessages(library(Matrix))
args <- commandArgs(TRUE); RDS <- args[1]; OUT <- args[2]
CELLTYPE <- "cell.type"

PANEL <- list(
  `Nuclear receptor` = c("ESR1","ESR2","GPER1","AR","PGR","NR3C1","NR3C2","THRA","THRB","PPARG","PPARD",
                         "VDR","RXRA","NR1D1","ESRRA"),
  `Steroid synthesis` = c("STAR","CYP11A1","CYP17A1","CYP19A1","HSD3B1","HSD17B1","HSD17B7","HSD17B12",
                          "SRD5A1","SRD5A2","AKR1C3"),
  `Steroid inactivation / activation` = c("HSD11B1","HSD11B2","HSD17B2","STS","SULT1E1","CYP7B1"),
  `Peptide hormone receptor` = c("FSHR","LHCGR","OXTR","GLP1R"))
MARKERS <- c("MYH11","CNN1","TAGLN","PECAM1","VWF","CDH5","CD68","CSF1R","AIF1","CD3E","IL7R","DCN","LUM","COL1A1")
N_CONTROL <- 200; MIN_NUCLEI <- 20

obj <- readRDS(RDS)
md <- attr(obj, "meta.data"); assay <- attr(obj, "assays")[[1]]
cnt <- attr(assay, "counts")
if (is.null(cnt) || !nrow(cnt)) {                                   # Seurat v5 layers
  ly <- attr(assay, "layers"); cnt <- ly[[grep("^counts", names(ly))[1]]]
  rownames(cnt) <- attr(assay, "features")@.Data %||% rownames(cnt)
}
stopifnot(inherits(cnt, "dgCMatrix"))
rm(obj, assay); invisible(gc())
ct <- as.character(md[[CELLTYPE]]); keep <- !is.na(ct)
if (!all(keep)) { cnt <- cnt[, keep, drop=FALSE]; ct <- ct[keep]; md <- md[keep, , drop=FALSE] }
cat("genes x nuclei:", dim(cnt), "\n")

cpm <- setNames(Matrix::rowSums(cnt) / sum(cnt@x) * 1e6, rownames(cnt))
panel <- intersect(unique(unlist(PANEL)), rownames(cnt)); markers <- intersect(MARKERS, rownames(cnt))
stopifnot(length(panel) == length(unique(unlist(PANEL))), length(markers) == length(MARKERS))
targets <- c(panel, markers)

# 200 controls nearest in overall abundance, excluding panel and marker genes
pool <- setdiff(names(cpm)[cpm > 0], targets); pool <- pool[order(cpm[pool])]; val <- cpm[pool]
control <- lapply(setNames(targets, targets), function(g) {
  i <- findInterval(cpm[g], val); lo <- max(1, i - N_CONTROL %/% 2)
  hi <- min(length(pool), lo + N_CONTROL - 1); pool[max(1, hi - N_CONTROL + 1):hi]
})
M <- cnt[unique(c(targets, unlist(control))), , drop=FALSE]
rm(cnt); invisible(gc())

class_of <- setNames(rep(names(PANEL), lengths(PANEL)), unlist(PANEL))
types <- sort(unique(ct))
detection <- do.call(rbind, lapply(types, function(k) {
  j <- which(ct == k); rate <- Matrix::rowSums(M[, j, drop=FALSE] > 0) / length(j)
  data.frame(celltype=k, gene=targets, n_nuclei=length(j), detection_rate=as.numeric(rate[targets]),
             percentile_vs_matched=vapply(targets, function(g) mean(rate[control[[g]]] < rate[g]) * 100, 0),
             gene_class=ifelse(targets %in% panel, class_of[targets], "Cell-type marker"),
             overall_cpm=as.numeric(cpm[targets]))
}))
write.csv(detection, file.path(OUT, "rna_detection.csv"), row.names=FALSE)

smp <- as.character(md$sample)
donor <- do.call(rbind, lapply(types, function(k) do.call(rbind, lapply(unique(smp), function(s) {
  j <- which(ct == k & smp == s); if (length(j) < MIN_NUCLEI) return(NULL)
  data.frame(sample=s, celltype=k, n_nuclei=length(j), gene=targets,
             detection_rate=as.numeric(Matrix::rowSums(M[targets, j, drop=FALSE] > 0) / length(j)))
}))))
write.csv(donor, file.path(OUT, "rna_donor_level.csv"), row.names=FALSE)

d <- md[!duplicated(smp), c("sample", "sex", "age")]
write.csv(data.frame(sample=d$sample, sex=d$sex, under_18=as.integer(as.numeric(d$age) < 18)),
          file.path(OUT, "rna_donors.csv"), row.names=FALSE)
cat("donors:", nrow(d), " donor-level rows:", nrow(donor), "\n")
