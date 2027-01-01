# Step 11 (optional): deviation scores from the R package chromVAR. See 11_chromvar_check.py.
suppressMessages({library(chromVAR); library(Matrix); library(SummarizedExperiment); library(BiocParallel)})
register(MulticoreParam(4)); set.seed(1)
D <- commandArgs(TRUE)[1]
M <- as(as(readMM(file.path(D, "counts.mtx")), "CsparseMatrix") * 1.0, "dgCMatrix"); colnames(M) <- paste0("c", seq_len(ncol(M)))
H <- as(as(readMM(file.path(D, "hits.mtx")) > 0, "CsparseMatrix"), "lgCMatrix"); colnames(H) <- paste0("m", seq_len(ncol(H)))
gr <- GenomicRanges::GRanges("chr1", IRanges::IRanges(seq_len(nrow(M)) * 600, width = 500))        # placeholder coordinates
se <- SummarizedExperiment(list(counts = M), rowRanges = gr, colData = DataFrame(depth = Matrix::colSums(M)))
rowData(se)$bias <- read.csv(file.path(D, "gc.csv"))$gc
dev <- computeDeviations(object = se, annotations = H, background_peaks = getBackgroundPeaks(se, niterations = 50))
write.csv(deviationScores(dev), file.path(D, "chromvar_z.csv"))
cat("chromVAR", as.character(packageVersion("chromVAR")), "\n")
