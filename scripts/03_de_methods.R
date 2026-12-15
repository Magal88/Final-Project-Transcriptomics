# === BINF-6430 ACADEMIC HEADER BEGIN ===
# Project     : RNA-seq Differential Expression Methods Benchmark
# Course      : BINF-6430 - Transcriptomics
# Authors     : Magali Eisik and Md Tariqul Islam
# University  : Northeastern University
# Department  : Bioinformatics Department
# Date        : Dec 13, 2026
# Repository  : https://github.com/mtariqi/Final-Project-Transcriptomics
# Script      : 03_de_methods.R
# === BINF-6430 ACADEMIC HEADER END ===
# One wrapper per DE method
# Input: raw counts (genes x samples), group, optional batch
# Output: data frame with gene, pvalue, padj, logFC, score

suppressPackageStartupMessages({
  library(edgeR); library(limma); library(DESeq2)
})

# Same output format for every method
make_out <- function(gene, pvalue, padj, logFC, score) {
  data.frame(gene = gene, pvalue = pvalue, padj = padj, logFC = logFC, score = score,
             row.names = NULL, stringsAsFactors = FALSE)
}

# Design matrix with or without batch (group is always the last coefficient)
design_of <- function(group, batch = NULL) {
  if (is.null(batch)) model.matrix(~ factor(group))
  else model.matrix(~ factor(batch) + factor(group))
}

# Simple log2 fold change from TMM log-CPM (for methods that do not report one)
simple_lfc <- function(counts, group) {
  lcpm <- cpm(normLibSizes(DGEList(counts)), log = TRUE)
  g <- factor(group); a <- g == levels(g)[1]
  rowMeans(lcpm[, !a, drop = FALSE]) - rowMeans(lcpm[, a, drop = FALSE])
}

# Bayesian FDR from posterior probabilities of DE
bayes_fdr <- function(pp) {
  ord <- order(pp, decreasing = TRUE)
  fdr <- numeric(length(pp))
  fdr[ord] <- cumsum(1 - pp[ord]) / seq_along(ord)
  fdr
}

# edgeR exact test (two groups only, no batch)
run_edger_exact <- function(counts, group, batch = NULL) {
  y  <- estimateDisp(normLibSizes(DGEList(counts, group = factor(group))))
  tt <- exactTest(y)$table
  make_out(rownames(tt), tt$PValue, p.adjust(tt$PValue, "BH"), tt$logFC, -log10(tt$PValue))
}

# edgeR GLM likelihood ratio test
run_edger_glm <- function(counts, group, batch = NULL) {
  d  <- design_of(group, batch)
  y  <- estimateDisp(normLibSizes(DGEList(counts)), d)
  tt <- glmLRT(glmFit(y, d), coef = ncol(d))$table
  make_out(rownames(tt), tt$PValue, p.adjust(tt$PValue, "BH"), tt$logFC, -log10(tt$PValue))
}

# edgeR quasi-likelihood F-test
run_edger_ql <- function(counts, group, batch = NULL) {
  d  <- design_of(group, batch)
  y  <- estimateDisp(normLibSizes(DGEList(counts)), d)
  tt <- glmQLFTest(glmQLFit(y, d), coef = ncol(d))$table
  make_out(rownames(tt), tt$PValue, p.adjust(tt$PValue, "BH"), tt$logFC, -log10(tt$PValue))
}

# limma-voom
run_voom <- function(counts, group, batch = NULL) {
  d  <- design_of(group, batch)
  v  <- voom(normLibSizes(DGEList(counts)), d)
  tt <- topTable(eBayes(lmFit(v, d)), coef = ncol(d), number = Inf, sort.by = "none")
  make_out(rownames(tt), tt$P.Value, tt$adj.P.Val, tt$logFC, -log10(tt$P.Value))
}

# limma-voom with sample quality weights
run_voom_qw <- function(counts, group, batch = NULL) {
  d  <- design_of(group, batch)
  v  <- voomWithQualityWeights(normLibSizes(DGEList(counts)), d)
  tt <- topTable(eBayes(lmFit(v, d)), coef = ncol(d), number = Inf, sort.by = "none")
  make_out(rownames(tt), tt$P.Value, tt$adj.P.Val, tt$logFC, -log10(tt$P.Value))
}

# DESeq2 (optionally with apeglm shrinkage of the fold change)
run_deseq2 <- function(counts, group, batch = NULL, shrink = FALSE) {
  cd <- data.frame(group = factor(group)); f <- ~ group
  if (!is.null(batch)) { cd$batch <- factor(batch); f <- ~ batch + group }
  dds <- DESeq(DESeqDataSetFromMatrix(counts, cd, f), quiet = TRUE)
  res <- results(dds)
  lfc <- res$log2FoldChange
  if (shrink) lfc <- lfcShrink(dds, coef = tail(resultsNames(dds), 1), type = "apeglm", quiet = TRUE)$log2FoldChange
  make_out(rownames(res), res$pvalue, res$padj, lfc, -log10(res$pvalue))
}
run_deseq2_apeglm <- function(counts, group, batch = NULL) run_deseq2(counts, group, batch, shrink = TRUE)

# dearseq (variance component score test, asymptotic version)
run_dearseq <- function(counts, group, batch = NULL) {
  covs <- if (is.null(batch)) NULL else model.matrix(~ factor(batch))
  res  <- dearseq::dear_seq(exprmat = counts,
                            variables2test = matrix(as.numeric(factor(group)) - 1, ncol = 1),
                            covariates = covs, which_test = "asymptotic",
                            preprocessed = FALSE, padjust_methods = "BH")
  pv <- res$pvals
  make_out(rownames(counts), pv$rawPval, pv$adjPval, simple_lfc(counts, group), -log10(pv$rawPval))
}

# Wilcoxon rank-sum test on TMM log-CPM
run_wilcoxon <- function(counts, group, batch = NULL) {
  lcpm <- cpm(normLibSizes(DGEList(counts)), log = TRUE)
  g <- factor(group); a <- g == levels(g)[1]
  p <- apply(lcpm, 1, function(v) suppressWarnings(wilcox.test(v[!a], v[a])$p.value))
  make_out(rownames(lcpm), p, p.adjust(p, "BH"), simple_lfc(counts, group), -log10(p))
}

# baySeq (score = posterior probability of DE; padj = Bayesian FDR)
run_bayseq <- function(counts, group, batch = NULL, cores = 4) {
  suppressPackageStartupMessages(library(baySeq))
  g  <- as.numeric(factor(group))
  cd <- new("countData", data = counts, replicates = g,
            groups = list(NDE = rep(1, length(g)), DE = g))
  libsizes(cd) <- getLibsizes(cd, estimationType = "edgeR")
  cl <- parallel::makeCluster(cores); on.exit(parallel::stopCluster(cl))
  cd <- getPriors.NB(cd, samplesize = 5000, equalDispersions = TRUE, estimation = "QL", cl = cl)
  cd <- getLikelihoods(cd, cl = cl, verbose = FALSE)
  pp <- exp(cd@posteriors[, 2])
  make_out(rownames(counts), NA, bayes_fdr(pp), simple_lfc(counts, group), pp)
}

# EBSeq (score = PPDE; padj = Bayesian FDR)
run_ebseq <- function(counts, group, batch = NULL) {
  suppressPackageStartupMessages(library(EBSeq))
  out  <- EBTest(Data = counts, Conditions = factor(group),
                 sizeFactors = MedianNorm(counts), maxround = 5)
  pp   <- GetPPMat(out)
  ppde <- pp[match(rownames(counts), rownames(pp)), "PPDE"]
  ppde[is.na(ppde)] <- 0
  make_out(rownames(counts), NA, bayes_fdr(ppde), simple_lfc(counts, group), ppde)
}

# NOISeq (score = probability of DE; padj = 1 - probability)
run_noiseq <- function(counts, group, batch = NULL) {
  suppressPackageStartupMessages(library(NOISeq))
  nd <- readData(counts, factors = data.frame(condition = factor(group), row.names = colnames(counts)))
  invisible(capture.output(
    res <- noiseqbio(nd, norm = "tmm", factor = "condition", lc = 1, filter = 0, random.seed = 12345)))
  prob <- res@results[[1]][rownames(counts), "prob"]
  prob[is.na(prob)] <- 0
  make_out(rownames(counts), NA, 1 - prob, simple_lfc(counts, group), prob)
}

# SAMseq core (padj = SAM q-value for called genes, 1 otherwise; score = |statistic|)
run_samseq_inner <- function(counts, group, batch = NULL) {
  g <- as.numeric(factor(group))
  invisible(capture.output(
    s <- samr::SAMseq(counts, g, resp.type = "Two class unpaired",
                      geneid = rownames(counts), genenames = rownames(counts),
                      nperms = 100, nresamp = 20, fdr.output = 0.05)))
  tab  <- rbind(s$siggenes.table$genes.up, s$siggenes.table$genes.lo)
  padj <- setNames(rep(1, nrow(counts)), rownames(counts))
  if (!is.null(tab) && nrow(tab) > 0) padj[tab[, "Gene ID"]] <- as.numeric(tab[, "q-value(%)"]) / 100
  score <- if (!is.null(s$samr.obj$tt)) abs(s$samr.obj$tt) else NA
  make_out(rownames(counts), NA, padj, simple_lfc(counts, group), score)
}

# SAMseq in a separate process with a time limit (a crash or hang only affects the child)
run_samseq <- function(counts, group, batch = NULL, timeout = 900) {
  storage.mode(counts) <- "double"
  job <- parallel::mcparallel(run_samseq_inner(counts, group))
  res <- parallel::mccollect(job, wait = FALSE, timeout = timeout)
  if (is.null(res)) {
    tools::pskill(job$pid)
    parallel::mccollect(job, wait = FALSE)
    stop("SAMseq timed out after ", timeout, " s")
  }
  res <- res[[1]]
  if (is.null(res) || inherits(res, "try-error") || !is.data.frame(res))
    stop("SAMseq crashed (segfault in samr::rankcol)")
  res
}

# All methods, by name
methods_list <- c(edgeR_exact = "run_edger_exact", edgeR_GLM = "run_edger_glm",
                  edgeR_QL = "run_edger_ql", voom = "run_voom", voom_QW = "run_voom_qw",
                  DESeq2 = "run_deseq2", DESeq2_apeglm = "run_deseq2_apeglm",
                  dearseq = "run_dearseq", Wilcoxon = "run_wilcoxon",
                  baySeq = "run_bayseq", EBSeq = "run_ebseq",
                  NOISeq = "run_noiseq", SAMseq = "run_samseq")

# Run several methods; record run time and keep going if one fails
run_all <- function(counts, group, batch = NULL, methods = names(methods_list)) {
  lapply(setNames(methods, methods), function(m) {
    t0  <- Sys.time()
    res <- tryCatch(get(methods_list[[m]])(counts, group, batch),
                    error = function(e) { message(m, " failed: ", conditionMessage(e)); NULL })
    list(result = res, seconds = as.numeric(difftime(Sys.time(), t0, units = "secs")))
  })
}
