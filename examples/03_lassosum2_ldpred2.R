# lassosum2 (Prive, Arbel & Vilhjalmsson 2022) and LDpred2-grid (Prive, Arbel & Vilhjalmsson 2020) with bigsnpr, as in the pipeline:
# LD from the reference panel within LD blocks, heritability from LD score regression (snp_ldsc, floor 0.01),
# lassosum2 grid delta {0.001, 0.01, 0.1, 1} x 20 lambda (80 models), LDpred2-grid p (21 values 1e-5..1) x h2 x {0.3, 0.7, 1, 1.4} x sparse.
# Usage: Rscript 03_lassosum2_ldpred2.R [dummy_dir]   (needs R packages bigsnpr and data.table)
suppressMessages({library(bigsnpr); library(data.table)})
D <- commandArgs(TRUE)[1]; if (is.na(D)) D <- "dummy"; O <- "out/bigsnpr"; dir.create(O, FALSE, TRUE)
rds <- file.path(O, "ref.rds"); if (!file.exists(rds)) snp_readBed(file.path(D, "ref.bed"), backingfile = sub("\\.rds$", "", rds))
ref <- snp_attach(rds); G <- snp_fastImputeSimple(ref$genotypes, method = "mean2"); map <- ref$map
blk <- fread(file.path(D, "blocks.txt"))
tmp <- tempfile(tmpdir = O); ld <- NULL
for (cc in unique(map$chromosome)) {
  ii <- which(map$chromosome == cc)
  grp <- findInterval(map$physical.pos[ii], blk[chr == cc]$start)           # correlations only within LD blocks
  C0 <- snp_cor(G, ind.col = ii, infos.pos = grp * 1e9 + seq_along(ii), size = 1e5)   # window 1e8 bp: within blocks only
  ld <- c(ld, Matrix::colSums(C0^2))
  if (cc == unique(map$chromosome)[1]) corr <- as_SFBM(C0, tmp, compact = TRUE) else corr$add_columns(C0, nrow(corr))
}
for (trait in c("AD", "MEM", "EXF", "LAN")) {
  ss <- fread(file.path(D, sprintf("sumstats_%s.tsv", trait)))
  ss <- ss[match(map$marker.ID, SNP)]; stopifnot(all(ss$A1 == map$allele1))  # same order and effect allele as the panel
  n_eff <- if ("N_CASE" %in% names(ss)) 4 / (1 / ss$N_CASE + 1 / ss$N_CONTROL) else ss$N
  df_beta <- data.table(beta = ss$BETA, beta_se = ss$SE, n_eff = n_eff)
  h2 <- tryCatch(snp_ldsc(ld, length(ld), chi2 = (ss$BETA / ss$SE)^2, sample_size = n_eff, blocks = NULL)[["h2"]], error = function(e) NA)
  h2 <- if (is.na(h2) || h2 < 0.01) 0.01 else h2
  B1 <- snp_lassosum2(corr, df_beta, delta = c(0.001, 0.01, 0.1, 1), nlambda = 20, maxiter = 500)
  k1 <- which(colSums(B1 != 0) > 0 & is.finite(colSums(B1)))
  fwrite(data.table(SNP = map$marker.ID, A1 = map$allele1, B1[, k1, drop = FALSE]), file.path(O, sprintf("lassosum2_%s.weights.tsv", trait)), sep = "\t")
  P <- expand.grid(p = signif(seq_log(1e-5, 1, length.out = 21), 2), h2 = signif(h2 * c(0.3, 0.7, 1, 1.4), 3), sparse = c(FALSE, TRUE))
  set.seed(1); B2 <- snp_ldpred2_grid(corr, df_beta, P, burn_in = 100, num_iter = 500)
  k2 <- which(colSums(B2 != 0, na.rm = TRUE) > 0 & is.finite(colSums(B2)))
  fwrite(data.table(SNP = map$marker.ID, A1 = map$allele1, B2[, k2, drop = FALSE]), file.path(O, sprintf("ldpred2grid_%s.weights.tsv", trait)), sep = "\t")
  cat(trait, "h2", round(h2, 3), "lassosum2 models", length(k1), "LDpred2-grid models", length(k2), "\n")
}
