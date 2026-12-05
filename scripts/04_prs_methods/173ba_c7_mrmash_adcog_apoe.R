# 7-cohort chapter: mr.mash-rss for one multi-trait set (generalised from 119_mrmash_prior.R / 119b_mrmash.R).
# v2 (2026-11-22): copy with the APOE region KEPT (chr19:43.9-45.9 Mb filters removed); outputs prs/c7/mrmasha_work, prs/c7/mrmasha_w (names mrmasha_*).
# Usage: Rscript 173_c7_mrmash.R prior SET | run SET CHR | collect SET
# Bhat = z/sqrt(n), Shat = 1/sqrt(n); R = in-sample LD of ldref/<anc> per Berisa block (0.95R + 0.05I); covY = V = phenotypic
# correlation of the training set; prior = canonical (+ data-driven) covariances x {1e-6..1e-2}; per-allele weights = mu1 / SD(g).
suppressMessages({library(bigsnpr); library(data.table); library(mr.mashr)})
a <- commandArgs(TRUE); mode <- a[1]; st <- a[2]
R <- "/path/to/project/"; A <- paste0(R, "prs/c7/"); NC <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "8"))
cfg <- fread(paste0(A, "mt_sets.tsv"))[set == st]; anc <- cfg$ld; PH <- strsplit(cfg$pheno_cols, ",")[[1]]; TR <- strsplit(cfg$sst, ",")[[1]]
O <- sprintf("%smrmasha_work/%s/", A, st); dir.create(O, FALSE, TRUE)
if (mode == "prior") {
  S <- lapply(TR, function(t) fread(sprintf("%ssst/%s.tsv", A, t))[, .(ID, chr, pos38, a1, z = beta / beta_se, n = n_eff)])
  m <- S[[1]]; setnames(m, c("z", "n", "a1"), c("z1", "n1", "a11"))
  for (k in 2:length(TR)) { x <- S[[k]][, .(ID, a1, z, n)]; setnames(x, c("ID", paste0("a1", k), paste0("z", k), paste0("n", k))); m <- merge(m, x, by = "ID") }
  for (k in 2:length(TR)) m[get(paste0("a1", k)) != a11, (paste0("z", k)) := -get(paste0("z", k))]
  
  blk <- fread(sprintf("%sref/blocks/berisa_eur_hg38.tsv", R)); m[, block := NA_integer_]
  for (b in seq_len(nrow(blk))) m[chr == blk$chr[b] & pos38 >= blk$start[b] & pos38 < blk$end[b], block := b]
  Z <- as.matrix(m[, paste0("z", seq_along(TR)), with = FALSE]); m[, zmax := apply(abs(Z), 1, max)]
  top <- m[!is.na(block)][order(-zmax)][, .SD[1], by = block][zmax > 3]
  Zs <- as.matrix(top[, paste0("z", seq_along(TR)), with = FALSE]); Ns <- as.matrix(top[, paste0("n", seq_along(TR)), with = FALSE])
  S0 <- compute_canonical_covs(length(TR), singletons = TRUE, hetgrid = c(0, 0.25, 0.5, 0.75, 1))
  dd <- tryCatch(compute_data_driven_covs(list(Bhat = Zs / sqrt(Ns), Shat = 1 / sqrt(Ns)), n_pcs = min(3, length(TR) - 1)), error = function(e) { cat("data-driven covs skipped:", conditionMessage(e), "\n"); NULL })
  if (!is.null(dd)) S0 <- c(S0, dd)
  G <- expand_covs(S0, c(1e-6, 1e-5, 1e-4, 1e-3, 1e-2), zeromat = TRUE)
  saveRDS(G, sprintf("%sS0.rds", O)); cat(st, "strong signals", nrow(top), "prior matrices", length(G), "\n")
} else if (mode == "run") {
  cc <- as.integer(a[3]); info <- fread(sprintf("%sldref/%s/chr%d_info.tsv", R, anc, cc))
  S <- lapply(TR, function(t) { s <- fread(sprintf("%ssst/%s.tsv", A, t))[chr == cc]; s[, .(ID, a1s = a1, z = beta / beta_se, n = n_eff)] })
  m <- info[, .(ID, chr, pos38, a1, local)]
  for (k in seq_along(TR)) { x <- S[[k]]; setnames(x, c("ID", paste0("a1_", k), paste0("z_", k), paste0("n_", k))); m <- merge(m, x, by = "ID") }
  for (k in seq_along(TR)) m[get(paste0("a1_", k)) != a1, (paste0("z_", k)) := -get(paste0("z_", k))]
  setorder(m, local)
  Z <- as.matrix(m[, paste0("z_", seq_along(TR)), with = FALSE]); N <- as.matrix(m[, paste0("n_", seq_along(TR)), with = FALSE])
  Bhat <- Z / sqrt(N); Shat <- 1 / sqrt(N); nmed <- median(N)
  ph <- fread(cfg$pheno)[, PH, with = FALSE]; ph <- ph[, lapply(.SD, as.numeric)]; covY <- cor(ph, use = "pairwise.complete.obs"); covY[is.na(covY)] <- 0; diag(covY) <- 1; dimnames(covY) <- list(TR, TR)
  G <- readRDS(sprintf("%sS0.rds", O))
  obj <- snp_attach(sprintf("%sldref/%s/chr%d.rds", R, anc, cc)); f <- snp_MAF(snp_fastImputeSimple(obj$genotypes, method = "mean2"))
  sdg <- sqrt(2 * f * (1 - f))[m$local]; corr0 <- readRDS(sprintf("%sldref/%s/chr%d_corr.rds", R, anc, cc))
  blk <- fread(sprintf("%sref/blocks/berisa_eur_hg38.tsv", R))[chr == cc]
  W <- matrix(0, nrow(m), length(TR)); nb <- 0; nd <- 0
  for (b in seq_len(nrow(blk))) {
    ii <- which(m$pos38 >= blk$start[b] & m$pos38 < blk$end[b]); if (length(ii) < 2) next
    Rb <- as.matrix(corr0[m$local[ii], m$local[ii]]); Rb <- 0.95 * Rb + 0.05 * diag(length(ii))
    fit <- tryCatch(mr.mash.rss(Bhat = Bhat[ii, , drop = FALSE], Shat = Shat[ii, , drop = FALSE], R = Rb, covY = covY, n = nmed, S0 = G,
      V = covY, update_V = FALSE, check_R = FALSE, verbose = FALSE, nthreads = NC, tol = 1e-4, max_iter = 2000),
      error = function(e) { cat("block", b, "failed:", conditionMessage(e), "\n"); NULL })
    # guard: a block whose posterior means are non-finite or implausibly large (|standardised effect| > 1) has diverged
    # (seen for near-collinear traits, e.g. HCHS/SOL SEVLT 3-trial sum vs recall); such a block contributes 0 and is logged
    if (!is.null(fit)) { mu <- fit$mu1
      if (any(!is.finite(mu)) || max(abs(mu)) > 1) { cat("block", b, "diverged (max |mu1|", signif(max(abs(mu)), 3), "), set to 0\n"); nd <- nd + 1 }
      else { W[ii, ] <- mu; nb <- nb + 1 } }
  }
  W <- W / sdg; W[!is.finite(W)] <- 0; W[!(sdg > 0.05), ] <- 0
  out <- data.table(ID = m$ID, A1 = m$a1, W); setnames(out, c("ID", "A1", TR)); fwrite(out, sprintf("%schr%d.tsv", O, cc), sep = "\t")
  cat("DONE", st, cc, "variants", nrow(m), "blocks fitted", nb, "diverged", nd, "\n")
} else {
  d <- rbindlist(lapply(1:22, function(cc) fread(sprintf("%schr%d.tsv", O, cc)))); dir.create(paste0(A, "mrmasha_w"), FALSE, TRUE)
  for (t in TR) { w <- d[, c("ID", "A1", t), with = FALSE]; setnames(w, c("ID", "A1", "SCORE")); fwrite(w, sprintf("%smrmasha_w/mrmasha_%s.weights.tsv", A, t), sep = "\t") }
  cat("COLLECT DONE", st, nrow(d), "\n")
}
