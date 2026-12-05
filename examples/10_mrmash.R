# mr.mash-rss (Morgante et al. 2023; summary-statistics version in the R package mr.mashr): multivariate multiple regression with a
# mixture of normals prior on the four traits jointly, per LD block, as in the pipeline: Bhat = z / sqrt(n), Shat = 1 / sqrt(n);
# R = panel LD (0.95 R + 0.05 I); residual covariance = phenotypic correlation; prior = canonical (+ data-driven) covariances x a grid.
# Usage: Rscript 10_mrmash.R [dummy_dir]   (needs R packages mr.mashr, bigsnpr, data.table)
suppressMessages({library(bigsnpr); library(data.table); library(mr.mashr)})
D <- commandArgs(TRUE)[1]; if (is.na(D)) D <- "dummy"; O <- "out/mrmash"; dir.create(O, FALSE, TRUE)
TR <- c("AD", "MEM", "EXF", "LAN")
rds <- file.path(O, "ref.rds"); if (!file.exists(rds)) snp_readBed(file.path(D, "ref.bed"), backingfile = sub("\\.rds$", "", rds))
ref <- snp_attach(rds); G <- snp_fastImputeSimple(ref$genotypes, method = "mean2"); map <- ref$map
S <- lapply(TR, function(t) { s <- fread(file.path(D, sprintf("sumstats_%s.tsv", t)))[match(map$marker.ID, SNP)]
  n <- if ("N_CASE" %in% names(s)) 4 / (1 / s$N_CASE + 1 / s$N_CONTROL) else s$N; list(z = s$Z, n = n) })
Z <- sapply(S, `[[`, "z"); N <- sapply(S, `[[`, "n"); Bhat <- Z / sqrt(N); Shat <- 1 / sqrt(N); colnames(Bhat) <- colnames(Shat) <- TR
covY <- cor(fread(file.path(D, "pheno.tsv"))[, ..TR]); dimnames(covY) <- list(TR, TR)
blk <- fread(file.path(D, "blocks.txt"))
bid <- sapply(seq_len(nrow(map)), function(j) which(blk$chr == map$chromosome[j] & blk$start <= map$physical.pos[j] & blk$stop > map$physical.pos[j])[1])
top <- sapply(split(seq_len(nrow(map)), bid), function(ii) ii[which.max(apply(abs(Z[ii, , drop = FALSE]), 1, max))])
top <- top[apply(abs(Z[top, , drop = FALSE]), 1, max) > 3]
S0 <- compute_canonical_covs(length(TR), singletons = TRUE, hetgrid = c(0, 0.25, 0.5, 0.75, 1))
dd <- tryCatch(compute_data_driven_covs(list(Bhat = Bhat[top, , drop = FALSE], Shat = Shat[top, , drop = FALSE]), n_pcs = 3), error = function(e) NULL)
if (!is.null(dd)) S0 <- c(S0, dd)
S0 <- expand_covs(S0, c(1e-6, 1e-5, 1e-4, 1e-3, 1e-2), zeromat = TRUE)
W <- matrix(0, nrow(map), length(TR)); sdg <- apply(G[], 2, sd)
for (b in unique(bid)) {
  ii <- which(bid == b); Rb <- cor(G[, ii]); Rb <- 0.95 * Rb + 0.05 * diag(length(ii))
  fit <- mr.mash.rss(Bhat = Bhat[ii, , drop = FALSE], Shat = Shat[ii, , drop = FALSE], R = Rb, covY = covY, n = median(N), S0 = S0,
                     V = covY, update_V = FALSE, check_R = FALSE, verbose = FALSE, tol = 1e-4, max_iter = 2000)
  W[ii, ] <- fit$mu1
}
W <- W / sdg                                                   # standardized -> per-allele effects
for (k in seq_along(TR)) fwrite(data.table(SNP = map$marker.ID, A1 = map$allele1, mrmash = W[, k]), file.path(O, sprintf("%s.weights.tsv", TR[k])), sep = "\t")
cat("mr.mash-rss blocks", length(unique(bid)), "strong signals for data-driven priors", length(top), "\n")
