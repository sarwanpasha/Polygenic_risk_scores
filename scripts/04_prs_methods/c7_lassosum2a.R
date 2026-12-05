# c7_lassosum2a.R (2026-11-21, tool audit fix 1): copy of c7_lassosum2.R with the APOE region KEPT; outputs prs/c7/lassosum2a_w/.
# Copy of 81_lassosum2.R for the ancestry-matched runs (outputs under prs/c7/; the original script is unchanged).
# lassosum2 (Prive, Arbel, Vilhjalmsson 2022) on HM3 variants, same inputs/QC/LD as LDpred2 (33_ldpred2.R).
# Usage: Rscript 81_lassosum2.R NAME ANC(eur|amr|eas). Grid: delta in {0.001,0.01,0.1,1} x 20 lambdas (80 models);
# the model is chosen later inside each CV training fold of the test cohort (as for the C+T threshold).
suppressMessages({library(bigsnpr); library(data.table)})
a <- commandArgs(TRUE); nm <- a[1]; anc <- a[2]
R <- "/path/to/project/"; NC <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "16"))
O <- paste0(R, "prs/c7/lassosum2a_w/"); dir.create(O, FALSE, TRUE)
ss <- fread(sprintf("%sprs/c7/sst/%s.tsv", R, nm))
info <- rbindlist(lapply(1:22, function(cc) fread(sprintf("%sldref/%s/chr%d_info.tsv", R, anc, cc))))
m <- merge(info, ss[, .(ID, a1s = a1, beta, beta_se, n_eff)], by = "ID"); m[a1s != a1, beta := -beta]; setorder(m, chr, local)
n0 <- nrow(m)  # v2 (2026-11-21): APOE region KEPT
maf <- unlist(lapply(1:22, function(cc) { o <- snp_attach(sprintf("%sldref/%s/chr%d.rds", R, anc, cc)); x <- snp_MAF(snp_fastImputeSimple(o$genotypes, method = "mean2")); names(x) <- o$map$marker.ID; x }))
sd_ldref <- sqrt(2 * maf[m$ID] * (1 - maf[m$ID]))
binary <- grepl("AD$|^bell$|^eadb$|^finngen$|^japan$", nm)
sd_ss <- if (binary) 2 / sqrt(m$n_eff * m$beta_se^2 + m$beta^2) else {
  sdy <- sqrt(quantile(0.5 * (m$n_eff * m$beta_se^2 + m$beta^2), 0.01)); sdy / sqrt(m$n_eff * m$beta_se^2 + m$beta^2) }
bad <- is.na(sd_ldref) | sd_ss < 0.5 * sd_ldref | sd_ss > sd_ldref + 0.1 | sd_ss < 0.05 | sd_ldref < 0.05
m <- m[!bad]; cat(nm, anc, "matched after SD-QC (APOE kept)", nrow(m), "\n")
tmp <- tempfile(tmpdir = O)
for (cc in 1:22) { corr0 <- readRDS(sprintf("%sldref/%s/chr%d_corr.rds", R, anc, cc)); ii <- m[chr == cc]$local; corr0 <- corr0[ii, ii, drop = FALSE]
  if (cc == 1) corr <- as_SFBM(corr0, tmp, compact = TRUE) else corr$add_columns(corr0, nrow(corr)) }
df_beta <- m[, .(beta, beta_se, n_eff)]
B <- snp_lassosum2(corr, df_beta, delta = c(0.001, 0.01, 0.1, 1), nlambda = 20, maxiter = 1000, ncores = NC)
P <- attr(B, "grid_param"); keep <- which(colSums(B != 0) > 0 & is.finite(colSums(B)))
W <- data.table(ID = m$ID, A1 = m$a1, B[, keep, drop = FALSE]); setnames(W, c("ID", "A1", paste0("G", keep)))
fwrite(W, sprintf("%s%s.weights.tsv", O, nm), sep = "\t")
P$model <- paste0("G", seq_len(nrow(P))); P$n_nonzero <- colSums(B != 0); P$name <- nm; P$ld_anc <- anc; P$n_variants <- nrow(m); P$n_sdqc_removed <- sum(bad)
fwrite(P, sprintf("%s%s.grid.tsv", O, nm), sep = "\t"); file.remove(paste0(tmp, ".sbk")); cat("DONE", nm, length(keep), "models\n")
