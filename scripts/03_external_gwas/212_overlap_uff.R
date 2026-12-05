# Sample-overlap check for Uffelmann 2026 (PGC-ALZ3) and Bellenguez 2026 (when its LDpred2 QC file exists), same method as 66_overlap_ldsc.R: bivariate LDSC cross-trait intercept;
# intercept = N_shared * rho / sqrt(N1 N2) with rho ~ 1 for AD vs AD, so N_shared (effective) ~ intercept * sqrt(N1 N2).
# Inputs: prs/c7/sst_matched/<name>_eur_qc.tsv (LDpred2 SD-QC'd HM3 sumstats with in-sample EUR LD scores). Cohort AD GWAS of our own
# data: ADSP NHW Set A AD (adspNHW_AD) and ADNI NHW AD (adniNHW_AD) stand for the ADSP / ADNI studies. Controls: uffnewEUR x uffEUR
# (new cohorts are a subset of the main file: positive), FinnGen x EADB (reference). Writes results/checks/overlap_ldsc_uff.tsv
suppressMessages(library(data.table))
R <- "/path/to/project/"; anc <- "eur"
M <- sum(sapply(1:22, function(cc) nrow(fread(sprintf("%sldref/%s/chr%d_info.tsv", R, anc, cc), select = 1))))
NM <- c("adspNHW_AD", "adniNHW_AD", "bell", "eadb", "finngen", "uffEUR", "uffnewEUR", "bl26main", "bl26noproxy", "bl26nobb")
NM <- NM[file.exists(sprintf("%sprs/c7/sst_matched/%s_eur_qc.tsv", R, NM))]
S <- setNames(lapply(NM, function(n) fread(sprintf("%sprs/c7/sst_matched/%s_eur_qc.tsv", R, n))), NM)
filt <- function(d) { d <- d[!(chr == 6 & pos38 > 25e6 & pos38 < 34e6)]; d <- d[!(chr == 19 & pos38 > 43.9e6 & pos38 < 45.9e6)]; d[z^2 < max(80, median(n_eff) / 1000)] }
wls <- function(y, x, w) { X <- cbind(1, x); solve(crossprod(X, X * w), crossprod(X, y * w)) }
h2fit <- function(z, N, l) { h <- 0.1; for (it in 1:2) { w <- 1 / (pmax(l, 1) * (1 + N * h * l / M)^2); b <- wls(z^2, N * l / M, w); h <- max(min(b[2], 1), 1e-4) }; b }
gfit <- function(z1, z2, N1, N2, l) { h1 <- h2fit(z1, N1, l)[2]; h2 <- h2fit(z2, N2, l)[2]
  w <- 1 / (pmax(l, 1) * (1 + N1 * max(h1, 1e-4) * l / M) * (1 + N2 * max(h2, 1e-4) * l / M)); wls(z1 * z2, sqrt(N1 * N2) * l / M, w) }
jk <- function(f, n, nb = 200) { bl <- cut(seq_len(n), nb, labels = FALSE); full <- f(rep(TRUE, n)); ps <- sapply(1:nb, function(b) f(bl != b))
  c(full, sqrt((nb - 1) / nb * sum((ps - mean(ps))^2))) }
PAIRS <- list()
for (a in c("adspNHW_AD", "adniNHW_AD")) for (b in intersect(c("bell", "eadb", "finngen", "uffEUR", "uffnewEUR", "bl26main", "bl26noproxy", "bl26nobb"), NM)) PAIRS[[length(PAIRS) + 1]] <- c(a, b)
PAIRS <- c(PAIRS, list(c("uffnewEUR", "uffEUR"), c("eadb", "uffEUR"), c("bell", "uffEUR"), c("finngen", "uffEUR"), c("eadb", "uffnewEUR"), c("finngen", "uffnewEUR"), c("finngen", "eadb"), c("bell", "bl26main"), c("eadb", "bl26main"), c("finngen", "bl26main"), c("bl26nobb", "bl26main")))
PAIRS <- Filter(function(p) all(p %in% NM), PAIRS)
out <- list()
for (n in names(S)) { d <- filt(S[[n]]); setorder(d, chr, pos38); r <- jk(function(k) h2fit(d$z[k], d$n_eff[k], d$ld[k])[1], nrow(d))
  out[[length(out) + 1]] <- data.table(trait1 = n, trait2 = "", analysis = "univariate_intercept", estimate = r[1], se = r[2], N1 = median(d$n_eff), N2 = NA, n_snps = nrow(d)) }
for (p in PAIRS) {
  d <- merge(filt(S[[p[1]]])[, .(ID, chr, pos38, a1, z1 = z, N1 = n_eff, ld)], filt(S[[p[2]]])[, .(ID, a1b = a1, z2 = z, N2 = n_eff)], by = "ID")
  d[a1 != a1b, z2 := -z2]; setorder(d, chr, pos38)
  r <- jk(function(k) gfit(d$z1[k], d$z2[k], d$N1[k], d$N2[k], d$ld[k])[1], nrow(d))
  rz <- cor(d$z1[d$z1^2 < 4 & d$z2^2 < 4], d$z2[d$z1^2 < 4 & d$z2^2 < 4]); N1 <- median(d$N1); N2 <- median(d$N2)
  out[[length(out) + 1]] <- data.table(trait1 = p[1], trait2 = p[2], analysis = "cross_intercept", estimate = r[1], se = r[2], N1 = N1, N2 = N2, n_snps = nrow(d),
    z = r[1] / r[2], p = 2 * pnorm(-abs(r[1] / r[2])), null_z_cor = rz, Nshared_eff = r[1] * sqrt(N1 * N2),
    Nshared_eff_lo = (r[1] - 1.96 * r[2]) * sqrt(N1 * N2), Nshared_eff_hi = (r[1] + 1.96 * r[2]) * sqrt(N1 * N2), frac_of_smaller = r[1] * sqrt(N1 * N2) / min(N1, N2))
  print(out[[length(out)]]) }
o <- rbindlist(out, fill = TRUE); dir.create(paste0(R, "results/checks"), showWarnings = FALSE)
fwrite(o, paste0(R, "results/checks/overlap_ldsc_uff.tsv"), sep = "\t"); print(o)
