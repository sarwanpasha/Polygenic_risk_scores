# Copy of 39b_rg_generic.R for the ancestry-matched runs (outputs under prs/c7/; the original script is unchanged).
# LDSC-style h2 and rg for an arbitrary trait set and LD ancestry. Usage: Rscript 39b_rg_generic.R ANC OUTNAME TRAIT1 TRAIT2 ...
suppressMessages(library(data.table))
a <- commandArgs(TRUE); anc <- a[1]; outn <- a[2]; NM <- a[-(1:2)]
R <- "/path/to/project/"
M <- sum(sapply(1:22, function(cc) nrow(fread(sprintf("%sldref/%s/chr%d_info.tsv", R, anc, cc), select = 1))))
S <- lapply(setNames(NM, NM), function(n) fread(sprintf("%sprs/c7/sst_matched/%s_%s_qc.tsv", R, n, anc)))
wls <- function(y, x, w) { X <- cbind(1, x); solve(crossprod(X, X * w), crossprod(X, y * w)) }
h2fit <- function(z, N, l) { chi2 <- z^2; h <- 0.1
  for (it in 1:2) { w <- 1 / (pmax(l, 1) * (1 + N * h * l / M)^2); b <- wls(chi2, N * l / M, w); h <- max(min(b[2], 1), 1e-4) }; b[2] }
rhofit <- function(z1, z2, N1, N2, l, h1, h2) { w <- 1 / (pmax(l, 1) * (1 + N1 * max(h1, 1e-4) * l / M) * (1 + N2 * max(h2, 1e-4) * l / M))
  wls(z1 * z2, sqrt(N1 * N2) * l / M, w) }
filt <- function(d) { d <- d[!(chr == 6 & pos38 > 25e6 & pos38 < 34e6)]; d <- d[!(chr == 19 & pos38 > 43.9e6 & pos38 < 45.9e6)]; d[z^2 < max(80, median(n_eff) / 1000)] }
jk <- function(f, n, nb = 200) { bl <- cut(seq_len(n), nb, labels = FALSE); full <- f(rep(TRUE, n)); ps <- sapply(1:nb, function(b) f(bl != b)); c(full, sqrt((nb - 1) / nb * sum((ps - mean(ps))^2))) }
out <- list()
for (n in NM) { d <- filt(S[[n]]); setorder(d, chr, pos38); r <- jk(function(k) h2fit(d$z[k], d$n_eff[k], d$ld[k]), nrow(d))
  out[[length(out) + 1]] <- data.table(analysis = "h2", trait1 = n, trait2 = "", estimate = r[1], se = r[2], intercept = NA, N = median(d$n_eff)) }
for (i in 1:(length(NM) - 1)) for (j in (i + 1):length(NM)) {
  d <- merge(filt(S[[NM[i]]])[, .(ID, chr, pos38, a1, z1 = z, N1 = n_eff, ld)], filt(S[[NM[j]]])[, .(ID, a1b = a1, z2 = z, N2 = n_eff)], by = "ID")
  d[a1 != a1b, z2 := -z2]; setorder(d, chr, pos38)
  f <- function(k) { h1 <- h2fit(d$z1[k], d$N1[k], d$ld[k]); h2 <- h2fit(d$z2[k], d$N2[k], d$ld[k])
    rhofit(d$z1[k], d$z2[k], d$N1[k], d$N2[k], d$ld[k], h1, h2)[2] / sqrt(max(h1, 1e-4) * max(h2, 1e-4)) }
  r <- jk(f, nrow(d)); ic <- rhofit(d$z1, d$z2, d$N1, d$N2, d$ld, h2fit(d$z1, d$N1, d$ld), h2fit(d$z2, d$N2, d$ld))[1]
  out[[length(out) + 1]] <- data.table(analysis = "rg", trait1 = NM[i], trait2 = NM[j], estimate = r[1], se = r[2], intercept = ic, N = NA) }
res <- rbindlist(out); fwrite(res, sprintf("%sresults/c7/ldsc_%s.tsv", R, outn), sep = "\t"); print(res)
