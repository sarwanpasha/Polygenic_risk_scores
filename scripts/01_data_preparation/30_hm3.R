# HapMap3 variants common to ADSP and U19 genotype sets; ID = chr:pos38:sorted alleles; rsID map for PRS-CS
suppressMessages(library(data.table))
R <- "/path/to/project/"
m <- as.data.table(readRDS(paste0(R,"ref/map_hm3.rds"))); print(names(m)); print(nrow(m))
m <- m[!is.na(pos_hg38) & chr %in% 1:22]
a <- pmin(m$a0,m$a1); b <- pmax(m$a0,m$a1)
m[, ID := paste(chr,pos_hg38,a,b,sep=":")]
ids <- function(f) fread(cmd=paste("grep -v '^##'",f),select=3)[[1]]
keep <- rbindlist(lapply(1:22,function(cc){ x<-m[m$chr==cc]; x[ID %in% ids(sprintf("%sgeno/adsp/chr%d.pvar",R,cc)) & ID %in% ids(sprintf("%sgeno/u19/chr%d.pvar",R,cc))]}))
keep <- keep[!duplicated(ID) & !duplicated(rsid)]
fwrite(keep[,.(ID,rsid,chr,pos19=pos,pos38=pos_hg38,a0,a1)], paste0(R,"ref/hm3_common.tsv"), sep="\t")
fwrite(keep[,.(ID)], paste0(R,"ref/hm3_common.ids"), col.names=FALSE)
fwrite(keep[,.(chr,rsid,0,pos38=pos_hg38,a1,a0)], paste0(R,"ref/prscs_target.bim"), sep="\t", col.names=FALSE)
cat("HM3 autosomal with hg38:", nrow(m), " common to ADSP+U19:", nrow(keep), "\n")
