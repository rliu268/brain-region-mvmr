#!/usr/bin/env Rscript
# usage: Rscript coloc_region.R <region> [max_pairs]
suppressPackageStartupMessages({ library(data.table); library(coloc) })
args <- commandArgs(trailingOnly = TRUE)
region <- args[1]; max_pairs <- if (length(args) >= 2) as.integer(args[2]) else Inf
cat("coloc version:", as.character(packageVersion("coloc")), "\n")

eq <- fread(cmd = sprintf("zcat out/%s.window_stats.tsv.gz", region))
sv <- fread(cmd = "zcat data/savage2018.txt.gz", select = c("SNP","A1","A2","stdBeta","SE"))
sv <- sv[!duplicated(SNP) & is.finite(stdBeta) & is.finite(SE) & SE > 0]
sv[, `:=`(A1 = toupper(A1), A2 = toupper(A2))]
setkey(sv, SNP)

eq <- eq[!is.na(rsid) & rsid != "NA" & is.finite(beta) & is.finite(se) & se > 0 &
         is.finite(maf) & maf > 0 & maf < 1 & is.finite(an)]
setkey(eq, inst, gene)
pairs <- unique(eq[, .(inst, gene)])
if (is.finite(max_pairs)) pairs <- head(pairs, max_pairs)
cat("gene-instrument pairs to test:", nrow(pairs), "\n")

run_coloc <- function(d1, d2) {
  r <- NULL
  invisible(capture.output(r <- suppressMessages(coloc.abf(d1, d2))))
  r$summary
}
first_err <- NULL; n_skip <- 0L
res <- vector("list", nrow(pairs))
for (i in seq_len(nrow(pairs))) {
  d <- eq[.(pairs$inst[i], pairs$gene[i])]
  d <- d[!duplicated(rsid)]
  m <- merge(d, sv[.(d$rsid), nomatch = 0L], by.x = "rsid", by.y = "SNP")
  m <- m[(ref == A1 & alt == A2) | (ref == A2 & alt == A1)]
  if (nrow(m) < 50) { n_skip <- n_skip + 1L; next }
  d1 <- list(snp = m$rsid, beta = m$beta, varbeta = m$se^2, N = m$an[1] / 2,
             MAF = pmin(m$maf, 1 - m$maf), type = "quant")
  d2 <- list(snp = m$rsid, beta = m$stdBeta, varbeta = m$SE^2, type = "quant", sdY = 1)
  out <- tryCatch(run_coloc(d1, d2), error = function(e) {
    if (is.null(first_err)) first_err <<- conditionMessage(e); NULL })
  if (!is.null(out)) res[[i]] <- data.table(inst = pairs$inst[i], gene = pairs$gene[i], t(out))
}
cat(sprintf("skipped (<50 shared SNPs): %d\n", n_skip))
if (!is.null(first_err)) message("First coloc error: ", first_err)
gl <- rbindlist(res)
if (nrow(gl) == 0) stop("no coloc results; see messages above")
fwrite(gl, sprintf("out/%s.coloc_genes.tsv", region), sep = "\t")
pp <- gl[, .SD[which.max(PP.H4.abf)], by = inst][, .(inst, gene, nsnps, PP4 = PP.H4.abf)]
fwrite(pp, sprintf("out/%s.pp_region.tsv", region), sep = "\t")
cat(sprintf("%s: %d gene-level tests, %d instruments, %d with PP4 > 0.8\n",
            region, nrow(gl), nrow(pp), sum(pp$PP4 > 0.8)))
