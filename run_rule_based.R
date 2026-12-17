# Rule-based NMD tools for SLC20A2 c.687dup -> outputs/*.tsv (+ sessionInfo)
suppressMessages({library(masonmd); library(aenmd); library(VariantAnnotation)})
dir.create("outputs", showWarnings = FALSE)
# masonmd (GRCh37, Entrez 6575). Correct insertion input = two flanking coordinates.
runs <- list(
  correct_flanking = c(42302206, 42302207),
  old_input_single = c(42302207, 42302207))   # input used for the original Table 1 (2-nt artefact)
m <- do.call(rbind, lapply(names(runs), function(n) {
  r <- classify.nmd(gene_id = 6575, ref = 37, mut_start = runs[[n]][1], mut_end = runs[[n]][2], ref_nt = "-", mut_nt = "A")
  data.frame(run = n, mut_start = runs[[n]][1], mut_end = runs[[n]][2], t(r), check.names = FALSE)
}))
lc <- get.longest.cds(6575, 37)
m$masonmd_txid <- lc$txid; m$wt_cds_length <- nchar(lc$seq)
write.table(m, "outputs/masonmd_output.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
# aenmd (GRCh38 VCF, Ensembl v105)
vr <- rowRanges(readVcf("slc20a2_c687dupT_hg38_corrected.vcf", "GRCh38"))
vr$ref <- vr$REF; vr$alt <- unlist(vr$ALT); mcols(vr) <- mcols(vr)[, c("ref", "alt")]
out <- unlist(annotate_nmd(process_variants(vr)))
a <- as.data.frame(out$res_aenmd); a <- cbind(variant = "8:42444688:C>CA", a)
write.table(a, "outputs/aenmd_output.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(capture.output(sessionInfo()), "outputs/sessionInfo_R.txt")
print(m); print(a)
