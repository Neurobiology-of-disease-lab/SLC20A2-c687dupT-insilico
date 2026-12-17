# aenmd 0.3.11 with GENCODE v43 annotation (sensitivity re-run, 2026-11-27)
suppressMessages({library(aenmd); library(VariantAnnotation)})
ad_swap_annotation("aenmd.data.gencode.v43")
cat("annotation:", aenmd:::._EA_dataPackage_name, "\n")
vr <- rowRanges(readVcf("slc20a2_c687dupT_hg38_corrected.vcf","GRCh38"))
vr$ref <- vr$REF; vr$alt <- unlist(vr$ALT); mcols(vr) <- mcols(vr)[,c("ref","alt")]
out <- unlist(annotate_nmd(process_variants(vr)))
d <- as.data.frame(out$res_aenmd); d$tx <- names(out); print(d)
write.table(d, "outputs/aenmd_output_gencode_v43.tsv", sep="\t", quote=FALSE, row.names=FALSE)
