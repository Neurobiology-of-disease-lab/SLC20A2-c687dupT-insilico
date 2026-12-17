suppressMessages({library(aenmd); library(VariantAnnotation)})
vr <- rowRanges(readVcf("v.vcf","GRCh38"))
vr$ref <- vr$REF; vr$alt <- unlist(vr$ALT); mcols(vr) <- mcols(vr)[,c("ref","alt")]
out <- unlist(annotate_nmd(process_variants(vr)))
d <- as.data.frame(out$res_aenmd); d$tx <- names(out); print(d)
