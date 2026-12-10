# =============================================================================
# merge_rsem_counts.R : 샘플별 RSEM 결과를 하나의 count 표로 합치기
# -----------------------------------------------------------------------------
# align_and_quantify.sh 가 샘플마다 만든 <샘플>.genes.results 의 expected_count 열을 모아
# "유전자 x 샘플" 표를 만든다. 이 표가 R 파이프라인(01_prepare_counts.R)의 입력이 된다.
#
# 사용법:
#   Rscript merge_rsem_counts.R <RSEM_결과_폴더> <출력_파일.tsv>
#   예: Rscript merge_rsem_counts.R star_rsem/ data/MY_STUDY/counts.tsv
# =============================================================================

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("사용법: Rscript merge_rsem_counts.R <RSEM_결과_폴더> <출력_파일.tsv>")
}
rsem_dir <- args[1]
out_file <- args[2]

files <- list.files(rsem_dir, pattern = "\\.genes\\.results$", recursive = TRUE, full.names = TRUE)
if (length(files) == 0) stop("genes.results 파일을 찾지 못했습니다: ", rsem_dir)

samples <- sub("\\.genes\\.results$", "", basename(files))
counts <- lapply(files, function(f) {
  x <- read.delim(f, check.names = FALSE)
  setNames(x$expected_count, x$gene_id)
})
genes <- names(counts[[1]])
mat <- do.call(cbind, lapply(counts, function(x) x[genes]))
colnames(mat) <- samples

dir.create(dirname(out_file), recursive = TRUE, showWarnings = FALSE)
write.table(data.frame(gene = genes, round(mat), check.names = FALSE),
            out_file, sep = "\t", quote = FALSE, row.names = FALSE)
message(sprintf("샘플 %d 개, 유전자 %d 개 -> %s", ncol(mat), nrow(mat), out_file))
