# =============================================================================
# 01_prepare_counts.R : 분석할 숫자 표(count matrix) 준비
# -----------------------------------------------------------------------------
# 무엇을 하나?
#   RNA-seq 의 결과는 "유전자마다, 샘플마다 읽힌 조각(read) 수" 를 적은 표다.
#   이 단계에서는 그 표와 샘플 정보(누가 환자이고 누가 정상인지)를 읽어서
#   다음 단계가 바로 쓸 수 있는 형태로 정리한다.
#
#   1) 유전자 ID 가 Ensembl(예: ENSG00000141510) 이면 유전자 이름(예: TP53)으로 바꾼다.
#   2) 같은 이름으로 바뀐 유전자가 여러 개면 숫자를 더해 하나로 합친다.
#   3) 샘플 그룹 이름을 설정 파일의 group_map 에 따라 통일한다.
#   4) 데이터셋이 여러 개면 공통 유전자만 남겨 하나의 표로 합친다.
#
# 입력 : config/params.yaml 의 datasets
# 출력 : results/01_prepare/counts.tsv    (유전자 x 샘플)
#        results/01_prepare/metadata.tsv  (샘플별 group, batch)
# =============================================================================

.script_dir <- dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(.script_dir, "utils.R"))

suppressPackageStartupMessages({
  library(AnnotationDbi)
  library(org.Hs.eg.db)
})

cfg <- load_config()
out_dir <- step_dir(cfg, "01_prepare")
log_title("STEP 1. Count matrix 준비")

# -----------------------------------------------------------------------------
# 함수
# -----------------------------------------------------------------------------

#' Ensembl ID 를 유전자 이름(Symbol)으로 바꾸고, 같은 이름은 합친다.
#' 인터넷 없이 동작하도록 Bioconductor 의 org.Hs.eg.db 사전을 쓴다.
ensembl_to_symbol <- function(counts) {
  ids <- sub("\\.\\d+$", "", rownames(counts))   # ENSG...12.3 처럼 붙은 버전 번호 제거
  symbols <- AnnotationDbi::mapIds(org.Hs.eg.db, keys = ids, column = "SYMBOL",
                                   keytype = "ENSEMBL", multiVals = "first")
  keep <- !is.na(symbols) & symbols != ""
  log_step(sprintf("  Ensembl -> Symbol 변환: %d / %d 개 성공",
                   sum(keep), length(ids)))
  collapse_duplicates(counts[keep, , drop = FALSE], symbols[keep])
}

#' 같은 유전자 이름을 가진 행을 더해서 한 행으로 만든다.
collapse_duplicates <- function(counts, gene_names) {
  n_dup <- sum(duplicated(gene_names))
  if (n_dup > 0) log_step(sprintf("  중복 유전자 이름 %d 개를 합산", n_dup))
  rowsum(as.matrix(counts), group = gene_names, reorder = TRUE)
}

#' 데이터셋 하나를 읽어 정리된 counts 와 metadata 를 돌려준다.
load_dataset <- function(ds, add_prefix) {
  log_step("데이터셋 읽기: ", ds$name)
  counts <- read_matrix_table(ds$counts)
  meta <- read_matrix_table(ds$metadata)

  # (1) 유전자 ID 정리
  if (mean(grepl("^ENSG", rownames(counts))) > 0.5) {
    counts <- ensembl_to_symbol(counts)
  } else {
    counts <- collapse_duplicates(counts, rownames(counts))
  }
  # RSEM 같은 도구는 소수점이 있는 기대값을 주므로 정수로 반올림한다.
  counts <- round(counts)

  # (2) 그룹 정보 정리
  if (!ds$group_column %in% colnames(meta)) {
    stop(ds$name, ": metadata 에 '", ds$group_column, "' 열이 없습니다.")
  }
  group <- as.character(meta[[ds$group_column]])
  if (!is.null(ds$group_map)) {
    group_map <- unlist(ds$group_map)
    group <- unname(group_map[group])          # group_map 에 없는 그룹은 NA -> 제외
  }
  meta <- data.frame(group = group, batch = ds$name,
                     row.names = rownames(meta), check.names = FALSE)
  meta <- meta[!is.na(meta$group), , drop = FALSE]

  # (3) counts 와 metadata 에 모두 있는 샘플만 사용
  samples <- intersect(colnames(counts), rownames(meta))
  dropped <- setdiff(union(colnames(counts), rownames(meta)), samples)
  if (length(samples) == 0) {
    stop(ds$name, ": counts 열 이름과 metadata 샘플 이름이 하나도 맞지 않습니다.")
  }
  if (length(dropped) > 0) {
    log_step(sprintf("  한쪽에만 있거나 분석 그룹이 아닌 샘플 %d 개 제외", length(dropped)))
  }
  counts <- counts[, samples, drop = FALSE]
  meta <- meta[samples, , drop = FALSE]

  # 데이터셋이 여러 개면 샘플 이름 앞에 데이터셋 이름을 붙여 겹치지 않게 한다.
  if (add_prefix) {
    new_names <- paste(ds$name, samples, sep = "_")
    colnames(counts) <- new_names
    rownames(meta) <- new_names
  }
  log_step(sprintf("  유전자 %d 개, 샘플 %d 개", nrow(counts), ncol(counts)))
  list(counts = counts, meta = meta)
}

# -----------------------------------------------------------------------------
# 실행
# -----------------------------------------------------------------------------

multi <- length(cfg$datasets) > 1
loaded <- lapply(cfg$datasets, load_dataset, add_prefix = multi)

# 공통 유전자만 남기고 합치기
common_genes <- Reduce(intersect, lapply(loaded, function(x) rownames(x$counts)))
if (multi) {
  log_step(sprintf("데이터셋 %d 개의 공통 유전자: %d 개",
                   length(loaded), length(common_genes)))
}
counts <- do.call(cbind, lapply(loaded, function(x) x$counts[common_genes, , drop = FALSE]))
meta <- do.call(rbind, lapply(loaded, function(x) x$meta))

# 비교할 두 그룹이 실제로 있는지 확인
for (g in c(cfg$comparison$case, cfg$comparison$control)) {
  if (!g %in% meta$group) stop("metadata 에 그룹 '", g, "' 인 샘플이 없습니다.")
}

write_table(counts, file.path(out_dir, "counts.tsv"), rownames_to = "gene")
write_table(meta, file.path(out_dir, "metadata.tsv"), rownames_to = "sample")

log_step("그룹별 샘플 수:")
print(table(batch = meta$batch, group = meta$group))
