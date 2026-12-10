# =============================================================================
# 02_normalize_batch.R : 품질 확인, 정규화, 배치 보정, PCA
# -----------------------------------------------------------------------------
# 무엇을 하나?
#   샘플마다 sequencing 된 총량(library size)이 달라서 숫자를 그대로 비교하면 안 된다.
#   예: A 샘플은 총 2천만 read, B 샘플은 4천만 read 라면 B 의 숫자가 전부 2배쯤 크다.
#
#   1) 발현량이 너무 적은 유전자를 걸러낸다 (edgeR::filterByExpr).
#      거의 0인 유전자는 통계적으로 의미 있는 비교가 어렵고 잡음만 늘린다.
#   2) TMM 방법으로 샘플 간 총량 차이를 보정한다 (정규화).
#   3) log2-CPM(백만 read 당 개수의 로그값)으로 바꿔 그림과 비교에 쓴다.
#   4) 데이터셋이 여러 개면 데이터셋 차이(batch effect)를 줄인다.
#      (실험 장소·시기·장비 차이 때문에 생기는, 생물학과 무관한 차이)
#   5) PCA 로 샘플들이 어떻게 모이는지 한 장의 그림으로 본다.
#
# 입력 : results/01_prepare/counts.tsv, metadata.tsv
# 출력 : results/02_normalize/
#          dge.rds                 다음 단계(DEG)에 넘길 edgeR 객체
#          logcpm.tsv              정규화된 발현값
#          logcpm_corrected.tsv    배치 보정된 발현값 (데이터셋 1개면 logcpm 과 같음)
#          qc_library_size.png     샘플별 총 read 수
#          qc_expression_density.png  필터링·정규화 전후 분포
#          pca.png                 PCA
# =============================================================================

.script_dir <- dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(.script_dir, "utils.R"))

suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
  library(patchwork)
})

cfg <- load_config()
in_dir <- file.path(cfg$output_dir, "01_prepare")
out_dir <- step_dir(cfg, "02_normalize")
log_title("STEP 2. 품질 확인 / 정규화 / 배치 보정")

counts <- as.matrix(read_matrix_table(file.path(in_dir, "counts.tsv")))
meta <- read_metadata(file.path(in_dir, "metadata.tsv"), cfg)
meta <- meta[colnames(counts), , drop = FALSE]
n_batch <- nlevels(meta$batch)
colors <- group_colors(cfg)

# -----------------------------------------------------------------------------
# 1) 샘플별 총 read 수 (library size)
# -----------------------------------------------------------------------------
lib_df <- data.frame(sample = colnames(counts),
                     million_reads = colSums(counts) / 1e6,
                     group = meta$group, batch = meta$batch)
lib_df$sample <- factor(lib_df$sample, levels = lib_df$sample[order(lib_df$group, lib_df$million_reads)])

p_lib <- ggplot(lib_df, aes(sample, million_reads, fill = group)) +
  geom_col() +
  scale_fill_manual(values = colors) +
  labs(title = "샘플별 총 read 수 (library size)",
       subtitle = "막대 높이가 크게 다르면 정규화가 꼭 필요하다는 뜻",
       x = NULL, y = "총 read 수 (백만)", fill = "그룹") +
  theme_pipeline() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 7))
save_plot(p_lib, file.path(out_dir, "qc_library_size.png"), width = 9, height = 4.5)

# -----------------------------------------------------------------------------
# 2) 저발현 유전자 제거 + TMM 정규화
# -----------------------------------------------------------------------------
dge <- DGEList(counts = counts, group = meta$group)
dge$samples$batch <- meta$batch

keep <- filterByExpr(dge, group = meta$group)
log_step(sprintf("저발현 유전자 제거: %d -> %d 개 유지 (%.0f%%)",
                 nrow(dge), sum(keep), 100 * mean(keep)))
dge_raw <- dge                              # 그림 비교용으로 필터 전 상태 보관
dge <- dge[keep, , keep.lib.sizes = FALSE]
dge <- calcNormFactors(dge, method = "TMM")

logcpm <- cpm(dge, log = TRUE, prior.count = 2)

# -----------------------------------------------------------------------------
# 3) 배치 보정 (데이터셋이 2개 이상일 때만)
# -----------------------------------------------------------------------------
# removeBatchEffect 는 그림(PCA, 히트맵)용 값을 만든다.
# 실제 DEG 통계 검정은 보정된 값이 아니라 원래 count 에 "batch 를 설명변수로 넣은 모델"로
# 처리한다(03_deg.R). 그래야 통계가 정확하다.
if (n_batch > 1) {
  log_step(sprintf("데이터셋 %d 개 -> 배치 효과 보정", n_batch))
  logcpm_corrected <- removeBatchEffect(logcpm, batch = meta$batch,
                                        design = model.matrix(~ meta$group))
} else {
  log_step("데이터셋 1 개 -> 배치 보정 생략")
  logcpm_corrected <- logcpm
}

saveRDS(dge, file.path(out_dir, "dge.rds"))
write_table(round(logcpm, 4), file.path(out_dir, "logcpm.tsv"), rownames_to = "gene")
write_table(round(logcpm_corrected, 4), file.path(out_dir, "logcpm_corrected.tsv"), rownames_to = "gene")

# -----------------------------------------------------------------------------
# 4) 발현값 분포: 필터링·정규화 전후 비교
# -----------------------------------------------------------------------------
density_df <- function(mat, label) {
  data.frame(value = as.vector(mat),
             sample = rep(colnames(mat), each = nrow(mat)),
             group = rep(meta[colnames(mat), "group"], each = nrow(mat)),
             stage = label)
}
dens <- rbind(
  density_df(cpm(dge_raw, log = TRUE, normalized.lib.sizes = FALSE), "① 원본 (log2 CPM)"),
  density_df(logcpm, "② 저발현 제거 + TMM 정규화")
)
p_dens <- ggplot(dens, aes(value, group = sample, colour = group)) +
  geom_density(linewidth = 0.3, alpha = 0.6) +
  facet_wrap(~ stage, scales = "free_y") +
  scale_colour_manual(values = colors) +
  labs(title = "샘플별 발현값 분포",
       subtitle = "② 에서 선들이 겹칠수록 샘플 간 비교가 공정해졌다는 뜻",
       x = "log2 CPM", y = "밀도", colour = "그룹") +
  theme_pipeline()
save_plot(p_dens, file.path(out_dir, "qc_expression_density.png"), width = 10, height = 4.5)

# -----------------------------------------------------------------------------
# 5) PCA
# -----------------------------------------------------------------------------
# 수천 개 유전자의 발현 패턴을 두 개의 축(PC1, PC2)으로 요약한 지도.
# 가까이 있는 점 = 전체 발현 패턴이 비슷한 샘플.
pca_plot <- function(mat, title) {
  top <- head(order(apply(mat, 1, var), decreasing = TRUE), 1000)  # 변화가 큰 유전자 1000개
  pca <- prcomp(t(mat[top, ]))
  var_pct <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)
  df <- data.frame(pca$x[, 1:2], group = meta$group, batch = meta$batch)
  p <- ggplot(df, aes(PC1, PC2, colour = group)) +
    geom_point(size = 3, alpha = 0.85) +
    scale_colour_manual(values = colors) +
    labs(title = title,
         x = sprintf("PC1 (%.1f%%)", var_pct[1]),
         y = sprintf("PC2 (%.1f%%)", var_pct[2]),
         colour = "그룹") +
    theme_pipeline()
  if (n_batch > 1) p <- p + aes(shape = batch) + labs(shape = "데이터셋")
  p
}

if (n_batch > 1) {
  p_pca <- pca_plot(logcpm, "PCA: 배치 보정 전") + pca_plot(logcpm_corrected, "PCA: 배치 보정 후") +
    plot_layout(guides = "collect")
  save_plot(p_pca, file.path(out_dir, "pca.png"), width = 12, height = 5)
} else {
  p_pca <- pca_plot(logcpm, "PCA: 샘플 간 전체 발현 패턴") +
    labs(subtitle = "색이 섞여 있으면 두 그룹 차이가 전체 패턴을 바꿀 만큼 크지는 않다는 뜻")
  save_plot(p_pca, file.path(out_dir, "pca.png"), width = 7.5, height = 5.5)
}
