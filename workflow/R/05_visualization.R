# =============================================================================
# 05_visualization.R : DEG 결과 그림
# -----------------------------------------------------------------------------
# 무엇을 하나?
#   03 단계의 숫자 표를 한눈에 이해할 수 있는 그림으로 만든다.
#
#   1) Volcano plot : 모든 유전자를 "변화 크기(가로) x 확실한 정도(세로)" 로 찍은 그림.
#                     오른쪽 위 = 확실히 증가, 왼쪽 위 = 확실히 감소.
#   2) Heatmap      : 상위 DEG 들의 샘플별 발현을 색으로 칠한 표.
#                     같은 그룹 샘플끼리 비슷한 색 패턴을 보이는지 확인한다.
#   3) Boxplot      : 대표 유전자 몇 개를 골라 그룹별 실제 발현값 분포를 비교한다.
#
# 입력 : results/03_deg/deg_all.tsv, results/02_normalize/logcpm_corrected.tsv
# 출력 : results/05_visualization/volcano.png, heatmap_top_deg.png, boxplot_top_genes.png
# =============================================================================

.script_dir <- dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(.script_dir, "utils.R"))

suppressPackageStartupMessages({
  library(ggrepel)
  library(pheatmap)
})

cfg <- load_config()
out_dir <- step_dir(cfg, "05_visualization")
log_title("STEP 5. 시각화")

pcfg <- cfg$plots
case <- cfg$comparison$case
control <- cfg$comparison$control
p_col <- cfg$deg$p_column

deg <- read.delim(file.path(cfg$output_dir, "03_deg", "deg_all.tsv"), check.names = FALSE)
expr <- as.matrix(read_matrix_table(file.path(cfg$output_dir, "02_normalize", "logcpm_corrected.tsv")))
meta <- read_metadata(file.path(cfg$output_dir, "01_prepare", "metadata.tsv"), cfg)
meta <- meta[colnames(expr), , drop = FALSE]

sig <- deg[deg$direction != "NS", ]
n_up <- sum(deg$direction == "Up")
n_down <- sum(deg$direction == "Down")

# -----------------------------------------------------------------------------
# 1) Volcano plot
# -----------------------------------------------------------------------------
vol <- deg
vol$neglog10p <- -log10(vol[[p_col]])
vol$direction <- factor(vol$direction, levels = c("Up", "Down", "NS"))
labels <- head(sig[order(sig[[p_col]]), "gene"], pcfg$volcano_label_n)
vol$label <- ifelse(vol$gene %in% labels, vol$gene, NA)

legend_labels <- c(Up = sprintf("%s 에서 증가 (%d)", case, n_up),
                   Down = sprintf("%s 에서 감소 (%d)", case, n_down),
                   NS = "유의하지 않음")
p_vol <- ggplot(vol, aes(logFC, neglog10p, colour = direction)) +
  geom_point(data = subset(vol, direction == "NS"), size = 0.8, alpha = 0.5) +
  geom_point(data = subset(vol, direction != "NS"), size = 1.8, alpha = 0.9) +
  geom_vline(xintercept = c(-1, 1) * cfg$deg$logfc_cutoff, linetype = "dashed", colour = "grey50") +
  geom_hline(yintercept = -log10(cfg$deg$p_cutoff), linetype = "dashed", colour = "grey50") +
  geom_text_repel(aes(label = label), size = 3.2, max.overlaps = Inf,
                  min.segment.length = 0, show.legend = FALSE, na.rm = TRUE) +
  scale_colour_manual(values = direction_colors, labels = legend_labels, drop = FALSE) +
  labs(title = sprintf("Volcano plot: %s vs %s", case, control),
       subtitle = sprintf("점선 = DEG 기준 (%s). 바깥 위쪽 점일수록 크고 확실한 변화",
                          deg_rule_text(cfg)),
       x = sprintf("log2 Fold Change (+ : %s 에서 높음)", case),
       y = sprintf("-log10(%s)  (위로 갈수록 확실)", p_col),
       colour = NULL) +
  theme_pipeline() +
  theme(legend.position = "bottom")
save_plot(p_vol, file.path(out_dir, "volcano.png"), width = 8, height = 7)

# -----------------------------------------------------------------------------
# 2) Heatmap: 상위 DEG
# -----------------------------------------------------------------------------
# DEG 가 heatmap_top_n 보다 적으면 p값 순서로 상위 유전자를 채워서 그린다.
top_genes <- head(sig[order(sig[[p_col]]), "gene"], pcfg$heatmap_top_n)
heat_note <- "DEG"
if (length(top_genes) < 10) {
  top_genes <- head(deg[order(deg[[p_col]]), "gene"], pcfg$heatmap_top_n)
  heat_note <- sprintf("p값 상위 %d 개 유전자 (DEG 가 10 개 미만이라 대신 표시)", length(top_genes))
}
top_genes <- intersect(top_genes, rownames(expr))

# z-score: 유전자마다 (값 - 평균) / 표준편차. 유전자 사이 발현량 차이를 없애고 "샘플 간 상대적 높낮이"만 본다.
z <- t(scale(t(expr[top_genes, , drop = FALSE])))
z[z > 3] <- 3; z[z < -3] <- -3
sample_order <- order(meta$group)

annotation <- data.frame(그룹 = meta$group, row.names = rownames(meta))
ann_colors <- list(그룹 = group_colors(cfg))
if (nlevels(meta$batch) > 1) annotation$데이터셋 <- meta$batch

# ragg 장치를 써야 한글 제목이 깨지지 않는다
ragg::agg_png(file.path(out_dir, "heatmap_top_deg.png"), width = 9, height = 9, units = "in", res = 150)
pheatmap(z[, sample_order], annotation_col = annotation, annotation_colors = ann_colors,
         cluster_cols = FALSE, show_colnames = FALSE,
         gaps_col = sum(meta$group == control),
         color = colorRampPalette(c("#2471A3", "white", "#C0392B"))(101),
         breaks = seq(-3, 3, length.out = 102),
         fontsize_row = ifelse(length(top_genes) > 40, 6, 8),
         main = sprintf("Heatmap: %s\n빨강 = 그 유전자의 평균보다 높음, 파랑 = 낮음 (z-score)", heat_note))
invisible(dev.off())
log_step("그림 저장: ", file.path(out_dir, "heatmap_top_deg.png"))

# -----------------------------------------------------------------------------
# 3) Boxplot: 대표 유전자의 그룹별 발현
# -----------------------------------------------------------------------------
pick <- function(dir, n) head(sig[sig$direction == dir, ][order(sig[sig$direction == dir, p_col]), "gene"], n)
n_each <- ceiling(pcfg$boxplot_genes_n / 2)
box_genes <- c(pick("Up", n_each), pick("Down", n_each))
if (length(box_genes) == 0) box_genes <- head(deg$gene, pcfg$boxplot_genes_n)
box_genes <- intersect(box_genes, rownames(expr))

box_df <- data.frame(
  gene = rep(box_genes, each = ncol(expr)),
  value = as.vector(t(expr[box_genes, , drop = FALSE])),
  group = rep(meta$group, times = length(box_genes))
)
box_df$gene <- factor(box_df$gene, levels = box_genes)
stat_lab <- deg[match(box_genes, deg$gene), ]
stat_lab <- data.frame(gene = factor(box_genes, levels = box_genes),
                       text = sprintf("log2FC %.2f\np = %.1e", stat_lab$logFC, stat_lab$PValue))

p_box <- ggplot(box_df, aes(group, value, fill = group)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.6) +
  geom_jitter(width = 0.15, size = 1, alpha = 0.6) +
  geom_text(data = stat_lab, aes(x = 1.5, y = Inf, label = text), inherit.aes = FALSE,
            vjust = 1.3, size = 3, colour = "grey25") +
  facet_wrap(~ gene, scales = "free_y", nrow = 2) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.35))) +
  scale_fill_manual(values = group_colors(cfg)) +
  labs(title = "대표 DEG 의 그룹별 발현값",
       subtitle = "점 하나 = 샘플 하나. 상자 = 가운데 50% 샘플 범위, 가로줄 = 중앙값",
       x = NULL, y = "발현값 (log2 CPM)") +
  theme_pipeline() +
  theme(legend.position = "none")
save_plot(p_box, file.path(out_dir, "boxplot_top_genes.png"), width = 10, height = 6.5)
