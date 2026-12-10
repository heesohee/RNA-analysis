# =============================================================================
# 03_deg.R : 차등발현유전자(DEG, Differentially Expressed Genes) 찾기
# -----------------------------------------------------------------------------
# 무엇을 하나?
#   "환자 그룹에서 정상 그룹보다 확실히 더 많이(또는 적게) 발현되는 유전자는?"
#   유전자 약 1~2만 개 하나하나에 대해 통계 검정을 한다.
#
#   - 도구: edgeR 의 quasi-likelihood F-test (glmQLFit / glmQLFTest)
#     RNA-seq count 는 정규분포가 아니라 "음이항분포"를 따르기 때문에 이를 반영한 모델을 쓴다.
#   - 데이터셋이 여러 개면 모델에 batch 를 함께 넣어 데이터셋 차이를 빼고 그룹 차이만 본다.
#       모델: 발현량 ~ batch + group
#
# 결과 표의 열 의미
#   logFC  : log2 배수 변화. +1 이면 case 에서 2배 높음, -1 이면 절반
#   logCPM : 평균 발현량 (log2 CPM)
#   PValue : 우연히 이 정도 차이가 날 확률
#   FDR    : 유전자 수만큼 검정을 반복한 것을 보정한 p값 (거짓 발견 비율)
#   direction : Up(증가) / Down(감소) / NS(유의하지 않음)
#
# 입력 : results/02_normalize/dge.rds
# 출력 : results/03_deg/deg_all.tsv, deg_significant.tsv, deg_summary.tsv
# =============================================================================

.script_dir <- dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(.script_dir, "utils.R"))

suppressPackageStartupMessages(library(edgeR))

cfg <- load_config()
out_dir <- step_dir(cfg, "03_deg")
log_title("STEP 3. DEG 분석 (edgeR)")

dge <- readRDS(file.path(cfg$output_dir, "02_normalize", "dge.rds"))
group <- factor(dge$samples$group, levels = c(cfg$comparison$control, cfg$comparison$case))
batch <- droplevels(factor(dge$samples$batch))

# -----------------------------------------------------------------------------
# 1) 모델(design matrix) 만들기
# -----------------------------------------------------------------------------
if (nlevels(batch) > 1) {
  design <- model.matrix(~ batch + group)
  log_step("모델: 발현량 ~ batch + group (데이터셋 차이 보정)")
} else {
  design <- model.matrix(~ group)
  log_step("모델: 발현량 ~ group")
}
group_coef <- ncol(design)   # 마지막 열 = case vs control 효과
log_step(sprintf("비교: %s vs %s (logFC > 0 이면 %s 에서 높음)",
                 cfg$comparison$case, cfg$comparison$control, cfg$comparison$case))

# -----------------------------------------------------------------------------
# 2) 통계 검정
# -----------------------------------------------------------------------------
dge <- estimateDisp(dge, design)        # 유전자별 변동성(분산) 추정
fit <- glmQLFit(dge, design, robust = TRUE)
test <- glmQLFTest(fit, coef = group_coef)

res <- topTags(test, n = Inf, sort.by = "PValue")$table
res <- data.frame(gene = rownames(res),
                  logFC = round(res$logFC, 4),
                  logCPM = round(res$logCPM, 4),
                  F = round(res$F, 4),
                  PValue = signif(res$PValue, 4),
                  FDR = signif(res$FDR, 4),
                  check.names = FALSE)
res$direction <- classify_direction(res$logFC, res[[cfg$deg$p_column]], cfg)

# -----------------------------------------------------------------------------
# 3) 저장 + 요약
# -----------------------------------------------------------------------------
sig <- res[res$direction != "NS", ]
write_table(res, file.path(out_dir, "deg_all.tsv"))
write_table(sig, file.path(out_dir, "deg_significant.tsv"))

summary_df <- data.frame(
  comparison = sprintf("%s vs %s", cfg$comparison$case, cfg$comparison$control),
  rule = deg_rule_text(cfg),
  tested_genes = nrow(res),
  up = sum(res$direction == "Up"),
  down = sum(res$direction == "Down"),
  check.names = FALSE
)
write_table(summary_df, file.path(out_dir, "deg_summary.tsv"))

log_step(sprintf("검정한 유전자 %d 개 중 DEG: 증가 %d 개, 감소 %d 개 (기준: %s)",
                 nrow(res), summary_df$up, summary_df$down, deg_rule_text(cfg)))
if (nrow(sig) == 0) {
  log_step("기준을 만족하는 DEG 가 없습니다. config 의 deg 기준을 완화해 볼 수 있습니다.")
} else {
  log_step("p값이 가장 작은 DEG 10 개:")
  print(head(sig[, c("gene", "logFC", "PValue", "FDR", "direction")], 10), row.names = FALSE)
}
