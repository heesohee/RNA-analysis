# =============================================================================
# 04_enrichment.R : 기능 분석 (Pathway / Gene set analysis)
# -----------------------------------------------------------------------------
# 무엇을 하나?
#   DEG 목록은 유전자 이름의 나열일 뿐이라 그 자체로는 해석이 어렵다.
#   "이 유전자들이 모여서 어떤 생물학적 기능을 하는가?" 를 묻는 단계다.
#
#   (A) ORA (Over-Representation Analysis)
#       DEG 목록 안에 특정 기능(예: 면역 반응)의 유전자가 우연보다 많이 들어 있는지 검정.
#       증가(Up) / 감소(Down) 목록을 따로 본다.
#       데이터베이스: GO 생물학적 과정, KEGG, Reactome, WikiPathways, MSigDB Hallmark
#
#   (B) GSEA (Gene Set Enrichment Analysis)
#       DEG 기준선을 긋지 않고, 모든 유전자를 "얼마나 증가했나" 순서로 줄 세운 뒤
#       특정 기능의 유전자들이 위쪽(증가) 또는 아래쪽(감소)에 몰려 있는지 본다.
#       개별 유전자 변화는 작아도 같은 기능의 유전자들이 함께 움직이면 잡아낼 수 있다.
#
# 입력 : results/03_deg/deg_all.tsv
# 출력 : results/04_enrichment/
#          ora_<DB>.tsv, ora_<DB>_dotplot.png   ORA 결과
#          gsea_hallmark.tsv, gsea_hallmark_nes.png, gsea_top_pathway.png
#          enrichment_results.xlsx              모든 결과를 시트별로 모은 엑셀
#          enrichment_status.tsv                DB 별 성공/실패 기록
# =============================================================================

.script_dir <- dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(.script_dir, "utils.R"))

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(ReactomePA)
  library(org.Hs.eg.db)
  library(msigdbr)
  library(fgsea)
  library(enrichplot)
  library(openxlsx)
})

cfg <- load_config()
out_dir <- step_dir(cfg, "04_enrichment")
log_title("STEP 4. 기능 분석 (ORA + GSEA)")
set.seed(100)

ecfg <- cfg$enrichment
deg <- read.delim(file.path(cfg$output_dir, "03_deg", "deg_all.tsv"), check.names = FALSE)

# -----------------------------------------------------------------------------
# 준비: 유전자 목록과 ID 변환
# -----------------------------------------------------------------------------
# KEGG / Reactome / WikiPathways 는 유전자 이름 대신 Entrez 번호를 쓰므로 변환해 둔다.
to_entrez <- function(symbols) {
  ids <- suppressMessages(AnnotationDbi::mapIds(org.Hs.eg.db, keys = symbols,
                                                column = "ENTREZID", keytype = "SYMBOL",
                                                multiVals = "first"))
  unique(na.omit(unname(ids)))
}

gene_sets <- list(Up = deg$gene[deg$direction == "Up"],
                  Down = deg$gene[deg$direction == "Down"])
gene_sets <- gene_sets[lengths(gene_sets) > 0]
universe_symbol <- deg$gene          # 배경 = 이번 분석에서 실제로 검정한 유전자 전체
universe_entrez <- to_entrez(universe_symbol)
log_step(sprintf("ORA 입력: 증가 %d 개, 감소 %d 개 / 배경 유전자 %d 개",
                 length(gene_sets$Up), length(gene_sets$Down), length(universe_symbol)))

#' msigdbr 버전에 따라 인자 이름이 다르다 (v10 부터 category -> collection).
load_msigdb <- function(collection) {
  df <- tryCatch(msigdbr(species = ecfg$species, collection = collection),
                 error = function(e) msigdbr(species = ecfg$species, category = collection))
  as.data.frame(df[, c("gs_name", "gene_symbol")])
}
hallmark <- load_msigdb(ecfg$gsea_collection)

# -----------------------------------------------------------------------------
# (A) ORA
# -----------------------------------------------------------------------------
# DB 마다 compareCluster 에 넘길 함수와 인자를 정의한다.
ora_specs <- list(
  GO_BP = list(fun = "enrichGO", id = "symbol",
               args = list(OrgDb = org.Hs.eg.db, keyType = "SYMBOL", ont = "BP",
                           universe = universe_symbol)),
  KEGG = list(fun = "enrichKEGG", id = "entrez",
              args = list(organism = "hsa", universe = universe_entrez)),
  Reactome = list(fun = "enrichPathway", id = "entrez",
                  args = list(organism = "human", universe = universe_entrez, readable = TRUE)),
  WikiPathways = list(fun = "enrichWP", id = "entrez",
                      args = list(organism = ecfg$species, universe = universe_entrez)),
  Hallmark = list(fun = "enricher", id = "symbol",
                  args = list(TERM2GENE = hallmark, universe = universe_symbol))
)

run_ora <- function(db) {
  spec <- ora_specs[[db]]
  clusters <- if (spec$id == "entrez") lapply(gene_sets, to_entrez) else gene_sets
  args <- c(list(geneClusters = clusters, fun = spec$fun,
                 pvalueCutoff = ecfg$p_cutoff, pAdjustMethod = "BH"),
            spec$args)
  # KEGG, WikiPathways 는 인터넷에서 최신 정보를 받아오므로 실패할 수 있다 -> 기록만 하고 계속
  result <- tryCatch(suppressMessages(do.call(compareCluster, args)),
                     error = function(e) e)
  if (inherits(result, "error")) {
    return(list(status = paste("실패:", conditionMessage(result)), result = NULL))
  }
  if (is.null(result) || nrow(as.data.frame(result)) == 0) {
    return(list(status = "유의한 항목 없음", result = NULL))
  }
  if (spec$id == "entrez" && spec$fun != "enrichPathway") {
    result <- setReadable(result, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
  }
  list(status = sprintf("%d 개 항목", nrow(as.data.frame(result))), result = result)
}

ora_tables <- list()
status <- data.frame(analysis = character(), result = character())
for (db in intersect(ecfg$databases, names(ora_specs))) {
  log_step("ORA: ", db)
  ora <- run_ora(db)
  status[nrow(status) + 1, ] <- c(paste0("ORA_", db), ora$status)
  log_step("  -> ", ora$status)
  if (is.null(ora$result)) next

  tbl <- as.data.frame(ora$result)
  ora_tables[[db]] <- tbl
  write_table(tbl, file.path(out_dir, sprintf("ora_%s.tsv", db)))

  p <- suppressWarnings(dotplot(ora$result, showCategory = 10, label_format = 45)) +
    labs(title = sprintf("ORA: %s", db),
         subtitle = sprintf("Up/Down 유전자 목록에 많이 들어 있는 기능 (조정 p < %s)", ecfg$p_cutoff),
         x = NULL) +
    theme_pipeline(base_size = 10)
  save_plot(p, file.path(out_dir, sprintf("ora_%s_dotplot.png", db)), width = 8, height = 6.5)
}

# -----------------------------------------------------------------------------
# (B) GSEA (MSigDB Hallmark)
# -----------------------------------------------------------------------------
# 순위 점수 = 방향(+/-) x 유의성(-log10 p). 크게 증가한 유전자가 맨 위, 크게 감소한 유전자가 맨 아래.
log_step("GSEA: MSigDB ", ecfg$gsea_collection)
# 같은 점수(동점)가 많으면 순서가 임의로 정해지므로, logFC 를 아주 작게 더해 순서를 고정한다.
ranks <- sign(deg$logFC) * -log10(deg$PValue) + deg$logFC * 1e-4
names(ranks) <- deg$gene
ranks <- sort(ranks[!duplicated(names(ranks))], decreasing = TRUE)

pathways <- split(hallmark$gene_symbol, hallmark$gs_name)
gsea <- suppressWarnings(fgsea(pathways = pathways, stats = ranks, minSize = 15, maxSize = 500, eps = 0))
gsea <- gsea[order(gsea$padj, -abs(gsea$NES)), ]
gsea_df <- data.frame(
  pathway = gsea$pathway,
  NES = round(gsea$NES, 3),       # 정규화 점수: + 면 case 에서 증가, - 면 감소
  pval = signif(gsea$pval, 4),
  padj = signif(gsea$padj, 4),
  size = gsea$size,
  leading_edge = vapply(gsea$leadingEdge, function(x) paste(head(x, 20), collapse = ","), ""),
  check.names = FALSE
)
write_table(gsea_df, file.path(out_dir, "gsea_hallmark.tsv"))
n_sig <- sum(gsea_df$padj < ecfg$p_cutoff, na.rm = TRUE)
status[nrow(status) + 1, ] <- c("GSEA_Hallmark", sprintf("%d 개 유의 (padj < %s)", n_sig, ecfg$p_cutoff))
log_step(sprintf("  -> %d 개 gene set 중 %d 개 유의", nrow(gsea_df), n_sig))

# 그림 1: 유의한 gene set 의 NES 막대그래프
plot_df <- head(gsea_df[gsea_df$padj < ecfg$p_cutoff, ], 20)
if (nrow(plot_df) == 0) plot_df <- head(gsea_df, 10)   # 유의한 게 없으면 상위 10개라도 보여준다
plot_df$label <- gsub("_", " ", sub("^HALLMARK_", "", plot_df$pathway))
plot_df$label <- factor(plot_df$label, levels = plot_df$label[order(plot_df$NES)])
plot_df$direction <- ifelse(plot_df$NES > 0,
                            paste(cfg$comparison$case, "에서 증가"),
                            paste(cfg$comparison$case, "에서 감소"))
p_nes <- ggplot(plot_df, aes(NES, label, fill = direction)) +
  geom_col() +
  geom_vline(xintercept = 0, colour = "grey40") +
  scale_fill_manual(values = setNames(unname(direction_colors[c("Up", "Down")]),
                                      paste(cfg$comparison$case, c("에서 증가", "에서 감소")))) +
  labs(title = "GSEA: 함께 움직이는 유전자 묶음 (MSigDB Hallmark)",
       subtitle = sprintf("%s vs %s, 조정 p < %s 인 gene set",
                          cfg$comparison$case, cfg$comparison$control, ecfg$p_cutoff),
       x = "NES (정규화 농축 점수)", y = NULL, fill = NULL) +
  theme_pipeline() +
  theme(legend.position = "bottom")
save_plot(p_nes, file.path(out_dir, "gsea_hallmark_nes.png"), width = 8.5, height = 6)

# 그림 2: 가장 유의한 gene set 의 running score (GSEA 가 무엇을 보는지 보여주는 대표 그림)
top_pw <- gsea_df$pathway[1]
p_top <- plotEnrichment(pathways[[top_pw]], ranks) +
  labs(title = gsub("_", " ", top_pw),
       subtitle = sprintf("NES = %.2f, 조정 p = %.2g  ·  세로 눈금 = 이 묶음에 속한 유전자의 순위 위치",
                          gsea_df$NES[1], gsea_df$padj[1]),
       x = sprintf("유전자 순위 (왼쪽: %s 에서 증가 → 오른쪽: 감소)", cfg$comparison$case),
       y = "Enrichment score") +
  theme_pipeline()
save_plot(p_top, file.path(out_dir, "gsea_top_pathway.png"), width = 8, height = 4.5)

# -----------------------------------------------------------------------------
# 엑셀로 모으기
# -----------------------------------------------------------------------------
wb <- createWorkbook()
addWorksheet(wb, "README")
writeData(wb, "README", data.frame(
  항목 = c("비교", "DEG 기준", "ORA", "GSEA", "NES"),
  설명 = c(sprintf("%s vs %s", cfg$comparison$case, cfg$comparison$control),
           deg_rule_text(cfg),
           "Cluster 열: Up = 증가 유전자 목록, Down = 감소 유전자 목록",
           "모든 유전자를 sign(logFC) x -log10(PValue) 순서로 세워 분석",
           "+ 면 case 에서 증가, - 면 감소")))
for (db in names(ora_tables)) {
  addWorksheet(wb, paste0("ORA_", db))
  writeData(wb, paste0("ORA_", db), ora_tables[[db]])
}
addWorksheet(wb, "GSEA_Hallmark")
writeData(wb, "GSEA_Hallmark", gsea_df)
addWorksheet(wb, "status")
writeData(wb, "status", status)
saveWorkbook(wb, file.path(out_dir, "enrichment_results.xlsx"), overwrite = TRUE)
log_step("저장: ", file.path(out_dir, "enrichment_results.xlsx"))

write_table(status, file.path(out_dir, "enrichment_status.tsv"))
print(status, row.names = FALSE)
