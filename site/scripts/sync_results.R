# =============================================================================
# sync_results.R : Quarto 렌더링 직전에 실행 (_quarto.yml 의 pre-render)
# -----------------------------------------------------------------------------
# Quarto 는 사이트 폴더(site/) 밖의 그림을 결과물에 넣어 주지 않는다.
# 그래서 파이프라인 결과(results/)의 그림과 문서용 그림을 site/assets/results 로 복사한다.
# =============================================================================
site_dir <- normalizePath(".")
root <- dirname(site_dir)
results <- file.path(root, "results")

if (!dir.exists(file.path(results, "05_visualization"))) {
  stop("results/ 가 없습니다. 저장소 최상위에서 먼저 실행하세요: bash workflow/run_pipeline.sh")
}

dest <- file.path(site_dir, "assets", "results")
unlink(dest, recursive = TRUE)
dir.create(dest, recursive = TRUE)

pngs <- list.files(results, pattern = "\\.png$", recursive = TRUE, full.names = TRUE)
extra <- file.path(root, "docs", "figures", "pca_batch_correction_simulated.png")
ok <- file.copy(c(pngs, extra), dest, overwrite = TRUE)
message(sprintf("sync_results: 그림 %d 개를 site/assets/results 로 복사", sum(ok)))
