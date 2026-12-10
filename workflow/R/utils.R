# =============================================================================
# utils.R : 모든 단계에서 같이 쓰는 함수 모음
# -----------------------------------------------------------------------------
# 각 단계 스크립트(01~05)는 맨 위에서 이 파일을 불러온다.
#   - 설정 파일 읽기, 결과 폴더 만들기
#   - 표 읽기/쓰기, 그림 저장
#   - 진행 상황 출력
# =============================================================================

# 한글 메시지와 설정 파일을 깨지지 않게 읽기 위해 UTF-8 로케일을 쓴다.
invisible(suppressWarnings(Sys.setlocale("LC_CTYPE", "en_US.UTF-8")))

suppressPackageStartupMessages({
  library(yaml)
  library(ggplot2)
})

# -----------------------------------------------------------------------------
# 설정
# -----------------------------------------------------------------------------

#' 설정 파일(config/params.yaml)을 읽고, 작업 폴더를 저장소 최상위로 맞춘다.
#'
#' 실행 예: Rscript workflow/R/03_deg.R config/params.yaml
#' 설정 파일 경로를 주지 않으면 config/params.yaml 을 쓴다.
load_config <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  config_path <- if (length(args) >= 1) args[1] else "config/params.yaml"
  if (!file.exists(config_path)) {
    stop("설정 파일을 찾을 수 없습니다: ", config_path,
         "\n저장소 최상위 폴더에서 실행했는지 확인하세요.")
  }
  config_path <- normalizePath(config_path)
  # config/params.yaml 의 상위 폴더 = 저장소 최상위
  setwd(dirname(dirname(config_path)))
  con <- file(config_path, encoding = "UTF-8")
  cfg <- yaml::yaml.load(paste(readLines(con, warn = FALSE), collapse = "\n"))
  close(con)
  validate_config(cfg)
  cfg
}

validate_config <- function(cfg) {
  required <- c("output_dir", "datasets", "comparison", "deg")
  missing <- setdiff(required, names(cfg))
  if (length(missing) > 0) {
    stop("설정 파일에 다음 항목이 없습니다: ", paste(missing, collapse = ", "))
  }
  if (cfg$comparison$case == cfg$comparison$control) {
    stop("comparison 의 case 와 control 이 같습니다.")
  }
  invisible(TRUE)
}

#' 단계별 결과 폴더 경로를 돌려준다. 없으면 만든다.
#' 예: step_dir(cfg, "03_deg") -> "results/03_deg"
step_dir <- function(cfg, step) {
  path <- file.path(cfg$output_dir, step)
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  path
}

# -----------------------------------------------------------------------------
# 진행 상황 출력
# -----------------------------------------------------------------------------

log_step <- function(...) {
  message(sprintf("[%s] %s", format(Sys.time(), "%H:%M:%S"), paste0(...)))
}

log_title <- function(title) {
  line <- strrep("=", 70)
  message("\n", line, "\n ", title, "\n", line)
}

# -----------------------------------------------------------------------------
# 표 읽기 / 쓰기 (모두 탭 구분)
# -----------------------------------------------------------------------------

#' 첫 열을 행 이름으로 쓰는 탭 구분 표를 읽는다.
read_matrix_table <- function(path) {
  if (!file.exists(path)) stop("파일이 없습니다: ", path)
  df <- read.delim(path, row.names = 1, check.names = FALSE,
                   stringsAsFactors = FALSE)
  df
}

#' 데이터프레임을 탭 구분 파일로 저장한다.
#' rownames_to 에 열 이름을 주면 행 이름을 첫 열로 넣어서 저장한다.
write_table <- function(df, path, rownames_to = NULL) {
  df <- as.data.frame(df, check.names = FALSE)
  if (!is.null(rownames_to)) {
    df <- cbind(setNames(data.frame(rownames(df), check.names = FALSE), rownames_to), df)
  }
  write.table(df, path, sep = "\t", quote = FALSE, row.names = FALSE)
  log_step("저장: ", path)
  invisible(path)
}

#' 메타데이터를 읽어서 group / batch 를 factor 로 맞춘다.
#' group 은 control 이 첫 번째 수준이 되도록 한다 (logFC = case 대비 control).
read_metadata <- function(path, cfg) {
  meta <- read_matrix_table(path)
  meta$group <- factor(meta$group,
                       levels = c(cfg$comparison$control, cfg$comparison$case))
  meta$batch <- factor(meta$batch)
  meta
}

# -----------------------------------------------------------------------------
# 그림
# -----------------------------------------------------------------------------

#' 모든 그림이 같은 모양을 갖도록 하는 기본 테마
theme_pipeline <- function(base_size = 12) {
  theme_bw(base_size = base_size) +
    theme(
      plot.title = element_text(face = "bold"),
      plot.subtitle = element_text(colour = "grey30"),
      legend.position = "right",
      panel.grid.minor = element_blank(),
      strip.background = element_rect(fill = "grey95")
    )
}

#' 그룹 색: control = 파랑 계열, case = 주황 계열 (색약자도 구분 가능한 조합)
group_colors <- function(cfg) {
  setNames(c("#0072B2", "#D55E00"),
           c(cfg$comparison$control, cfg$comparison$case))
}

#' DEG 방향 색: 증가 = 빨강, 감소 = 파랑, 유의하지 않음 = 회색
direction_colors <- c(Up = "#C0392B", Down = "#2471A3", NS = "grey75")

save_plot <- function(plot, path, width = 7, height = 5.5) {
  ggsave(path, plot = plot, width = width, height = height, dpi = 150)
  log_step("그림 저장: ", path)
  invisible(path)
}

# -----------------------------------------------------------------------------
# DEG 판정
# -----------------------------------------------------------------------------

#' 설정 기준으로 각 유전자를 Up / Down / NS(유의하지 않음) 로 나눈다.
classify_direction <- function(logfc, pvalue, cfg) {
  sig <- !is.na(pvalue) & pvalue < cfg$deg$p_cutoff &
    abs(logfc) >= cfg$deg$logfc_cutoff
  ifelse(sig & logfc > 0, "Up", ifelse(sig & logfc < 0, "Down", "NS"))
}

#' 설정에 적힌 DEG 기준을 한 줄로 설명한다. 그림 부제목 등에 쓴다.
deg_rule_text <- function(cfg) {
  sprintf("%s < %s, |log2FC| >= %s",
          cfg$deg$p_column, cfg$deg$p_cutoff, cfg$deg$logfc_cutoff)
}
