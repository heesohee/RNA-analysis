#!/usr/bin/env bash
# =============================================================================
# run_pipeline.sh : count matrix -> DEG -> 기능 분석 -> 그림 을 한 번에 실행
#
# 사용법 (저장소 최상위 폴더에서):
#   bash workflow/run_pipeline.sh                      # config/params.yaml 사용
#   bash workflow/run_pipeline.sh my_config.yaml       # 다른 설정 파일 사용
#   bash workflow/run_pipeline.sh config/params.yaml 3 # 3단계부터 다시 실행
# =============================================================================
set -euo pipefail

# 한글 메시지가 깨지지 않도록 UTF-8 사용
export LANG="${LANG:-en_US.UTF-8}"
export LC_ALL="${LC_ALL:-en_US.UTF-8}"

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
CONFIG="${1:-config/params.yaml}"
START="${2:-1}"
cd "$ROOT"

STEPS=(
  "01_prepare_counts"   # count 표 정리, 유전자 이름 통일, 데이터셋 병합
  "02_normalize_batch"  # 저발현 유전자 제거, 정규화, 배치 보정, PCA
  "03_deg"              # edgeR 로 차등발현유전자 찾기
  "04_enrichment"       # ORA + GSEA 기능 분석
  "05_visualization"    # volcano / heatmap / boxplot
)

for i in "${!STEPS[@]}"; do
  n=$((i + 1))
  [[ $n -lt $START ]] && continue
  echo
  echo ">>> [$n/${#STEPS[@]}] ${STEPS[$i]}"
  Rscript "workflow/R/${STEPS[$i]}.R" "$CONFIG"
done

echo
echo "완료! 결과는 설정 파일의 output_dir(기본: results/) 에 있습니다."
