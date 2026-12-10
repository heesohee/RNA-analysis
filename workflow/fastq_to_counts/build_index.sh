#!/usr/bin/env bash
# =============================================================================
# build_index.sh : 참조 유전체 인덱스 만들기 (분석 전 한 번만 실행)
# -----------------------------------------------------------------------------
# 무엇을 하나?
#   sequencing 기계가 읽은 짧은 조각(read)이 사람 유전체의 어디에서 왔는지 찾으려면
#   유전체를 빠르게 검색할 수 있는 "색인(index)" 이 필요하다. 책 뒤의 찾아보기와 같다.
#   RSEM 의 --star 옵션으로 STAR 정렬용 인덱스와 RSEM 정량용 참조를 한 번에 만든다.
#
# 필요한 파일 (GENCODE 등에서 내려받기):
#   genome.fa   : 사람 유전체 서열 (예: GRCh38 primary assembly)
#   genes.gtf   : 유전자 위치 정보 (예: gencode.v47.annotation.gtf)
#
# 사용법:
#   bash build_index.sh <genome.fa> <genes.gtf> <출력_폴더> [스레드 수, 기본 8]
#
# 결과:
#   <출력_폴더>/RSEM_index.*   (STAR 인덱스 파일 + RSEM 참조 파일)
#   메모리가 32GB 이상 필요하다.
# =============================================================================
set -euo pipefail

if [[ $# -lt 3 ]]; then
  sed -n '2,22p' "$0"; exit 1
fi

GENOME_FA=$1
GTF=$2
OUT_DIR=$3
THREADS=${4:-8}

for f in "$GENOME_FA" "$GTF"; do
  [[ -f "$f" ]] || { echo "파일이 없습니다: $f" >&2; exit 1; }
done
mkdir -p "$OUT_DIR"

# .gz 로 압축된 참조 파일은 풀어서 사용한다.
unzip_if_needed() {
  local f=$1
  if [[ "$f" == *.gz ]]; then
    local out="$OUT_DIR/$(basename "${f%.gz}")"
    [[ -f "$out" ]] || gunzip -c "$f" > "$out"
    echo "$out"
  else
    echo "$f"
  fi
}
GENOME_FA=$(unzip_if_needed "$GENOME_FA")
GTF=$(unzip_if_needed "$GTF")

echo "[index] RSEM + STAR 인덱스 생성: $OUT_DIR/RSEM_index"
rsem-prepare-reference \
  --gtf "$GTF" \
  --star \
  --star-sjdboverhang 100 \
  -p "$THREADS" \
  "$GENOME_FA" \
  "$OUT_DIR/RSEM_index"

echo "[index] 완료"
