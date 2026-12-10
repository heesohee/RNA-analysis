#!/usr/bin/env bash
# =============================================================================
# align_and_quantify.sh : FASTQ -> 유전자별 read 수 (샘플 1개)
# -----------------------------------------------------------------------------
# 무엇을 하나?
#   1) 정렬(alignment) : STAR 로 각 read 가 유전체의 어디에서 왔는지 찾는다.
#      --twopassMode Basic : 1차 정렬에서 새로 발견한 splice junction(엑손 연결 부위)을
#      2차 정렬에 다시 반영해 정확도를 높인다 (2-pass 정렬).
#   2) 정량(quantification) : RSEM 으로 유전자마다 read 가 몇 개인지 센다.
#
# 사용법:
#   bash align_and_quantify.sh <샘플이름> <R1.fastq.gz> <R2.fastq.gz> <인덱스_폴더> <출력_폴더> [스레드, 기본 4]
#
#   <인덱스_폴더> 는 build_index.sh 의 출력 폴더
#
# 결과:
#   <출력_폴더>/<샘플이름>/<샘플이름>.genes.results    유전자별 read 수 (expected_count 열)
#   <출력_폴더>/<샘플이름>/<샘플이름>.Log.final.out   정렬 통계 (정렬 성공률 등)
#
# 여러 샘플 실행 예 (samples.tsv: 샘플이름<TAB>R1<TAB>R2):
#   while IFS=$'\t' read -r name r1 r2; do
#     bash align_and_quantify.sh "$name" "$r1" "$r2" reference/ star_rsem/ 8
#   done < samples.tsv
# =============================================================================
set -euo pipefail

if [[ $# -lt 5 ]]; then
  sed -n '2,27p' "$0"; exit 1
fi

NAME=$1
R1=$2
R2=$3
INDEX_DIR=$4
OUT_ROOT=$5
THREADS=${6:-4}

for f in "$R1" "$R2"; do
  [[ -f "$f" ]] || { echo "파일이 없습니다: $f" >&2; exit 1; }
done
[[ -f "$INDEX_DIR/RSEM_index.grp" ]] || {
  echo "RSEM 인덱스가 없습니다: $INDEX_DIR/RSEM_index.* (build_index.sh 를 먼저 실행하세요)" >&2; exit 1; }

OUT_DIR="$OUT_ROOT/$NAME"
mkdir -p "$OUT_DIR"

# 압축된 FASTQ 는 풀지 않고 바로 읽는다 (디스크 절약)
READ_CMD=()
[[ "$R1" == *.gz ]] && READ_CMD=(--readFilesCommand "gunzip -c")

# 1) STAR 2-pass 정렬 -------------------------------------------------------
echo "[$NAME] STAR 정렬 (2-pass)"
STAR \
  --runThreadN "$THREADS" \
  --genomeDir "$INDEX_DIR" \
  --readFilesIn "$R1" "$R2" \
  ${READ_CMD[@]+"${READ_CMD[@]}"} \
  --twopassMode Basic \
  --outSAMtype BAM Unsorted \
  --quantMode TranscriptomeSAM \
  --outFileNamePrefix "$OUT_DIR/$NAME."

# 2) RSEM 정량 --------------------------------------------------------------
echo "[$NAME] RSEM 정량"
rsem-calculate-expression \
  --alignments \
  --paired-end \
  --no-bam-output \
  -p "$THREADS" \
  "$OUT_DIR/$NAME.Aligned.toTranscriptome.out.bam" \
  "$INDEX_DIR/RSEM_index" \
  "$OUT_DIR/$NAME"

# 정량이 끝나면 큰 중간 파일(BAM)은 지운다
rm -f "$OUT_DIR/$NAME.Aligned.toTranscriptome.out.bam"

echo "[$NAME] 완료: $OUT_DIR/$NAME.genes.results"
grep "Uniquely mapped reads %" "$OUT_DIR/$NAME.Log.final.out" || true
