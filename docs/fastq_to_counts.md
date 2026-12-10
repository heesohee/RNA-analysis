# FASTQ 전처리 가이드: 원시 서열 → count 표

> R 파이프라인의 입력(count 표)을 sequencing 원시 파일(FASTQ)에서 직접 만드는 방법입니다.
> 공개 데이터처럼 count 표가 이미 있다면 이 단계는 건너뛰어도 됩니다.

## 전체 흐름

```mermaid
flowchart LR
    R["참조 유전체<br/>genome.fa + genes.gtf"] -->|build_index.sh<br/>한 번만| I["인덱스"]
    F["샘플별 FASTQ<br/>R1 + R2"] -->|align_and_quantify.sh<br/>샘플마다| Q["샘플별<br/>genes.results"]
    I --> Q
    Q -->|merge_rsem_counts.R| C["count 표<br/>(유전자 x 샘플)"]
    C --> P["R 파이프라인<br/>run_pipeline.sh"]
```

| 단계 | 하는 일 | 도구 | 비유 |
|---|---|---|---|
| 인덱스 | 유전체를 빠르게 검색할 수 있게 색인을 만듦 | RSEM + STAR | 책 뒤의 "찾아보기" 만들기 |
| 정렬 | 각 read 가 유전체의 어디에서 왔는지 찾음 | STAR (2-pass) | 퍼즐 조각을 완성 그림에 맞춰 보기 |
| 정량 | 유전자마다 read 가 몇 개인지 셈 | RSEM | 영역별로 붙은 조각 수 세기 |
| 병합 | 샘플별 결과를 하나의 표로 합침 | R | |

**2-pass 정렬이란?** RNA 는 DNA 에서 엑손(필요한 부분)만 이어 붙인 것이라 read 가 두 엑손에 걸쳐 있을 수 있습니다.
1차 정렬에서 새로 발견한 연결 부위(splice junction)를 2차 정렬에 반영하면 이런 read 를 더 정확히 맞출 수 있습니다.
STAR 의 `--twopassMode Basic` 옵션으로 수행합니다.

## 준비물

| 항목 | 예시 | 비고 |
|---|---|---|
| 참조 유전체 | `GRCh38.primary_assembly.genome.fa.gz` | [GENCODE](https://www.gencodegenes.org/human/) |
| 유전자 주석 | `gencode.v47.annotation.gtf.gz` | 유전체와 같은 버전 사용 |
| FASTQ | `SAMPLE_R1.fastq.gz`, `SAMPLE_R2.fastq.gz` | paired-end |
| 도구 | STAR, RSEM | `conda env create -f environment-fastq.yml` |
| 메모리 | 32GB 이상 | 사람 유전체 인덱스 기준 |

## 실행

```bash
conda activate rnaseq-fastq
cd workflow/fastq_to_counts

# 1) 인덱스 생성 (한 번만, 1~2시간)
bash build_index.sh GRCh38.genome.fa.gz gencode.v47.annotation.gtf.gz reference/ 8

# 2) 샘플마다 정렬 + 정량
bash align_and_quantify.sh SAMPLE01 SAMPLE01_R1.fastq.gz SAMPLE01_R2.fastq.gz reference/ star_rsem/ 8

#    여러 샘플은 samples.tsv (샘플이름<TAB>R1<TAB>R2) 로 반복
while IFS=$'\t' read -r name r1 r2; do
  bash align_and_quantify.sh "$name" "$r1" "$r2" reference/ star_rsem/ 8
done < samples.tsv

# 3) count 표로 합치기
Rscript merge_rsem_counts.R star_rsem/ ../../data/MY_STUDY/counts.tsv
```

그다음 `data/MY_STUDY/metadata.tsv` (샘플 이름, 그룹) 를 만들고 `config/params.yaml` 의 `datasets` 에 추가하면 됩니다.
count 표의 유전자 ID 는 Ensembl(`ENSG...`) 형식이지만, R 파이프라인 1단계가 자동으로 유전자 이름으로 바꿉니다.

## 결과 확인

정렬이 잘 됐는지는 `star_rsem/<샘플>/<샘플>.Log.final.out` 의 **Uniquely mapped reads %** 로 확인합니다.
사람 RNA-seq 에서는 보통 70~90% 이면 양호합니다.
