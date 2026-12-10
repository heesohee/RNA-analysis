# RNA-seq 분석 파이프라인: 근감소증 환자의 근육에서는 무엇이 달라질까?

> 공개 RNA-seq 데이터(GEO **GSE111016**)로 **근감소증(sarcopenia) 환자**와 **같은 나이대의 건강한 사람**의
> 근육 유전자 발현을 비교하는 재현 가능한 분석 파이프라인입니다.
> 원시 데이터(FASTQ) 처리부터 통계 분석, 기능 해석, 시각화까지 한 번의 명령으로 실행됩니다.

```bash
bash workflow/run_pipeline.sh   # 약 1분, 결과는 results/ 폴더에
```

**📖 웹사이트로 보기: [Bioinfo Courses › RNA-seq 분석](https://heesohee.github.io/bioinfo-courses/rna/01-sarcopenia/)**
입문 가이드, 결과 보고서(인터랙티브 표·그래프), 파이프라인 설명을 한곳에 정리했습니다.

---

## 처음 보는 분을 위한 3줄 설명

1. **유전자 발현이란?** 우리 몸의 세포는 같은 DNA를 갖고 있지만, 상황에 따라 어떤 유전자를 얼마나 "켜는지"가 다릅니다.
   RNA-seq은 조직 속 RNA를 읽어서 **유전자마다 얼마나 켜져 있는지 숫자로 세는** 실험입니다.
2. **이 프로젝트의 질문**: 근감소증(나이가 들며 근육량과 근력이 병적으로 줄어드는 질환)이 있는 사람의 근육에서는
   건강한 고령자에 비해 **어떤 유전자, 어떤 기능이 늘거나 줄어 있을까?**
3. **방법**: 40명(환자 20, 대조군 20)의 근육 데이터를 정리하고 → 공정하게 비교할 수 있도록 보정하고 →
   유전자 1만 7천여 개를 하나씩 통계 검정한 뒤 → 결과를 생물학적 기능 단위로 묶어 해석합니다.

용어가 낯설다면 **[RNA-seq 입문 가이드](https://heesohee.github.io/bioinfo-courses/rna/01-sarcopenia/basics.html)** 를 먼저 읽어 보세요.

---

## 핵심 결과

![GSEA 결과](site/images/gsea_hallmark_nes.png)

| 발견 | 의미 |
|---|---|
| **에너지 생산(산화적 인산화, OXPHOS) 유전자 묶음이 뚜렷하게 감소** (NES −3.46, 조정 p ≈ 10⁻⁶⁵) | 근육 세포의 "발전소"인 미토콘드리아 기능이 떨어져 있음. 원 논문([Migliavacca et al., 2019, *Nat Commun*](https://doi.org/10.1038/s41467-019-13694-1))의 핵심 결론과 일치 |
| 지방산 대사, 퍼옥시좀, mTORC1 신호도 함께 감소 | 에너지 대사 전반의 저하 |
| 개별 유전자 기준(FDR < 0.05)으로는 유의한 유전자가 **0개** | 변화가 "유전자 하나하나는 작지만 같은 기능의 유전자들이 함께" 일어남 → 묶음 단위 분석(GSEA)이 필요한 이유 |
| 느슨한 기준으로 찾은 증가 유전자는 피부(KRT10, DSP)·지방(LEP, PLIN1) 유전자가 소수 샘플에 몰려 있음 | 생검 시 주변 조직이 섞였을 가능성. **결과를 그대로 믿지 않고 의심해 보는 과정**도 분석의 일부 |

자세한 해석과 그림 읽는 법은 **[분석 결과 보고서](https://heesohee.github.io/bioinfo-courses/rna/01-sarcopenia/report.html)** 에 정리했습니다.

---

## 분석 흐름

```mermaid
flowchart LR
    A["FASTQ<br/>(기계가 읽은 서열)"] -->|"STAR 정렬<br/>RSEM 정량"| B["Count 표<br/>(유전자 x 샘플)"]
    B --> C["① 데이터 정리<br/>ID 통일·병합"]
    C --> D["② 정규화<br/>배치 보정·PCA"]
    D --> E["③ DEG 분석<br/>edgeR"]
    E --> F["④ 기능 분석<br/>ORA·GSEA"]
    E --> G["⑤ 시각화<br/>Volcano·Heatmap"]
```

| 단계 | 스크립트 | 한 줄 설명 | 대표 결과 |
|---|---|---|---|
| 0. 전처리 | [`fastq_to_counts/`](workflow/fastq_to_counts/) | 원시 서열을 유전체에 맞춰 보고 유전자별 개수를 센다 | count 표 |
| ① 정리 | [`01_prepare_counts.R`](workflow/R/01_prepare_counts.R) | 유전자 이름 통일, 그룹 이름 통일, 여러 데이터셋 병합 | `counts.tsv` |
| ② 정규화 | [`02_normalize_batch.R`](workflow/R/02_normalize_batch.R) | 샘플별 총량 차이 보정, 저발현 유전자 제거, 데이터셋 차이 보정 | [PCA](site/images/pca.png) |
| ③ DEG | [`03_deg.R`](workflow/R/03_deg.R) | 두 그룹 간 발현이 다른 유전자를 통계적으로 찾음 | `deg_all.tsv` |
| ④ 기능 분석 | [`04_enrichment.R`](workflow/R/04_enrichment.R) | 유전자 목록을 GO·KEGG·Reactome·Hallmark 기능으로 해석 | [GSEA](site/images/gsea_hallmark_nes.png) |
| ⑤ 시각화 | [`05_visualization.R`](workflow/R/05_visualization.R) | 결과를 volcano plot, heatmap, boxplot 으로 표현 | [Volcano](site/images/volcano.png) |

모든 스크립트 맨 위에 **"무엇을 하나?"** 설명을 쉬운 말로 적어 두었습니다.

---

## 빠른 시작

### 1. 환경 준비

```bash
conda env create -f environment.yml
conda activate rnaseq-analysis
```

### 2. 실행

```bash
bash workflow/run_pipeline.sh                       # 전체 실행
bash workflow/run_pipeline.sh config/params.yaml 3  # 3단계(DEG)부터 다시 실행
```

### 3. 결과 확인

```
results/
├── 01_prepare/        정리된 count 표, 샘플 정보
├── 02_normalize/      정규화된 발현값, QC 그림, PCA
├── 03_deg/            DEG 결과 표 (전체 / 유의한 유전자 / 요약)
├── 04_enrichment/     ORA·GSEA 결과 표와 그림, 엑셀 요약
└── 05_visualization/  volcano, heatmap, boxplot
```

### 내 데이터로 분석하기

코드를 고칠 필요 없이 [`config/params.yaml`](config/params.yaml) 만 바꾸면 됩니다.

- `datasets` : count 표와 샘플 정보 파일 경로 (여러 개를 적으면 자동으로 병합 + 배치 보정)
- `comparison` : 비교할 두 그룹 (예: 환자 vs 정상)
- `deg` : 유의성 기준 (FDR/PValue, logFC)

FASTQ 부터 시작한다면 [FASTQ 전처리 가이드](https://heesohee.github.io/bioinfo-courses/rna/01-sarcopenia/fastq.html) 를 참고하세요.

---

## 폴더 구조

```
RNA-analysis/
├── README.md
├── environment.yml           분석 환경 (conda)
├── environment-fastq.yml     FASTQ 전처리 환경 (STAR, RSEM)
├── config/params.yaml        분석 설정: 데이터 경로, 비교 그룹, 기준값
├── data/GSE111016/           예제 데이터 (count 표 + 샘플 정보)
├── workflow/
│   ├── run_pipeline.sh       전체 실행
│   ├── R/                    ①~⑤ 단계 스크립트 + 공통 함수(utils.R)
│   └── fastq_to_counts/      STAR + RSEM 전처리 스크립트
├── site/                     웹사이트 페이지 (Quarto): 입문 가이드, 결과 보고서, 파이프라인·FASTQ·폐쇄망 배포 설명
│   ├── images/               README 와 웹사이트용 그림
│   └── _freeze/              계산이 끝난 페이지 결과 (R 없이 사이트를 만들 때 사용)
└── notebooks/                Python(pyDESeq2)으로 진행했던 학습·탐색 노트북
```

---

## 사용 기술

| 분야 | 도구 |
|---|---|
| 전처리 | STAR (2-pass 정렬), RSEM (정량) |
| 통계 | edgeR (TMM 정규화, quasi-likelihood F-test), limma (배치 보정) |
| 기능 분석 | clusterProfiler, ReactomePA, msigdbr, fgsea |
| 시각화·보고서 | ggplot2, ggrepel, pheatmap, enrichplot, Quarto |
| 탐색 | Python, pandas, pyDESeq2, seaborn (notebooks/) |
| 환경 | conda, conda-pack (폐쇄망 배포) |

## 설계에서 신경 쓴 점

- **설정과 코드 분리**: 데이터 경로·기준값은 모두 `config/params.yaml` 에. 같은 코드로 다른 데이터셋을 분석할 수 있습니다.
- **통계적으로 올바른 배치 처리**: 배치 보정된 값은 그림에만 쓰고, DEG 검정은 원래 count 에 `~ batch + group` 모델로 수행합니다.
- **인터넷 없이도 동작**: 유전자 ID 변환은 온라인 BioMart 대신 로컬 `org.Hs.eg.db` 를 씁니다. KEGG 처럼 온라인이 필요한 DB는 실패해도 기록만 남기고 계속 진행합니다.
- **재현성**: 시드 고정, 단계별 중간 결과 저장, 어느 단계부터든 다시 실행 가능.
- **보고서 자동 갱신**: 웹사이트 보고서의 숫자·표는 `results/` 에서 직접 읽어 만들기 때문에, 분석을 다시 돌리면 보고서도 따라 바뀝니다.

### 웹사이트 다시 만들기

```bash
bash workflow/run_pipeline.sh   # results/ 생성
quarto render site              # site/_site/ 에 HTML 생성
```

## 데이터 출처

- **GSE111016** — Singapore Sarcopenia Study. 중국계 고령 남성 40명의 허벅지 근육(외측광근, vastus lateralis) 생검 RNA-seq
  (근감소증 20, 대조군 20). [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE111016)
- Migliavacca E. *et al.* Mitochondrial oxidative capacity and NAD⁺ biosynthesis are reduced in human sarcopenia across ethnicities.
  *Nat Commun* 10, 5808 (2019). [doi:10.1038/s41467-019-13694-1](https://doi.org/10.1038/s41467-019-13694-1)

## License

[MIT](LICENSE)
