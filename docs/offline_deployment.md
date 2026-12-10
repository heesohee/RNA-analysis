# 폐쇄망 서버에 분석 환경 옮기기 (conda-pack)

> 보안 때문에 인터넷이 차단된 분석 서버(병원, 공공기관 데이터 분석 환경 등)에서는
> `conda install` 이나 `BiocManager::install()` 로 패키지를 받을 수 없습니다.
> 인터넷이 되는 컴퓨터에서 환경을 통째로 만들어 압축한 뒤, 파일로 옮겨서 푸는 방법을 정리했습니다.

## 왜 필요한가요?

| 상황 | 문제 | 해결 |
|---|---|---|
| 원시 데이터 반출 불가 | 분석을 서버 안에서 해야 함 | 분석 도구를 서버로 가져감 |
| 인터넷 차단 | 패키지 설치 불가 | 설치가 끝난 환경을 압축 파일로 반입 |
| 경로가 다름 | conda 환경은 설치 경로가 파일에 박혀 있음 | `conda-unpack` 으로 경로 재설정 |

이 파이프라인은 이런 환경을 고려해 **유전자 ID 변환을 인터넷 없이** 하도록 만들었습니다(`org.Hs.eg.db`).
KEGG, WikiPathways 처럼 온라인 조회가 필요한 DB 는 실패해도 기록만 남기고 다음 단계로 진행합니다.

## 1. 인터넷이 되는 컴퓨터에서: 환경 만들고 압축하기

전처리(FASTQ)용과 분석(R)용 환경을 나누면 파일 크기를 줄일 수 있습니다.

```bash
# 분석 환경 생성
conda env create -f environment.yml          # 환경 이름: rnaseq-analysis
conda install -n base -c conda-forge conda-pack

# 압축 (약 1GB)
conda pack -n rnaseq-analysis -o rnaseq-analysis.tar.gz

# (FASTQ 부터 할 경우) 전처리 환경도 같은 방법으로
conda env create -f environment-fastq.yml
conda pack -n rnaseq-fastq -o rnaseq-fastq.tar.gz
```

함께 옮길 파일:

```
transfer/
├── rnaseq-analysis.tar.gz   분석 환경
├── rnaseq-fastq.tar.gz       (선택) FASTQ 전처리 환경
├── RNA-analysis/             이 저장소 (코드)
└── reference/                (FASTQ 부터 할 경우) 참조 유전체와 인덱스
```

## 2. 폐쇄망 서버에서: 압축 풀고 사용하기

```bash
# (1) conda 가 설치된 위치 확인
which conda                     # 예: ~/miniconda3/bin/conda

# (2) envs 폴더 아래에 풀기
mkdir -p ~/miniconda3/envs/rnaseq-analysis
tar -xzf rnaseq-analysis.tar.gz -C ~/miniconda3/envs/rnaseq-analysis

# (3) 경로 재설정 (한 번만)
~/miniconda3/envs/rnaseq-analysis/bin/conda-unpack

# (4) 활성화 후 확인
conda activate rnaseq-analysis
Rscript -e 'library(edgeR); library(clusterProfiler); sessionInfo()'
```

## 3. 실행

```bash
cd RNA-analysis
bash workflow/run_pipeline.sh
```

## 반출할 수 있는 결과

원시 데이터 대신 **집계된 결과만** 반출하는 경우가 많습니다. 이 파이프라인에서는 다음 파일이 해당됩니다.

| 반출 대상 | 파일 | 개인 단위 정보 |
|---|---|---|
| DEG 통계 | `results/03_deg/deg_all.tsv` | 없음 (유전자 단위 요약 통계) |
| 기능 분석 | `results/04_enrichment/enrichment_results.xlsx` | 없음 |
| 그림 | `results/**/*.png` | PCA·heatmap·boxplot 은 샘플 단위 점을 포함하므로 기관 규정 확인 필요 |

반출 규정은 기관마다 다르므로 반드시 담당자와 확인하세요.

## 문제 해결

| 증상 | 원인과 해결 |
|---|---|
| `conda-unpack: not found` | 압축을 푼 폴더 경로를 다시 확인 |
| R 실행 시 라이브러리 경로 오류 | `conda-unpack` 을 실행하지 않음 |
| 한글이 깨짐 | `export LANG=en_US.UTF-8` (run_pipeline.sh 가 자동 설정) |
| KEGG/WikiPathways 실패 | 인터넷 차단 때문이며 정상. `enrichment_status.tsv` 에 기록됨 |
