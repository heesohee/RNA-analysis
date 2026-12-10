# 학습·탐색 노트북 (Python)

> R 파이프라인(`workflow/`)을 만들기 전에 Python 으로 데이터를 탐색하고 분석 방법을 비교했던 기록입니다.
> 파이프라인이 "정리된 결과물" 이라면, 이 노트북들은 **어떤 시행착오를 거쳐 그 방법에 도달했는지** 보여 줍니다.

GitHub 에서 노트북을 열면 코드와 실행 결과(표, 그림)를 그대로 볼 수 있습니다.

## 노트북 목록

| 단계 | 노트북 | 내용 |
|---|---|---|
| 데이터 이해 | [`GSE111016.ipynb`](GSE111016.ipynb) | GSE111016 원본 파일 구조 확인 |
| | [`GSE167186.ipynb`](GSE167186.ipynb) | GSE167186 전체 분석 흐름 (DEG → PCA → Heatmap → Volcano → GSEA) |
| 1. 단일 데이터셋 | [`1-1_EDA.ipynb`](1-1_EDA.ipynb) | 두 데이터셋의 임상 정보(그룹, 나이, 보행 속도, 근력 등) 탐색 |
| | [`1-2_DEG_GSE167186.ipynb`](1-2_DEG_GSE167186.ipynb) | GSE167186: 메타데이터 정리, 저발현 필터링, pyDESeq2 DEG |
| | [`1-3_DEG_GSE111016.ipynb`](1-3_DEG_GSE111016.ipynb) | GSE111016: Ensembl → 유전자 이름 변환 방법 비교(보충 자료, BioMart 등), pyDESeq2 DEG |
| 2. 통합 분석 | [`2-1_EDA.ipynb`](2-1_EDA.ipynb) | 두 데이터셋을 함께 놓고 탐색 |
| | [`2-2_DEG_Combined.ipynb`](2-2_DEG_Combined.ipynb) | 두 데이터셋 병합 후 DEG (배치 보정 전후 비교) |
| | [`2-3_Batchcorrection.ipynb`](2-3_Batchcorrection.ipynb) | 정규화(CPM)와 배치 보정 방법 실험 |
| | [`2-2_Visualization.ipynb`](2-2_Visualization.ipynb) | Heatmap, Volcano, Boxplot, Violin plot |
| | [`2-4_Visualization.ipynb`](2-4_Visualization.ipynb) | 이상 패턴 샘플 점검, 데이터셋 간 공통 DEG (Venn diagram) |
| | [`2-5_Visualization2.ipynb`](2-5_Visualization2.ipynb) | 추가 비교 그룹 시각화 |
| 3. 종합 | [`3-1_All.ipynb`](3-1_All.ipynb) | PCA → 병합 DEG → 시각화 전체 흐름 |

## 노트북에서 얻어 파이프라인에 반영한 것

| 노트북에서 겪은 문제 | 파이프라인의 해결 |
|---|---|
| ID 변환을 온라인 BioMart 에 의존 (1-3) | 로컬 `org.Hs.eg.db` 사용 → 인터넷 없는 서버에서도 동작 |
| 여러 Ensembl ID 가 같은 유전자 이름으로 바뀜 (1-3) | 같은 이름은 합산 (`01_prepare_counts.R`) |
| 데이터셋마다 그룹 이름이 다름 (`OS` vs `Sarcopenia`) | `config/params.yaml` 의 `group_map` 으로 통일 |
| 배치 보정된 CPM 값을 DEG 도구 입력으로 쓴 시도 (2-2). DEG 도구는 원래 count 를 가정함 | 보정값은 그림에만 쓰고, DEG 는 원래 count 에 `~ batch + group` 모델로 |
| 특정 샘플이 비슷한 이상 패턴을 보임 (2-4) | 결과 보고서에서 샘플 단위로 점검하고 민감도 분석 |
| 파일 경로·기준값이 노트북마다 하드코딩 | 설정 파일 하나로 관리 |

## 실행하려면

노트북은 분석 당시의 중간 파일(`../data/...`)을 읽도록 되어 있어, 저장소만으로는 일부 셀이 실행되지 않습니다.
원본 데이터는 GEO 에서 받을 수 있습니다: [GSE111016](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE111016), [GSE167186](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE167186)

```bash
pip install pandas numpy matplotlib seaborn scanpy pydeseq2 gseapy matplotlib-venn
```

**재현 가능한 분석은 R 파이프라인(`bash workflow/run_pipeline.sh`)을 사용하세요.**
