# 분석 결과 보고서: GSE111016 근감소증 근육 전사체

> 이 문서는 `bash workflow/run_pipeline.sh` 의 결과를 해석합니다.
> 용어가 낯설면 [RNA-seq 입문 가이드](rnaseq_basics.md) 의 용어집을 함께 보세요.

## 요약

| 질문 | 답 |
|---|---|
| 근감소증 근육에서 가장 크게 달라진 것은? | **미토콘드리아 에너지 생산(OXPHOS) 유전자 묶음 전체가 감소** |
| 그 결론은 얼마나 믿을 만한가? | GSEA 조정 p ≈ 10⁻⁶⁵. 의심스러운 샘플 4개를 빼고 다시 분석해도 유지됨. 원 논문과 일치 |
| 개별 유전자 수준에서는? | FDR < 0.05 를 만족하는 유전자 **0개**. 변화가 작고 넓게 퍼져 있음 |
| 주의할 점은? | 느슨한 기준의 "증가 유전자" 절반은 피부·지방 유전자이며, 일부 샘플에 생검 시 주변 조직이 섞였을 가능성 |

---

## 1. 데이터

| 항목 | 내용 |
|---|---|
| 데이터셋 | [GSE111016](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE111016) (Singapore Sarcopenia Study) |
| 샘플 | 중국계 고령 남성 40명의 허벅지 근육(외측광근) 생검. 근감소증 20 / 건강한 고령자 20 |
| 실험 | rRNA 제거 RNA-seq |
| 비교 | **Sarcopenia vs Healthy** (logFC > 0 이면 근감소증에서 높음) |

## 2. 품질 확인과 정규화

- 유전자 36,678 개 중 발현량이 충분한 **17,260 개**를 분석에 사용했습니다(`filterByExpr`).
- TMM 정규화 후 샘플 간 발현 분포가 고르게 맞춰졌습니다.

![발현값 분포](figures/qc_expression_density.png)

**PCA**: 두 그룹이 뚜렷하게 나뉘지 않습니다.
근감소증이 근육 전체의 발현 패턴을 크게 바꾸지는 않으며, 차이는 일부 기능에 한정될 것으로 예상할 수 있습니다.
데이터셋이 하나라 배치 보정은 하지 않았습니다.

![PCA](figures/pca.png)

## 3. 차등발현유전자 (DEG)

**모델**: edgeR quasi-likelihood F-test, `발현량 ~ group`

| 기준 | 증가 | 감소 |
|---|---:|---:|
| FDR < 0.05 (엄격) | 0 | 0 |
| p < 0.05 & \|log2FC\| ≥ 1 (탐색용, 기본 설정) | 39 | 7 |

가장 작은 FDR 도 0.095 로, 엄격한 기준을 통과하는 유전자는 없습니다.
p 값이 가장 작은 유전자들(CHCHD10, MRPL34, NDUFS8, PTGES2 …)은 **변화 폭은 작지만(log2FC −0.2 ~ −0.4) 대부분 미토콘드리아 단백질**입니다.
이 단서를 따라가는 것이 다음 단계(GSEA)입니다.

### Volcano plot 읽는 법

![Volcano plot](figures/volcano.png)

- 가로축: 변화 크기. 오른쪽 = 근감소증에서 증가, 왼쪽 = 감소
- 세로축: 확실한 정도. 위로 갈수록 우연일 가능성이 낮음
- 점선 바깥 위쪽의 빨강/파랑 점이 탐색용 기준의 DEG
- 가운데 위쪽의 회색 점들(변화는 작지만 확실한 유전자)에 미토콘드리아 유전자가 많음

### Heatmap 읽는 법과 주의할 점

![Heatmap](figures/heatmap_top_deg.png)

- 한 줄 = 유전자 하나, 한 칸 = 샘플 하나. 왼쪽 파란 띠 = 건강, 오른쪽 주황 띠 = 근감소증
- 빨강 = 그 유전자의 평균보다 높음, 파랑 = 낮음

**관찰**: "증가" 유전자의 빨간색이 그룹 전체가 아니라 **몇몇 샘플(세로 줄)에 집중**되어 있습니다.

| 유전자 묶음 | 대표 유전자 | 신호를 만드는 샘플 |
|---|---|---|
| 피부(각질세포) | KRT10, DSP, PERP, SPINK5, DSC3, PKP1 | 근감소증 샘플 3, 28, 31 |
| 지방세포 | LEP, PLIN1, CIDEA, CIDEC, SCD | 근감소증 샘플 11 |

증가 DEG 39개 중 **19개**가 피부·지방 유전자입니다.
ORA 에서도 증가 목록이 "Keratinization", "intermediate filament", "lipodystrophy" 같은 근육과 무관한 기능으로 나옵니다.

![Reactome ORA](figures/ora_Reactome_dotplot.png)

**해석**: 근육 생검 바늘이 지나가며 **피부나 지방 조직이 일부 섞였을 가능성**이 있습니다.
이 증가 신호는 근감소증의 생물학이라기보다 샘플 채취 과정의 영향일 수 있습니다.

### 상위 유전자의 실제 값

![Boxplot](figures/boxplot_top_genes.png)

KRT10 처럼 몇몇 샘플만 매우 높은 유전자는 평균 차이가 커 보여도 대부분 샘플에서는 차이가 없습니다.
그래서 숫자 표만 보지 말고 **샘플별 실제 값을 그림으로 확인하는 과정**이 필요합니다.

## 4. 기능 분석: 핵심 결과

### GSEA (MSigDB Hallmark)

![GSEA](figures/gsea_hallmark_nes.png)

| Gene set | NES | 조정 p | 의미 |
|---|---:|---:|---|
| OXIDATIVE_PHOSPHORYLATION | −3.46 | 1.0e−64 | 미토콘드리아 ATP 생산 감소 |
| FATTY_ACID_METABOLISM | −2.14 | 6.8e−08 | 지방산을 연료로 쓰는 대사 감소 |
| ADIPOGENESIS | −2.03 | 3.0e−08 | 실제로는 CHCHD10, COX8A, CYC1, ESRRA 등 미토콘드리아 유전자가 주도 |
| ALLOGRAFT_REJECTION | −2.02 | 5.5e−07 | 면역 반응 관련 유전자 감소 |
| PEROXISOME | −1.78 | 1.5e−03 | 지방산 산화 관련 소기관 기능 감소 |
| MTORC1_SIGNALING | −1.55 | 4.0e−03 | 단백질 합성·성장 신호 감소 |
| G2M_CHECKPOINT, E2F_TARGETS | +1.57, +1.50 | < 0.01 | 세포 분열 관련 유전자 증가 |

![OXPHOS running score](figures/gsea_top_pathway.png)

OXPHOS 유전자 198개의 순위가 **감소 쪽 끝에 빽빽하게** 몰려 있습니다.
하나하나의 변화는 작지만 에너지 생산에 관여하는 유전자 전체가 함께 줄었다는 뜻입니다.
GSEA 의 leading edge(감소를 주도한 유전자)에는 복합체 I(NDUFS8, NDUFB8), 복합체 III(CYC1, UQCRB), 복합체 IV(COX8A, COX10),
ATP 합성효소(ATP5MC3, ATP5MG) 등 **전자전달계 전 구간**의 유전자가 포함됩니다.

## 5. 결과가 믿을 만한지 확인하기 (민감도 분석)

피부·지방 신호를 만든 샘플 4개(3, 11, 28, 31)를 빼고 36개 샘플로 같은 분석을 다시 했습니다.

| 항목 | 40 샘플 | 36 샘플 (4개 제외) |
|---|---:|---:|
| 탐색용 DEG 증가 / 감소 | 39 / 7 | 10 / 6 |
| GSEA OXPHOS NES | −3.46 | −3.27 |
| GSEA OXPHOS 조정 p | 1.0e−64 | 4.5e−58 |

- **증가 DEG 는 39 → 10 개로 크게 줄었습니다** → 대부분 소수 샘플이 만든 신호였습니다.
- **OXPHOS 감소는 거의 그대로입니다** → 특정 샘플 때문이 아니라 그룹 전체의 특징입니다.

## 6. 결론

1. 근감소증 근육에서는 **미토콘드리아 에너지 생산 기능이 전반적으로 감소**해 있습니다.
   원 논문([Migliavacca *et al.*, 2019, *Nat Commun*](https://doi.org/10.1038/s41467-019-13694-1))이 보고한
   "산화적 인산화 저하, PGC-1α/ERRα 신호 감소" 와 일치하며, 이 파이프라인으로 독립적으로 재현했습니다.
2. 이 변화는 **개별 유전자 검정으로는 보이지 않고 유전자 묶음 분석(GSEA)으로 드러납니다.**
3. 느슨한 기준의 증가 유전자는 **조직 혼입에 민감**하므로 해석에 주의가 필요합니다.

## 7. 한계와 다음 단계

- 표본이 40명이고 한 코호트(중국계 남성)뿐이라 일반화에 한계가 있습니다.
  → 다른 코호트(예: GSE167186)를 `config/params.yaml` 에 추가하면 배치 보정과 함께 통합 분석할 수 있습니다.
- 조직 혼입 여부는 발현 데이터로 추정한 것입니다. 세포 구성 추정(deconvolution)으로 정량적으로 확인할 수 있습니다.
- 예제 `metadata.tsv` 에는 그룹 정보만 담았습니다. GEO 에는 나이도 있으므로, 공변량(나이 등)을 설정 파일에서 모델에 추가하는 기능이 다음 개선 과제입니다.

## 재현 방법

```bash
conda env create -f environment.yml && conda activate rnaseq-analysis
bash workflow/run_pipeline.sh
```

| 결과 | 파일 |
|---|---|
| DEG 전체 표 | `results/03_deg/deg_all.tsv` |
| GSEA 표 | `results/04_enrichment/gsea_hallmark.tsv` |
| 모든 기능 분석 결과 (엑셀) | `results/04_enrichment/enrichment_results.xlsx` |
