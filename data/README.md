# 예제 데이터

## GSE111016 (Singapore Sarcopenia Study)

| 파일 | 내용 | 형식 |
|---|---|---|
| `GSE111016/counts.tsv` | 유전자 36,678 개 x 샘플 40 개의 read 수 | 탭 구분. 첫 열 = 유전자 이름 |
| `GSE111016/metadata.tsv` | 샘플별 그룹 | 탭 구분. `OS` = 근감소증 고령자, `OH` = 건강한 고령자 |

- 출처: [GEO GSE111016](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE111016) 의 `allSamplesCounts_htseqcov1_sss_forGEO.csv` 와 series matrix 를 정리
- 원 논문: Migliavacca E. *et al.*, *Nat Commun* 10, 5808 (2019). [doi:10.1038/s41467-019-13694-1](https://doi.org/10.1038/s41467-019-13694-1)

## 내 데이터 추가하기

같은 형식으로 `data/<데이터셋 이름>/counts.tsv`, `metadata.tsv` 를 만들고 `config/params.yaml` 의 `datasets` 에 추가하세요.
유전자 ID 는 유전자 이름(TP53)과 Ensembl(ENSG00000141510) 모두 됩니다.
