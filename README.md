# Antibody Sequence Analysis and Clustering Tool

Multi-FASTA 형식의 항체 DNA 서열을 입력하면 DNA 번역, 항체 가변영역 추출, IMGT 기반 CDR annotation, 서열 유사도 분석 및 군집화를 자동으로 수행하는 프로그램임. 여러 항체 서열을 효율적으로 비교하고 각 군집의 대표 서열을 확인할 수 있도록 개발함.

## 실행 방법

1. GitHub 저장소를 Clone하거나 ZIP 파일로 다운로드함.
2. 프로젝트 폴더에서 터미널(PowerShell 또는 명령 프롬프트)을 실행함.
3. 다음 명령어로 필요한 패키지를 설치함.
   ```powershell
   python -m pip install -r requirements.txt
   ```
4. 다음 명령어로 프로그램을 실행함.
   ```powershell
   python -m streamlit run app.py
   ```
5. 터미널에 표시되는 주소를 웹 브라우저에서 열어 프로그램을 사용함.
6. Multi-FASTA DNA 파일을 업로드하고 번역된 아미노산 서열 기준 시작 및 종료 motif를 입력한 뒤 분석을 실행함.

## 필요한 것

- Python 실행 환경
- `requirements.txt`에 명시된 필수 Python 패키지
- Multi-FASTA 형식의 항체 DNA 서열 파일

## 시험해 보기(Examples)

프로젝트 루트에서 `examples/antibody_demo_40.fasta`를 업로드하여 통합 테스트를 실행할 수 있음.

- Input file: `examples/antibody_demo_40.fasta`
- Start motif: `PAMAMG`
- End motif: `TVSS`
- Clustering identity threshold: 90% (프로그램 기본값)

예시 파일은 총 40개 서열로 구성되어 있으며, 정상적인 서열 분석과 다양한 예외 상황을 확인할 수 있도록 설계됨. 아래 표는 실제 FASTA 레코드 ID와 90% 기준 분석에서 확인한 구성을 나타냄.

| Group | Number of sequences | Design purpose |
| --- | ---: | --- |
| Cluster A (VHH_lib_01 + SYN_VHH_A01–A04) | 5 | 군집 내 서열이 90% 이상 유사한 A 변이군 |
| Cluster B (VHH_lib_02 + SYN_VHH_B01–B04) | 5 | A와 구별되며 군집 내 서열이 90% 이상 유사한 B 변이군 |
| Cluster C (VHH_lib_03 + SYN_VHH_C01–C04) | 5 | 별도 군집을 이루는 유사 서열 변이군 |
| Other original VHH library records (VHH_lib_04–VHH_lib_25) | 22 | 기존 25개 라이브러리 중 A/B/C 대표 서열에 포함되지 않은 서열 |
| Extraction edge cases (SYN_EDGE_START_1MM, SYN_EDGE_END_MISSING, SYN_EDGE_REVERSE) | 3 | 시작 motif 1개 mismatch, 종료 motif 손상, reverse-complement 입력 처리 확인 |
| **Total** | **40** | **실제 파일의 모든 레코드** |

40개 레코드의 ID별 분석 결과, 실패 원인 및 군집 배정은 결과 화면과 다운로드 파일에서 확인할 수 있음. 실패 서열은 결과 화면의 실패 목록과 `antibody_analysis.xlsx`의 `Annotation_Status` 시트에서 `Extraction_failure_reason` 및 진단 정보를 확인함. IMGT annotation 실패 사유는 추출 실패 사유와 별도로 기록됨.

이 파일 하나로 다음 기능을 확인할 수 있음.

- 정상적인 항체 서열 추출
- DNA 서열 번역
- IMGT 기반 CDR annotation
- Pairwise sequence identity 분석
- 유사 서열 clustering
- Medoid representative selection
- 예외 서열 및 추출 실패 원인 확인

분석 결과 파일명은 `{result_type}_{input_filename}_{YYYYMMDD_HHMMSS}.{extension}` 형식임. 네 결과 파일은 동일한 실행 시각을 공유하며, 같은 FASTA를 여러 번 분석해도 각 실행의 파일을 구분할 수 있음.

예를 들어 `antibody_demo_40.fasta`를 2026년 12월 11일 14시 30분 25초에 분석하면 다음 파일명이 생성됨.

- `translated_all_antibody_demo_40_20261211_143025.fasta`: 선택된 reading frame의 전체 번역 서열
- `antibody_only_antibody_demo_40_20261211_143025.fasta`: 입력한 시작 및 종료 기준에 따라 추출한 항체 서열
- `antibody_analysis_antibody_demo_40_20261211_143025.xlsx`: 항체 서열 및 annotation 결과를 정리한 Excel 파일
- `clustering_results_antibody_demo_40_20261211_143025.zip`: 유사도 행렬, 군집 배정, Medoid 대표 서열 및 시각화 결과

전체 개발자 테스트 실행은 선택 사항이며, 프로젝트 루트에서 다음 명령어를 사용함.

```powershell
python -m pytest
```

## 수업 키워드

- **Dispersion:** 전문적인 항체 서열 분석 기능을 개별 연구자의 컴퓨터 환경에서 활용할 수 있도록 구현하여 분석 도구에 대한 접근성을 확대함.
- **Democratization:** 복잡한 생물정보학 분석 과정을 웹 기반 인터페이스로 제공하여 전문적인 프로그래밍 지식이 없는 연구자도 항체 서열 분석을 수행할 수 있도록 함.
- **Automation:** DNA 번역, 항체 가변영역 추출, CDR annotation, 서열 유사도 계산 및 Clustering까지의 분석 과정을 자동화하여 반복적인 수작업을 줄임.

---

작성자: 2026010170 김서혜
