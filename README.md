# Antibody Sequence Analysis and Clustering Tool

Multi-FASTA 형식의 항체 DNA 서열을 입력하면 DNA 번역, 항체 가변영역 추출, IMGT 기반 CDR annotation 및 서열 유사도 분석과 군집화를 자동으로 수행하는 프로그램임. 여러 항체 서열을 효율적으로 비교하고 각 군집의 대표 서열을 확인할 수 있도록 개발함.

## 실행 방법

1. GitHub 저장소를 Clone하거나 ZIP 파일로 다운로드함.
2. 프로젝트 폴더에서 터미널(PowerShell 또는 명령 프롬프트)을 실행함.
3. 다음 명령어로 필요한 패키지를 설치함.
   ```
   python -m pip install -r requirements.txt
   ```
4. 다음 명령어로 프로그램을 실행함.
   ```
   python -m streamlit run app.py
   ```
5. 터미널에 표시되는 주소를 웹 브라우저에서 열어 프로그램을 사용함.
6. Multi-FASTA 파일을 업로드하고 항체 서열의 시작 및 종료 기준 motif를 입력한 후 분석을 실행함.

## 필요한 것

- Python 실행 환경
- `requirements.txt`에 명시된 필수 Python 패키지
- Multi-FASTA 형식의 항체 DNA 서열 파일

## 시험해 보기

`examples/` 폴더에 포함된 합성 FASTA 파일을 이용하여 프로그램을 실행할 수 있음.

| 입력 파일 | 기대 결과 |
| --- | --- |
| `synthetic_VHH_20_full_reads.fasta` | DNA 번역, 항체 서열 추출 및 유사도 분석 결과 생성 |
| `synthetic_scFv_test.fasta` | 합성 scFv 서열의 번역 및 항체 영역 추출 |
| `synthetic_edge_cases.fasta` | 다양한 예외 상황에 대한 서열 처리 결과 확인 |

분석 후 다음 파일을 다운로드할 수 있음.

- `translated_all.fasta`: 선택된 reading frame의 전체 번역 서열
- `antibody_only.fasta`: 입력한 경계 기준에 따라 추출한 항체 서열
- `antibody_analysis.xlsx`: 항체 서열 및 annotation 결과를 정리한 Excel 파일
- `clustering_results.zip`: Pairwise sequence identity, 군집 배정, Medoid 대표 서열 및 시각화 결과

※ 실제 사용 시 시작 및 종료 motif는 입력하는 FASTA 데이터의 서열 구조에 맞게 지정해야 함.

## 수업 키워드

- **Dispersion:** 전문적인 항체 서열 분석 기능을 개별 연구자의 컴퓨터 환경에서 활용할 수 있도록 구현하여 분석 도구에 대한 접근성을 확대함.
- **Democratization:** 복잡한 생물정보학 분석 과정을 웹 기반 인터페이스로 제공하여 전문적인 프로그래밍 지식이 없는 연구자도 항체 서열 분석을 수행할 수 있도록 함.
- **Automation:** DNA 번역, 항체 가변영역 추출, CDR annotation, 서열 유사도 계산 및 Clustering까지의 분석 과정을 자동화하여 반복적인 수작업을 줄임.

---

작성자: 2026010170 김서혜
