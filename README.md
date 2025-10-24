# LLM 기반 의학 문헌 및 특허 자동 분석 시스템

AI를 활용하여 대규모 의학 논문과 특허를 분석하고 신약 개발 인사이트를 자동으로 추출하는 통합 플랫폼입니다.

## 주요 기능

### 1. PDB 구조 및 리간드 상호작용 뷰어
- **PDB 구조 다운로드**: RCSB PDB 데이터베이스에서 구조 파일 자동 다운로드
- **리간드 탐지**: PDB 구조 내 저분자 리간드 자동 식별
- **결합 부위 분석**: 리간드 주변 5Å 이내의 단백질 잔기 탐지
- **상호작용 분석**: 수소 결합, 소수성 상호작용, π-π 스태킹
- **3D 시각화**: 3Dmol.js를 사용한 인터랙티브 3D 뷰어

### 2. 의학 문헌 분석 (NEW)
- **PubMed 통합**: 자동 논문 검색 및 메타데이터 수집
- **대규모 분석**: 수십~수백 개 논문 동시 분석
- **자동 요약**: 핵심 내용 및 발견사항 추출
- **트렌드 분석**: 연도별, 저널별 출판 트렌드 파악

### 3. 특허 분석 (NEW)
- **특허 검색**: USPTO, Google Patents 통합 검색
- **경쟁사 분석**: 주요 특허 보유자 및 출원 트렌드 분석
- **특허 맵핑**: 기술 분야별 특허 분포 시각화
- **FTO 분석**: Freedom-to-Operate 위험도 평가

### 4. AI 기반 인사이트 추출 (NEW)
- **약물 표적 식별**: LLM을 활용한 신약 타겟 자동 추출
- **작용 메커니즘 분석**: 약물-타겟 상호작용 분석
- **임상 인사이트**: 임상시험 정보, 효능 데이터, 안전성 신호 추출
- **바이오마커 발견**: 예측/예후/진단 바이오마커 식별

### 5. 전략적 의사결정 지원 (NEW)
- **경쟁 환경 분석**: 시장 집중도, 주요 플레이어 파악
- **화이트 스페이스 기회**: 연구는 활발하나 특허가 적은 영역 발견
- **파트너십 기회**: 잠재적 협력 기관/기업 제안
- **투자 우선순위**: 데이터 기반 투자 의사결정 지원

## 기술 스택

### Backend
- **Python 3.8+**
- **Flask**: 웹 프레임워크
- **BioPython**: PDB 파일 파싱 및 구조 분석
- **NumPy**: 수치 계산 및 거리 계산
- **OpenAI / Anthropic**: LLM API 통합
- **LangChain**: LLM 워크플로우 관리
- **ChromaDB / FAISS**: 벡터 데이터베이스
- **Sentence Transformers**: 텍스트 임베딩

### AI/ML
- **Large Language Models**: GPT-4, Claude 3, 또는 로컬 LLM (Ollama)
- **자연어 처리**: NLTK, spaCy
- **데이터 분석**: Pandas, NumPy

### 데이터 소스
- **PubMed/NCBI E-utilities**: 의학 문헌 검색
- **USPTO / Google Patents**: 특허 데이터
- **RCSB PDB**: 단백질 구조 데이터

### Frontend
- **HTML5/CSS3**: 반응형 UI 디자인
- **JavaScript (ES6+)**: 클라이언트 로직
- **3Dmol.js**: 3D 분자 시각화
- **Plotly.js**: 인터랙티브 차트 및 그래프
- **jQuery**: DOM 조작 및 AJAX 요청

## 설치 방법

### 1. 저장소 클론

```bash
git clone <repository-url>
cd SEIHWAN
```

### 2. 가상환경 생성 (권장)

```bash
python -m venv venv
source venv/bin/activate  # Linux/Mac
# 또는
venv\Scripts\activate     # Windows
```

### 3. 환경 변수 설정

LLM API를 사용하려면 환경 변수를 설정해야 합니다:

```bash
cp .env.example .env
```

`.env` 파일을 편집하여 API 키를 입력하세요:

```bash
# LLM API Keys
OPENAI_API_KEY=your_openai_api_key_here
ANTHROPIC_API_KEY=your_anthropic_api_key_here

# PubMed Configuration
PUBMED_EMAIL=your.email@example.com

# 기타 설정은 .env.example 참조
```

### 4. 의존성 설치

```bash
pip install -r requirements.txt
```

**참고**: 일부 패키지는 크기가 크므로 설치에 시간이 걸릴 수 있습니다.

## 실행 방법

### 개발 서버 실행

```bash
python app.py
```

서버가 시작되면 다음 페이지에 접속할 수 있습니다:

- **PDB 뷰어**: http://localhost:5000/
- **분석 대시보드**: http://localhost:5000/analysis
- **API 상태 확인**: http://localhost:5000/api/health

## 사용 방법

### A. PDB 구조 뷰어 사용법

1. **PDB ID 입력**:
   - 4자리 PDB ID를 입력 (예: 1ATP, 3HHR, 6LU7)
   - "구조 로드" 버튼 클릭 또는 Enter 키 입력

2. **구조 탐색**:
   - 마우스 드래그: 구조 회전
   - 마우스 스크롤: 확대/축소
   - 오른쪽 클릭+드래그: 구조 이동

3. **리간드 선택**:
   - 우측 패널의 리간드 목록에서 원하는 리간드 클릭
   - 자동으로 결합 부위 및 상호작용 정보 표시

### B. 문헌 및 특허 분석 사용법

1. **분석 대시보드 접속**:
   - http://localhost:5000/analysis 접속

2. **검색 쿼리 입력**:
   - 연구 분야 입력 (예: "EGFR inhibitor cancer", "COVID-19 therapeutics")
   - 분석할 논문 및 특허 개수 설정

3. **분석 실행**:
   - "Analyze" 버튼 클릭
   - 분석은 2-5분 정도 소요됩니다 (데이터 양에 따라 다름)

4. **결과 탐색**:
   - **Overview**: 전체 통계 및 트렌드
   - **Drug Targets**: 식별된 약물 표적
   - **Clinical Insights**: 임상 정보 및 바이오마커
   - **Competitive Analysis**: 경쟁 환경 분석
   - **Recommendations**: 전략적 권장사항
   - **Key Literature/Patents**: 주요 문헌 및 특허

5. **결과 내보내기**:
   - JSON 형식으로 데이터 다운로드
   - 텍스트 리포트 생성 및 다운로드

## 예제

### PDB 뷰어 예제

| PDB ID | 설명 |
|--------|------|
| 1ATP | ATP 합성효소와 ATP |
| 3HHR | HIV 프로테아제와 억제제 |
| 6LU7 | SARS-CoV-2 Main Protease와 억제제 |
| 1HSG | HIV 프로테아제와 인디나비르 |
| 3ERT | 에스트로겐 수용체와 랄록시펜 |

### 분석 시스템 예제 쿼리

| 쿼리 | 설명 |
|------|------|
| "EGFR inhibitor cancer" | EGFR 억제제 암 치료제 분석 |
| "COVID-19 therapeutics" | 코로나19 치료제 연구 동향 |
| "PD-1 checkpoint inhibitor" | 면역관문억제제 분석 |
| "PROTAC degrader" | 단백질 분해 유도제 기술 분석 |
| "CAR-T cell therapy" | CAR-T 세포 치료제 특허 분석 |
| "Alzheimer drug discovery" | 알츠하이머 신약 개발 동향 |

## API 엔드포인트

### 1. PDB 뷰어 API

#### POST /api/load_pdb

PDB 구조를 로드하고 리간드 상호작용을 분석합니다.

**요청:**
```json
{
  "pdb_id": "1ATP"
}
```

**응답:**
```json
{
  "pdb_content": "PDB 파일 내용...",
  "pdb_id": "1ATP",
  "ligands": [...]
}
```

### 2. 문헌 및 특허 분석 API

#### POST /api/analyze

포괄적인 문헌 및 특허 분석을 수행합니다.

**요청:**
```json
{
  "query": "EGFR inhibitor cancer",
  "max_literature": 50,
  "max_patents": 30
}
```

**응답:**
```json
{
  "query": "EGFR inhibitor cancer",
  "summary": {
    "total_articles": 50,
    "total_patents": 30,
    "total_targets": 15
  },
  "drug_targets": [...],
  "clinical_insights": {...},
  "competitive_analysis": {...},
  "strategic_recommendations": {...}
}
```

#### POST /api/search_literature

PubMed 문헌만 검색합니다.

**요청:**
```json
{
  "query": "cancer immunotherapy",
  "max_results": 50
}
```

#### POST /api/search_patents

특허만 검색합니다.

**요청:**
```json
{
  "query": "antibody drug conjugate",
  "max_results": 30
}
```

#### GET /api/generate_report

마지막 분석 결과의 텍스트 리포트를 생성하고 다운로드합니다.

#### GET /api/health

시스템 상태를 확인합니다.

## 프로젝트 구조

```
SEIHWAN/
├── app.py                              # Flask 백엔드 메인 파일
├── config.py                           # 설정 파일
├── requirements.txt                    # Python 의존성
├── .env.example                        # 환경 변수 예제
├── .gitignore                         # Git 무시 파일 목록
├── README.md                          # 프로젝트 문서
│
├── modules/                           # 분석 모듈
│   ├── __init__.py
│   ├── literature_collector.py       # PubMed 문헌 수집
│   ├── patent_collector.py           # 특허 수집
│   ├── llm_analyzer.py               # LLM 기반 분석
│   └── drug_discovery_insights.py    # 인사이트 추출
│
├── templates/                         # HTML 템플릿
│   ├── index.html                    # PDB 뷰어 페이지
│   └── analysis.html                 # 분석 대시보드
│
├── static/                           # 정적 파일
│   ├── css/
│   │   ├── style.css                # PDB 뷰어 스타일
│   │   └── analysis.css             # 분석 대시보드 스타일
│   └── js/
│       ├── viewer.js                # 3D 뷰어 로직
│       └── analysis.js              # 분석 대시보드 로직
│
├── pdb_files/                        # PDB 파일 캐시 (자동 생성)
├── cache/                            # 분석 결과 캐시 (자동 생성)
│   ├── literature/                  # 문헌 캐시
│   └── patents/                     # 특허 캐시
└── vector_db/                        # 벡터 데이터베이스 (자동 생성)
```

## 주요 기능 설명

### 1. PDB 구조 분석

#### PDB 다운로드
- RCSB PDB 공식 API를 통해 구조 파일 다운로드
- 로컬 캐싱으로 재방문 시 빠른 로딩

#### 리간드 식별
- HETATM 레코드 분석
- 물 분자(HOH, WAT) 자동 제외
- 여러 리간드 동시 지원

#### 결합 부위 분석
- 리간드 중심 5Å 이내 단백질 잔기 탐지
- 표준 아미노산만 포함
- 체인 및 잔기 번호 정보 제공

#### 상호작용 분석
- **수소 결합**: 2.5-3.5 Å, N/O 원자
- **소수성 상호작용**: 3.5-5.0 Å, 소수성 잔기
- **π-π 스태킹**: 3.5-5.5 Å, 방향족 잔기

### 2. 문헌 수집 및 분석

#### PubMed 통합
- NCBI E-utilities API 활용
- 메타데이터 자동 추출 (제목, 초록, 저자, 저널, MeSH 용어)
- 지능형 캐싱으로 반복 검색 최적화

#### 통계 분석
- 연도별 출판 트렌드
- 주요 저널 분포
- 연구 기관 분석

### 3. 특허 분석

#### 특허 검색
- USPTO, Google Patents 데이터 통합
- 특허 번호, 제목, 초록, 청구항 수집
- 출원인, 발명자 정보 추출

#### 특허 랜드스케이프 분석
- 주요 특허 보유자 식별
- 기술 분야별 특허 분포
- 연도별 출원 트렌드
- 인용 분석

#### Freedom-to-Operate (FTO) 분석
- 활성 특허 식별
- 블로킹 특허 평가
- 리스크 레벨 산정

### 4. LLM 기반 인사이트 추출

#### 약물 표적 식별
- 문헌에서 자동으로 약물 표적 추출
- 표적 유형 분류 (kinase, receptor, enzyme 등)
- 질병 연관성 분석
- 검증 수준 평가 (preclinical, clinical, approved)

#### 작용 메커니즘 분석
- 약물-타겟 상호작용 메커니즘 추출
- 생물학적 경로 분석
- 치료 효과 평가

#### 임상 인사이트
- 임상시험 정보 추출 (phase, status, results)
- 효능 데이터 수집
- 안전성 신호 탐지
- 바이오마커 식별

### 5. 전략적 권장사항

#### 고잠재력 표적
- 연구 활동이 높은 표적
- 검증 수준이 높은 표적
- 신뢰도 점수 제공

#### 화이트 스페이스 기회
- 연구는 활발하나 특허가 적은 영역
- 경쟁이 낮은 기술 분야

#### 파트너십 기회
- 주요 플레이어 식별
- 라이선싱 기회 분석
- 협력 가능성 평가

#### 리스크 평가
- 특허 밀집도 분석
- 법적 리스크 평가
- 완화 전략 제안

## 제한사항 및 향후 개선 사항

### 현재 제한사항

#### PDB 뷰어
1. π-π 스태킹 탐지가 단순화됨 (각도 계산 미포함)
2. 염다리(salt bridge) 탐지 구현되지 않음
3. 금속 배위 결합 미지원
4. 단백질-단백질 상호작용 미지원

#### 분석 시스템
1. LLM API 키 필요 (OpenAI 또는 Anthropic)
2. 대량 데이터 분석 시 시간 소요
3. 특허 데이터는 데모용 Mock 데이터 (실제 API 통합 필요)
4. 실시간 LLM 분석은 선택적 기능 (비용 고려)

### 향후 개선 계획

#### PDB 뷰어 개선
- [ ] 고급 상호작용 탐지 알고리즘
- [ ] PDB 검색 기능
- [ ] 구조 정렬 및 비교
- [ ] 상호작용 다이어그램 2D 표시
- [ ] 다중 리간드 비교

#### 분석 시스템 개선
- [ ] 실제 특허 API 통합 (USPTO Bulk Data, EPO OPS)
- [ ] 벡터 데이터베이스 기반 유사 문서 검색
- [ ] 멀티 에이전트 LLM 워크플로우
- [ ] 실시간 알림 및 모니터링
- [ ] 사용자 정의 분석 파이프라인
- [ ] 협업 기능 (팀 작업 공간)
- [ ] 고급 시각화 (네트워크 그래프, 히트맵)
- [ ] PDF/PPT 형식 리포트 생성
- [ ] RESTful API 문서화 (Swagger/OpenAPI)
- [ ] 컨테이너화 (Docker) 및 클라우드 배포

## 문제 해결

### PDB 뷰어 관련

#### 문제: PDB 다운로드 실패
- 인터넷 연결 확인
- PDB ID가 올바른지 확인 (4자리)
- RCSB PDB 서버 상태 확인

#### 문제: 리간드가 표시되지 않음
- 해당 PDB 구조에 리간드가 없을 수 있음
- 물 분자만 있는 경우 자동 제외됨

#### 문제: 3D 뷰어가 표시되지 않음
- 브라우저 JavaScript 활성화 확인
- 브라우저 콘솔에서 에러 메시지 확인
- 최신 브라우저 사용 권장

### 분석 시스템 관련

#### 문제: "API key not found" 오류
- `.env` 파일이 프로젝트 루트에 있는지 확인
- API 키가 올바르게 입력되었는지 확인
- 환경 변수가 로드되었는지 확인

#### 문제: 분석이 너무 오래 걸림
- 검색 결과 개수를 줄이기 (max_literature, max_patents)
- 인터넷 연결 속도 확인
- PubMed API 요청 제한 확인

#### 문제: LLM 분석 오류
- API 키의 유효성 확인
- API 사용량 한도 확인
- LLM 제공자(OpenAI, Anthropic) 서비스 상태 확인
- 로컬 LLM(Ollama) 사용 시 서버 실행 확인

#### 문제: 캐시 문제
- 캐시 디렉토리(`cache/`, `vector_db/`) 삭제 후 재시도
- 캐시 만료 기간 확인 (config.py의 CACHE_EXPIRY_DAYS)

#### 문제: 메모리 부족
- 한 번에 분석하는 문서 수 줄이기
- 시스템 메모리 확인
- 불필요한 캐시 파일 삭제

## 기여

이 프로젝트에 기여하고 싶으시면:
1. Fork the repository
2. Create a feature branch
3. Commit your changes
4. Push to the branch
5. Create a Pull Request

## 라이선스

MIT License

## 참고 자료

- [RCSB PDB](https://www.rcsb.org/)
- [BioPython Documentation](https://biopython.org/)
- [3Dmol.js Documentation](https://3dmol.csb.pitt.edu/)
- [Flask Documentation](https://flask.palletsprojects.com/)

## 보안 및 개인정보

- API 키는 절대 Git에 커밋하지 마세요 (`.gitignore`에 `.env` 포함됨)
- 프로덕션 환경에서는 환경 변수 관리 도구 사용 권장
- 민감한 데이터는 로컬 캐시에서 주기적으로 삭제
- PubMed 사용 시 NCBI 이용 약관 준수

## 성능 최적화

### 캐싱 활용
- 문헌 및 특허 데이터는 자동으로 캐시됨
- 캐시 만료 기간은 `config.py`에서 설정 가능

### 병렬 처리
- 대량 데이터 처리 시 배치 처리 활용
- API 요청 제한 준수 (PubMed: 3 req/s, API 키 사용 시 10 req/s)

### 비용 절감
- LLM 호출은 필요한 경우에만 사용
- 긴 텍스트는 청킹하여 처리
- 로컬 LLM(Ollama) 사용 고려

## 배포

### 로컬 개발
```bash
python app.py
```

### Docker (향후 지원 예정)
```bash
docker build -t medical-analysis .
docker run -p 5000:5000 medical-analysis
```

### 클라우드 배포 (향후 지원 예정)
- AWS, GCP, Azure 지원 예정
- 환경 변수 설정 필요
- 프로덕션 WSGI 서버 사용 권장 (Gunicorn, uWSGI)

## 개발자

Claude Code - Medical Literature & Patent Analysis System

## 버전

2.0.0 - LLM 기반 문헌 및 특허 분석 시스템 추가
1.0.0 - 초기 PDB 뷰어 릴리스
