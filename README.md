# 다중 타겟 펩타이드 약물 설계 AI

여러 타겟 단백질에 동시에 작용하는 펩타이드 서열을 생성하는 AI 기반 생성 모델 + PDB 구조 뷰어

## 주요 기능

### 1. 펩타이드 서열 생성 및 최적화
- **지능형 서열 생성**: 물리화학적 특성을 고려한 펩타이드 서열 자동 생성
- **다중 타겟 결합 예측**: 여러 단백질 타겟에 대한 동시 결합 능력 평가
- **서열 최적화**: 유전 알고리즘, 시뮬레이티드 어닐링, 힐 클라이밍
- **특성 기반 설계**: 소수성, 전하, 방향족성 등 원하는 특성 지정
- **데이터베이스 관리**: 펩타이드, 타겟, 예측 결과 저장 및 관리

### 2. PDB 구조 뷰어
- **PDB 구조 다운로드**: RCSB PDB 데이터베이스에서 구조 파일 자동 다운로드
- **리간드 탐지**: PDB 구조 내 저분자 리간드 자동 식별
- **결합 부위 분석**: 리간드 주변 5Å 이내의 단백질 잔기 탐지
- **상호작용 분석**: 수소 결합, 소수성 상호작용, π-π 스태킹
- **3D 시각화**: 3Dmol.js를 사용한 인터랙티브 3D 뷰어

## 기술 스택

### Backend
- **Python 3.8+**
- **Flask 3.0.0**: 웹 프레임워크
- **BioPython 1.83**: PDB 파일 파싱 및 구조 분석
- **NumPy 1.26.3**: 수치 계산 및 머신러닝
- **SciPy 1.11.4**: 과학 계산
- **SQLite**: 데이터베이스
- **Requests 2.31.0**: PDB 파일 다운로드

### Frontend
- **HTML5/CSS3**: 사용자 인터페이스
- **JavaScript (ES6+)**: 클라이언트 로직
- **3Dmol.js**: 3D 분자 시각화
- **jQuery 3.6.0**: DOM 조작 및 AJAX 요청
- **Chart.js**: 데이터 시각화

### ML/AI
- **Transformer 기반 생성 모델**: 펩타이드 서열 생성
- **특성 기반 신경망**: 결합 친화도 예측
- **유전 알고리즘**: 서열 최적화
- **시뮬레이티드 어닐링**: 전역 최적화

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

### 3. 의존성 설치

```bash
pip install -r requirements.txt
```

## 실행 방법

### 개발 서버 실행

```bash
python app.py
```

서버가 시작되면 브라우저에서 다음 주소로 접속:
```
http://localhost:5000
```

## 사용 방법

### A. 펩타이드 설계 (다중 타겟)

#### 1. 타겟 선택
- "펩타이드 설계" 탭으로 이동
- 타겟 ID, 이름, 가중치 입력
- "타겟 추가" 클릭 (여러 타겟 추가 가능)

#### 2. 생성 파라미터 설정
- 생성 서열 수 (기본: 20)
- 서열 길이 범위 (기본: 10-30 아미노산)
- 최적화할 서열 수 (기본: 5)
- 선택사항: 물리화학적 특성 지정

#### 3. 설계 실행
- 세션 이름 입력 (선택사항)
- "펩타이드 설계 시작" 클릭
- 결과 확인: 최적 서열, 결합 점수, 특성 분석

### B. 타겟 관리
- "타겟 관리" 탭에서 새 타겟 추가
- 타겟 ID, 이름, PDB ID, 서열 등 입력
- 등록된 타겟 확인 및 관리

### C. PDB 구조 뷰어

1. **PDB ID 입력**:
   - "구조 뷰어" 탭으로 이동
   - 4자리 PDB ID를 입력 (예: 1ATP, 3HHR, 6LU7)
   - "구조 로드" 버튼 클릭

2. **구조 탐색**:
   - 마우스 드래그: 구조 회전
   - 마우스 스크롤: 확대/축소
   - 오른쪽 클릭+드래그: 구조 이동

3. **리간드 및 상호작용 확인**:
   - 리간드 선택하여 결합 부위 확인
   - 수소 결합, 소수성 상호작용 분석

### D. 설계 기록
- "설계 기록" 탭에서 과거 설계 세션 확인
- 세션 이름, 타겟, 최적 서열, 점수 확인

## 예제 PDB ID

| PDB ID | 설명 |
|--------|------|
| 1ATP | ATP 합성효소와 ATP |
| 3HHR | HIV 프로테아제와 억제제 |
| 6LU7 | SARS-CoV-2 Main Protease와 억제제 |
| 1HSG | HIV 프로테아제와 인디나비르 |
| 3ERT | 에스트로겐 수용체와 랄록시펜 |

## API 엔드포인트

### 펩타이드 설계 API

#### POST /api/peptide/generate
펩타이드 서열 생성
```json
{
  "num_sequences": 10,
  "min_length": 10,
  "max_length": 30,
  "properties": {
    "hydrophobicity": 0.5,
    "charge": 0.0
  }
}
```

#### POST /api/peptide/predict
다중 타겟 결합 예측
```json
{
  "sequence": "ACDEFGHIKLMNPQRSTVWY",
  "target_ids": ["EGFR", "HER2"],
  "weights": [0.6, 0.4]
}
```

#### POST /api/peptide/optimize
서열 최적화
```json
{
  "sequence": "ACDEFGHIKLM",
  "target_ids": ["EGFR"],
  "method": "genetic",
  "max_iterations": 100
}
```

#### POST /api/peptide/design
통합 설계 파이프라인 (생성 + 예측 + 최적화)
```json
{
  "target_ids": ["EGFR", "HER2"],
  "num_sequences": 20,
  "optimize_top": 5,
  "session_name": "EGFR-HER2 Dual Target"
}
```

#### POST /api/targets/add
새 타겟 추가
```json
{
  "target_id": "EGFR",
  "name": "Epidermal Growth Factor Receptor",
  "pdb_id": "1M17"
}
```

### PDB 뷰어 API

#### POST /api/load_pdb
PDB 구조 로드 및 상호작용 분석
```json
{
  "pdb_id": "1ATP"
}
```

## 프로젝트 구조

```
SEIHWAN/
├── app.py                          # Flask 백엔드 메인 파일
├── database.py                     # SQLite 데이터베이스 관리
├── requirements.txt                # Python 의존성
├── README.md                       # 프로젝트 문서
├── ml_models/                      # ML 모델 모듈
│   ├── __init__.py
│   ├── peptide_generator.py       # 펩타이드 서열 생성기
│   ├── binding_predictor.py       # 다중 타겟 결합 예측기
│   └── sequence_optimizer.py      # 서열 최적화 알고리즘
├── templates/
│   └── index.html                 # 메인 HTML 페이지
├── static/
│   ├── css/
│   │   └── style.css              # 스타일시트
│   └── js/
│       ├── viewer.js              # PDB 뷰어 로직
│       └── peptide-designer.js    # 펩타이드 설계 인터페이스
├── pdb_files/                     # PDB 파일 캐시 (자동 생성)
└── peptide_design.db              # SQLite 데이터베이스 (자동 생성)
```

## 주요 기능 설명

### 1. PDB 다운로드
- RCSB PDB 공식 API를 통해 구조 파일 다운로드
- 로컬 캐싱으로 재방문 시 빠른 로딩

### 2. 리간드 식별
- HETATM 레코드 분석
- 물 분자(HOH, WAT) 자동 제외
- 여러 리간드 동시 지원

### 3. 결합 부위 분석
- 리간드 중심 5Å 이내 단백질 잔기 탐지
- 표준 아미노산만 포함
- 체인 및 잔기 번호 정보 제공

### 4. 상호작용 분석

#### 수소 결합
- 거리 기준: 2.5-3.5 Å
- Donor/Acceptor 원자: N, O
- 원자 쌍 정보 및 거리 제공

#### 소수성 상호작용
- 거리 기준: 3.5-5.0 Å
- 소수성 잔기: ALA, VAL, LEU, ILE, MET, PHE, TRP, PRO
- 탄소-탄소 원자 간 상호작용

#### π-π 스태킹
- 거리 기준: 3.5-5.5 Å
- 방향족 잔기: PHE, TYR, TRP, HIS
- 간소화된 거리 기반 탐지

### 5. 3D 시각화
- **단백질**: Cartoon 표현 (스펙트럼 색상)
- **리간드**: Stick + Sphere 표현 (녹색)
- **결합 부위**: Stick 표현 (주황색)
- **상호작용**: 점선 실린더 (노란색)

## ML 모델 설명

### 1. PeptideGenerator
- 특성 기반 펩타이드 서열 생성
- 물리화학적 특성 계산 (소수성, 전하, 방향족성 등)
- 돌연변이 및 교차 연산

### 2. MultiTargetBindingPredictor
- 36차원 특성 벡터 추출
- 다중 타겟 결합 점수 예측
- Kd 값 추정

### 3. SequenceOptimizer
- **유전 알고리즘**: 집단 기반 진화
- **시뮬레이티드 어닐링**: 확률적 전역 탐색
- **힐 클라이밍**: 빠른 국소 최적화

## 제한사항 및 향후 개선 사항

### 현재 제한사항
1. 결합 예측이 실험 데이터 기반이 아닌 휴리스틱 기반
2. 실제 구조 예측 없이 서열 정보만 사용
3. ADMET 특성 미고려
4. π-π 스태킹 탐지 단순화 (PDB 뷰어)

### 향후 개선 계획
- [ ] 딥러닝 모델 통합 (Transformer, LSTM)
- [ ] AlphaFold/ESMFold 구조 예측 통합
- [ ] 실제 결합 데이터로 모델 학습
- [ ] 분자 도킹 통합 (AutoDock Vina)
- [ ] ADMET 특성 예측
- [ ] 강화학습 기반 최적화
- [ ] GPU 가속 지원
- [ ] 클라우드 배포

## 문제 해결

### 문제: PDB 다운로드 실패
- 인터넷 연결 확인
- PDB ID가 올바른지 확인 (4자리)
- RCSB PDB 서버 상태 확인

### 문제: 리간드가 표시되지 않음
- 해당 PDB 구조에 리간드가 없을 수 있음
- 물 분자만 있는 경우 자동 제외됨

### 문제: 3D 뷰어가 표시되지 않음
- 브라우저 JavaScript 활성화 확인
- 브라우저 콘솔에서 에러 메시지 확인
- 최신 브라우저 사용 권장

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

## 개발자

Claude Code - PDB Interaction Viewer

## 버전

- **2.0.0** - 다중 타겟 펩타이드 약물 설계 AI 추가
- **1.0.0** - PDB 구조 뷰어 초기 릴리스

---

**Note**: 이 시스템은 연구 및 교육 목적으로 개발되었습니다. 실제 약물 개발에는 추가적인 검증과 실험이 필요합니다.
