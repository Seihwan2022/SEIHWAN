# 키나아제 선택성 예측 및 최적화 AI + PDB 구조 분석 시스템

특정 키나아제 선택성을 높이고 오프타겟을 최소화하는 분자 설계 시스템과 PDB 구조 분석을 결합한 종합 신약 개발 플랫폼입니다.

## 주요 기능

### 1. 키나아제 선택성 예측 및 최적화 AI

- **선택성 예측**: 분자의 SMILES 구조로부터 40+ 키나아제에 대한 결합 친화도 예측
- **오프타겟 최소화**: 특정 타겟 키나아제에만 선택적으로 결합하도록 분자 최적화
- **De Novo 분자 설계**: 유전 알고리즘을 사용한 신규 선택적 억제제 설계
- **분자 비교 분석**: 여러 후보 분자의 선택성 프로파일 비교
- **수정 제안**: AI 기반 분자 구조 개선 제안

### 2. PDB 구조 및 리간드 상호작용 분석

- **PDB 구조 다운로드**: RCSB PDB 데이터베이스에서 구조 파일 자동 다운로드
- **리간드 탐지**: PDB 구조 내 저분자 리간드 자동 식별
- **결합 부위 분석**: 리간드 주변 5Å 이내의 단백질 잔기 탐지
- **상호작용 분석**:
  - 수소 결합 (2.5-3.5 Å)
  - 소수성 상호작용 (3.5-5.0 Å)
  - π-π 스태킹 (3.5-5.5 Å)
- **3D 시각화**: 3Dmol.js를 사용한 인터랙티브 3D 뷰어
- **실시간 하이라이팅**: 리간드 및 결합 부위 강조 표시

## 기술 스택

### Backend
- **Python 3.8+**
- **Flask**: 웹 프레임워크
- **BioPython**: PDB 파일 파싱 및 구조 분석
- **RDKit**: 분자 디스크립터 계산 및 화학정보학
- **Scikit-learn**: 머신러닝 모델 (Random Forest, Gradient Boosting)
- **NumPy & Pandas**: 수치 계산 및 데이터 처리
- **Matplotlib & Seaborn**: 데이터 시각화
- **Requests**: PDB 파일 다운로드

### Frontend
- **HTML5/CSS3**: 사용자 인터페이스
- **JavaScript (ES6+)**: 클라이언트 로직
- **3Dmol.js**: 3D 분자 시각화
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

### 키나아제 선택성 예측 (/kinase)

1. **선택성 예측**:
   - SMILES 구조 입력 (예: `CCN(CC)CCNC(=O)c1ccc(Nc2nccc(n2)c3cccnc3)cc1`)
   - 타겟 키나아제 선택 (예: EGFR, BCR-ABL, BRAF 등)
   - "선택성 예측" 버튼 클릭
   - 40+ 키나아제에 대한 결합 친화도 및 선택성 비율 확인

2. **분자 최적화**:
   - 초기 분자 SMILES 입력
   - 타겟 키나아제 선택
   - 오프타겟 키나아제 선택 (선택사항)
   - 최적화 반복 횟수 설정 (1-5회)
   - "최적화 시작" 버튼 클릭
   - 최적화된 분자 구조 및 개선 결과 확인

3. **신약 설계 (De Novo)**:
   - 타겟 키나아제 선택
   - 오프타겟 키나아제 선택 (선택사항)
   - 진화 세대 수 설정 (3-10세대)
   - "신약 설계 시작" 버튼 클릭 (처리 시간: 5-10분)
   - 유전 알고리즘으로 설계된 신규 분자 확인

### PDB 구조 분석 (/)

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

## 예제 PDB ID

| PDB ID | 설명 |
|--------|------|
| 1ATP | ATP 합성효소와 ATP |
| 3HHR | HIV 프로테아제와 억제제 |
| 6LU7 | SARS-CoV-2 Main Protease와 억제제 |
| 1HSG | HIV 프로테아제와 인디나비르 |
| 3ERT | 에스트로겐 수용체와 랄록시펜 |

## API 엔드포인트

### 키나아제 선택성 API

#### GET /api/kinase/list
사용 가능한 키나아제 목록 조회

**응답:**
```json
{
  "kinases": {
    "EGFR": {
      "name": "Epidermal Growth Factor Receptor",
      "family": "TK",
      "therapeutic_area": "Oncology",
      "selectivity_importance": "high"
    },
    ...
  },
  "count": 40
}
```

#### POST /api/kinase/predict
분자의 키나아제 선택성 예측

**요청 본문:**
```json
{
  "smiles": "CCN(CC)CCNC(=O)c1ccc(Nc2nccc(n2)c3cccnc3)cc1",
  "target_kinase": "EGFR"
}
```

**응답:**
```json
{
  "smiles": "CCN(CC)CCNC(=O)...",
  "target_kinase": "EGFR",
  "target_activity": 7.8,
  "selectivity_score": 6.5,
  "selectivity_ratios": {
    "HER2": 0.5,
    "ERBB4": 1.2,
    ...
  },
  "potential_off_targets": [
    ["HER2", 7.3],
    ...
  ]
}
```

#### POST /api/kinase/optimize
분자 선택성 최적화

**요청 본문:**
```json
{
  "smiles": "CCN(CC)CCNC(=O)...",
  "target_kinase": "EGFR",
  "off_targets": ["HER2", "ERBB4"],
  "n_iterations": 3
}
```

**응답:**
```json
{
  "success": true,
  "initial_smiles": "...",
  "optimized_smiles": "...",
  "initial_score": 5.2,
  "final_score": 7.8,
  "improvement": 2.6,
  "final_score_data": {...}
}
```

#### POST /api/kinase/design
De novo 분자 설계

**요청 본문:**
```json
{
  "target_kinase": "BRAF",
  "off_targets": ["CRAF", "ARAF"],
  "n_generations": 5
}
```

**응답:**
```json
{
  "target_kinase": "BRAF",
  "top_molecules": [
    {
      "smiles": "...",
      "fitness": 8.5,
      "score_data": {...}
    },
    ...
  ],
  "n_generations": 5
}
```

#### POST /api/kinase/suggestions
분자 구조 개선 제안

**요청 본문:**
```json
{
  "smiles": "CCN(CC)CCNC(=O)...",
  "target_kinase": "EGFR",
  "off_targets": ["HER2"]
}
```

**응답:**
```json
{
  "smiles": "...",
  "score_data": {...},
  "suggestions": [
    {
      "issue": "High activity on HER2",
      "severity": "high",
      "suggestion": "Reduce HER2 binding by modifying hydrophobic contacts"
    },
    ...
  ]
}
```

### PDB 구조 분석 API

#### POST /api/load_pdb
PDB 구조를 로드하고 리간드 상호작용을 분석

**요청 본문:**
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
  "ligands": [
    {
      "chain": "A",
      "resname": "ATP",
      "resnum": 500,
      "binding_site": [...],
      "interactions": {
        "hydrogen_bonds": [...],
        "hydrophobic": [...],
        "pi_stacking": [...]
      }
    }
  ]
}
```

## 프로젝트 구조

```
SEIHWAN/
├── app.py                           # Flask 백엔드 메인 파일
├── requirements.txt                 # Python 의존성
├── .gitignore                      # Git 무시 파일 목록
├── README.md                       # 프로젝트 문서
├── kinase_selectivity/             # 키나아제 선택성 예측 패키지
│   ├── __init__.py                # 패키지 초기화
│   ├── kinase_data.py             # 키나아제 데이터베이스 (40+ 키나아제)
│   ├── descriptors.py             # 분자 디스크립터 계산
│   ├── models.py                  # 선택성 예측 머신러닝 모델
│   ├── optimizer.py               # 오프타겟 최소화 최적화기
│   ├── design.py                  # 유전 알고리즘 기반 분자 설계
│   └── visualization.py           # 데이터 시각화
├── templates/
│   ├── index.html                 # PDB 구조 분석 페이지
│   └── kinase_selectivity.html    # 키나아제 선택성 예측 페이지
├── static/
│   ├── css/
│   │   └── style.css              # 스타일시트
│   └── js/
│       └── viewer.js              # 3D 뷰어 및 클라이언트 로직
└── pdb_files/                     # 다운로드된 PDB 파일 저장 (자동 생성)
```

## 주요 기능 설명

### 키나아제 선택성 예측 시스템

#### 1. 분자 디스크립터 계산
- RDKit 기반 50+ 분자 디스크립터 자동 계산
- 물리화학적 특성: MW, LogP, HBA, HBD, TPSA 등
- 약물 유사성 검증 (Lipinski Rule of Five)
- Morgan Fingerprint 생성 (선택사항)

#### 2. 키나아제 선택성 예측
- 40+ 치료 관련 키나아제 데이터베이스
  - 티로신 키나아제 (EGFR, HER2, BCR-ABL, VEGFR2 등)
  - 세린/트레오닌 키나아제 (BRAF, MEK1, AKT1, mTOR 등)
  - CDK 계열, JAK 계열, Aurora 키나아제 등
- Gradient Boosting 앙상블 모델
- 결합 친화도 예측 (pIC50 값)
- 선택성 비율 계산

#### 3. 오프타겟 최소화 최적화
- 타겟 키나아제 활성 최대화
- 오프타겟 키나아제 활성 최소화
- 반복적 분자 수정 및 평가
- 선택성 점수 기반 최적화
- 약물 유사성 유지

#### 4. De Novo 분자 설계
- 유전 알고리즘 기반 진화적 설계
- 키나아제 억제제 특권 스캐폴드 사용
- 교차 및 돌연변이 연산
- 다목적 적합도 함수
  - 타겟 활성도
  - 선택성
  - 약물 유사성
- 세대별 진화 추적

#### 5. 키나아제 데이터베이스
- 40+ 키나아제 정보
- 패밀리 분류 (TK, STK, CMGC, AGC 등)
- 치료 영역 (Oncology, Inflammation 등)
- 알려진 억제제 정보
- 오프타겟 우려 사항

### PDB 구조 분석 시스템

#### 1. PDB 다운로드
- RCSB PDB 공식 API를 통해 구조 파일 다운로드
- 로컬 캐싱으로 재방문 시 빠른 로딩

#### 2. 리간드 식별
- HETATM 레코드 분석
- 물 분자(HOH, WAT) 자동 제외
- 여러 리간드 동시 지원

#### 3. 결합 부위 분석
- 리간드 중심 5Å 이내 단백질 잔기 탐지
- 표준 아미노산만 포함
- 체인 및 잔기 번호 정보 제공

#### 4. 상호작용 분석

**수소 결합**
- 거리 기준: 2.5-3.5 Å
- Donor/Acceptor 원자: N, O
- 원자 쌍 정보 및 거리 제공

**소수성 상호작용**
- 거리 기준: 3.5-5.0 Å
- 소수성 잔기: ALA, VAL, LEU, ILE, MET, PHE, TRP, PRO
- 탄소-탄소 원자 간 상호작용

**π-π 스태킹**
- 거리 기준: 3.5-5.5 Å
- 방향족 잔기: PHE, TYR, TRP, HIS
- 간소화된 거리 기반 탐지

#### 5. 3D 시각화
- **단백질**: Cartoon 표현 (스펙트럼 색상)
- **리간드**: Stick + Sphere 표현 (녹색)
- **결합 부위**: Stick 표현 (주황색)
- **상호작용**: 점선 실린더 (노란색)

## 사용 예제

### Python API 사용 예제

```python
from kinase_selectivity import (
    KinaseSelectivityPredictor,
    SelectivityOptimizer,
    MolecularDesigner
)

# 1. 선택성 예측
predictor = KinaseSelectivityPredictor()
smiles = "CCN(CC)CCNC(=O)c1ccc(Nc2nccc(n2)c3cccnc3)cc1"  # Erlotinib-like

profile = predictor.calculate_selectivity_profile(smiles, target_kinase='EGFR')
print(f"Target activity: {profile['target_activity']:.2f}")
print(f"Selectivity score: {profile['selectivity_score']:.2f}")
print(f"Off-targets: {profile['potential_off_targets']}")

# 2. 분자 최적화
optimizer = SelectivityOptimizer(predictor)

result = optimizer.optimize_selectivity(
    initial_smiles=smiles,
    target_kinase='EGFR',
    off_target_kinases=['HER2', 'ERBB4'],
    n_iterations=3
)

print(f"Improvement: {result['improvement']:.2f}")
print(f"Optimized SMILES: {result['optimized_smiles']}")

# 3. De Novo 분자 설계
designer = MolecularDesigner(predictor)

design_result = designer.design_selective_inhibitor(
    target_kinase='BRAF',
    off_target_kinases=['CRAF', 'ARAF'],
    n_generations=5
)

print(f"Top designed molecule: {design_result['top_molecules'][0]['smiles']}")
print(f"Fitness: {design_result['top_molecules'][0]['fitness']:.2f}")
```

### cURL API 사용 예제

```bash
# 키나아제 목록 조회
curl http://localhost:5000/api/kinase/list

# 선택성 예측
curl -X POST http://localhost:5000/api/kinase/predict \
  -H "Content-Type: application/json" \
  -d '{
    "smiles": "CCN(CC)CCNC(=O)c1ccc(Nc2nccc(n2)c3cccnc3)cc1",
    "target_kinase": "EGFR"
  }'

# 분자 최적화
curl -X POST http://localhost:5000/api/kinase/optimize \
  -H "Content-Type: application/json" \
  -d '{
    "smiles": "CCN(CC)CCNC(=O)c1ccc(Nc2nccc(n2)c3cccnc3)cc1",
    "target_kinase": "EGFR",
    "off_targets": ["HER2", "ERBB4"],
    "n_iterations": 3
  }'
```

## 제한사항 및 향후 개선 사항

### 현재 제한사항

**키나아제 선택성 시스템:**
1. 합성 데이터로 훈련된 데모 모델 (실제 사용 시 ChEMBL, PKIDB 등의 실험 데이터 필요)
2. 분자 생성 알고리즘이 단순화됨 (BRICS, scaffold hopping 등 고급 기법 필요)
3. 약동학(ADME) 특성 예측 미포함
4. 독성 예측 미포함

**PDB 구조 분석:**
1. π-π 스태킹 탐지가 단순화됨 (각도 계산 미포함)
2. 염다리(salt bridge) 탐지 구현되지 않음
3. 금속 배위 결합 미지원
4. 단백질-단백질 상호작용 미지원

### 향후 개선 계획

**키나아제 선택성:**
- [ ] 실험 데이터로 모델 재훈련 (ChEMBL, PKIDB)
- [ ] 딥러닝 모델 통합 (Graph Neural Networks)
- [ ] ADME/Tox 예측 추가
- [ ] 3D 구조 기반 도킹 시뮬레이션
- [ ] 약물-약물 상호작용 예측
- [ ] 대사 안정성 예측

**PDB 구조 분석:**
- [ ] 고급 상호작용 탐지 알고리즘
- [ ] PDB 검색 기능
- [ ] 구조 정렬 및 비교
- [ ] 상호작용 다이어그램 2D 표시
- [ ] 구조 정보 다운로드 기능
- [ ] 다중 리간드 비교
- [ ] 사용자 정의 결합 부위 거리 설정

## 문제 해결

### 키나아제 선택성 관련

**문제: RDKit 설치 오류**
- Solution: `pip install rdkit-pypi` 또는 conda 사용: `conda install -c conda-forge rdkit`

**문제: SMILES 파싱 실패**
- Solution: SMILES 문자열 형식 확인 (공백, 특수문자 제거)
- 유효한 SMILES인지 온라인 검증 도구로 확인

**문제: 예측이 느림**
- Solution: 최적화/설계 반복 횟수 줄이기
- 백그라운드에서 실행하거나 비동기 처리 사용

**문제: 모델 훈련 경고**
- Solution: 정상적인 합성 데이터 생성 메시지입니다. 실제 사용 시 실험 데이터로 교체 필요

### PDB 구조 분석 관련

**문제: PDB 다운로드 실패**
- 인터넷 연결 확인
- PDB ID가 올바른지 확인 (4자리)
- RCSB PDB 서버 상태 확인

**문제: 리간드가 표시되지 않음**
- 해당 PDB 구조에 리간드가 없을 수 있음
- 물 분자만 있는 경우 자동 제외됨

**문제: 3D 뷰어가 표시되지 않음**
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

## 주요 기술 및 알고리즘

### 머신러닝 모델
- **Gradient Boosting Regressor**: 키나아제 활성도 예측
- **Random Forest**: 앙상블 예측
- **Standard Scaling**: 특성 정규화

### 최적화 알고리즘
- **Genetic Algorithm**: De novo 분자 설계
- **Iterative Optimization**: 선택성 개선
- **Multi-objective Fitness**: 활성도, 선택성, 약물 유사성 동시 최적화

### 분자 디스크립터
- **Physicochemical Properties**: MW, LogP, TPSA, HBA, HBD
- **Topological Descriptors**: 회전 가능 결합, 방향족 고리
- **Molecular Fingerprints**: Morgan Fingerprint (2048-bit)
- **Drug-likeness**: Lipinski Rule of Five

## 참고 문헌 및 데이터 소스

### 데이터베이스
- **RCSB PDB**: Protein structure database
- **ChEMBL**: Bioactivity database (권장)
- **PKIDB**: Protein Kinase Inhibitor Database (권장)

### 관련 논문
- Drug Design and Discovery in Alzheimer's Disease (Kinase inhibitors)
- Kinase-Centric Computational Drug Development
- QSAR Models for Kinase Selectivity Prediction

### 도구 및 라이브러리
- RDKit: Cheminformatics toolkit
- BioPython: Structural bioinformatics
- Scikit-learn: Machine learning framework

## 개발자

Claude Code - Kinase Selectivity AI & PDB Analysis System

## 버전

**2.0.0** - 키나아제 선택성 예측 AI 추가 (현재 버전)
- 키나아제 선택성 예측 시스템
- 분자 최적화 기능
- De novo 분자 설계
- 40+ 키나아제 데이터베이스

**1.0.0** - PDB 구조 분석 시스템 (초기 릴리스)
- PDB 구조 다운로드 및 시각화
- 리간드 상호작용 분석
- 3D 분자 뷰어
