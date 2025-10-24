# BBB 투과성 예측 및 CNS 약물 개발 플랫폼

뇌혈관장벽(BBB) 투과성 예측 및 분자 최적화와 PDB 구조 분석을 통합한 CNS 약물 개발 지원 플랫폼입니다.

## 주요 기능

### 🧠 BBB 투과성 예측 및 최적화

- **BBB 투과성 예측**: 분자 구조(SMILES)로부터 뇌혈관장벽 투과 가능성 예측
- **분자 설명자 계산**: MW, LogP, TPSA, HBD, HBA 등 핵심 물리화학적 특성 분석
- **CNS 약물 기준 평가**: Lipinski's Rule of Five 및 CNS-specific 기준 충족도 평가
- **BBB+ 점수 계산**: 정량적 BBB 투과성 지표 산출
- **최적화 제안**: BBB 투과성 개선을 위한 구체적인 분자 수정 전략 제시
- **다중 분자 비교**: 여러 후보 분자의 BBB 투과성 동시 비교
- **스캐폴드 추천**: BBB 친화적 약물 스캐폴드 제안
- **실행 계획 생성**: 단계별 최적화 로드맵 제공

### 🧬 PDB 구조 및 리간드 분석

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
- **RDKit**: 분자 설명자 계산 및 화학정보학 분석
- **BioPython**: PDB 파일 파싱 및 구조 분석
- **NumPy**: 수치 계산 및 거리 계산
- **Pandas**: 데이터 처리 및 분석
- **Scikit-learn**: 머신러닝 기반 예측 (향후 확장)
- **Requests**: PDB 파일 다운로드

### Frontend
- **HTML5/CSS3**: 사용자 인터페이스
- **JavaScript (ES6+)**: 클라이언트 로직
- **Chart.js**: 분자 특성 시각화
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

### BBB 투과성 분석기 사용법

BBB 투과성 분석기에 접속: `http://localhost:5000/bbb`

#### 1. 단일 분자 BBB 예측

1. **SMILES 입력**:
   - SMILES 문자열을 입력 필드에 입력
   - 예제 버튼을 클릭하여 샘플 분자 로드 가능

2. **BBB 투과성 예측**:
   - "BBB 투과성 예측" 버튼 클릭
   - 분석 결과 확인:
     - BBB 투과성 점수 (0-100%)
     - BBB+ 점수 (정량적 지표)
     - 투과 확률 및 신뢰도
     - 분자 설명자 (MW, LogP, TPSA 등)
     - CNS 약물 기준 충족도
     - 위반사항 및 경고
     - 권장사항

#### 2. 분자 최적화 제안

1. **SMILES 입력** 후 "최적화 제안" 버튼 클릭
2. **최적화 리포트 확인**:
   - 우선순위 최적화 대상
   - 구체적인 수정 전략
   - 예상 효과 및 난이도
   - 단계별 실행 계획
   - BBB 친화적 스캐폴드 추천

#### 3. 다중 분자 비교

1. **비교 분석 섹션**에서 여러 SMILES를 줄바꿈으로 구분하여 입력
2. "비교 분석" 버튼 클릭
3. BBB+ 점수 순으로 정렬된 비교 결과 확인

#### 예제 분자

| 분자 | SMILES | 용도 |
|------|--------|------|
| Caffeine | `CN1C=NC2=C1C(=O)N(C(=O)N2C)C` | CNS 자극제 |
| Morphine | `CN1CCC23C4C1CC5=C2C(=C(C=C5)O)OC3C(C=C4)O` | 진통제 |
| Propranolol | `CC(C)NCC(COc1ccccc1)O` | β-차단제 |
| Aspirin | `CC(=O)Oc1ccccc1C(=O)O` | 진통제 |
| Ibuprofen | `CC(C)Cc1ccc(cc1)C(C)C(O)=O` | 소염제 |

### PDB 구조 뷰어 사용법

PDB 뷰어에 접속: `http://localhost:5000`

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

4. **뷰어 컨트롤**:
   - **뷰 리셋**: 초기 시점으로 복원
   - **표면 토글**: 분자 표면 표시/숨김
   - **상호작용 표시**: 수소 결합을 선으로 표시

## 예제 PDB ID

| PDB ID | 설명 |
|--------|------|
| 1ATP | ATP 합성효소와 ATP |
| 3HHR | HIV 프로테아제와 억제제 |
| 6LU7 | SARS-CoV-2 Main Protease와 억제제 |
| 1HSG | HIV 프로테아제와 인디나비르 |
| 3ERT | 에스트로겐 수용체와 랄록시펜 |

## API 엔드포인트

### BBB 예측 API

#### POST /api/predict_bbb

분자의 BBB 투과성을 예측합니다.

**요청 본문:**
```json
{
  "smiles": "CCO"
}
```

**응답:**
```json
{
  "smiles": "CCO",
  "descriptors": {
    "MW": 46.07,
    "LogP": -0.07,
    "TPSA": 20.23,
    "HBD": 1,
    "HBA": 1,
    ...
  },
  "prediction": {
    "score": 71.4,
    "bbb_plus_score": 0.234,
    "classification": "Good BBB Penetration",
    "meets_criteria": "5/7",
    "violations": [...],
    "warnings": [...],
    "recommendation": "...",
    "penetration_probability": {
      "probability": 65.3,
      "category": "Medium",
      "confidence": "High"
    }
  }
}
```

#### POST /api/optimize_molecule

분자 최적화 제안을 생성합니다.

**요청 본문:**
```json
{
  "smiles": "CCO"
}
```

**응답:**
```json
{
  "molecule": {
    "smiles": "CCO",
    "current_score": 71.4,
    "bbb_plus_score": 0.234,
    "classification": "Good BBB Penetration"
  },
  "optimization_targets": {
    "priority": [...],
    "secondary": [...],
    "strategies": [...],
    "scaffold_suggestions": [...]
  },
  "suggested_modifications": [...],
  "summary": "...",
  "action_plan": [...]
}
```

#### POST /api/compare_molecules

여러 분자의 BBB 투과성을 비교합니다.

**요청 본문:**
```json
{
  "smiles_list": ["CCO", "c1ccccc1", "CC(=O)O"]
}
```

**응답:**
```json
{
  "comparison": [
    {
      "smiles": "c1ccccc1",
      "descriptors": {...},
      "prediction": {...}
    },
    ...
  ],
  "count": 3
}
```

#### POST /api/calculate_properties

분자 설명자를 계산합니다.

**요청 본문:**
```json
{
  "smiles": "CCO"
}
```

**응답:**
```json
{
  "smiles": "CCO",
  "descriptors": {
    "MW": 46.07,
    "LogP": -0.07,
    "TPSA": 20.23,
    ...
  }
}
```

### PDB 분석 API

#### POST /api/load_pdb

PDB 구조를 로드하고 리간드 상호작용을 분석합니다.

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
├── app.py                     # Flask 백엔드 메인 파일
├── bbb_predictor.py           # BBB 투과성 예측 모듈
├── molecule_optimizer.py      # 분자 최적화 제안 모듈
├── requirements.txt           # Python 의존성
├── .gitignore                # Git 무시 파일 목록
├── README.md                 # 프로젝트 문서
├── templates/
│   ├── index.html            # PDB 뷰어 메인 페이지
│   └── bbb_analyzer.html     # BBB 분석기 페이지
├── static/
│   ├── css/
│   │   ├── style.css         # PDB 뷰어 스타일시트
│   │   └── bbb_style.css     # BBB 분석기 스타일시트
│   └── js/
│       ├── viewer.js         # 3D 뷰어 및 클라이언트 로직
│       └── bbb_analyzer.js   # BBB 분석기 클라이언트 로직
└── pdb_files/                # 다운로드된 PDB 파일 저장 (자동 생성)
```

## BBB 투과성 예측 상세 설명

### CNS 약물 기준

BBB 투과성 예측은 다음 기준을 기반으로 합니다:

| 속성 | CNS 기준 | 최적 범위 | 설명 |
|------|----------|-----------|------|
| **MW** | 150-500 Da | 200-450 Da | 분자량 |
| **LogP** | 1-5 | 2-4 | 친유성 (옥탄올-물 분배계수) |
| **TPSA** | 0-90 Ų | 25-75 Ų | 극성 표면적 |
| **HBD** | 0-3 | 0-2 | 수소 결합 공여체 |
| **HBA** | 0-8 | 2-6 | 수소 결합 수용체 |
| **RotBonds** | 0-8 | 0-6 | 회전 가능 결합 |
| **Aromatic Rings** | 1-4 | - | 방향족 고리 수 |

### BBB+ 점수 공식

BBB+ = 0.33 × LogP - 0.0148 × TPSA - 0.139 × (MW/100) + 0.15

**해석:**
- BBB+ > 0.3: 높은 BBB 투과성
- BBB+ 0.0 ~ 0.3: 중간 BBB 투과성
- BBB+ < 0.0: 낮은 BBB 투과성

### 분자 최적화 전략

1. **분자량 감소**: 불필요한 치환기 제거, 소형 생물등가체 사용
2. **친유성 조절**:
   - 증가: 메틸기, 불소 추가
   - 감소: 극성기 추가
3. **TPSA 감소**: NH, OH 그룹의 메틸화
4. **HBD 감소**: N-메틸화, O-메틸화
5. **구조 강성화**: 고리화, 이중 결합 도입

### BBB 친화적 스캐폴드

- **Piperidine**: 포화 N-헤테로고리, 우수한 BBB 투과성
- **Pyridine**: 방향족 N-헤테로고리, CNS 약물에 흔함
- **Indole**: 이환식 방향족, CNS 특권 구조
- **Quinoline**: 방향족 N-헤테로고리, CNS 활성 프레임워크

## PDB 및 리간드 분석 상세 설명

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

## 제한사항 및 향후 개선 사항

### 현재 제한사항
1. π-π 스태킹 탐지가 단순화됨 (각도 계산 미포함)
2. 염다리(salt bridge) 탐지 구현되지 않음
3. 금속 배위 결합 미지원
4. 단백질-단백질 상호작용 미지원

### 향후 개선 계획
- [ ] 고급 상호작용 탐지 알고리즘
- [ ] PDB 검색 기능
- [ ] 구조 정렬 및 비교
- [ ] 상호작용 다이어그램 2D 표시
- [ ] 구조 정보 다운로드 기능
- [ ] 다중 리간드 비교
- [ ] 사용자 정의 결합 부위 거리 설정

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

1.0.0 - 초기 릴리스
