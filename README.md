# 약물 분석 플랫폼 - PDB 뷰어 & 약물 대사 예측 AI

PDB 구조 분석 및 약물 대사 경로 예측을 통합한 종합 약물 분석 플랫폼입니다.

## 주요 기능

### 1. PDB 구조 및 리간드 상호작용 뷰어
- **PDB 구조 다운로드**: RCSB PDB 데이터베이스에서 구조 파일 자동 다운로드
- **리간드 탐지**: PDB 구조 내 저분자 리간드 자동 식별
- **결합 부위 분석**: 리간드 주변 5Å 이내의 단백질 잔기 탐지
- **상호작용 분석**:
  - 수소 결합 (2.5-3.5 Å)
  - 소수성 상호작용 (3.5-5.0 Å)
  - π-π 스태킹 (3.5-5.5 Å)
- **3D 시각화**: 3Dmol.js를 사용한 인터랙티브 3D 뷰어
- **실시간 하이라이팅**: 리간드 및 결합 부위 강조 표시

### 2. 약물 대사 경로 및 대사체 예측 AI
- **사이토크롬 P450 효소 매개 대사 예측**:
  - CYP1A2, CYP2C9, CYP2C19, CYP2D6, CYP3A4 기질 예측
  - 효소별 대사 확률 및 선호도 분석
- **Phase I 대사 반응**:
  - 방향족 수산화 (Aromatic Hydroxylation)
  - 지방족 수산화 (Aliphatic Hydroxylation)
  - N-탈알킬화 (N-Dealkylation)
  - O-탈알킬화 (O-Dealkylation)
  - N-산화 (N-Oxidation)
  - S-산화 (S-Oxidation)
  - 에폭시화 (Epoxidation)
  - 벤질 수산화 (Benzylic Hydroxylation)
  - 탈수소화 (Dehydrogenation)
- **Phase II 대사 반응** (옵션):
  - 글루쿠론산 포합 (Glucuronidation)
  - 황산화 (Sulfation)
  - 아세틸화 (Acetylation)
  - 메틸화 (Methylation)
- **대사체 구조 생성**: SMARTS 패턴 기반 대사체 구조 자동 생성 및 시각화
- **대사 사이트 예측 (SOM)**: 대사가 일어날 가능성이 높은 원자 위치 예측 및 하이라이트
- **대사 안정성 예측**: 대사 속도 및 예상 반감기 추정
- **물리화학적 특성 분석**: 분자량, LogP, H-결합, TPSA 등

## 기술 스택

### Backend
- **Python 3.8+**
- **Flask**: 웹 프레임워크
- **BioPython**: PDB 파일 파싱 및 구조 분석
- **RDKit**: 화학정보학 라이브러리 (분자 구조 처리, SMARTS 패턴 매칭)
- **NumPy**: 수치 계산 및 거리 계산
- **Pandas**: 데이터 분석
- **Scikit-learn**: 머신러닝 (기질 예측)
- **Pillow**: 분자 이미지 생성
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

### PDB 구조 뷰어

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

### 약물 대사 예측

1. **SMILES 입력**:
   - 약물의 SMILES 문자열 입력
   - 또는 예제 약물 버튼 클릭 (아스피린, 카페인, 이부프로펜 등)
   - "대사 예측" 버튼 클릭 또는 Enter 키 입력

2. **Phase II 대사 포함** (옵션):
   - 체크박스를 선택하여 접합 반응(Phase II) 포함

3. **결과 확인**:
   - **원본 약물 구조**: 분자 구조 및 물리화학적 특성
   - **CYP450 기질 예측**: 각 CYP450 효소에 대한 기질 확률
   - **대사 안정성**: 대사 속도 및 예상 반감기
   - **Phase I 대사체**: 산화, 환원, 가수분해 반응 대사체 구조
   - **Phase II 대사체**: 접합 반응 대사체 (선택 시)
   - **대사 사이트**: 대사가 일어날 가능성이 높은 위치 하이라이트

## 예제

### 예제 PDB ID

| PDB ID | 설명 |
|--------|------|
| 1ATP | ATP 합성효소와 ATP |
| 3HHR | HIV 프로테아제와 억제제 |
| 6LU7 | SARS-CoV-2 Main Protease와 억제제 |
| 1HSG | HIV 프로테아제와 인디나비르 |
| 3ERT | 에스트로겐 수용체와 랄록시펜 |

### 예제 약물 SMILES

| 약물 | SMILES | 설명 |
|------|--------|------|
| 아스피린 | CC(=O)Oc1ccccc1C(=O)O | 해열진통제 |
| 카페인 | CN1C=NC2=C1C(=O)N(C(=O)N2C)C | 각성제 |
| 이부프로펜 | CC(C)Cc1ccc(cc1)C(C)C(=O)O | 소염진통제 |
| 디펜히드라민 | CN(C)CCOC(c1ccccc1)c2ccccc2 | 항히스타민제 |

## API 엔드포인트

### POST /api/load_pdb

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

### POST /api/predict_metabolism

약물의 대사 경로 및 대사체를 예측합니다.

**요청 본문:**
```json
{
  "smiles": "CC(=O)Oc1ccccc1C(=O)O",
  "include_phase_ii": false
}
```

**응답:**
```json
{
  "parent_smiles": "CC(=O)Oc1ccccc1C(=O)O",
  "parent_image": "data:image/png;base64,...",
  "molecular_properties": {
    "molecular_weight": 180.16,
    "logp": 1.19,
    "h_bond_donors": 1,
    "h_bond_acceptors": 4,
    ...
  },
  "cyp450_substrate": {
    "CYP1A2": {"probability": 0.7, "preference": "high"},
    "CYP2C9": {"probability": 0.6, "preference": "medium"},
    ...
  },
  "metabolic_stability": {
    "score": 65.5,
    "category": "medium",
    "description": "중간 정도의 대사 안정성",
    "predicted_half_life": "2-6 hours"
  },
  "phase_i_metabolites": [
    {
      "reaction_name": "방향족 수산화",
      "enzyme": "CYP1A2, CYP2D6",
      "smiles": "...",
      "image": "data:image/png;base64,...",
      "description": "방향족 고리에 히드록실기 추가"
    },
    ...
  ],
  "phase_ii_metabolites": [],
  "total_metabolites": 5
}
```

### POST /api/predict_som

약물의 대사 사이트 (Sites of Metabolism)를 예측합니다.

**요청 본문:**
```json
{
  "smiles": "CC(=O)Oc1ccccc1C(=O)O"
}
```

**응답:**
```json
{
  "smiles": "CC(=O)Oc1ccccc1C(=O)O",
  "highlighted_image": "data:image/png;base64,...",
  "som_sites": [
    {
      "atom_indices": [1, 2],
      "reaction_type": "방향족 수산화",
      "enzyme": "CYP1A2, CYP2D6",
      "score": 85.5,
      "description": "방향족 고리에 히드록실기 추가"
    },
    ...
  ],
  "total_sites": 8
}
```

## 프로젝트 구조

```
SEIHWAN/
├── app.py                    # Flask 백엔드 메인 파일
├── metabolism_predictor.py   # 약물 대사 예측 모듈
├── requirements.txt          # Python 의존성
├── .gitignore               # Git 무시 파일 목록
├── README.md                # 프로젝트 문서
├── templates/
│   └── index.html           # 메인 HTML 페이지 (통합 인터페이스)
├── static/
│   ├── css/
│   │   └── style.css        # 스타일시트
│   └── js/
│       └── viewer.js        # 3D 뷰어 및 대사 예측 클라이언트 로직
└── pdb_files/               # 다운로드된 PDB 파일 저장 (자동 생성)
```

## 주요 기능 설명

### PDB 구조 뷰어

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
- **수소 결합**: 거리 기준 2.5-3.5 Å
- **소수성 상호작용**: 거리 기준 3.5-5.0 Å
- **π-π 스태킹**: 거리 기준 3.5-5.5 Å

#### 5. 3D 시각화
- **단백질**: Cartoon 표현 (스펙트럼 색상)
- **리간드**: Stick + Sphere 표현 (녹색)
- **결합 부위**: Stick 표현 (주황색)
- **상호작용**: 점선 실린더 (노란색)

### 약물 대사 예측

#### 1. 분자 구조 처리
- SMILES 문자열 파싱 및 분자 객체 생성
- 2D 좌표 생성 및 시각화
- 물리화학적 특성 자동 계산

#### 2. CYP450 효소 기질 예측
- 구조적 특징 기반 기질 예측
- 5가지 주요 CYP450 효소 (1A2, 2C9, 2C19, 2D6, 3A4)
- 기질 확률 및 선호도 분석

#### 3. 대사 반응 예측
- SMARTS 패턴 매칭을 통한 반응 사이트 탐지
- 9가지 Phase I 대사 반응
- 4가지 Phase II 접합 반응
- 자동 대사체 구조 생성

#### 4. 대사 사이트 (SOM) 예측
- 원자 수준의 대사 가능성 평가
- 접근성 및 전자적 특성 기반 스코어링
- 상위 대사 사이트 하이라이트 시각화

#### 5. 대사 안정성 예측
- 대사 사이트 수 및 분자 특성 기반 안정성 평가
- 반감기 추정
- 안정성 카테고리 분류 (high/medium/low)

## 제한사항 및 향후 개선 사항

### 현재 제한사항

#### PDB 뷰어
1. π-π 스태킹 탐지가 단순화됨 (각도 계산 미포함)
2. 염다리(salt bridge) 탐지 구현되지 않음
3. 금속 배위 결합 미지원
4. 단백질-단백질 상호작용 미지원

#### 약물 대사 예측
1. 규칙 기반 예측으로 정확도 제한적 (머신러닝 모델 미사용)
2. Phase II 대사체 생성이 단순화됨
3. 대사 경로 확률 계산이 경험적 규칙 기반
4. 3D 분자 구조 미고려 (2D SMARTS 패턴만 사용)

### 향후 개선 계획

#### PDB 뷰어
- [ ] 고급 상호작용 탐지 알고리즘
- [ ] PDB 검색 기능
- [ ] 구조 정렬 및 비교
- [ ] 상호작용 다이어그램 2D 표시
- [ ] 구조 정보 다운로드 기능
- [ ] 다중 리간드 비교
- [ ] 사용자 정의 결합 부위 거리 설정

#### 약물 대사 예측
- [ ] 딥러닝 기반 SOM 예측 모델 통합
- [ ] 3D 분자 구조 기반 대사 예측
- [ ] 대사 경로 플로차트 시각화
- [ ] 약물-약물 상호작용(DDI) 예측
- [ ] CYP450 억제제/유도체 예측
- [ ] ADME 특성 종합 분석
- [ ] 실험 데이터와의 비교 및 검증
- [ ] 대사체의 독성 예측
- [ ] 반응 메커니즘 시각화

## 문제 해결

### PDB 뷰어 관련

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

### 약물 대사 예측 관련

**문제: Invalid SMILES string 오류**
- SMILES 문자열 형식 확인
- 특수 문자나 공백 제거
- 유효한 화학 구조인지 확인

**문제: 대사체가 생성되지 않음**
- 일부 약물은 예측 가능한 대사 사이트가 없을 수 있음
- Phase II 대사를 포함하려면 체크박스 선택
- 분자 구조가 너무 단순하거나 복잡할 수 있음

**문제: RDKit 임포트 오류**
- RDKit이 올바르게 설치되었는지 확인
- `pip install rdkit` 또는 `conda install -c conda-forge rdkit`
- Python 버전 호환성 확인 (Python 3.8+)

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

### 구조 생물학
- [RCSB PDB](https://www.rcsb.org/)
- [BioPython Documentation](https://biopython.org/)
- [3Dmol.js Documentation](https://3dmol.csb.pitt.edu/)

### 화학정보학 및 약물 대사
- [RDKit Documentation](https://www.rdkit.org/docs/)
- [SMARTS Tutorial](https://www.daylight.com/dayhtml/doc/theory/theory.smarts.html)
- [Drug Metabolism Database](https://www.drugbank.ca/)
- [CYP450 Substrate Prediction](https://pubchem.ncbi.nlm.nih.gov/)

### 웹 프레임워크
- [Flask Documentation](https://flask.palletsprojects.com/)

## 개발자

Claude Code - Drug Analysis Platform

## 버전

**2.0.0** (현재)
- 약물 대사 경로 및 대사체 예측 AI 추가
- 사이토크롬 P450 효소 매개 대사 예측
- Phase I 및 Phase II 대사 반응 지원
- 대사 사이트 (SOM) 예측 기능
- 대사 안정성 및 반감기 추정
- 통합 탭 인터페이스

**1.0.0**
- PDB 구조 뷰어 초기 릴리스
- 리간드 상호작용 분석
- 3D 시각화
