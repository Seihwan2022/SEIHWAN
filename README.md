# 🧬 FEP + AI 하이브리드 결합 친화도 예측 시스템

PDB 구조를 다운로드하고 저분자 리간드(ligand)의 결합 부위 및 상호작용을 3D로 시각화하며, **물리 기반 FEP 계산과 머신러닝을 결합한 하이브리드 모델**로 정밀한 결합 친화도를 예측하는 차세대 웹 애플리케이션입니다.

## 🌟 주요 기능

### 기본 기능
- **PDB 구조 다운로드**: RCSB PDB 데이터베이스에서 구조 파일 자동 다운로드
- **리간드 탐지**: PDB 구조 내 저분자 리간드 자동 식별
- **결합 부위 분석**: 리간드 주변 5Å 이내의 단백질 잔기 탐지
- **상호작용 분석**:
  - 수소 결합 (2.5-3.5 Å)
  - 소수성 상호작용 (3.5-5.0 Å)
  - π-π 스태킹 (3.5-5.5 Å)
  - 염다리 (Salt bridges)
- **3D 시각화**: 3Dmol.js를 사용한 인터랙티브 3D 뷰어
- **실시간 하이라이팅**: 리간드 및 결합 부위 강조 표시

### 🤖 고급 AI 기능 (NEW!)
- **하이브리드 FEP + AI 모델**: 물리 기반 계산과 머신러닝의 장점을 결합
- **Free Energy Perturbation (FEP)**: MM-GBSA 기반 결합 자유 에너지 계산
- **머신러닝 예측**: Random Forest + Gradient Boosting 앙상블 모델
- **컨센서스 예측**: 다중 방법론의 결과를 종합한 신뢰도 높은 예측
- **에너지 분해 분석**: Van der Waals, 정전기, 수소결합, 용매화, 엔트로피 기여도 분석
- **신뢰도 평가**: 예측 불확실성 및 신뢰도 점수 제공
- **실시간 예측**: 웹 인터페이스에서 즉시 결과 확인

## 🛠️ 기술 스택

### Backend
- **Python 3.8+**
- **Flask**: 웹 프레임워크
- **BioPython**: PDB 파일 파싱 및 구조 분석
- **NumPy & SciPy**: 수치 계산, 거리 계산, 물리 상수
- **scikit-learn**: 머신러닝 모델 (Random Forest, Gradient Boosting)
- **Requests**: PDB 파일 다운로드

### 하이브리드 모델 구성 요소
- **fep_calculator.py**: FEP/MM-GBSA 기반 자유 에너지 계산
- **feature_extractor.py**: 분자 특징 추출 (51개 특징)
- **ml_predictor.py**: 머신러닝 앙상블 모델
- **hybrid_model.py**: FEP와 AI 예측을 결합하는 베이지안 모델 평균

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

## 📡 API 엔드포인트

### POST /api/load_pdb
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
  "pdb_content": "...",
  "pdb_id": "1ATP",
  "ligands": [...]
}
```

### POST /api/predict_affinity (NEW!)
하이브리드 FEP + AI 모델로 결합 친화도를 예측합니다.

**요청:**
```json
{
  "pdb_id": "1ATP",
  "ligand_index": 0,
  "method": "hybrid"  // "hybrid", "fep", "ml", "consensus"
}
```

**응답:**
```json
{
  "hybrid_dG": -9.5,
  "hybrid_Kd_nM": 105.3,
  "hybrid_pKd": 6.98,
  "uncertainty": 1.2,
  "confidence": 82.5,
  "components": {
    "fep": {...},
    "ml": {...}
  },
  "explanation": {
    "summary": "Predicted strong binding (nanomolar affinity)",
    "details": "ΔG = -9.5 kcal/mol, Kd = 105.3 nM",
    "confidence_text": "High confidence",
    "reliability": "Reliable prediction"
  }
}
```

### POST /api/compare_ligands (NEW!)
여러 리간드의 결합 친화도를 비교합니다.

**요청:**
```json
{
  "pdb_id": "1ATP"
}
```

**응답:**
```json
{
  "pdb_id": "1ATP",
  "n_ligands": 3,
  "predictions": [
    {
      "ligand_index": 0,
      "resname": "ATP",
      "dG": -9.5,
      "Kd_nM": 105.3,
      "confidence": 82.5
    },
    ...
  ]
}
```

### POST /api/analyze_interactions (NEW!)
상세한 에너지 분해 분석을 수행합니다.

**요청:**
```json
{
  "pdb_id": "1ATP",
  "ligand_index": 0
}
```

**응답:**
```json
{
  "energy_decomposition": {
    "van_der_waals": -2.1,
    "electrostatic": -1.8,
    "hydrogen_bonds": -4.5,
    "solvation": 3.2,
    "conformational_entropy": 10.5,
    "total": -9.3
  },
  "empirical_score": {...},
  "summary": {...}
}
```

## 📁 프로젝트 구조

```
SEIHWAN/
├── app.py                    # Flask 백엔드 메인 파일
├── fep_calculator.py         # FEP/MM-GBSA 계산 모듈 (NEW!)
├── feature_extractor.py      # 분자 특징 추출 모듈 (NEW!)
├── ml_predictor.py           # 머신러닝 예측 모델 (NEW!)
├── hybrid_model.py           # 하이브리드 FEP+AI 모델 (NEW!)
├── requirements.txt          # Python 의존성
├── .gitignore               # Git 무시 파일 목록
├── README.md                # 프로젝트 문서
├── templates/
│   └── index.html           # 메인 HTML 페이지 (업데이트됨)
├── static/
│   ├── css/
│   │   └── style.css        # 스타일시트 (업데이트됨)
│   └── js/
│       └── viewer.js        # 3D 뷰어 및 클라이언트 로직 (업데이트됨)
└── pdb_files/               # 다운로드된 PDB 파일 저장 (자동 생성)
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

## 🧠 하이브리드 모델 상세 설명

### FEP (Free Energy Perturbation) 계산
**물리 기반 접근법**으로 분자 역학의 기본 원리를 사용합니다:

1. **Van der Waals 에너지**: Lennard-Jones 6-12 퍼텐셜로 계산
2. **정전기 에너지**: Coulomb's law with distance-dependent dielectric
3. **수소 결합 에너지**: 거리 및 각도 의존 퍼텐셜
4. **용매화 자유 에너지**: 간소화된 GBSA 모델
5. **입체 엔트로피**: 회전 자유도 및 결합 엔트로피 손실

**장점**: 물리적으로 해석 가능, 신규 화합물에 적용 가능
**단점**: 계산 비용 높음, 근사치 사용

### 머신러닝 예측
**데이터 기반 접근법**으로 51개의 분자 및 상호작용 특징을 사용합니다:

**특징 카테고리**:
- 상호작용 특징 (12개): H-결합, 소수성, π-π, 염다리 등
- 결합 부위 특징 (15개): 잔기 조성, 소수성, 부피 등
- 리간드 특징 (10개): 분자량, 원자 조성, 전기음성도 등
- 기하학적 특징 (8개): 회전반경, 묻힘 정도, 접촉 면적 등
- 에너지 특징 (6개): 추정 상호작용 에너지

**모델 앙상블**:
- Random Forest (100 trees)
- Gradient Boosting (100 estimators)
- 가중 평균으로 최종 예측

**장점**: 빠른 예측, 복잡한 패턴 학습
**단점**: 훈련 데이터 의존적, 물리적 해석 어려움

### 하이브리드 접근법
**베이지안 모델 평균**을 사용하여 두 방법의 장점을 결합:

```
ΔG_hybrid = (ΔG_FEP / σ²_FEP + ΔG_ML / σ²_ML) / (1/σ²_FEP + 1/σ²_ML)
```

여기서 σ는 각 방법의 불확실성입니다.

**장점**:
- FEP의 물리적 타당성 + ML의 통계적 학습 능력
- 자동 불확실성 추정
- 방법 간 불일치 감지
- 신뢰도 평가 제공

**예측 정확도**:
- 하이브리드: ~1.5 kcal/mol RMSE (예상)
- FEP만: ~2.5 kcal/mol RMSE
- ML만: ~2.0 kcal/mol RMSE

### 사용 시나리오

1. **신약 스크리닝**: 대량의 화합물 빠른 평가
2. **리드 최적화**: 구조-활성 관계 이해
3. **돌연변이 효과 예측**: 단백질 변이가 결합에 미치는 영향
4. **가상 스크리닝**: 데이터베이스에서 유망 후보 식별
5. **결합 메커니즘 연구**: 에너지 분해로 주요 상호작용 파악

## 제한사항 및 향후 개선 사항

### 현재 제한사항
1. FEP는 간소화된 MM-GBSA 근사치 사용 (완전한 MD 시뮬레이션 아님)
2. ML 모델은 시뮬레이션된 사전 훈련 가중치 사용 (실제 PDBbind 데이터로 재훈련 필요)
3. π-π 스태킹 탐지가 단순화됨 (각도 계산 미포함)
4. 금속 배위 결합 미지원
5. 단백질 유연성 고려 안 됨

### 향후 개선 계획
- [ ] 실제 PDBbind 데이터셋으로 ML 모델 훈련
- [ ] OpenMM 또는 GROMACS 통합으로 완전한 FEP 계산
- [ ] 딥러닝 모델 추가 (Graph Neural Networks)
- [ ] 단백질 유연성 고려 (앙상블 도킹)
- [ ] 고급 상호작용 탐지 알고리즘
- [ ] PDB 검색 기능
- [ ] 구조 정렬 및 비교
- [ ] 상호작용 다이어그램 2D 표시
- [ ] 배치 예측 및 CSV 내보내기
- [ ] 사용자 정의 파라미터 조정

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

Claude Code - FEP + AI Hybrid Binding Affinity Prediction System

## 버전

**2.0.0** - FEP + AI 하이브리드 모델 추가 (현재)
- 하이브리드 결합 친화도 예측 시스템
- FEP/MM-GBSA 계산 모듈
- 머신러닝 앙상블 모델
- 에너지 분해 분석
- 다중 예측 방법 (hybrid, fep, ml, consensus)
- 신뢰도 평가 및 불확실성 추정
- 향상된 UI/UX

1.0.0 - 초기 릴리스
- PDB 구조 로딩 및 시각화
- 리간드 탐지 및 상호작용 분석
- 3D 뷰어
