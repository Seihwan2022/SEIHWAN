# 펩타이드 3D 구조 예측 및 안정성 최적화 통합 AI

AlphaFold 변형 모델(ESMFold)과 분자동역학 시뮬레이션을 결합한 치료용 펩타이드 설계 시스템

## 개요

이 프로젝트는 펩타이드 서열로부터 3D 구조를 예측하고, 분자동역학 시뮬레이션을 통해 안정성을 분석하며, 최적화 알고리즘을 사용하여 치료용 펩타이드를 설계하는 통합 AI 시스템입니다.

## 주요 기능

### 1. 펩타이드 3D 구조 예측
- **ESMFold API**: Meta의 ESMFold를 사용한 고정밀도 구조 예측 (400 잔기까지)
- **확장 구조 생성**: 빠른 프로토타이핑을 위한 선형 구조 생성
- **구조 품질 평가**: 예측 신뢰도 및 2차 구조 분석

### 2. 분자동역학 시뮬레이션
- **에너지 최소화**: 구조의 에너지를 최소화하여 안정한 형태 도출
- **MD 시뮬레이션**: 간소화된 Langevin 동역학 시뮬레이션
- **안정성 분석**:
  - RMSD (Root Mean Square Deviation): 구조 변화 측정
  - RMSF (Root Mean Square Fluctuation): 잔기별 유연성
  - Radius of Gyration: 구조 컴팩트성
  - 에너지 프로파일: 시간에 따른 에너지 변화

### 3. 펩타이드 안정성 분석
- **물리화학적 특성**:
  - 소수성 (Hydrophobicity)
  - 전하 분포 (Charge distribution)
  - 소수성 모멘트 (Hydrophobic moment)
- **2차 구조 성향**: 헬릭스/시트 형성 경향성
- **응집 성향**: 소수성 클러스터 기반 응집 위험도 평가
- **치료 효과 예측**:
  - 세포 투과력
  - 단백질분해 안정성

### 4. 서열 최적화
- **단일 돌연변이 스캐닝**: 모든 위치에서 가능한 돌연변이 평가
- **반복 최적화**: 점진적 개선을 통한 최적 서열 탐색
- **다중 목표 최적화**:
  - 안정성 (Stability)
  - 치료 효과 (Therapeutic potential)
  - 헬릭스 형성 (Helix formation)

### 5. 신규 펩타이드 설계
- **항균 펩타이드**: 양전하 및 양친매성 설계
- **세포 투과 펩타이드**: 높은 양전하 밀도
- **안정적 펩타이드**: 헬릭스 형성 및 낮은 응집성

## 시스템 아키텍처

```
┌─────────────────────────────────────────────────────────────┐
│                     웹 인터페이스 (Flask)                      │
│  - 구조 예측 & 분석  - 서열 최적화  - 신규 펩타이드 설계      │
└─────────────────────────────────────────────────────────────┘
                              │
        ┌─────────────────────┼─────────────────────┐
        │                     │                     │
┌───────▼────────┐  ┌─────────▼────────┐  ┌────────▼────────┐
│  구조 예측 모듈  │  │  분자동역학 모듈  │  │  최적화 모듈     │
│                │  │                  │  │                 │
│ - ESMFold API  │  │ - 에너지 최소화   │  │ - 서열 분석      │
│ - 확장 구조    │  │ - MD 시뮬레이션   │  │ - 돌연변이 제안  │
│ - 2차 구조     │  │ - RMSD/RMSF      │  │ - 신규 설계      │
└────────────────┘  └──────────────────┘  └─────────────────┘
```

## 설치 및 실행

### 1. 필수 요구사항
```bash
Python 3.8+
```

### 2. 설치
```bash
# 저장소 클론
git clone <repository-url>
cd SEIHWAN

# 가상환경 생성 (권장)
python -m venv venv
source venv/bin/activate  # Linux/Mac
# 또는
venv\Scripts\activate     # Windows

# 의존성 설치
pip install -r requirements.txt
```

### 3. 실행
```bash
python app.py
```

브라우저에서 접속:
- PDB 뷰어: `http://localhost:5000/`
- 펩타이드 AI: `http://localhost:5000/peptide`

## 사용 방법

### 구조 예측 및 분석

1. **서열 입력**
   - 단일 문자 아미노산 코드 입력 (예: GIGKFLHSAKKF)
   - ESMFold 사용 여부 선택
     - 체크: 온라인 ESMFold API 사용 (느리지만 정확)
     - 미체크: 빠른 확장 구조 생성

2. **완전 분석 실행**
   - 자동으로 다음 단계 수행:
     - 3D 구조 예측
     - 서열 특성 분석
     - MD 시뮬레이션
     - 최적화 제안 생성

3. **결과 확인**
   - 3D 구조 시각화
   - 물리화학적 특성
   - 에너지 및 안정성 지표
   - RMSF (잔기별 유연성)
   - 최적화 제안

### 서열 최적화

1. **서열 및 목표 설정**
   - 최적화할 서열 입력
   - 최적화 목표 선택 (안정성/치료효과/헬릭스)
   - 최대 반복 횟수 설정

2. **최적화 실행**
   - 반복적으로 유익한 돌연변이 적용
   - 실시간 진행 상황 표시

3. **결과 분석**
   - 원본 vs 최적화 서열 비교
   - 특성 변화 확인
   - 최적화 과정 그래프

### 신규 펩타이드 설계

1. **설계 파라미터 설정**
   - 원하는 펩타이드 길이
   - 설계 목표 (항균/세포투과/안정)

2. **설계 실행**
   - AI가 자동으로 최적 서열 생성

3. **결과 평가**
   - 설계된 서열 확인
   - 특성 분석

## API 엔드포인트

### 1. 구조 예측
```http
POST /api/predict_peptide
Content-Type: application/json

{
  "sequence": "GIGKFLHSAKKF",
  "use_esm": true
}
```

### 2. MD 시뮬레이션
```http
POST /api/simulate_dynamics
Content-Type: application/json

{
  "pdb_content": "ATOM...",
  "n_steps": 100,
  "temperature": 300.0
}
```

### 3. 서열 분석
```http
POST /api/analyze_sequence
Content-Type: application/json

{
  "sequence": "GIGKFLHSAKKF"
}
```

### 4. 서열 최적화
```http
POST /api/optimize_peptide
Content-Type: application/json

{
  "sequence": "GIGKFLHSAKKF",
  "max_iterations": 10,
  "target_property": "stability"
}
```

### 5. 돌연변이 제안
```http
POST /api/suggest_mutations
Content-Type: application/json

{
  "sequence": "GIGKFLHSAKKF",
  "n_suggestions": 5
}
```

### 6. 신규 펩타이드 설계
```http
POST /api/design_peptide
Content-Type: application/json

{
  "length": 10,
  "target": "antimicrobial"
}
```

### 7. 완전 분석
```http
POST /api/full_analysis
Content-Type: application/json

{
  "sequence": "GIGKFLHSAKKF",
  "use_esm": false,
  "n_md_steps": 50
}
```

## 프로젝트 구조

```
SEIHWAN/
├── app.py                           # Flask 메인 애플리케이션
├── peptide_structure_prediction.py  # 구조 예측 모듈
├── molecular_dynamics.py            # MD 시뮬레이션 모듈
├── peptide_optimizer.py             # 최적화 및 설계 모듈
├── requirements.txt                 # Python 의존성
├── README.md                        # PDB 뷰어 문서
├── PEPTIDE_AI_README.md            # 펩타이드 AI 문서 (이 파일)
├── templates/
│   ├── index.html                  # PDB 뷰어 페이지
│   └── peptide.html                # 펩타이드 AI 페이지
├── static/
│   ├── css/
│   │   ├── style.css               # PDB 뷰어 스타일
│   │   └── peptide.css             # 펩타이드 AI 스타일
│   └── js/
│       ├── viewer.js               # PDB 뷰어 로직
│       └── peptide.js              # 펩타이드 AI 로직
└── pdb_files/                      # PDB 파일 캐시
```

## 예제 펩타이드

### 항균 펩타이드
```
GIGKFLHSAKKF
- 양전하 잔기 (K, K, K)
- 소수성 잔기 (I, F, L, A, F)
- 양친매성 구조
```

### 세포 투과 펩타이드 (CPP)
```
GRKKRRQRRR
- 높은 양전하 밀도
- 아르기닌 풍부
- HIV-TAT 유사 서열
```

### 소수성 펩타이드
```
AVILMVWGFA
- 높은 소수성
- 헬릭스 형성 경향
- 막 통과 가능성
```

## 기술적 세부사항

### 구조 예측

#### ESMFold
- **URL**: https://api.esmatlas.com/foldSequence/v1/pdb/
- **제한**: 400 잔기까지
- **장점**: 고정밀도 구조 예측
- **단점**: 온라인 API 필요, 느림

#### 확장 구조
- **방법**: 선형 백본 구조 생성
- **Cα 간격**: 3.8 Å
- **장점**: 즉시 생성, 오프라인 가능
- **단점**: 실제 폴딩 반영 안 함

### 분자동역학

#### 에너지 계산
```python
E_total = E_bond + E_vdw + E_hydrophobic

E_bond = k_bond × (r - r_0)²
E_vdw = ε × ((σ/r)¹² - 2(σ/r)⁶)  # Lennard-Jones
E_hydrophobic = -1.0 (for hydrophobic pairs within 8Å)
```

#### 안정성 지표
- **RMSD**: 구조 변화 측정
  ```
  RMSD = √(1/N Σ |r_i - r_i'|²)
  ```
- **RMSF**: 잔기별 유연성
  ```
  RMSF_i = √(1/T Σ |r_i(t) - <r_i>|²)
  ```
- **Rg**: 회전반경 (구조 컴팩트성)
  ```
  Rg = √(1/N Σ |r_i - r_center|²)
  ```

### 안정성 점수

#### Kyte-Doolittle 소수성 척도
```python
hydrophobicity = {
    'I': 4.5, 'V': 4.2, 'L': 3.8, 'F': 2.8, 'C': 2.5,
    'M': 1.9, 'A': 1.8, 'G': -0.4, 'T': -0.7, 'S': -0.8,
    'W': -0.9, 'Y': -1.3, 'P': -1.6, 'H': -3.2, 'E': -3.5,
    'Q': -3.5, 'D': -3.5, 'N': -3.5, 'K': -3.9, 'R': -4.5
}
```

#### 2차 구조 성향
- **헬릭스 형성자**: M, A, L, E, K
- **시트 형성자**: V, I, Y, F, W
- **헬릭스 파괴자**: P, G

## 제한사항 및 향후 개선

### 현재 제한사항
1. **간소화된 MD**: 실제 MD 소프트웨어(GROMACS, AMBER) 대비 단순화
2. **용매 효과 미포함**: 명시적 물 분자 미고려
3. **전하-전하 상호작용**: 염다리 계산 미포함
4. **구조 예측 한계**: ESMFold는 단량체에 최적화

### 향후 개선 계획
- [ ] OpenMM 통합으로 실제 MD 시뮬레이션
- [ ] 암묵적 용매 모델 추가
- [ ] 염다리 및 금속 배위 계산
- [ ] 이량체/다량체 구조 예측
- [ ] 실험 데이터와의 검증
- [ ] 기계학습 기반 특성 예측 강화
- [ ] 펩타이드-단백질 도킹
- [ ] 약동학 (ADME) 예측

## 과학적 배경

### AlphaFold/ESMFold
- **AlphaFold2**: DeepMind의 혁신적 단백질 구조 예측 AI
- **ESMFold**: Meta의 경량화 버전, 언어 모델 기반
- **정확도**: CASP14에서 실험 구조 수준의 정확도 달성

### 분자동역학 시뮬레이션
- **원리**: 뉴턴 운동 방정식을 수치적으로 풀어 원자 운동 시뮬레이션
- **활용**: 단백질 폴딩, 약물 결합, 안정성 평가
- **한계**: 계산 비용 높음, 시간 척도 제한

### 치료용 펩타이드
- **장점**: 높은 특이성, 낮은 독성, 생분해성
- **단점**: 낮은 안정성, 세포 투과력, 단백질분해
- **설계 전략**: 안정화 (D-아미노산, 고리화), 세포 투과 증진

## 참고 문헌

1. **ESMFold**: Lin et al. "Evolutionary-scale prediction of atomic-level protein structure with a language model." Science (2023)
2. **AlphaFold2**: Jumper et al. "Highly accurate protein structure prediction with AlphaFold." Nature (2021)
3. **MD 시뮬레이션**: Hollingsworth & Dror. "Molecular Dynamics Simulation for All." Neuron (2018)
4. **펩타이드 설계**: Fosgerau & Hoffmann. "Peptide therapeutics: current status and future directions." Drug Discovery Today (2015)

## 라이선스

MIT License

## 기여

이슈 및 풀 리퀘스트를 환영합니다!

## 개발자

Claude Code - Peptide Structure AI

## 버전

1.0.0 - 초기 릴리스 (2025)
