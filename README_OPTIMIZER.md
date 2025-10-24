# AI 기반 자동화 리드 최적화 시스템

활성, ADMET, 합성 용이성을 동시 최적화하는 반복적 분자 설계 플랫폼

## 프로젝트 개요

이 시스템은 약물 발견(Drug Discovery) 과정에서 리드 화합물(Lead Compound)을 최적화하는 AI 기반 자동화 워크플로우를 제공합니다. 다목적 최적화(Multi-Objective Optimization)를 통해 생물학적 활성, ADMET 특성, 합성 용이성을 동시에 개선합니다.

## 주요 기능

### 1. 분자 생성 및 변환 (Molecule Generator)
- **구조 변환**: 치환기 추가/제거, 원자 교체, 고리 변형
- **유사체 생성**: 입력 분자로부터 구조적 유사체 자동 생성
- **프래그먼트 재조합**: BRICS 분해를 통한 새로운 분자 생성
- **약물 유사성 필터**: Lipinski's Rule of Five 기반 검증

### 2. ADMET 예측 (ADMET Predictor)
- **흡수(Absorption)**:
  - 경구 생체이용률 예측
  - Caco-2 투과성
  - 인간 장 흡수율
- **분포(Distribution)**:
  - 혈액-뇌 장벽(BBB) 투과성
  - 혈장 단백질 결합
  - P-당단백질 기질 예측
- **대사(Metabolism)**:
  - CYP450 상호작용
  - 대사 안정성
- **배설(Excretion)**:
  - 신장 청소율
  - 반감기 예측
- **독성(Toxicity)**:
  - 구조적 독성 경고
  - AMES 돌연변이 유발성
  - hERG 심독성 위험
  - 간독성 평가

### 3. 합성 용이성 평가 (Synthetic Accessibility)
- **SA 점수**: 1-10 척도 (1=쉬움, 10=어려움)
- **복잡도 분석**: 분자 크기, 고리 시스템, 입체화학
- **역합성 분석**: 예상 합성 단계 수 계산
- **합성 전략 추천**: 선형, 수렴, 다단계 합성 전략

### 4. 활성 예측 (Activity Predictor)
- **분자 지문**: Morgan, MACCS, Topological fingerprints
- **유사성 기반 예측**: Tanimoto/Dice 유사도
- **QED 점수**: 약물 유사성 정량적 평가
- **결합 친화도 예측**: 표적 단백질 결합 예측
- **QSAR 모델링**: Random Forest 기반 활성 예측

### 5. 다목적 최적화 엔진
- **유전 알고리즘**: 토너먼트 선택, 엘리트주의
- **가중 점수**: 목표별 가중치 조절
- **파레토 최적화**: 비지배 해 집합 계산
- **다양성 유지**: 구조적 다양성 보존

### 6. 통합 워크플로우 (Lead Optimizer)
- **반복적 최적화**: 세대별 분자 진화
- **실시간 모니터링**: 진행 상황 추적
- **상세 분석**: 상위 분자 종합 평가
- **결과 내보내기**: JSON, CSV, TXT 형식

## 시스템 아키텍처

```
SEIHWAN/
├── app.py                          # Flask 웹 애플리케이션
├── modules/
│   ├── __init__.py
│   ├── molecule_generator.py      # 분자 생성 및 변환
│   ├── admet_predictor.py         # ADMET 특성 예측
│   ├── synthetic_accessibility.py # 합성 용이성 평가
│   ├── activity_predictor.py      # 생물학적 활성 예측
│   ├── optimization_engine.py     # 다목적 최적화 엔진
│   └── lead_optimizer.py          # 워크플로우 통합
├── templates/
│   ├── index.html                 # PDB 뷰어 (기존)
│   └── optimizer.html             # 리드 최적화 UI
├── static/
│   ├── css/
│   └── js/
└── requirements.txt
```

## 기술 스택

### Backend
- **Python 3.8+**
- **Flask**: 웹 프레임워크
- **RDKit**: 화학정보학 라이브러리
- **scikit-learn**: 머신러닝 모델
- **NumPy/SciPy**: 수치 계산
- **DEAP/pymoo**: 최적화 알고리즘

### Frontend
- **HTML5/CSS3/JavaScript**
- **Responsive Design**: 모바일/데스크톱 지원

## 설치 방법

### 1. 저장소 클론
```bash
git clone <repository-url>
cd SEIHWAN
```

### 2. 가상환경 생성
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

**참고**: RDKit 설치가 실패하는 경우:
```bash
conda install -c conda-forge rdkit
```

## 실행 방법

### 개발 서버 실행
```bash
python app.py
```

서버가 시작되면 브라우저에서 접속:
- PDB 뷰어: `http://localhost:5000`
- 리드 최적화: `http://localhost:5000/optimizer`

## 사용 방법

### 1. 단일 분자 분석
1. "단일 분석" 탭 선택
2. SMILES 문자열 입력 (예: `CC(=O)OC1=CC=CC=C1C(=O)O` - Aspirin)
3. "분자 분석" 버튼 클릭
4. 결과 확인:
   - 분자 특성 (MW, LogP, HBD/HBA)
   - ADMET 점수
   - 합성 용이성
   - QED 점수

### 2. 유사체 생성
1. SMILES 입력
2. "유사체 생성" 버튼 클릭
3. 생성된 유사체 목록 확인
4. 각 유사체 분석 가능

### 3. 리드 최적화
1. "최적화" 탭 선택
2. 시드 분자 입력 (여러 개 가능, 한 줄에 하나씩)
3. 최적화 파라미터 설정:
   - Population Size: 세대당 분자 수 (기본: 30)
   - Generations: 진화 세대 수 (기본: 5)
   - Neighbors/Gen: 세대당 생성할 이웃 수 (기본: 5)
4. "최적화 시작" 버튼 클릭
5. 결과 확인:
   - 평가된 분자 수
   - 최고 점수
   - 상위 분자 목록

## API 엔드포인트

### 분자 분석
```http
POST /api/analyze_molecule
Content-Type: application/json

{
  "smiles": "CC(=O)OC1=CC=CC=C1C(=O)O"
}
```

### 유사체 생성
```http
POST /api/generate_analogs
Content-Type: application/json

{
  "smiles": "CC(=O)OC1=CC=CC=C1C(=O)O",
  "n_analogs": 10
}
```

### 최적화 시작
```http
POST /api/start_optimization
Content-Type: application/json

{
  "seed_molecules": ["SMILES1", "SMILES2"],
  "population_size": 30,
  "n_generations": 5,
  "n_neighbors": 5
}
```

### 최적화 결과 조회
```http
GET /api/optimization_results/{job_id}
```

### 분자 비교
```http
POST /api/compare_molecules
Content-Type: application/json

{
  "smiles_list": ["SMILES1", "SMILES2", "SMILES3"]
}
```

## 예제

### Python에서 직접 사용
```python
from modules.lead_optimizer import LeadOptimizer

# 설정
config = {
    'population_size': 50,
    'n_generations': 10,
    'n_neighbors': 5,
    'seed': 42
}

# 시드 분자
seed_molecules = [
    'CC(=O)OC1=CC=CC=C1C(=O)O',  # Aspirin
    'CC(C)Cc1ccc(cc1)C(C)C(=O)O',  # Ibuprofen
]

# 최적화 실행
optimizer = LeadOptimizer(config)
results = optimizer.optimize(seed_molecules)

# 결과 출력
print(optimizer.get_optimization_summary())

# 최고 분자 확인
best_molecules = optimizer.get_best_molecules(n=10)
for i, mol in enumerate(best_molecules, 1):
    print(f"{i}. {mol['smiles']} - Score: {mol['overall_score']}")
```

## 최적화 전략

### 기본 목표 함수
1. **활성 (Activity)**: 가중치 3.0
   - QED 점수
   - 결합 친화도
   - 유사성 기반 예측

2. **ADMET**: 가중치 2.0
   - 흡수, 분포, 대사, 배설, 독성 종합
   - Lipinski 규칙 준수
   - 독성 경고 최소화

3. **합성 용이성**: 가중치 1.5
   - SA 점수 (낮을수록 좋음)
   - 복잡도 최소화
   - 입체화학 단순화

4. **약물 유사성**: 가중치 1.0
   - QED 점수
   - 물리화학적 특성
   - 약물 공간 준수

### 최적화 알고리즘
- **선택**: 토너먼트 선택 (크기 5)
- **변이**: 구조 변환 (30% 확률)
- **교차**: 프래그먼트 재조합 (50% 확률)
- **엘리트주의**: 상위 10% 유지

## 성능 고려사항

### 계산 복잡도
- 단일 분자 분석: ~1초
- 유사체 생성 (10개): ~2-3초
- 최적화 (5세대, 30분자): ~2-5분

### 최적화 팁
1. 적은 세대로 시작 (5-10세대)
2. Population size는 20-50 추천
3. 시드 분자는 구조적으로 다양하게
4. 고성능 필요 시 병렬 처리 고려

## 제한사항 및 주의사항

### 현재 제한사항
1. **ADMET 예측**: 규칙 기반 (실제 실험 데이터 필요)
2. **활성 예측**: 학습된 모델 없이 일반적 추정
3. **합성 예측**: 단순화된 SA 점수
4. **계산 속도**: 대규모 최적화는 시간 소요

### 사용 시 주의사항
1. 예측 결과는 **참고용**이며 실험적 검증 필수
2. 특정 타겟에 대한 활성은 별도 QSAR 모델 필요
3. 합성 용이성은 실제 합성 경험과 다를 수 있음
4. ADMET 예측은 실험실 테스트로 확인 필요

## 향후 개선 계획

- [ ] 실제 QSAR 모델 통합 (ChEMBL 데이터)
- [ ] 분자 도킹 통합 (AutoDock Vina)
- [ ] 딥러닝 기반 생성 모델 (VAE, GAN)
- [ ] 베이지안 최적화 옵션
- [ ] 비동기 작업 처리 (Celery)
- [ ] 결과 시각화 개선 (그래프, 히트맵)
- [ ] 3D 구조 시각화 통합
- [ ] 데이터베이스 저장 (최적화 히스토리)
- [ ] 사용자 맞춤 목표 함수
- [ ] 배치 최적화 지원

## 참고 자료

### 논문 및 문헌
- **SA Score**: Ertl, P., & Schuffenhauer, A. (2009). Estimation of synthetic accessibility score of drug-like molecules based on molecular complexity and fragment contributions. *Journal of Cheminformatics*, 1(1), 8.
- **QED**: Bickerton, G. R., et al. (2012). Quantifying the chemical beauty of drugs. *Nature Chemistry*, 4(2), 90-98.
- **Lipinski's Rule**: Lipinski, C. A., et al. (1997). Experimental and computational approaches to estimate solubility and permeability in drug discovery and development settings. *Advanced Drug Delivery Reviews*, 23(1-3), 3-25.

### 도구 및 라이브러리
- [RDKit Documentation](https://www.rdkit.org/docs/)
- [ChEMBL Database](https://www.ebi.ac.uk/chembl/)
- [PubChem](https://pubchem.ncbi.nlm.nih.gov/)
- [ZINC Database](https://zinc.docking.org/)

## 라이선스

MIT License

## 기여

이슈 제출 및 풀 리퀘스트 환영합니다!

## 개발자

Claude Code - AI-based Lead Optimization System

## 버전

2.0.0 - AI 리드 최적화 시스템 통합

---

**면책 조항**: 이 소프트웨어는 연구 및 교육 목적으로 제공됩니다. 예측 결과는 실험적 검증이 필요하며, 실제 약물 개발에 사용하기 전에 전문가의 검토가 필요합니다.
