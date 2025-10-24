# 특허 회피 분자 생성형 AI (Patent-Avoidance Molecular Generative AI)

ADMET 특성을 복합적으로 고려하여 특허를 회피하는 신규 화합물을 생성하는 생성형 AI 시스템입니다.

## 주요 기능

### 1. 분자 생성 (Molecular Generation)
- **Fragment-based Generation**: 약물 유사 단편을 조합하여 새로운 분자 생성
- **Scaffold Hopping**: 기존 분자의 골격 구조를 변경하여 유사체 생성
- **Bioisosteric Replacement**: 생물학적 동등체를 사용한 구조 변형
- **Structure Modification**: 원자 추가/제거, 결합 변경을 통한 구조 변형

### 2. ADMET 예측 (ADMET Prediction)
포괄적인 약물학적 특성 예측:
- **Absorption (흡수)**
  - Caco-2 투과성
  - 경구 생체이용률
  - 수용해도 (ESOL 모델)
  - Lipinski's Rule of Five

- **Distribution (분포)**
  - 혈장 단백질 결합
  - 혈액뇌장벽(BBB) 투과성
  - 분포 부피

- **Metabolism (대사)**
  - CYP450 저해 가능성
  - 대사 안정성

- **Excretion (배설)**
  - 신장 제거율
  - 반감기 예측

- **Toxicity (독성)**
  - PAINS 필터
  - 반응성 관능기 검사
  - 돌연변이 유발성 예측

- **Drug-likeness (약물 유사성)**
  - Lipinski's Rule of Five
  - Veber's rules
  - QED (Quantitative Estimate of Druglikeness)

### 3. 특허 유사성 검사 (Patent Similarity Check)
- **Molecular Fingerprints**: ECFP4 (Morgan fingerprint) 기반
- **Tanimoto Coefficient**: 분자 유사도 계산
- **Patent Database**: 기존 특허 분자 데이터베이스와 비교
- **Similarity Threshold**: 사용자 정의 가능한 유사성 임계값

### 4. 다목적 최적화 (Multi-Objective Optimization)
- ADMET 점수와 특허 회피 점수를 동시 최적화
- 3가지 최적화 모드:
  - **균형 모드**: ADMET와 특허 회피를 균등하게 고려
  - **ADMET 우선**: 약물학적 특성을 우선적으로 최적화
  - **특허 회피 우선**: 특허 회피를 우선적으로 최적화

## 시스템 구조

```
patent_avoidance_ai/
├── app.py                      # Flask 백엔드 (PDB 뷰어 + 분자 생성 API)
├── molecular_generator.py      # 분자 생성 모듈
├── admet_predictor.py         # ADMET 예측 모듈
├── patent_checker.py          # 특허 유사성 검사 모듈
├── patent_avoidance_ai.py     # 통합 AI 시스템
├── patent_database.json       # 특허 분자 데이터베이스
├── requirements.txt           # Python 의존성
├── templates/
│   └── index.html            # 웹 인터페이스
└── static/
    ├── css/
    │   └── style.css        # 스타일시트
    └── js/
        ├── viewer.js        # PDB 뷰어 스크립트
        └── generator.js     # 분자 생성 인터페이스
```

## 설치 및 실행

### 1. 의존성 설치

```bash
pip install -r requirements.txt
```

주요 의존성:
- `rdkit`: 분자 조작 및 fingerprint 생성
- `tensorflow`: 딥러닝 모델 (향후 확장용)
- `scikit-learn`: 머신러닝 모델
- `flask`: 웹 서버
- `biopython`: PDB 구조 분석

### 2. 애플리케이션 실행

```bash
python app.py
```

서버가 `http://localhost:5000` 에서 실행됩니다.

### 3. 웹 인터페이스 사용
브라우저에서 `http://localhost:5000` 접속 후:
- **분자 생성 AI** 탭: 신규 분자 생성 및 평가
- **PDB 뷰어** 탭: 단백질-리간드 상호작용 분석

## API 엔드포인트

### 분자 생성
```http
POST /api/generate_molecules
Content-Type: application/json

{
  "template_smiles": "CC(=O)Oc1ccccc1C(=O)O",  // 선택사항
  "num_molecules": 10,
  "similarity_threshold": 0.85,
  "min_admet_score": 0.6,
  "optimize_for": "both"  // "admet", "patent", or "both"
}
```

### 분자 최적화
```http
POST /api/optimize_molecule
Content-Type: application/json

{
  "smiles": "CC(=O)Oc1ccccc1C(=O)O",
  "num_variants": 50,
  "num_final": 5
}
```

### 분자 평가
```http
POST /api/evaluate_molecule
Content-Type: application/json

{
  "smiles": "CC(=O)Oc1ccccc1C(=O)O"
}
```

### ADMET 예측
```http
POST /api/predict_admet
Content-Type: application/json

{
  "smiles": "CC(=O)Oc1ccccc1C(=O)O"
}
```

### 특허 유사성 검사
```http
POST /api/check_patent
Content-Type: application/json

{
  "smiles": "CC(=O)Oc1ccccc1C(=O)O",
  "similarity_threshold": 0.85
}
```

## Python API 사용 예제

### 1. 신규 분자 생성
```python
from patent_avoidance_ai import PatentAvoidanceAI

# AI 초기화
ai = PatentAvoidanceAI(
    patent_db_path="patent_database.json",
    similarity_threshold=0.85,
    min_admet_score=0.6
)

# 분자 생성
molecules = ai.generate_novel_molecules(
    template_smiles="CC(=O)Oc1ccccc1C(=O)O",  # 아스피린 템플릿
    num_candidates=100,
    num_final=10,
    optimize_for="both"
)

# 결과 확인
for mol in molecules:
    print(f"SMILES: {mol['smiles']}")
    print(f"Combined Score: {mol['combined_score']}")
    print(f"ADMET Score: {mol['admet_score']}")
    print(f"Patent Avoidance: {mol['patent_avoidance_score']}")
    print(f"Patent Safe: {mol['is_patent_safe']}")
    print()
```

### 2. 분자 최적화
```python
# 기존 분자 최적화
optimized = ai.optimize_molecule(
    smiles="CC(C)Cc1ccc(cc1)C(C)C(=O)O",  # 이부프로펜
    num_variants=50,
    num_final=5
)
```

### 3. 단일 분자 평가
```python
# 분자 평가
evaluation = ai.evaluate_molecule("CC(=O)Oc1ccccc1C(=O)O")

print(f"Overall Score: {evaluation['combined_score']}")
print(f"Recommendation: {evaluation['recommendation']}")
print(f"ADMET: {evaluation['admet']['overall_score']}")
print(f"Patent Safety: {evaluation['patent']['status']}")
```

### 4. 개별 모듈 사용

#### ADMET 예측
```python
from admet_predictor import ADMETPredictor

predictor = ADMETPredictor()
result = predictor.predict_all("CC(=O)Oc1ccccc1C(=O)O")

print(f"Absorption: {result['absorption']['score']}")
print(f"Distribution: {result['distribution']['score']}")
print(f"Metabolism: {result['metabolism']['score']}")
print(f"Excretion: {result['excretion']['score']}")
print(f"Toxicity: {result['toxicity']['score']}")
print(f"Drug-likeness: {result['druglikeness']['score']}")
```

#### 특허 검사
```python
from patent_checker import PatentChecker

checker = PatentChecker("patent_database.json")
result = checker.check_similarity("CC(=O)Oc1ccccc1C(=O)O")

print(f"Status: {result['status']}")
print(f"Max Similarity: {result['max_similarity']}")
print(f"Avoidance Score: {result['avoidance_score']}")

if result['similar_patents']:
    print(f"Similar Patents Found: {len(result['similar_patents'])}")
```

#### 분자 생성
```python
from molecular_generator import MolecularGenerator

generator = MolecularGenerator(seed=42)

# Fragment 기반 생성
molecules = generator.generate_from_fragments(num_molecules=10)

# Bioisosteric replacement
variants = generator.bioisosteric_replacement(
    "CC(=O)Oc1ccccc1C(=O)O",
    num_variants=10
)

# 구조 변형
modified = generator.modify_structure(
    "CC(=O)Oc1ccccc1C(=O)O",
    num_variants=10
)
```

## 특허 데이터베이스 관리

### 샘플 데이터베이스 생성
```python
from patent_checker import create_sample_patent_database

create_sample_patent_database("patent_database.json")
```

### 특허 추가
```python
from patent_checker import PatentChecker

checker = PatentChecker("patent_database.json")

checker.add_patent(
    smiles="CC(=O)Oc1ccccc1C(=O)O",
    patent_id="US-12345",
    patent_title="Novel anti-inflammatory compound",
    patent_date="2024-01-01"
)

checker.save_patents()
```

## 알고리즘 세부사항

### 1. 분자 생성 전략

#### Fragment-based Generation
- 약물 유사 단편 라이브러리에서 무작위 선택
- 링커 그룹으로 연결
- Lipinski's Rule of Five로 필터링

#### Scaffold Hopping
- Murcko 스캐폴드 추출
- 대체 스캐폴드로 교체
- 측쇄 보존

#### Bioisosteric Replacement
- 일반적인 생물학적 동등체 매핑:
  - 벤젠 ↔ 피리딘, 티오펜, 푸란
  - 카복실산 ↔ 아마이드, 설폰아마이드
  - 산소 ↔ 황, NH

### 2. ADMET 예측 모델

#### Rule-based Models
- Lipinski's Rule of Five
- Veber's rules
- ESOL solubility model
- BBB permeability model

#### Scoring System
각 ADMET 카테고리는 0-1 점수:
- ≥0.7: Good
- 0.5-0.7: Acceptable
- <0.5: Poor

전체 ADMET 점수는 가중 평균:
```python
overall = (
    absorption * 0.20 +
    distribution * 0.15 +
    metabolism * 0.15 +
    excretion * 0.10 +
    toxicity * 0.25 +
    druglikeness * 0.15
)
```

### 3. 특허 유사성 계산

#### Molecular Fingerprints
- ECFP4 (Extended Connectivity Fingerprints)
- Morgan fingerprint with radius=2
- 2048 bits

#### Tanimoto Coefficient
```
Tanimoto(A, B) = |A ∩ B| / |A ∪ B|
```

유사성 판정:
- ≥0.85: Too Similar (High Patent Risk)
- 0.75-0.85: Moderately Similar (Medium Risk)
- 0.5-0.75: Somewhat Similar (Low Risk)
- <0.5: Novel (Safe)

### 4. 다목적 최적화

#### Combined Score
```python
if optimize_for == "both":
    combined = admet_score * 0.5 + patent_avoidance * 0.5
elif optimize_for == "admet":
    combined = admet_score * 0.8 + patent_avoidance * 0.2
elif optimize_for == "patent":
    combined = admet_score * 0.3 + patent_avoidance * 0.7

if is_patent_safe:
    combined += 0.1  # 보너스
```

## 성능 최적화

### 분자 생성 최적화
- Fragment 조합: 빠른 생성 (초당 ~100개 분자)
- Structure modification: 중간 속도 (초당 ~50개)
- Scaffold hopping: 느림 (초당 ~20개)

### 특허 검사 최적화
- Fingerprint 사전 계산 및 캐싱
- NumPy 벡터화 연산
- 대규모 데이터베이스의 경우 인덱싱 권장

### ADMET 예측 최적화
- Rule-based 모델: 매우 빠름 (초당 ~1000개)
- 향후 ML 모델 통합 시 배치 처리 권장

## 제한사항 및 향후 개선

### 현재 제한사항
1. **Rule-based ADMET**: 머신러닝 모델이 아닌 규칙 기반
2. **간단한 생성 전략**: Transformer 기반 생성 모델 미사용
3. **제한된 특허 DB**: 실제 특허 데이터베이스와 연동 필요
4. **2D 구조만 고려**: 3D conformer 및 입체화학 미고려

### 향후 개선 계획
1. **Deep Learning 통합**
   - Transformer 기반 SMILES 생성
   - GNN 기반 ADMET 예측
   - VAE/GAN 기반 분자 생성

2. **3D 구조 고려**
   - Conformer 생성
   - 3D pharmacophore 매칭
   - Docking score 통합

3. **실제 특허 DB 연동**
   - USPTO, EPO 특허 데이터
   - PubChem, ChEMBL 통합
   - 자동 업데이트 시스템

4. **고급 ADMET 모델**
   - QSAR 모델
   - 실험 데이터 학습
   - Uncertainty quantification

## 참고문헌

### Molecular Generation
- BRICS: Breaking of Retrosynthetically Interesting Chemical Substructures
- Murcko Scaffolds: Bemis & Murcko (1996)

### ADMET Prediction
- Lipinski's Rule of Five: Lipinski et al. (2001)
- Veber's rules: Veber et al. (2002)
- ESOL: Delaney (2004)

### Molecular Similarity
- Tanimoto Coefficient: Jaccard similarity for molecular fingerprints
- ECFP: Rogers & Hahn (2010)

## 라이선스

이 프로젝트는 연구 및 교육 목적으로 제공됩니다.

## 문의

프로젝트 관련 문의사항이나 버그 리포트는 GitHub Issues를 통해 제출해주세요.

---

**주의사항**: 이 시스템은 연구 및 개발 목적의 도구입니다. 실제 약물 개발에 사용하기 전에 전문가의 검토가 필요하며, 생성된 분자에 대한 실험적 검증이 반드시 수행되어야 합니다. 특허 관련 사항은 전문 변리사의 자문을 받으시기 바랍니다.
