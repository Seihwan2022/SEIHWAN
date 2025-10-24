# 천연물 유래 약물 스캐폴드 발굴 AI

**Natural Product Drug Scaffold Discovery with Artificial Intelligence**

천연물 데이터베이스에서 약물성(druggability)이 높은 신규 골격 구조를 탐색하는 AI 시스템

---

## 프로젝트 개요

이 프로젝트는 천연물 화합물 데이터베이스를 분석하여 약물 개발에 적합한 신규 분자 스캐폴드를 발굴하는 AI 기반 시스템입니다.

### 주요 기능

1. **천연물 데이터베이스 통합**
   - COCONUT Database 지원
   - PubChem Natural Products 지원
   - SMILES 파일 직접 로드

2. **약물성 평가 (Druggability Analysis)**
   - Lipinski's Rule of Five 평가
   - Veber's Rule (경구 생체이용률)
   - QED (Quantitative Estimate of Drug-likeness)
   - Synthetic Accessibility Score
   - PAINS (Pan Assay Interference Compounds) 필터

3. **스캐폴드 분석 (Scaffold Analysis)**
   - Bemis-Murcko 스캐폴드 추출
   - Generic 스캐폴드 분석
   - 스캐폴드 빈도 및 다양성 분석
   - 신규 스캐폴드 발굴

4. **신규성 평가 (Novelty Assessment)**
   - Tanimoto 유사도 계산
   - 기존 약물과의 구조 비교
   - 신규 화합물 식별

5. **AI 기반 예측**
   - Random Forest 분류/회귀 모델
   - XGBoost 모델 지원
   - 약물성 예측
   - 특징 중요도 분석

6. **대화형 웹 인터페이스**
   - 실시간 분자 시각화
   - 스캐폴드 구조 시각화
   - 통계 및 분석 결과 대시보드

---

## 기술 스택

### Backend
- **Python 3.8+**
- **Flask 3.0**: 웹 프레임워크
- **RDKit**: 화학정보학 라이브러리
- **scikit-learn**: 머신러닝
- **XGBoost**: 고성능 그래디언트 부스팅
- **Pandas**: 데이터 처리
- **NumPy**: 수치 계산

### Frontend
- **HTML5/CSS3**: 모던 웹 인터페이스
- **JavaScript (ES6+)**: 클라이언트 로직
- **Responsive Design**: 반응형 디자인

### Data Sources
- **COCONUT**: 천연물 데이터베이스
- **PubChem**: 화합물 데이터베이스
- **ChEMBL**: 약물 데이터 (옵션)

---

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

**참고**: RDKit 설치가 실패하는 경우, conda를 사용하세요:

```bash
conda install -c conda-forge rdkit
```

---

## 사용 방법

### 웹 애플리케이션 실행

```bash
python app_natural_products.py
```

서버가 시작되면 브라우저에서 다음 주소로 접속:
```
http://localhost:5000
```

### 모듈별 사용법

#### 1. 천연물 데이터 로드

```python
from natural_products.data_loader import NaturalProductLoader

loader = NaturalProductLoader()

# COCONUT 데이터베이스에서 로드
df = loader.search_coconut(limit=100)

# PubChem에서 로드
df = loader.load_pubchem_natural_products(limit=50)

# 지문 생성
df = loader.generate_fingerprints(df, 'morgan')
```

#### 2. 약물성 분석

```python
from natural_products.druggability import DruggabilityAnalyzer
from rdkit import Chem

analyzer = DruggabilityAnalyzer()

# 단일 분자 분석
mol = Chem.MolFromSmiles("CC(=O)Oc1ccccc1C(=O)O")  # Aspirin
result = analyzer.analyze_molecule(mol)

print(f"Druggability Score: {result['druggability_score']}")
print(f"QED: {result['qed']}")
print(f"RO5 Pass: {result['ro5_pass']}")

# 데이터프레임 전체 분석
df = analyzer.analyze_dataframe(df)

# 약물 유사 화합물 필터링
drug_like = analyzer.filter_drug_like(df, min_qed=0.5)
```

#### 3. 스캐폴드 분석

```python
from natural_products.scaffold_analysis import ScaffoldAnalyzer

scaffold_analyzer = ScaffoldAnalyzer()

# 스캐폴드 추출
df = scaffold_analyzer.extract_scaffolds_from_dataframe(df, 'bemis_murcko')

# 스캐폴드 빈도 분석
scaffold_counts = scaffold_analyzer.count_scaffolds(df, 'bemis_murcko')

# 다양성 분석
diversity = scaffold_analyzer.get_scaffold_diversity(df, 'bemis_murcko')

# 신규 스캐폴드 발굴
novel_scaffolds = scaffold_analyzer.find_novel_scaffolds(
    df, reference_df, 'bemis_murcko', min_frequency=2
)
```

#### 4. 신규성 평가

```python
from natural_products.novelty_checker import NoveltyChecker

# 참조 분자 (알려진 약물) 준비
reference_mols = [...]  # 알려진 약물 분자 리스트

checker = NoveltyChecker(reference_molecules=reference_mols)

# 신규성 평가
mol = Chem.MolFromSmiles("...")
novelty = checker.classify_novelty(mol, threshold=0.5)

print(f"Novelty Class: {novelty['novelty_class']}")
print(f"Max Similarity: {novelty['max_similarity']}")

# 데이터프레임 분석
df = checker.analyze_novelty_dataframe(df, threshold=0.5)
novel_df = checker.find_novel_molecules(df, min_novelty_score=0.6)
```

#### 5. AI 모델 학습 및 예측

```python
from natural_products.ml_predictor import MLPredictor

predictor = MLPredictor(model_type='random_forest')

# 데이터 준비 (약물성 점수로 이진 분류)
df['is_drug_like'] = (df['druggability_score'] >= 0.5).astype(int)
X, y = predictor.prepare_dataset(df, target_column='is_drug_like')

# 모델 학습
results = predictor.train_classifier(X, y)
print(f"Accuracy: {results['accuracy']}")
print(f"AUC: {results['auc']}")

# 예측
mol = Chem.MolFromSmiles("CC(=O)Oc1ccccc1C(=O)O")
prediction = predictor.predict(mol)
print(f"Drug-likeness probability: {prediction}")

# 특징 중요도
importance = predictor.get_feature_importance(top_n=10)
print(importance)

# 모델 저장/로드
predictor.save_model('models/druggability_model.pkl')
predictor.load_model('models/druggability_model.pkl')
```

---

## API 엔드포인트

### POST /api/load_natural_products
천연물 데이터 로드

**요청:**
```json
{
  "source": "coconut",
  "limit": 50
}
```

**응답:**
```json
{
  "success": true,
  "count": 50,
  "source": "coconut",
  "cache_file": "natural_products_coconut_50.csv",
  "compounds": [...]
}
```

### POST /api/analyze_druggability
약물성 분석

**요청:**
```json
{
  "cache_file": "natural_products_coconut_50.csv",
  "min_qed": 0.5,
  "max_violations": 1
}
```

**응답:**
```json
{
  "success": true,
  "result_file": "druggability_results_20231124_120000.csv",
  "statistics": {
    "total_compounds": 50,
    "drug_like_compounds": 35,
    "pass_rate": 70.0,
    "mean_qed": 0.65
  },
  "top_compounds": [...]
}
```

### POST /api/analyze_scaffolds
스캐폴드 분석

### POST /api/find_novel_scaffolds
신규 스캐폴드 발굴

### POST /api/analyze_single_molecule
단일 분자 분석

**요청:**
```json
{
  "smiles": "CC(=O)Oc1ccccc1C(=O)O"
}
```

---

## 프로젝트 구조

```
SEIHWAN/
├── natural_products/           # 핵심 라이브러리
│   ├── __init__.py
│   ├── data_loader.py         # 천연물 데이터 로더
│   ├── druggability.py        # 약물성 분석기
│   ├── scaffold_analysis.py   # 스캐폴드 분석기
│   ├── novelty_checker.py     # 신규성 평가기
│   └── ml_predictor.py        # AI 예측 모델
│
├── templates/
│   └── natural_products.html  # 웹 인터페이스
│
├── static/                     # 정적 파일 (CSS, JS, 이미지)
│
├── data/                       # 데이터 디렉토리
│   ├── natural_products/      # 캐시된 천연물 데이터
│   └── results/               # 분석 결과
│
├── models/                     # 학습된 ML 모델
│
├── app_natural_products.py    # Flask 애플리케이션
├── requirements.txt           # Python 의존성
├── README.md                  # 프로젝트 문서
└── .gitignore
```

---

## 주요 알고리즘 및 메트릭

### 1. Lipinski's Rule of Five
- 분자량 ≤ 500 Da
- LogP ≤ 5
- H-bond donors ≤ 5
- H-bond acceptors ≤ 10

### 2. QED (Quantitative Estimate of Drug-likeness)
- 0-1 범위의 약물 유사성 점수
- 분자 속성의 가중 조합

### 3. Bemis-Murcko Scaffold
- 분자의 핵심 골격 구조 추출
- 측쇄 제거, 고리 시스템 보존

### 4. Tanimoto Similarity
- 분자 지문 기반 유사도 계산
- Morgan fingerprints 사용

---

## 예제 사용 시나리오

### 시나리오 1: 천연물에서 약물 후보 발굴

```python
# 1. 천연물 로드
loader = NaturalProductLoader()
df = loader.search_coconut(limit=200)
df = loader.generate_fingerprints(df)

# 2. 약물성 분석
analyzer = DruggabilityAnalyzer()
df = analyzer.analyze_dataframe(df)
drug_like = analyzer.filter_drug_like(df, min_qed=0.6)

print(f"발견된 약물 유사 화합물: {len(drug_like)}개")

# 3. 상위 후보 출력
top_candidates = drug_like.nlargest(10, 'druggability_score')
print(top_candidates[['name', 'qed', 'druggability_score']])
```

### 시나리오 2: 신규 스캐폴드 발굴

```python
# 1. 데이터 로드
target_df = loader.search_coconut(limit=100)
reference_df = loader.search_coconut(limit=50)  # 알려진 약물

# 2. 스캐폴드 추출
scaffold_analyzer = ScaffoldAnalyzer()
target_df = scaffold_analyzer.extract_scaffolds_from_dataframe(target_df)

# 3. 신규 스캐폴드 발굴
novel = scaffold_analyzer.find_novel_scaffolds(
    target_df, reference_df, min_frequency=2
)

print(f"발견된 신규 스캐폴드: {len(novel)}개")

# 4. 시각화
img = scaffold_analyzer.visualize_scaffolds(novel, max_scaffolds=20)
img.save('novel_scaffolds.png')
```

---

## 성능 및 확장성

- **데이터 처리**: 최대 10,000개 화합물 동시 분석
- **메모리 효율**: 배치 처리 및 캐싱 지원
- **확장 가능**: 모듈식 아키텍처로 새로운 분석 기능 추가 용이

---

## 제한사항 및 향후 개선

### 현재 제한사항
1. COCONUT API 접근 제한으로 샘플 데이터 사용
2. SA Score 간소화 버전 사용
3. 3D 구조 분석 미지원

### 향후 개선 계획
- [ ] 실제 COCONUT API 통합
- [ ] 3D 구조 기반 약물성 평가
- [ ] 딥러닝 모델 (GNN, Transformer) 통합
- [ ] ADMET 속성 예측
- [ ] 분자 생성 모델 통합
- [ ] 다중 타겟 예측
- [ ] 클라우드 배포 지원

---

## 참고 자료

### 데이터베이스
- [COCONUT](https://coconut.naturalproducts.net/): 천연물 데이터베이스
- [PubChem](https://pubchem.ncbi.nlm.nih.gov/): 화합물 데이터베이스
- [ChEMBL](https://www.ebi.ac.uk/chembl/): 약물 활성 데이터베이스

### 라이브러리 및 도구
- [RDKit](https://www.rdkit.org/): 화학정보학 툴킷
- [scikit-learn](https://scikit-learn.org/): 머신러닝
- [Flask](https://flask.palletsprojects.com/): 웹 프레임워크

### 논문 및 방법론
- Lipinski, C. A. (1997). "Experimental and computational approaches to estimate solubility and permeability"
- Bemis, G. W., & Murcko, M. A. (1996). "The properties of known drugs"
- Bickerton, G. R., et al. (2012). "Quantifying the chemical beauty of drugs"

---

## 라이선스

MIT License

---

## 개발자

**Claude Code** - Natural Product Drug Scaffold Discovery AI

---

## 버전

**2.0.0** - 천연물 약물 스캐폴드 발굴 AI 시스템

### 변경 사항
- 천연물 데이터베이스 통합
- 약물성 평가 시스템
- 스캐폴드 분석 엔진
- 신규성 평가 모듈
- AI 기반 예측 모델
- 대화형 웹 인터페이스

---

## 문의 및 기여

이슈 및 기여는 GitHub repository를 통해 제출해주세요.

**이 프로젝트가 도움이 되셨다면 Star를 눌러주세요!** ⭐
