# ADMET 멀티태스크 학습 모델

통합 ADMET 예측 멀티태스크 학습 모델 - 흡수(Absorption), 분포(Distribution), 대사(Metabolism), 배설(Excretion), 독성(Toxicity)을 동시에 예측하는 단일 AI 시스템

## 개요

이 프로젝트는 약물 개발에서 중요한 ADMET 특성을 동시에 예측하는 멀티태스크 딥러닝 모델을 제공합니다. 단일 분자 구조(SMILES)로부터 5가지 핵심 약동학적 특성을 한 번에 예측할 수 있습니다.

### 주요 기능

- **멀티태스크 학습**: 5개의 ADMET 특성을 동시에 학습 및 예측
- **공유 인코더 아키텍처**: 분자 특징을 효율적으로 학습하는 공유 네트워크
- **다양한 분자 특징**: Morgan Fingerprints, Molecular Descriptors 사용
- **REST API 제공**: Flask 기반 웹 API로 쉬운 통합
- **배치 예측 지원**: 대량의 분자에 대한 효율적인 예측

## ADMET 예측 항목

### 1. Absorption (흡수)
- **Caco-2 투과성**: 장 흡수 능력
- **생체이용률**: 체내 이용 가능한 약물의 비율
- **수용해도**: 물에 대한 용해도

### 2. Distribution (분포)
- **혈장 단백질 결합률 (PPB)**: 혈액 단백질과의 결합 정도
- **뇌혈관장벽 투과 (BBB)**: 뇌로의 약물 전달 능력
- **분포 용적 (VDss)**: 체내 분포 정도

### 3. Metabolism (대사)
- **CYP450 효소 저해**: 5가지 주요 CYP 효소 저해 예측
  - CYP1A2, CYP2C9, CYP2C19, CYP2D6, CYP3A4

### 4. Excretion (배설)
- **반감기**: 약물 농도가 절반으로 감소하는 시간
- **청소율**: 단위 시간당 제거되는 약물의 양

### 5. Toxicity (독성)
- **hERG 저해**: 심장 독성 위험
- **간독성**: 간 손상 가능성
- **발암성**: 암 유발 가능성
- **AMES 돌연변이**: 유전자 돌연변이 유발성

## 설치

### 필수 요구사항

- Python 3.8 이상
- PyTorch 2.0 이상
- RDKit 2023.3.1 이상

### 의존성 설치

```bash
pip install -r requirements.txt
```

### 주요 패키지

```
torch>=2.0.0          # 딥러닝 프레임워크
rdkit>=2023.3.1       # 화학정보학 라이브러리
numpy>=1.26.3         # 수치 계산
pandas>=2.0.0         # 데이터 처리
scikit-learn>=1.3.0   # 모델 평가
Flask>=3.0.0          # 웹 API
```

## 프로젝트 구조

```
SEIHWAN/
├── admet_model/              # ADMET 모델 패키지
│   ├── __init__.py          # 패키지 초기화
│   ├── model.py             # 멀티태스크 신경망 모델
│   ├── features.py          # 분자 특징 추출
│   ├── dataset.py           # 데이터 로더
│   ├── trainer.py           # 모델 훈련기
│   └── predictor.py         # 예측 인터페이스
├── examples/                 # 사용 예제
│   ├── demo_prediction.py   # 데모 예측 스크립트
│   └── api_example.py       # API 사용 예제
├── train_admet.py           # 훈련 스크립트
├── predict_admet.py         # 예측 스크립트
├── app.py                   # Flask 웹 서버 (ADMET API 포함)
└── requirements.txt         # 의존성 패키지
```

## 사용 방법

### 1. 모델 훈련

#### 데모 모드 (합성 데이터 사용)

```bash
python train_admet.py --demo --epochs 50 --batch-size 32
```

#### 실제 데이터 사용

```bash
python train_admet.py \
    --data data/admet_data.csv \
    --epochs 100 \
    --batch-size 64 \
    --lr 0.001 \
    --save-dir checkpoints
```

#### 훈련 옵션

```bash
# 모델 구조
--hidden-dims 1024 512 256    # 인코더 은닉층 차원
--task-hidden 128             # 태스크 헤드 은닉 차원
--encoder-dropout 0.3         # 인코더 드롭아웃
--task-dropout 0.2            # 태스크 드롭아웃

# 훈련 설정
--epochs 50                   # 에폭 수
--batch-size 32               # 배치 크기
--lr 0.001                    # 학습률
--weight-decay 0.0001         # 가중치 감쇠
--early-stopping 10           # 조기 종료 patience

# 데이터
--train-ratio 0.8             # 훈련 데이터 비율
--val-ratio 0.1               # 검증 데이터 비율

# 기타
--device cuda                 # GPU 사용 (cuda 또는 cpu)
```

### 2. 예측

#### 단일 분자 예측

```bash
python predict_admet.py \
    --smiles "CC(C)Cc1ccc(cc1)C(C)C(O)=O" \
    --model checkpoints/best_model.pt
```

#### CSV 파일 배치 예측

```bash
python predict_admet.py \
    --input molecules.csv \
    --output predictions.csv \
    --model checkpoints/best_model.pt
```

#### 데모 모드 (학습 없이 테스트)

```bash
python predict_admet.py --smiles "CC(C)Cc1ccc(cc1)C(C)C(O)=O" --demo
```

### 3. Python API 사용

```python
from admet_model.predictor import ADMETPredictor

# 예측기 초기화
predictor = ADMETPredictor(model_path='checkpoints/best_model.pt')

# 단일 분자 예측
result = predictor.predict_single('CC(C)Cc1ccc(cc1)C(C)C(O)=O')

if result['success']:
    print(predictor.get_summary(result))

    # 예측 결과 접근
    absorption = result['predictions']['absorption']
    print(f"Caco-2: {absorption['caco2']['value']:.4f}")

    # 약물 유사성
    lipinski = result['drug_likeness']
    print(f"Lipinski: {'통과' if lipinski['passes_all'] else '실패'}")

# 배치 예측
results = predictor.predict_batch(['SMILES1', 'SMILES2', ...])
```

### 4. REST API 사용

#### 서버 시작

```bash
python app.py
```

서버는 `http://localhost:5000`에서 실행됩니다.

#### API 엔드포인트

**단일 분자 예측**

```bash
POST /api/predict_admet
Content-Type: application/json

{
  "smiles": "CC(C)Cc1ccc(cc1)C(C)C(O)=O"
}
```

**배치 예측**

```bash
POST /api/predict_admet_batch
Content-Type: application/json

{
  "smiles_list": [
    "CC(C)Cc1ccc(cc1)C(C)C(O)=O",
    "CC(=O)Oc1ccccc1C(=O)O"
  ]
}
```

#### Python에서 API 호출

```python
import requests

# 단일 예측
response = requests.post(
    'http://localhost:5000/api/predict_admet',
    json={'smiles': 'CC(C)Cc1ccc(cc1)C(C)C(O)=O'}
)

result = response.json()
print(result['predictions'])
```

### 5. 데모 실행

```bash
# 데모 예측 스크립트
python examples/demo_prediction.py

# API 사용 예제
python examples/api_example.py
```

## 모델 아키텍처

### 전체 구조

```
Input (SMILES)
    ↓
Feature Extraction (Morgan FP + Descriptors)
    ↓
Shared Encoder (1024 → 512 → 256)
    ↓
    ├─→ Absorption Head (3 outputs)
    ├─→ Distribution Head (3 outputs)
    ├─→ Metabolism Head (5 outputs)
    ├─→ Excretion Head (2 outputs)
    └─→ Toxicity Head (4 outputs)
```

### 특징 추출

1. **Morgan Fingerprints (ECFP)**
   - Radius: 2
   - Bits: 2048
   - 분자 구조의 지문 표현

2. **Molecular Descriptors**
   - 분자량 (MolWt)
   - LogP (지질 친화성)
   - H-bond donors/acceptors
   - TPSA (극성 표면적)
   - 회전 가능한 결합 수
   - 방향족/지방족 고리 수
   - 등 12가지 물리화학적 특성

### 신경망 구조

- **공유 인코더**: 3층 완전 연결 네트워크
  - 각 층: Linear → BatchNorm → ReLU → Dropout
  - 차원: 2060 → 1024 → 512 → 256

- **태스크별 헤드**: 각 ADMET 특성마다 독립적인 헤드
  - 2층 네트워크 (256 → 128 → outputs)
  - 회귀 태스크: Absorption, Distribution, Excretion
  - 분류 태스크: Metabolism, Toxicity (sigmoid 활성화)

### 손실 함수

- **멀티태스크 손실**: 모든 태스크 손실의 가중합
- 회귀: MSE 또는 MAE
- 분류: Binary Cross-Entropy with Logits
- 태스크별 가중치 조정 가능

## 평가 메트릭

### 회귀 태스크
- MSE (Mean Squared Error)
- MAE (Mean Absolute Error)
- RMSE (Root Mean Squared Error)
- R² (결정 계수)

### 분류 태스크
- Accuracy
- AUC-ROC
- Precision/Recall

## 데이터 형식

### 훈련 데이터 CSV 형식

```csv
smiles,caco2,bioavailability,solubility,ppb,bbb,vdss,cyp1a2,cyp2c9,cyp2c19,cyp2d6,cyp3a4,half_life,clearance,herg,hepatotoxicity,carcinogenicity,ames
CC(C)Cc1ccc(cc1)C(C)C(O)=O,1.23,0.85,2.1,0.95,0.3,1.5,0,1,0,0,1,2.5,15.3,0,0,0,0
...
```

### 컬럼 설명

- `smiles`: SMILES 문자열
- `caco2`, `bioavailability`, `solubility`: 흡수 관련 (연속값)
- `ppb`, `bbb`, `vdss`: 분포 관련 (연속값)
- `cyp1a2`, `cyp2c9`, `cyp2c19`, `cyp2d6`, `cyp3a4`: 대사 관련 (0 또는 1)
- `half_life`, `clearance`: 배설 관련 (연속값)
- `herg`, `hepatotoxicity`, `carcinogenicity`, `ames`: 독성 관련 (0 또는 1)

## 성능 최적화

### GPU 사용

```bash
# CUDA 사용 가능 시
python train_admet.py --device cuda --demo
```

### 배치 크기 조정

- GPU 메모리에 따라 배치 크기 조정
- 큰 배치: 빠른 훈련, 많은 메모리
- 작은 배치: 느린 훈련, 적은 메모리

### 조기 종료

```bash
python train_admet.py --early-stopping 10 --demo
```

## 추가 기능

### Lipinski's Rule of Five

모든 예측에 자동으로 약물 유사성 평가가 포함됩니다:

- 분자량 ≤ 500 Da
- LogP ≤ 5
- H-bond donors ≤ 5
- H-bond acceptors ≤ 10

### 결과 시각화

```python
from admet_model.predictor import ADMETPredictor

predictor = ADMETPredictor(model_path='checkpoints/best_model.pt')
result = predictor.predict_single('CC(C)Cc1ccc(cc1)C(C)C(O)=O')

# 사람이 읽기 쉬운 요약
summary = predictor.get_summary(result)
print(summary)
```

## 제한사항

1. **학습 데이터 의존성**: 모델 성능은 학습 데이터의 품질과 양에 크게 의존합니다.
2. **화학 공간**: 학습 데이터와 다른 화학 구조에 대한 예측은 부정확할 수 있습니다.
3. **실험 검증 필요**: 예측 결과는 참고용이며, 실제 실험적 검증이 필요합니다.
4. **RDKit 의존성**: 유효한 SMILES 문자열만 처리 가능합니다.

## 문제 해결

### RDKit 설치 문제

```bash
# Conda 사용 권장
conda install -c conda-forge rdkit

# 또는 pip
pip install rdkit-pypi
```

### CUDA 메모리 부족

```bash
# 배치 크기 줄이기
python train_admet.py --batch-size 16 --demo

# CPU 사용
python train_admet.py --device cpu --demo
```

### 모델 로드 실패

- 체크포인트 파일이 올바른 경로에 있는지 확인
- 모델 버전 호환성 확인

## 라이선스

이 프로젝트는 연구 및 교육 목적으로 제공됩니다.

## 인용

이 모델을 연구에 사용하는 경우, 다음을 인용해주세요:

```
ADMET Multitask Learning Model
SEIHWAN Project
2025
```

## 문의

문제나 제안사항이 있으시면 이슈를 등록해주세요.

## 참고 자료

- RDKit Documentation: https://www.rdkit.org/docs/
- PyTorch Documentation: https://pytorch.org/docs/
- ADMET Properties: https://en.wikipedia.org/wiki/ADMET
- Lipinski's Rule of Five: https://en.wikipedia.org/wiki/Lipinski%27s_rule_of_five
