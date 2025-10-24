# AI 기반 타겟 검증 우선순위 예측 API

## 개요

이 시스템은 머신러닝을 사용하여 신약 개발 타겟의 임상 성공 확률을 예측하고, 타겟 검증 순서를 최적화합니다.

## 주요 기능

### 1. 임상 성공 확률 예측
- **알고리즘**: Random Forest + Gradient Boosting 앙상블 모델
- **성능**: ROC-AUC 0.99+ (테스트 데이터 기준)
- **특성**: 15개의 생물학적, 화학적, 임상적 특성 사용

### 2. 타겟 검증 우선순위 최적화
- **최적화 전략**:
  - `balanced`: 균형잡힌 접근 (기본값)
  - `success`: 성공 확률 우선
  - `cost`: 비용 효율성 우선
  - `speed`: 신속한 검증 우선

### 3. 검증 스케줄 생성
- 병렬 검증 용량 고려
- 의존성 관리
- 리소스 최적화

## 사용된 특성 (Features)

### 1. 유전자 발현 (Gene Expression)
- `gene_expression_level`: 유전자 발현 수준 (0-100)
- `rna_expression_variance`: RNA 발현 변동성 (0-1)

### 2. 질병 연관성 (Disease Association)
- `disease_association_score`: 질병 연관성 점수 (0-1)
- `mutation_frequency`: 질병에서의 돌연변이 빈도 (0-1)

### 3. 약물성 (Druggability)
- `druggability_score`: 약물 개발 가능성 점수 (0-1)
- `structural_quality_score`: 구조 정보 품질 (0-1)
- `known_drug_interactions`: 알려진 약물 상호작용 수

### 4. 생물학적 중요도 (Biological Importance)
- `pathway_importance_score`: 경로 중요도 점수 (0-1)
- `ppi_network_centrality`: 단백질 상호작용 네트워크 중심성 (0-1)
- `conservation_score`: 진화적 보존 점수 (0-1)

### 5. 검증 증거 (Validation Evidence)
- `genetic_validation_score`: 유전적 검증 점수 (0-1)
- `literature_evidence_count`: 문헌 증거 수
- `safety_score`: 안전성 점수 (0-1)

### 6. 단백질 특성 (Protein Characteristics)
- `protein_abundance`: 단백질 풍부도
- `tissue_specificity_index`: 조직 특이성 지수 (0-1)

## API 엔드포인트

### 1. 단일 타겟 예측

**POST** `/api/predict_target`

타겟 하나의 임상 성공 확률을 예측합니다.

**요청 예시:**
```json
{
  "target": {
    "target_id": "EGFR",
    "target_name": "Epidermal Growth Factor Receptor",
    "gene_expression_level": 75.0,
    "disease_association_score": 0.85,
    "druggability_score": 0.78,
    "structural_quality_score": 0.82,
    "pathway_importance_score": 0.70,
    "literature_evidence_count": 1500,
    "genetic_validation_score": 0.80,
    "safety_score": 0.65,
    "tissue_specificity_index": 0.60,
    "protein_abundance": 5000.0,
    "known_drug_interactions": 15,
    "ppi_network_centrality": 0.72,
    "conservation_score": 0.85,
    "mutation_frequency": 0.35,
    "rna_expression_variance": 0.25
  }
}
```

**응답 예시:**
```json
{
  "success": true,
  "prediction": {
    "target_id": "EGFR",
    "target_name": "Epidermal Growth Factor Receptor",
    "success_probability": 0.98,
    "confidence_level": "high",
    "risk_category": "low_risk",
    "recommendation": "High priority - proceed with validation",
    "timestamp": "2025-10-24T12:00:00"
  }
}
```

### 2. 배치 예측

**POST** `/api/predict_batch`

여러 타겟의 임상 성공 확률을 한 번에 예측합니다.

**요청 예시:**
```json
{
  "targets": [
    {
      "target_id": "TGT001",
      "target_name": "Target 1",
      "gene_expression_level": 75.0,
      ...
    },
    {
      "target_id": "TGT002",
      "target_name": "Target 2",
      "gene_expression_level": 65.0,
      ...
    }
  ]
}
```

**응답 예시:**
```json
{
  "success": true,
  "predictions": [
    {
      "target_id": "TGT001",
      "success_probability": 0.85,
      "confidence_level": "high",
      "risk_category": "low_risk",
      "recommendation": "High priority - proceed with validation"
    },
    {
      "target_id": "TGT002",
      "success_probability": 0.45,
      "confidence_level": "medium",
      "risk_category": "medium_risk",
      "recommendation": "Medium priority - consider validation with additional data"
    }
  ],
  "count": 2
}
```

### 3. 우선순위 최적화

**POST** `/api/optimize_priorities`

타겟 검증 우선순위를 최적화합니다.

**요청 예시:**
```json
{
  "targets": [...],
  "optimize_for": "balanced",
  "constraints": {
    "max_parallel_validations": 5,
    "min_success_probability": 0.3,
    "max_cost_per_target": 1000000.0,
    "total_budget": 10000000.0,
    "therapeutic_area_diversity": true
  }
}
```

**응답 예시:**
```json
{
  "success": true,
  "priorities": [
    {
      "rank": 1,
      "target_id": "TGT001",
      "success_probability": 0.95,
      "priority_score": 0.88,
      "estimated_cost": 500000,
      "estimated_duration_months": 12
    }
  ],
  "portfolio_metrics": {
    "total_targets": 10,
    "average_success_probability": 0.72,
    "total_estimated_cost": 5000000,
    "average_duration_months": 15,
    "risk_distribution": {
      "low_risk": 3,
      "medium_risk": 5,
      "high_risk": 2
    }
  },
  "optimization_strategy": "balanced"
}
```

### 4. 검증 스케줄 생성

**POST** `/api/validation_schedule`

우선순위에 따른 검증 스케줄을 생성합니다.

**요청 예시:**
```json
{
  "targets": [...],
  "optimize_for": "balanced",
  "constraints": {
    "max_parallel_validations": 5
  }
}
```

**응답 예시:**
```json
{
  "success": true,
  "schedule": [
    {
      "target_id": "TGT001",
      "rank": 1,
      "start_date": "2025-10-24",
      "end_date": "2026-10-24",
      "duration_months": 12,
      "success_probability": 0.95
    }
  ],
  "total_targets": 10
}
```

### 5. 모델 정보

**GET** `/api/model_info`

훈련된 모델의 정보를 조회합니다.

**응답 예시:**
```json
{
  "success": true,
  "model_info": {
    "is_trained": true,
    "training_date": "2025-10-24T10:00:00",
    "n_estimators": 100,
    "max_depth": 10,
    "performance": {
      "accuracy": 0.925,
      "precision": 0.923,
      "recall": 0.857,
      "f1_score": 0.889,
      "roc_auc": 0.995
    },
    "feature_importance": {
      "disease_association_score": 0.483,
      "druggability_score": 0.180,
      "genetic_validation_score": 0.153
    }
  }
}
```

## 모델 훈련

### 데이터 생성
```bash
python utils/data_generator.py
```

### 모델 훈련
```bash
python train_model.py
```

### 모델 성능
- **정확도**: ~92.5%
- **정밀도**: ~92.3%
- **재현율**: ~85.7%
- **F1 점수**: ~88.9%
- **ROC-AUC**: ~99.5%

## 주요 특성 중요도

1. **Disease Association Score** (48.3%): 질병 연관성이 가장 중요한 특성
2. **Druggability Score** (18.0%): 약물 개발 가능성
3. **Genetic Validation Score** (15.3%): 유전적 검증 증거
4. **Literature Evidence** (5.6%): 문헌 증거
5. **Safety Score** (4.8%): 안전성

## 최적화 전략

### Balanced (균형)
- 성공 확률 40%
- 비용 효율성 30%
- 시간 효율성 20%
- 전략적 가치 10%

### Success (성공 우선)
- 성공 확률 70%
- 기타 요인 30%

### Cost (비용 우선)
- 비용 효율성 60%
- 기타 요인 40%

### Speed (속도 우선)
- 시간 효율성 60%
- 기타 요인 40%

## 사용 예시

### Python
```python
import requests

# 단일 타겟 예측
response = requests.post('http://localhost:5000/api/predict_target', json={
    'target': {
        'target_id': 'EGFR',
        'target_name': 'EGFR',
        'gene_expression_level': 75.0,
        'disease_association_score': 0.85,
        # ... 기타 특성
    }
})

result = response.json()
print(f"Success Probability: {result['prediction']['success_probability']}")
```

### cURL
```bash
curl -X POST http://localhost:5000/api/predict_target \
  -H "Content-Type: application/json" \
  -d '{
    "target": {
      "target_id": "EGFR",
      "target_name": "EGFR",
      "gene_expression_level": 75.0,
      "disease_association_score": 0.85
    }
  }'
```

## 제약 조건

### ValidationConstraints
- `max_parallel_validations`: 최대 병렬 검증 수 (기본값: 5)
- `min_success_probability`: 최소 성공 확률 (기본값: 0.3)
- `max_cost_per_target`: 타겟당 최대 비용 (기본값: $1,000,000)
- `total_budget`: 총 예산 (기본값: $10,000,000)
- `therapeutic_area_diversity`: 치료 영역 다양성 적용 여부 (기본값: true)

## 위험 카테고리

- **low_risk**: 성공 확률 ≥ 70%
- **medium_risk**: 성공 확률 50-70%
- **high_risk**: 성공 확률 30-50%
- **very_high_risk**: 성공 확률 < 30%

## 권장 사항

- **High priority**: 성공 확률 ≥ 70% → 즉시 검증 진행
- **Medium priority**: 성공 확률 50-70% → 추가 데이터와 함께 검증 고려
- **Low priority**: 성공 확률 30-50% → 추가 증거 필요
- **Not recommended**: 성공 확률 < 30% → 높은 실패 위험

## 참고사항

- 모든 특성 값은 정규화되어 0-1 범위로 변환됩니다
- 누락된 특성은 기본값으로 대체됩니다
- 모델은 주기적으로 재훈련하여 성능을 유지해야 합니다

## 라이선스

MIT License
