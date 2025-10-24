# 임상시험 성공 확률 예측 AI

전임상 데이터를 기반으로 Phase I/II/III 성공률을 예측하고 개발 전략을 제시하는 AI 시스템입니다.

## 목차

- [주요 기능](#주요-기능)
- [시스템 아키텍처](#시스템-아키텍처)
- [설치 및 실행](#설치-및-실행)
- [사용 방법](#사용-방법)
- [API 문서](#api-문서)
- [예측 모델 설명](#예측-모델-설명)
- [입력 데이터 가이드](#입력-데이터-가이드)
- [출력 해석](#출력-해석)
- [개발 로드맵](#개발-로드맵)

## 주요 기능

### 1. Phase별 성공 확률 예측
- **Phase I**: 안전성 및 내약성 평가 성공 확률
- **Phase II**: 효능 및 최적 용량 발견 성공 확률
- **Phase III**: 대규모 효능 검증 성공 확률
- **Overall**: 전체 임상개발 성공 확률

### 2. 리스크 요인 분석
- 약물 특성 기반 리스크 (분자량, 지질친화성 등)
- 효능 기반 리스크 (potency, selectivity 등)
- 안전성 기반 리스크 (독성, 치료지수 등)
- 각 리스크의 영향도 평가 (Critical/High/Medium/Low)

### 3. 개발 전략 제시
- **Timeline 추정**: Phase별 소요 기간 및 주요 마일스톤
- **비용 추정**: Phase별 개발 비용 및 예상 총 비용
- **임상시험 설계**: Phase별 최적 임상시험 디자인 권장
- **규제 전략**: FDA/EMA 승인 경로 및 인센티브 활용 방안
- **리스크 완화 계획**: 식별된 각 리스크에 대한 구체적 완화 전략

### 4. 데이터 시각화
- 인터랙티브 확률 차트
- Phase별 성공률 비교
- 구성 요소 점수 (약물 특성, 효능, 안전성)
- 신뢰구간 표시

## 시스템 아키텍처

```
clinical_trial_predictor/
├── models/
│   ├── __init__.py
│   └── clinical_trial_predictor.py   # 핵심 예측 모델
├── utils/
│   ├── __init__.py
│   ├── data_processor.py             # 데이터 검증 및 전처리
│   └── strategy_generator.py         # 개발 전략 생성
├── templates/
│   └── clinical_trial.html           # 웹 인터페이스
├── static/
│   ├── css/
│   │   └── clinical_trial.css        # 스타일시트
│   └── js/
│       └── clinical_trial.js         # 클라이언트 로직
└── app.py                            # Flask 백엔드
```

## 설치 및 실행

### 1. 의존성 설치

```bash
pip install -r requirements.txt
```

### 2. 서버 실행

```bash
python app.py
```

### 3. 웹 인터페이스 접속

```
http://localhost:5000/clinical-trial
```

## 사용 방법

### 1. 웹 인터페이스 사용

1. **예제 데이터 로드**: "예제 데이터 로드" 버튼을 클릭하여 샘플 데이터 확인
2. **데이터 입력**:
   - 화합물 이름
   - 약물 특성 (분자량, LogP, H-bond donors/acceptors, TPSA)
   - 효능 데이터 (IC50, selectivity, in vivo response 등)
   - 독성 데이터 (therapeutic index, hERG, genotoxicity 등)
   - 질병 영역 및 타겟 클래스
   - 추가 요인 (novel mechanism, biomarker 등)
3. **예측 실행**: "성공 확률 예측" 버튼 클릭
4. **결과 확인**: Phase별 성공 확률, 리스크 요인, 개발 전략 검토

### 2. API 직접 호출

```python
import requests
import json

# 예측 데이터 준비
data = {
    "compound_name": "Example Compound A",
    "drug_properties": {
        "molecular_weight": 425.5,
        "logp": 2.8,
        "h_donors": 3,
        "h_acceptors": 6,
        "tpsa": 85.2
    },
    "efficacy_data": {
        "ic50_nm": 25,
        "selectivity_ratio": 150,
        "in_vivo_response_percent": 65,
        "oral_bioavailability_percent": 45
    },
    "toxicity_data": {
        "therapeutic_index": 85,
        "genotoxic": False,
        "herg_ic50_um": 25,
        "hepatotoxicity_risk": "low",
        "noael_mg_kg": 250
    },
    "disease_area": "oncology",
    "target_class": "kinase",
    "additional_factors": {
        "novel_mechanism": True,
        "biomarker_available": True,
        "prior_clinical_data": False
    }
}

# API 호출
response = requests.post(
    'http://localhost:5000/api/predict_clinical_success',
    json=data
)

result = response.json()
print(json.dumps(result, indent=2))
```

## API 문서

### POST /api/predict_clinical_success

임상시험 성공 확률을 예측합니다.

**요청 본문:**
```json
{
  "compound_name": "string",
  "drug_properties": {
    "molecular_weight": "float (required)",
    "logp": "float (required)",
    "h_donors": "integer",
    "h_acceptors": "integer",
    "tpsa": "float"
  },
  "efficacy_data": {
    "ic50_nm": "float",
    "selectivity_ratio": "float",
    "in_vivo_response_percent": "float",
    "oral_bioavailability_percent": "float"
  },
  "toxicity_data": {
    "therapeutic_index": "float",
    "genotoxic": "boolean",
    "herg_ic50_um": "float",
    "hepatotoxicity_risk": "string (low/medium/high)",
    "noael_mg_kg": "float"
  },
  "disease_area": "string (required)",
  "target_class": "string (required)",
  "additional_factors": {
    "novel_mechanism": "boolean",
    "biomarker_available": "boolean",
    "prior_clinical_data": "boolean"
  }
}
```

**응답:**
```json
{
  "success": true,
  "compound_name": "Example Compound A",
  "predictions": {
    "phase_1": {
      "probability": 0.756,
      "confidence_interval": [0.656, 0.856]
    },
    "phase_2": {
      "probability": 0.423,
      "confidence_interval": [0.323, 0.523]
    },
    "phase_3": {
      "probability": 0.634,
      "confidence_interval": [0.534, 0.734]
    },
    "overall": {
      "probability": 0.203,
      "confidence_interval": [0.103, 0.303]
    },
    "risk_factors": [...],
    "scores": {
      "drug_properties": 1.05,
      "efficacy": 1.23,
      "toxicity": 1.15
    }
  },
  "recommendations": [...],
  "development_strategy": {
    "timeline": {...},
    "cost_estimates": {...},
    "risk_mitigation": [...],
    "trial_design": {...},
    "regulatory_strategy": {...}
  }
}
```

### GET /api/example_data

예제 전임상 데이터를 반환합니다.

### GET /api/field_descriptions

모든 입력 필드에 대한 설명을 반환합니다.

### POST /api/validate_data

데이터 검증만 수행합니다 (예측 없음).

## 예측 모델 설명

### 모델 구조

1. **Base Success Rates**: 역사적 평균 성공률
   - Phase I: 63%
   - Phase II: 31%
   - Phase III: 58%
   - Overall: 11.5%

2. **Disease Area Modifiers**: 질병 영역별 보정
   - Oncology: 상대적으로 낮은 성공률
   - Rare Disease: 규제 인센티브로 높은 성공률
   - Cardiovascular: 중간 수준
   - 등등...

3. **Component Scores**: 3가지 핵심 점수
   - **Drug Properties Score**: Lipinski's Rule of Five 기반
   - **Efficacy Score**: 효능 데이터 기반 (IC50, selectivity 등)
   - **Toxicity Score**: 안전성 데이터 기반 (TI, hERG 등)

4. **Final Probability Calculation**:
   ```
   Phase I Prob = Base Rate × Property Score × Toxicity Score + Disease Modifier
   Phase II Prob = Base Rate × (Efficacy × 0.9 + Property × 0.1) × Toxicity + Disease Modifier
   Phase III Prob = Base Rate × (Efficacy × 0.5 + Toxicity × 0.3 + Property × 0.2) + Disease Modifier
   Overall Prob = Phase I × Phase II × Phase III
   ```

### 검증 및 제한사항

**검증**:
- 역사적 임상시험 성공률 데이터 기반
- 문헌 보고된 약물 특성-성공률 상관관계 반영

**제한사항**:
- 실제 환자 집단의 이질성 미반영
- 경쟁 약물 및 시장 역학 미고려
- 규제 환경 변화 미예측
- 예측은 참고용이며 실제 의사결정은 전문가와 상의 필요

## 입력 데이터 가이드

### Drug Properties (약물 특성)

| 필드 | 설명 | 최적 범위 | 필수 |
|------|------|-----------|------|
| molecular_weight | 분자량 (Da) | 300-500 | ✓ |
| logp | 지질친화성 | 2-3 | ✓ |
| h_donors | H-bond donors | ≤5 | |
| h_acceptors | H-bond acceptors | ≤10 | |
| tpsa | 극성 표면적 (Ų) | 20-130 | |

### Efficacy Data (효능 데이터)

| 필드 | 설명 | 참고 |
|------|------|------|
| ic50_nm | 반수억제농도 (nM) | 낮을수록 좋음 |
| selectivity_ratio | 선택성 비율 | 높을수록 좋음 (>100 ideal) |
| in_vivo_response_percent | 생체 내 반응률 (%) | >70% 우수 |
| oral_bioavailability_percent | 경구 생체이용률 (%) | >50% 우수 |

### Toxicity Data (독성 데이터)

| 필드 | 설명 | 참고 |
|------|------|------|
| therapeutic_index | 치료지수 | 높을수록 안전 (>100 ideal) |
| genotoxic | 유전독성 여부 | false 권장 |
| herg_ic50_um | hERG 억제 IC50 (µM) | >30 안전 |
| hepatotoxicity_risk | 간독성 위험 | low 권장 |
| noael_mg_kg | 무독성량 (mg/kg) | >500 우수 |

### Disease Area (질병 영역)

- `oncology`: 종양학
- `cardiovascular`: 심혈관계
- `neurology`: 신경학
- `infectious_disease`: 감염병
- `metabolic`: 대사질환
- `rare_disease`: 희귀질환
- `immunology`: 면역학
- `other`: 기타

### Target Class (타겟 클래스)

- `gpcr`: G-protein coupled receptor
- `kinase`: Kinase
- `ion_channel`: Ion channel
- `nuclear_receptor`: Nuclear receptor
- `protease`: Protease
- `unknown`: Unknown
- `other`: Other

## 출력 해석

### 성공 확률 해석

| 확률 | 해석 | 권장 조치 |
|------|------|-----------|
| >70% | 매우 높음 | 임상개발 적극 추진 |
| 50-70% | 높음 | 임상개발 진행, 일부 리스크 관리 |
| 30-50% | 중간 | 리스크 완화 후 진행 고려 |
| 10-30% | 낮음 | 추가 전임상 연구 권장 |
| <10% | 매우 낮음 | 화합물 최적화 또는 중단 고려 |

### 리스크 영향도

- **Critical**: 즉각적인 조치 필요, 임상 진입 전 해결 필수
- **High**: 중대한 리스크, 포괄적 완화 계획 필요
- **Medium**: 관리 가능한 리스크, 모니터링 필요
- **Low**: 경미한 리스크, 주의 관찰

### 개발 전략 활용

1. **Timeline**: 프로젝트 계획 및 자원 배분
2. **Cost**: 예산 편성 및 투자 의사결정
3. **Risk Mitigation**: 실행 가능한 완화 계획 수립
4. **Trial Design**: 임상시험 프로토콜 설계
5. **Regulatory**: FDA/EMA 상담 준비

## 개발 로드맵

### Version 1.0 (Current)
- ✅ Phase I/II/III 성공 확률 예측
- ✅ 리스크 요인 분석
- ✅ 개발 전략 생성
- ✅ 웹 인터페이스
- ✅ API 제공

### Version 1.1 (Planned)
- [ ] 머신러닝 모델로 업그레이드 (실제 데이터 학습)
- [ ] 경쟁 약물 비교 분석
- [ ] 시장성 평가 추가
- [ ] PDF 리포트 생성

### Version 2.0 (Future)
- [ ] 실시간 임상시험 데이터베이스 통합
- [ ] 바이오마커 기반 환자 선택 시뮬레이션
- [ ] 몬테카를로 시뮬레이션
- [ ] 다국어 지원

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

- [FDA Drug Development Process](https://www.fda.gov/patients/drug-development-process)
- [Clinical Trial Success Rates](https://www.bio.org/clinical-development-success-rates-and-contributing-factors-2011-2020)
- [Lipinski's Rule of Five](https://en.wikipedia.org/wiki/Lipinski%27s_rule_of_five)
- [ICH Guidelines](https://www.ich.org/page/ich-guidelines)

## 연락처

문의사항이나 피드백은 이슈를 통해 제출해주세요.

---

**면책 조항**: 이 시스템은 교육 및 연구 목적으로 개발되었습니다. 실제 임상개발 결정은 반드시 전문가와 상의하시기 바랍니다. 예측 결과는 참고용이며, 실제 임상시험 결과를 보장하지 않습니다.
