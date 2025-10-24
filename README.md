# 통합 생물정보학 플랫폼

PDB 구조 시각화와 멀티오믹스 데이터 통합 AI를 결합한 통합 생물정보학 플랫폼입니다.

## 시스템 구성

### 1. PDB 구조 및 리간드 상호작용 뷰어
PDB 구조를 다운로드하고 저분자 리간드(ligand)의 결합 부위 및 상호작용을 3D로 시각화하는 웹 애플리케이션입니다.

### 2. 멀티오믹스 데이터 통합 AI 시스템
유전체(genomics), 전사체(transcriptomics), 단백체(proteomics) 데이터를 통합하여 신규 약물 타겟을 예측하는 딥러닝 시스템입니다.

## 주요 기능

### PDB 구조 뷰어 기능
- **PDB 구조 다운로드**: RCSB PDB 데이터베이스에서 구조 파일 자동 다운로드
- **리간드 탐지**: PDB 구조 내 저분자 리간드 자동 식별
- **결합 부위 분석**: 리간드 주변 5Å 이내의 단백질 잔기 탐지
- **상호작용 분석**:
  - 수소 결합 (2.5-3.5 Å)
  - 소수성 상호작용 (3.5-5.0 Å)
  - π-π 스태킹 (3.5-5.5 Å)
- **3D 시각화**: 3Dmol.js를 사용한 인터랙티브 3D 뷰어
- **실시간 하이라이팅**: 리간드 및 결합 부위 강조 표시

### 멀티오믹스 AI 시스템 기능
- **데이터 통합**: 유전체, 전사체, 단백체 데이터의 통합 전처리
- **딥러닝 모델**:
  - 각 오믹스 데이터를 위한 개별 인코더 (Residual Networks)
  - Attention 기반 데이터 융합 메커니즘
  - 다중 약물 타겟 예측
- **약물 타겟 예측**: 신규 약물 타겟 발견 및 우선순위 결정
- **불확실성 추정**: Monte Carlo Dropout을 통한 예측 신뢰도 평가
- **특성 중요도 분석**: 각 오믹스 데이터의 기여도 분석
- **REST API**: 프로그래밍 방식의 예측 접근

## 기술 스택

### Backend
- **Python 3.8+**
- **Flask**: 웹 프레임워크 및 REST API
- **PyTorch**: 딥러닝 프레임워크
- **BioPython**: PDB 파일 파싱 및 구조 분석
- **Scikit-learn**: 데이터 전처리 및 머신러닝
- **NumPy/Pandas**: 수치 계산 및 데이터 처리
- **Matplotlib/Seaborn**: 데이터 시각화

### Frontend
- **HTML5/CSS3**: 사용자 인터페이스
- **JavaScript (ES6+)**: 클라이언트 로직
- **3Dmol.js**: 3D 분자 시각화
- **jQuery**: DOM 조작 및 AJAX 요청

### AI/ML Components
- **Residual Neural Networks**: 각 오믹스 데이터 인코딩
- **Attention Mechanism**: 멀티모달 데이터 융합
- **Multi-label Classification**: 약물 타겟 예측
- **Monte Carlo Dropout**: 불확실성 추정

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

## 프로젝트 구조

```
SEIHWAN/
├── app.py                          # Flask 백엔드 메인 파일
├── example_usage.py                # 멀티오믹스 시스템 사용 예제
├── requirements.txt                # Python 의존성
├── .gitignore                     # Git 무시 파일 목록
├── README.md                      # 프로젝트 문서
│
├── templates/                     # HTML 템플릿
│   └── index.html                # PDB 뷰어 메인 페이지
│
├── static/                        # 정적 파일
│   ├── css/
│   │   └── style.css             # 스타일시트
│   └── js/
│       └── viewer.js             # 3D 뷰어 클라이언트 로직
│
├── multiomics/                    # 멀티오믹스 AI 시스템
│   ├── __init__.py               # 패키지 초기화
│   ├── data_preprocessing.py     # 데이터 전처리 모듈
│   ├── models.py                 # 딥러닝 모델 아키텍처
│   ├── drug_target_predictor.py  # 약물 타겟 예측기
│   └── train.py                  # 모델 훈련 스크립트
│
├── data/                          # 데이터 디렉토리
│   ├── examples/                 # 예제 데이터셋
│   └── models/                   # 저장된 모델 및 전처리기
│
└── pdb_files/                     # 다운로드된 PDB 파일 (자동 생성)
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

## 멀티오믹스 AI 시스템 사용법

### 1. 모델 훈련

샘플 데이터로 모델을 훈련합니다:

```bash
python multiomics/train.py --use_sample_data --n_samples 200 --n_epochs 50
```

실제 데이터로 훈련:

```bash
python multiomics/train.py \
  --genomics_path data/genomics.csv \
  --transcriptomics_path data/transcriptomics.csv \
  --proteomics_path data/proteomics.csv \
  --target_path data/targets.csv \
  --n_epochs 100 \
  --batch_size 32
```

### 2. 프로그래밍 방식 사용

```python
from multiomics import MultiOmicsPreprocessor, MultiOmicsIntegrationModel, DrugTargetPredictor
import numpy as np

# 데이터 준비
genomics_data = np.random.randn(10, 1000)
transcriptomics_data = np.random.randn(10, 500)
proteomics_data = np.random.randn(10, 300)

# 전처리
preprocessor = MultiOmicsPreprocessor()
genomics_processed, transcriptomics_processed, proteomics_processed = \
    preprocessor.fit_transform(genomics_data, transcriptomics_data, proteomics_data)

# 모델 생성 및 예측
model = MultiOmicsIntegrationModel(
    genomics_dim=1000,
    transcriptomics_dim=500,
    proteomics_dim=300,
    n_targets=50
)

predictor = DrugTargetPredictor(model, preprocessor)
predictions = predictor.predict(genomics_data, transcriptomics_data, proteomics_data)
```

### 3. REST API 사용

모델 훈련 후 Flask 서버를 시작하고 API를 호출합니다:

```bash
python app.py
```

API 엔드포인트:

#### 약물 타겟 예측

```bash
curl -X POST http://localhost:5000/api/predict_drug_targets \
  -H "Content-Type: application/json" \
  -d '{
    "genomics": [...],
    "transcriptomics": [...],
    "proteomics": [...],
    "threshold": 0.5,
    "top_k": 10
  }'
```

#### 불확실성 추정과 함께 예측

```bash
curl -X POST http://localhost:5000/api/predict_with_uncertainty \
  -H "Content-Type: application/json" \
  -d '{
    "genomics": [...],
    "transcriptomics": [...],
    "proteomics": [...],
    "n_iterations": 10
  }'
```

#### 모델 정보 조회

```bash
curl http://localhost:5000/api/multiomics_info
```

### 4. 예제 실행

완전한 사용 예제를 실행합니다:

```bash
python example_usage.py
```

이 스크립트는 다음을 시연합니다:
- 샘플 데이터 생성
- 데이터 전처리
- 모델 생성 및 훈련
- 약물 타겟 예측
- 불확실성 추정
- 모델 저장 및 로드

### 5. 모델 아키텍처

#### 각 오믹스 데이터 인코더
- 입력 → Dense(512) → BatchNorm → ReLU → Dropout
- → Dense(256) → BatchNorm → ReLU → Dropout
- → Dense(128) → BatchNorm → ReLU → Dropout

#### Attention 기반 융합
- Query, Key, Value 변환을 통한 Self-Attention
- 각 오믹스 데이터의 중요도 자동 학습
- 가중 평균을 통한 통합 표현 생성

#### 타겟 예측 헤드
- 융합된 표현 → Dense(256) → ReLU → Dropout
- → Dense(128) → ReLU → Dropout
- → Dense(n_targets) → Sigmoid

## 제한사항 및 향후 개선 사항

### PDB 뷰어 제한사항
1. π-π 스태킹 탐지가 단순화됨 (각도 계산 미포함)
2. 염다리(salt bridge) 탐지 구현되지 않음
3. 금속 배위 결합 미지원
4. 단백질-단백질 상호작용 미지원

### 멀티오믹스 AI 시스템 제한사항
1. 샘플 데이터로 훈련된 모델은 실제 예측에 사용 불가
2. 실제 데이터는 사용자가 준비해야 함
3. 대규모 데이터셋에는 GPU가 권장됨
4. 모델 해석성이 제한적

### 향후 개선 계획

#### PDB 뷰어
- [ ] 고급 상호작용 탐지 알고리즘
- [ ] PDB 검색 기능
- [ ] 구조 정렬 및 비교
- [ ] 상호작용 다이어그램 2D 표시
- [ ] 구조 정보 다운로드 기능
- [ ] 다중 리간드 비교
- [ ] 사용자 정의 결합 부위 거리 설정

#### 멀티오믹스 AI 시스템
- [ ] 사전 훈련된 모델 제공
- [ ] 추가 오믹스 데이터 타입 지원 (메타볼로믹스, 에피제노믹스)
- [ ] 설명 가능한 AI (XAI) 기법 통합
- [ ] 웹 기반 인터페이스
- [ ] 약물-타겟 상호작용 예측
- [ ] 환자 층화 및 맞춤 의학 응용
- [ ] 외부 데이터베이스 통합 (DrugBank, TCGA 등)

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

## 참고 문헌

### Multi-Omics Integration
- Hasin, Y., Seldin, M., & Lusis, A. (2017). Multi-omics approaches to disease. Genome Biology, 18(1), 83.
- Subramanian, I., et al. (2020). Multi-omics Data Integration, Interpretation, and Its Application. Bioinformatics and Biology Insights, 14.

### Deep Learning for Drug Discovery
- Chen, H., et al. (2018). The rise of deep learning in drug discovery. Drug Discovery Today, 23(6), 1241-1250.
- Vaswani, A., et al. (2017). Attention is all you need. Advances in Neural Information Processing Systems.

### Bioinformatics
- Cock, P. J., et al. (2009). Biopython: freely available Python tools for computational molecular biology and bioinformatics. Bioinformatics, 25(11), 1422-1423.

## 개발자

Claude Code - Integrated Bioinformatics Platform

## 버전

2.0.0 - 멀티오믹스 AI 시스템 추가
1.0.0 - 초기 릴리스 (PDB 뷰어)
