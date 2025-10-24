# 동적 결합 모드 예측 AI (Dynamic Binding Mode Prediction AI)

분자동역학 시뮬레이션 데이터 학습을 통한 시간 의존적 결합 양상 예측 시스템

PDB 구조를 다운로드하고 저분자 리간드(ligand)의 결합 부위 및 상호작용을 3D로 시각화하며, **딥러닝 기반 시계열 분석을 통해 동적 결합 모드를 예측**하는 웹 애플리케이션입니다.

## 주요 기능

### 기존 기능 (정적 분석)
- **PDB 구조 다운로드**: RCSB PDB 데이터베이스에서 구조 파일 자동 다운로드
- **리간드 탐지**: PDB 구조 내 저분자 리간드 자동 식별
- **결합 부위 분석**: 리간드 주변 5Å 이내의 단백질 잔기 탐지
- **상호작용 분석**:
  - 수소 결합 (2.5-3.5 Å)
  - 소수성 상호작용 (3.5-5.0 Å)
  - π-π 스태킹 (3.5-5.5 Å)
- **3D 시각화**: 3Dmol.js를 사용한 인터랙티브 3D 뷰어
- **실시간 하이라이팅**: 리간드 및 결합 부위 강조 표시

### 새로운 기능 (동적 예측) ⭐NEW
- **MD 트라젝토리 처리**: 분자동역학 시뮬레이션 데이터 분석
- **시계열 딥러닝 모델**: LSTM 기반 동적 결합 패턴 학습
- **미래 트라젝토리 예측**: 시간에 따른 결합 양상 변화 예측
- **결합 안정성 분석**: 결합 안정성 정량화 및 분류
- **불확실성 추정**: 몬테카를로 드롭아웃을 통한 예측 신뢰구간
- **배치 분석**: 여러 시나리오 동시 분석

## 기술 스택

### Backend
- **Python 3.8+**
- **Flask**: 웹 프레임워크
- **BioPython**: PDB 파일 파싱 및 구조 분석
- **NumPy**: 수치 계산 및 거리 계산
- **Requests**: PDB 파일 다운로드
- **PyTorch**: 딥러닝 프레임워크
- **Pandas**: 시계열 데이터 처리
- **Scikit-learn**: 데이터 전처리 및 평가
- **Matplotlib**: 결과 시각화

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
├── app.py                      # Flask 백엔드 메인 파일
├── requirements.txt            # Python 의존성
├── README.md                   # 프로젝트 문서
├── test_dynamic_binding.py     # 테스트 스크립트
├── example_usage.py            # 사용 예제
├── ml/                         # 머신러닝 모듈 (NEW)
│   ├── __init__.py
│   ├── md_processor.py         # MD 트라젝토리 처리
│   ├── dynamic_binding_model.py # LSTM 모델 정의
│   ├── training.py             # 학습 파이프라인
│   ├── prediction.py           # 예측 인터페이스
│   └── pipeline.py             # 전체 파이프라인
├── templates/
│   └── index.html              # 메인 HTML 페이지
├── static/
│   ├── css/
│   │   └── style.css           # 스타일시트
│   └── js/
│       └── viewer.js           # 3D 뷰어 및 클라이언트 로직
├── pdb_files/                  # 다운로드된 PDB 파일 (자동 생성)
├── models/                     # 학습된 모델 저장 (자동 생성)
├── data/                       # 데이터 저장 (자동 생성)
└── results/                    # 결과 저장 (자동 생성)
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

## 동적 결합 모드 예측 사용법

### 1. 빠른 시작

```python
from ml.pipeline import run_full_pipeline

# 전체 파이프라인 한 번에 실행
pipeline = run_full_pipeline(
    pdb_file='pdb_files/1atp.pdb',
    ligand_resname='ATP',
    n_frames=200,    # 생성할 트라젝토리 프레임 수
    epochs=100,      # 학습 에포크
    save_dir='models/my_model'
)
```

### 2. API 엔드포인트

#### 모델 학습
```bash
POST /api/train_dynamic_model
Content-Type: application/json

{
  "pdb_id": "1ATP",
  "ligand_resname": "ATP",
  "n_frames": 200,
  "epochs": 100
}
```

#### 동적 예측
```bash
POST /api/predict_dynamics
Content-Type: application/json

{
  "pdb_id": "1ATP",
  "ligand_resname": "ATP",
  "n_steps": 50,
  "use_existing_model": true
}
```

#### 안정성 분석
```bash
POST /api/analyze_stability
Content-Type: application/json

{
  "pdb_id": "1ATP",
  "ligand_resname": "ATP"
}
```

#### 모델 목록 조회
```bash
GET /api/list_models
```

### 3. Python 스크립트 사용

```python
# 테스트 실행
python test_dynamic_binding.py

# 사용 예제 실행
python example_usage.py

# 자동 모드로 예제 실행
python example_usage.py --auto
```

### 4. 단계별 사용

```python
from ml.pipeline import DynamicBindingPipeline

# 파이프라인 초기화
pipeline = DynamicBindingPipeline(
    sequence_length=10,
    prediction_horizon=1,
    cutoff_distance=5.0
)

# 데이터 생성
df = pipeline.process_trajectory_data(
    pdb_file='pdb_files/1atp.pdb',
    ligand_resname='ATP',
    n_frames=100
)

# 학습 데이터 준비
X, y = pipeline.prepare_training_data(df)

# 모델 생성 및 학습
pipeline.build_model(input_size=X.shape[-1])
pipeline.train(X, y, epochs=50, save_dir='models/my_model')

# 예측기 생성
pipeline.create_predictor(model_path='models/my_model/best_model.pth')

# 예측
feature_cols = [col for col in df.columns if col not in ['frame', 'time']]
initial_sequence = df[feature_cols].iloc[:10].values
result = pipeline.predict_future(initial_sequence, n_steps=50)

print(f"결합 모드: {result['binding_mode']}")
print(f"안정성 점수: {result['stability']['stability_score']:.4f}")
```

## 모델 아키텍처

### LSTM 기반 시계열 모델

```
Input: (batch, sequence_length, features)
   ↓
BatchNorm1d
   ↓
Bidirectional LSTM (2 layers, hidden_size=128)
   ↓
Attention Mechanism
   ↓
Fully Connected Layers (128 → 64 → features)
   ↓
Residual Connection
   ↓
Output: (batch, features)
```

### 주요 특징
- **양방향 LSTM**: 과거와 미래 패턴 동시 학습
- **어텐션 메커니즘**: 중요한 시점 강조
- **잔차 연결**: 깊은 네트워크 학습 안정화
- **드롭아웃**: 과적합 방지
- **배치 정규화**: 학습 안정성 향상

## 제한사항 및 향후 개선 사항

### 현재 제한사항
1. π-π 스태킹 탐지가 단순화됨 (각도 계산 미포함)
2. 염다리(salt bridge) 탐지 구현되지 않음
3. 금속 배위 결합 미지원
4. 단백질-단백질 상호작용 미지원
5. 실제 MD 시뮬레이션 데이터 대신 합성 데이터 사용

### 향후 개선 계획
- [ ] 실제 MD 트라젝토리 (DCD, XTC) 파일 지원
- [ ] 고급 상호작용 탐지 알고리즘
- [ ] Transformer 기반 모델 구현
- [ ] 그래프 신경망 (GNN) 통합
- [ ] 약물-표적 친화도 예측
- [ ] 실시간 웹 인터페이스 통합
- [ ] GPU 가속 지원
- [ ] 분산 학습 지원
- [ ] PDB 검색 기능
- [ ] 구조 정렬 및 비교
- [ ] 상호작용 다이어그램 2D 표시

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

Claude Code - PDB Interaction Viewer

## 버전

1.0.0 - 초기 릴리스
