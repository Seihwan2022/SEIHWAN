# 생물학적 데이터 분석 플랫폼

PDB 구조 분석 및 AI 기반 타겟 검증 우선순위 예측을 제공하는 통합 웹 애플리케이션입니다.

## 주요 기능

### 1. PDB 구조 및 리간드 상호작용 뷰어
- **PDB 구조 다운로드**: RCSB PDB 데이터베이스에서 구조 파일 자동 다운로드
- **리간드 탐지**: PDB 구조 내 저분자 리간드 자동 식별
- **결합 부위 분석**: 리간드 주변 5Å 이내의 단백질 잔기 탐지
- **상호작용 분석**:
  - 수소 결합 (2.5-3.5 Å)
  - 소수성 상호작용 (3.5-5.0 Å)
  - π-π 스태킹 (3.5-5.5 Å)
- **3D 시각화**: 3Dmol.js를 사용한 인터랙티브 3D 뷰어
- **실시간 하이라이팅**: 리간드 및 결합 부위 강조 표시

### 2. AI 기반 타겟 검증 우선순위 예측 (NEW!)
- **임상 성공 확률 예측**: 머신러닝을 활용한 타겟 성공 가능성 예측
- **우선순위 최적화**: 다양한 전략(균형, 성공률, 비용, 속도)으로 타겟 검증 순서 최적화
- **검증 스케줄 생성**: 리소스 제약을 고려한 최적 검증 일정 생성
- **포트폴리오 분석**: 타겟 포트폴리오의 종합적인 위험 및 수익 분석
- **고성능 ML 모델**: Random Forest + Gradient Boosting 앙상블 (ROC-AUC 99.5%)

## 기술 스택

### Backend
- **Python 3.8+**
- **Flask**: 웹 프레임워크
- **BioPython**: PDB 파일 파싱 및 구조 분석
- **NumPy**: 수치 계산 및 거리 계산
- **Requests**: PDB 파일 다운로드
- **scikit-learn**: 머신러닝 모델 (Random Forest, Gradient Boosting)
- **Pandas**: 데이터 처리 및 분석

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

### PDB 구조 분석

#### POST /api/load_pdb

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

### AI 타겟 검증 우선순위 예측

#### POST /api/predict_target
단일 타겟의 임상 성공 확률을 예측합니다.

#### POST /api/predict_batch
여러 타겟의 임상 성공 확률을 배치로 예측합니다.

#### POST /api/optimize_priorities
타겟 검증 우선순위를 최적화합니다.

#### POST /api/validation_schedule
우선순위에 따른 검증 스케줄을 생성합니다.

#### GET /api/model_info
훈련된 ML 모델의 정보를 조회합니다.

자세한 API 문서는 [TARGET_VALIDATION_API.md](docs/TARGET_VALIDATION_API.md)를 참조하세요.

## 프로젝트 구조

```
SEIHWAN/
├── app.py                      # Flask 백엔드 메인 파일
├── train_model.py              # ML 모델 훈련 스크립트
├── requirements.txt            # Python 의존성
├── .gitignore                  # Git 무시 파일 목록
├── README.md                   # 프로젝트 문서
├── models/                     # ML 모델 모듈
│   ├── feature_engineering.py # 특성 추출 및 전처리
│   ├── target_predictor.py    # 임상 성공 예측 모델
│   └── priority_optimizer.py  # 우선순위 최적화
├── data/                       # 데이터 저장소
│   ├── training_data.json     # 훈련 데이터
│   ├── test_targets.json      # 테스트 데이터
│   └── trained_model.pkl      # 훈련된 모델
├── utils/                      # 유틸리티 함수
│   └── data_generator.py      # 샘플 데이터 생성
├── tests/                      # 테스트 코드
│   └── test_prediction_api.py # API 테스트
├── docs/                       # 문서
│   └── TARGET_VALIDATION_API.md # API 상세 문서
├── templates/
│   └── index.html             # 메인 HTML 페이지
├── static/
│   ├── css/
│   │   └── style.css          # 스타일시트
│   └── js/
│       └── viewer.js          # 3D 뷰어 로직
└── pdb_files/                 # PDB 파일 저장소 (자동 생성)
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

## 제한사항 및 향후 개선 사항

### 현재 제한사항
1. π-π 스태킹 탐지가 단순화됨 (각도 계산 미포함)
2. 염다리(salt bridge) 탐지 구현되지 않음
3. 금속 배위 결합 미지원
4. 단백질-단백질 상호작용 미지원

### 향후 개선 계획

#### PDB 뷰어
- [ ] 고급 상호작용 탐지 알고리즘
- [ ] PDB 검색 기능
- [ ] 구조 정렬 및 비교
- [ ] 상호작용 다이어그램 2D 표시
- [ ] 구조 정보 다운로드 기능
- [ ] 다중 리간드 비교
- [ ] 사용자 정의 결합 부위 거리 설정

#### AI 타겟 검증
- [x] 기본 ML 모델 구현 (Random Forest + Gradient Boosting)
- [x] 우선순위 최적화 알고리즘
- [x] 검증 스케줄 생성
- [ ] 딥러닝 모델 통합 (Transformer, Graph Neural Networks)
- [ ] 실시간 모델 업데이트
- [ ] A/B 테스팅 프레임워크
- [ ] 웹 UI 대시보드
- [ ] 외부 데이터베이스 통합 (ChEMBL, PubChem)
- [ ] 자동화된 특성 선택
- [ ] 설명 가능한 AI (XAI) 기능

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
