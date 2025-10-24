# 질환 특이적 타겟-경로 네트워크 분석 AI 시스템

**그래프 신경망(GNN) 기반 질환별 핵심 타겟 및 보조 타겟 동시 발굴 시스템**

Disease-Specific Target-Pathway Network Analysis AI System with Graph Neural Networks for simultaneous discovery of core and auxiliary targets.

---

## 주요 기능

### 1. 질환-타겟 네트워크 분석
- **GNN 기반 타겟 분류**: Graph Attention Network(GAT)를 사용한 핵심/보조/비타겟 자동 분류
- **Multi-task Learning**: 타겟 분류, 약물성 예측, 질환 관련성 점수를 동시 학습
- **네트워크 시각화**: Cytoscape.js 기반 인터랙티브 네트워크 시각화
- **타겟 순위 시스템**: GNN 예측, 네트워크 중심성, 약물성, 경로 농축도를 통합한 종합 점수

### 2. 네트워크 분석 알고리즘
- **커뮤니티 탐지**: Louvain 알고리즘 기반 모듈 탐지
- **중심성 분석**: Degree, Betweenness, Closeness, PageRank 중심성 계산
- **경로 농축 분석**: 타겟 세트와 생물학적 경로 간의 연관성 분석
- **네트워크 모티프**: 삼각형, 별형, 체인 모티프 탐지

### 3. PDB 구조 뷰어 (기존 기능)
- **3D 구조 시각화**: 3Dmol.js 기반 단백질 구조 뷰어
- **리간드 상호작용 분석**: 수소 결합, 소수성 상호작용, π-π 스태킹
- **결합 부위 분석**: 리간드 주변 결합 부위 자동 탐지

---

## 기술 스택

### Backend
- **Python 3.8+**
- **Flask**: 웹 프레임워크
- **PyTorch**: 딥러닝 프레임워크
- **PyTorch Geometric**: 그래프 신경망 라이브러리
- **NetworkX**: 네트워크 분석
- **BioPython**: 단백질 구조 분석
- **NumPy/SciPy**: 수치 계산
- **scikit-learn**: 머신러닝 유틸리티

### Frontend
- **HTML5/CSS3**: 사용자 인터페이스
- **JavaScript (ES6+)**: 클라이언트 로직
- **Cytoscape.js**: 네트워크 시각화
- **3Dmol.js**: 3D 분자 시각화
- **jQuery**: DOM 조작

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

---

## 실행 방법

### 1. 개발 서버 실행

```bash
python app.py
```

서버가 시작되면 브라우저에서 다음 주소로 접속:
```
http://localhost:5000
```

### 2. 테스트 스크립트 실행

```bash
python test_network_analysis.py
```

테스트 스크립트는 다음을 검증합니다:
- 네트워크 생성
- GNN 모델 예측
- 타겟 순위 매기기
- 네트워크 분석
- 경로 농축 분석

---

## 사용 방법

### 질환-타겟 네트워크 분석

1. **질환 이름 입력**:
   - 질환 이름 입력 (예: Cancer, Alzheimer, Diabetes)
   - "네트워크 분석" 버튼 클릭

2. **네트워크 시각화**:
   - 타겟 노드: 녹색 원형
   - 경로 노드: 주황색 사각형
   - 엣지: 상호작용 관계
   - 마우스로 드래그하여 네트워크 탐색

3. **타겟 필터링**:
   - **핵심 타겟 강조**: 높은 점수의 핵심 타겟 표시
   - **보조 타겟 강조**: 중간 점수의 보조 타겟 표시
   - **경로 표시**: 생물학적 경로 노드 강조

4. **결과 분석**:
   - 타겟 순위 테이블: GNN 예측 기반 종합 순위
   - 경로 농축: 핵심 타겟과 관련된 주요 경로
   - 네트워크 통계: 노드/엣지 수, 밀도, 중심성 등

### PDB 구조 뷰어

1. **PDB ID 입력**:
   - 4자리 PDB ID 입력 (예: 1ATP, 6LU7)
   - "구조 로드" 버튼 클릭

2. **구조 탐색**:
   - 마우스 드래그: 구조 회전
   - 스크롤: 확대/축소

3. **리간드 분석**:
   - 리간드 선택 시 결합 부위 및 상호작용 표시

---

## API 엔드포인트

### POST /api/analyze_disease_network

질환 특이적 타겟-경로 네트워크 분석

**요청:**
```json
{
  "disease_name": "Cancer",
  "use_sample_data": true,
  "top_k": 10
}
```

**응답:**
```json
{
  "disease_id": "DOID_1234",
  "disease_name": "Cancer",
  "network_statistics": {
    "num_nodes": 15,
    "num_edges": 28,
    "num_targets": 10,
    "num_pathways": 5,
    "density": 0.267
  },
  "target_ranking": {
    "summary": {
      "total_targets": 10,
      "core_targets": 3,
      "auxiliary_targets": 4,
      "non_targets": 3
    },
    "rankings": [...]
  },
  "pathway_enrichment": [...],
  "network_visualization": {...}
}
```

### POST /api/get_target_details

특정 타겟의 상세 정보 조회

**요청:**
```json
{
  "disease_name": "Cancer",
  "target_id": "P04637",
  "use_sample_data": true
}
```

### POST /api/compare_targets

여러 타겟 비교 분석

**요청:**
```json
{
  "disease_name": "Cancer",
  "target_ids": ["P04637", "P01112", "P00533"],
  "use_sample_data": true
}
```

### POST /api/load_pdb

PDB 구조 로드 및 리간드 분석

**요청:**
```json
{
  "pdb_id": "1ATP"
}
```

---

## 프로젝트 구조

```
SEIHWAN/
├── app.py                      # Flask 백엔드 메인
├── requirements.txt            # Python 의존성
├── test_network_analysis.py   # 테스트 스크립트
├── data/
│   ├── __init__.py
│   └── network_data.py         # 네트워크 데이터 모델
├── models/
│   ├── __init__.py
│   └── gnn_model.py            # GNN 모델 (GAT, Multi-task)
├── utils/
│   ├── __init__.py
│   ├── target_ranking.py       # 타겟 순위 알고리즘
│   └── network_analysis.py     # 네트워크 분석 유틸리티
├── templates/
│   └── index.html              # 메인 HTML (탭 기반 UI)
├── static/
│   ├── css/
│   │   └── style.css           # 스타일시트
│   └── js/
│       ├── viewer.js           # PDB 뷰어
│       └── network.js          # 네트워크 분석 UI
└── pdb_files/                  # PDB 파일 캐시 (자동 생성)
```

---

## 핵심 알고리즘 설명

### 1. GNN 기반 타겟 분류

**Graph Attention Network (GAT)**를 사용하여 타겟 노드를 분류합니다:

- **입력**: 노드 특징 (confidence score, druggability, expression level 등)
- **아키텍처**:
  - Multi-head attention layers (4 heads)
  - 3 GAT layers with residual connections
  - Classification head (3 classes: core/auxiliary/non-target)
- **출력**: 타겟 분류 + 약물성 점수 + 질환 관련성 점수

### 2. 타겟 순위 알고리즘

다양한 지표를 통합하여 최종 점수 계산:

```
Total Score = 0.30 × GNN_Score
            + 0.20 × Centrality
            + 0.20 × Disease_Association
            + 0.15 × Druggability
            + 0.15 × Pathway_Enrichment
```

**분류 기준**:
- 핵심 타겟 (Core): 점수 ≥ 0.7
- 보조 타겟 (Auxiliary): 0.4 ≤ 점수 < 0.7
- 비타겟 (Non-target): 점수 < 0.4

### 3. 네트워크 중심성

4가지 중심성 지표 결합:
- **Degree Centrality**: 연결 수
- **Betweenness Centrality**: 중개 역할
- **Closeness Centrality**: 평균 거리
- **PageRank**: 중요도 전파

### 4. 경로 농축 분석

타겟 세트와 생물학적 경로 간의 오버랩 계산:

```
Enrichment Score = (Overlap Ratio) × (Pathway Enrichment Score)
```

---

## 샘플 데이터

시스템은 테스트용 샘플 데이터를 제공합니다:

### 샘플 타겟 (Cancer)
- **TP53** (P04637): Tumor protein p53
- **KRAS** (P01112): GTPase KRas
- **EGFR** (P00533): Epidermal growth factor receptor
- **PIK3CA** (P42336): PI3-kinase
- **AKT1** (P31749): AKT kinase
- 기타 5개 타겟...

### 샘플 경로
- **hsa05200**: Pathways in cancer
- **hsa04151**: PI3K-Akt signaling pathway
- **hsa04010**: MAPK signaling pathway
- **hsa04210**: Apoptosis
- **hsa04012**: ErbB signaling pathway

---

## 성능 및 확장성

### 현재 구현
- 소규모 네트워크 (10-100 노드) 실시간 분석
- 샘플 데이터 기반 프로토타입

### 실제 데이터 통합 (향후)
- **DisGeNET**: 질환-유전자 연관성
- **STRING**: 단백질-단백질 상호작용
- **KEGG/Reactome**: 생물학적 경로
- **DrugBank**: 약물 정보
- **OpenTargets**: 타겟 검증 데이터

---

## 향후 개선 사항

### 단기 목표
- [ ] 실제 데이터베이스 연동 (DisGeNET, STRING, KEGG)
- [ ] GNN 모델 학습 파이프라인
- [ ] 타겟 우선순위 검증 (Known drugs)
- [ ] 배치 분석 기능

### 장기 목표
- [ ] 다중 질환 비교 분석
- [ ] 시계열 네트워크 분석
- [ ] 신약 재창출 (Drug Repurposing)
- [ ] 타겟 조합 예측 (Combination therapy)
- [ ] 클라우드 배포 (AWS/GCP)

---

## 문제 해결

### 문제: PyTorch Geometric 설치 오류
```bash
# PyTorch 먼저 설치
pip install torch==2.1.2

# PyTorch Geometric 설치
pip install torch-geometric
```

### 문제: NetworkX 커뮤니티 탐지 실패
```bash
# python-louvain 설치
pip install python-louvain
```

### 문제: 메모리 부족
- 큰 네트워크는 배치 처리 사용
- `top_k` 파라미터로 결과 제한

---

## 인용

이 시스템을 사용하는 경우 다음을 인용해 주세요:

```
Disease-Specific Target-Pathway Network Analysis AI System
Graph Neural Network-based simultaneous discovery of core and auxiliary targets
```

---

## 라이선스

MIT License

---

## 참고 자료

### 그래프 신경망
- [PyTorch Geometric Documentation](https://pytorch-geometric.readthedocs.io/)
- [Graph Attention Networks (GAT)](https://arxiv.org/abs/1710.10903)

### 네트워크 분석
- [NetworkX Documentation](https://networkx.org/)
- [Cytoscape.js](https://js.cytoscape.org/)

### 생물정보학
- [RCSB PDB](https://www.rcsb.org/)
- [KEGG Pathway Database](https://www.genome.jp/kegg/pathway.html)
- [STRING Database](https://string-db.org/)
- [DisGeNET](https://www.disgenet.org/)

---

## 개발자

Claude Code - Disease-Target Network Analysis AI System

---

## 버전

**2.0.0** - GNN 기반 타겟 발굴 시스템 추가
- Graph Neural Network 모델 (GAT)
- 타겟 순위 알고리즘
- 네트워크 분석 유틸리티
- Cytoscape.js 시각화

**1.0.0** - PDB 구조 뷰어 초기 릴리스
