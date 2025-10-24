# ChEMBL 화학 구조 검색 & PDB 뷰어

ChEMBL API를 활용한 화학 구조 검색 시스템과 PDB 구조 시각화 도구를 통합한 웹 애플리케이션입니다.

## 주요 기능

### 화학 구조 검색 (ChEMBL API)
- **부분구조 검색**: 특정 부분 구조를 포함하는 모든 화합물 검색
- **유사구조 검색**: 주어진 구조와 유사한 화합물 검색 (유사도 조절 가능)
- **텍스트 검색**: 화합물 이름이나 ChEMBL ID로 검색
- **분자 에디터**: JSME를 사용한 직관적인 화학 구조 그리기
- **SMILES 지원**: SMILES 문자열로 구조 입력 및 표시

### PDB 구조 뷰어
- **PDB 구조 다운로드**: RCSB PDB 데이터베이스에서 구조 파일 자동 다운로드
- **리간드 탐지**: PDB 구조 내 저분자 리간드 자동 식별
- **결합 부위 분석**: 리간드 주변 5Å 이내의 단백질 잔기 탐지
- **상호작용 분석**:
  - 수소 결합 (2.5-3.5 Å)
  - 소수성 상호작용 (3.5-5.0 Å)
  - π-π 스태킹 (3.5-5.5 Å)
- **3D 시각화**: 3Dmol.js를 사용한 인터랙티브 3D 뷰어
- **실시간 하이라이팅**: 리간드 및 결합 부위 강조 표시

## 기술 스택

### Backend
- **Python 3.8+**
- **Flask**: 웹 프레임워크
- **BioPython**: PDB 파일 파싱 및 구조 분석
- **NumPy**: 수치 계산 및 거리 계산
- **Requests**: PDB 파일 다운로드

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

### 화학 구조 검색

1. **"화학 구조 검색" 탭 선택**

2. **검색 유형 선택**:
   - 부분구조 검색
   - 유사구조 검색 (유사도 임계값 조절 가능: 50-100%)
   - 텍스트 검색

3. **구조 입력** (부분구조/유사구조 검색):
   - JSME 에디터에서 직접 화학 구조 그리기
   - 또는 SMILES 문자열 입력 (예: `CC(=O)Oc1ccccc1C(=O)O`)
   - "SMILES 가져오기" 버튼으로 그린 구조를 SMILES로 변환

4. **텍스트 검색**:
   - 화합물 이름 (예: aspirin) 또는 ChEMBL ID (예: CHEMBL25) 입력

5. **검색 실행**:
   - 최대 결과 수 설정 (1-100, 기본값: 50)
   - "검색 실행" 버튼 클릭

6. **검색 결과 확인**:
   - 화합물 구조 이미지
   - ChEMBL ID (클릭하면 ChEMBL 상세 페이지로 이동)
   - 화합물 이름, 분자식, 분자량
   - 유사도 (유사구조 검색의 경우)
   - 최대 임상 단계
   - SMILES 문자열

### 검색 예제

**부분구조 검색**:
- SMILES: `c1ccccc1` (벤젠 고리를 포함하는 모든 화합물)
- SMILES: `C(=O)O` (카르복실기를 포함하는 모든 화합물)

**유사구조 검색**:
- SMILES: `CC(=O)Oc1ccccc1C(=O)O` (아스피린)
- 유사도: 70%

**텍스트 검색**:
- Query: `aspirin`, `ibuprofen`, `CHEMBL25`

### PDB 구조 뷰어

1. **"PDB 뷰어" 탭 선택**

2. **PDB ID 입력**:
   - 4자리 PDB ID를 입력 (예: 1ATP, 3HHR, 6LU7)
   - "구조 로드" 버튼 클릭 또는 Enter 키 입력

3. **구조 탐색**:
   - 마우스 드래그: 구조 회전
   - 마우스 스크롤: 확대/축소
   - 오른쪽 클릭+드래그: 구조 이동

4. **리간드 선택**:
   - 우측 패널의 리간드 목록에서 원하는 리간드 클릭
   - 자동으로 결합 부위 및 상호작용 정보 표시

5. **뷰어 컨트롤**:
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

### ChEMBL 검색 API

#### POST /api/search/substructure
부분구조 검색을 수행합니다.

**요청 본문:**
```json
{
  "smiles": "c1ccccc1",
  "max_results": 50
}
```

**응답:**
```json
{
  "search_type": "substructure",
  "query": "c1ccccc1",
  "num_results": 50,
  "results": [
    {
      "chembl_id": "CHEMBL25",
      "smiles": "CC(=O)Oc1ccccc1C(=O)O",
      "molecular_formula": "C9H8O4",
      "molecular_weight": "180.16",
      "pref_name": "ASPIRIN",
      "max_phase": 4
    }
  ]
}
```

#### POST /api/search/similarity
유사구조 검색을 수행합니다.

**요청 본문:**
```json
{
  "smiles": "CC(=O)Oc1ccccc1C(=O)O",
  "similarity": 70,
  "max_results": 50
}
```

**응답:**
```json
{
  "search_type": "similarity",
  "query": "CC(=O)Oc1ccccc1C(=O)O",
  "similarity_threshold": 70,
  "num_results": 25,
  "results": [
    {
      "chembl_id": "CHEMBL25",
      "smiles": "CC(=O)Oc1ccccc1C(=O)O",
      "molecular_formula": "C9H8O4",
      "molecular_weight": "180.16",
      "pref_name": "ASPIRIN",
      "similarity": 1.0,
      "max_phase": 4
    }
  ]
}
```

#### POST /api/search/text
텍스트 검색을 수행합니다.

**요청 본문:**
```json
{
  "query": "aspirin",
  "max_results": 50
}
```

**응답:**
```json
{
  "search_type": "text",
  "query": "aspirin",
  "num_results": 10,
  "results": [
    {
      "chembl_id": "CHEMBL25",
      "smiles": "CC(=O)Oc1ccccc1C(=O)O",
      "molecular_formula": "C9H8O4",
      "molecular_weight": "180.16",
      "pref_name": "ASPIRIN",
      "max_phase": 4
    }
  ]
}
```

### PDB 뷰어 API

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

## 프로젝트 구조

```
SEIHWAN/
├── app.py                 # Flask 백엔드 메인 파일
├── requirements.txt       # Python 의존성
├── .gitignore            # Git 무시 파일 목록
├── README.md             # 프로젝트 문서
├── templates/
│   └── index.html        # 메인 HTML 페이지 (탭 기반 UI)
├── static/
│   ├── css/
│   │   └── style.css     # 스타일시트 (검색 + 뷰어)
│   └── js/
│       ├── search.js     # 화학 구조 검색 JavaScript
│       └── viewer.js     # PDB 3D 뷰어 JavaScript
└── pdb_files/            # 다운로드된 PDB 파일 저장 (자동 생성)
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
- [ ] 고급 상호작용 탐지 알고리즘
- [ ] PDB 검색 기능
- [ ] 구조 정렬 및 비교
- [ ] 상호작용 다이어그램 2D 표시
- [ ] 구조 정보 다운로드 기능
- [ ] 다중 리간드 비교
- [ ] 사용자 정의 결합 부위 거리 설정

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

- [ChEMBL Database](https://www.ebi.ac.uk/chembl/)
- [ChEMBL API Documentation](https://chembl.gitbook.io/chembl-interface-documentation/web-services/chembl-data-web-services)
- [RCSB PDB](https://www.rcsb.org/)
- [BioPython Documentation](https://biopython.org/)
- [3Dmol.js Documentation](https://3dmol.csb.pitt.edu/)
- [JSME Molecule Editor](https://peter-ertl.com/jsme/)
- [Flask Documentation](https://flask.palletsprojects.com/)

## 개발자

Claude Code - ChEMBL Chemical Structure Search & PDB Viewer

## 버전

2.0.0 - ChEMBL 화학 구조 검색 기능 추가
- ChEMBL API 통합 (부분구조, 유사구조, 텍스트 검색)
- JSME 분자 에디터 통합
- 탭 기반 UI로 검색과 뷰어 통합

1.0.0 - 초기 릴리스
- PDB 구조 다운로드 및 시각화
- 리간드 상호작용 분석
