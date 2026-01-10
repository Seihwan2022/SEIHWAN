# PDB 구조 분석 및 정렬 도구

PDB 구조를 다운로드하고 저분자 리간드(ligand)의 결합 부위 및 상호작용을 분석하며, 다중 단백질 구조의 Sequence/Structure Alignment를 수행하는 웹 애플리케이션입니다.

## 주요 기능

### 1. 리간드 상호작용 뷰어
- **PDB 구조 다운로드**: RCSB PDB 데이터베이스에서 구조 파일 자동 다운로드
- **리간드 탐지**: PDB 구조 내 저분자 리간드 자동 식별
- **결합 부위 분석**: 리간드 주변 5Å 이내의 단백질 잔기 탐지
- **상호작용 분석**:
  - 수소 결합 (2.5-3.5 Å)
  - 소수성 상호작용 (3.5-5.0 Å)
  - π-π 스태킹 (3.5-5.5 Å)
- **3D 시각화**: 3Dmol.js를 사용한 인터랙티브 3D 뷰어

### 2. 단백질 구조 정렬 도구 (NEW!)
- **타겟 단백질 검색**: 단백질 이름으로 RCSB PDB 검색
- **Co-crystal 구조 필터링**: 리간드가 포함된 구조만 선별
- **다중 PDB 다운로드**: 선택한 여러 PDB 구조 일괄 다운로드
- **Sequence Alignment**: 서열 기반 정렬 및 유사도 계산
- **3D Structure Alignment**: 구조 기반 정렬 (RMSD 계산)
- **겹침 구조 시각화**: 정렬된 여러 구조를 3D로 겹쳐서 표시
- **정렬 결과 다운로드**: 정렬된 PDB 파일 ZIP 다운로드

## 기술 스택

### Backend
- **Python 3.8+**
- **Flask**: 웹 프레임워크
- **BioPython**: PDB 파일 파싱, 구조 분석, Sequence/Structure Alignment
- **NumPy/SciPy**: 수치 계산 및 거리 계산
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
http://localhost:5000          # 리간드 상호작용 뷰어
http://localhost:5000/alignment  # 구조 정렬 도구
```

## 사용 방법

### 리간드 상호작용 뷰어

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

### 단백질 구조 정렬 도구

1. **타겟 단백질 검색**:
   - 단백질 이름 입력 (예: CDK2, EGFR, ACE2, HIV protease)
   - 검색 버튼 클릭

2. **구조 선택**:
   - 검색된 Co-crystal 구조 중 원하는 구조들 체크박스 선택
   - "전체 선택" 버튼으로 모든 구조 선택 가능

3. **구조 정렬 수행**:
   - 기준 구조(Reference) 선택
   - "정렬 수행" 버튼 클릭
   - Sequence Alignment와 Structure Alignment 자동 수행

4. **결과 확인**:
   - 3D 뷰어에서 겹쳐진 구조 확인
   - 각 구조의 RMSD 및 서열 유사도 확인
   - Sequence Alignment 결과 확인
   - 리간드 위치 비교

5. **결과 다운로드**:
   - "정렬된 구조 다운로드" 버튼으로 ZIP 파일 다운로드
   - PyMOL, Chimera 등에서 열 수 있는 PDB 파일 포함

## 예제 단백질 타겟

| 타겟 이름 | 설명 |
|-----------|------|
| CDK2 | Cyclin-dependent kinase 2 |
| EGFR | Epidermal growth factor receptor |
| ACE2 | Angiotensin-converting enzyme 2 |
| HIV protease | HIV-1 프로테아제 |
| BACE1 | Beta-secretase 1 |
| HSP90 | Heat shock protein 90 |

## API 엔드포인트

### POST /api/search_pdb
타겟 단백질명으로 Co-crystal 구조 검색

**요청:**
```json
{
  "target_name": "CDK2",
  "max_results": 20
}
```

### POST /api/align_structures
다중 PDB 구조 정렬 수행

**요청:**
```json
{
  "pdb_ids": ["1HCL", "1FIN", "1AQ1"],
  "reference_pdb": "1HCL"
}
```

**응답:**
```json
{
  "session_id": "20240115_123456",
  "reference_pdb": "1HCL",
  "alignment_results": [
    {
      "pdb_id": "1HCL",
      "is_reference": true,
      "rmsd": 0.0,
      "sequence_identity": 100.0
    },
    {
      "pdb_id": "1FIN",
      "is_reference": false,
      "rmsd": 0.892,
      "sequence_identity": 95.3
    }
  ],
  "aligned_pdb_contents": {...},
  "ligands": {...}
}
```

### POST /api/download_aligned
정렬된 구조 ZIP 파일 다운로드

**요청:**
```json
{
  "session_id": "20240115_123456"
}
```

### POST /api/load_pdb
단일 PDB 구조 로드 및 리간드 분석

**요청:**
```json
{
  "pdb_id": "1ATP"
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
│   ├── index.html        # 리간드 상호작용 뷰어 페이지
│   └── alignment.html    # 구조 정렬 도구 페이지
├── static/
│   ├── css/
│   │   ├── style.css     # 메인 스타일시트
│   │   └── alignment.css # 정렬 도구 스타일시트
│   └── js/
│       ├── viewer.js     # 리간드 뷰어 로직
│       └── alignment.js  # 구조 정렬 로직
├── pdb_files/            # 다운로드된 PDB 파일 저장 (자동 생성)
└── aligned_structures/   # 정렬된 구조 저장 (자동 생성)
```

## 주요 알고리즘 설명

### 1. Sequence Alignment
- BioPython의 PairwiseAligner 사용
- Global alignment with scoring matrix
- Match: +2, Mismatch: -1
- Gap open: -10, Gap extend: -0.5
- Identity percentage 계산

### 2. Structure Alignment
- CA (Carbon Alpha) 원자 기반 정렬
- BioPython의 Superimposer 사용
- Rotation matrix 및 Translation vector 계산
- RMSD (Root Mean Square Deviation) 계산

### 3. 상호작용 분석

#### 수소 결합
- 거리 기준: 2.5-3.5 Å
- Donor/Acceptor 원자: N, O

#### 소수성 상호작용
- 거리 기준: 3.5-5.0 Å
- 소수성 잔기: ALA, VAL, LEU, ILE, MET, PHE, TRP, PRO

#### π-π 스태킹
- 거리 기준: 3.5-5.5 Å
- 방향족 잔기: PHE, TYR, TRP, HIS

## 문제 해결

### 문제: 검색 결과가 없음
- 단백질 이름 스펠링 확인
- 다른 동의어로 검색 시도
- RCSB PDB 서버 상태 확인

### 문제: 정렬 실패
- 구조 간 서열 유사도가 너무 낮을 수 있음
- 최소 2개 이상의 구조 선택 확인

### 문제: 3D 뷰어가 표시되지 않음
- 브라우저 JavaScript 활성화 확인
- 최신 브라우저 사용 권장 (Chrome, Firefox, Edge)

## 라이선스

MIT License

## 참고 자료

- [RCSB PDB](https://www.rcsb.org/)
- [RCSB PDB Search API](https://search.rcsb.org/)
- [BioPython Documentation](https://biopython.org/)
- [3Dmol.js Documentation](https://3dmol.csb.pitt.edu/)
- [Flask Documentation](https://flask.palletsprojects.com/)

## 버전

- 1.0.0 - 초기 릴리스 (리간드 상호작용 뷰어)
- 2.0.0 - 단백질 구조 정렬 도구 추가
