# SEIHWAN - 화학 구조 분석 플랫폼

PDB 구조 뷰어 및 2D 화학 구조 편집기를 통합한 웹 기반 화학 구조 분석 도구입니다.

## 주요 기능

### 1. 2D Chemical Structure Editor (ChemDraw)
- **완전한 화학 구조 편집**: ChemDraw, Biovia Draw 스타일의 전문적인 2D 화학 구조 편집기
- **원자 및 결합 그리기**:
  - 다양한 원소 지원 (C, N, O, S, P, F, Cl, Br, I, H 등)
  - 결합 타입: 단일, 이중, 삼중, 방향족 결합
  - 입체화학: 쐐기형 결합(wedge), 해시 결합(hash)
- **고리 구조 템플릿**:
  - 3~8각형 고리 (cyclopropane ~ cyclooctane)
  - 벤젠 고리
  - 융합 고리 구조
- **작용기 템플릿**: 카르복실기(-COOH), 아미노기(-NH2), 하이드록실기(-OH), 메틸기(-CH3), 페닐기(-Ph) 등
- **전하 및 라디칼**: 양이온, 음이온, 라디칼 표시
- **파일 입출력**:
  - MOL/SDF 파일 가져오기/내보내기
  - SMILES 문자열 가져오기/내보내기
  - PNG, SVG 이미지 내보내기
- **분자 정보**:
  - 자동 분자식 계산 (Hill notation)
  - 분자량 계산
  - 원자/결합/고리 개수 통계
- **편집 기능**:
  - 선택, 이동, 복사, 붙여넣기
  - 되돌리기/다시하기 (Undo/Redo)
  - 구조 자동 정리 (Clean Up)
  - 확대/축소 및 화면 맞춤
- **키보드 단축키**: Ctrl+Z (Undo), Ctrl+Y (Redo), Ctrl+C/V (Copy/Paste), Del (Delete) 등

### 2. PDB 구조 뷰어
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
http://localhost:5000          # PDB 구조 뷰어
http://localhost:5000/chemdraw # 2D 화학 구조 편집기
```

## 사용 방법

### 2D Chemical Structure Editor

1. **도구 선택**:
   - 왼쪽 툴바에서 원하는 도구 선택
   - 원자 버튼을 클릭하여 원소 선택
   - 결합 도구로 단일/이중/삼중 결합 그리기

2. **구조 그리기**:
   - 캔버스를 클릭하여 원자 추가
   - 원자에서 드래그하여 결합 생성
   - 기존 원자를 클릭하여 원소 변경
   - 고리 템플릿을 클릭하여 고리 구조 추가

3. **편집 기능**:
   - 선택 도구로 원자/결합 선택
   - 드래그하여 이동
   - Delete 키로 삭제
   - Ctrl+C/V로 복사/붙여넣기

4. **파일 작업**:
   - 우측 패널에서 Import/Export SMILES
   - Import/Export MOL 파일
   - 상단 툴바에서 PNG/SVG로 내보내기

5. **키보드 단축키**:
   - `V`: 선택 도구
   - `M`: 이동 도구
   - `E`: 지우개 도구
   - `1/2/3`: 단일/이중/삼중 결합
   - `Ctrl+Z/Y`: 되돌리기/다시하기
   - `Ctrl+S`: 저장
   - `+/-`: 확대/축소
   - `Del`: 선택 항목 삭제

### PDB 구조 뷰어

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
├── app.py                        # Flask 백엔드 메인 파일
├── requirements.txt              # Python 의존성
├── .gitignore                    # Git 무시 파일 목록
├── README.md                     # 프로젝트 문서
├── templates/
│   ├── index.html                # PDB 뷰어 HTML 페이지
│   └── chemdraw.html             # 2D 화학 구조 편집기 HTML 페이지
├── static/
│   ├── css/
│   │   ├── style.css             # PDB 뷰어 스타일시트
│   │   └── chemdraw.css          # ChemDraw 스타일시트
│   └── js/
│       ├── viewer.js             # 3D 뷰어 클라이언트 로직
│       └── chemdraw/
│           ├── atom.js           # 원자 클래스
│           ├── bond.js           # 결합 클래스
│           ├── molecule.js       # 분자 클래스
│           ├── tools.js          # 도구 유틸리티
│           ├── templates.js      # 구조 템플릿
│           ├── fileio.js         # 파일 입출력 (MOL, SMILES, SVG)
│           └── chemdraw.js       # 메인 편집기 애플리케이션
└── pdb_files/                    # 다운로드된 PDB 파일 저장 (자동 생성)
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

- [RCSB PDB](https://www.rcsb.org/)
- [BioPython Documentation](https://biopython.org/)
- [3Dmol.js Documentation](https://3dmol.csb.pitt.edu/)
- [Flask Documentation](https://flask.palletsprojects.com/)

## 개발자

Claude Code - PDB Interaction Viewer

## 버전

1.0.0 - 초기 릴리스
