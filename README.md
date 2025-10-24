# 분자 양자 계산 및 시각화 뷰어

분자 구조를 3D로 시각화하고 양자화학 계산을 수행하는 통합 웹 애플리케이션입니다. Gaussian, GAMESS 같은 양자화학 소프트웨어와 Spartan 같은 분자 시각화 프로그램의 기능을 제공합니다.

## 주요 기능

### 1. PDB 구조 뷰어
- **PDB 구조 다운로드**: RCSB PDB 데이터베이스에서 구조 파일 자동 다운로드
- **리간드 탐지**: PDB 구조 내 저분자 리간드 자동 식별
- **결합 부위 분석**: 리간드 주변 5Å 이내의 단백질 잔기 탐지
- **상호작용 분석**:
  - 수소 결합 (2.5-3.5 Å)
  - 소수성 상호작용 (3.5-5.0 Å)
  - π-π 스태킹 (3.5-5.5 Å)
- **3D 시각화**: 3Dmol.js를 사용한 인터랙티브 3D 뷰어
- **실시간 하이라이팅**: 리간드 및 결합 부위 강조 표시

### 2. 양자 계산 (Quantum Chemistry)
- **SMILES 입력**: 간단한 분자식으로 분자 구조 생성
- **양자화학 계산**:
  - Hartree-Fock (HF) 방법
  - DFT (B3LYP, PBE) 방법
  - 다양한 기저함수 (STO-3G, 6-31G, 6-31G*)
- **에너지 계산**:
  - 총 에너지 (Hartree 및 eV)
  - HOMO/LUMO 에너지
  - HOMO-LUMO 갭
- **전기적 특성**:
  - 쌍극자 모멘트 (Dipole moment)
  - Mulliken 전하 분포
- **분자 특성 계산**:
  - 분자량, LogP (친유성)
  - 수소 결합 공여체/수용체
  - TPSA (극성 표면적)
  - 회전 가능 결합 수
- **구조 최적화**: MMFF 역장을 사용한 기하구조 최적화
- **3D 시각화**: 원자 번호 및 전하 라벨 표시

## 기술 스택

### Backend
- **Python 3.8+**
- **Flask**: 웹 프레임워크
- **BioPython**: PDB 파일 파싱 및 구조 분석
- **PySCF**: 양자화학 계산 엔진
- **RDKit**: 분자 구조 생성 및 처리
- **NumPy**: 수치 계산 및 거리 계산
- **SciPy**: 과학 계산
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

### PDB 구조 뷰어 사용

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

### 양자 계산 사용

1. **SMILES 입력**:
   - SMILES 문자열 입력 (예: CCO, c1ccccc1)
   - 또는 예제 분자 버튼 클릭

2. **계산 설정**:
   - 계산 방법 선택 (HF, B3LYP, PBE)
   - 기저함수 선택 (STO-3G, 6-31G, 6-31G*)

3. **계산 실행**:
   - "양자 계산 실행" 버튼 클릭
   - 계산 완료까지 대기 (수 초~수 분 소요)

4. **결과 확인**:
   - 분자 특성: 분자량, LogP, TPSA 등
   - 에너지: 총 에너지, HOMO/LUMO, 밴드갭
   - 전하 분포: Mulliken 전하 분석

5. **뷰어 컨트롤**:
   - **뷰 리셋**: 초기 시점으로 복원
   - **원자 번호 표시**: 원자 인덱스 라벨 표시
   - **전하 표시**: Mulliken 전하 값 표시

## 예제 분자

### PDB 구조
| PDB ID | 설명 |
|--------|------|
| 1ATP | ATP 합성효소와 ATP |
| 3HHR | HIV 프로테아제와 억제제 |
| 6LU7 | SARS-CoV-2 Main Protease와 억제제 |
| 1HSG | HIV 프로테아제와 인디나비르 |
| 3ERT | 에스트로겐 수용체와 랄록시펜 |

### 양자 계산 SMILES
| SMILES | 분자 |
|--------|------|
| CCO | 에탄올 |
| c1ccccc1 | 벤젠 |
| CC(=O)O | 아세트산 |
| CC(C)O | 이소프로판올 |
| c1ccc(cc1)O | 페놀 |
| CC(C)(C)O | tert-부탄올 |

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
  "ligands": [...]
}
```

### POST /api/quantum/calculate

분자에 대한 양자화학 계산을 수행합니다.

**요청 본문:**
```json
{
  "smiles": "CCO",
  "method": "B3LYP",
  "basis": "sto-3g"
}
```

**응답:**
```json
{
  "smiles": "CCO",
  "canonical_smiles": "CCO",
  "xyz_coordinates": "...",
  "mol_block": "...",
  "molecular_properties": {
    "molecular_weight": 46.07,
    "logP": -0.03,
    ...
  },
  "quantum_results": {
    "total_energy": -154.123,
    "homo_energy": -0.312,
    "lumo_energy": 0.089,
    "homo_lumo_gap": 0.401,
    "dipole_moment": {...},
    "mulliken_charges": [...]
  }
}
```

### POST /api/quantum/optimize

분자 구조를 최적화합니다.

**요청 본문:**
```json
{
  "smiles": "CCO"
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
│   └── index.html        # 메인 HTML 페이지
├── static/
│   ├── css/
│   │   └── style.css     # 스타일시트
│   └── js/
│       └── viewer.js     # 3D 뷰어 및 클라이언트 로직
└── pdb_files/            # 다운로드된 PDB 파일 저장 (자동 생성)
```

## 주요 기능 상세 설명

### 양자화학 계산 엔진

이 프로그램은 **PySCF**(Python-based Simulations of Chemistry Framework)를 사용하여 양자화학 계산을 수행합니다.

#### 지원하는 계산 방법

1. **Hartree-Fock (HF)**:
   - 가장 기본적인 ab initio 방법
   - 빠른 계산 속도
   - 전자 상관관계 미포함

2. **DFT (Density Functional Theory)**:
   - **B3LYP**: 가장 널리 사용되는 DFT 함수
   - **PBE**: 일반화된 기울기 근사 (GGA)
   - 전자 상관관계 포함
   - HF보다 정확하고 CCSD보다 빠름

#### 기저함수 (Basis Sets)

1. **STO-3G**: 최소 기저함수, 빠른 계산
2. **6-31G**: 분할 원자가 기저함수
3. **6-31G***: 중원자에 d-오비탈 추가 (더 정확)

#### 계산되는 물리량

- **총 에너지**: 분자의 전자 에너지
- **HOMO**: 최고 점유 분자 오비탈 에너지
- **LUMO**: 최저 비점유 분자 오비탈 에너지
- **HOMO-LUMO Gap**: 밴드갭, 화학적 반응성 지표
- **쌍극자 모멘트**: 분자의 극성
- **Mulliken 전하**: 각 원자의 부분 전하

### 분자 구조 생성 및 최적화

**RDKit**을 사용하여 SMILES 문자열을 3D 구조로 변환하고 MMFF 역장으로 최적화합니다.

## 계산 성능 및 제한사항

### 성능
- 작은 분자 (< 10 원자): 수 초
- 중간 분자 (10-20 원자): 수십 초
- 큰 분자 (> 20 원자): 수 분 이상

### 권장사항
- 처음 사용 시 STO-3G 기저함수 사용
- 더 정확한 결과가 필요하면 6-31G* 사용
- 매우 큰 분자는 계산 시간이 길어질 수 있음

### 현재 제한사항
1. 단일 구조 최적화만 지원 (반응 경로 미지원)
2. 열역학적 특성 계산 미포함
3. 여기 상태 계산 미지원
4. 솔벤트 효과 미포함

## 향후 개선 계획

- [ ] 구조 최적화 (Geometry Optimization) 구현
- [ ] 진동 주파수 계산 (IR/Raman)
- [ ] 분자 오비탈 시각화
- [ ] NMR/UV-Vis 스펙트럼 예측
- [ ] 반응 에너지 계산
- [ ] 분자 동역학 시뮬레이션
- [ ] XYZ, MOL2 파일 업로드 지원
- [ ] 계산 결과 다운로드 (CSV, JSON)
- [ ] 다중 구조 비교 기능

## 문제 해결

### PDB 관련
- **PDB 다운로드 실패**: 인터넷 연결 및 PDB ID 확인
- **리간드가 표시되지 않음**: 해당 구조에 리간드가 없을 수 있음

### 양자 계산 관련
- **계산이 너무 오래 걸림**: 더 작은 기저함수 사용 (STO-3G)
- **SMILES 오류**: 올바른 SMILES 문법 확인
- **메모리 부족**: 더 작은 분자로 시도

### 3D 뷰어 관련
- **뷰어가 표시되지 않음**: JavaScript 활성화 및 최신 브라우저 사용
- **구조가 보이지 않음**: 페이지 새로고침 시도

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
- [PySCF Documentation](https://pyscf.org/)
- [RDKit Documentation](https://www.rdkit.org/docs/)
- [3Dmol.js Documentation](https://3dmol.csb.pitt.edu/)
- [Flask Documentation](https://flask.palletsprojects.com/)

## 개발자

Claude Code - Molecular Quantum Viewer

## 버전

2.0.0 - 양자화학 계산 기능 추가
- PySCF 기반 양자화학 계산
- RDKit 분자 구조 생성
- SMILES 입력 지원
- 에너지 및 오비탈 계산
- Mulliken 전하 분석

1.0.0 - 초기 릴리스
- PDB 구조 뷰어
- 리간드 상호작용 분석
