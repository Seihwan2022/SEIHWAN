# 설명 가능한 AI(XAI) 기반 단백질-리간드 결합 메커니즘 분석 시스템

PDB 구조를 다운로드하고 저분자 리간드(ligand)의 결합 부위 및 상호작용을 3D로 시각화하며, 설명 가능한 AI(XAI) 기법을 활용하여 결합 메커니즘을 자동으로 분석하고 해석하는 웹 애플리케이션입니다.

## 주요 기능

### 기본 기능
- **PDB 구조 다운로드**: RCSB PDB 데이터베이스에서 구조 파일 자동 다운로드
- **리간드 탐지**: PDB 구조 내 저분자 리간드 자동 식별
- **결합 부위 분석**: 리간드 주변 5Å 이내의 단백질 잔기 탐지
- **상호작용 분석**:
  - 수소 결합 (2.5-3.5 Å)
  - 소수성 상호작용 (3.5-5.0 Å)
  - π-π 스태킹 (3.5-5.5 Å)
  - 염다리(Salt bridges)
- **3D 시각화**: 3Dmol.js를 사용한 인터랙티브 3D 뷰어
- **실시간 하이라이팅**: 리간드 및 결합 부위 강조 표시

### 🧠 XAI(설명 가능한 AI) 기능

#### 1. 잔기 중요도 스코어링
- **자동 중요도 계산**: 각 결합 부위 잔기의 결합 기여도를 0-1 스케일로 정량화
- **다차원 분석**:
  - 상호작용 에너지 기여도 (40%)
  - 상호작용 개수 및 유형 (30%)
  - 리간드와의 거리 (20%)
  - 접촉 표면적 (10%)
- **시각적 표현**: 중요도 히트맵 및 색상 그래디언트

#### 2. 특징 기여도 분석
- **물리화학적 특성 추출**:
  - 소수성 (Hydrophobicity)
  - 전하 (Charge)
  - 방향족성 (Aromaticity)
  - 극성 (Polarity)
  - 수소 결합 능력
- **그래디언트 기반 설명성**: 각 특성이 결합에 미치는 영향을 정량적으로 분석

#### 3. 상호작용 에너지 예측
- **간소화된 에너지 함수**:
  - Van der Waals 인력/척력
  - 정전기적 상호작용
  - 수소 결합 에너지
  - 소수성 효과
  - π-π 스태킹 에너지
- **잔기별 에너지 기여도 계산**

#### 4. 인간-해석 가능한 설명 생성
- **자동 설명 생성**: 각 핵심 잔기가 중요한 이유를 자연어로 설명
- **주요 요인 식별**: 결합에 기여하는 구체적인 메커니즘 제시
- **권장사항 제공**: 약물 설계 및 돌연변이 연구를 위한 인사이트

#### 5. 인터랙티브 시각화
- **중요도 히트맵**: 잔기를 중요도에 따라 색상으로 구분 (적색-주황색-노란색-녹색)
- **Top 5 핵심 잔기**: 가장 중요한 잔기 자동 추출 및 표시
- **클릭 가능한 잔기**: 잔기 클릭 시 3D 구조에서 강조 표시
- **통계 대시보드**: 결합 부위 전체 통계 요약

## 기술 스택

### Backend
- **Python 3.8+**
- **Flask**: 웹 프레임워크
- **BioPython**: PDB 파일 파싱 및 구조 분석
- **NumPy**: 수치 계산 및 거리 계산
- **SciPy**: 과학 계산 및 고급 분석
- **Requests**: PDB 파일 다운로드
- **XAI Analysis Module**: 설명 가능한 AI 기반 결합 분석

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
   - **중요도 히트맵**: 잔기를 중요도에 따라 색상으로 표시

5. **XAI 분석 결과 확인**:
   - **XAI 분석 결과**: 결합 부위 통계 및 Top 5 핵심 잔기
   - **잔기 중요도 순위**: 전체 잔기의 중요도, 에너지, 거리 정보
   - **상세 설명**: 각 핵심 잔기의 역할과 권장사항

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
        "pi_stacking": [...],
        "salt_bridges": [...]
      },
      "xai_analysis": {
        "importance_scores": [
          {
            "chain": "A",
            "resname": "ASP",
            "resnum": 256,
            "importance": 0.892,
            "energy": -8.45,
            "n_interactions": 3,
            "distance": 2.85
          }
        ],
        "explanations": [
          {
            "residue": "ASP256:A",
            "importance_score": 0.892,
            "summary": "ASP256 is a critical residue for binding.",
            "key_factors": [
              "Forms 2 hydrogen bond(s)",
              "Very close proximity (2.85 Å)",
              "Negative charge enables electrostatic interactions"
            ],
            "interactions_detail": [...],
            "recommendation": "This residue is essential for binding..."
          }
        ],
        "summary": {
          "total_residues": 25,
          "critical_residues": 5,
          "significant_residues": 8,
          "moderate_residues": 12,
          "mean_importance": 0.456,
          "max_importance": 0.892,
          "total_interactions": 47,
          "top_residues": [...]
        }
      }
    }
  ]
}
```

## 프로젝트 구조

```
SEIHWAN/
├── app.py                 # Flask 백엔드 메인 파일
├── xai_analysis.py        # XAI 분석 모듈
├── requirements.txt       # Python 의존성
├── .gitignore            # Git 무시 파일 목록
├── README.md             # 프로젝트 문서
├── templates/
│   └── index.html        # 메인 HTML 페이지
├── static/
│   ├── css/
│   │   └── style.css     # 스타일시트 (XAI 시각화 포함)
│   └── js/
│       └── viewer.js     # 3D 뷰어 및 클라이언트 로직 (XAI 기능 포함)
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
- **중요도 히트맵**:
  - 핵심 잔기 (중요도 > 0.7): 적색
  - 주요 잔기 (중요도 0.4-0.7): 주황색
  - 보조 잔기 (중요도 < 0.4): 노란색-녹색

### 6. XAI 분석 알고리즘

#### 잔기 중요도 계산
```
Importance = 0.4 × Energy_Score + 0.3 × Interaction_Score
           + 0.2 × Distance_Score + 0.1 × Contact_Score
```

- **Energy_Score**: 상호작용 에너지 기여도 (정규화)
- **Interaction_Score**: 상호작용 개수 기반 점수
- **Distance_Score**: 리간드와의 거리 (역수 관계)
- **Contact_Score**: 접촉 원자 수

#### 에너지 함수
```
E_total = E_vdw + E_elec + E_hbond + E_hydrophobic + E_pi
```

- **E_vdw**: Van der Waals 에너지 (∝ -1/r⁶ + 1/r¹²)
- **E_elec**: 정전기 에너지 (∝ q₁q₂/r)
- **E_hbond**: 수소 결합 에너지 (-3.0 kcal/mol per bond)
- **E_hydrophobic**: 소수성 효과
- **E_pi**: π-π 스태킹 에너지 (-4.0 kcal/mol per interaction)

## XAI 분석 특징

### 주요 장점
1. **투명성**: 각 잔기의 중요도 계산 과정이 명확하고 해석 가능
2. **정량화**: 모든 기여도를 수치로 제시하여 객관적 비교 가능
3. **실용성**: 약물 설계, 돌연변이 연구, 구조 최적화에 직접 활용 가능
4. **시각화**: 복잡한 분석 결과를 직관적으로 이해할 수 있는 형태로 제공

### 활용 사례
- **약물 설계**: 핵심 상호작용 잔기를 타겟으로 한 리간드 최적화
- **돌연변이 연구**: 특정 잔기 돌연변이가 결합에 미치는 영향 예측
- **선택성 개선**: 중요도가 낮은 잔기를 활용한 선택성 튜닝
- **구조-활성 관계 분석**: 결합 메커니즘의 구조적 기반 이해

## 제한사항 및 향후 개선 사항

### 현재 제한사항
1. π-π 스태킹 탐지가 단순화됨 (각도 계산 미포함)
2. 염다리 탐지는 구현되었으나 간소화된 버전
3. 금속 배위 결합 미지원
4. 단백질-단백질 상호작용 미지원
5. 에너지 함수가 단순화됨 (실제 분자역학 force field 미사용)

### 향후 개선 계획
- [ ] 고급 상호작용 탐지 알고리즘 (각도, 방향성 고려)
- [ ] 머신러닝 기반 결합 친화도 예측
- [ ] Attention mechanism 기반 중요도 분석
- [ ] PDB 검색 기능
- [ ] 구조 정렬 및 비교
- [ ] 상호작용 다이어그램 2D 표시
- [ ] 구조 정보 다운로드 기능
- [ ] 다중 리간드 비교
- [ ] 사용자 정의 결합 부위 거리 설정
- [ ] 분자동역학 시뮬레이션 연동
- [ ] 약리학적 특성 예측 (ADMET)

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

### 2.0.0 - XAI 기능 추가 (현재)
- ✨ 설명 가능한 AI(XAI) 기반 결합 메커니즘 분석
- ✨ 잔기 중요도 스코어링 및 순위
- ✨ 특징 기여도 분석 (그래디언트 기반)
- ✨ 상호작용 에너지 예측
- ✨ 자동 설명 생성 (자연어)
- ✨ 중요도 히트맵 시각화
- ✨ Top 5 핵심 잔기 자동 추출
- ✨ 통계 대시보드
- 🔧 염다리 상호작용 탐지 추가
- 🎨 UI/UX 개선

### 1.0.0 - 초기 릴리스
- PDB 구조 다운로드 및 시각화
- 리간드 자동 식별
- 결합 부위 분석
- 기본 상호작용 분석 (수소 결합, 소수성, π-π)
- 3D 인터랙티브 뷰어

## 인용

이 프로젝트를 연구에 사용하실 경우 다음과 같이 인용해 주세요:

```
XAI-based Protein-Ligand Binding Mechanism Analysis System
Claude Code PDB Interaction Viewer v2.0.0
https://github.com/[your-repo]
```

## 관련 논문 및 참고 자료

### XAI in Drug Discovery
- Jiménez-Luna, J., et al. (2020). "Drug discovery with explainable artificial intelligence." Nature Machine Intelligence.
- Rodríguez-Pérez, R., & Bajorath, J. (2020). "Interpretation of machine learning models using shapley values: application to compound potency and multi-target activity predictions."

### Protein-Ligand Interaction Analysis
- Salentin, S., et al. (2015). "PLIP: fully automated protein-ligand interaction profiler." Nucleic Acids Research.
- Adasme, M. F., et al. (2021). "PLIP 2021: expanding the scope of the protein-ligand interaction profiler to DNA and RNA."
