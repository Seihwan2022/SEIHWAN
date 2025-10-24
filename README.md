# 💊 약물-약물 상호작용(DDI) 예측 AI 시스템

병용 투여 시 발생할 수 있는 약물 상호작용 및 부작용을 사전에 예측하는 AI 기반 웹 애플리케이션입니다. 의료진과 환자가 안전하게 약물을 병용할 수 있도록 지원합니다.

## 🌟 주요 기능

### 1. DDI 예측 시스템
- **약물 검색 및 선택**: 20+ 종류의 주요 약물 데이터베이스
- **다중 약물 상호작용 분석**: 2개 이상의 약물 병용 시 모든 조합 분석
- **심각도 평가**: Critical, Major, Moderate, Minor 4단계 분류
- **부작용 예측**: 병용 투여 시 발생 가능한 구체적 부작용 목록
- **임상 권장사항**: 용량 조절, 모니터링 항목, 대체 약물 제시
- **위험도 평가**: 전체 약물 조합의 종합 위험도 분석

### 2. 약물 3D 구조 뷰어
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

## 🚀 사용 방법

### DDI 체커 사용법

1. **약물 검색 및 선택**:
   - 검색창에 약물 이름 입력 (한글 또는 영문)
   - 검색 결과에서 원하는 약물 클릭하여 추가
   - 2개 이상의 약물 선택 필요

2. **상호작용 확인**:
   - "상호작용 확인" 버튼 클릭
   - AI가 모든 약물 조합에 대한 상호작용 분석

3. **결과 해석**:
   - **위험도 배지**: Critical, High, Moderate, Low, Minimal
   - **상호작용 카드**: 각 약물 쌍의 상세 정보
     - 상호작용 유형 및 메커니즘
     - 예상 부작용
     - 임상 권장사항
     - 필요한 모니터링 항목
   - **권장사항**: 전체 약물 조합에 대한 종합 권고

4. **주의사항**:
   - 이 시스템은 의료진의 판단을 대체할 수 없습니다
   - 약물 변경 전 반드시 의사/약사와 상담하세요
   - 새로운 증상 발생 시 즉시 의료진과 상담하세요

### 약물 3D 구조 뷰어 사용법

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

## 🔌 API 엔드포인트

### DDI Prediction APIs

#### 1. GET /api/drugs/list
모든 약물 목록 조회

**응답:**
```json
{
  "drugs": [
    {
      "name": "와파린",
      "name_en": "Warfarin",
      "category": "항응고제",
      "category_en": "Anticoagulant"
    }
  ],
  "count": 20
}
```

#### 2. POST /api/drugs/search
약물 검색

**요청 본문:**
```json
{
  "query": "아스피린"
}
```

#### 3. GET /api/drugs/<drug_name>
특정 약물 상세 정보

**응답:**
```json
{
  "name": "와파린",
  "info": {
    "name_en": "Warfarin",
    "category": "항응고제",
    "mechanism": "비타민 K 길항제",
    "targets": ["VKORC1"],
    "cyp_metabolized": ["CYP2C9", "CYP3A4"],
    "warnings": ["출혈위험", "INR모니터링"],
    "pdb_id": "3KP9"
  }
}
```

#### 4. POST /api/ddi/predict
두 약물 간 상호작용 예측

**요청 본문:**
```json
{
  "drug1": "와파린",
  "drug2": "아스피린"
}
```

**응답:**
```json
{
  "drug1": {...},
  "drug2": {...},
  "interactions": [
    {
      "type": "출혈위험증가",
      "severity": "Major",
      "mechanism": "...",
      "effects": ["멍", "코피", "위장관출혈"],
      "recommendation": "...",
      "monitoring": ["CBC", "PT/INR"]
    }
  ],
  "has_interaction": true,
  "max_severity": "Major"
}
```

#### 5. POST /api/ddi/predict-multiple
여러 약물 간 상호작용 예측

**요청 본문:**
```json
{
  "drugs": ["와파린", "아스피린", "이부프로펜"]
}
```

**응답:**
```json
{
  "drugs": ["와파린", "아스피린", "이부프로펜"],
  "total_interactions": 3,
  "all_interactions": [...],
  "severity_counts": {
    "Critical": 0,
    "Major": 3,
    "Moderate": 0,
    "Minor": 0
  },
  "risk_level": "High",
  "recommendations": [...]
}
```

#### 6. GET /api/drugs/<drug_name>/alternatives
대체 약물 추천

### PDB Viewer API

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

## 📋 약물 상호작용 분석 유형

### 1. 약동학적 상호작용 (Pharmacokinetic Interactions)
- **CYP450 효소 억제/유도**: CYP3A4, CYP2D6, CYP2C9, CYP2C19 등
- **약물 대사 변화**: 혈중 농도 증가/감소로 인한 효과 변화

### 2. 약력학적 상호작용 (Pharmacodynamic Interactions)
- **동일 타겟 작용**: 세로토닌 수용체, β 수용체 등
- **상승/길항 효과**: 출혈위험, 혈압강하, 중추신경계 억제 등

### 3. 주요 위험 상호작용
- **세로토닌 증후군**: SSRI 계열 약물 병용
- **QT 간격 연장**: 부정맥 위험 증가
- **출혈 위험**: 항응고제, 항혈소판제, NSAID 병용
- **저혈압**: 혈압강하제 다중 병용
- **근육병증**: 스타틴 계열 약물 상호작용

## 📦 데이터베이스 포함 약물

### 항응고제/항혈소판제
- 와파린, 다비가트란, 아스피린, 클로피도그렐

### 심혈관계 약물
- 메토프로롤, 프로프라놀롤, 암로디핀, 딜티아젬

### 지질강하제
- 아토르바스타틴, 심바스타틴

### 항우울제
- 플루옥세틴, 세르트랄린

### 항생제
- 클래리트로마이신, 시프로플록사신

### 항진균제
- 플루코나졸

### 당뇨병 치료제
- 메트포르민, 글리피지드

### 진통소염제
- 이부프로펜, 나프록센

### 마약성 진통제
- 트라마돌

## 📁 프로젝트 구조

```
SEIHWAN/
├── app.py                 # Flask 백엔드 메인 파일
├── drug_database.py       # 약물 데이터베이스 및 상호작용 규칙
├── ddi_engine.py          # DDI 예측 엔진
├── requirements.txt       # Python 의존성
├── .gitignore            # Git 무시 파일 목록
├── README.md             # 프로젝트 문서
├── templates/
│   └── index.html        # 메인 HTML 페이지 (DDI + PDB 뷰어)
├── static/
│   ├── css/
│   │   └── style.css     # 스타일시트
│   └── js/
│       ├── ddi.js        # DDI 체커 클라이언트 로직
│       └── viewer.js     # 3D 뷰어 클라이언트 로직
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

## ⚠️ 면책 조항 및 제한사항

### 중요 고지사항
- **이 시스템은 교육 및 연구 목적으로 제작되었습니다**
- **의료 전문가의 판단을 대체할 수 없습니다**
- **실제 임상 결정은 반드시 의료진과 상담하세요**
- **약물 정보는 제한적이며 모든 상호작용을 포함하지 않습니다**
- **개인의 건강 상태, 용량, 타이밍에 따라 결과가 달라질 수 있습니다**

### 현재 제한사항

#### DDI 예측 시스템
1. 제한된 약물 데이터베이스 (20개 약물)
2. 규칙 기반 예측 (머신러닝 미적용)
3. 개인 맞춤 분석 미지원
4. 약물 용량 및 투여 시간 고려 안 됨
5. 음식-약물, 질환-약물 상호작용 미포함

#### PDB 뷰어
1. π-π 스태킹 탐지가 단순화됨 (각도 계산 미포함)
2. 염다리(salt bridge) 탐지 구현되지 않음
3. 금속 배위 결합 미지원
4. 단백질-단백질 상호작용 미지원

### 🔮 향후 개선 계획

#### DDI 시스템
- [ ] 약물 데이터베이스 확장 (100+ 약물)
- [ ] 머신러닝 기반 예측 모델 적용
- [ ] 개인 맞춤형 분석 (나이, 성별, 질환 고려)
- [ ] 음식-약물, 질환-약물 상호작용 추가
- [ ] 실시간 약물 농도 시뮬레이션
- [ ] 대체 약물 자동 추천 개선
- [ ] 약물 상호작용 네트워크 시각화
- [ ] 사용자 투약 이력 관리

#### PDB 뷰어
- [ ] 고급 상호작용 탐지 알고리즘
- [ ] PDB 검색 기능
- [ ] 구조 정렬 및 비교
- [ ] 상호작용 다이어그램 2D 표시
- [ ] 구조 정보 다운로드 기능
- [ ] 다중 리간드 비교
- [ ] 사용자 정의 결합 부위 거리 설정

#### 통합 기능
- [ ] 약물 PDB ID와 DDI 정보 연계
- [ ] 약물 구조-활성 관계(SAR) 분석
- [ ] 약물 유사도 분석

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

## 🧪 테스트 시나리오

### DDI 체커 테스트
1. **출혈 위험**: 와파린 + 아스피린 + 이부프로펜
2. **세로토닌 증후군**: 플루옥세틴 + 트라마돌
3. **CYP3A4 억제**: 클래리트로마이신 + 심바스타틴
4. **QT 연장**: 플루코나졸 + 클래리트로마이신
5. **저혈압**: 메토프로롤 + 암로디핀 + 딜티아젬

## 📚 참고 자료

### 약물 상호작용
- [FDA Drug Interactions](https://www.fda.gov/drugs/drug-interactions-labeling)
- [DrugBank](https://go.drugbank.com/)
- [Drugs.com Interactions Checker](https://www.drugs.com/drug_interactions.html)
- [Micromedex](https://www.micromedexsolutions.com/)

### 약물 구조
- [RCSB PDB](https://www.rcsb.org/)
- [PubChem](https://pubchem.ncbi.nlm.nih.gov/)
- [ChEMBL](https://www.ebi.ac.uk/chembl/)

### 기술 문서
- [BioPython Documentation](https://biopython.org/)
- [3Dmol.js Documentation](https://3dmol.csb.pitt.edu/)
- [Flask Documentation](https://flask.palletsprojects.com/)

## 📄 라이선스

MIT License

Copyright (c) 2025 SEIHWAN DDI Prediction System

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.

## 👨‍💻 개발자

SEIHWAN - DDI Prediction AI System
Powered by Claude Code

## 📌 버전

**v2.0.0** - DDI 예측 시스템 추가 (2025)
- 약물-약물 상호작용 예측 기능
- 20개 주요 약물 데이터베이스
- 13가지 상호작용 규칙 엔진
- 심각도 기반 위험도 평가
- 임상 권장사항 생성

**v1.0.0** - 초기 릴리스 (2024)
- PDB 구조 및 리간드 상호작용 뷰어
