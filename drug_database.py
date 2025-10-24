"""
약물 데이터베이스 및 상호작용 규칙
Drug Database and Interaction Rules for DDI Prediction
"""

# 약물 데이터베이스
DRUGS = {
    # 항응고제 / Anticoagulants
    "와파린": {
        "name_en": "Warfarin",
        "category": "항응고제",
        "category_en": "Anticoagulant",
        "mechanism": "비타민 K 길항제",
        "targets": ["VKORC1"],
        "cyp_metabolized": ["CYP2C9", "CYP3A4"],
        "cyp_inhibits": [],
        "cyp_induces": [],
        "warnings": ["출혈위험", "INR모니터링"],
        "pdb_id": "3KP9",
        "therapeutic_class": "항혈전제"
    },
    "다비가트란": {
        "name_en": "Dabigatran",
        "category": "항응고제",
        "category_en": "Anticoagulant",
        "mechanism": "직접 트롬빈 억제제",
        "targets": ["Thrombin"],
        "cyp_metabolized": [],
        "cyp_inhibits": [],
        "cyp_induces": [],
        "warnings": ["출혈위험", "신기능모니터링"],
        "pdb_id": "2ZC9",
        "therapeutic_class": "항혈전제"
    },

    # 항혈소판제 / Antiplatelet
    "아스피린": {
        "name_en": "Aspirin",
        "category": "항혈소판제",
        "category_en": "Antiplatelet",
        "mechanism": "COX-1 비가역적 억제",
        "targets": ["COX1"],
        "cyp_metabolized": [],
        "cyp_inhibits": [],
        "cyp_induces": [],
        "warnings": ["출혈위험", "위장관출혈"],
        "pdb_id": "1PTH",
        "therapeutic_class": "항혈전제"
    },
    "클로피도그렐": {
        "name_en": "Clopidogrel",
        "category": "항혈소판제",
        "category_en": "Antiplatelet",
        "mechanism": "P2Y12 수용체 길항제",
        "targets": ["P2Y12"],
        "cyp_metabolized": ["CYP2C19"],
        "cyp_inhibits": [],
        "cyp_induces": [],
        "warnings": ["출혈위험"],
        "pdb_id": "4PY0",
        "therapeutic_class": "항혈전제"
    },

    # 스타틴 / Statins
    "아토르바스타틴": {
        "name_en": "Atorvastatin",
        "category": "스타틴",
        "category_en": "Statin",
        "mechanism": "HMG-CoA 환원효소 억제제",
        "targets": ["HMGCR"],
        "cyp_metabolized": ["CYP3A4"],
        "cyp_inhibits": [],
        "cyp_induces": [],
        "warnings": ["근육병증", "간독성"],
        "pdb_id": "1HWK",
        "therapeutic_class": "지질강하제"
    },
    "심바스타틴": {
        "name_en": "Simvastatin",
        "category": "스타틴",
        "category_en": "Statin",
        "mechanism": "HMG-CoA 환원효소 억제제",
        "targets": ["HMGCR"],
        "cyp_metabolized": ["CYP3A4"],
        "cyp_inhibits": [],
        "cyp_induces": [],
        "warnings": ["근육병증", "간독성"],
        "pdb_id": "1HW9",
        "therapeutic_class": "지질강하제"
    },

    # 항우울제 / Antidepressants
    "플루옥세틴": {
        "name_en": "Fluoxetine",
        "category": "SSRI",
        "category_en": "SSRI",
        "mechanism": "선택적 세로토닌 재흡수 억제제",
        "targets": ["SERT"],
        "cyp_metabolized": ["CYP2D6"],
        "cyp_inhibits": ["CYP2D6", "CYP3A4"],
        "cyp_induces": [],
        "warnings": ["세로토닌증후군", "QT연장"],
        "pdb_id": "6DZZ",
        "therapeutic_class": "정신신경용제"
    },
    "세르트랄린": {
        "name_en": "Sertraline",
        "category": "SSRI",
        "category_en": "SSRI",
        "mechanism": "선택적 세로토닌 재흡수 억제제",
        "targets": ["SERT"],
        "cyp_metabolized": ["CYP2B6", "CYP2C19"],
        "cyp_inhibits": ["CYP2D6"],
        "cyp_induces": [],
        "warnings": ["세로토닌증후군"],
        "pdb_id": "6DZY",
        "therapeutic_class": "정신신경용제"
    },

    # 베타차단제 / Beta Blockers
    "메토프로롤": {
        "name_en": "Metoprolol",
        "category": "베타차단제",
        "category_en": "Beta Blocker",
        "mechanism": "선택적 β1 수용체 차단제",
        "targets": ["ADRB1"],
        "cyp_metabolized": ["CYP2D6"],
        "cyp_inhibits": [],
        "cyp_induces": [],
        "warnings": ["서맥", "저혈압"],
        "pdb_id": "4BVN",
        "therapeutic_class": "심혈관계약"
    },
    "프로프라놀롤": {
        "name_en": "Propranolol",
        "category": "베타차단제",
        "category_en": "Beta Blocker",
        "mechanism": "비선택적 β 수용체 차단제",
        "targets": ["ADRB1", "ADRB2"],
        "cyp_metabolized": ["CYP2D6", "CYP1A2"],
        "cyp_inhibits": [],
        "cyp_induces": [],
        "warnings": ["서맥", "저혈압", "기관지경련"],
        "pdb_id": "3NYA",
        "therapeutic_class": "심혈관계약"
    },

    # 칼슘채널차단제 / Calcium Channel Blockers
    "암로디핀": {
        "name_en": "Amlodipine",
        "category": "칼슘채널차단제",
        "category_en": "Calcium Channel Blocker",
        "mechanism": "디하이드로피리딘계 칼슘채널 차단제",
        "targets": ["CACNA1C"],
        "cyp_metabolized": ["CYP3A4"],
        "cyp_inhibits": [],
        "cyp_induces": [],
        "warnings": ["저혈압", "말초부종"],
        "pdb_id": "6JPA",
        "therapeutic_class": "심혈관계약"
    },
    "딜티아젬": {
        "name_en": "Diltiazem",
        "category": "칼슘채널차단제",
        "category_en": "Calcium Channel Blocker",
        "mechanism": "벤조티아제핀계 칼슘채널 차단제",
        "targets": ["CACNA1C"],
        "cyp_metabolized": ["CYP3A4"],
        "cyp_inhibits": ["CYP3A4"],
        "cyp_induces": [],
        "warnings": ["서맥", "저혈압"],
        "pdb_id": "5AIN",
        "therapeutic_class": "심혈관계약"
    },

    # 항생제 / Antibiotics
    "클래리트로마이신": {
        "name_en": "Clarithromycin",
        "category": "마크로라이드",
        "category_en": "Macrolide",
        "mechanism": "50S 리보솜 억제",
        "targets": ["23S_rRNA"],
        "cyp_metabolized": ["CYP3A4"],
        "cyp_inhibits": ["CYP3A4"],
        "cyp_induces": [],
        "warnings": ["QT연장", "간독성"],
        "pdb_id": "4V7V",
        "therapeutic_class": "항생제"
    },
    "시프로플록사신": {
        "name_en": "Ciprofloxacin",
        "category": "플루오로퀴놀론",
        "category_en": "Fluoroquinolone",
        "mechanism": "DNA 자이레이스 억제",
        "targets": ["DNA_gyrase"],
        "cyp_metabolized": ["CYP1A2"],
        "cyp_inhibits": ["CYP1A2"],
        "cyp_induces": [],
        "warnings": ["QT연장", "건염"],
        "pdb_id": "1AB4",
        "therapeutic_class": "항생제"
    },

    # 항진균제 / Antifungals
    "플루코나졸": {
        "name_en": "Fluconazole",
        "category": "아졸계",
        "category_en": "Azole",
        "mechanism": "14-α-디메틸라제 억제",
        "targets": ["CYP51A1"],
        "cyp_metabolized": [],
        "cyp_inhibits": ["CYP2C9", "CYP3A4"],
        "cyp_induces": [],
        "warnings": ["간독성", "QT연장"],
        "pdb_id": "5TZ1",
        "therapeutic_class": "항진균제"
    },

    # 항당뇨병약 / Antidiabetic
    "메트포르민": {
        "name_en": "Metformin",
        "category": "비구아나이드",
        "category_en": "Biguanide",
        "mechanism": "간 포도당 생성 억제",
        "targets": ["AMPK"],
        "cyp_metabolized": [],
        "cyp_inhibits": [],
        "cyp_induces": [],
        "warnings": ["젖산증", "신기능저하"],
        "pdb_id": None,
        "therapeutic_class": "당뇨병약"
    },
    "글리피지드": {
        "name_en": "Glipizide",
        "category": "설폰요소",
        "category_en": "Sulfonylurea",
        "mechanism": "췌장 베타세포 인슐린 분비 촉진",
        "targets": ["ABCC8"],
        "cyp_metabolized": ["CYP2C9"],
        "cyp_inhibits": [],
        "cyp_induces": [],
        "warnings": ["저혈당"],
        "pdb_id": "6BAA",
        "therapeutic_class": "당뇨병약"
    },

    # 진통제 / Analgesics
    "이부프로펜": {
        "name_en": "Ibuprofen",
        "category": "NSAID",
        "category_en": "NSAID",
        "mechanism": "비선택적 COX 억제제",
        "targets": ["COX1", "COX2"],
        "cyp_metabolized": ["CYP2C9"],
        "cyp_inhibits": [],
        "cyp_induces": [],
        "warnings": ["출혈위험", "신독성", "위장관출혈"],
        "pdb_id": "4COX",
        "therapeutic_class": "진통소염제"
    },
    "나프록센": {
        "name_en": "Naproxen",
        "category": "NSAID",
        "category_en": "NSAID",
        "mechanism": "비선택적 COX 억제제",
        "targets": ["COX1", "COX2"],
        "cyp_metabolized": ["CYP2C9", "CYP1A2"],
        "cyp_inhibits": [],
        "cyp_induces": [],
        "warnings": ["출혈위험", "신독성", "위장관출혈"],
        "pdb_id": "3NT1",
        "therapeutic_class": "진통소염제"
    },

    # 오피오이드 / Opioids
    "트라마돌": {
        "name_en": "Tramadol",
        "category": "오피오이드",
        "category_en": "Opioid",
        "mechanism": "μ-오피오이드 수용체 작용제, 세로토닌-노르에피네프린 재흡수 억제",
        "targets": ["OPRM1", "SERT"],
        "cyp_metabolized": ["CYP2D6", "CYP3A4"],
        "cyp_inhibits": [],
        "cyp_induces": [],
        "warnings": ["세로토닌증후군", "호흡억제", "중추신경계억제"],
        "pdb_id": "4DKL",
        "therapeutic_class": "마약성진통제"
    },
}


# 약물 상호작용 규칙
INTERACTION_RULES = [
    # 출혈 위험 증가
    {
        "drug1_warnings": ["출혈위험"],
        "drug2_warnings": ["출혈위험"],
        "interaction_type": "출혈위험증가",
        "severity": "Major",
        "mechanism": "두 약물 모두 출혈 위험을 증가시켜 병용 시 출혈 위험이 상승합니다.",
        "effects": ["멍", "코피", "위장관출혈", "뇌출혈"],
        "recommendation": "정기적인 혈액검사 모니터링 필요. 출혈 징후(멍, 코피, 혈변) 관찰.",
        "monitoring": ["CBC", "PT/INR", "출혈징후"]
    },

    # CYP3A4 상호작용
    {
        "drug1_inhibits": ["CYP3A4"],
        "drug2_metabolized": ["CYP3A4"],
        "interaction_type": "CYP3A4억제",
        "severity": "Major",
        "mechanism": "약물 1이 CYP3A4를 억제하여 약물 2의 혈중 농도가 증가합니다.",
        "effects": ["약물 2의 부작용 증가", "독성 위험"],
        "recommendation": "약물 2의 용량 감량 고려. 부작용 모니터링 강화.",
        "monitoring": ["혈중농도", "부작용증상"]
    },

    # CYP2D6 상호작용
    {
        "drug1_inhibits": ["CYP2D6"],
        "drug2_metabolized": ["CYP2D6"],
        "interaction_type": "CYP2D6억제",
        "severity": "Moderate",
        "mechanism": "약물 1이 CYP2D6를 억제하여 약물 2의 대사가 감소합니다.",
        "effects": ["약물 2의 혈중 농도 증가", "효과 또는 부작용 증가"],
        "recommendation": "약물 2의 용량 조절 고려. 임상 증상 모니터링.",
        "monitoring": ["임상증상", "혈중농도"]
    },

    # CYP2C9 상호작용
    {
        "drug1_inhibits": ["CYP2C9"],
        "drug2_metabolized": ["CYP2C9"],
        "interaction_type": "CYP2C9억제",
        "severity": "Moderate",
        "mechanism": "약물 1이 CYP2C9를 억제하여 약물 2의 대사가 감소합니다.",
        "effects": ["약물 2의 혈중 농도 증가"],
        "recommendation": "약물 2의 용량 조절 필요. 정기적 모니터링.",
        "monitoring": ["혈중농도", "임상효과"]
    },

    # 세로토닌 증후군
    {
        "drug1_targets": ["SERT"],
        "drug2_targets": ["SERT"],
        "interaction_type": "세로토닌증후군",
        "severity": "Critical",
        "mechanism": "두 약물 모두 세로토닌 수치를 증가시켜 세로토닌 증후군 위험이 있습니다.",
        "effects": ["고열", "경직", "혼란", "빈맥", "발한", "떨림"],
        "recommendation": "병용 금기. 대체 약물 고려. 부득이한 경우 면밀한 모니터링.",
        "monitoring": ["체온", "정신상태", "신경학적증상", "활력징후"]
    },

    # QT 간격 연장
    {
        "drug1_warnings": ["QT연장"],
        "drug2_warnings": ["QT연장"],
        "interaction_type": "QT간격연장",
        "severity": "Major",
        "mechanism": "두 약물 모두 심장의 QT 간격을 연장시켜 치명적 부정맥 위험이 증가합니다.",
        "effects": ["Torsades de Pointes", "심실빈맥", "실신", "급사"],
        "recommendation": "병용 주의. ECG 모니터링 필수. 전해질 이상 교정.",
        "monitoring": ["ECG", "전해질", "QTc간격"]
    },

    # 혈압 강하
    {
        "drug1_warnings": ["저혈압"],
        "drug2_warnings": ["저혈압"],
        "interaction_type": "저혈압위험",
        "severity": "Moderate",
        "mechanism": "두 약물 모두 혈압을 낮추는 효과가 있어 병용 시 저혈압 위험이 증가합니다.",
        "effects": ["어지러움", "실신", "낙상위험"],
        "recommendation": "혈압 정기 모니터링. 기립성 저혈압 주의. 용량 조절 고려.",
        "monitoring": ["혈압", "기립성저혈압검사"]
    },

    # 심박수 감소
    {
        "drug1_warnings": ["서맥"],
        "drug2_warnings": ["서맥"],
        "interaction_type": "서맥위험",
        "severity": "Major",
        "mechanism": "두 약물 모두 심박수를 감소시켜 심각한 서맥이 발생할 수 있습니다.",
        "effects": ["어지러움", "실신", "피로", "심정지"],
        "recommendation": "심박수 모니터링 필수. ECG 확인. 용량 조절 또는 대체 약물 고려.",
        "monitoring": ["심박수", "ECG", "증상"]
    },

    # 중추신경계 억제
    {
        "drug1_warnings": ["중추신경계억제"],
        "drug2_warnings": ["중추신경계억제"],
        "interaction_type": "중추신경계억제",
        "severity": "Major",
        "mechanism": "두 약물 모두 중추신경계를 억제하여 진정, 호흡억제 위험이 증가합니다.",
        "effects": ["과도한졸음", "호흡억제", "의식저하", "낙상위험"],
        "recommendation": "병용 시 용량 감량. 환자 교육 및 주의 관찰. 운전 및 기계 조작 주의.",
        "monitoring": ["의식수준", "호흡수", "산소포화도"]
    },

    # 근육병증 위험
    {
        "drug1_warnings": ["근육병증"],
        "drug2_warnings": ["근육병증"],
        "interaction_type": "근육병증위험",
        "severity": "Major",
        "mechanism": "두 약물 모두 근육병증을 유발할 수 있어 병용 시 횡문근융해증 위험이 증가합니다.",
        "effects": ["근육통", "근력약화", "횡문근융해증", "급성신부전"],
        "recommendation": "CK 수치 정기 모니터링. 근육 증상 발생 시 즉시 투약 중단.",
        "monitoring": ["CK", "근육증상", "신기능"]
    },

    # 간독성
    {
        "drug1_warnings": ["간독성"],
        "drug2_warnings": ["간독성"],
        "interaction_type": "간독성위험",
        "severity": "Moderate",
        "mechanism": "두 약물 모두 간독성을 유발할 수 있어 병용 시 간손상 위험이 증가합니다.",
        "effects": ["간효소상승", "황달", "간부전"],
        "recommendation": "간기능검사 정기 모니터링. 알코올 섭취 제한.",
        "monitoring": ["AST", "ALT", "빌리루빈", "간기능검사"]
    },

    # 신독성
    {
        "drug1_warnings": ["신독성"],
        "drug2_warnings": ["신독성"],
        "interaction_type": "신독성위험",
        "severity": "Moderate",
        "mechanism": "두 약물 모두 신장에 부담을 주어 신기능 저하 위험이 증가합니다.",
        "effects": ["급성신손상", "전해질불균형", "탈수"],
        "recommendation": "신기능검사 모니터링. 충분한 수분 섭취. 용량 조절 고려.",
        "monitoring": ["BUN", "크레아티닌", "전해질", "GFR"]
    },

    # 저혈당
    {
        "drug1_warnings": ["저혈당"],
        "drug2_warnings": ["저혈당"],
        "interaction_type": "저혈당위험",
        "severity": "Major",
        "mechanism": "두 약물 모두 혈당을 낮추어 심각한 저혈당 위험이 증가합니다.",
        "effects": ["저혈당증상", "의식저하", "경련"],
        "recommendation": "혈당 자가 모니터링 강화. 저혈당 증상 교육. 용량 조절.",
        "monitoring": ["혈당", "HbA1c", "저혈당증상"]
    },
]


def get_drug_list():
    """약물 목록 반환"""
    return list(DRUGS.keys())


def get_drug_info(drug_name):
    """특정 약물 정보 반환"""
    return DRUGS.get(drug_name)


def search_drugs(query):
    """약물 검색"""
    query = query.lower()
    results = []
    for name, info in DRUGS.items():
        if (query in name.lower() or
            query in info['name_en'].lower() or
            query in info['category'].lower()):
            results.append({
                'name': name,
                'name_en': info['name_en'],
                'category': info['category']
            })
    return results
