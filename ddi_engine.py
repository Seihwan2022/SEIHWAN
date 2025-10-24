"""
DDI (Drug-Drug Interaction) 예측 엔진
약물 간 상호작용을 분석하고 부작용을 예측하는 핵심 엔진
"""

from drug_database import DRUGS, INTERACTION_RULES


class DDIEngine:
    """약물-약물 상호작용 예측 엔진"""

    def __init__(self):
        self.drugs = DRUGS
        self.rules = INTERACTION_RULES

    def predict_interaction(self, drug1_name, drug2_name):
        """
        두 약물 간의 상호작용을 예측합니다.

        Args:
            drug1_name: 첫 번째 약물 이름
            drug2_name: 두 번째 약물 이름

        Returns:
            dict: 상호작용 정보
        """
        # 약물 정보 가져오기
        drug1 = self.drugs.get(drug1_name)
        drug2 = self.drugs.get(drug2_name)

        if not drug1 or not drug2:
            return {
                'error': '약물 정보를 찾을 수 없습니다.',
                'found_drug1': drug1 is not None,
                'found_drug2': drug2 is not None
            }

        # 상호작용 탐지
        interactions = []

        for rule in self.rules:
            if self._check_rule(drug1, drug2, rule):
                interaction = self._create_interaction(
                    drug1_name, drug2_name, drug1, drug2, rule
                )
                interactions.append(interaction)

        # 결과 생성
        result = {
            'drug1': {
                'name': drug1_name,
                'name_en': drug1['name_en'],
                'category': drug1['category'],
                'mechanism': drug1['mechanism'],
                'pdb_id': drug1['pdb_id']
            },
            'drug2': {
                'name': drug2_name,
                'name_en': drug2['name_en'],
                'category': drug2['category'],
                'mechanism': drug2['mechanism'],
                'pdb_id': drug2['pdb_id']
            },
            'interactions': interactions,
            'has_interaction': len(interactions) > 0,
            'max_severity': self._get_max_severity(interactions),
            'summary': self._generate_summary(drug1_name, drug2_name, interactions)
        }

        return result

    def predict_multiple(self, drug_names):
        """
        여러 약물 간의 모든 조합에 대한 상호작용을 예측합니다.

        Args:
            drug_names: 약물 이름 리스트

        Returns:
            dict: 모든 상호작용 정보
        """
        if len(drug_names) < 2:
            return {
                'error': '최소 2개 이상의 약물이 필요합니다.',
                'drugs': drug_names
            }

        all_interactions = []
        interaction_matrix = {}

        # 모든 약물 조합에 대해 상호작용 검사
        for i in range(len(drug_names)):
            for j in range(i + 1, len(drug_names)):
                drug1 = drug_names[i]
                drug2 = drug_names[j]

                result = self.predict_interaction(drug1, drug2)

                if result.get('has_interaction'):
                    all_interactions.extend(result['interactions'])

                pair_key = f"{drug1}_{drug2}"
                interaction_matrix[pair_key] = result

        # 심각도별 분류
        severity_counts = self._count_by_severity(all_interactions)

        # 위험도 평가
        risk_level = self._assess_overall_risk(severity_counts)

        return {
            'drugs': drug_names,
            'total_interactions': len(all_interactions),
            'interaction_matrix': interaction_matrix,
            'all_interactions': all_interactions,
            'severity_counts': severity_counts,
            'risk_level': risk_level,
            'recommendations': self._generate_multiple_recommendations(
                drug_names, all_interactions, risk_level
            )
        }

    def _check_rule(self, drug1, drug2, rule):
        """규칙이 두 약물에 적용되는지 확인"""
        conditions = []

        # 각 조건 확인
        if 'drug1_warnings' in rule:
            conditions.append(
                any(w in drug1.get('warnings', []) for w in rule['drug1_warnings']) and
                any(w in drug2.get('warnings', []) for w in rule['drug2_warnings'])
            )

        if 'drug1_inhibits' in rule:
            inhibits = any(e in drug1.get('cyp_inhibits', []) for e in rule['drug1_inhibits'])
            metabolized = any(e in drug2.get('cyp_metabolized', []) for e in rule['drug2_metabolized'])
            conditions.append(inhibits and metabolized)

        if 'drug1_targets' in rule:
            conditions.append(
                any(t in drug1.get('targets', []) for t in rule['drug1_targets']) and
                any(t in drug2.get('targets', []) for t in rule['drug2_targets'])
            )

        return any(conditions)

    def _create_interaction(self, drug1_name, drug2_name, drug1, drug2, rule):
        """상호작용 정보 생성"""
        return {
            'drug1': drug1_name,
            'drug2': drug2_name,
            'type': rule['interaction_type'],
            'severity': rule['severity'],
            'mechanism': rule['mechanism'],
            'effects': rule['effects'],
            'recommendation': rule['recommendation'],
            'monitoring': rule['monitoring']
        }

    def _get_max_severity(self, interactions):
        """최대 심각도 반환"""
        if not interactions:
            return None

        severity_order = {'Critical': 3, 'Major': 2, 'Moderate': 1, 'Minor': 0}
        max_severity = max(
            interactions,
            key=lambda x: severity_order.get(x['severity'], 0)
        )
        return max_severity['severity']

    def _count_by_severity(self, interactions):
        """심각도별 카운트"""
        counts = {'Critical': 0, 'Major': 0, 'Moderate': 0, 'Minor': 0}
        for interaction in interactions:
            severity = interaction.get('severity', 'Minor')
            if severity in counts:
                counts[severity] += 1
        return counts

    def _assess_overall_risk(self, severity_counts):
        """전체 위험도 평가"""
        if severity_counts['Critical'] > 0:
            return 'Critical'
        elif severity_counts['Major'] >= 3:
            return 'High'
        elif severity_counts['Major'] > 0:
            return 'Moderate'
        elif severity_counts['Moderate'] > 0:
            return 'Low'
        else:
            return 'Minimal'

    def _generate_summary(self, drug1, drug2, interactions):
        """상호작용 요약 생성"""
        if not interactions:
            return f"{drug1}과(와) {drug2} 간에 알려진 주요 상호작용이 발견되지 않았습니다."

        critical_major = [i for i in interactions if i['severity'] in ['Critical', 'Major']]

        if critical_major:
            interaction_types = ', '.join(set(i['type'] for i in critical_major))
            return f"⚠️ {drug1}과(와) {drug2} 병용 시 {interaction_types} 위험이 있습니다. 주의가 필요합니다."
        else:
            return f"{drug1}과(와) {drug2} 병용 시 경미한 상호작용이 있을 수 있습니다."

    def _generate_multiple_recommendations(self, drugs, interactions, risk_level):
        """다중 약물에 대한 권장사항 생성"""
        recommendations = []

        if risk_level == 'Critical':
            recommendations.append({
                'priority': 'Urgent',
                'message': '⚠️ 심각한 약물 상호작용이 발견되었습니다. 즉시 의료진과 상담하세요.'
            })

        if risk_level in ['Critical', 'High']:
            recommendations.append({
                'priority': 'High',
                'message': '처방 변경 또는 용량 조절을 고려해야 합니다.'
            })

        # 모니터링이 필요한 항목 수집
        monitoring_items = set()
        for interaction in interactions:
            monitoring_items.update(interaction.get('monitoring', []))

        if monitoring_items:
            recommendations.append({
                'priority': 'Important',
                'message': f'정기 모니터링 필요: {", ".join(list(monitoring_items)[:5])}'
            })

        # 일반적인 권장사항
        recommendations.append({
            'priority': 'General',
            'message': '모든 약물 복용 시 의료진에게 복용 중인 약물 목록을 알려주세요.'
        })

        return recommendations

    def get_drug_alternatives(self, drug_name):
        """대체 약물 추천 (같은 계열)"""
        drug = self.drugs.get(drug_name)
        if not drug:
            return []

        category = drug['category']
        alternatives = []

        for name, info in self.drugs.items():
            if name != drug_name and info['category'] == category:
                alternatives.append({
                    'name': name,
                    'name_en': info['name_en'],
                    'mechanism': info['mechanism']
                })

        return alternatives


# 전역 인스턴스
ddi_engine = DDIEngine()


def predict_interaction(drug1, drug2):
    """간편 함수: 두 약물 간 상호작용 예측"""
    return ddi_engine.predict_interaction(drug1, drug2)


def predict_multiple(drugs):
    """간편 함수: 여러 약물 간 상호작용 예측"""
    return ddi_engine.predict_multiple(drugs)


def get_alternatives(drug_name):
    """간편 함수: 대체 약물 추천"""
    return ddi_engine.get_drug_alternatives(drug_name)
