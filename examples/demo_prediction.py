"""
ADMET 예측 데모 스크립트

주요 약물 분자에 대한 ADMET 특성 예측 예제
"""

import sys
import os
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), '..')))

from admet_model.predictor import ADMETPredictor
from admet_model.model import ADMETMultitaskModel
from admet_model.features import MolecularFeatureExtractor


def demo_predict():
    """데모 예측 실행"""

    print("\n" + "=" * 70)
    print("ADMET 멀티태스크 학습 모델 데모")
    print("=" * 70 + "\n")

    # 테스트할 약물 SMILES
    test_molecules = {
        'Ibuprofen (이부프로펜)': 'CC(C)Cc1ccc(cc1)C(C)C(O)=O',
        'Aspirin (아스피린)': 'CC(=O)Oc1ccccc1C(=O)O',
        'Caffeine (카페인)': 'CN1C=NC2=C1C(=O)N(C(=O)N2C)C',
        'Paracetamol (아세트아미노펜)': 'CC(=O)Nc1ccc(O)cc1',
        'Propranolol (프로프라놀롤)': 'CC(C)NCC(COc1cccc2ccccc12)O',
    }

    # 모델 초기화 (데모 모드)
    print("모델 초기화 중...")
    feature_extractor = MolecularFeatureExtractor()
    input_dim = feature_extractor.get_feature_dim()
    model = ADMETMultitaskModel(input_dim=input_dim)

    predictor = ADMETPredictor(
        model=model,
        feature_extractor=feature_extractor
    )

    print(f"특징 차원: {input_dim}")
    print(f"모델 파라미터: {model.get_trainable_parameters():,}")
    print("\n주의: 랜덤 초기화 모델 사용 (데모용)")
    print("실제 예측을 위해서는 학습된 모델이 필요합니다.\n")

    # 각 분자 예측
    for name, smiles in test_molecules.items():
        print("\n" + "=" * 70)
        print(f"분자: {name}")
        print(f"SMILES: {smiles}")
        print("=" * 70)

        result = predictor.predict_single(smiles)

        if result['success']:
            # 예측 결과 출력
            predictions = result['predictions']

            # 1. Absorption (흡수)
            print("\n[흡수 (Absorption)]")
            abs_pred = predictions['absorption']
            print(f"  Caco-2 투과성: {abs_pred['caco2']['value']:.4f}")
            print(f"  생체이용률: {abs_pred['bioavailability']['value']:.4f}")
            print(f"  수용해도: {abs_pred['solubility']['value']:.4f}")

            # 2. Distribution (분포)
            print("\n[분포 (Distribution)]")
            dist_pred = predictions['distribution']
            print(f"  혈장 단백질 결합률: {dist_pred['ppb']['value']:.4f}")
            print(f"  뇌혈관장벽 투과: {dist_pred['bbb']['value']:.4f}")
            print(f"  분포 용적: {dist_pred['vdss']['value']:.4f}")

            # 3. Metabolism (대사)
            print("\n[대사 (Metabolism)]")
            meta_pred = predictions['metabolism']
            print(f"  CYP1A2 저해: {meta_pred['cyp1a2']['value']:.1%}")
            print(f"  CYP2C9 저해: {meta_pred['cyp2c9']['value']:.1%}")
            print(f"  CYP2C19 저해: {meta_pred['cyp2c19']['value']:.1%}")
            print(f"  CYP2D6 저해: {meta_pred['cyp2d6']['value']:.1%}")
            print(f"  CYP3A4 저해: {meta_pred['cyp3a4']['value']:.1%}")

            # 4. Excretion (배설)
            print("\n[배설 (Excretion)]")
            excr_pred = predictions['excretion']
            print(f"  반감기: {excr_pred['half_life']['value']:.4f}")
            print(f"  청소율: {excr_pred['clearance']['value']:.4f}")

            # 5. Toxicity (독성)
            print("\n[독성 (Toxicity)]")
            tox_pred = predictions['toxicity']
            print(f"  hERG 저해: {tox_pred['herg']['value']:.1%}")
            print(f"  간독성: {tox_pred['hepatotoxicity']['value']:.1%}")
            print(f"  발암성: {tox_pred['carcinogenicity']['value']:.1%}")
            print(f"  AMES 돌연변이: {tox_pred['ames']['value']:.1%}")

            # 6. Drug-likeness (Lipinski's Rule of Five)
            print("\n[약물 유사성 (Lipinski's Rule of Five)]")
            lipinski = result['drug_likeness']

            if 'values' in lipinski:
                values = lipinski['values']
                mw_pass = "✓" if lipinski.get('molecular_weight', False) else "✗"
                logp_pass = "✓" if lipinski.get('logP', False) else "✗"
                hbd_pass = "✓" if lipinski.get('h_bond_donors', False) else "✗"
                hba_pass = "✓" if lipinski.get('h_bond_acceptors', False) else "✗"
                all_pass = "✓ 통과" if lipinski.get('passes_all', False) else "✗ 실패"

                print(f"  분자량 (≤500): {values['molecular_weight']:.2f} Da {mw_pass}")
                print(f"  LogP (≤5): {values['logP']:.2f} {logp_pass}")
                print(f"  H-bond donors (≤5): {values['h_bond_donors']} {hbd_pass}")
                print(f"  H-bond acceptors (≤10): {values['h_bond_acceptors']} {hba_pass}")
                print(f"\n  전체 평가: {all_pass}")

        else:
            print(f"예측 실패: {result.get('error', 'Unknown error')}")

        print("\n" + "-" * 70)

    print("\n" + "=" * 70)
    print("데모 완료!")
    print("=" * 70 + "\n")


if __name__ == '__main__':
    demo_predict()
