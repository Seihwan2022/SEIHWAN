"""
ADMET API 사용 예제

Flask API를 통한 ADMET 예측
"""

import requests
import json


def predict_single_molecule():
    """단일 분자 예측 예제"""

    print("\n" + "=" * 60)
    print("단일 분자 ADMET 예측")
    print("=" * 60 + "\n")

    # API 엔드포인트
    url = "http://localhost:5000/api/predict_admet"

    # 예측할 분자 (Ibuprofen)
    data = {
        "smiles": "CC(C)Cc1ccc(cc1)C(C)C(O)=O"
    }

    # POST 요청
    print(f"요청 SMILES: {data['smiles']}")
    print("예측 중...")

    try:
        response = requests.post(url, json=data)
        response.raise_for_status()

        result = response.json()

        if result.get('success'):
            print("\n예측 성공!")

            # 결과 출력
            predictions = result['predictions']

            print("\n[흡수 (Absorption)]")
            for prop, value in predictions['absorption'].items():
                print(f"  {prop}: {value['value']:.4f}")

            print("\n[분포 (Distribution)]")
            for prop, value in predictions['distribution'].items():
                print(f"  {prop}: {value['value']:.4f}")

            print("\n[대사 (Metabolism)]")
            for prop, value in predictions['metabolism'].items():
                print(f"  {prop}: {value['value']:.1%}")

            print("\n[배설 (Excretion)]")
            for prop, value in predictions['excretion'].items():
                print(f"  {prop}: {value['value']:.4f}")

            print("\n[독성 (Toxicity)]")
            for prop, value in predictions['toxicity'].items():
                print(f"  {prop}: {value['value']:.1%}")

            # Lipinski Rule
            if 'drug_likeness' in result:
                lipinski = result['drug_likeness']
                passes = lipinski.get('passes_all', False)
                print(f"\n[약물 유사성]")
                print(f"  Lipinski's Rule of Five: {'통과' if passes else '실패'}")

        else:
            print(f"예측 실패: {result.get('error', 'Unknown error')}")

    except requests.exceptions.ConnectionError:
        print("오류: Flask 서버에 연결할 수 없습니다.")
        print("서버를 먼저 실행하세요: python app.py")
    except Exception as e:
        print(f"오류: {e}")


def predict_batch():
    """배치 예측 예제"""

    print("\n" + "=" * 60)
    print("배치 ADMET 예측")
    print("=" * 60 + "\n")

    # API 엔드포인트
    url = "http://localhost:5000/api/predict_admet_batch"

    # 예측할 분자들
    data = {
        "smiles_list": [
            "CC(C)Cc1ccc(cc1)C(C)C(O)=O",  # Ibuprofen
            "CC(=O)Oc1ccccc1C(=O)O",       # Aspirin
            "CN1C=NC2=C1C(=O)N(C(=O)N2C)C"  # Caffeine
        ]
    }

    print(f"요청 분자 수: {len(data['smiles_list'])}")
    print("예측 중...")

    try:
        response = requests.post(url, json=data)
        response.raise_for_status()

        result = response.json()
        results = result.get('results', [])

        print(f"\n성공: {len(results)} 분자 예측 완료\n")

        for idx, res in enumerate(results, 1):
            if res.get('success'):
                print(f"{idx}. {res['smiles']}")
                lipinski = res.get('drug_likeness', {})
                passes = lipinski.get('passes_all', False)
                print(f"   Lipinski: {'통과' if passes else '실패'}")
            else:
                print(f"{idx}. 실패: {res.get('error', 'Unknown')}")

    except requests.exceptions.ConnectionError:
        print("오류: Flask 서버에 연결할 수 없습니다.")
        print("서버를 먼저 실행하세요: python app.py")
    except Exception as e:
        print(f"오류: {e}")


if __name__ == '__main__':
    print("\n" + "=" * 60)
    print("ADMET API 사용 예제")
    print("=" * 60)

    # 1. 단일 분자 예측
    predict_single_molecule()

    # 2. 배치 예측
    predict_batch()

    print("\n" + "=" * 60)
    print("완료!")
    print("=" * 60 + "\n")
