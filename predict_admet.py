"""
ADMET 예측 스크립트

사용 예:
    # 단일 분자 예측
    python predict_admet.py --smiles "CC(C)Cc1ccc(cc1)C(C)C(O)=O" --model checkpoints/best_model.pt

    # CSV 파일 배치 예측
    python predict_admet.py --input molecules.csv --output predictions.csv --model checkpoints/best_model.pt
"""

import argparse
import sys
from pathlib import Path

from admet_model.predictor import ADMETPredictor
from admet_model.features import MolecularFeatureExtractor


def parse_args():
    parser = argparse.ArgumentParser(description='ADMET 특성 예측')

    # 입력
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument('--smiles', type=str,
                       help='예측할 SMILES 문자열')
    group.add_argument('--input', type=str,
                       help='SMILES가 포함된 CSV 파일')

    # 모델
    parser.add_argument('--model', type=str,
                        help='학습된 모델 체크포인트 경로')

    # 출력
    parser.add_argument('--output', type=str,
                        help='출력 CSV 파일 (--input 사용 시)')

    # 기타
    parser.add_argument('--smiles-column', type=str, default='smiles',
                        help='SMILES 컬럼 이름')
    parser.add_argument('--device', type=str, default='cpu',
                        choices=['cpu', 'cuda'],
                        help='디바이스')
    parser.add_argument('--demo', action='store_true',
                        help='데모 모드 (사전 학습 모델 없이 실행)')

    return parser.parse_args()


def demo_predict(smiles: str):
    """데모 모드 예측 (사전 학습 모델 없이)"""
    print("\n" + "=" * 60)
    print("데모 모드: 랜덤 초기화 모델 사용")
    print("실제 예측을 위해서는 학습된 모델을 사용하세요.")
    print("=" * 60 + "\n")

    from admet_model.model import ADMETMultitaskModel

    feature_extractor = MolecularFeatureExtractor()
    input_dim = feature_extractor.get_feature_dim()
    model = ADMETMultitaskModel(input_dim=input_dim)

    predictor = ADMETPredictor(
        model=model,
        feature_extractor=feature_extractor
    )

    result = predictor.predict_single(smiles)

    if result['success']:
        summary = predictor.get_summary(result)
        print(summary)
    else:
        print(f"예측 실패: {result.get('error', 'Unknown error')}")


def main():
    args = parse_args()

    # 단일 SMILES 예측
    if args.smiles:
        if args.demo:
            demo_predict(args.smiles)
        else:
            if not args.model:
                print("오류: --model 옵션이 필요합니다 (또는 --demo 사용)")
                sys.exit(1)

            print(f"\n모델 로드 중: {args.model}")
            predictor = ADMETPredictor(
                model_path=args.model,
                device=args.device
            )

            print(f"\n예측 중: {args.smiles}")
            result = predictor.predict_single(args.smiles)

            if result['success']:
                summary = predictor.get_summary(result)
                print(summary)
            else:
                print(f"예측 실패: {result.get('error', 'Unknown error')}")

    # CSV 파일 배치 예측
    elif args.input:
        if args.demo:
            print("오류: 데모 모드는 단일 SMILES 예측만 지원합니다.")
            sys.exit(1)

        if not args.model:
            print("오류: --model 옵션이 필요합니다")
            sys.exit(1)

        if not args.output:
            print("오류: --output 옵션이 필요합니다")
            sys.exit(1)

        print(f"\n모델 로드 중: {args.model}")
        predictor = ADMETPredictor(
            model_path=args.model,
            device=args.device
        )

        print(f"\n예측 실행 중...")
        results = predictor.predict_from_file(
            input_path=args.input,
            output_path=args.output,
            smiles_column=args.smiles_column
        )

        print(f"\n완료: {len(results)} 분자 예측됨")
        print(f"결과 저장: {args.output}")


if __name__ == '__main__':
    main()
