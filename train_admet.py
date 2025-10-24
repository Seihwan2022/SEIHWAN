"""
ADMET 모델 훈련 스크립트

사용 예:
    python train_admet.py --data data/admet_data.csv --epochs 50
"""

import argparse
import torch
from pathlib import Path

from admet_model.model import ADMETMultitaskModel
from admet_model.features import MolecularFeatureExtractor
from admet_model.dataset import create_dataloader, load_admet_data_from_csv, split_data
from admet_model.trainer import ADMETTrainer, evaluate_model


def parse_args():
    parser = argparse.ArgumentParser(description='ADMET 멀티태스크 모델 훈련')

    # 데이터 관련
    parser.add_argument('--data', type=str, help='훈련 데이터 CSV 파일')
    parser.add_argument('--smiles-column', type=str, default='smiles',
                        help='SMILES 컬럼 이름')
    parser.add_argument('--train-ratio', type=float, default=0.8,
                        help='훈련 데이터 비율')
    parser.add_argument('--val-ratio', type=float, default=0.1,
                        help='검증 데이터 비율')

    # 모델 관련
    parser.add_argument('--hidden-dims', type=int, nargs='+',
                        default=[1024, 512, 256],
                        help='인코더 은닉층 차원')
    parser.add_argument('--task-hidden', type=int, default=128,
                        help='태스크 헤드 은닉 차원')
    parser.add_argument('--encoder-dropout', type=float, default=0.3,
                        help='인코더 드롭아웃')
    parser.add_argument('--task-dropout', type=float, default=0.2,
                        help='태스크 드롭아웃')

    # 훈련 관련
    parser.add_argument('--epochs', type=int, default=50,
                        help='에폭 수')
    parser.add_argument('--batch-size', type=int, default=32,
                        help='배치 크기')
    parser.add_argument('--lr', type=float, default=0.001,
                        help='학습률')
    parser.add_argument('--weight-decay', type=float, default=0.0001,
                        help='가중치 감쇠')
    parser.add_argument('--early-stopping', type=int, default=None,
                        help='조기 종료 patience')

    # 기타
    parser.add_argument('--device', type=str, default='cpu',
                        choices=['cpu', 'cuda'],
                        help='디바이스')
    parser.add_argument('--save-dir', type=str, default='./checkpoints',
                        help='체크포인트 저장 디렉토리')
    parser.add_argument('--demo', action='store_true',
                        help='데모 모드 (합성 데이터 사용)')

    return parser.parse_args()


def create_demo_data():
    """데모용 합성 데이터 생성"""
    import numpy as np

    # 샘플 SMILES (실제 약물)
    smiles_list = [
        'CC(C)Cc1ccc(cc1)C(C)C(O)=O',  # Ibuprofen
        'CC(=O)Oc1ccccc1C(=O)O',       # Aspirin
        'CN1C=NC2=C1C(=O)N(C(=O)N2C)C',  # Caffeine
        'c1ccccc1',                     # Benzene
        'CCO',                          # Ethanol
        'CC(C)CC1=CC=C(C=C1)C(C)C(=O)O',  # Ibuprofen variant
        'O=C(O)c1ccccc1O',             # Salicylic acid
        'C1=CC=C(C=C1)N',              # Aniline
        'CC(C)(C)NCC(COC1=CC=CC=C1COCC)O',  # Propranolol
        'CN1C2CCC1CC(C2)OC(=O)C(CO)C3=CC=CC=C3',  # Atropine
    ] * 50  # 500개 샘플

    n_samples = len(smiles_list)

    # 랜덤 레이블 생성 (실제 데이터가 아님)
    np.random.seed(42)

    labels = {
        'absorption': np.random.randn(n_samples, 3).astype(np.float32),
        'distribution': np.random.randn(n_samples, 3).astype(np.float32),
        'metabolism': np.random.randint(0, 2, (n_samples, 5)).astype(np.float32),
        'excretion': np.random.randn(n_samples, 2).astype(np.float32),
        'toxicity': np.random.randint(0, 2, (n_samples, 4)).astype(np.float32)
    }

    return smiles_list, labels


def main():
    args = parse_args()

    print("\n" + "=" * 60)
    print("ADMET 멀티태스크 모델 훈련")
    print("=" * 60 + "\n")

    # 디바이스 설정
    device = args.device
    if device == 'cuda' and not torch.cuda.is_available():
        print("CUDA를 사용할 수 없습니다. CPU를 사용합니다.")
        device = 'cpu'

    print(f"디바이스: {device}")

    # 데이터 로드
    if args.demo:
        print("\n데모 모드: 합성 데이터 사용")
        smiles_list, labels = create_demo_data()
    elif args.data:
        print(f"\n데이터 로드 중: {args.data}")
        # 실제 데이터 로드 (task_columns는 실제 CSV에 맞게 수정 필요)
        smiles_list, labels = load_admet_data_from_csv(
            args.data,
            smiles_column=args.smiles_column
        )
    else:
        raise ValueError("--data 또는 --demo 옵션을 지정해야 합니다.")

    print(f"총 샘플 수: {len(smiles_list)}")

    # 데이터 분할
    print("\n데이터 분할 중...")
    train_data, val_data, test_data = split_data(
        smiles_list,
        labels,
        train_ratio=args.train_ratio,
        val_ratio=args.val_ratio
    )

    print(f"  Train: {len(train_data['smiles'])} 샘플")
    print(f"  Val:   {len(val_data['smiles'])} 샘플")
    print(f"  Test:  {len(test_data['smiles'])} 샘플")

    # 특징 추출기
    print("\n특징 추출기 초기화...")
    feature_extractor = MolecularFeatureExtractor(
        use_morgan=True,
        use_descriptors=True,
        use_maccs=False
    )

    input_dim = feature_extractor.get_feature_dim()
    print(f"특징 차원: {input_dim}")

    # 데이터 로더 생성
    print("\n데이터 로더 생성 중...")
    train_loader = create_dataloader(
        train_data['smiles'],
        train_data['labels'],
        feature_extractor,
        batch_size=args.batch_size,
        shuffle=True
    )

    val_loader = create_dataloader(
        val_data['smiles'],
        val_data['labels'],
        feature_extractor,
        batch_size=args.batch_size,
        shuffle=False
    )

    test_loader = create_dataloader(
        test_data['smiles'],
        test_data['labels'],
        feature_extractor,
        batch_size=args.batch_size,
        shuffle=False
    )

    # 모델 생성
    print("\n모델 초기화...")
    model = ADMETMultitaskModel(
        input_dim=input_dim,
        encoder_hidden_dims=args.hidden_dims,
        task_hidden_dim=args.task_hidden,
        encoder_dropout=args.encoder_dropout,
        task_dropout=args.task_dropout
    )

    print(f"모델 파라미터 수: {model.get_trainable_parameters():,}")

    # 훈련기 생성
    trainer = ADMETTrainer(
        model=model,
        train_loader=train_loader,
        val_loader=val_loader,
        learning_rate=args.lr,
        weight_decay=args.weight_decay,
        device=device
    )

    # 훈련
    trainer.train(
        num_epochs=args.epochs,
        save_dir=args.save_dir,
        save_best_only=True,
        early_stopping_patience=args.early_stopping
    )

    # 최고 모델로 테스트 평가
    print("\n" + "=" * 60)
    print("테스트 세트 평가")
    print("=" * 60 + "\n")

    best_model_path = Path(args.save_dir) / 'best_model.pt'
    if best_model_path.exists():
        checkpoint = torch.load(best_model_path, map_location=device)
        model.load_state_dict(checkpoint['model_state_dict'])
        print(f"최고 모델 로드 완료: {best_model_path}")

    metrics = evaluate_model(model, test_loader, device)

    print("\n테스트 결과:")
    for task, task_metrics in metrics.items():
        print(f"\n{task.upper()}:")
        for metric_name, value in task_metrics.items():
            print(f"  {metric_name}: {value:.4f}")

    print("\n" + "=" * 60)
    print("훈련 완료!")
    print("=" * 60 + "\n")


if __name__ == '__main__':
    main()
