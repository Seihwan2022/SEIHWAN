"""
동적 결합 모드 예측 시스템 테스트 스크립트

간단한 PDB 구조를 사용하여 전체 파이프라인을 테스트합니다.
"""

import os
import sys
import torch
import numpy as np
import pandas as pd

# 프로젝트 루트를 Python 경로에 추가
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from ml.md_processor import MDTrajectoryProcessor
from ml.dynamic_binding_model import DynamicBindingModel
from ml.training import ModelTrainer, prepare_data_loaders
from ml.prediction import BindingPredictor
from ml.pipeline import DynamicBindingPipeline, run_full_pipeline


def test_md_processor():
    """MD 트라젝토리 처리기 테스트"""
    print("\n" + "="*60)
    print("Testing MD Trajectory Processor")
    print("="*60)

    processor = MDTrajectoryProcessor(cutoff_distance=5.0)

    # 합성 데이터 생성
    print("\nGenerating synthetic trajectory...")

    # PDB 파일이 있으면 사용, 없으면 스킵
    pdb_file = "pdb_files/1atp.pdb"

    if not os.path.exists(pdb_file):
        print(f"Warning: {pdb_file} not found. Skipping this test.")
        return False

    try:
        df = processor.simulate_trajectory_from_pdb(
            pdb_file,
            ligand_resname='ATP',
            n_frames=50,
            noise_level=0.3
        )

        print(f"✓ Generated {len(df)} frames")
        print(f"✓ Features: {list(df.columns)[:5]}...")

        # 시계열 특징 추가
        df = processor.compute_temporal_features(df, window_size=5)
        print(f"✓ Added temporal features, total columns: {len(df.columns)}")

        # 시퀀스 준비
        X, y = processor.prepare_sequences(df, sequence_length=10, prediction_horizon=1)
        print(f"✓ Prepared sequences: X={X.shape}, y={y.shape}")

        return True

    except Exception as e:
        print(f"✗ Error: {e}")
        return False


def test_model():
    """모델 테스트"""
    print("\n" + "="*60)
    print("Testing Dynamic Binding Model")
    print("="*60)

    # 더미 데이터 생성
    batch_size = 8
    sequence_length = 10
    input_size = 20

    X = torch.randn(batch_size, sequence_length, input_size)

    # 모델 생성
    model = DynamicBindingModel(
        input_size=input_size,
        hidden_size=64,
        num_layers=2,
        use_attention=True
    )

    print(f"Model parameters: {sum(p.numel() for p in model.parameters())}")

    # 순전파 테스트
    try:
        output = model(X)
        print(f"✓ Forward pass successful: input={X.shape}, output={output.shape}")

        # 시퀀스 예측 테스트
        pred_sequence = model.predict_sequence(X, n_steps=5)
        print(f"✓ Sequence prediction successful: {pred_sequence.shape}")

        return True

    except Exception as e:
        print(f"✗ Error: {e}")
        return False


def test_training():
    """학습 테스트"""
    print("\n" + "="*60)
    print("Testing Model Training")
    print("="*60)

    # 더미 데이터 생성
    n_samples = 100
    sequence_length = 10
    input_size = 15

    X = np.random.randn(n_samples, sequence_length, input_size)
    y = np.random.randn(n_samples, input_size)

    print(f"Training data: X={X.shape}, y={y.shape}")

    # 데이터 로더 준비
    train_loader, val_loader = prepare_data_loaders(
        X, y,
        batch_size=16,
        val_split=0.2
    )

    # 모델 생성
    model = DynamicBindingModel(
        input_size=input_size,
        hidden_size=32,
        num_layers=1
    )

    # 트레이너 생성
    trainer = ModelTrainer(
        model=model,
        device='cpu',
        learning_rate=0.001
    )

    # 짧은 학습
    try:
        history = trainer.train(
            train_loader=train_loader,
            val_loader=val_loader,
            epochs=5,
            model_type='regression',
            save_dir='models/test',
            early_stopping_patience=3
        )

        print(f"✓ Training completed: final loss={history['train_losses'][-1]:.4f}")
        return True

    except Exception as e:
        print(f"✗ Error: {e}")
        return False


def test_predictor():
    """예측기 테스트"""
    print("\n" + "="*60)
    print("Testing Binding Predictor")
    print("="*60)

    # 모델 생성
    input_size = 15
    sequence_length = 10

    model = DynamicBindingModel(
        input_size=input_size,
        hidden_size=32,
        num_layers=1
    )

    predictor = BindingPredictor(model=model, device='cpu')

    # 더미 시퀀스
    sequence = np.random.randn(sequence_length, input_size)

    try:
        # 다음 프레임 예측
        next_frame = predictor.predict_next_frame(sequence)
        print(f"✓ Next frame prediction: {next_frame.shape}")

        # 트라젝토리 예측
        trajectory = predictor.predict_trajectory(sequence, n_steps=20)
        print(f"✓ Trajectory prediction: {trajectory.shape}")

        # 안정성 분석
        stability = predictor.analyze_binding_stability(trajectory)
        print(f"✓ Stability analysis: stability_score={stability['stability_score']:.4f}")

        # 결합 모드 분류
        binding_mode = predictor.classify_binding_mode(trajectory)
        print(f"✓ Binding mode classification: {binding_mode}")

        return True

    except Exception as e:
        print(f"✗ Error: {e}")
        return False


def test_pipeline():
    """전체 파이프라인 테스트"""
    print("\n" + "="*60)
    print("Testing Full Pipeline")
    print("="*60)

    # PDB 파일 확인
    pdb_file = "pdb_files/1atp.pdb"

    if not os.path.exists(pdb_file):
        print(f"Warning: {pdb_file} not found.")
        print("Downloading PDB file...")

        # PDB 다운로드
        import requests
        pdb_id = '1atp'
        url = f"https://files.rcsb.org/download/{pdb_id}.pdb"

        try:
            response = requests.get(url)
            response.raise_for_status()

            os.makedirs('pdb_files', exist_ok=True)
            with open(pdb_file, 'w') as f:
                f.write(response.text)
            print(f"✓ Downloaded {pdb_id}.pdb")
        except Exception as e:
            print(f"✗ Failed to download PDB: {e}")
            return False

    try:
        # 파이프라인 실행 (짧은 학습)
        pipeline = run_full_pipeline(
            pdb_file=pdb_file,
            ligand_resname='ATP',
            n_frames=100,  # 적은 프레임
            epochs=10,     # 짧은 학습
            save_dir='models/test_pipeline'
        )

        print("\n✓ Pipeline execution completed!")

        # 예측 테스트
        print("\nTesting prediction...")
        df = pipeline.process_trajectory_data(pdb_file, 'ATP', n_frames=20)
        feature_cols = [col for col in df.columns if col not in ['frame', 'time']]
        initial_sequence = df[feature_cols].iloc[:pipeline.sequence_length].values

        result = pipeline.predict_future(initial_sequence, n_steps=10)

        print(f"✓ Prediction successful")
        print(f"  - Binding mode: {result['binding_mode']}")
        print(f"  - Stability score: {result['stability']['stability_score']:.4f}")
        print(f"  - Trajectory shape: {result['trajectory'].shape}")

        # 파이프라인 저장 및 로드 테스트
        print("\nTesting save/load...")
        save_dir = 'models/test_save_load'
        pipeline.save_pipeline(save_dir)

        loaded_pipeline = DynamicBindingPipeline.load_pipeline(save_dir)
        print("✓ Pipeline save/load successful")

        return True

    except Exception as e:
        print(f"✗ Error: {e}")
        import traceback
        traceback.print_exc()
        return False


def run_all_tests():
    """모든 테스트 실행"""
    print("\n" + "="*60)
    print("DYNAMIC BINDING MODE PREDICTION - TEST SUITE")
    print("="*60)

    tests = [
        ("MD Processor", test_md_processor),
        ("Model Architecture", test_model),
        ("Training Pipeline", test_training),
        ("Predictor", test_predictor),
        ("Full Pipeline", test_pipeline)
    ]

    results = []

    for test_name, test_func in tests:
        try:
            result = test_func()
            results.append((test_name, result))
        except Exception as e:
            print(f"\n✗ {test_name} failed with exception: {e}")
            results.append((test_name, False))

    # 결과 요약
    print("\n" + "="*60)
    print("TEST RESULTS SUMMARY")
    print("="*60)

    total = len(results)
    passed = sum(1 for _, result in results if result)

    for test_name, result in results:
        status = "✓ PASS" if result else "✗ FAIL"
        print(f"{status}: {test_name}")

    print(f"\nTotal: {passed}/{total} tests passed")
    print("="*60)

    return passed == total


if __name__ == '__main__':
    success = run_all_tests()
    sys.exit(0 if success else 1)
