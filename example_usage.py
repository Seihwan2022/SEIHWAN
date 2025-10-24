"""
동적 결합 모드 예측 시스템 사용 예제

이 스크립트는 전체 시스템의 사용 방법을 보여줍니다.
"""

import os
import sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from ml.pipeline import DynamicBindingPipeline, run_full_pipeline


def example_1_quick_start():
    """
    예제 1: 빠른 시작 - 전체 파이프라인 한 번에 실행
    """
    print("\n" + "="*70)
    print("예제 1: 빠른 시작 - 전체 파이프라인 실행")
    print("="*70)

    # PDB 파일 경로 (미리 다운로드되어 있어야 함)
    pdb_file = "pdb_files/1atp.pdb"

    if not os.path.exists(pdb_file):
        print("PDB 파일을 먼저 다운로드합니다...")
        import requests

        pdb_id = '1atp'
        url = f"https://files.rcsb.org/download/{pdb_id}.pdb"
        response = requests.get(url)

        os.makedirs('pdb_files', exist_ok=True)
        with open(pdb_file, 'w') as f:
            f.write(response.text)
        print(f"✓ {pdb_id}.pdb 다운로드 완료")

    # 전체 파이프라인 실행
    pipeline = run_full_pipeline(
        pdb_file=pdb_file,
        ligand_resname='ATP',  # 리간드 이름
        n_frames=150,          # 생성할 트라젝토리 프레임 수
        epochs=50,             # 학습 에포크
        save_dir='models/example_1'
    )

    print("\n✓ 모델 학습 완료!")
    print(f"✓ 모델 저장 위치: models/example_1")


def example_2_step_by_step():
    """
    예제 2: 단계별 실행 - 각 단계를 개별적으로 제어
    """
    print("\n" + "="*70)
    print("예제 2: 단계별 실행")
    print("="*70)

    # 1. 파이프라인 초기화
    print("\n[1단계] 파이프라인 초기화")
    pipeline = DynamicBindingPipeline(
        sequence_length=10,      # 입력 시퀀스 길이
        prediction_horizon=1,    # 예측 시점
        cutoff_distance=5.0      # 결합 부위 거리 기준 (Å)
    )

    # 2. 트라젝토리 데이터 생성
    print("\n[2단계] MD 트라젝토리 데이터 생성")
    pdb_file = "pdb_files/1atp.pdb"

    df = pipeline.process_trajectory_data(
        pdb_file=pdb_file,
        ligand_resname='ATP',
        n_frames=100
    )

    print(f"  - 생성된 프레임 수: {len(df)}")
    print(f"  - 특징 개수: {len(df.columns)}")

    # 3. 학습 데이터 준비
    print("\n[3단계] 학습 데이터 준비")
    X, y = pipeline.prepare_training_data(df)

    print(f"  - 입력 시퀀스 형태: {X.shape}")
    print(f"  - 타겟 형태: {y.shape}")

    # 4. 모델 생성
    print("\n[4단계] 모델 생성")
    input_size = X.shape[-1]
    pipeline.build_model(
        input_size=input_size,
        hidden_size=128,
        num_layers=2,
        use_attention=True
    )

    print(f"  - 모델 파라미터 수: {sum(p.numel() for p in pipeline.model.parameters())}")

    # 5. 모델 학습
    print("\n[5단계] 모델 학습")
    history = pipeline.train(
        X=X,
        y=y,
        epochs=30,
        batch_size=32,
        learning_rate=0.001,
        save_dir='models/example_2'
    )

    print(f"  - 최종 학습 손실: {history['train_losses'][-1]:.6f}")
    print(f"  - 최종 검증 손실: {history['val_losses'][-1]:.6f}")

    # 6. 예측기 생성
    print("\n[6단계] 예측기 생성")
    pipeline.create_predictor(model_path='models/example_2/best_model.pth')

    # 7. 미래 예측
    print("\n[7단계] 미래 트라젝토리 예측")

    # 초기 시퀀스 준비
    feature_cols = [col for col in df.columns if col not in ['frame', 'time']]
    initial_sequence = df[feature_cols].iloc[:pipeline.sequence_length].values

    # 50 프레임 미래 예측
    result = pipeline.predict_future(initial_sequence, n_steps=50)

    print(f"  - 예측된 트라젝토리 형태: {result['trajectory'].shape}")
    print(f"  - 결합 모드: {result['binding_mode']}")
    print(f"  - 안정성 점수: {result['stability']['stability_score']:.4f}")
    print(f"  - 평균 거리: {result['stability']['mean_distance']:.2f} Å")
    print(f"  - 변동성: {result['stability']['volatility']:.4f}")

    # 8. 파이프라인 저장
    print("\n[8단계] 파이프라인 저장")
    pipeline.save_pipeline('models/example_2')
    print("  ✓ 파이프라인 저장 완료")


def example_3_load_and_predict():
    """
    예제 3: 저장된 모델 로드 및 예측
    """
    print("\n" + "="*70)
    print("예제 3: 저장된 모델 로드 및 예측")
    print("="*70)

    # 저장된 모델 확인
    model_dir = 'models/example_2'

    if not os.path.exists(model_dir):
        print(f"Error: {model_dir}가 존재하지 않습니다.")
        print("먼저 example_2_step_by_step()을 실행하세요.")
        return

    # 1. 파이프라인 로드
    print("\n[1단계] 저장된 파이프라인 로드")
    pipeline = DynamicBindingPipeline.load_pipeline(model_dir)
    print("  ✓ 파이프라인 로드 완료")

    # 2. 새로운 데이터에 대한 예측
    print("\n[2단계] 새로운 데이터에 대한 예측")

    pdb_file = "pdb_files/1atp.pdb"

    # 새로운 트라젝토리 생성
    df = pipeline.process_trajectory_data(
        pdb_file=pdb_file,
        ligand_resname='ATP',
        n_frames=30
    )

    feature_cols = [col for col in df.columns if col not in ['frame', 'time']]
    initial_sequence = df[feature_cols].iloc[:pipeline.sequence_length].values

    # 예측
    result = pipeline.predict_future(initial_sequence, n_steps=30)

    print(f"  - 결합 모드: {result['binding_mode']}")
    print(f"  - 안정성 점수: {result['stability']['stability_score']:.4f}")

    # 3. 신뢰구간과 함께 예측
    print("\n[3단계] 불확실성 추정과 함께 예측")

    confidence_result = pipeline.predictor.predict_with_confidence(
        initial_sequence,
        n_predictions=10,
        n_steps=20
    )

    mean_pred = confidence_result['mean']
    std_pred = confidence_result['std']

    print(f"  - 평균 예측 형태: {mean_pred.shape}")
    print(f"  - 표준편차 형태: {std_pred.shape}")
    print(f"  - 평균 불확실성: {np.mean(std_pred):.4f}")


def example_4_batch_analysis():
    """
    예제 4: 여러 시퀀스 배치 분석
    """
    print("\n" + "="*70)
    print("예제 4: 배치 분석")
    print("="*70)

    # 모델 로드
    model_dir = 'models/example_2'

    if not os.path.exists(model_dir):
        print("먼저 example_2_step_by_step()을 실행하세요.")
        return

    pipeline = DynamicBindingPipeline.load_pipeline(model_dir)

    # 여러 초기 조건 생성
    pdb_file = "pdb_files/1atp.pdb"

    df = pipeline.process_trajectory_data(
        pdb_file=pdb_file,
        ligand_resname='ATP',
        n_frames=50
    )

    feature_cols = [col for col in df.columns if col not in ['frame', 'time']]

    # 여러 시점에서 시퀀스 추출
    sequences = []
    for start_idx in range(0, len(df) - pipeline.sequence_length, 10):
        seq = df[feature_cols].iloc[start_idx:start_idx+pipeline.sequence_length].values
        sequences.append(seq)

    print(f"\n생성된 시퀀스 수: {len(sequences)}")

    # 배치 예측
    from ml.prediction import BatchPredictor

    batch_predictor = BatchPredictor(pipeline.predictor)

    trajectories = batch_predictor.predict_multiple_trajectories(
        sequences,
        n_steps=20
    )

    print(f"예측된 트라젝토리 수: {len(trajectories)}")

    # 배치 분석
    analysis_df = batch_predictor.analyze_binding_modes(trajectories)

    print("\n결합 모드 분석 결과:")
    print(analysis_df.head())

    print("\n결합 모드 분포:")
    print(analysis_df['binding_mode'].value_counts())


def example_5_visualization():
    """
    예제 5: 결과 시각화
    """
    print("\n" + "="*70)
    print("예제 5: 결과 시각화")
    print("="*70)

    model_dir = 'models/example_2'

    if not os.path.exists(model_dir):
        print("먼저 example_2_step_by_step()을 실행하세요.")
        return

    pipeline = DynamicBindingPipeline.load_pipeline(model_dir)

    # 트라젝토리 생성 및 예측
    pdb_file = "pdb_files/1atp.pdb"

    df = pipeline.process_trajectory_data(
        pdb_file=pdb_file,
        ligand_resname='ATP',
        n_frames=30
    )

    feature_cols = [col for col in df.columns if col not in ['frame', 'time']]
    initial_sequence = df[feature_cols].iloc[:pipeline.sequence_length].values

    result = pipeline.predict_future(initial_sequence, n_steps=40)

    # 시각화
    from ml.prediction import visualize_prediction

    os.makedirs('results', exist_ok=True)

    visualize_prediction(
        result['trajectory'],
        feature_names=feature_cols,
        save_path='results/predicted_trajectory.png'
    )

    print("\n✓ 시각화 저장 완료: results/predicted_trajectory.png")


def main():
    """
    메인 함수 - 사용자가 선택한 예제 실행
    """
    print("\n" + "="*70)
    print("동적 결합 모드 예측 시스템 - 사용 예제")
    print("="*70)

    print("\n사용 가능한 예제:")
    print("  1. 빠른 시작 - 전체 파이프라인 실행")
    print("  2. 단계별 실행 - 각 단계 개별 제어")
    print("  3. 저장된 모델 로드 및 예측")
    print("  4. 배치 분석")
    print("  5. 결과 시각화")
    print("  0. 모든 예제 실행")

    try:
        choice = input("\n실행할 예제 번호를 선택하세요 (0-5): ").strip()

        if choice == '1':
            example_1_quick_start()
        elif choice == '2':
            example_2_step_by_step()
        elif choice == '3':
            example_3_load_and_predict()
        elif choice == '4':
            example_4_batch_analysis()
        elif choice == '5':
            example_5_visualization()
        elif choice == '0':
            # example_1_quick_start()  # 시간이 오래 걸리므로 스킵
            example_2_step_by_step()
            example_3_load_and_predict()
            example_4_batch_analysis()
            example_5_visualization()
        else:
            print("잘못된 선택입니다.")

    except KeyboardInterrupt:
        print("\n\n프로그램이 중단되었습니다.")
    except Exception as e:
        print(f"\n오류 발생: {e}")
        import traceback
        traceback.print_exc()


if __name__ == '__main__':
    # 자동 실행 모드 (예제 2 실행)
    if len(sys.argv) > 1 and sys.argv[1] == '--auto':
        print("자동 모드: 예제 2 실행")
        example_2_step_by_step()
    else:
        main()
