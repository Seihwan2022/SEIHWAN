"""
ADMET Predictor
ADMET 예측 인터페이스
"""

import torch
import numpy as np
from typing import Dict, List, Optional, Union
from pathlib import Path
from .model import ADMETMultitaskModel
from .features import MolecularFeatureExtractor


class ADMETPredictor:
    """ADMET 특성 예측기"""

    def __init__(
        self,
        model: Optional[ADMETMultitaskModel] = None,
        model_path: Optional[str] = None,
        feature_extractor: Optional[MolecularFeatureExtractor] = None,
        device: str = 'cpu'
    ):
        """
        Args:
            model: 학습된 모델 (선택)
            model_path: 모델 체크포인트 경로 (선택)
            feature_extractor: 특징 추출기
            device: 디바이스 ('cpu' 또는 'cuda')
        """
        self.device = torch.device(device)

        # 특징 추출기 초기화
        if feature_extractor is None:
            feature_extractor = MolecularFeatureExtractor()
        self.feature_extractor = feature_extractor

        # 모델 로드
        if model is not None:
            self.model = model
        elif model_path is not None:
            self.model = self.load_model(model_path)
        else:
            # 기본 모델 생성
            input_dim = self.feature_extractor.get_feature_dim()
            self.model = ADMETMultitaskModel(input_dim=input_dim)

        self.model = self.model.to(self.device)
        self.model.eval()

        # ADMET 속성 설명
        self.property_descriptions = {
            'absorption': {
                'caco2': 'Caco-2 세포 투과성 (장 흡수)',
                'bioavailability': '생체이용률',
                'solubility': '수용해도'
            },
            'distribution': {
                'ppb': '혈장 단백질 결합률',
                'bbb': '뇌혈관장벽(BBB) 투과',
                'vdss': '정상 상태 분포 용적'
            },
            'metabolism': {
                'cyp1a2': 'CYP1A2 저해',
                'cyp2c9': 'CYP2C9 저해',
                'cyp2c19': 'CYP2C19 저해',
                'cyp2d6': 'CYP2D6 저해',
                'cyp3a4': 'CYP3A4 저해'
            },
            'excretion': {
                'half_life': '반감기',
                'clearance': '청소율'
            },
            'toxicity': {
                'herg': 'hERG 칼륨 채널 저해',
                'hepatotoxicity': '간독성',
                'carcinogenicity': '발암성',
                'ames': 'AMES 돌연변이 유발성'
            }
        }

    def load_model(self, model_path: str) -> ADMETMultitaskModel:
        """모델 체크포인트 로드"""
        checkpoint = torch.load(model_path, map_location=self.device)

        # 입력 차원 추출
        input_dim = checkpoint.get('input_dim', self.feature_extractor.get_feature_dim())

        # 모델 생성
        model = ADMETMultitaskModel(input_dim=input_dim)

        # 가중치 로드
        if 'model_state_dict' in checkpoint:
            model.load_state_dict(checkpoint['model_state_dict'])
        else:
            model.load_state_dict(checkpoint)

        print(f"모델 로드 완료: {model_path}")
        return model

    def predict_single(
        self,
        smiles: str,
        return_features: bool = False
    ) -> Dict:
        """
        단일 분자 ADMET 예측

        Args:
            smiles: SMILES 문자열
            return_features: 추출된 특징도 반환할지 여부

        Returns:
            예측 결과 딕셔너리
        """
        # 특징 추출
        features = self.feature_extractor.extract_features(smiles)

        if features is None:
            return {
                'success': False,
                'error': 'Invalid SMILES string',
                'smiles': smiles
            }

        # 텐서 변환
        features_tensor = torch.FloatTensor(features).unsqueeze(0).to(self.device)

        # 예측
        with torch.no_grad():
            predictions = self.model.predict_proba(features_tensor)

        # 결과 포맷팅
        result = {
            'success': True,
            'smiles': smiles,
            'predictions': {}
        }

        for task_name in self.model.task_names:
            task_pred = predictions[task_name].cpu().numpy()[0]
            task_result = {}

            for i, prop_name in enumerate(self.model.output_names[task_name]):
                value = float(task_pred[i])
                task_result[prop_name] = {
                    'value': value,
                    'description': self.property_descriptions[task_name][prop_name]
                }

            result['predictions'][task_name] = task_result

        # Lipinski Rule of Five
        lipinski = self.feature_extractor.get_lipinski_rule_of_five(smiles)
        result['drug_likeness'] = lipinski

        if return_features:
            result['features'] = features

        return result

    def predict_batch(
        self,
        smiles_list: List[str],
        batch_size: int = 32
    ) -> List[Dict]:
        """
        배치 ADMET 예측

        Args:
            smiles_list: SMILES 문자열 리스트
            batch_size: 배치 크기

        Returns:
            예측 결과 리스트
        """
        results = []

        # 배치별 처리
        for i in range(0, len(smiles_list), batch_size):
            batch_smiles = smiles_list[i:i + batch_size]

            for smiles in batch_smiles:
                result = self.predict_single(smiles)
                results.append(result)

        return results

    def predict_from_file(
        self,
        input_path: str,
        output_path: Optional[str] = None,
        smiles_column: str = 'smiles'
    ) -> List[Dict]:
        """
        파일에서 SMILES 읽어서 예측

        Args:
            input_path: 입력 CSV 파일
            output_path: 출력 CSV 파일 (선택)
            smiles_column: SMILES 컬럼 이름

        Returns:
            예측 결과 리스트
        """
        import pandas as pd

        # 데이터 로드
        df = pd.read_csv(input_path)
        smiles_list = df[smiles_column].tolist()

        # 예측
        print(f"예측 중: {len(smiles_list)} 분자")
        results = self.predict_batch(smiles_list)

        # 결과 저장
        if output_path:
            self._save_results_to_csv(results, output_path)
            print(f"결과 저장 완료: {output_path}")

        return results

    def _save_results_to_csv(self, results: List[Dict], output_path: str):
        """예측 결과를 CSV로 저장"""
        import pandas as pd

        rows = []
        for result in results:
            if not result['success']:
                continue

            row = {'smiles': result['smiles']}

            # 예측값 추가
            for task_name, task_preds in result['predictions'].items():
                for prop_name, prop_data in task_preds.items():
                    col_name = f"{task_name}_{prop_name}"
                    row[col_name] = prop_data['value']

            # Drug-likeness 추가
            if 'drug_likeness' in result:
                row['passes_lipinski'] = result['drug_likeness'].get('passes_all', False)

            rows.append(row)

        df = pd.DataFrame(rows)
        df.to_csv(output_path, index=False)

    def get_summary(self, prediction: Dict) -> str:
        """
        예측 결과 요약 문자열 생성

        Args:
            prediction: predict_single의 반환값

        Returns:
            사람이 읽기 쉬운 요약 문자열
        """
        if not prediction['success']:
            return f"예측 실패: {prediction.get('error', 'Unknown error')}"

        lines = [
            f"\n{'=' * 60}",
            f"ADMET 예측 결과: {prediction['smiles']}",
            f"{'=' * 60}\n"
        ]

        # 각 태스크별 결과
        for task_name, task_preds in prediction['predictions'].items():
            task_title = {
                'absorption': '흡수 (Absorption)',
                'distribution': '분포 (Distribution)',
                'metabolism': '대사 (Metabolism)',
                'excretion': '배설 (Excretion)',
                'toxicity': '독성 (Toxicity)'
            }

            lines.append(f"\n[{task_title[task_name]}]")

            for prop_name, prop_data in task_preds.items():
                value = prop_data['value']
                desc = prop_data['description']

                # 분류 태스크는 확률로 표시
                if task_name in ['metabolism', 'toxicity']:
                    lines.append(f"  - {desc}: {value:.1%}")
                else:
                    lines.append(f"  - {desc}: {value:.4f}")

        # Drug-likeness
        if 'drug_likeness' in prediction:
            lipinski = prediction['drug_likeness']
            passes = lipinski.get('passes_all', False)
            status = "통과" if passes else "실패"

            lines.append(f"\n[약물 유사성 (Lipinski's Rule of Five)]")
            lines.append(f"  상태: {status}")

            if 'values' in lipinski:
                values = lipinski['values']
                lines.append(f"  - 분자량: {values['molecular_weight']:.2f} Da")
                lines.append(f"  - LogP: {values['logP']:.2f}")
                lines.append(f"  - H-bond donors: {values['h_bond_donors']}")
                lines.append(f"  - H-bond acceptors: {values['h_bond_acceptors']}")

        lines.append(f"\n{'=' * 60}\n")

        return '\n'.join(lines)
