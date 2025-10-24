"""
Disease-Target-Pathway Network Data Model
질환-타겟-경로 네트워크 데이터 모델
"""

import numpy as np
import pandas as pd
import networkx as nx
from typing import Dict, List, Tuple, Optional
import json


class DiseaseTargetNetwork:
    """
    질환 특이적 타겟-경로 네트워크를 표현하는 클래스

    Attributes:
        disease_id: 질환 ID
        disease_name: 질환 이름
        graph: NetworkX 그래프 객체
        targets: 타겟 단백질 딕셔너리
        pathways: 관련 경로 딕셔너리
    """

    def __init__(self, disease_id: str, disease_name: str):
        self.disease_id = disease_id
        self.disease_name = disease_name
        self.graph = nx.Graph()
        self.targets = {}
        self.pathways = {}
        self.interactions = []

    def add_target(self, target_id: str, target_name: str,
                   gene_symbol: str, confidence_score: float,
                   target_type: str = 'unknown',
                   attributes: Optional[Dict] = None):
        """
        타겟 단백질 추가

        Args:
            target_id: 타겟 ID (UniProt ID 등)
            target_name: 타겟 이름
            gene_symbol: 유전자 심볼
            confidence_score: 신뢰도 점수 (0-1)
            target_type: 타겟 유형 (core/auxiliary/unknown)
            attributes: 추가 속성
        """
        if attributes is None:
            attributes = {}

        self.targets[target_id] = {
            'id': target_id,
            'name': target_name,
            'gene_symbol': gene_symbol,
            'confidence_score': confidence_score,
            'target_type': target_type,
            'attributes': attributes
        }

        # 그래프에 노드 추가
        self.graph.add_node(
            target_id,
            node_type='target',
            name=target_name,
            gene_symbol=gene_symbol,
            confidence_score=confidence_score,
            target_type=target_type,
            **attributes
        )

    def add_pathway(self, pathway_id: str, pathway_name: str,
                   source: str = 'KEGG', enrichment_score: float = 0.0,
                   attributes: Optional[Dict] = None):
        """
        생물학적 경로 추가

        Args:
            pathway_id: 경로 ID (KEGG, Reactome 등)
            pathway_name: 경로 이름
            source: 데이터 소스
            enrichment_score: 경로 농축 점수
            attributes: 추가 속성
        """
        if attributes is None:
            attributes = {}

        self.pathways[pathway_id] = {
            'id': pathway_id,
            'name': pathway_name,
            'source': source,
            'enrichment_score': enrichment_score,
            'attributes': attributes
        }

        # 그래프에 노드 추가
        self.graph.add_node(
            pathway_id,
            node_type='pathway',
            name=pathway_name,
            source=source,
            enrichment_score=enrichment_score,
            **attributes
        )

    def add_interaction(self, source_id: str, target_id: str,
                       interaction_type: str, confidence: float,
                       attributes: Optional[Dict] = None):
        """
        노드 간 상호작용 추가

        Args:
            source_id: 소스 노드 ID
            target_id: 타겟 노드 ID
            interaction_type: 상호작용 유형 (PPI, regulation, pathway_membership 등)
            confidence: 상호작용 신뢰도 (0-1)
            attributes: 추가 속성
        """
        if attributes is None:
            attributes = {}

        interaction = {
            'source': source_id,
            'target': target_id,
            'type': interaction_type,
            'confidence': confidence,
            'attributes': attributes
        }

        self.interactions.append(interaction)

        # 그래프에 엣지 추가
        self.graph.add_edge(
            source_id,
            target_id,
            interaction_type=interaction_type,
            confidence=confidence,
            **attributes
        )

    def get_target_neighbors(self, target_id: str, depth: int = 1) -> List[str]:
        """
        타겟의 이웃 노드 반환

        Args:
            target_id: 타겟 ID
            depth: 탐색 깊이

        Returns:
            이웃 노드 ID 리스트
        """
        if target_id not in self.graph:
            return []

        if depth == 1:
            return list(self.graph.neighbors(target_id))
        else:
            # BFS로 depth 깊이까지 탐색
            neighbors = set()
            current_level = {target_id}

            for _ in range(depth):
                next_level = set()
                for node in current_level:
                    next_level.update(self.graph.neighbors(node))
                neighbors.update(next_level)
                current_level = next_level

            neighbors.discard(target_id)
            return list(neighbors)

    def get_pathway_targets(self, pathway_id: str) -> List[str]:
        """
        특정 경로에 속한 타겟들 반환

        Args:
            pathway_id: 경로 ID

        Returns:
            타겟 ID 리스트
        """
        if pathway_id not in self.graph:
            return []

        neighbors = self.graph.neighbors(pathway_id)
        return [
            node for node in neighbors
            if self.graph.nodes[node].get('node_type') == 'target'
        ]

    def get_network_statistics(self) -> Dict:
        """
        네트워크 통계 반환

        Returns:
            네트워크 통계 딕셔너리
        """
        target_nodes = [n for n, d in self.graph.nodes(data=True)
                       if d.get('node_type') == 'target']
        pathway_nodes = [n for n, d in self.graph.nodes(data=True)
                        if d.get('node_type') == 'pathway']

        stats = {
            'num_nodes': self.graph.number_of_nodes(),
            'num_edges': self.graph.number_of_edges(),
            'num_targets': len(target_nodes),
            'num_pathways': len(pathway_nodes),
            'density': nx.density(self.graph),
            'is_connected': nx.is_connected(self.graph)
        }

        if len(target_nodes) > 0:
            stats['avg_degree'] = np.mean([self.graph.degree(n) for n in target_nodes])

        if nx.is_connected(self.graph):
            stats['avg_shortest_path'] = nx.average_shortest_path_length(self.graph)
            stats['diameter'] = nx.diameter(self.graph)

        return stats

    def to_dict(self) -> Dict:
        """
        네트워크를 딕셔너리로 변환

        Returns:
            네트워크 데이터 딕셔너리
        """
        return {
            'disease_id': self.disease_id,
            'disease_name': self.disease_name,
            'targets': self.targets,
            'pathways': self.pathways,
            'interactions': self.interactions,
            'statistics': self.get_network_statistics()
        }

    def save(self, filepath: str):
        """
        네트워크를 JSON 파일로 저장

        Args:
            filepath: 저장 경로
        """
        with open(filepath, 'w', encoding='utf-8') as f:
            json.dump(self.to_dict(), f, indent=2, ensure_ascii=False)

    @classmethod
    def load(cls, filepath: str) -> 'DiseaseTargetNetwork':
        """
        JSON 파일에서 네트워크 로드

        Args:
            filepath: 파일 경로

        Returns:
            DiseaseTargetNetwork 객체
        """
        with open(filepath, 'r', encoding='utf-8') as f:
            data = json.load(f)

        network = cls(data['disease_id'], data['disease_name'])

        # 타겟 추가
        for target_id, target_data in data['targets'].items():
            network.add_target(
                target_id,
                target_data['name'],
                target_data['gene_symbol'],
                target_data['confidence_score'],
                target_data.get('target_type', 'unknown'),
                target_data.get('attributes', {})
            )

        # 경로 추가
        for pathway_id, pathway_data in data['pathways'].items():
            network.add_pathway(
                pathway_id,
                pathway_data['name'],
                pathway_data.get('source', 'KEGG'),
                pathway_data.get('enrichment_score', 0.0),
                pathway_data.get('attributes', {})
            )

        # 상호작용 추가
        for interaction in data['interactions']:
            network.add_interaction(
                interaction['source'],
                interaction['target'],
                interaction['type'],
                interaction['confidence'],
                interaction.get('attributes', {})
            )

        return network


class NetworkDataLoader:
    """
    외부 데이터베이스에서 네트워크 데이터를 로드하는 클래스
    (실제 구현에서는 DisGeNET, STRING, KEGG 등의 API 연동)
    """

    @staticmethod
    def create_sample_network(disease_name: str = "Cancer") -> DiseaseTargetNetwork:
        """
        샘플 네트워크 생성 (테스트용)

        Args:
            disease_name: 질환 이름

        Returns:
            샘플 DiseaseTargetNetwork
        """
        network = DiseaseTargetNetwork(f"DOID_{np.random.randint(1000, 9999)}", disease_name)

        # 샘플 타겟 추가
        sample_targets = [
            ("P04637", "Tumor protein p53", "TP53", 0.95),
            ("P01112", "GTPase KRas", "KRAS", 0.92),
            ("P00533", "Epidermal growth factor receptor", "EGFR", 0.88),
            ("P42336", "Phosphatidylinositol 4,5-bisphosphate 3-kinase", "PIK3CA", 0.85),
            ("Q15759", "Mitogen-activated protein kinase 11", "MAPK11", 0.78),
            ("P31749", "RAC-alpha serine/threonine-protein kinase", "AKT1", 0.87),
            ("P04626", "Receptor tyrosine-protein kinase erbB-2", "ERBB2", 0.83),
            ("P15056", "V-raf murine sarcoma viral oncogene homolog B1", "BRAF", 0.86),
            ("P42574", "Caspase-3", "CASP3", 0.72),
            ("P05231", "Interleukin-6", "IL6", 0.68)
        ]

        for target_id, name, gene_symbol, score in sample_targets:
            network.add_target(
                target_id, name, gene_symbol, score,
                target_type='unknown',
                attributes={
                    'druggability': np.random.uniform(0.5, 1.0),
                    'expression_level': np.random.uniform(0.3, 1.0)
                }
            )

        # 샘플 경로 추가
        sample_pathways = [
            ("hsa05200", "Pathways in cancer", 0.95),
            ("hsa04151", "PI3K-Akt signaling pathway", 0.88),
            ("hsa04010", "MAPK signaling pathway", 0.85),
            ("hsa04210", "Apoptosis", 0.82),
            ("hsa04012", "ErbB signaling pathway", 0.79)
        ]

        for pathway_id, name, score in sample_pathways:
            network.add_pathway(
                pathway_id, name, "KEGG", score,
                attributes={'gene_count': np.random.randint(50, 300)}
            )

        # 샘플 상호작용 추가 (타겟-타겟 PPI)
        ppi_pairs = [
            ("P04637", "P42336", 0.9),  # TP53-PIK3CA
            ("P01112", "P00533", 0.85),  # KRAS-EGFR
            ("P00533", "P04626", 0.88),  # EGFR-ERBB2
            ("P42336", "P31749", 0.92),  # PIK3CA-AKT1
            ("P01112", "P15056", 0.87),  # KRAS-BRAF
            ("Q15759", "P31749", 0.83),  # MAPK11-AKT1
            ("P31749", "P42574", 0.78),  # AKT1-CASP3
        ]

        for source, target, conf in ppi_pairs:
            network.add_interaction(source, target, "PPI", conf)

        # 타겟-경로 연결
        target_pathway_pairs = [
            ("P04637", "hsa05200", 0.95),
            ("P01112", "hsa05200", 0.92),
            ("P00533", "hsa05200", 0.90),
            ("P42336", "hsa04151", 0.88),
            ("P31749", "hsa04151", 0.87),
            ("Q15759", "hsa04010", 0.85),
            ("P15056", "hsa04010", 0.86),
            ("P42574", "hsa04210", 0.82),
            ("P00533", "hsa04012", 0.89),
            ("P04626", "hsa04012", 0.88),
        ]

        for source, target, conf in target_pathway_pairs:
            network.add_interaction(source, target, "pathway_membership", conf)

        return network
