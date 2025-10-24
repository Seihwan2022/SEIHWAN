"""
Target Ranking and Scoring Algorithms
타겟 우선순위 및 스코어링 알고리즘
"""

import numpy as np
import networkx as nx
from typing import Dict, List, Tuple, Optional
from sklearn.preprocessing import MinMaxScaler
import torch


class TargetScorer:
    """
    타겟 단백질의 종합 점수를 계산하는 클래스

    다양한 지표를 통합하여 핵심 타겟과 보조 타겟을 식별합니다.
    """

    def __init__(self, weights: Optional[Dict[str, float]] = None):
        """
        Args:
            weights: 각 지표의 가중치 딕셔너리
        """
        # Default weights
        self.weights = weights or {
            'gnn_score': 0.30,           # GNN 모델 예측 점수
            'centrality': 0.20,          # 네트워크 중심성
            'disease_association': 0.20,  # 질환 연관성
            'druggability': 0.15,        # 약물 개발 가능성
            'pathway_enrichment': 0.15   # 경로 농축 점수
        }

        # Normalize weights
        total_weight = sum(self.weights.values())
        self.weights = {k: v / total_weight for k, v in self.weights.items()}

    def calculate_centrality_scores(self, graph: nx.Graph, target_ids: List[str]) -> Dict[str, float]:
        """
        네트워크 중심성 점수 계산

        다양한 중심성 지표를 결합합니다:
        - Degree centrality: 연결 수
        - Betweenness centrality: 중개 역할
        - Closeness centrality: 평균 거리
        - PageRank: 중요도 전파

        Args:
            graph: NetworkX 그래프
            target_ids: 타겟 ID 리스트

        Returns:
            타겟별 중심성 점수 딕셔너리
        """
        # Calculate various centrality measures
        degree_cent = nx.degree_centrality(graph)
        betweenness_cent = nx.betweenness_centrality(graph)
        closeness_cent = nx.closeness_centrality(graph)
        pagerank = nx.pagerank(graph)

        # Combine centrality measures
        centrality_scores = {}

        for target_id in target_ids:
            if target_id in graph:
                score = (
                    0.30 * degree_cent.get(target_id, 0) +
                    0.30 * betweenness_cent.get(target_id, 0) +
                    0.20 * closeness_cent.get(target_id, 0) +
                    0.20 * pagerank.get(target_id, 0)
                )
                centrality_scores[target_id] = score
            else:
                centrality_scores[target_id] = 0.0

        return centrality_scores

    def calculate_pathway_enrichment_scores(
        self,
        graph: nx.Graph,
        target_ids: List[str],
        pathway_nodes: List[str]
    ) -> Dict[str, float]:
        """
        경로 농축 점수 계산

        타겟이 얼마나 많은 중요 경로에 관여하는지 평가합니다.

        Args:
            graph: NetworkX 그래프
            target_ids: 타겟 ID 리스트
            pathway_nodes: 경로 노드 ID 리스트

        Returns:
            타겟별 경로 농축 점수 딕셔너리
        """
        enrichment_scores = {}

        for target_id in target_ids:
            if target_id not in graph:
                enrichment_scores[target_id] = 0.0
                continue

            # Count connections to pathways
            neighbors = list(graph.neighbors(target_id))
            pathway_connections = [n for n in neighbors if n in pathway_nodes]

            if len(pathway_connections) == 0:
                enrichment_scores[target_id] = 0.0
                continue

            # Weight by pathway enrichment scores
            total_score = 0.0
            for pathway_id in pathway_connections:
                pathway_score = graph.nodes[pathway_id].get('enrichment_score', 0.5)
                edge_conf = graph[target_id][pathway_id].get('confidence', 0.5)
                total_score += pathway_score * edge_conf

            enrichment_scores[target_id] = total_score / len(pathway_connections)

        return enrichment_scores

    def integrate_scores(
        self,
        target_ids: List[str],
        gnn_scores: Dict[str, float],
        centrality_scores: Dict[str, float],
        disease_scores: Dict[str, float],
        druggability_scores: Dict[str, float],
        pathway_scores: Dict[str, float]
    ) -> Dict[str, Dict[str, float]]:
        """
        모든 점수를 통합하여 최종 타겟 점수 계산

        Args:
            target_ids: 타겟 ID 리스트
            gnn_scores: GNN 모델 예측 점수
            centrality_scores: 중심성 점수
            disease_scores: 질환 연관성 점수
            druggability_scores: 약물 개발 가능성 점수
            pathway_scores: 경로 농축 점수

        Returns:
            타겟별 점수 딕셔너리 (세부 점수 및 통합 점수 포함)
        """
        # Normalize all scores to 0-1 range
        scaler = MinMaxScaler()

        all_scores = {
            'gnn_score': gnn_scores,
            'centrality': centrality_scores,
            'disease_association': disease_scores,
            'druggability': druggability_scores,
            'pathway_enrichment': pathway_scores
        }

        # Normalize each score type
        normalized_scores = {}
        for score_type, scores in all_scores.items():
            values = np.array([scores.get(tid, 0.0) for tid in target_ids]).reshape(-1, 1)
            if values.max() > 0:
                normalized = scaler.fit_transform(values).flatten()
            else:
                normalized = values.flatten()

            normalized_scores[score_type] = {
                target_ids[i]: normalized[i] for i in range(len(target_ids))
            }

        # Calculate integrated scores
        integrated_scores = {}

        for target_id in target_ids:
            component_scores = {}
            total_score = 0.0

            for score_type, weight in self.weights.items():
                score = normalized_scores[score_type].get(target_id, 0.0)
                component_scores[score_type] = score
                total_score += weight * score

            integrated_scores[target_id] = {
                'total_score': total_score,
                'components': component_scores
            }

        return integrated_scores

    def classify_targets(
        self,
        integrated_scores: Dict[str, Dict[str, float]],
        core_threshold: float = 0.7,
        auxiliary_threshold: float = 0.4
    ) -> Dict[str, str]:
        """
        통합 점수를 기반으로 타겟 분류

        Args:
            integrated_scores: 통합 점수 딕셔너리
            core_threshold: 핵심 타겟 임계값
            auxiliary_threshold: 보조 타겟 임계값

        Returns:
            타겟별 분류 딕셔너리 (core/auxiliary/non-target)
        """
        classifications = {}

        for target_id, scores in integrated_scores.items():
            total_score = scores['total_score']

            if total_score >= core_threshold:
                classifications[target_id] = 'core'
            elif total_score >= auxiliary_threshold:
                classifications[target_id] = 'auxiliary'
            else:
                classifications[target_id] = 'non-target'

        return classifications


class TargetRanker:
    """
    타겟 단백질의 순위를 매기는 클래스
    """

    def __init__(self):
        self.scorer = TargetScorer()

    def rank_targets(
        self,
        graph: nx.Graph,
        targets: Dict[str, Dict],
        gnn_predictions: Optional[Dict[str, float]] = None,
        top_k: Optional[int] = None
    ) -> List[Tuple[str, float, str]]:
        """
        타겟 순위 매기기

        Args:
            graph: NetworkX 그래프
            targets: 타겟 정보 딕셔너리
            gnn_predictions: GNN 모델 예측 (optional)
            top_k: 상위 k개만 반환 (optional)

        Returns:
            (target_id, score, classification) 튜플의 정렬된 리스트
        """
        target_ids = list(targets.keys())

        # Prepare scores
        gnn_scores = gnn_predictions or {tid: targets[tid].get('confidence_score', 0.5)
                                         for tid in target_ids}

        centrality_scores = self.scorer.calculate_centrality_scores(graph, target_ids)

        disease_scores = {tid: targets[tid].get('confidence_score', 0.5)
                         for tid in target_ids}

        druggability_scores = {tid: targets[tid].get('attributes', {}).get('druggability', 0.5)
                              for tid in target_ids}

        # Get pathway nodes
        pathway_nodes = [n for n, d in graph.nodes(data=True)
                        if d.get('node_type') == 'pathway']

        pathway_scores = self.scorer.calculate_pathway_enrichment_scores(
            graph, target_ids, pathway_nodes
        )

        # Integrate scores
        integrated_scores = self.scorer.integrate_scores(
            target_ids,
            gnn_scores,
            centrality_scores,
            disease_scores,
            druggability_scores,
            pathway_scores
        )

        # Classify targets
        classifications = self.scorer.classify_targets(integrated_scores)

        # Create ranking
        ranking = []
        for target_id in target_ids:
            score = integrated_scores[target_id]['total_score']
            classification = classifications[target_id]
            ranking.append((target_id, score, classification))

        # Sort by score (descending)
        ranking.sort(key=lambda x: x[1], reverse=True)

        # Return top k if specified
        if top_k is not None:
            ranking = ranking[:top_k]

        return ranking

    def get_target_details(
        self,
        target_id: str,
        targets: Dict[str, Dict],
        integrated_scores: Dict[str, Dict[str, float]],
        classification: str
    ) -> Dict:
        """
        타겟의 상세 정보 반환

        Args:
            target_id: 타겟 ID
            targets: 타겟 정보 딕셔너리
            integrated_scores: 통합 점수
            classification: 타겟 분류

        Returns:
            상세 정보 딕셔너리
        """
        target_info = targets.get(target_id, {})
        scores = integrated_scores.get(target_id, {})

        details = {
            'id': target_id,
            'name': target_info.get('name', 'Unknown'),
            'gene_symbol': target_info.get('gene_symbol', 'Unknown'),
            'classification': classification,
            'total_score': scores.get('total_score', 0.0),
            'component_scores': scores.get('components', {}),
            'attributes': target_info.get('attributes', {})
        }

        return details


def create_ranking_report(
    ranking: List[Tuple[str, float, str]],
    targets: Dict[str, Dict],
    integrated_scores: Dict[str, Dict[str, float]]
) -> Dict:
    """
    타겟 순위 보고서 생성

    Args:
        ranking: 순위 리스트
        targets: 타겟 정보
        integrated_scores: 통합 점수

    Returns:
        보고서 딕셔너리
    """
    ranker = TargetRanker()

    report = {
        'summary': {
            'total_targets': len(ranking),
            'core_targets': sum(1 for _, _, c in ranking if c == 'core'),
            'auxiliary_targets': sum(1 for _, _, c in ranking if c == 'auxiliary'),
            'non_targets': sum(1 for _, _, c in ranking if c == 'non-target')
        },
        'rankings': []
    }

    for rank, (target_id, score, classification) in enumerate(ranking, 1):
        target_details = ranker.get_target_details(
            target_id, targets, integrated_scores, classification
        )
        target_details['rank'] = rank

        report['rankings'].append(target_details)

    return report
