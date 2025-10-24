"""
Network Analysis Utilities
네트워크 분석 유틸리티
"""

import networkx as nx
import numpy as np
from typing import Dict, List, Tuple, Optional, Set
from collections import defaultdict
import torch


class NetworkAnalyzer:
    """
    질환-타겟 네트워크 분석을 수행하는 클래스
    """

    def __init__(self, graph: nx.Graph):
        """
        Args:
            graph: NetworkX 그래프
        """
        self.graph = graph

    def identify_communities(self, method: str = 'louvain') -> Dict[int, List[str]]:
        """
        네트워크 커뮤니티 탐지

        Args:
            method: 커뮤니티 탐지 방법 ('louvain', 'greedy')

        Returns:
            커뮤니티 ID를 키로 하는 노드 리스트 딕셔너리
        """
        if method == 'louvain':
            try:
                import community as community_louvain
                partition = community_louvain.best_partition(self.graph)
            except ImportError:
                # Fallback to greedy modularity
                method = 'greedy'

        if method == 'greedy':
            from networkx.algorithms import community
            communities_generator = community.greedy_modularity_communities(self.graph)
            communities = list(communities_generator)

            partition = {}
            for comm_id, comm_nodes in enumerate(communities):
                for node in comm_nodes:
                    partition[node] = comm_id

        # Group nodes by community
        communities_dict = defaultdict(list)
        for node, comm_id in partition.items():
            communities_dict[comm_id].append(node)

        return dict(communities_dict)

    def find_hub_nodes(self, top_k: int = 10) -> List[Tuple[str, float]]:
        """
        허브 노드 식별 (높은 차수 중심성)

        Args:
            top_k: 상위 k개 노드 반환

        Returns:
            (node_id, centrality) 튜플 리스트
        """
        degree_centrality = nx.degree_centrality(self.graph)
        sorted_nodes = sorted(degree_centrality.items(), key=lambda x: x[1], reverse=True)

        return sorted_nodes[:top_k]

    def find_bridge_nodes(self, top_k: int = 10) -> List[Tuple[str, float]]:
        """
        브릿지 노드 식별 (높은 매개 중심성)

        Args:
            top_k: 상위 k개 노드 반환

        Returns:
            (node_id, centrality) 튜플 리스트
        """
        betweenness_centrality = nx.betweenness_centrality(self.graph)
        sorted_nodes = sorted(betweenness_centrality.items(), key=lambda x: x[1], reverse=True)

        return sorted_nodes[:top_k]

    def find_shortest_paths(self, source: str, targets: List[str]) -> Dict[str, List[str]]:
        """
        소스 노드에서 여러 타겟 노드까지의 최단 경로 찾기

        Args:
            source: 소스 노드 ID
            targets: 타겟 노드 ID 리스트

        Returns:
            타겟별 최단 경로 딕셔너리
        """
        paths = {}

        for target in targets:
            try:
                path = nx.shortest_path(self.graph, source, target)
                paths[target] = path
            except nx.NetworkXNoPath:
                paths[target] = None

        return paths

    def calculate_node_similarity(self, node1: str, node2: str) -> float:
        """
        두 노드 간 유사도 계산 (Jaccard similarity of neighbors)

        Args:
            node1: 첫 번째 노드 ID
            node2: 두 번째 노드 ID

        Returns:
            유사도 점수 (0-1)
        """
        if node1 not in self.graph or node2 not in self.graph:
            return 0.0

        neighbors1 = set(self.graph.neighbors(node1))
        neighbors2 = set(self.graph.neighbors(node2))

        if len(neighbors1) == 0 and len(neighbors2) == 0:
            return 0.0

        intersection = len(neighbors1.intersection(neighbors2))
        union = len(neighbors1.union(neighbors2))

        return intersection / union if union > 0 else 0.0

    def identify_key_subnetwork(self, seed_nodes: List[str], radius: int = 2) -> nx.Graph:
        """
        시드 노드를 중심으로 핵심 서브네트워크 추출

        Args:
            seed_nodes: 시드 노드 ID 리스트
            radius: 탐색 반경

        Returns:
            서브네트워크 그래프
        """
        subgraph_nodes = set(seed_nodes)

        # Expand from seed nodes
        for seed in seed_nodes:
            if seed in self.graph:
                # Get nodes within radius
                for node in self.graph.nodes():
                    try:
                        path_length = nx.shortest_path_length(self.graph, seed, node)
                        if path_length <= radius:
                            subgraph_nodes.add(node)
                    except nx.NetworkXNoPath:
                        continue

        return self.graph.subgraph(subgraph_nodes).copy()

    def analyze_pathway_crosstalk(
        self,
        pathway_nodes: List[str]
    ) -> Dict[Tuple[str, str], List[str]]:
        """
        경로 간 크로스토크 분석 (공유 타겟 찾기)

        Args:
            pathway_nodes: 경로 노드 ID 리스트

        Returns:
            경로 쌍을 키로 하는 공유 타겟 리스트 딕셔너리
        """
        crosstalk = {}

        # Get targets for each pathway
        pathway_targets = {}
        for pathway in pathway_nodes:
            if pathway in self.graph:
                neighbors = self.graph.neighbors(pathway)
                targets = [
                    n for n in neighbors
                    if self.graph.nodes[n].get('node_type') == 'target'
                ]
                pathway_targets[pathway] = set(targets)

        # Find shared targets between pathway pairs
        pathways = list(pathway_targets.keys())
        for i in range(len(pathways)):
            for j in range(i + 1, len(pathways)):
                pathway1 = pathways[i]
                pathway2 = pathways[j]

                shared = pathway_targets[pathway1].intersection(pathway_targets[pathway2])

                if len(shared) > 0:
                    crosstalk[(pathway1, pathway2)] = list(shared)

        return crosstalk

    def calculate_network_motifs(self) -> Dict[str, int]:
        """
        네트워크 모티프 계산

        Returns:
            모티프 타입별 개수 딕셔너리
        """
        motifs = {
            'triangles': 0,
            'stars': 0,
            'chains': 0
        }

        # Count triangles
        triangles = nx.triangles(self.graph)
        motifs['triangles'] = sum(triangles.values()) // 3

        # Count star motifs (nodes with degree >= 3)
        for node in self.graph.nodes():
            degree = self.graph.degree(node)
            if degree >= 3:
                motifs['stars'] += 1

        # Count chain motifs (simple paths of length 3)
        for node in self.graph.nodes():
            neighbors = list(self.graph.neighbors(node))
            if len(neighbors) >= 2:
                for i in range(len(neighbors)):
                    for j in range(i + 1, len(neighbors)):
                        n1, n2 = neighbors[i], neighbors[j]
                        if not self.graph.has_edge(n1, n2):
                            motifs['chains'] += 1

        return motifs

    def get_network_summary(self) -> Dict:
        """
        네트워크 요약 통계

        Returns:
            요약 통계 딕셔너리
        """
        target_nodes = [n for n, d in self.graph.nodes(data=True)
                       if d.get('node_type') == 'target']
        pathway_nodes = [n for n, d in self.graph.nodes(data=True)
                        if d.get('node_type') == 'pathway']

        summary = {
            'num_nodes': self.graph.number_of_nodes(),
            'num_edges': self.graph.number_of_edges(),
            'num_targets': len(target_nodes),
            'num_pathways': len(pathway_nodes),
            'density': nx.density(self.graph),
            'is_connected': nx.is_connected(self.graph),
            'num_components': nx.number_connected_components(self.graph)
        }

        if len(target_nodes) > 0:
            degrees = [self.graph.degree(n) for n in target_nodes]
            summary['avg_target_degree'] = np.mean(degrees)
            summary['max_target_degree'] = max(degrees)
            summary['min_target_degree'] = min(degrees)

        if nx.is_connected(self.graph):
            summary['diameter'] = nx.diameter(self.graph)
            summary['avg_shortest_path'] = nx.average_shortest_path_length(self.graph)
            summary['radius'] = nx.radius(self.graph)

        # Clustering coefficient
        summary['clustering_coefficient'] = nx.average_clustering(self.graph)

        return summary


class PathwayEnrichmentAnalyzer:
    """
    경로 농축 분석
    """

    def __init__(self, graph: nx.Graph):
        self.graph = graph

    def calculate_pathway_scores(self, target_set: Set[str]) -> Dict[str, float]:
        """
        타겟 세트에 대한 경로 농축 점수 계산

        Args:
            target_set: 타겟 ID 세트

        Returns:
            경로별 농축 점수 딕셔너리
        """
        pathway_nodes = [n for n, d in self.graph.nodes(data=True)
                        if d.get('node_type') == 'pathway']

        pathway_scores = {}

        for pathway in pathway_nodes:
            # Get targets connected to this pathway
            neighbors = self.graph.neighbors(pathway)
            pathway_targets = set([
                n for n in neighbors
                if self.graph.nodes[n].get('node_type') == 'target'
            ])

            # Calculate overlap
            overlap = target_set.intersection(pathway_targets)
            overlap_ratio = len(overlap) / len(pathway_targets) if len(pathway_targets) > 0 else 0

            # Get pathway enrichment score
            pathway_enrichment = self.graph.nodes[pathway].get('enrichment_score', 0.5)

            # Combined score
            score = overlap_ratio * pathway_enrichment

            pathway_scores[pathway] = score

        return pathway_scores

    def rank_pathways(
        self,
        target_set: Set[str],
        top_k: Optional[int] = None
    ) -> List[Tuple[str, float, Dict]]:
        """
        경로 순위 매기기

        Args:
            target_set: 타겟 ID 세트
            top_k: 상위 k개만 반환 (optional)

        Returns:
            (pathway_id, score, info) 튜플 리스트
        """
        pathway_scores = self.calculate_pathway_scores(target_set)

        ranking = []
        for pathway_id, score in pathway_scores.items():
            pathway_info = {
                'name': self.graph.nodes[pathway_id].get('name', 'Unknown'),
                'source': self.graph.nodes[pathway_id].get('source', 'Unknown'),
                'enrichment_score': self.graph.nodes[pathway_id].get('enrichment_score', 0.0)
            }
            ranking.append((pathway_id, score, pathway_info))

        # Sort by score
        ranking.sort(key=lambda x: x[1], reverse=True)

        if top_k is not None:
            ranking = ranking[:top_k]

        return ranking


def convert_network_to_cytoscape_format(graph: nx.Graph) -> Dict:
    """
    NetworkX 그래프를 Cytoscape.js 형식으로 변환

    Args:
        graph: NetworkX 그래프

    Returns:
        Cytoscape.js 형식의 딕셔너리
    """
    elements = {
        'nodes': [],
        'edges': []
    }

    # Add nodes
    for node_id, node_data in graph.nodes(data=True):
        node_type = node_data.get('node_type', 'unknown')

        node_element = {
            'data': {
                'id': node_id,
                'label': node_data.get('name', node_id),
                'type': node_type,
                **node_data
            }
        }

        elements['nodes'].append(node_element)

    # Add edges
    for i, (source, target, edge_data) in enumerate(graph.edges(data=True)):
        edge_element = {
            'data': {
                'id': f'e{i}',
                'source': source,
                'target': target,
                **edge_data
            }
        }

        elements['edges'].append(edge_element)

    return elements
