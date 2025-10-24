"""
Test script for Disease-Target Network Analysis System
질환-타겟 네트워크 분석 시스템 테스트 스크립트
"""

import sys
import json
from data.network_data import DiseaseTargetNetwork, NetworkDataLoader
from models.gnn_model import TargetClassifierGAT, MultiTaskTargetGNN, create_pyg_data_from_network
from utils.target_ranking import TargetRanker, create_ranking_report
from utils.network_analysis import NetworkAnalyzer, PathwayEnrichmentAnalyzer
import torch


def test_network_creation():
    """Test 1: 네트워크 생성 테스트"""
    print("\n" + "="*50)
    print("Test 1: 네트워크 생성 테스트")
    print("="*50)

    network = NetworkDataLoader.create_sample_network("Cancer")

    print(f"질환 ID: {network.disease_id}")
    print(f"질환 이름: {network.disease_name}")
    print(f"타겟 수: {len(network.targets)}")
    print(f"경로 수: {len(network.pathways)}")
    print(f"상호작용 수: {len(network.interactions)}")

    stats = network.get_network_statistics()
    print(f"\n네트워크 통계:")
    for key, value in stats.items():
        print(f"  {key}: {value}")

    print("\n타겟 목록 (상위 5개):")
    for i, (target_id, target_info) in enumerate(list(network.targets.items())[:5]):
        print(f"  {i+1}. {target_info['gene_symbol']} ({target_id}): {target_info['name']}")
        print(f"     Confidence: {target_info['confidence_score']:.3f}")

    return network


def test_gnn_model(network):
    """Test 2: GNN 모델 테스트"""
    print("\n" + "="*50)
    print("Test 2: GNN 모델 테스트")
    print("="*50)

    # PyG Data 생성
    pyg_data = create_pyg_data_from_network(network.to_dict())
    print(f"노드 수: {pyg_data.x.shape[0]}")
    print(f"노드 특징 차원: {pyg_data.x.shape[1]}")
    print(f"엣지 수: {pyg_data.edge_index.shape[1]}")

    # Multi-task GNN 모델 테스트
    print("\nMulti-task GNN 모델 초기화...")
    model = MultiTaskTargetGNN(input_dim=16, hidden_dim=64, num_heads=4)
    model.eval()

    print("GNN 예측 수행...")
    with torch.no_grad():
        predictions = model.predict(pyg_data.x, pyg_data.edge_index)

    print(f"\n예측 결과:")
    print(f"  Classification shape: {predictions['class_predictions'].shape}")
    print(f"  Druggability scores shape: {predictions['druggability_scores'].shape}")
    print(f"  Relevance scores shape: {predictions['relevance_scores'].shape}")

    # 타겟 노드만 추출
    target_indices = [i for i, node_id in enumerate(pyg_data.node_ids)
                     if node_id in network.targets]

    print(f"\n타겟 노드 예측 (상위 5개):")
    for idx in target_indices[:5]:
        target_id = pyg_data.node_ids[idx]
        target_info = network.targets[target_id]
        class_pred = predictions['class_predictions'][idx].item()
        class_prob = predictions['class_probabilities'][idx]
        drug_score = predictions['druggability_scores'][idx].item()
        rel_score = predictions['relevance_scores'][idx].item()

        class_names = ['Core', 'Auxiliary', 'Non-target']
        print(f"\n  {target_info['gene_symbol']} ({target_id}):")
        print(f"    Predicted class: {class_names[int(class_pred)]}")
        print(f"    Class probabilities: Core={class_prob[0]:.3f}, Aux={class_prob[1]:.3f}, Non={class_prob[2]:.3f}")
        print(f"    Druggability: {drug_score:.3f}")
        print(f"    Relevance: {rel_score:.3f}")

    return predictions, pyg_data


def test_target_ranking(network, predictions, pyg_data):
    """Test 3: 타겟 순위 매기기 테스트"""
    print("\n" + "="*50)
    print("Test 3: 타겟 순위 매기기 테스트")
    print("="*50)

    # GNN 점수 추출
    target_indices = [i for i, node_id in enumerate(pyg_data.node_ids)
                     if node_id in network.targets]

    gnn_scores = {}
    for idx in target_indices:
        target_id = pyg_data.node_ids[idx]
        class_probs = predictions['class_probabilities'][idx]
        gnn_score = class_probs[0].item() * 1.0 + class_probs[1].item() * 0.5
        gnn_scores[target_id] = gnn_score

    # 타겟 순위 매기기
    ranker = TargetRanker()
    ranking = ranker.rank_targets(
        network.graph,
        network.targets,
        gnn_predictions=gnn_scores,
        top_k=10
    )

    print(f"\n타겟 순위 (상위 10개):")
    print(f"{'순위':<5} {'타겟 ID':<10} {'유전자':<10} {'점수':<8} {'분류':<12}")
    print("-" * 60)

    for rank, (target_id, score, classification) in enumerate(ranking, 1):
        gene_symbol = network.targets[target_id]['gene_symbol']
        class_text = {'core': '핵심 타겟', 'auxiliary': '보조 타겟', 'non-target': '비타겟'}[classification]
        print(f"{rank:<5} {target_id:<10} {gene_symbol:<10} {score:<8.3f} {class_text:<12}")

    # 통합 점수 계산
    target_ids = list(network.targets.keys())
    target_indices_map = {node_id: i for i, node_id in enumerate(pyg_data.node_ids)}

    centrality_scores = ranker.scorer.calculate_centrality_scores(network.graph, target_ids)
    disease_scores = {tid: network.targets[tid].get('confidence_score', 0.5)
                     for tid in target_ids}
    druggability_scores = {tid: predictions['druggability_scores'][target_indices_map[tid]].item()
                          for tid in target_ids if tid in target_indices_map}
    pathway_nodes = [n for n, d in network.graph.nodes(data=True)
                    if d.get('node_type') == 'pathway']
    pathway_scores = ranker.scorer.calculate_pathway_enrichment_scores(
        network.graph, target_ids, pathway_nodes
    )

    integrated_scores = ranker.scorer.integrate_scores(
        target_ids,
        gnn_scores,
        centrality_scores,
        disease_scores,
        druggability_scores,
        pathway_scores
    )

    # 보고서 생성
    report = create_ranking_report(ranking, network.targets, integrated_scores)

    print(f"\n보고서 요약:")
    print(f"  총 타겟 수: {report['summary']['total_targets']}")
    print(f"  핵심 타겟: {report['summary']['core_targets']}")
    print(f"  보조 타겟: {report['summary']['auxiliary_targets']}")
    print(f"  비타겟: {report['summary']['non_targets']}")

    return ranking, integrated_scores


def test_network_analysis(network):
    """Test 4: 네트워크 분석 테스트"""
    print("\n" + "="*50)
    print("Test 4: 네트워크 분석 테스트")
    print("="*50)

    analyzer = NetworkAnalyzer(network.graph)

    # 커뮤니티 탐지
    print("\n커뮤니티 탐지:")
    communities = analyzer.identify_communities()
    print(f"  발견된 커뮤니티 수: {len(communities)}")
    for comm_id, nodes in list(communities.items())[:3]:
        print(f"  커뮤니티 {comm_id}: {len(nodes)}개 노드")

    # 허브 노드
    print("\n허브 노드 (상위 5개):")
    hub_nodes = analyzer.find_hub_nodes(top_k=5)
    for i, (node_id, centrality) in enumerate(hub_nodes, 1):
        node_type = network.graph.nodes[node_id].get('node_type', 'unknown')
        name = network.graph.nodes[node_id].get('name', node_id)
        print(f"  {i}. {name} ({node_type}): {centrality:.3f}")

    # 브릿지 노드
    print("\n브릿지 노드 (상위 5개):")
    bridge_nodes = analyzer.find_bridge_nodes(top_k=5)
    for i, (node_id, centrality) in enumerate(bridge_nodes, 1):
        node_type = network.graph.nodes[node_id].get('node_type', 'unknown')
        name = network.graph.nodes[node_id].get('name', node_id)
        print(f"  {i}. {name} ({node_type}): {centrality:.3f}")

    return analyzer


def test_pathway_enrichment(network, ranking):
    """Test 5: 경로 농축 분석 테스트"""
    print("\n" + "="*50)
    print("Test 5: 경로 농축 분석 테스트")
    print("="*50)

    pathway_analyzer = PathwayEnrichmentAnalyzer(network.graph)

    # 핵심 타겟 선택
    core_targets = set([tid for tid, score, cls in ranking if cls == 'core'])
    print(f"핵심 타겟 수: {len(core_targets)}")

    # 경로 순위
    pathway_ranking = pathway_analyzer.rank_pathways(core_targets, top_k=5)

    print("\n경로 농축 순위 (상위 5개):")
    print(f"{'순위':<5} {'경로 ID':<15} {'점수':<8} {'경로 이름':<40}")
    print("-" * 80)

    for rank, (pathway_id, score, info) in enumerate(pathway_ranking, 1):
        print(f"{rank:<5} {pathway_id:<15} {score:<8.3f} {info['name']:<40}")

    return pathway_ranking


def main():
    """메인 테스트 실행"""
    print("\n" + "="*70)
    print("질환 특이적 타겟-경로 네트워크 분석 AI 시스템 테스트")
    print("Disease-Target Network Analysis AI System Test")
    print("="*70)

    try:
        # Test 1: 네트워크 생성
        network = test_network_creation()

        # Test 2: GNN 모델
        predictions, pyg_data = test_gnn_model(network)

        # Test 3: 타겟 순위
        ranking, integrated_scores = test_target_ranking(network, predictions, pyg_data)

        # Test 4: 네트워크 분석
        analyzer = test_network_analysis(network)

        # Test 5: 경로 농축
        pathway_ranking = test_pathway_enrichment(network, ranking)

        print("\n" + "="*70)
        print("모든 테스트 완료!")
        print("All tests completed successfully!")
        print("="*70)

    except Exception as e:
        print(f"\n에러 발생: {e}")
        import traceback
        traceback.print_exc()
        sys.exit(1)


if __name__ == "__main__":
    main()
