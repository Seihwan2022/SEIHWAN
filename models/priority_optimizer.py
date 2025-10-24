"""
Target Validation Priority Optimization Module

This module optimizes the order of target validation based on predicted
clinical success probability and various constraints.
"""

import numpy as np
import pandas as pd
from typing import Dict, List, Any, Optional, Tuple
from datetime import datetime
from dataclasses import dataclass, field


@dataclass
class ValidationConstraints:
    """Constraints for target validation optimization."""
    max_parallel_validations: int = 5
    min_success_probability: float = 0.3
    max_cost_per_target: float = 1000000.0
    total_budget: float = 10000000.0
    therapeutic_area_diversity: bool = True
    min_priority_gap: float = 0.1


@dataclass
class TargetPriority:
    """Priority information for a target."""
    target_id: str
    target_name: str
    success_probability: float
    priority_score: float
    rank: int
    estimated_cost: float
    estimated_duration_months: int
    therapeutic_area: str
    validation_phase: str = "proposed"
    dependencies: List[str] = field(default_factory=list)
    risk_factors: List[str] = field(default_factory=list)


class TargetPriorityOptimizer:
    """
    Optimizes target validation order based on multiple factors.

    Considers:
    - Predicted clinical success probability
    - Resource constraints (budget, parallel capacity)
    - Strategic factors (therapeutic area diversity, dependencies)
    - Risk management
    """

    def __init__(self, constraints: Optional[ValidationConstraints] = None):
        """
        Initialize optimizer with constraints.

        Args:
            constraints: Validation constraints
        """
        self.constraints = constraints or ValidationConstraints()
        self.prioritized_targets = []

    def calculate_priority_score(self,
                                 success_probability: float,
                                 cost: float,
                                 duration: int,
                                 strategic_value: float = 0.5) -> float:
        """
        Calculate priority score for a target.

        Priority score combines:
        - Success probability (40%)
        - Cost-effectiveness (30%)
        - Time-to-completion (20%)
        - Strategic value (10%)

        Args:
            success_probability: Predicted success probability (0-1)
            cost: Estimated validation cost
            duration: Estimated duration in months
            strategic_value: Strategic importance (0-1)

        Returns:
            Priority score (0-1)
        """
        # Normalize cost (inverse - lower cost is better)
        max_cost = self.constraints.max_cost_per_target
        cost_score = 1.0 - min(cost / max_cost, 1.0)

        # Normalize duration (inverse - shorter duration is better)
        max_duration = 36  # 3 years as maximum
        duration_score = 1.0 - min(duration / max_duration, 1.0)

        # Weighted combination
        priority_score = (
            0.40 * success_probability +
            0.30 * cost_score +
            0.20 * duration_score +
            0.10 * strategic_value
        )

        return float(np.clip(priority_score, 0, 1))

    def optimize_priorities(self,
                           targets_with_predictions: List[Dict[str, Any]],
                           optimize_for: str = 'balanced') -> List[TargetPriority]:
        """
        Optimize target validation order.

        Args:
            targets_with_predictions: List of targets with predictions
            optimize_for: Optimization strategy ('balanced', 'success', 'cost', 'speed')

        Returns:
            List of prioritized targets
        """
        priorities = []

        for target in targets_with_predictions:
            # Extract target information
            success_prob = target.get('success_probability', 0.5)
            cost = target.get('estimated_cost', 500000.0)
            duration = target.get('estimated_duration_months', 12)
            strategic_value = target.get('strategic_value', 0.5)

            # Calculate base priority score
            priority_score = self.calculate_priority_score(
                success_prob, cost, duration, strategic_value
            )

            # Apply optimization strategy
            if optimize_for == 'success':
                priority_score = 0.7 * success_prob + 0.3 * priority_score
            elif optimize_for == 'cost':
                cost_score = 1.0 - min(cost / self.constraints.max_cost_per_target, 1.0)
                priority_score = 0.6 * cost_score + 0.4 * priority_score
            elif optimize_for == 'speed':
                duration_score = 1.0 - min(duration / 36, 1.0)
                priority_score = 0.6 * duration_score + 0.4 * priority_score

            # Filter by minimum success probability
            if success_prob < self.constraints.min_success_probability:
                continue

            # Create priority object
            target_priority = TargetPriority(
                target_id=target.get('target_id', 'unknown'),
                target_name=target.get('target_name', 'unknown'),
                success_probability=success_prob,
                priority_score=priority_score,
                rank=0,  # Will be assigned after sorting
                estimated_cost=cost,
                estimated_duration_months=duration,
                therapeutic_area=target.get('therapeutic_area', 'unknown'),
                dependencies=target.get('dependencies', []),
                risk_factors=target.get('risk_factors', [])
            )

            priorities.append(target_priority)

        # Sort by priority score
        priorities.sort(key=lambda x: x.priority_score, reverse=True)

        # Assign ranks
        for i, priority in enumerate(priorities):
            priority.rank = i + 1

        # Apply diversity constraints if enabled
        if self.constraints.therapeutic_area_diversity:
            priorities = self._apply_diversity_constraints(priorities)

        # Apply dependency constraints
        priorities = self._resolve_dependencies(priorities)

        self.prioritized_targets = priorities
        return priorities

    def _apply_diversity_constraints(self,
                                    priorities: List[TargetPriority]) -> List[TargetPriority]:
        """
        Apply therapeutic area diversity constraints.

        Ensures top priorities include diverse therapeutic areas.
        """
        if len(priorities) <= self.constraints.max_parallel_validations:
            return priorities

        # Track therapeutic areas in top positions
        top_n = self.constraints.max_parallel_validations
        therapeutic_areas = {}

        # Re-order to maximize diversity in top N
        reordered = []
        remaining = priorities.copy()

        while len(reordered) < top_n and remaining:
            # Find highest priority target from underrepresented area
            for target in remaining:
                area = target.therapeutic_area
                area_count = therapeutic_areas.get(area, 0)

                # Prefer areas with fewer representatives
                if area_count < 2 or len(remaining) == 1:
                    reordered.append(target)
                    therapeutic_areas[area] = area_count + 1
                    remaining.remove(target)
                    break

        # Add remaining targets
        reordered.extend(remaining)

        # Re-assign ranks
        for i, target in enumerate(reordered):
            target.rank = i + 1

        return reordered

    def _resolve_dependencies(self,
                             priorities: List[TargetPriority]) -> List[TargetPriority]:
        """
        Resolve target dependencies to ensure proper ordering.

        If target B depends on target A, ensure A comes before B.
        """
        # Create dependency graph
        target_map = {t.target_id: t for t in priorities}
        resolved = []
        visited = set()

        def visit(target_id: str):
            if target_id in visited:
                return
            if target_id not in target_map:
                return

            target = target_map[target_id]

            # Visit dependencies first
            for dep_id in target.dependencies:
                visit(dep_id)

            if target_id not in visited:
                resolved.append(target)
                visited.add(target_id)

        # Visit all targets
        for target in priorities:
            visit(target.target_id)

        # Re-assign ranks
        for i, target in enumerate(resolved):
            target.rank = i + 1

        return resolved

    def generate_validation_schedule(self,
                                    start_date: Optional[datetime] = None) -> pd.DataFrame:
        """
        Generate validation schedule based on priorities.

        Args:
            start_date: Start date for schedule

        Returns:
            DataFrame with validation schedule
        """
        if not self.prioritized_targets:
            raise ValueError("No prioritized targets available")

        start_date = start_date or datetime.now()
        schedule = []

        # Assign to parallel slots
        current_date = start_date
        active_validations = []

        for target in self.prioritized_targets:
            # Check if we can start this validation
            while len(active_validations) >= self.constraints.max_parallel_validations:
                # Wait for earliest validation to complete
                earliest = min(active_validations, key=lambda x: x['end_date'])
                current_date = earliest['end_date']
                active_validations.remove(earliest)

            # Calculate end date
            end_date = pd.Timestamp(current_date) + pd.DateOffset(
                months=target.estimated_duration_months
            )

            validation = {
                'target_id': target.target_id,
                'target_name': target.target_name,
                'rank': target.rank,
                'priority_score': target.priority_score,
                'success_probability': target.success_probability,
                'start_date': current_date,
                'end_date': end_date,
                'duration_months': target.estimated_duration_months,
                'estimated_cost': target.estimated_cost,
                'therapeutic_area': target.therapeutic_area
            }

            schedule.append(validation)
            active_validations.append(validation)

        return pd.DataFrame(schedule)

    def calculate_portfolio_metrics(self) -> Dict[str, Any]:
        """
        Calculate metrics for the prioritized target portfolio.

        Returns:
            Dictionary of portfolio metrics
        """
        if not self.prioritized_targets:
            return {}

        # Calculate metrics
        total_targets = len(self.prioritized_targets)
        avg_success_prob = np.mean([t.success_probability for t in self.prioritized_targets])
        total_cost = sum(t.estimated_cost for t in self.prioritized_targets)
        avg_duration = np.mean([t.estimated_duration_months for t in self.prioritized_targets])

        # Therapeutic area distribution
        areas = {}
        for target in self.prioritized_targets:
            area = target.therapeutic_area
            areas[area] = areas.get(area, 0) + 1

        # Risk distribution
        risk_categories = {
            'low_risk': 0,
            'medium_risk': 0,
            'high_risk': 0,
            'very_high_risk': 0
        }

        for target in self.prioritized_targets:
            if target.success_probability >= 0.7:
                risk_categories['low_risk'] += 1
            elif target.success_probability >= 0.5:
                risk_categories['medium_risk'] += 1
            elif target.success_probability >= 0.3:
                risk_categories['high_risk'] += 1
            else:
                risk_categories['very_high_risk'] += 1

        return {
            'total_targets': total_targets,
            'average_success_probability': float(avg_success_prob),
            'total_estimated_cost': float(total_cost),
            'average_duration_months': float(avg_duration),
            'therapeutic_area_distribution': areas,
            'risk_distribution': risk_categories,
            'top_5_targets': [
                {
                    'rank': t.rank,
                    'target_id': t.target_id,
                    'target_name': t.target_name,
                    'priority_score': t.priority_score,
                    'success_probability': t.success_probability
                }
                for t in self.prioritized_targets[:5]
            ]
        }

    def export_priorities_to_json(self) -> List[Dict[str, Any]]:
        """
        Export prioritized targets to JSON format.

        Returns:
            List of target priorities as dictionaries
        """
        return [
            {
                'rank': t.rank,
                'target_id': t.target_id,
                'target_name': t.target_name,
                'success_probability': t.success_probability,
                'priority_score': t.priority_score,
                'estimated_cost': t.estimated_cost,
                'estimated_duration_months': t.estimated_duration_months,
                'therapeutic_area': t.therapeutic_area,
                'validation_phase': t.validation_phase,
                'dependencies': t.dependencies,
                'risk_factors': t.risk_factors
            }
            for t in self.prioritized_targets
        ]


def compare_optimization_strategies(
    targets: List[Dict[str, Any]]
) -> Dict[str, List[TargetPriority]]:
    """
    Compare different optimization strategies.

    Args:
        targets: List of targets with predictions

    Returns:
        Dictionary mapping strategy names to prioritized targets
    """
    strategies = ['balanced', 'success', 'cost', 'speed']
    results = {}

    for strategy in strategies:
        optimizer = TargetPriorityOptimizer()
        priorities = optimizer.optimize_priorities(targets, optimize_for=strategy)
        results[strategy] = priorities

    return results
