"""
Reinforcement Learning Environment for CPP Optimization

This module implements a custom RL environment where the agent can modify
peptide sequences to optimize cell penetration efficiency.
"""

import numpy as np
from typing import Tuple, Dict, List, Optional
from .feature_extractor import CPPFeatureExtractor
from .prediction_model import CPPPredictionModel


class CPPEnvironment:
    """
    RL Environment for optimizing CPP sequences

    State: Current peptide sequence (encoded)
    Action: Modify sequence (substitute, insert, delete amino acid)
    Reward: Change in predicted penetration efficiency
    """

    def __init__(
        self,
        prediction_model: CPPPredictionModel,
        max_length: int = 30,
        min_length: int = 5,
        initial_sequence: Optional[str] = None
    ):
        """
        Initialize CPP optimization environment

        Args:
            prediction_model: Trained model for predicting penetration efficiency
            max_length: Maximum peptide length
            min_length: Minimum peptide length
            initial_sequence: Starting sequence (random if None)
        """
        self.prediction_model = prediction_model
        self.max_length = max_length
        self.min_length = min_length
        self.feature_extractor = CPPFeatureExtractor()

        # Action space
        self.n_amino_acids = 20
        self.action_types = ['substitute', 'insert', 'delete']
        self.n_actions = len(self.action_types)

        # State
        self.current_sequence = None
        self.current_score = 0.0
        self.step_count = 0
        self.max_steps = 100

        # History
        self.history = {
            'sequences': [],
            'scores': [],
            'actions': [],
            'rewards': []
        }

        # Initialize
        if initial_sequence:
            self.current_sequence = self.feature_extractor.clean_sequence(initial_sequence)
        else:
            self.current_sequence = self._generate_random_sequence()

        self.current_score = self._evaluate_sequence(self.current_sequence)

    def _generate_random_sequence(self, length: Optional[int] = None) -> str:
        """Generate random peptide sequence"""
        if length is None:
            length = np.random.randint(self.min_length, self.max_length + 1)

        amino_acids = self.feature_extractor.STANDARD_AAS
        sequence = ''.join(np.random.choice(amino_acids, size=length))
        return sequence

    def _evaluate_sequence(self, sequence: str) -> float:
        """
        Evaluate peptide sequence using prediction model

        Args:
            sequence: Peptide sequence

        Returns:
            Predicted penetration efficiency (0-1)
        """
        features = self.feature_extractor.extract_all_features(sequence)
        features = features.reshape(1, -1)
        score = self.prediction_model.predict(features)[0, 0]
        return float(score)

    def get_state(self) -> np.ndarray:
        """
        Get current state representation

        Returns:
            State vector combining sequence encoding and metadata
        """
        # Extract features from current sequence
        features = self.feature_extractor.extract_all_features(self.current_sequence)

        # Add metadata
        metadata = np.array([
            len(self.current_sequence) / self.max_length,  # Normalized length
            self.current_score,  # Current score
            self.step_count / self.max_steps  # Progress
        ])

        # Combine features and metadata
        state = np.concatenate([features, metadata])
        return state

    def _apply_action(self, action: Dict[str, any]) -> str:
        """
        Apply action to current sequence

        Args:
            action: Dictionary with 'type', 'position', and 'amino_acid'

        Returns:
            New sequence after applying action
        """
        sequence = self.current_sequence
        action_type = action['type']
        position = action.get('position', 0)
        amino_acid = action.get('amino_acid', 'A')

        # Ensure position is valid
        position = max(0, min(position, len(sequence)))

        if action_type == 'substitute' and len(sequence) > 0:
            # Substitute amino acid at position
            position = min(position, len(sequence) - 1)
            new_sequence = sequence[:position] + amino_acid + sequence[position + 1:]

        elif action_type == 'insert' and len(sequence) < self.max_length:
            # Insert amino acid at position
            new_sequence = sequence[:position] + amino_acid + sequence[position:]

        elif action_type == 'delete' and len(sequence) > self.min_length:
            # Delete amino acid at position
            position = min(position, len(sequence) - 1)
            new_sequence = sequence[:position] + sequence[position + 1:]

        else:
            # Invalid action, return unchanged
            new_sequence = sequence

        return new_sequence

    def step(self, action: Dict[str, any]) -> Tuple[np.ndarray, float, bool, Dict]:
        """
        Execute one step in the environment

        Args:
            action: Action to take

        Returns:
            Tuple of (next_state, reward, done, info)
        """
        # Store previous sequence and score
        prev_sequence = self.current_sequence
        prev_score = self.current_score

        # Apply action
        new_sequence = self._apply_action(action)

        # Evaluate new sequence
        new_score = self._evaluate_sequence(new_sequence)

        # Calculate reward
        reward = self._calculate_reward(
            prev_sequence, new_sequence,
            prev_score, new_score
        )

        # Update state
        self.current_sequence = new_sequence
        self.current_score = new_score
        self.step_count += 1

        # Record history
        self.history['sequences'].append(new_sequence)
        self.history['scores'].append(new_score)
        self.history['actions'].append(action)
        self.history['rewards'].append(reward)

        # Check if done
        done = self.step_count >= self.max_steps

        # Get next state
        next_state = self.get_state()

        # Info
        info = {
            'sequence': new_sequence,
            'score': new_score,
            'improvement': new_score - prev_score,
            'length': len(new_sequence)
        }

        return next_state, reward, done, info

    def _calculate_reward(
        self,
        prev_sequence: str,
        new_sequence: str,
        prev_score: float,
        new_score: float
    ) -> float:
        """
        Calculate reward for the action

        Reward components:
        1. Improvement in penetration efficiency
        2. Penalty for excessive length changes
        3. Bonus for maintaining valid sequence
        """
        # Main reward: improvement in score
        improvement = new_score - prev_score
        reward = improvement * 10.0  # Scale up

        # Length penalty (discourage extreme length changes)
        length_change = abs(len(new_sequence) - len(prev_sequence))
        length_penalty = -0.1 * length_change

        # Bonus for high scores
        if new_score > 0.7:
            reward += 0.5
        elif new_score > 0.8:
            reward += 1.0

        # Penalty for low scores
        if new_score < 0.3:
            reward -= 0.5

        return reward + length_penalty

    def reset(self, initial_sequence: Optional[str] = None) -> np.ndarray:
        """
        Reset environment to initial state

        Args:
            initial_sequence: Starting sequence (random if None)

        Returns:
            Initial state
        """
        if initial_sequence:
            self.current_sequence = self.feature_extractor.clean_sequence(initial_sequence)
        else:
            self.current_sequence = self._generate_random_sequence()

        self.current_score = self._evaluate_sequence(self.current_sequence)
        self.step_count = 0

        # Reset history
        self.history = {
            'sequences': [self.current_sequence],
            'scores': [self.current_score],
            'actions': [],
            'rewards': []
        }

        return self.get_state()

    def get_best_sequence(self) -> Tuple[str, float]:
        """
        Get best sequence found so far

        Returns:
            Tuple of (best_sequence, best_score)
        """
        if len(self.history['scores']) == 0:
            return self.current_sequence, self.current_score

        best_idx = np.argmax(self.history['scores'])
        best_sequence = self.history['sequences'][best_idx]
        best_score = self.history['scores'][best_idx]

        return best_sequence, best_score

    def sample_random_action(self) -> Dict[str, any]:
        """
        Sample random action

        Returns:
            Random action dictionary
        """
        action_type = np.random.choice(self.action_types)
        position = np.random.randint(0, max(1, len(self.current_sequence)))
        amino_acid = np.random.choice(self.feature_extractor.STANDARD_AAS)

        return {
            'type': action_type,
            'position': position,
            'amino_acid': amino_acid
        }

    def render(self) -> str:
        """
        Render current state as string

        Returns:
            String representation of current state
        """
        output = []
        output.append(f"Step: {self.step_count}/{self.max_steps}")
        output.append(f"Sequence: {self.current_sequence}")
        output.append(f"Length: {len(self.current_sequence)}")
        output.append(f"Score: {self.current_score:.4f}")

        if len(self.history['scores']) > 1:
            best_seq, best_score = self.get_best_sequence()
            output.append(f"Best Score: {best_score:.4f}")
            output.append(f"Best Sequence: {best_seq}")

        return "\n".join(output)

    def get_action_space_size(self) -> int:
        """Get size of action space"""
        # Action type (3) + position (max_length) + amino acid (20)
        return len(self.action_types) + self.max_length + self.n_amino_acids

    def encode_action(self, action: Dict[str, any]) -> np.ndarray:
        """
        Encode action as vector

        Args:
            action: Action dictionary

        Returns:
            Encoded action vector
        """
        action_vector = np.zeros(self.get_action_space_size())

        # Encode action type
        action_type_idx = self.action_types.index(action['type'])
        action_vector[action_type_idx] = 1.0

        # Encode position
        position = action.get('position', 0)
        position_idx = len(self.action_types) + min(position, self.max_length - 1)
        action_vector[position_idx] = 1.0

        # Encode amino acid
        amino_acid = action.get('amino_acid', 'A')
        aa_idx = self.feature_extractor.aa_to_idx.get(amino_acid, 0)
        aa_vector_idx = len(self.action_types) + self.max_length + aa_idx
        action_vector[aa_vector_idx] = 1.0

        return action_vector

    def decode_action(self, action_vector: np.ndarray) -> Dict[str, any]:
        """
        Decode action vector to action dictionary

        Args:
            action_vector: Encoded action vector

        Returns:
            Action dictionary
        """
        # Decode action type
        action_type_probs = action_vector[:len(self.action_types)]
        action_type_idx = np.argmax(action_type_probs)
        action_type = self.action_types[action_type_idx]

        # Decode position
        position_start = len(self.action_types)
        position_end = position_start + self.max_length
        position_probs = action_vector[position_start:position_end]
        position = np.argmax(position_probs)

        # Decode amino acid
        aa_start = position_end
        aa_probs = action_vector[aa_start:]
        aa_idx = np.argmax(aa_probs)
        amino_acid = self.feature_extractor.idx_to_aa[aa_idx]

        return {
            'type': action_type,
            'position': int(position),
            'amino_acid': amino_acid
        }
