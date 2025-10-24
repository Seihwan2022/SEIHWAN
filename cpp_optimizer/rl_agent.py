"""
Reinforcement Learning Agent for CPP Optimization

This module implements a policy gradient RL agent that learns to optimize
peptide sequences for improved cell penetration efficiency.
"""

import numpy as np
from typing import List, Tuple, Dict, Optional
import json


class CPPAgent:
    """
    Policy Gradient RL Agent for CPP sequence optimization

    Uses REINFORCE algorithm with baseline
    """

    def __init__(
        self,
        state_dim: int = 38,  # 35 features + 3 metadata
        action_dim: int = 53,  # 3 action types + 30 positions + 20 amino acids
        hidden_dims: List[int] = [128, 64],
        learning_rate: float = 0.001,
        gamma: float = 0.99,
        epsilon: float = 0.1
    ):
        """
        Initialize RL agent

        Args:
            state_dim: Dimension of state space
            action_dim: Dimension of action space
            hidden_dims: Hidden layer dimensions
            learning_rate: Learning rate
            gamma: Discount factor
            epsilon: Exploration rate
        """
        self.state_dim = state_dim
        self.action_dim = action_dim
        self.hidden_dims = hidden_dims
        self.learning_rate = learning_rate
        self.gamma = gamma
        self.epsilon = epsilon

        # Policy network
        self.policy_weights = []
        self.policy_biases = []
        self._initialize_policy_network()

        # Value network (baseline)
        self.value_weights = []
        self.value_biases = []
        self._initialize_value_network()

        # Training history
        self.training_history = {
            'episode_rewards': [],
            'episode_lengths': [],
            'policy_losses': [],
            'value_losses': []
        }

        # Experience buffer
        self.episode_states = []
        self.episode_actions = []
        self.episode_rewards = []

    def _initialize_policy_network(self):
        """Initialize policy network"""
        layer_dims = [self.state_dim] + self.hidden_dims + [self.action_dim]

        for i in range(len(layer_dims) - 1):
            w = np.random.randn(layer_dims[i], layer_dims[i + 1]) * np.sqrt(2.0 / layer_dims[i])
            b = np.zeros((1, layer_dims[i + 1]))
            self.policy_weights.append(w)
            self.policy_biases.append(b)

    def _initialize_value_network(self):
        """Initialize value network"""
        layer_dims = [self.state_dim] + self.hidden_dims + [1]

        for i in range(len(layer_dims) - 1):
            w = np.random.randn(layer_dims[i], layer_dims[i + 1]) * np.sqrt(2.0 / layer_dims[i])
            b = np.zeros((1, layer_dims[i + 1]))
            self.value_weights.append(w)
            self.value_biases.append(b)

    def relu(self, x: np.ndarray) -> np.ndarray:
        """ReLU activation"""
        return np.maximum(0, x)

    def softmax(self, x: np.ndarray) -> np.ndarray:
        """Softmax activation for policy"""
        exp_x = np.exp(x - np.max(x, axis=-1, keepdims=True))
        return exp_x / np.sum(exp_x, axis=-1, keepdims=True)

    def policy_forward(self, state: np.ndarray) -> Tuple[np.ndarray, List[np.ndarray]]:
        """
        Forward pass through policy network

        Args:
            state: Input state

        Returns:
            Tuple of (action probabilities, activations)
        """
        if len(state.shape) == 1:
            state = state.reshape(1, -1)

        activations = [state]
        current = state

        # Hidden layers
        for i in range(len(self.policy_weights) - 1):
            z = np.dot(current, self.policy_weights[i]) + self.policy_biases[i]
            current = self.relu(z)
            activations.append(current)

        # Output layer with softmax
        z = np.dot(current, self.policy_weights[-1]) + self.policy_biases[-1]
        action_probs = self.softmax(z)
        activations.append(action_probs)

        return action_probs, activations

    def value_forward(self, state: np.ndarray) -> Tuple[np.ndarray, List[np.ndarray]]:
        """
        Forward pass through value network

        Args:
            state: Input state

        Returns:
            Tuple of (state value, activations)
        """
        if len(state.shape) == 1:
            state = state.reshape(1, -1)

        activations = [state]
        current = state

        # Hidden layers
        for i in range(len(self.value_weights) - 1):
            z = np.dot(current, self.value_weights[i]) + self.value_biases[i]
            current = self.relu(z)
            activations.append(current)

        # Output layer (linear)
        z = np.dot(current, self.value_weights[-1]) + self.value_biases[-1]
        activations.append(z)

        return z, activations

    def select_action(self, state: np.ndarray, deterministic: bool = False) -> np.ndarray:
        """
        Select action based on current policy

        Args:
            state: Current state
            deterministic: If True, select best action; if False, sample

        Returns:
            Action vector
        """
        action_probs, _ = self.policy_forward(state)
        action_probs = action_probs[0]

        # Epsilon-greedy exploration
        if not deterministic and np.random.random() < self.epsilon:
            action_idx = np.random.randint(self.action_dim)
        else:
            if deterministic:
                action_idx = np.argmax(action_probs)
            else:
                action_idx = np.random.choice(self.action_dim, p=action_probs)

        # Convert to one-hot action vector
        action = np.zeros(self.action_dim)
        action[action_idx] = 1.0

        return action

    def store_transition(self, state: np.ndarray, action: np.ndarray, reward: float):
        """Store transition in episode buffer"""
        self.episode_states.append(state)
        self.episode_actions.append(action)
        self.episode_rewards.append(reward)

    def calculate_returns(self, rewards: List[float]) -> np.ndarray:
        """
        Calculate discounted returns

        Args:
            rewards: List of rewards

        Returns:
            Array of discounted returns
        """
        returns = np.zeros(len(rewards))
        running_return = 0.0

        for t in reversed(range(len(rewards))):
            running_return = rewards[t] + self.gamma * running_return
            returns[t] = running_return

        # Normalize returns
        if len(returns) > 1:
            returns = (returns - np.mean(returns)) / (np.std(returns) + 1e-8)

        return returns

    def update_policy(self) -> Tuple[float, float]:
        """
        Update policy and value networks using collected experience

        Returns:
            Tuple of (policy_loss, value_loss)
        """
        if len(self.episode_states) == 0:
            return 0.0, 0.0

        # Convert to numpy arrays
        states = np.array(self.episode_states)
        actions = np.array(self.episode_actions)
        rewards = self.episode_rewards

        # Calculate returns
        returns = self.calculate_returns(rewards)

        # Get current values (baseline)
        values, _ = self.value_forward(states)
        values = values.flatten()

        # Calculate advantages
        advantages = returns - values

        # Update policy network
        policy_loss = self._update_policy_network(states, actions, advantages)

        # Update value network
        value_loss = self._update_value_network(states, returns)

        # Clear episode buffer
        self.episode_states = []
        self.episode_actions = []
        self.episode_rewards = []

        return policy_loss, value_loss

    def _update_policy_network(
        self,
        states: np.ndarray,
        actions: np.ndarray,
        advantages: np.ndarray
    ) -> float:
        """Update policy network using policy gradient"""
        batch_size = states.shape[0]

        # Forward pass
        action_probs, activations = self.policy_forward(states)

        # Calculate log probabilities
        selected_log_probs = np.sum(actions * np.log(action_probs + 1e-8), axis=1)

        # Policy gradient loss
        policy_loss = -np.mean(selected_log_probs * advantages)

        # Backward pass
        # Gradient of log probability
        action_probs_grad = actions - action_probs
        action_probs_grad *= advantages.reshape(-1, 1)
        action_probs_grad /= batch_size

        # Backpropagate
        delta = action_probs_grad

        for i in range(len(self.policy_weights) - 1, -1, -1):
            # Compute gradients
            weight_grad = np.dot(activations[i].T, delta)
            bias_grad = np.sum(delta, axis=0, keepdims=True)

            # Update weights
            self.policy_weights[i] += self.learning_rate * weight_grad
            self.policy_biases[i] += self.learning_rate * bias_grad

            # Propagate to previous layer
            if i > 0:
                delta = np.dot(delta, self.policy_weights[i].T)
                delta = delta * (activations[i] > 0)  # ReLU derivative

        return policy_loss

    def _update_value_network(
        self,
        states: np.ndarray,
        returns: np.ndarray
    ) -> float:
        """Update value network using MSE loss"""
        batch_size = states.shape[0]

        # Forward pass
        values, activations = self.value_forward(states)
        values = values.flatten()

        # MSE loss
        value_loss = np.mean((values - returns) ** 2)

        # Backward pass
        delta = (values - returns).reshape(-1, 1) / batch_size

        for i in range(len(self.value_weights) - 1, -1, -1):
            # Compute gradients
            weight_grad = np.dot(activations[i].T, delta)
            bias_grad = np.sum(delta, axis=0, keepdims=True)

            # Update weights
            self.value_weights[i] -= self.learning_rate * weight_grad
            self.value_biases[i] -= self.learning_rate * bias_grad

            # Propagate to previous layer
            if i > 0:
                delta = np.dot(delta, self.value_weights[i].T)
                delta = delta * (activations[i] > 0)  # ReLU derivative

        return value_loss

    def train_episode(self, env, max_steps: int = 100) -> Dict:
        """
        Train for one episode

        Args:
            env: CPP environment
            max_steps: Maximum steps per episode

        Returns:
            Episode statistics
        """
        state = env.reset()
        episode_reward = 0.0
        episode_length = 0

        for step in range(max_steps):
            # Select action
            action_vector = self.select_action(state)

            # Decode action
            action = env.decode_action(action_vector)

            # Take step
            next_state, reward, done, info = env.step(action)

            # Store transition
            self.store_transition(state, action_vector, reward)

            episode_reward += reward
            episode_length += 1
            state = next_state

            if done:
                break

        # Update policy
        policy_loss, value_loss = self.update_policy()

        # Record statistics
        stats = {
            'episode_reward': episode_reward,
            'episode_length': episode_length,
            'policy_loss': policy_loss,
            'value_loss': value_loss,
            'final_score': info.get('score', 0.0),
            'final_sequence': info.get('sequence', '')
        }

        return stats

    def train(
        self,
        env,
        n_episodes: int = 1000,
        max_steps: int = 100,
        verbose: bool = True
    ):
        """
        Train agent for multiple episodes

        Args:
            env: CPP environment
            n_episodes: Number of training episodes
            max_steps: Maximum steps per episode
            verbose: Whether to print progress
        """
        for episode in range(n_episodes):
            stats = self.train_episode(env, max_steps)

            # Record history
            self.training_history['episode_rewards'].append(stats['episode_reward'])
            self.training_history['episode_lengths'].append(stats['episode_length'])
            self.training_history['policy_losses'].append(stats['policy_loss'])
            self.training_history['value_losses'].append(stats['value_loss'])

            # Print progress
            if verbose and (episode + 1) % 10 == 0:
                avg_reward = np.mean(self.training_history['episode_rewards'][-10:])
                print(f"Episode {episode + 1}/{n_episodes} - "
                      f"Avg Reward: {avg_reward:.4f} - "
                      f"Final Score: {stats['final_score']:.4f} - "
                      f"Sequence: {stats['final_sequence']}")

            # Decay exploration rate
            self.epsilon = max(0.01, self.epsilon * 0.995)

    def optimize_sequence(
        self,
        env,
        initial_sequence: str,
        n_iterations: int = 100
    ) -> Tuple[str, float]:
        """
        Optimize a specific sequence

        Args:
            env: CPP environment
            initial_sequence: Starting sequence
            n_iterations: Number of optimization iterations

        Returns:
            Tuple of (optimized_sequence, score)
        """
        state = env.reset(initial_sequence)
        best_sequence = initial_sequence
        best_score = env.current_score

        for _ in range(n_iterations):
            # Select action (deterministic)
            action_vector = self.select_action(state, deterministic=True)
            action = env.decode_action(action_vector)

            # Take step
            state, reward, done, info = env.step(action)

            # Update best
            if info['score'] > best_score:
                best_sequence = info['sequence']
                best_score = info['score']

            if done:
                break

        return best_sequence, best_score

    def save(self, filepath: str):
        """Save agent to file"""
        agent_data = {
            'state_dim': self.state_dim,
            'action_dim': self.action_dim,
            'hidden_dims': self.hidden_dims,
            'learning_rate': self.learning_rate,
            'gamma': self.gamma,
            'epsilon': self.epsilon,
            'policy_weights': [w.tolist() for w in self.policy_weights],
            'policy_biases': [b.tolist() for b in self.policy_biases],
            'value_weights': [w.tolist() for w in self.value_weights],
            'value_biases': [b.tolist() for b in self.value_biases],
            'training_history': self.training_history
        }

        with open(filepath, 'w') as f:
            json.dump(agent_data, f)

    def load(self, filepath: str):
        """Load agent from file"""
        with open(filepath, 'r') as f:
            agent_data = json.load(f)

        self.state_dim = agent_data['state_dim']
        self.action_dim = agent_data['action_dim']
        self.hidden_dims = agent_data['hidden_dims']
        self.learning_rate = agent_data['learning_rate']
        self.gamma = agent_data['gamma']
        self.epsilon = agent_data['epsilon']
        self.policy_weights = [np.array(w) for w in agent_data['policy_weights']]
        self.policy_biases = [np.array(b) for b in agent_data['policy_biases']]
        self.value_weights = [np.array(w) for w in agent_data['value_weights']]
        self.value_biases = [np.array(b) for b in agent_data['value_biases']]
        self.training_history = agent_data['training_history']
