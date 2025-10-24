"""
CPP Penetration Efficiency Prediction Model

This module implements a deep learning model to predict cell-penetrating peptide
penetration efficiency based on sequence features.
"""

import numpy as np
import pickle
import os
from typing import Tuple, Optional, List
import json


class CPPPredictionModel:
    """
    Deep Neural Network for predicting CPP penetration efficiency

    Architecture:
    - Input: Feature vector (35 dimensions)
    - Hidden layers with ReLU activation
    - Output: Penetration efficiency score (0-1)
    """

    def __init__(
        self,
        input_dim: int = 35,
        hidden_dims: List[int] = [128, 64, 32],
        learning_rate: float = 0.001,
        dropout_rate: float = 0.3
    ):
        """
        Initialize prediction model

        Args:
            input_dim: Dimension of input features
            hidden_dims: List of hidden layer dimensions
            learning_rate: Learning rate for optimization
            dropout_rate: Dropout rate for regularization
        """
        self.input_dim = input_dim
        self.hidden_dims = hidden_dims
        self.learning_rate = learning_rate
        self.dropout_rate = dropout_rate

        # Initialize weights and biases
        self.weights = []
        self.biases = []
        self._initialize_network()

        # Training history
        self.history = {
            'train_loss': [],
            'val_loss': [],
            'train_mae': [],
            'val_mae': []
        }

    def _initialize_network(self):
        """Initialize network weights using He initialization"""
        layer_dims = [self.input_dim] + self.hidden_dims + [1]

        for i in range(len(layer_dims) - 1):
            # He initialization
            w = np.random.randn(layer_dims[i], layer_dims[i + 1]) * np.sqrt(2.0 / layer_dims[i])
            b = np.zeros((1, layer_dims[i + 1]))

            self.weights.append(w)
            self.biases.append(b)

    def relu(self, x: np.ndarray) -> np.ndarray:
        """ReLU activation function"""
        return np.maximum(0, x)

    def relu_derivative(self, x: np.ndarray) -> np.ndarray:
        """Derivative of ReLU"""
        return (x > 0).astype(float)

    def sigmoid(self, x: np.ndarray) -> np.ndarray:
        """Sigmoid activation function"""
        return 1 / (1 + np.exp(-np.clip(x, -500, 500)))

    def forward(self, x: np.ndarray, training: bool = False) -> Tuple[np.ndarray, List[np.ndarray]]:
        """
        Forward pass through the network

        Args:
            x: Input features (batch_size, input_dim)
            training: Whether in training mode (applies dropout)

        Returns:
            Tuple of (output, activations)
        """
        activations = [x]
        current = x

        # Hidden layers with ReLU
        for i in range(len(self.weights) - 1):
            z = np.dot(current, self.weights[i]) + self.biases[i]
            current = self.relu(z)

            # Apply dropout during training
            if training and self.dropout_rate > 0:
                mask = np.random.binomial(1, 1 - self.dropout_rate, size=current.shape)
                current = current * mask / (1 - self.dropout_rate)

            activations.append(current)

        # Output layer with sigmoid
        z = np.dot(current, self.weights[-1]) + self.biases[-1]
        output = self.sigmoid(z)
        activations.append(output)

        return output, activations

    def backward(
        self,
        x: np.ndarray,
        y: np.ndarray,
        activations: List[np.ndarray]
    ) -> Tuple[List[np.ndarray], List[np.ndarray]]:
        """
        Backward pass (backpropagation)

        Args:
            x: Input features
            y: True labels
            activations: Activations from forward pass

        Returns:
            Tuple of (weight gradients, bias gradients)
        """
        batch_size = x.shape[0]
        weight_grads = [np.zeros_like(w) for w in self.weights]
        bias_grads = [np.zeros_like(b) for b in self.biases]

        # Output layer gradient
        output = activations[-1]
        delta = (output - y) * output * (1 - output)  # Sigmoid derivative

        # Backpropagate through layers
        for i in range(len(self.weights) - 1, -1, -1):
            # Compute gradients
            weight_grads[i] = np.dot(activations[i].T, delta) / batch_size
            bias_grads[i] = np.sum(delta, axis=0, keepdims=True) / batch_size

            # Propagate error to previous layer
            if i > 0:
                delta = np.dot(delta, self.weights[i].T) * self.relu_derivative(activations[i])

        return weight_grads, bias_grads

    def update_weights(
        self,
        weight_grads: List[np.ndarray],
        bias_grads: List[np.ndarray]
    ):
        """Update weights using gradient descent"""
        for i in range(len(self.weights)):
            self.weights[i] -= self.learning_rate * weight_grads[i]
            self.biases[i] -= self.learning_rate * bias_grads[i]

    def predict(self, x: np.ndarray) -> np.ndarray:
        """
        Predict penetration efficiency

        Args:
            x: Input features (batch_size, input_dim)

        Returns:
            Predicted efficiency scores (batch_size, 1)
        """
        output, _ = self.forward(x, training=False)
        return output

    def calculate_loss(self, y_true: np.ndarray, y_pred: np.ndarray) -> float:
        """Calculate mean squared error loss"""
        return np.mean((y_true - y_pred) ** 2)

    def calculate_mae(self, y_true: np.ndarray, y_pred: np.ndarray) -> float:
        """Calculate mean absolute error"""
        return np.mean(np.abs(y_true - y_pred))

    def train_step(
        self,
        x_batch: np.ndarray,
        y_batch: np.ndarray
    ) -> float:
        """
        Perform one training step

        Args:
            x_batch: Input features
            y_batch: True labels

        Returns:
            Loss value
        """
        # Forward pass
        output, activations = self.forward(x_batch, training=True)

        # Calculate loss
        loss = self.calculate_loss(y_batch, output)

        # Backward pass
        weight_grads, bias_grads = self.backward(x_batch, y_batch, activations)

        # Update weights
        self.update_weights(weight_grads, bias_grads)

        return loss

    def fit(
        self,
        x_train: np.ndarray,
        y_train: np.ndarray,
        x_val: Optional[np.ndarray] = None,
        y_val: Optional[np.ndarray] = None,
        epochs: int = 100,
        batch_size: int = 32,
        verbose: bool = True
    ):
        """
        Train the model

        Args:
            x_train: Training features
            y_train: Training labels
            x_val: Validation features
            y_val: Validation labels
            epochs: Number of training epochs
            batch_size: Batch size
            verbose: Whether to print progress
        """
        n_samples = x_train.shape[0]
        n_batches = (n_samples + batch_size - 1) // batch_size

        for epoch in range(epochs):
            # Shuffle training data
            indices = np.random.permutation(n_samples)
            x_train_shuffled = x_train[indices]
            y_train_shuffled = y_train[indices]

            # Train on batches
            epoch_losses = []
            for batch_idx in range(n_batches):
                start_idx = batch_idx * batch_size
                end_idx = min(start_idx + batch_size, n_samples)

                x_batch = x_train_shuffled[start_idx:end_idx]
                y_batch = y_train_shuffled[start_idx:end_idx]

                loss = self.train_step(x_batch, y_batch)
                epoch_losses.append(loss)

            # Calculate metrics
            train_loss = np.mean(epoch_losses)
            train_pred = self.predict(x_train)
            train_mae = self.calculate_mae(y_train, train_pred)

            self.history['train_loss'].append(train_loss)
            self.history['train_mae'].append(train_mae)

            # Validation metrics
            if x_val is not None and y_val is not None:
                val_pred = self.predict(x_val)
                val_loss = self.calculate_loss(y_val, val_pred)
                val_mae = self.calculate_mae(y_val, val_pred)

                self.history['val_loss'].append(val_loss)
                self.history['val_mae'].append(val_mae)

                if verbose and (epoch + 1) % 10 == 0:
                    print(f"Epoch {epoch + 1}/{epochs} - "
                          f"Loss: {train_loss:.4f} - MAE: {train_mae:.4f} - "
                          f"Val Loss: {val_loss:.4f} - Val MAE: {val_mae:.4f}")
            else:
                if verbose and (epoch + 1) % 10 == 0:
                    print(f"Epoch {epoch + 1}/{epochs} - "
                          f"Loss: {train_loss:.4f} - MAE: {train_mae:.4f}")

    def save(self, filepath: str):
        """Save model to file"""
        model_data = {
            'input_dim': self.input_dim,
            'hidden_dims': self.hidden_dims,
            'learning_rate': self.learning_rate,
            'dropout_rate': self.dropout_rate,
            'weights': [w.tolist() for w in self.weights],
            'biases': [b.tolist() for b in self.biases],
            'history': self.history
        }

        with open(filepath, 'w') as f:
            json.dump(model_data, f)

    def load(self, filepath: str):
        """Load model from file"""
        with open(filepath, 'r') as f:
            model_data = json.load(f)

        self.input_dim = model_data['input_dim']
        self.hidden_dims = model_data['hidden_dims']
        self.learning_rate = model_data['learning_rate']
        self.dropout_rate = model_data['dropout_rate']
        self.weights = [np.array(w) for w in model_data['weights']]
        self.biases = [np.array(b) for b in model_data['biases']]
        self.history = model_data['history']

    def get_feature_importance(self, x: np.ndarray) -> np.ndarray:
        """
        Calculate feature importance using input gradients

        Args:
            x: Input features (n_samples, n_features)

        Returns:
            Feature importance scores
        """
        # Forward pass
        output, activations = self.forward(x, training=False)

        # Compute gradients with respect to input
        delta = output * (1 - output)  # Sigmoid derivative

        for i in range(len(self.weights) - 1, 0, -1):
            delta = np.dot(delta, self.weights[i].T) * self.relu_derivative(activations[i])

        input_grads = np.dot(delta, self.weights[0].T)

        # Calculate importance as mean absolute gradient
        importance = np.mean(np.abs(input_grads), axis=0)
        return importance / np.sum(importance)  # Normalize
