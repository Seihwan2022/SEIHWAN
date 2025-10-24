"""
Visualization Module

Create charts and plots for kinase selectivity analysis
"""

import matplotlib
matplotlib.use('Agg')  # Use non-interactive backend
import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np
import pandas as pd
import io
import base64

# Set style
sns.set_style("whitegrid")
plt.rcParams['font.family'] = 'sans-serif'
plt.rcParams['font.size'] = 10


def create_selectivity_heatmap(predictions_dict, figsize=(10, 8)):
    """
    Create heatmap of kinase selectivity predictions

    Args:
        predictions_dict (dict): Dictionary of {kinase: pIC50}
        figsize (tuple): Figure size

    Returns:
        str: Base64 encoded image
    """
    # Convert to DataFrame for easier plotting
    df = pd.DataFrame(list(predictions_dict.items()), columns=['Kinase', 'pIC50'])
    df = df.sort_values('pIC50', ascending=False)

    # Create figure
    fig, ax = plt.subplots(figsize=figsize)

    # Create color map
    colors = plt.cm.RdYlGn(np.linspace(0.2, 0.8, len(df)))

    # Create bar plot
    bars = ax.barh(df['Kinase'], df['pIC50'], color=colors)

    ax.set_xlabel('Predicted pIC50', fontsize=12, fontweight='bold')
    ax.set_ylabel('Kinase', fontsize=12, fontweight='bold')
    ax.set_title('Kinase Selectivity Profile', fontsize=14, fontweight='bold')

    # Add value labels
    for i, (kinase, pic50) in enumerate(zip(df['Kinase'], df['pIC50'])):
        ax.text(pic50 + 0.1, i, f'{pic50:.2f}', va='center')

    plt.tight_layout()

    # Convert to base64
    img_base64 = fig_to_base64(fig)
    plt.close(fig)

    return img_base64


def create_selectivity_radar_chart(predictions_dict, target_kinase, top_n=10):
    """
    Create radar chart for selectivity comparison

    Args:
        predictions_dict (dict): Dictionary of {kinase: pIC50}
        target_kinase (str): Target kinase name
        top_n (int): Number of kinases to show

    Returns:
        str: Base64 encoded image
    """
    # Select top N kinases by activity
    sorted_items = sorted(predictions_dict.items(), key=lambda x: x[1], reverse=True)
    top_kinases = sorted_items[:top_n]

    kinases = [k for k, _ in top_kinases]
    values = [v for _, v in top_kinases]

    # Number of variables
    N = len(kinases)
    angles = np.linspace(0, 2 * np.pi, N, endpoint=False).tolist()

    # Close the plot
    values += values[:1]
    angles += angles[:1]
    kinases += kinases[:1]

    # Create figure
    fig, ax = plt.subplots(figsize=(10, 10), subplot_kw=dict(projection='polar'))

    # Plot
    ax.plot(angles, values, 'o-', linewidth=2, label='Activity', color='#667eea')
    ax.fill(angles, values, alpha=0.25, color='#667eea')

    # Fix axis
    ax.set_xticks(angles[:-1])
    ax.set_xticklabels(kinases[:-1])
    ax.set_ylim(0, max(values) * 1.1)

    # Add target kinase highlight
    if target_kinase in kinases:
        idx = kinases.index(target_kinase)
        ax.plot(angles[idx], values[idx], 'o', markersize=15, color='red',
                label=f'Target: {target_kinase}')

    ax.set_title('Kinase Activity Profile (Top 10)', size=14, fontweight='bold', pad=20)
    ax.legend(loc='upper right', bbox_to_anchor=(1.3, 1.1))
    ax.grid(True)

    plt.tight_layout()

    # Convert to base64
    img_base64 = fig_to_base64(fig)
    plt.close(fig)

    return img_base64


def create_selectivity_comparison_chart(comparison_df, target_kinase):
    """
    Create comparison chart for multiple molecules

    Args:
        comparison_df (pd.DataFrame): DataFrame with comparison data
        target_kinase (str): Target kinase name

    Returns:
        str: Base64 encoded image
    """
    fig, axes = plt.subplots(1, 2, figsize=(14, 6))

    # Chart 1: Target Activity
    ax1 = axes[0]
    bars1 = ax1.bar(range(len(comparison_df)), comparison_df['Target_Activity'],
                    color='#667eea', alpha=0.7)
    ax1.set_xlabel('Molecule', fontweight='bold')
    ax1.set_ylabel('Target Activity (pIC50)', fontweight='bold')
    ax1.set_title(f'Activity on {target_kinase}', fontweight='bold')
    ax1.set_xticks(range(len(comparison_df)))
    ax1.set_xticklabels([f'Mol {i+1}' for i in range(len(comparison_df))])

    # Add value labels
    for i, bar in enumerate(bars1):
        height = bar.get_height()
        ax1.text(bar.get_x() + bar.get_width()/2., height,
                f'{height:.2f}', ha='center', va='bottom')

    # Chart 2: Selectivity Score vs Off-Targets
    ax2 = axes[1]
    scatter = ax2.scatter(comparison_df['Selectivity_Score'],
                         comparison_df['Num_Off_Targets'],
                         s=200, c=comparison_df['Target_Activity'],
                         cmap='RdYlGn', alpha=0.6, edgecolors='black')
    ax2.set_xlabel('Selectivity Score', fontweight='bold')
    ax2.set_ylabel('Number of Off-Targets', fontweight='bold')
    ax2.set_title('Selectivity vs Off-Target Profile', fontweight='bold')

    # Add labels
    for i, row in comparison_df.iterrows():
        ax2.annotate(f'Mol {i+1}',
                    (row['Selectivity_Score'], row['Num_Off_Targets']),
                    xytext=(5, 5), textcoords='offset points')

    plt.colorbar(scatter, ax=ax2, label='Target Activity')

    plt.tight_layout()

    # Convert to base64
    img_base64 = fig_to_base64(fig)
    plt.close(fig)

    return img_base64


def create_optimization_progress_chart(history):
    """
    Create chart showing optimization progress

    Args:
        history (list): List of optimization history

    Returns:
        str: Base64 encoded image
    """
    iterations = [h['iteration'] for h in history]
    scores = [h['score_data']['selectivity_score'] for h in history]
    target_activities = [h['score_data']['target_activity'] for h in history]
    off_target_penalties = [h['score_data']['off_target_penalty'] for h in history]

    fig, axes = plt.subplots(2, 1, figsize=(10, 8))

    # Chart 1: Selectivity Score
    ax1 = axes[0]
    ax1.plot(iterations, scores, 'o-', linewidth=2, markersize=8, color='#667eea')
    ax1.set_xlabel('Iteration', fontweight='bold')
    ax1.set_ylabel('Selectivity Score', fontweight='bold')
    ax1.set_title('Optimization Progress', fontweight='bold', fontsize=14)
    ax1.grid(True, alpha=0.3)

    # Chart 2: Target Activity vs Off-Target Penalty
    ax2 = axes[1]
    ax2.plot(iterations, target_activities, 'o-', linewidth=2,
            markersize=8, color='green', label='Target Activity')
    ax2.plot(iterations, off_target_penalties, 's-', linewidth=2,
            markersize=8, color='red', label='Off-Target Penalty')
    ax2.set_xlabel('Iteration', fontweight='bold')
    ax2.set_ylabel('Value', fontweight='bold')
    ax2.set_title('Activity vs Off-Target Trade-off', fontweight='bold')
    ax2.legend()
    ax2.grid(True, alpha=0.3)

    plt.tight_layout()

    # Convert to base64
    img_base64 = fig_to_base64(fig)
    plt.close(fig)

    return img_base64


def create_design_fitness_chart(fitness_history):
    """
    Create chart showing genetic algorithm fitness over generations

    Args:
        fitness_history (list): List of best fitness per generation

    Returns:
        str: Base64 encoded image
    """
    generations = list(range(len(fitness_history)))

    fig, ax = plt.subplots(figsize=(10, 6))

    ax.plot(generations, fitness_history, 'o-', linewidth=2,
           markersize=8, color='#764ba2')
    ax.fill_between(generations, fitness_history, alpha=0.3, color='#764ba2')

    ax.set_xlabel('Generation', fontweight='bold', fontsize=12)
    ax.set_ylabel('Best Fitness', fontweight='bold', fontsize=12)
    ax.set_title('Genetic Algorithm Evolution', fontweight='bold', fontsize=14)
    ax.grid(True, alpha=0.3)

    # Add annotations for start and end
    ax.annotate(f'Start: {fitness_history[0]:.2f}',
               xy=(0, fitness_history[0]),
               xytext=(10, -20),
               textcoords='offset points',
               bbox=dict(boxstyle='round,pad=0.5', fc='yellow', alpha=0.7),
               arrowprops=dict(arrowstyle='->', connectionstyle='arc3,rad=0'))

    ax.annotate(f'End: {fitness_history[-1]:.2f}',
               xy=(len(fitness_history)-1, fitness_history[-1]),
               xytext=(-60, 20),
               textcoords='offset points',
               bbox=dict(boxstyle='round,pad=0.5', fc='lightgreen', alpha=0.7),
               arrowprops=dict(arrowstyle='->', connectionstyle='arc3,rad=0'))

    plt.tight_layout()

    # Convert to base64
    img_base64 = fig_to_base64(fig)
    plt.close(fig)

    return img_base64


def fig_to_base64(fig):
    """
    Convert matplotlib figure to base64 string

    Args:
        fig: Matplotlib figure

    Returns:
        str: Base64 encoded image string
    """
    buf = io.BytesIO()
    fig.savefig(buf, format='png', dpi=100, bbox_inches='tight')
    buf.seek(0)
    img_base64 = base64.b64encode(buf.read()).decode('utf-8')
    buf.close()

    return img_base64


def create_selectivity_matrix_heatmap(molecules_dict, kinases_list):
    """
    Create heatmap matrix for multiple molecules vs multiple kinases

    Args:
        molecules_dict (dict): {molecule_name: {kinase: activity}}
        kinases_list (list): List of kinase names

    Returns:
        str: Base64 encoded image
    """
    # Prepare data matrix
    data = []
    mol_names = []

    for mol_name, predictions in molecules_dict.items():
        mol_names.append(mol_name)
        row = [predictions.get(k, 0) for k in kinases_list]
        data.append(row)

    df = pd.DataFrame(data, index=mol_names, columns=kinases_list)

    # Create heatmap
    fig, ax = plt.subplots(figsize=(12, len(mol_names) * 0.5 + 2))

    sns.heatmap(df, annot=True, fmt='.2f', cmap='RdYlGn',
               cbar_kws={'label': 'pIC50'}, linewidths=0.5,
               ax=ax, vmin=4, vmax=9)

    ax.set_title('Selectivity Matrix Heatmap', fontweight='bold', fontsize=14)
    ax.set_xlabel('Kinase', fontweight='bold')
    ax.set_ylabel('Molecule', fontweight='bold')

    plt.tight_layout()

    # Convert to base64
    img_base64 = fig_to_base64(fig)
    plt.close(fig)

    return img_base64
