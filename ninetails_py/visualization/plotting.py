"""
Visualization functions for ninetails package.

Plotting utilities for signal inspection, GAF visualization, and result summaries.
"""

import numpy as np
import pandas as pd
from typing import Optional, Union, List
from pathlib import Path


def plot_gaf(
    gaf_matrix: np.ndarray,
    prediction: str = 'A',
    save_path: Optional[str] = None,
    cmap: str = 'viridis'
):
    """
    Plot Gramian Angular Field matrix.
    
    Parameters
    ----------
    gaf_matrix : np.ndarray
        GAF matrix to visualize (should be square)
    prediction : str, optional
        Predicted nucleotide for title (default 'A')
    save_path : str, optional
        Path to save figure
    cmap : str, optional
        Colormap name (default 'viridis')
    """
    try:
        import matplotlib.pyplot as plt
    except ImportError:
        raise ImportError("matplotlib required. Install with: pip install matplotlib")
    
    fig, ax = plt.subplots(figsize=(8, 6))
    im = ax.imshow(gaf_matrix, cmap=cmap, aspect='auto')
    
    ax.set_title(f'Gramian Angular Field - Prediction: {prediction}')
    ax.set_xlabel('Time point')
    ax.set_ylabel('Time point')
    
    plt.colorbar(im, ax=ax, label='GAF value')
    plt.tight_layout()
    
    if save_path:
        plt.savefig(save_path, dpi=300, bbox_inches='tight')
        print(f"Saved GAF plot: {save_path}")
    else:
        plt.show()
    
    plt.close()


def plot_squiggle_pod5(
    read_id: str,
    pod5_file: str,
    poly_tail_start: Optional[int] = None,
    poly_tail_end: Optional[int] = None,
    save_path: Optional[str] = None,
    winsorize: bool = True
):
    """
    Plot raw signal squiggle from POD5 file.
    
    Parameters
    ----------
    read_id : str
        Read identifier to plot
    pod5_file : str
        Path to POD5 file
    poly_tail_start : int, optional
        Start coordinate of poly(A) tail
    poly_tail_end : int, optional
        End coordinate of poly(A) tail
    save_path : str, optional
        Path to save figure
    winsorize : bool, optional
        Apply winsorization to signal (default True)
    """
    try:
        import matplotlib.pyplot as plt
        import pod5
    except ImportError as e:
        raise ImportError(f"Required package not installed: {e}")
    
    # Extract signal
    with pod5.Reader(pod5_file) as reader:
        for read in reader.reads():
            if str(read.read_id) == read_id:
                signal = np.array(read.signal)
                
                if winsorize:
                    from ..core.signal_processing import winsorize_signal
                    signal = winsorize_signal(signal)
                
                break
        else:
            raise ValueError(f"Read ID {read_id} not found in {pod5_file}")
    
    # Create plot
    fig, ax = plt.subplots(figsize=(12, 4))
    
    x_axis = np.arange(len(signal))
    ax.plot(x_axis, signal, linewidth=0.5, color='blue')
    
    # Highlight poly(A) region if coordinates provided
    if poly_tail_start is not None and poly_tail_end is not None:
        ax.axvspan(poly_tail_start, poly_tail_end, 
                   alpha=0.3, color='green', label='Poly(A) tail')
        ax.legend()
    
    ax.set_title(f'Signal Squiggle - Read: {read_id[:8]}...')
    ax.set_xlabel('Sample index')
    ax.set_ylabel('Signal intensity')
    ax.grid(True, alpha=0.3)
    
    plt.tight_layout()
    
    if save_path:
        plt.savefig(save_path, dpi=300, bbox_inches='tight')
        print(f"Saved squiggle plot: {save_path}")
    else:
        plt.show()
    
    plt.close()


def plot_tail_distribution(
    read_classes: pd.DataFrame,
    save_path: Optional[str] = None,
    by_class: bool = True
):
    """
    Plot distribution of poly(A) tail lengths.
    
    Parameters
    ----------
    read_classes : pd.DataFrame
        Read classification results with 'polya_length' column
    save_path : str, optional
        Path to save figure
    by_class : bool, optional
        Show separate distributions per class (default True)
    """
    try:
        import matplotlib.pyplot as plt
        import seaborn as sns
    except ImportError as e:
        raise ImportError(f"Required package not installed: {e}")
    
    fig, ax = plt.subplots(figsize=(10, 6))
    
    if by_class and 'class' in read_classes.columns:
        classes = read_classes['class'].unique()
        for cls in classes:
            subset = read_classes[read_classes['class'] == cls]
            sns.kdeplot(subset['polya_length'], label=cls, ax=ax, fill=True, alpha=0.3)
    else:
        sns.kdeplot(read_classes['polya_length'], ax=ax, fill=True, color='blue')
    
    ax.set_xlabel('Poly(A) tail length (nt)')
    ax.set_ylabel('Density')
    ax.set_title('Distribution of Poly(A) Tail Lengths')
    ax.legend(title='Class' if by_class else None)
    ax.grid(True, alpha=0.3)
    
    plt.tight_layout()
    
    if save_path:
        plt.savefig(save_path, dpi=300, bbox_inches='tight')
        print(f"Saved tail distribution plot: {save_path}")
    else:
        plt.show()
    
    plt.close()


def plot_class_counts(
    read_classes: pd.DataFrame,
    save_path: Optional[str] = None
):
    """
    Plot bar chart of read classification counts.
    
    Parameters
    ----------
    read_classes : pd.DataFrame
        Read classification results with 'class' column
    save_path : str, optional
        Path to save figure
    """
    try:
        import matplotlib.pyplot as plt
    except ImportError:
        raise ImportError("matplotlib required. Install with: pip install matplotlib")
    
    class_counts = read_classes['class'].value_counts()
    
    fig, ax = plt.subplots(figsize=(8, 6))
    
    colors = {'decorated': '#2ecc71', 'blank': '#3498db', 'unclassified': '#95a5a6'}
    bar_colors = [colors.get(cls, '#95a5a6') for cls in class_counts.index]
    
    bars = ax.bar(class_counts.index, class_counts.values, color=bar_colors)
    
    # Add value labels on bars
    for bar in bars:
        height = bar.get_height()
        ax.annotate(f'{int(height)}',
                    xy=(bar.get_x() + bar.get_width() / 2, height),
                    xytext=(0, 3),
                    textcoords="offset points",
                    ha='center', va='bottom')
    
    ax.set_xlabel('Classification')
    ax.set_ylabel('Number of reads')
    ax.set_title('Read Classification Summary')
    ax.grid(True, alpha=0.3, axis='y')
    
    plt.tight_layout()
    
    if save_path:
        plt.savefig(save_path, dpi=300, bbox_inches='tight')
        print(f"Saved class counts plot: {save_path}")
    else:
        plt.show()
    
    plt.close()


def plot_multiple_gaf(
    gaf_matrices: List[np.ndarray],
    predictions: List[str],
    save_path: Optional[str] = None,
    ncols: int = 4
):
    """
    Plot multiple GAF matrices in a grid.
    
    Parameters
    ----------
    gaf_matrices : List[np.ndarray]
        List of GAF matrices to display
    predictions : List[str]
        List of predictions for titles
    save_path : str, optional
        Path to save figure
    ncols : int, optional
        Number of columns in grid (default 4)
    """
    try:
        import matplotlib.pyplot as plt
    except ImportError:
        raise ImportError("matplotlib required. Install with: pip install matplotlib")
    
    n_plots = len(gaf_matrices)
    nrows = (n_plots + ncols - 1) // ncols
    
    fig, axes = plt.subplots(nrows, ncols, figsize=(4*ncols, 4*nrows))
    axes = axes.flatten() if n_plots > 1 else [axes]
    
    for i, (gaf, pred) in enumerate(zip(gaf_matrices, predictions)):
        if i < len(axes):
            im = axes[i].imshow(gaf, cmap='viridis', aspect='auto')
            axes[i].set_title(f'Prediction: {pred}')
            axes[i].axis('off')
    
    # Hide unused subplots
    for i in range(n_plots, len(axes)):
        axes[i].axis('off')
    
    plt.tight_layout()
    
    if save_path:
        plt.savefig(save_path, dpi=300, bbox_inches='tight')
        print(f"Saved multiple GAF plot: {save_path}")
    else:
        plt.show()
    
    plt.close()
