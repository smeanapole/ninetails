"""
Feature engineering functions for ninetails package.

Implements Gramian Angular Field (GAF) transformation and signal segmentation
algorithms for preparing nanopore signals for CNN classification.
"""

import numpy as np
from typing import List, Dict, Tuple, Optional
from scipy import stats


def create_gaf(
    signal: np.ndarray,
    image_size: int = 64
) -> np.ndarray:
    """
    Create Gramian Angular Field (GAF) matrix from signal.
    
    Transforms 1D signal into 2D GAF representation suitable for CNN input.
    The GAF preserves temporal correlations while encoding the signal in a
    format compatible with image-based neural networks.
    
    Parameters
    ----------
    signal : np.ndarray
        Input signal array (should be normalized)
    image_size : int, optional
        Size of output GAF matrix (default 64x64)
    
    Returns
    -------
    np.ndarray
        GAF matrix of shape (image_size, image_size)
    
    Notes
    -----
    The algorithm:
    1. Normalizes signal to [0, 1] range
    2. Converts to polar coordinates using arccos
    3. Computes GAF using cosine of angle differences
    
    References
    ----------
    Wang, Z., & Oates, T. (2015). Encoding time series as images for visual
    inspection and classification using t-SNE. In AAAI Workshop on Knowledge
    Discovery from Time Series and Event Streams.
    """
    if len(signal) == 0:
        return np.zeros((image_size, image_size), dtype=np.float32)
    
    # Resize signal to image_size if needed
    if len(signal) != image_size:
        x_original = np.arange(len(signal))
        x_new = np.linspace(0, len(signal) - 1, image_size)
        signal_resized = np.interp(x_new, x_original, signal)
    else:
        signal_resized = signal
    
    # Normalize to [0, 1] range
    min_val = np.min(signal_resized)
    max_val = np.max(signal_resized)
    
    if max_val - min_val == 0:
        # Constant signal
        normalized = np.ones(image_size) * 0.5
    else:
        normalized = (signal_resized - min_val) / (max_val - min_val)
    
    # Convert to polar coordinates
    # phi = arccos(value), where value is in [0, 1]
    phi = np.arccos(normalized)
    
    # Compute GAF matrix
    # GAF[i, j] = cos(phi[i] - phi[j])
    gaf = np.cos(phi[:, np.newaxis] - phi[np.newaxis, :])
    
    return gaf.astype(np.float32)


def split_tail_centered(
    signal: np.ndarray,
    chunk_size: int = 100,
    overlap: int = 20
) -> List[np.ndarray]:
    """
    Split signal into overlapping chunks centered on regions of interest.
    
    Divides the poly(A) tail signal into smaller segments for localized
    analysis, with configurable overlap between adjacent chunks.
    
    Parameters
    ----------
    signal : np.ndarray
        Input signal array
    chunk_size : int, optional
        Size of each chunk (default 100)
    overlap : int, optional
        Number of overlapping points between chunks (default 20)
    
    Returns
    -------
    List[np.ndarray]
        List of signal chunks
    
    Examples
    --------
    >>> signal = np.random.randn(500)
    >>> chunks = split_tail_centered(signal, chunk_size=100, overlap=20)
    >>> len(chunks) > 0
    True
    >>> all(len(chunk) == 100 for chunk in chunks)
    True
    """
    if len(signal) < chunk_size:
        # Pad signal if too short
        padding = np.zeros(chunk_size - len(signal))
        signal = np.concatenate([signal, padding])
        return [signal]
    
    chunks = []
    step = chunk_size - overlap
    
    for start in range(0, len(signal) - chunk_size + 1, step):
        chunk = signal[start:start + chunk_size]
        chunks.append(chunk.copy())
    
    # Add final chunk if not already covered
    if len(signal) - chunks[-1].shape[0] > overlap // 2:
        final_chunk = signal[-chunk_size:]
        chunks.append(final_chunk.copy())
    
    return chunks


def create_tail_chunks(
    signal: np.ndarray,
    pseudomoves: np.ndarray,
    chunk_size: int = 50
) -> List[Dict]:
    """
    Create signal chunks based on pseudomove positions.
    
    Segments the signal at detected nucleotide boundaries (pseudomoves)
    for fine-grained analysis of individual residues.
    
    Parameters
    ----------
    signal : np.ndarray
        Input signal array
    pseudomoves : np.ndarray
        Array of indices where pseudomoves occur
    chunk_size : int, optional
        Target size for each chunk (default 50)
    
    Returns
    -------
    List[Dict]
        List of dictionaries containing chunk data:
        - 'signal': np.ndarray of chunk signal
        - 'start': int start index in original signal
        - 'end': int end index in original signal
    """
    if len(pseudomoves) == 0:
        # No pseudomoves detected, split evenly
        chunks = split_tail_centered(signal, chunk_size=chunk_size, overlap=0)
        return [
            {'signal': chunk, 'start': i * chunk_size, 'end': (i + 1) * chunk_size}
            for i, chunk in enumerate(chunks)
        ]
    
    chunks = []
    
    # Create chunks around each pseudomove
    for i, move_idx in enumerate(pseudomoves):
        start = max(0, move_idx - chunk_size // 2)
        end = min(len(signal), move_idx + chunk_size // 2)
        
        # Adjust to ensure consistent chunk size
        if end - start < chunk_size:
            if end < len(signal):
                end = min(len(signal), start + chunk_size)
            else:
                start = max(0, end - chunk_size)
        
        chunk_signal = signal[start:end]
        
        # Pad if necessary
        if len(chunk_signal) < chunk_size:
            padding = np.zeros(chunk_size - len(chunk_signal))
            chunk_signal = np.concatenate([chunk_signal, padding])
        
        chunks.append({
            'signal': chunk_signal,
            'start': int(start),
            'end': int(end)
        })
    
    return chunks


def compute_signal_statistics(
    signal: np.ndarray
) -> Dict[str, float]:
    """
    Compute comprehensive statistical features from signal.
    
    Parameters
    ----------
    signal : np.ndarray
        Input signal array
    
    Returns
    -------
    Dict[str, float]
        Dictionary of statistical features including:
        - mean, std, median, min, max
        - skewness, kurtosis
        - percentiles (25th, 75th)
        - IQR (interquartile range)
    """
    return {
        'mean': float(np.mean(signal)),
        'std': float(np.std(signal)),
        'median': float(np.median(signal)),
        'min': float(np.min(signal)),
        'max': float(np.max(signal)),
        'skewness': float(stats.skew(signal)),
        'kurtosis': float(stats.kurtosis(signal)),
        'percentile_25': float(np.percentile(signal, 25)),
        'percentile_75': float(np.percentile(signal, 75)),
        'iqr': float(np.percentile(signal, 75) - np.percentile(signal, 25))
    }


def detect_modification_regions(
    signal: np.ndarray,
    threshold: float = 2.5,
    min_length: int = 5
) -> List[Tuple[int, int]]:
    """
    Detect candidate modification regions in signal.
    
    Identifies contiguous regions where signal deviates significantly
    from the baseline, indicating potential non-adenosine residues.
    
    Parameters
    ----------
    signal : np.ndarray
        Input signal array
    threshold : float, optional
        Standard deviation threshold for detection (default 2.5)
    min_length : int, optional
        Minimum length of detected regions (default 5)
    
    Returns
    -------
    List[Tuple[int, int]]
        List of (start, end) tuples for detected regions
    """
    mean = np.mean(signal)
    std = np.std(signal)
    
    if std == 0:
        return []
    
    # Identify deviations
    z_scores = np.abs((signal - mean) / std)
    above_threshold = z_scores > threshold
    
    # Find contiguous regions
    regions = []
    in_region = False
    start_idx = 0
    
    for i, is_above in enumerate(above_threshold):
        if is_above and not in_region:
            start_idx = i
            in_region = True
        elif not is_above and in_region:
            if i - start_idx >= min_length:
                regions.append((start_idx, i))
            in_region = False
    
    # Handle region extending to end
    if in_region and len(signal) - start_idx >= min_length:
        regions.append((start_idx, len(signal)))
    
    return regions
