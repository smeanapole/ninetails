"""
Signal processing functions for ninetails package.

Provides optimized implementations of signal extraction, winsorization,
pseudomove computation, and interpolation for nanopore sequencing data.
"""

import numpy as np
from typing import List, Dict, Tuple, Optional, Union
from pathlib import Path
import pandas as pd
from concurrent.futures import ProcessPoolExecutor
import multiprocessing


def winsorize_signal(
    signal: np.ndarray,
    lower_quantile: float = 0.005,
    upper_quantile: float = 0.995
) -> np.ndarray:
    """
    Apply winsorization to reduce noise in nanopore signal data.
    
    This function clips extreme values in the signal based on percentiles,
    matching the R implementation behavior exactly.
    
    Parameters
    ----------
    signal : np.ndarray
        Raw signal array from nanopore sequencing
    lower_quantile : float, optional
        Lower quantile for clipping (default 0.005 = 0.5%)
    upper_quantile : float, optional
        Upper quantile for clipping (default 0.995 = 99.5%)
    
    Returns
    -------
    np.ndarray
        Winsorized signal as integers
    
    Examples
    --------
    >>> signal = np.array([100, 105, 102, 5000, 98, 101])
    >>> winsorized = winsorize_signal(signal)
    >>> winsorized.dtype == np.int64
    True
    """
    if len(signal) == 0:
        return signal.astype(int)
    
    # Calculate percentile thresholds
    lower = np.percentile(signal, lower_quantile * 100)
    upper = np.percentile(signal, upper_quantile * 100)
    
    # Clip values to range
    clipped = np.clip(signal, lower, upper)
    
    # Convert to integer (matching R as.integer behavior)
    return clipped.astype(int)


def interpolate_signal(
    signal: np.ndarray,
    target_fraction: float = 0.2
) -> np.ndarray:
    """
    Interpolate signal to standardized length for downstream analysis.
    
    Reduces signal length to a fraction of original size using linear
    interpolation, matching R implementation behavior.
    
    Parameters
    ----------
    signal : np.ndarray
        Input signal array
    target_fraction : float, optional
        Fraction of original length to interpolate to (default 0.2 = 20%)
    
    Returns
    -------
    np.ndarray
        Interpolated signal as integers
    
    Notes
    -----
    The number of points is calculated as ceil(0.2 * len(signal)),
    matching the R implementation exactly.
    """
    if len(signal) == 0:
        return signal.astype(int)
    
    n_points = int(np.ceil(target_fraction * len(signal)))
    
    if n_points <= 0:
        return signal.astype(int)
    
    # Create interpolation coordinates
    x_original = np.arange(len(signal))
    x_new = np.linspace(0, len(signal) - 1, n_points)
    
    # Perform linear interpolation
    interpolated = np.interp(x_new, x_original, signal)
    
    # Round and convert to int (matching R behavior)
    return np.round(interpolated).astype(int)


def extract_tail_signals(
    polya_data: pd.DataFrame,
    pod5_dir: Union[str, Path],
    num_cores: int = 1
) -> Dict[str, np.ndarray]:
    """
    Extract poly(A) tail signals from POD5 files using parallel processing.
    
    This function extracts raw nanopore signal data corresponding to poly(A)
    tail regions from POD5 format files. It applies winsorization and
    interpolation to standardize the signals.
    
    Parameters
    ----------
    polya_data : pd.DataFrame
        DataFrame with columns: read_id, filename, poly_tail_start, poly_tail_end
    pod5_dir : str or Path
        Directory containing POD5 files
    num_cores : int, optional
        Number of CPU cores for parallel processing (default 1)
    
    Returns
    -------
    Dict[str, np.ndarray]
        Dictionary mapping read_id to extracted signal arrays
    
    Raises
    ------
    FileNotFoundError
        If POD5 directory doesn't exist
    ValueError
        If required columns are missing from polya_data
    
    Examples
    --------
    >>> import pandas as pd
    >>> polya_data = pd.DataFrame({
    ...     'read_id': ['read1', 'read2'],
    ...     'filename': ['file1.pod5', 'file1.pod5'],
    ...     'poly_tail_start': [1000, 5000],
    ...     'poly_tail_end': [1500, 5800]
    ... })
    >>> signals = extract_tail_signals(polya_data, '/path/to/pod5/', num_cores=4)
    """
    try:
        import pod5
    except ImportError:
        raise ImportError(
            "POD5 support requires 'pod5' package. Install with: pip install pod5"
        )
    
    pod5_path = Path(pod5_dir)
    if not pod5_path.exists():
        raise FileNotFoundError(f"POD5 directory not found: {pod5_path}")
    
    # Validate required columns
    required_cols = ['read_id', 'filename', 'poly_tail_start', 'poly_tail_end']
    missing = set(required_cols) - set(polya_data.columns)
    if missing:
        raise ValueError(f"Missing required columns: {missing}")
    
    # Filter valid reads
    if 'poly_tail_length' in polya_data.columns:
        valid_mask = (
            (polya_data['poly_tail_length'] > 10) &
            (polya_data['poly_tail_start'] > 0)
        )
    else:
        valid_mask = polya_data['poly_tail_start'] > 0
    
    polya_filtered = polya_data[valid_mask].copy()
    
    if len(polya_filtered) == 0:
        return {}
    
    # Ensure string types
    polya_filtered['read_id'] = polya_filtered['read_id'].astype(str)
    polya_filtered['filename'] = polya_filtered['filename'].astype(str)
    
    # Group by filename for efficient file access
    grouped = polya_filtered.groupby('filename')
    
    def process_file(filename: str, reads_df: pd.DataFrame) -> Dict[str, np.ndarray]:
        """Process a single POD5 file and extract signals for specified reads."""
        file_path = pod5_path / filename
        if not file_path.exists():
            return {}
        
        signals = {}
        try:
            with pod5.Reader(file_path) as reader:
                # Build read_id to read mapping
                read_dict = {str(read.read_id): read for read in reader.reads()}
                
                for _, row in reads_df.iterrows():
                    read_id = row['read_id']
                    if read_id not in read_dict:
                        continue
                    
                    read = read_dict[read_id]
                    signal = np.array(read.signal)
                    
                    start_idx = int(row['poly_tail_start'])
                    end_idx = int(row['poly_tail_end'])
                    
                    # Validate coordinates
                    if not (start_idx > 0 and end_idx > 0 and 
                            start_idx < end_idx and end_idx <= len(signal)):
                        signals[read_id] = np.array([], dtype=int)
                        continue
                    
                    # Extract polyA tail signal
                    tail_signal = signal[start_idx:end_idx]
                    
                    # Apply winsorization (returns integers)
                    tail_signal = winsorize_signal(tail_signal)
                    
                    # Apply interpolation
                    tail_signal = interpolate_signal(tail_signal)
                    
                    signals[read_id] = tail_signal
        except Exception as e:
            print(f"Error processing {file_path}: {e}")
        
        return signals
    
    # Process files in parallel or sequentially
    all_signals = {}
    
    if num_cores > 1 and len(grouped) > 1:
        # Parallel processing
        args_list = [(name, group) for name, group in grouped]
        
        with ProcessPoolExecutor(max_workers=num_cores) as executor:
            results = executor.map(lambda x: process_file(*x), args_list)
            for result in results:
                all_signals.update(result)
    else:
        # Sequential processing
        for filename, reads_df in grouped:
            result = process_file(filename, reads_df)
            all_signals.update(result)
    
    return all_signals


def compute_pseudomoves(
    signal: np.ndarray,
    window_size: int = 50,
    z_threshold: float = 3.0
) -> np.ndarray:
    """
    Compute pseudomoves from signal using z-score peak detection.
    
    Identifies significant transitions in the signal that correspond to
    nucleotide boundaries, using adaptive windowing and z-score thresholding.
    
    Parameters
    ----------
    signal : np.ndarray
        Input signal array (should be winsorized)
    window_size : int, optional
        Size of sliding window for local statistics (default 50)
    z_threshold : float, optional
        Z-score threshold for detecting transitions (default 3.0)
    
    Returns
    -------
    np.ndarray
        Array of indices where pseudomoves occur
    
    Notes
    -----
    This implements the same algorithm as the R version, using z-score
    based outlier detection with adaptive windowing.
    """
    if len(signal) < window_size * 2:
        return np.array([], dtype=int)
    
    # Calculate rolling mean and std
    n = len(signal)
    moves = []
    
    for i in range(window_size, n - window_size):
        # Local window statistics
        window = signal[i - window_size:i + window_size]
        local_mean = np.mean(window)
        local_std = np.std(window)
        
        if local_std == 0:
            continue
        
        # Calculate z-score for current point
        z_score = abs(signal[i] - local_mean) / local_std
        
        if z_score > z_threshold:
            moves.append(i)
    
    return np.array(moves, dtype=int)


def normalize_signal(
    signal: np.ndarray,
    method: str = 'zscore'
) -> np.ndarray:
    """
    Normalize signal using various methods.
    
    Parameters
    ----------
    signal : np.ndarray
        Input signal array
    method : str, optional
        Normalization method: 'zscore', 'minmax', or 'robust' (default 'zscore')
    
    Returns
    -------
    np.ndarray
        Normalized signal as float64
    
    Raises
    ------
    ValueError
        If unknown normalization method is specified
    """
    if method == 'zscore':
        mean = np.mean(signal)
        std = np.std(signal)
        if std == 0:
            return np.zeros_like(signal, dtype=float)
        return (signal - mean) / std
    
    elif method == 'minmax':
        min_val = np.min(signal)
        max_val = np.max(signal)
        if max_val - min_val == 0:
            return np.zeros_like(signal, dtype=float)
        return (signal - min_val) / (max_val - min_val)
    
    elif method == 'robust':
        median = np.median(signal)
        mad = np.median(np.abs(signal - median))
        if mad == 0:
            return np.zeros_like(signal, dtype=float)
        return (signal - median) / (mad * 1.4826)  # Scale factor for normal distribution
    
    else:
        raise ValueError(f"Unknown normalization method: {method}")
