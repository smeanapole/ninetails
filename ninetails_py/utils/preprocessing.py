"""
Preprocessing utilities for ninetails package.

Functions for filtering, validating, and preparing input data for analysis.
"""

import pandas as pd
import numpy as np
from pathlib import Path
from typing import Union, List


def filter_dorado_summary(
    summary_data: pd.DataFrame,
    min_tail_length: int = 10,
    min_mapq: int = 0
) -> pd.DataFrame:
    """
    Filter Dorado summary data to remove low-quality reads.
    
    Applies stringent quality filters to ensure only high-confidence reads
    with valid poly(A) tails are processed.
    
    Parameters
    ----------
    summary_data : pd.DataFrame
        DataFrame containing Dorado summary information
    min_tail_length : int, optional
        Minimum poly(A) tail length in nucleotides (default 10)
    min_mapq : int, optional
        Minimum mapping quality score (default 0)
    
    Returns
    -------
    pd.DataFrame
        Filtered summary data
    
    Notes
    -----
    Filters applied:
    - Removes unmapped reads (alignment_direction == "*")
    - Removes reads with zero mapping quality (if min_mapq > 0)
    - Removes reads with invalid start positions (poly_tail_start == 0)
    - Removes reads with tails shorter than min_tail_length
    
    Examples
    --------
    >>> summary = pd.read_csv("dorado_summary.txt", sep="\\t")
    >>> filtered = filter_dorado_summary(summary, min_tail_length=15)
    >>> len(filtered) < len(summary)
    True
    """
    df = summary_data.copy()
    initial_count = len(df)
    
    # Filter unmapped reads
    if 'alignment_direction' in df.columns:
        mapped_mask = df['alignment_direction'] != '*'
        df = df[mapped_mask]
    
    # Filter by mapping quality
    if min_mapq > 0 and 'alignment_mapq' in df.columns:
        mapq_mask = df['alignment_mapq'] >= min_mapq
        df = df[mapq_mask]
    
    # Filter invalid coordinates
    if 'poly_tail_start' in df.columns:
        coord_mask = df['poly_tail_start'] > 0
        df = df[coord_mask]
    
    # Filter short tails
    if 'poly_tail_length' in df.columns:
        length_mask = df['poly_tail_length'] >= min_tail_length
        df = df[length_mask]
    
    filtered_count = len(df)
    removed_count = initial_count - filtered_count
    
    print(f"Filtered {removed_count}/{initial_count} reads "
          f"({100*removed_count/initial_count:.1f}% removed)")
    
    return df.reset_index(drop=True)


def preprocess_inputs(
    dorado_summary: Union[str, pd.DataFrame],
    pod5_dir: str,
    custom_filters: dict = None
) -> pd.DataFrame:
    """
    Preprocess and validate inputs for ninetails analysis.
    
    Parameters
    ----------
    dorado_summary : str or pd.DataFrame
        Path to summary file or DataFrame
    pod5_dir : str
        Directory containing POD5 files
    custom_filters : dict, optional
        Additional custom filters to apply
    
    Returns
    -------
    pd.DataFrame
        Preprocessed and validated summary data
    
    Raises
    ------
    FileNotFoundError
        If summary file or POD5 directory doesn't exist
    ValueError
        If required columns are missing
    """
    # Load summary data
    if isinstance(dorado_summary, str):
        if not Path(dorado_summary).exists():
            raise FileNotFoundError(f"Summary file not found: {dorado_summary}")
        summary = pd.read_csv(dorado_summary, sep='\t')
    else:
        summary = dorado_summary.copy()
    
    # Validate required columns
    required_cols = ['read_id', 'filename', 'poly_tail_start', 'poly_tail_end']
    missing = set(required_cols) - set(summary.columns)
    if missing:
        raise ValueError(f"Missing required columns: {missing}")
    
    # Validate POD5 directory
    pod5_path = Path(pod5_dir)
    if not pod5_path.exists():
        raise FileNotFoundError(f"POD5 directory not found: {pod5_path}")
    
    # Apply standard filters
    summary = filter_dorado_summary(summary)
    
    # Apply custom filters if provided
    if custom_filters:
        for col, condition in custom_filters.items():
            if callable(condition):
                summary = summary[condition(summary[col])]
            else:
                summary = summary[summary[col] == condition]
    
    return summary.reset_index(drop=True)


def process_dorado_summary(
    dorado_summary: Union[str, pd.DataFrame],
    save_dir: str,
    part_size: int = 40000
) -> List[str]:
    """
    Split Dorado summary into smaller parts for processing.
    
    Parameters
    ----------
    dorado_summary : str or pd.DataFrame
        Summary file path or DataFrame
    save_dir : str
        Directory to save split files
    part_size : int, optional
        Number of reads per part (default 40000)
    
    Returns
    -------
    List[str]
        List of paths to split summary files
    """
    # Load data
    if isinstance(dorado_summary, str):
        summary = pd.read_csv(dorado_summary, sep='\t')
        prefix = Path(dorado_summary).stem
    else:
        summary = dorado_summary.copy()
        prefix = 'summary'
    
    # Create output directory
    save_path = Path(save_dir)
    save_path.mkdir(parents=True, exist_ok=True)
    
    # Calculate number of parts
    n_parts = (len(summary) + part_size - 1) // part_size
    
    output_files = []
    
    for i in range(n_parts):
        start_idx = i * part_size
        end_idx = min((i + 1) * part_size, len(summary))
        part_data = summary.iloc[start_idx:end_idx]
        
        output_file = save_path / f"{prefix}_part{i+1}.txt"
        part_data.to_csv(output_file, sep='\t', index=False)
        output_files.append(str(output_file))
        
        print(f"Saved part {i+1}/{n_parts}: {output_file.name}")
    
    print(f"Summary split into {n_parts} parts")
    return output_files
