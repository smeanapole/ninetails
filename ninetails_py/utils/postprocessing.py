"""Postprocessing utilities for ninetails package."""

import pandas as pd
import numpy as np
from pathlib import Path
from typing import List, Dict, Optional
from datetime import datetime


def merge_nonA_tables(
    nonA_files: List[str],
    output_file: Optional[str] = None
) -> pd.DataFrame:
    """
    Merge multiple non-A residue tables into a single DataFrame.
    
    Parameters
    ----------
    nonA_files : List[str]
        List of paths to non-A residue TSV files
    output_file : str, optional
        Path to save merged results
    
    Returns
    -------
    pd.DataFrame
        Merged non-A residues DataFrame
    """
    dfs = []
    for file in nonA_files:
        df = pd.read_csv(file, sep='\t')
        dfs.append(df)
    
    if len(dfs) == 0:
        return pd.DataFrame()
    
    merged = pd.concat(dfs, ignore_index=True)
    
    if output_file:
        merged.to_csv(output_file, sep='\t', index=False)
        print(f"Saved merged table: {output_file}")
    
    return merged


def summarize_nonA(
    read_classes: pd.DataFrame,
    nonA_residues: pd.DataFrame
) -> Dict:
    """
    Generate summary statistics for non-A analysis results.
    
    Parameters
    ----------
    read_classes : pd.DataFrame
        Read classification results
    nonA_residues : pd.DataFrame
        Non-A residue predictions
    
    Returns
    -------
    Dict
        Summary statistics including:
        - Total reads analyzed
        - Reads by class (decorated/blank/unclassified)
        - Total non-A residues detected
        - Residues by type (C/G/U)
        - Modification frequency
    """
    summary = {}
    
    # Read class counts
    summary['total_reads'] = len(read_classes)
    summary['reads_by_class'] = read_classes['class'].value_counts().to_dict()
    
    # Non-A statistics
    summary['total_nonA_residues'] = len(nonA_residues)
    
    if len(nonA_residues) > 0:
        summary['residues_by_type'] = nonA_residues['prediction'].value_counts().to_dict()
        
        # Calculate modification frequency per read
        decorated_reads = read_classes[read_classes['class'] == 'decorated']
        if len(decorated_reads) > 0:
            summary['avg_modifications_per_decorated_read'] = (
                len(nonA_residues) / len(decorated_reads)
            )
    
    # Overall statistics
    if summary['total_reads'] > 0:
        summary['decoration_rate'] = (
            summary['reads_by_class'].get('decorated', 0) / summary['total_reads']
        )
    
    return summary


def count_residues(
    nonA_residues: pd.DataFrame,
    group_by: str = 'prediction'
) -> pd.DataFrame:
    """
    Count non-A residues grouped by specified column.
    
    Parameters
    ----------
    nonA_residues : pd.DataFrame
        Non-A residue predictions
    group_by : str, optional
        Column to group by (default 'prediction')
    
    Returns
    -------
    pd.DataFrame
        Counts grouped by specified column
    """
    if len(nonA_residues) == 0:
        return pd.DataFrame()
    
    counts = nonA_residues.groupby(group_by).size().reset_index(name='count')
    counts = counts.sort_values('count', ascending=False)
    
    return counts


def create_outputs(
    read_classes: pd.DataFrame,
    nonA_residues: pd.DataFrame,
    save_dir: str,
    prefix: str = ''
) -> Dict[str, str]:
    """
    Save analysis outputs to files.
    
    Parameters
    ----------
    read_classes : pd.DataFrame
        Read classification results
    nonA_residues : pd.DataFrame
        Non-A residue predictions
    save_dir : str
        Output directory
    prefix : str, optional
        File prefix
    
    Returns
    -------
    Dict[str, str]
        Dictionary mapping output type to file path
    """
    save_path = Path(save_dir)
    save_path.mkdir(parents=True, exist_ok=True)
    
    timestamp = datetime.now().strftime('%Y%m%d_%H%M%S')
    prefix_str = f"{prefix}_" if prefix else ""
    
    outputs = {}
    
    # Save read classes
    read_classes_file = save_path / f"{prefix_str}{timestamp}_read_classes.tsv"
    read_classes.to_csv(read_classes_file, sep='\t', index=False)
    outputs['read_classes'] = str(read_classes_file)
    
    # Save non-A residues
    if len(nonA_residues) > 0:
        nonA_file = save_path / f"{prefix_str}{timestamp}_nonadenosine_residues.tsv"
        nonA_residues.to_csv(nonA_file, sep='\t', index=False)
        outputs['nonadenosine_residues'] = str(nonA_file)
    
    # Save summary
    summary = summarize_nonA(read_classes, nonA_residues)
    summary_file = save_path / f"{prefix_str}{timestamp}_summary.txt"
    with open(summary_file, 'w') as f:
        f.write("ninetails Analysis Summary\n")
        f.write("=" * 50 + "\n\n")
        for key, value in summary.items():
            f.write(f"{key}: {value}\n")
    outputs['summary'] = str(summary_file)
    
    print(f"Outputs saved to: {save_path}")
    return outputs
