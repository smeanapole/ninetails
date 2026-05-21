"""Placeholder for Dorado cDNA pipeline - under construction."""

import pandas as pd
from typing import Dict, Union
import warnings


def check_tails_dorado_cDNA(
    bam_file: str,
    dorado_summary: Union[str, pd.DataFrame],
    pod5_dir: str,
    num_cores: int = 1,
    qc: bool = True,
    save_dir: str = './output',
    prefix: str = '',
    part_size: int = 40000,
    cleanup: bool = False
) -> Dict[str, pd.DataFrame]:
    """
    Dorado cDNA pipeline - UNDER CONSTRUCTION.
    
    This function is a placeholder for the cDNA analysis pipeline which will
    support complementary DNA (cDNA) sequencing data with automatic read
    orientation classification (polyA vs polyT).
    
    **WARNING: This pipeline is not yet implemented. Please do not use it.**
    
    Parameters
    ----------
    bam_file : str
        Path to BAM file containing aligned cDNA reads
    dorado_summary : str or pd.DataFrame
        Path to Dorado summary file or DataFrame
    pod5_dir : str
        Directory containing POD5 files
    num_cores : int, optional
        Number of CPU cores (default 1)
    qc : bool, optional
        Apply quality control (default True)
    save_dir : str, optional
        Output directory (default './output')
    prefix : str, optional
        File prefix (default '')
    part_size : int, optional
        Reads per chunk (default 40000)
    cleanup : bool, optional
        Remove temp files (default False)
    
    Returns
    -------
    Dict[str, pd.DataFrame]
        Dictionary with 'read_classes' and 'nonadenosine_residues' DataFrames
    
    Raises
    ------
    NotImplementedError
        This function is not yet implemented
    
    Examples
    --------
    >>> # NOT YET IMPLEMENTED
    >>> results = check_tails_dorado_cDNA(
    ...     bam_file="aligned.bam",
    ...     dorado_summary="summary.txt",
    ...     pod5_dir="/pod5/",
    ...     num_cores=8
    ... )
    """
    warnings.warn(
        "check_tails_dorado_cDNA() is under construction and not yet functional. "
        "Please use check_tails_dorado_DRS() for direct RNA sequencing data.",
        UserWarning,
        stacklevel=2
    )
    
    raise NotImplementedError(
        "The cDNA pipeline is currently under construction. "
        "Expected completion: Q2 2025. "
        "Please use the Dorado DRS pipeline (check_tails_dorado_DRS) for now."
    )
