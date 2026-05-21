"""Placeholder for Guppy legacy pipeline."""

import pandas as pd
from typing import Dict, Union
import warnings


def check_tails_guppy(
    polya_data: str,
    sequencing_summary: str,
    workspace: str,
    num_cores: int = 1,
    basecall_group: str = 'Basecall_1D_000',
    pass_only: bool = True,
    save_dir: str = './output'
) -> Dict[str, pd.DataFrame]:
    """
    Legacy Guppy pipeline - UNDER CONSTRUCTION.
    
    This function is a placeholder for the legacy Guppy (<=6.0.0) analysis
    pipeline using fast5 format and Nanopolish poly(A) coordinates.
    
    **WARNING: This pipeline is not yet implemented in Python.**
    
    Parameters
    ----------
    polya_data : str
        Path to Nanopolish output file
    sequencing_summary : str
        Path to sequencing summary file
    workspace : str
        Directory containing basecalled fast5 files
    num_cores : int, optional
        Number of CPU cores (default 1)
    basecall_group : str, optional
        Basecall group name (default 'Basecall_1D_000')
    pass_only : bool, optional
        Process only passed reads (default True)
    save_dir : str, optional
        Output directory (default './output')
    
    Returns
    -------
    Dict[str, pd.DataFrame]
        Dictionary with 'read_classes' and 'nonadenosine_residues' DataFrames
    
    Raises
    ------
    NotImplementedError
        This function is not yet implemented
    
    Notes
    -----
    The Guppy pipeline is no longer actively developed. Critical bug fixes
    only. Users are strongly encouraged to use the Dorado DRS pipeline instead.
    """
    warnings.warn(
        "check_tails_guppy() is not yet implemented in Python. "
        "Please use the R package or the Dorado DRS pipeline instead.",
        UserWarning,
        stacklevel=2
    )
    
    raise NotImplementedError(
        "The Guppy legacy pipeline is not yet available in ninetails-python. "
        "Please use the R package version or migrate to the Dorado DRS pipeline "
        "(check_tails_dorado_DRS) which is the recommended approach."
    )
