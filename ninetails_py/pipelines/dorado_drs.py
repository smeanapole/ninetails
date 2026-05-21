"""
Dorado DRS pipeline for ninetails package.

Complete analysis pipeline for direct RNA sequencing data basecalled with
Dorado >= 1.0.0 using POD5 file format.
"""

import pandas as pd
import numpy as np
from pathlib import Path
from typing import Dict, Optional, Union, List
from datetime import datetime
import logging
from concurrent.futures import ProcessPoolExecutor
import multiprocessing

from ..core.signal_processing import extract_tail_signals, compute_pseudomoves
from ..core.feature_engineering import create_gaf, split_tail_centered
from ..core.classification import load_keras_model, classify_reads
from ..utils.preprocessing import filter_dorado_summary, process_dorado_summary


def check_tails_dorado_DRS(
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
    Complete Oxford Nanopore poly(A) tail analysis pipeline for Dorado DRS data.
    
    This function orchestrates the complete analysis of Oxford Nanopore direct RNA
    sequencing (DRS) data processed with Dorado basecaller (>=1.0.0) using POD5
    file format. The pipeline identifies and characterizes non-adenosine nucleotides
    within poly(A) tails through advanced signal processing and machine learning.
    
    Parameters
    ----------
    dorado_summary : str or pd.DataFrame
        Path to Dorado summary file or DataFrame containing summary information.
        Required columns: read_id, filename, poly_tail_length, poly_tail_start,
        poly_tail_end
    pod5_dir : str
        Directory containing POD5 files
    num_cores : int, optional
        Number of CPU cores for parallel processing (default 1)
    qc : bool, optional
        Apply quality control filtering (default True)
    save_dir : str, optional
        Output directory path (default './output')
    prefix : str, optional
        Prefix for output files (default '')
    part_size : int, optional
        Reads per processing chunk (default 40000)
    cleanup : bool, optional
        Remove intermediate files after completion (default False)
    
    Returns
    -------
    Dict[str, pd.DataFrame]
        Dictionary containing:
        - 'read_classes': DataFrame with classification results for all reads
        - 'nonadenosine_residues': DataFrame with modification-level details
    
    Raises
    ------
    FileNotFoundError
        If POD5 directory doesn't exist
    ValueError
        If required columns are missing from summary
    
    Examples
    --------
    >>> results = check_tails_dorado_DRS(
    ...     dorado_summary="dorado_summary.txt",
    ...     pod5_dir="/path/to/pod5/",
    ...     num_cores=8,
    ...     save_dir="./results/"
    ... )
    >>> print(f"Analyzed {len(results['read_classes'])} reads")
    >>> print(f"Found {len(results['nonadenosine_residues'])} modifications")
    """
    # Setup logging
    log_file = Path(save_dir) / f"{prefix}ninetails_{datetime.now().strftime('%Y%m%d_%H%M%S')}.log"
    logging.basicConfig(
        level=logging.INFO,
        format='%(asctime)s - %(levelname)s - %(message)s',
        handlers=[
            logging.FileHandler(log_file),
            logging.StreamHandler()
        ]
    )
    logger = logging.getLogger(__name__)
    
    logger.info("Starting ninetails Dorado DRS pipeline")
    logger.info(f"POD5 directory: {pod5_dir}")
    logger.info(f"Using {num_cores} CPU cores")
    
    # Create output directories
    save_path = Path(save_dir)
    save_path.mkdir(parents=True, exist_ok=True)
    
    temp_dir = save_path / "temp"
    temp_dir.mkdir(exist_ok=True)
    
    # Load and preprocess summary data
    if isinstance(dorado_summary, str):
        logger.info(f"Reading summary file: {dorado_summary}")
        summary_data = pd.read_csv(dorado_summary, sep='\t')
    else:
        summary_data = dorado_summary.copy()
    
    logger.info(f"Loaded {len(summary_data)} reads from summary")
    
    # Apply quality control filtering
    if qc:
        logger.info("Applying quality control filters")
        summary_data = filter_dorado_summary(summary_data)
        logger.info(f"After QC: {len(summary_data)} reads remaining")
    
    # Split into parts for memory-efficient processing
    logger.info(f"Splitting data into chunks of {part_size} reads")
    n_parts = (len(summary_data) + part_size - 1) // part_size
    
    all_read_classes = []
    all_nonA_residues = []
    
    # Load model once
    model_path = Path(__file__).parent.parent / 'models' / 'ninetails_classifier.h5'
    if not model_path.exists():
        logger.warning("Model file not found, using default classifier")
        model = None
    else:
        model = load_keras_model(str(model_path))
        logger.info("Classification model loaded successfully")
    
    for i in range(n_parts):
        start_idx = i * part_size
        end_idx = min((i + 1) * part_size, len(summary_data))
        part_data = summary_data.iloc[start_idx:end_idx].copy()
        
        logger.info(f"Processing chunk {i+1}/{n_parts} ({len(part_data)} reads)")
        
        # Extract signals
        signals = extract_tail_signals(part_data, pod5_dir, num_cores=num_cores)
        logger.info(f"Extracted signals for {len(signals)} reads")
        
        # Process each read
        for read_id, signal in signals.items():
            read_row = part_data[part_data['read_id'] == read_id].iloc[0]
            
            # Compute pseudomoves
            pseudomoves = compute_pseudomoves(signal)
            
            # Split signal into chunks
            chunks = split_tail_centered(signal, chunk_size=100, overlap=20)
            
            # Classify read
            if model is not None:
                result = classify_reads(chunks, pseudomoves, model)
            else:
                # Fallback classification without model
                result = {
                    'class': 'unclassified',
                    'comments': 'NOM',  # No model
                    'predictions': [],
                    'positions': []
                }
            
            # Build read class record
            read_class = {
                'readname': read_id,
                'contig': read_row.get('alignment_genome', '*'),
                'polya_length': int(read_row['poly_tail_length']),
                'qc_tag': int(read_row.get('alignment_mapq', 0)),
                'class': result['class'],
                'comments': result['comments']
            }
            all_read_classes.append(read_class)
            
            # Build non-A residue records
            if result['class'] == 'decorated':
                for pos, pred in zip(result['positions'], result['predictions']):
                    residue = {
                        'readname': read_id,
                        'contig': read_row.get('alignment_genome', '*'),
                        'prediction': pred,
                        'est_nonA_pos': int(pos),
                        'polya_length': int(read_row['poly_tail_length']),
                        'qc_tag': int(read_row.get('alignment_mapq', 0))
                    }
                    all_nonA_residues.append(residue)
    
    # Create output DataFrames
    read_classes_df = pd.DataFrame(all_read_classes)
    nonA_residues_df = pd.DataFrame(all_nonA_residues) if all_nonA_residues else pd.DataFrame()
    
    # Save results
    timestamp = datetime.now().strftime('%Y%m%d_%H%M%S')
    prefix_str = f"{prefix}_" if prefix else ""
    
    read_classes_file = save_path / f"{prefix_str}{timestamp}_read_classes.tsv"
    nonA_file = save_path / f"{prefix_str}{timestamp}_nonadenosine_residues.tsv"
    
    read_classes_df.to_csv(read_classes_file, sep='\t', index=False)
    logger.info(f"Saved read classes: {read_classes_file}")
    
    if len(nonA_residues_df) > 0:
        nonA_residues_df.to_csv(nonA_file, sep='\t', index=False)
        logger.info(f"Saved non-A residues: {nonA_file}")
    
    # Cleanup
    if cleanup:
        logger.info("Cleaning up temporary files")
        import shutil
        shutil.rmtree(temp_dir)
    
    logger.info("Pipeline completed successfully")
    logger.info(f"Total reads classified: {len(read_classes_df)}")
    logger.info(f"Total non-A residues detected: {len(nonA_residues_df)}")
    
    return {
        'read_classes': read_classes_df,
        'nonadenosine_residues': nonA_residues_df
    }
