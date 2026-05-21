"""
ninetails - Python package for finding non-adenosine residues in poly(A) tails

A high-performance Python reimplementation of the R package ninetails for detecting
and characterizing non-adenosine nucleotides (C, G, U) in poly(A) tails of Oxford
Nanopore direct RNA sequencing reads.
"""

__version__ = "1.0.0"
__author__ = "Natalia Gumińska"
__email__ = "nguminska@iimcb.gov.pl"
__license__ = "MIT"

from .core.signal_processing import (
    winsorize_signal,
    extract_tail_signals,
    compute_pseudomoves,
    interpolate_signal,
)
from .core.feature_engineering import (
    create_gaf,
    split_tail_centered,
    create_tail_chunks,
)
from .core.classification import (
    predict_gaf_classes,
    load_keras_model,
    classify_reads,
)
from .pipelines.dorado_drs import check_tails_dorado_DRS
from .pipelines.dorado_cdna import check_tails_dorado_cDNA
from .pipelines.guppy import check_tails_guppy
from .utils.preprocessing import (
    filter_dorado_summary,
    preprocess_inputs,
    process_dorado_summary,
)
from .utils.postprocessing import (
    merge_nonA_tables,
    summarize_nonA,
    count_residues,
    create_outputs,
)
from .visualization.plotting import (
    plot_gaf,
    plot_squiggle_pod5,
    plot_tail_distribution,
    plot_class_counts,
)

__all__ = [
    # Main pipelines
    "check_tails_dorado_DRS",
    "check_tails_dorado_cDNA",
    "check_tails_guppy",
    
    # Signal processing
    "winsorize_signal",
    "extract_tail_signals",
    "compute_pseudomoves",
    "interpolate_signal",
    
    # Feature engineering
    "create_gaf",
    "split_tail_centered",
    "create_tail_chunks",
    
    # Classification
    "predict_gaf_classes",
    "load_keras_model",
    "classify_reads",
    
    # Preprocessing
    "filter_dorado_summary",
    "preprocess_inputs",
    "process_dorado_summary",
    
    # Post-processing
    "merge_nonA_tables",
    "summarize_nonA",
    "count_residues",
    "create_outputs",
    
    # Visualization
    "plot_gaf",
    "plot_squiggle_pod5",
    "plot_tail_distribution",
    "plot_class_counts",
]
