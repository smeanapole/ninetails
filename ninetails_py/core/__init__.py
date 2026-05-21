"""Core module initialization."""

from .signal_processing import (
    winsorize_signal,
    interpolate_signal,
    extract_tail_signals,
    compute_pseudomoves,
    normalize_signal,
)
from .feature_engineering import (
    create_gaf,
    split_tail_centered,
    create_tail_chunks,
)
from .classification import (
    load_keras_model,
    predict_gaf_classes,
    classify_reads,
)

__all__ = [
    'winsorize_signal',
    'interpolate_signal',
    'extract_tail_signals',
    'compute_pseudomoves',
    'normalize_signal',
    'create_gaf',
    'split_tail_centered',
    'create_tail_chunks',
    'load_keras_model',
    'predict_gaf_classes',
    'classify_reads',
]
