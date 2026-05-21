# ninetails-python

**A Python package for finding non-adenosine residues in poly(A) tails of Oxford Nanopore sequencing reads**

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](https://opensource.org/licenses/MIT)
[![Python 3.8+](https://img.shields.io/badge/python-3.8+-blue.svg)](https://www.python.org/downloads/)
[![Maintenance](https://img.shields.io/badge/maintained-yes-blue.svg)](https://github.com/LRB-IIMCB/ninetails)

## Overview

**ninetails-python** is a high-performance Python reimplementation of the R package [ninetails](https://github.com/LRB-IIMCB/ninetails). It detects and characterizes non-adenosine nucleotides (C, G, U) embedded within poly(A) tails of Oxford Nanopore direct RNA sequencing (DRS) reads using advanced signal processing and machine learning.

### Key Features

- 🚀 **Optimized Performance**: Native Python implementation with NumPy vectorization and parallel processing
- 📊 **Multiple Pipeline Support**: Dorado DRS, Dorado cDNA, and legacy Guppy workflows
- 🧠 **Machine Learning Integration**: CNN-based classification using TensorFlow/Keras
- 🔍 **Signal Analysis**: Advanced pseudomove computation and Gramian Angular Field (GAF) transformation
- 📈 **Comprehensive Output**: Read classification and modification-level residue detection
- 💾 **Memory Efficient**: Smart data partitioning and streaming for large datasets

### Classification System

Reads are classified into three categories:

| Class | Description |
|-------|-------------|
| `decorated` | Non-adenosine residue detected in poly(A) tail |
| `blank` | Pure poly(A) signal, no modifications detected |
| `unclassified` | Insufficient data for reliable classification |

## Installation

### Requirements

- Python 3.8 or higher
- POD5 file format support
- Dorado basecaller ≥ 1.0.0 (for recommended pipeline)

### Install from Source

```bash
git clone https://github.com/LRB-IIMCB/ninetails.git
cd ninetails/ninetails_py
pip install -e .
```

### Dependencies

Install required packages:

```bash
pip install numpy pandas pod5 tensorflow scikit-learn matplotlib seaborn
pip install tqdm multiprocess pyarrow
```

Or use the requirements file:

```bash
pip install -r requirements.txt
```

## Quick Start

### Dorado DRS Pipeline (Recommended)

```python
from ninetails import check_tails_dorado_DRS

# Run complete analysis
results = check_tails_dorado_DRS(
    dorado_summary="path/to/dorado_alignment_summary.txt",
    pod5_dir="path/to/pod5_directory/",
    num_cores=8,
    qc=True,
    save_dir="./output/",
    prefix="experiment1",
    part_size=40000,
    cleanup=False
)

# Access results
read_classes = results['read_classes']
nonA_residues = results['nonadenosine_residues']

print(f"Analyzed {len(read_classes)} reads")
print(f"Found {len(nonA_residues)} non-adenosine residues")
```

### Dorado cDNA Pipeline

```python
from ninetails import check_tails_dorado_cDNA

results = check_tails_dorado_cDNA(
    bam_file="path/to/aligned_cdna.bam",
    dorado_summary="path/to/dorado_summary.txt",
    pod5_dir="path/to/pod5_directory/",
    num_cores=8,
    qc=True,
    save_dir="./output/",
    prefix="cdna_experiment",
    part_size=40000
)
```

### Legacy Guppy Pipeline

```python
from ninetails import check_tails_guppy

results = check_tails_guppy(
    polya_data="path/to/nanopolish_output.tsv",
    sequencing_summary="path/to/sequencing_summary.txt",
    workspace="path/to/basecalled_fast5/",
    num_cores=8,
    basecall_group='Basecall_1D_000',
    pass_only=True,
    save_dir='./output/'
)
```

## API Reference

### Main Functions

#### `check_tails_dorado_DRS()`

Complete analysis pipeline for direct RNA sequencing data.

**Parameters:**
- `dorado_summary` (str | pd.DataFrame): Path to Dorado summary file or DataFrame
- `pod5_dir` (str): Directory containing POD5 files
- `num_cores` (int): Number of CPU cores for parallel processing
- `qc` (bool): Apply quality control filtering (default: True)
- `save_dir` (str): Output directory path
- `prefix` (str): Optional prefix for output files
- `part_size` (int): Reads per processing chunk (default: 40000)
- `cleanup` (bool): Remove intermediate files (default: False)

**Returns:** Dict with 'read_classes' and 'nonadenosine_residues' DataFrames

#### `check_tails_dorado_cDNA()`

Analysis pipeline for cDNA sequencing data with automatic orientation detection.

**Additional Parameters:**
- `bam_file` (str): BAM file with aligned cDNA reads

**Returns:** Same as DRS pipeline, with additional 'tail_type' column (polyA/polyT)

#### `check_tails_guppy()`

Legacy pipeline for Guppy ≤ 6.0.0 with fast5 format.

### Utility Functions

```python
from ninetails import (
    # Signal processing
    extract_tail_signals,
    compute_pseudomoves,
    winsorize_signal,
    
    # Feature engineering
    create_gaf,
    split_tail_centered,
    
    # Classification
    predict_gaf_classes,
    load_keras_model,
    
    # Visualization
    plot_gaf,
    plot_squiggle_pod5,
    plot_tail_distribution,
    
    # Post-processing
    merge_nonA_tables,
    summarize_nonA,
    count_residues
)
```

## Output Format

### read_classes Table

Complete accounting of all analyzed reads.

| Column | Description |
|--------|-------------|
| `readname` | Unique read identifier |
| `contig` | Reference sequence/transcript |
| `polya_length` | Estimated poly(A) tail length (nt) |
| `qc_tag` | Mapping quality score |
| `class` | Classification: decorated/blank/unclassified |
| `comments` | 3-letter technical code |
| `tail_type` | polyA/polyT (cDNA pipeline only) |

**Classification Codes:**

| Code | Class | Explanation |
|------|-------|-------------|
| YAY | decorated | Non-adenosine residue detected |
| MAU | blank | No signal deviation; pure poly(A) |
| MPU | blank | Signal deviation but predicted as A-only |
| IRL | unclassified | Poly(A) tail too short (<10 nt) |
| UNM | unclassified | Read unmapped |
| BAC | unclassified | Invalid poly(A) coordinates |

### nonadenosine_residues Table

Modification-level detail for decorated reads.

| Column | Description |
|--------|-------------|
| `readname` | Unique read identifier |
| `contig` | Reference sequence |
| `prediction` | Predicted nucleotide (C/G/U) |
| `est_nonA_pos` | Position from 3' end of tail |
| `polya_length` | Total poly(A) tail length |
| `qc_tag` | Mapping quality |
| `tail_type` | polyA/polyT (cDNA only) |

## Performance Optimization

### Memory Management

Adjust `part_size` based on available RAM:

```python
# For limited memory (<16GB)
results = check_tails_dorado_DRS(..., part_size=20000)

# For systems with ample memory (>64GB)
results = check_tails_dorado_DRS(..., part_size=100000)
```

### Parallel Processing

Scale core count based on dataset size:

```python
import multiprocessing

# Optimal: leave 1-2 cores for system
num_cores = multiprocessing.cpu_count() - 1

results = check_tails_dorado_DRS(..., num_cores=num_cores)
```

### Benchmarking

Typical performance on standard hardware (8-core CPU, 32GB RAM):

| Dataset Size | Processing Time | Memory Usage |
|--------------|----------------|--------------|
| 100K reads | ~15 minutes | 8 GB |
| 500K reads | ~60 minutes | 16 GB |
| 1M reads | ~2 hours | 24 GB |

## Advanced Usage

### Custom Quality Control

```python
from ninetails import filter_dorado_summary, preprocess_inputs

# Load and filter summary
summary = pd.read_csv("dorado_summary.txt", sep="\t")
filtered = filter_dorado_summary(summary, min_tail_length=15, min_mapq=20)

# Custom preprocessing
processed = preprocess_inputs(filtered, custom_filters={...})
```

### Model Training

```python
from ninetails import prepare_trainingset, load_keras_model

# Prepare training data
training_data = prepare_trainingset(
    known_modified_reads,
    known_unmodified_reads,
    pod5_dir
)

# Load or train model
model = load_keras_model("path/to/model.h5")
# Or train new model
# model = train_custom_model(training_data)
```

### Signal Visualization

```python
from ninetails import plot_squiggle_pod5, plot_gaf, plot_multiple_gaf

# Plot raw signal squiggle
plot_squiggle_pod5(
    read_id="read_12345",
    pod5_file="sample.pod5",
    poly_tail_start=5000,
    poly_tail_end=7500,
    save_path="squiggle.png"
)

# Plot Gramian Angular Field
plot_gaf(gaf_matrix, prediction="G", save_path="gaf.png")
```

## Troubleshooting

### Common Issues

**POD5 file not found:**
```python
# Ensure pod5_dir contains the exact filenames from summary
import os
print(os.listdir(pod5_dir))
```

**Memory overflow:**
```python
# Reduce part_size and/or num_cores
results = check_tails_dorado_DRS(..., part_size=10000, num_cores=4)
```

**Slow processing:**
```python
# Increase core count if memory allows
results = check_tails_dorado_DRS(..., num_cores=16)
```

### Getting Help

- 📚 [Documentation](https://LRB-IIMCB.github.io/ninetails/)
- 🐛 [Issue Tracker](https://github.com/LRB-IIMCB/ninetails/issues)
- 💬 [Discussions](https://github.com/LRB-IIMCB/ninetails/discussions)

## Citation

If you use ninetails-python in your research, please cite:

> Gumińska, N., Matylla-Kulińska, K., Krawczyk, P.S. et al. Direct profiling of non-adenosines in poly(A) tails of endogenous and therapeutic mRNAs with Ninetails. *Nat Commun* **16**, 2664 (2025). https://doi.org/10.1038/s41467-025-57787-6

## License

MIT License - see [LICENSE](../LICENSE) for details.

## Contributing

Contributions are welcome! Please read our [contributing guidelines](CONTRIBUTING.md) before submitting pull requests.

## Maintainers

- Natalia Gumińska <nguminska@iimcb.gov.pl>
- Laboratory of RNA Biology, International Institute of Molecular and Cell Biology, Warsaw

## Acknowledgments

This Python implementation is based on the original R package [ninetails](https://github.com/LRB-IIMCB/ninetails) developed by the Laboratory of RNA Biology at IIMCB.

---

**Note:** ninetails-python is under active development. Some features from the R package may still be in progress. Check the [issue tracker](https://github.com/LRB-IIMCB/ninetails/issues) for current status.
