"""Classification functions for ninetails package."""

import numpy as np
from typing import Dict, List, Optional, Tuple
from pathlib import Path


def load_keras_model(model_path: str) -> object:
    """
    Load pre-trained Keras model for nucleotide classification.
    
    Parameters
    ----------
    model_path : str
        Path to saved Keras model file (.h5 or .keras)
    
    Returns
    -------
    object
        Loaded Keras model
    
    Raises
    ------
    ImportError
        If tensorflow/keras is not installed
    FileNotFoundError
        If model file doesn't exist
    """
    try:
        from tensorflow import keras
    except ImportError:
        raise ImportError(
            "TensorFlow/Keras required. Install with: pip install tensorflow"
        )
    
    model_path = Path(model_path)
    if not model_path.exists():
        raise FileNotFoundError(f"Model file not found: {model_path}")
    
    return keras.models.load_model(str(model_path))


def predict_gaf_classes(
    gaf_matrices: List[np.ndarray],
    model: object,
    batch_size: int = 32
) -> Tuple[np.ndarray, np.ndarray]:
    """
    Predict nucleotide classes from GAF matrices using trained model.
    
    Parameters
    ----------
    gaf_matrices : List[np.ndarray]
        List of GAF matrices (image_size x image_size)
    model : object
        Loaded Keras model
    batch_size : int, optional
        Batch size for prediction (default 32)
    
    Returns
    -------
    Tuple[np.ndarray, np.ndarray]
        Tuple of (predicted_classes, confidence_scores)
        - predicted_classes: array of class labels (0=A, 1=C, 2=G, 3=U)
        - confidence_scores: array of max probability for each prediction
    """
    # Stack GAF matrices into batch
    X = np.stack(gaf_matrices, axis=0)
    
    # Ensure proper shape
    if len(X.shape) == 3:
        X = X[..., np.newaxis]  # Add channel dimension
    
    # Make predictions
    predictions = model.predict(X, batch_size=batch_size, verbose=0)
    
    # Get predicted classes and confidence
    if len(predictions.shape) > 1:
        predicted_classes = np.argmax(predictions, axis=1)
        confidence = np.max(predictions, axis=1)
    else:
        predicted_classes = (predictions > 0.5).astype(int)
        confidence = predictions
    
    return predicted_classes, confidence


def classify_reads(
    signal_chunks: List[np.ndarray],
    pseudomoves: np.ndarray,
    model: object,
    class_threshold: float = 0.7
) -> Dict:
    """
    Classify reads based on signal analysis and model predictions.
    
    Parameters
    ----------
    signal_chunks : List[np.ndarray]
        List of signal chunks from the read
    pseudomoves : np.ndarray
        Detected pseudomove positions
    model : object
        Trained classification model
    class_threshold : float, optional
        Confidence threshold for classification (default 0.7)
    
    Returns
    -------
    Dict
        Classification results:
        - 'class': str ('decorated', 'blank', or 'unclassified')
        - 'comments': str (3-letter code)
        - 'predictions': list of nucleotide predictions
        - 'positions': list of estimated positions
    """
    from .feature_engineering import create_gaf
    
    if len(signal_chunks) == 0:
        return {
            'class': 'unclassified',
            'comments': 'IRL',  # Insufficient read length
            'predictions': [],
            'positions': []
        }
    
    # Create GAF matrices for each chunk
    gaf_matrices = [create_gaf(chunk) for chunk in signal_chunks]
    
    # Filter out empty GAFs
    valid_indices = [i for i, gaf in enumerate(gaf_matrices) if gaf.any()]
    
    if len(valid_indices) == 0:
        return {
            'class': 'unclassified',
            'comments': 'UNM',  # Unmapped/invalid
            'predictions': [],
            'positions': []
        }
    
    valid_gafs = [gaf_matrices[i] for i in valid_indices]
    
    # Get predictions
    pred_classes, confidences = predict_gaf_classes(valid_gafs, model)
    
    # Map numeric classes to nucleotides
    nucleotide_map = {0: 'A', 1: 'C', 2: 'G', 3: 'U'}
    predictions = [nucleotide_map.get(c, 'A') for c in pred_classes]
    
    # Determine overall classification
    non_a_mask = pred_classes != 0  # Non-adenosine predictions
    high_conf_non_a = non_a_mask & (confidences >= class_threshold)
    
    if np.any(high_conf_non_a):
        # Decorated read - has non-A residues
        positions = np.where(high_conf_non_a)[0].tolist()
        non_a_predictions = [predictions[i] for i in positions]
        
        return {
            'class': 'decorated',
            'comments': 'YAY',  # Non-A detected
            'predictions': non_a_predictions,
            'positions': positions
        }
    else:
        # Check if there were any move transitions
        if len(pseudomoves) > 0:
            return {
                'class': 'blank',
                'comments': 'MPU',  # Move present but only A predicted
                'predictions': [],
                'positions': []
            }
        else:
            return {
                'class': 'blank',
                'comments': 'MAU',  # No deviations, pure poly(A)
                'predictions': [],
                'positions': []
            }


def create_classifier_model(
    input_shape: Tuple[int, int, int] = (64, 64, 1),
    num_classes: int = 4
) -> object:
    """
    Create a CNN classifier model for GAF-based nucleotide classification.
    
    Parameters
    ----------
    input_shape : Tuple[int, int, int], optional
        Shape of input GAF matrices (default (64, 64, 1))
    num_classes : int, optional
        Number of output classes (default 4: A, C, G, U)
    
    Returns
    -------
    object
        Compiled Keras model
    """
    try:
        from tensorflow import keras
        from tensorflow.keras import layers
    except ImportError:
        raise ImportError(
            "TensorFlow/Keras required. Install with: pip install tensorflow"
        )
    
    model = keras.Sequential([
        layers.Input(shape=input_shape),
        
        # First conv block
        layers.Conv2D(32, (3, 3), activation='relu', padding='same'),
        layers.BatchNormalization(),
        layers.Conv2D(32, (3, 3), activation='relu', padding='same'),
        layers.BatchNormalization(),
        layers.MaxPooling2D((2, 2)),
        layers.Dropout(0.25),
        
        # Second conv block
        layers.Conv2D(64, (3, 3), activation='relu', padding='same'),
        layers.BatchNormalization(),
        layers.Conv2D(64, (3, 3), activation='relu', padding='same'),
        layers.BatchNormalization(),
        layers.MaxPooling2D((2, 2)),
        layers.Dropout(0.25),
        
        # Third conv block
        layers.Conv2D(128, (3, 3), activation='relu', padding='same'),
        layers.BatchNormalization(),
        layers.GlobalAveragePooling2D(),
        layers.Dense(128, activation='relu'),
        layers.BatchNormalization(),
        layers.Dropout(0.5),
        
        # Output layer
        layers.Dense(num_classes, activation='softmax')
    ])
    
    model.compile(
        optimizer=keras.optimizers.Adam(learning_rate=0.001),
        loss='categorical_crossentropy',
        metrics=['accuracy']
    )
    
    return model
