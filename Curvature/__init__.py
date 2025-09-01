"""
Curvature Package

Discrete differential geometry operators for computing curvatures
and other geometric properties of triangular meshes.
"""

from .compute_curvatures import ComputeDiscreteCurvatures
from .compute_lengths import ComputeLengths

__all__ = [
    'ComputeDiscreteCurvatures',
    'ComputeLengths'
]
