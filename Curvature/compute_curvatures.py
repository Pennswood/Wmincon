"""
Discrete Curvature Computation

Implementation of discrete differential geometry operators for computing
mean and Gaussian curvatures of triangular meshes.

This module is part of the SubdivisionLab Python port.
Original MATLAB code: https://www.math.drexel.edu/~tyu/Software/Wmincon

Reference:
    Discrete Differential-Geometry Operators for Triangulated 2-Manifolds, by
    Mark Meyer, Mathieu Desbrun, Peter Schröder and Alan H. Barr, VisMath 2002
"""

import numpy as np
from typing import Tuple
from ..mesh_tools.mesh_data import Mesh
from ..mesh_tools.mesh_operations import FindBoundaryVertices
from .compute_lengths import ComputeLengths


def ComputeDiscreteCurvatures(mesh: Mesh) -> np.ndarray:
    """
    Compute discrete curvatures of the vertices of a triangle mesh.
    
    Args:
        mesh: Triangular mesh
        
    Returns:
        Discrete mean and Gaussian curvatures of each vertex (N x 2 array)
        
    Reference:
        Discrete Differential-Geometry Operators for Triangulated 2-Manifolds, by
        Mark Meyer, Mathieu Desbrun, Peter Schröder and Alan H. Barr, VisMath 2002
    """
    if not mesh.is_triangular:
        raise ValueError("Curvature computation requires triangular mesh")
    
    # Compute edge lengths and get edge information
    edge_lengths, edge_info = ComputeLengths(mesh)
    edge_list = edge_info[0]
    
    vertices = mesh.vertices
    faces = mesh.faces
    neighbors = mesh.neighbors
    
    if not neighbors:
        neighbors = FindNeighbors(faces, len(vertices))
        mesh.neighbors = neighbors
    
    num_vertices = len(vertices)
    num_faces = len(faces)
    
    # Find boundary vertices
    boundary_vertices = FindBoundaryVertices(mesh)
    
    # Initialize curvature arrays
    curvatures = np.zeros((num_vertices, 3))  # [Amixed, vector_norms, sum_thetas]
    vect = np.zeros((num_vertices, 3))
    
    # Loop through faces to compute curvatures
    for face_idx in range(num_faces):
        v1, v2, v3 = faces[face_idx]
        
        # Get edge lengths
        l1 = edge_lengths.get((min(v1, v2), max(v1, v2)), 0.0)
        l2 = edge_lengths.get((min(v2, v3), max(v2, v3)), 0.0)
        l3 = edge_lengths.get((min(v1, v3), max(v1, v3)), 0.0)
        
        # Compute angles using cosine law
        if l1 > 0 and l2 > 0 and l3 > 0:
            theta1 = np.arccos(np.clip((-l2**2 + l3**2 + l1**2) / (2 * l3 * l1), -1, 1))
            theta2 = np.arccos(np.clip((-l3**2 + l2**2 + l1**2) / (2 * l1 * l2), -1, 1))
            theta3 = np.arccos(np.clip((-l1**2 + l2**2 + l3**2) / (2 * l3 * l2), -1, 1))
        else:
            continue
        
        # Compute mixed area for each vertex
        curvatures[v1, 0] += compute_mixed_area(theta1, theta2, theta3, l1, l2, l3)
        curvatures[v2, 0] += compute_mixed_area(theta2, theta3, theta1, l2, l3, l1)
        curvatures[v3, 0] += compute_mixed_area(theta3, theta1, theta2, l3, l1, l2)
        
        # Compute cotangent weighted vectors
        V1, V2, V3 = vertices[v1], vertices[v2], vertices[v3]
        
        if theta2 > 0 and theta3 > 0:
            vect[v1] += (1.0 / np.tan(theta2)) * (V1 - V3) + (1.0 / np.tan(theta3)) * (V1 - V2)
        if theta1 > 0 and theta3 > 0:
            vect[v2] += (1.0 / np.tan(theta1)) * (V2 - V3) + (1.0 / np.tan(theta3)) * (V2 - V1)
        if theta1 > 0 and theta2 > 0:
            vect[v3] += (1.0 / np.tan(theta1)) * (V3 - V2) + (1.0 / np.tan(theta2)) * (V3 - V1)
        
        # Accumulate angles
        curvatures[v1, 2] += theta1
        curvatures[v2, 2] += theta2
        curvatures[v3, 2] += theta3
    
    # Compute mean curvatures (H)
    curvatures[:, 1] = np.linalg.norm(vect, axis=1)
    curvatures[:, 1] = curvatures[:, 1] / (curvatures[:, 0] * 4.0)
    
    # Compute Gaussian curvatures (K)
    curvatures[:, 2] = (2 * np.pi - curvatures[:, 2]) / curvatures[:, 0]
    
    # Extract mean and Gaussian curvatures
    result = np.column_stack([curvatures[:, 1], curvatures[:, 2]])  # [H, K]
    
    # Fix curvatures at boundary vertices
    for vertex_idx in boundary_vertices:
        if len(neighbors[vertex_idx]) == 2:
            # Corner vertex
            print(f"Warning: Encountered corner vertex {vertex_idx}")
            result[vertex_idx] = [0, 0]
        else:
            # Regular boundary vertex
            neighbor_list = neighbors[vertex_idx]
            interior_neighbors = [n for n in neighbor_list if n not in boundary_vertices]
            
            if interior_neighbors:
                # Average of interior neighbors
                result[vertex_idx] = np.mean(result[interior_neighbors], axis=0)
            else:
                result[vertex_idx] = [0, 0]
    
    return result


def compute_mixed_area(theta1: float, theta2: float, theta3: float, 
                      l1: float, l2: float, l3: float) -> float:
    """
    Compute the mixed area for curvature computation.
    
    Args:
        theta1: Angle at vertex 1
        theta2: Angle at vertex 2  
        theta3: Angle at vertex 3
        l1: Length of edge opposite theta1
        l2: Length of edge opposite theta2
        l3: Length of edge opposite theta3
        
    Returns:
        Mixed area value
    """
    # If the triangle is non-obtuse, compute Voronoi region
    if theta1 <= np.pi/2 and theta2 <= np.pi/2 and theta3 <= np.pi/2:
        area = (l1**2 * (1.0 / np.tan(theta3)) + l3**2 * (1.0 / np.tan(theta2))) / 8.0
    else:
        # Use Heron's formula for obtuse triangles
        a, b, c = l1, l2, l3
        s = (a + b + c) / 2.0
        area = np.sqrt(s * (s - a) * (s - b) * (s - c)) / 2.0
    
    return area


def ComputePrincipalCurvatures(mesh: Mesh) -> Tuple[np.ndarray, np.ndarray]:
    """
    Compute principal curvatures from mean and Gaussian curvatures.
    
    Args:
        mesh: Triangular mesh
        
    Returns:
        Tuple of (k1, k2) principal curvatures
    """
    curvatures = ComputeDiscreteCurvatures(mesh)
    H = curvatures[:, 0]  # Mean curvature
    K = curvatures[:, 1]  # Gaussian curvature
    
    # Principal curvatures: k1, k2 = H ± sqrt(H² - K)
    discriminant = H**2 - K
    discriminant = np.maximum(discriminant, 0)  # Ensure non-negative
    
    k1 = H + np.sqrt(discriminant)
    k2 = H - np.sqrt(discriminant)
    
    return k1, k2


def ComputeShapeIndex(mesh: Mesh) -> np.ndarray:
    """
    Compute shape index from principal curvatures.
    
    Args:
        mesh: Triangular mesh
        
    Returns:
        Shape index values
    """
    k1, k2 = ComputePrincipalCurvatures(mesh)
    
    # Shape index: S = (2/π) * arctan((k1 + k2)/(k1 - k2))
    # Handle division by zero
    denominator = k1 - k2
    valid_indices = np.abs(denominator) > 1e-10
    
    shape_index = np.zeros_like(k1)
    shape_index[valid_indices] = (2.0 / np.pi) * np.arctan(
        (k1[valid_indices] + k2[valid_indices]) / denominator[valid_indices]
    )
    
    return shape_index


def ComputeCurvedness(mesh: Mesh) -> np.ndarray:
    """
    Compute curvedness from principal curvatures.
    
    Args:
        mesh: Triangular mesh
        
    Returns:
        Curvedness values
    """
    k1, k2 = ComputePrincipalCurvatures(mesh)
    
    # Curvedness: C = sqrt((k1² + k2²)/2)
    curvedness = np.sqrt((k1**2 + k2**2) / 2.0)
    
    return curvedness
