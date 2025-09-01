"""
Edge Length Computation

Functions for computing edge lengths and other geometric properties
needed for curvature calculations.
"""

import numpy as np
from typing import Dict, Tuple
from ..mesh_tools.mesh_data import Mesh
from ..mesh_tools.mesh_operations import GetEdgeLists


def ComputeLengths(mesh: Mesh) -> Tuple[Dict[Tuple[int, int], float], Tuple]:
    """
    Compute edge lengths for a mesh.
    
    Args:
        mesh: Input mesh
        
    Returns:
        Tuple of (edge_lengths_dict, edge_info)
    """
    if not mesh.is_triangular:
        raise ValueError("Length computation requires triangular mesh")
    
    vertices = mesh.vertices
    faces = mesh.faces
    num_vertices = len(vertices)
    
    # Get edge lists
    edge_list, edge_face_list = GetEdgeLists(faces, num_vertices)
    
    # Compute edge lengths
    edge_lengths = {}
    for edge in edge_list:
        v1, v2 = edge
        length = np.linalg.norm(vertices[v1] - vertices[v2])
        edge_lengths[edge] = length
    
    edge_info = (edge_list, edge_face_list)
    
    return edge_lengths, edge_info


def ComputeFaceAreas(mesh: Mesh) -> np.ndarray:
    """
    Compute face areas for a triangular mesh.
    
    Args:
        mesh: Triangular mesh
        
    Returns:
        Array of face areas
    """
    if not mesh.is_triangular:
        raise ValueError("Face area computation requires triangular mesh")
    
    vertices = mesh.vertices
    faces = mesh.faces
    face_areas = np.zeros(len(faces))
    
    for i, face in enumerate(faces):
        v1, v2, v3 = vertices[face]
        
        # Compute two edge vectors
        edge1 = v2 - v1
        edge2 = v3 - v1
        
        # Cross product gives the area (half the magnitude)
        cross_product = np.cross(edge1, edge2)
        face_areas[i] = 0.5 * np.linalg.norm(cross_product)
    
    return face_areas


def ComputeVertexAreas(mesh: Mesh) -> np.ndarray:
    """
    Compute vertex areas (Voronoi areas) for a triangular mesh.
    
    Args:
        mesh: Triangular mesh
        
    Returns:
        Array of vertex areas
    """
    if not mesh.is_triangular:
        raise ValueError("Vertex area computation requires triangular mesh")
    
    vertices = mesh.vertices
    faces = mesh.faces
    neighbors = mesh.neighbors
    
    if not neighbors:
        from ..mesh_tools.mesh_operations import FindNeighbors
        neighbors = FindNeighbors(faces, len(vertices))
    
    num_vertices = len(vertices)
    vertex_areas = np.zeros(num_vertices)
    
    # Compute face areas first
    face_areas = ComputeFaceAreas(mesh)
    
    # Distribute face areas to vertices
    for face_idx, face in enumerate(faces):
        area = face_areas[face_idx] / 3.0  # Equal distribution to each vertex
        
        for vertex_idx in face:
            vertex_areas[vertex_idx] += area
    
    return vertex_areas


def ComputeEdgeAngles(mesh: Mesh) -> Dict[Tuple[int, int], float]:
    """
    Compute angles at each edge.
    
    Args:
        mesh: Triangular mesh
        
    Returns:
        Dictionary mapping edges to angles
    """
    if not mesh.is_triangular:
        raise ValueError("Edge angle computation requires triangular mesh")
    
    vertices = mesh.vertices
    faces = mesh.faces
    
    edge_angles = {}
    
    for face in faces:
        v1, v2, v3 = face
        
        # Compute edge vectors
        edge1 = vertices[v2] - vertices[v1]
        edge2 = vertices[v3] - vertices[v1]
        edge3 = vertices[v3] - vertices[v2]
        
        # Compute edge lengths
        l1 = np.linalg.norm(edge1)
        l2 = np.linalg.norm(edge2)
        l3 = np.linalg.norm(edge3)
        
        # Compute angles using cosine law
        if l1 > 0 and l2 > 0 and l3 > 0:
            # Angle at v1 (opposite edge3)
            cos_angle1 = np.clip((l1**2 + l2**2 - l3**2) / (2 * l1 * l2), -1, 1)
            angle1 = np.arccos(cos_angle1)
            
            # Angle at v2 (opposite edge2)
            cos_angle2 = np.clip((l1**2 + l3**2 - l2**2) / (2 * l1 * l3), -1, 1)
            angle2 = np.arccos(cos_angle2)
            
            # Angle at v3 (opposite edge1)
            cos_angle3 = np.clip((l2**2 + l3**2 - l1**2) / (2 * l2 * l3), -1, 1)
            angle3 = np.arccos(cos_angle3)
            
            # Store angles for each edge
            edge_angles[(v1, v2)] = angle3
            edge_angles[(v2, v3)] = angle1
            edge_angles[(v3, v1)] = angle2
    
    return edge_angles


def ComputeDihedralAngles(mesh: Mesh) -> Dict[Tuple[int, int], float]:
    """
    Compute dihedral angles between adjacent faces.
    
    Args:
        mesh: Triangular mesh
        
    Returns:
        Dictionary mapping edges to dihedral angles
    """
    if not mesh.is_triangular:
        raise ValueError("Dihedral angle computation requires triangular mesh")
    
    vertices = mesh.vertices
    faces = mesh.faces
    num_vertices = len(vertices)
    
    # Get edge-face mapping
    edge_list, edge_face_list = GetEdgeLists(faces, num_vertices)
    
    dihedral_angles = {}
    
    for edge in edge_list:
        v1, v2 = edge
        
        # Get the two faces sharing this edge
        face1_idx = edge_face_list[v1, v2] - 1
        face2_idx = edge_face_list[v2, v1] - 1
        
        if face1_idx >= 0 and face2_idx >= 0 and face1_idx != face2_idx:
            # Get face normals
            face1 = faces[face1_idx]
            face2 = faces[face2_idx]
            
            # Find third vertex of each face
            third1 = None
            for v in face1:
                if v != v1 and v != v2:
                    third1 = v
                    break
            
            third2 = None
            for v in face2:
                if v != v1 and v != v2:
                    third2 = v
                    break
            
            if third1 is not None and third2 is not None:
                # Compute face normals
                edge1 = vertices[v2] - vertices[v1]
                edge2 = vertices[third1] - vertices[v1]
                normal1 = np.cross(edge1, edge2)
                normal1 = normal1 / np.linalg.norm(normal1)
                
                edge3 = vertices[third2] - vertices[v1]
                normal2 = np.cross(edge1, edge3)
                normal2 = normal2 / np.linalg.norm(normal2)
                
                # Compute dihedral angle
                cos_angle = np.clip(np.dot(normal1, normal2), -1, 1)
                dihedral_angle = np.arccos(cos_angle)
                
                dihedral_angles[edge] = dihedral_angle
    
    return dihedral_angles
