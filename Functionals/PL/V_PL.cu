#include <iostream>
using namespace std;

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <matrix.h>
#include "mex.h"
#include "cuda.h"
#include <cuda_runtime.h>
#include <time.h>
#include <fstream>

__device__ double MyAtomicAdd(double* address, double val) { 
    unsigned long long int* address_as_ull = (unsigned long long int*)address; 
    unsigned long long int old = *address_as_ull, assumed;

    do { assumed = old; 
         old = atomicCAS(address_as_ull, assumed, __double_as_longlong(val + __longlong_as_double(assumed))); 
    } while (assumed != old);
    
    return __longlong_as_double(old);
}

__global__ void ComputeV(double *Vol, double *gradVol, double *vertices, double *faces, int nvertices, int nfaces)
{
  // Get face index
  int i = (blockIdx.x*blockDim.x) + threadIdx.x;

  // Make sure index is in range
  if (i>=nfaces) {
    return;
  }

  int IDv1 = (int)faces[i];
  int IDv2 = (int)faces[i+nfaces];
  int IDv3 = (int)faces[i+2*nfaces];
  double v1[3] = {vertices[IDv1-1],vertices[IDv1-1+nvertices],vertices[IDv1-1+2*nvertices]};
  double v2[3] = {vertices[IDv2-1],vertices[IDv2-1+nvertices],vertices[IDv2-1+2*nvertices]};
  double v3[3] = {vertices[IDv3-1],vertices[IDv3-1+nvertices],vertices[IDv3-1+2*nvertices]};

  double Voli = (v1[0]*(v2[1]*v3[2]-v3[1]*v2[2])-v1[1]*(v2[0]*v3[2]-v3[0]*v2[2])+v1[2]*(v2[0]*v3[1]-v3[0]*v2[1]))/6;

  MyAtomicAdd(Vol,Voli);
        
  double crossv2v3[3] = {v2[1]*v3[2]-v3[1]*v2[2], v2[2]*v3[0]-v2[0]*v3[2], v2[0]*v3[1]-v3[0]*v2[1]};
  double crossv3v1[3] = {v3[1]*v1[2]-v1[1]*v3[2], v3[2]*v1[0]-v3[0]*v1[2], v3[0]*v1[1]-v1[0]*v3[1]};
  double crossv1v2[3] = {v1[1]*v2[2]-v2[1]*v1[2], v1[2]*v2[0]-v1[0]*v2[2], v1[0]*v2[1]-v2[0]*v1[1]};
        
  MyAtomicAdd(&(gradVol[IDv1-1]),crossv2v3[0]/6);
  MyAtomicAdd(&(gradVol[IDv1-1+nvertices]),crossv2v3[1]/6);
  MyAtomicAdd(&(gradVol[IDv1-1+2*nvertices]),crossv2v3[2]/6);

  MyAtomicAdd(&(gradVol[IDv2-1]),crossv3v1[0]/6);
  MyAtomicAdd(&(gradVol[IDv2-1+nvertices]),crossv3v1[1]/6);
  MyAtomicAdd(&(gradVol[IDv2-1+2*nvertices]),crossv3v1[2]/6);

  MyAtomicAdd(&(gradVol[IDv3-1]),crossv1v2[0]/6);
  MyAtomicAdd(&(gradVol[IDv3-1+nvertices]),crossv1v2[1]/6);
  MyAtomicAdd(&(gradVol[IDv3-1+2*nvertices]),crossv1v2[2]/6);
  
  return;
}
void mexFunction( int nlhs, mxArray *plhs[],int nrhs, const mxArray *prhs[])
{
	double Vol;
	double *gradVol;
	double *faces;
	double *vertices;
	int nvertices, nfaces, dim;

	/**********************************************get all inputs**************************************/
	
  mxArray **mesh;	
	mesh = 	(mxArray**)mxMalloc(2*sizeof(mxArray*));
	mesh[0] = mxGetCell(prhs[0], 0);
  mesh[1] = mxGetCell(prhs[0], 1);
	vertices = mxGetPr(mesh[0]); 
	nvertices = mxGetM(mesh[0]);
  faces = mxGetPr(mesh[1]);
  nfaces = mxGetM(mesh[1]);
	dim = mxGetN(mesh[0]);

  // Allocate Memory to GPU
  double *d_vertices, *d_faces, *d_Vol, *d_gradVol;
  cudaMalloc((void **)&d_vertices,sizeof(double)*3*nvertices);
  cudaMalloc((void **)&d_faces,sizeof(double)*3*nfaces);
  cudaMalloc((void **)&d_Vol,sizeof(double));
  cudaMalloc((void **)&d_gradVol,sizeof(double)*3*nvertices);

  // Copy CPU data to GPU
  cudaMemset(d_Vol,0.0,sizeof(double));
  cudaMemset(d_gradVol,0.0,sizeof(double)*3*nvertices);
  cudaMemcpy(d_vertices,vertices,sizeof(double)*3*nvertices,cudaMemcpyHostToDevice);
  cudaMemcpy(d_faces,faces,sizeof(double)*3*nfaces,cudaMemcpyHostToDevice);

  // Make Thread Block
  dim3 dimBlock(256);
  dim3 dimGrid(nfaces/dimBlock.x + 1);

  ComputeV<<<dimGrid,dimBlock>>>(d_Vol,d_gradVol,d_vertices,d_faces,nvertices,nfaces);
  cudaDeviceSynchronize();

	plhs[1] = mxCreateDoubleMatrix(nvertices, dim, mxREAL);
  gradVol = mxGetPr(plhs[1]);

  // Copy GPU data to CPU
  cudaMemcpy(&Vol,d_Vol,sizeof(double),cudaMemcpyDeviceToHost);
  cudaMemcpy(gradVol,d_gradVol,sizeof(double)*3*nvertices,cudaMemcpyDeviceToHost);

  // Set V, dV as output
  plhs[0] = mxCreateDoubleScalar(Vol);

  // Free CUDA memory
  cudaFree(d_vertices);
  cudaFree(d_faces);
  cudaFree(d_Vol);
  cudaFree(d_gradVol);

	return;
}
