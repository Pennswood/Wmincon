#include <iostream>
using namespace std;

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <matrix.h>
#include "mex.h"
#include "cuda.h"
#include <cuda_runtime.h>

__device__ double MyAtomicAdd(double* address, double val) { 
    unsigned long long int* address_as_ull = (unsigned long long int*)address; 
    unsigned long long int old = *address_as_ull, assumed;

    do { assumed = old; 
         old = atomicCAS(address_as_ull, assumed, __double_as_longlong(val + __longlong_as_double(assumed))); 
    } while (assumed != old);
    
    return __longlong_as_double(old);
}

__global__ void ComputeA(double *A, double *gradA, double *vertices, double *faces, int nvertices, int nfaces)
{
    // Get face number
    int i = (blockIdx.x*blockDim.x) + threadIdx.x;
    
    // Make sure within range
    if (i>=nfaces) 
      return;

    // Get the vertcies that make the face
    int IDv1 = (int)faces[i];
    int IDv2 = (int)faces[i+nfaces];
    int IDv3 = (int)faces[i+2*nfaces];
    double v1[3] = {vertices[IDv1-1],vertices[IDv1-1+nvertices], vertices[IDv1-1+2*nvertices]};
    double v2[3] = {vertices[IDv2-1],vertices[IDv2-1+nvertices], vertices[IDv2-1+2*nvertices]};
    double v3[3] = {vertices[IDv3-1],vertices[IDv3-1+nvertices], vertices[IDv3-1+2*nvertices]};
    double u[3] = {v2[0]-v1[0], v2[1]-v1[1], v2[2]-v1[2]};
    double v[3] = {v3[0]-v1[0], v3[1]-v1[1], v3[2]-v1[2]};
    double crossuv[3] = {u[1]*v[2]-v[1]*u[2], u[2]*v[0]-u[0]*v[2], u[0]*v[1]-v[0]*u[1]};

    double Ai = sqrt(pow(crossuv[0],2)+pow(crossuv[1],2)+pow(crossuv[2],2))/2;

    MyAtomicAdd(A,Ai);
        
    double e3[3] = {v2[0]-v1[0], v2[1]-v1[1], v2[2]-v1[2]};
    double e2[3] = {v1[0]-v3[0], v1[1]-v3[1], v1[2]-v3[2]};
    double e1[3] = {v3[0]-v2[0], v3[1]-v2[1], v3[2]-v2[2]};
    double crosse2e3[3] = {e2[1]*e3[2]-e3[1]*e2[2], e2[2]*e3[0]-e2[0]*e3[2], e2[0]*e3[1]-e3[0]*e2[1]};
    double norm_crosse2e3 = sqrt(pow(crosse2e3[0],2)+pow(crosse2e3[1],2)+pow(crosse2e3[2],2));
    double n[3] = {crosse2e3[0]/norm_crosse2e3, crosse2e3[1]/norm_crosse2e3, crosse2e3[2]/norm_crosse2e3};
    double crossne1[3] = {n[1]*e1[2]-e1[1]*n[2], n[2]*e1[0]-n[0]*e1[2], n[0]*e1[1]-e1[0]*n[1]};
    double crossne2[3] = {n[1]*e2[2]-e2[1]*n[2], n[2]*e2[0]-n[0]*e2[2], n[0]*e2[1]-e2[0]*n[1]};
    double crossne3[3] = {n[1]*e3[2]-e3[1]*n[2], n[2]*e3[0]-n[0]*e3[2], n[0]*e3[1]-e3[0]*n[1]};

    MyAtomicAdd(&(gradA[IDv1-1]),crossne1[0]/2);
    MyAtomicAdd(&(gradA[IDv1-1+nvertices]),crossne1[1]/2);
    MyAtomicAdd(&(gradA[IDv1-1+2*nvertices]),crossne1[2]/2);
    
    MyAtomicAdd(&(gradA[IDv2-1]),crossne2[0]/2);
    MyAtomicAdd(&(gradA[IDv2-1+nvertices]),crossne2[1]/2);
    MyAtomicAdd(&(gradA[IDv2-1+2*nvertices]),crossne2[2]/2);
    
    MyAtomicAdd(&(gradA[IDv3-1]),crossne3[0]/2);
    MyAtomicAdd(&(gradA[IDv3-1+nvertices]),crossne3[1]/2);
    MyAtomicAdd(&(gradA[IDv3-1+2*nvertices]),crossne3[2]/2);
    
    return;
}

void mexFunction( int nlhs, mxArray *plhs[],int nrhs, const mxArray *prhs[])
{
	double A;
	double *gradA;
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
  double * d_vertices, * d_faces, * d_A, * d_gradA;
  cudaMalloc((void **)&d_vertices,sizeof(double)*3*nvertices);
  cudaMalloc((void **)&d_faces,sizeof(double)*3*nfaces);
  cudaMalloc((void **)&d_A,sizeof(double));
  cudaMalloc((void **)&d_gradA,sizeof(double)*3*nvertices);

  // Copy CPU data to GPU
  cudaMemset(d_A,0.0,sizeof(double));
  cudaMemset(d_gradA,0.0,sizeof(double)*3*nvertices);
  cudaMemcpy(d_vertices,vertices,sizeof(double)*3*nvertices,cudaMemcpyHostToDevice);
  cudaMemcpy(d_faces,faces,sizeof(double)*3*nfaces,cudaMemcpyHostToDevice);

  dim3 dimBlock(256);
  dim3 dimGrid(nfaces/dimBlock.x + 1);
  
  ComputeA<<<dimGrid,dimBlock>>>(d_A,d_gradA,d_vertices,d_faces,nvertices,nfaces);
  cudaDeviceSynchronize();
  cudaGetLastError();

  // get pointer to the gradient 
	plhs[1] = mxCreateDoubleMatrix(nvertices, dim, mxREAL);
	gradA = mxGetPr(plhs[1]);

  // Copy GPU data to CPU
  cudaMemcpy(&A,d_A,sizeof(double),cudaMemcpyDeviceToHost);
  cudaMemcpy(gradA,d_gradA,sizeof(double)*3*nvertices,cudaMemcpyDeviceToHost);
	
  // set A,dA as output
  plhs[0] = mxCreateDoubleScalar(A);

  // Free CUDA Memory
  cudaFree(d_A);
  cudaFree(d_gradA);
  cudaFree(d_vertices);
  cudaFree(d_faces);

  return;
}
