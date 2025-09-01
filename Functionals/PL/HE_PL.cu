#include <iostream>
using namespace std;

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <matrix.h>
#include "mex.h"
#include "cuda.h"
#include <fstream>
// #define _USE_MATH_DEFINES
#include <cmath>
#include <complex>
#include <algorithm>
#include <vector>

__device__ double MyAtomicAdd(double* address, double val) { 
    unsigned long long int* address_as_ull = (unsigned long long int*)address; 
    unsigned long long int old = *address_as_ull, assumed;

    do { assumed = old; 
         old = atomicCAS(address_as_ull, assumed, __double_as_longlong(val + __longlong_as_double(assumed))); 
    } while (assumed != old);
    
    return __longlong_as_double(old);
}

__global__ void ComputeE(double *E, double *gradE, double *vertices, double *edges,double *cs, int nvertices, int nedges)
{
    // Get edges index
    int i = (blockIdx.x*blockDim.x) + threadIdx.x;
    if (i >= nedges) {
      return;
    }
    
    int IDv1 = (int)edges[i];
    int IDv2 = (int)edges[i+nedges];
        
    double v1[3] = {vertices[IDv1-1],vertices[IDv1-1+nvertices], vertices[IDv1-1+2*nvertices]};
    double v2[3] = {vertices[IDv2-1],vertices[IDv2-1+nvertices], vertices[IDv2-1+2*nvertices]};
    double edge[3] = {v1[0]-v2[0],v1[1]-v2[1], v1[2]-v2[2]};

    double edgeLength = sqrt(pow(edge[0],2)+pow(edge[1],2)+pow(edge[2],2));
    double Ei = pow(edgeLength,2)*cs[i];
    MyAtomicAdd(E,Ei);
        
    MyAtomicAdd(&(gradE[IDv1-1]),2*cs[i]*edge[0]);
    MyAtomicAdd(&(gradE[IDv1-1+nvertices]),2*cs[i]*edge[1]);
    MyAtomicAdd(&(gradE[IDv1-1+2*nvertices]),2*cs[i]*edge[2]);
    
    MyAtomicAdd(&(gradE[IDv2-1]),-2*cs[i]*edge[0]);
    MyAtomicAdd(&(gradE[IDv2-1+nvertices]),-2*cs[i]*edge[1]);
    MyAtomicAdd(&(gradE[IDv2-1+2*nvertices]),-2*cs[i]*edge[2]);
        
    return;
}

void mexFunction( int nlhs, mxArray *plhs[],int nrhs, const mxArray *prhs[])
{
    double E;
    double *gradE, *vertices, *edges, *cs;
    int nvertices, nedges, dim;
    
    /**********************************************get all inputs**************************************/
    mxArray **mesh;
    mesh = 	(mxArray**)mxMalloc(3*sizeof(mxArray*));
    mesh[0] = mxGetCell(prhs[0], 0);
    mesh[1] = mxGetCell(mxGetCell(prhs[0], 3),0);
    mesh[2] = mxGetCell(prhs[0],4);

    vertices = mxGetPr(mesh[0]);
    nvertices = mxGetM(mesh[0]);
    edges = mxGetPr(mesh[1]);
    nedges = mxGetM(mesh[1]);
    dim = mxGetN(mesh[0]);

    // Check if conformal structure is given
    int n = mxGetN(prhs[0]);
    if (n==4) {
      cs = (double *) mxMalloc(sizeof(double)*nedges);
      for (int i = 0; i < nedges; i++) {
        cs[i] = 1/sqrt(3);
      }
    } else {
      cs = mxGetPr(mesh[2]);
    }

    // Allocate Memory to GPU
    double *d_vertices, *d_edges, *d_E, *d_gradE, *d_cs;
    cudaMalloc((void**)&d_vertices,sizeof(double)*3*nvertices);
    cudaMalloc((void**)&d_edges,sizeof(double)*2*nedges);
    cudaMalloc((void**)&d_E,sizeof(double));
    cudaMalloc((void**)&d_gradE,sizeof(double)*3*nvertices);
    cudaMalloc((void**)&d_cs,sizeof(double)*nedges);

    // Copy Data to GPU
    cudaMemcpy(d_vertices,vertices,sizeof(double)*3*nvertices,cudaMemcpyHostToDevice);
    cudaMemcpy(d_edges,edges,sizeof(double)*2*nedges,cudaMemcpyHostToDevice);
    cudaMemcpy(d_cs,cs,sizeof(double)*nedges,cudaMemcpyHostToDevice);
    cudaMemset(d_E,0.0,sizeof(double));
    cudaMemset(d_gradE,0.0,sizeof(double)*3*nvertices);

    dim3 dimBlock(256);
    dim3 dimGrid(nedges/dimBlock.x + 1);

    ComputeE<<<dimGrid,dimBlock>>>(d_E,d_gradE,d_vertices,d_edges,d_cs,nvertices,nedges);
    cudaDeviceSynchronize();

    // Copy E back from GPU
    cudaMemcpy(&E,d_E,sizeof(double),cudaMemcpyDeviceToHost);
    plhs[0] = mxCreateDoubleScalar(E);

    // Copy gradE from GPU
    plhs[1] = mxCreateDoubleMatrix(nvertices,dim,mxREAL);
    gradE = mxGetPr(plhs[1]);
    cudaMemcpy(gradE,d_gradE,sizeof(double)*3*nvertices,cudaMemcpyDeviceToHost);

    // Free Memory
    cudaFree(d_vertices);
    cudaFree(d_gradE);
    cudaFree(d_edges);
    cudaFree(d_E);
    cudaFree(d_cs);

    if (n==4) {
      mxFree(cs);
    }

    return;
}
