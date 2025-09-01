// Implementation of Bobenko discrete W and its gradient
// Usage:
//   cmesh = MakeTriTorus(30,50);
//   cmesh = Precompute_PL(cmesh);
//   [W,dW] = W_PL_Bobenko(cmesh);
#include <math.h>
#include <matrix.h>
#include "mex.h"
#include <cmath>
#include <complex>
#include <algorithm>

__device__ double MyAtomicAdd(double* address, double val) { 
    unsigned long long int* address_as_ull = (unsigned long long int*)address; 
    unsigned long long int old = *address_as_ull, assumed;

    do { assumed = old; 
         old = atomicCAS(address_as_ull, assumed, __double_as_longlong(val + __longlong_as_double(assumed))); 
    } while (assumed != old);
    
    return __longlong_as_double(old);
}

__device__ double dot(double u[3], double v[3]);
__device__ void cross(double u[3], double v[3], double (&cp)[3]);
__device__ double norm(double vector[3]);
__device__ void computedV(double v1[3], double v2[3], double v3[3], double v4[3], double (&dV)[3], double cosbeta, double beta);
__device__ int sizeOfNL(double *NL,int j,int nvertices,int maxval);

__device__ int sizeOfNL(double *NL,int j,int nvertices,int maxval) {
  int s = 0;
  for (int k=0; k<maxval; k++) {
    if (NL[j+k*nvertices] == 0) {
      break;
    }
    else {
      s++;
    }
  }
  return s;
}

__global__ void ComputeW(double *sumbeta,double *gradW, double *vertices,double *NL, double *edges, int nvertices, int maxval, int nedges)
{
    double cosbeta, beta, dotAC, dotBD, dotAB, dotCD, dotBC, dotDA;

    // Get edge index
    int i = (blockIdx.x*blockDim.x) + threadIdx.x;
    if (i >= nedges) {
      return;
    }
    
    int IDv1 = (int)edges[i];
    int IDv2 = (int)edges[i+nedges];
    int IDv3 = 0, IDv4 = 0;
    int j=IDv1-1;
    
    int val = sizeOfNL(NL,j,nvertices,maxval);

    for (int k = 1; k < val-1; k++) {
      if ((int)NL[j+nvertices*k] == IDv2) {
        IDv3 = (int) NL[j+nvertices*(k+1)];
        IDv4 = (int) NL[j+nvertices*(k-1)];
      }
    }

    if ((int)NL[j] == IDv2) {
      IDv3 = (int) NL[j+nvertices];
      IDv4 = (int) NL[j+nvertices*(val-1)];
    }
    else if ((int) NL[j+nvertices*(val-1)] == IDv2) {
      IDv3 = (int) NL[j];
      IDv4 = (int) NL[j+nvertices*(val-2)];
    }

        
    double v1[3] = {vertices[IDv1-1],vertices[IDv1-1+nvertices], vertices[IDv1-1+2*nvertices]};
    double v2[3] = {vertices[IDv2-1],vertices[IDv2-1+nvertices], vertices[IDv2-1+2*nvertices]};
    double v3[3] = {vertices[IDv3-1],vertices[IDv3-1+nvertices], vertices[IDv3-1+2*nvertices]};
    double v4[3] = {vertices[IDv4-1],vertices[IDv4-1+nvertices], vertices[IDv4-1+2*nvertices]};
    
    double a[3] = {v2[0]-v3[0], v2[1]-v3[1], v2[2]-v3[2]};
    double b[3] = {v4[0]-v2[0], v4[1]-v2[1], v4[2]-v2[2]};
    double c[3] = {v1[0]-v4[0], v1[1]-v4[1], v1[2]-v4[2]};
    double d[3] = {v3[0]-v1[0], v3[1]-v1[1], v3[2]-v1[2]};
    
    double A[3] = {a[0]/sqrt(pow(a[0],2)+pow(a[1],2)+pow(a[2],2)), a[1]/sqrt(pow(a[0],2)+pow(a[1],2)+pow(a[2],2)), a[2]/sqrt(pow(a[0],2)+pow(a[1],2)+pow(a[2],2))};
    double B[3] = {b[0]/sqrt(pow(b[0],2)+pow(b[1],2)+pow(b[2],2)), b[1]/sqrt(pow(b[0],2)+pow(b[1],2)+pow(b[2],2)), b[2]/sqrt(pow(b[0],2)+pow(b[1],2)+pow(b[2],2))};
    double C[3] = {c[0]/sqrt(pow(c[0],2)+pow(c[1],2)+pow(c[2],2)), c[1]/sqrt(pow(c[0],2)+pow(c[1],2)+pow(c[2],2)), c[2]/sqrt(pow(c[0],2)+pow(c[1],2)+pow(c[2],2))};
    double D[3] = {d[0]/sqrt(pow(d[0],2)+pow(d[1],2)+pow(d[2],2)), d[1]/sqrt(pow(d[0],2)+pow(d[1],2)+pow(d[2],2)), d[2]/sqrt(pow(d[0],2)+pow(d[1],2)+pow(d[2],2))};
    
    dotAC = dot(A,C); dotBD = dot(B,D); dotAB = dot(A,B);
    dotCD = dot(C,D); dotBC = dot(B,C); dotDA = dot(D,A);
    double n1[3] = {}, n2[3] = {};
    cross(d,a,n1); cross(b,c,n2);
        
    cosbeta = dotAC * dotBD - dotAB * dotCD - dotBC * dotDA;
    if (cosbeta < -1.0) cosbeta = -1.0;
    if (cosbeta > 1.0) cosbeta = 1.0;
    beta = acos(cosbeta);
    MyAtomicAdd(sumbeta,beta);
        
    double dV1[3] = {},dV2[3] = {},dV3[3] = {}, dV4[3] = {};
    computedV(v1,v2,v3,v4,dV3,cosbeta,beta);
    computedV(v2,v1,v4,v3,dV4,cosbeta,beta);
    computedV(v4,v3,v1,v2,dV1,cosbeta,beta);
    computedV(v3,v4,v2,v1,dV2,cosbeta,beta);
        
    MyAtomicAdd(&(gradW[IDv1-1]),dV1[0]);
    MyAtomicAdd(&(gradW[IDv1-1+nvertices]),dV1[1]);
    MyAtomicAdd(&(gradW[IDv1-1+2*nvertices]),dV1[2]);

    MyAtomicAdd(&(gradW[IDv2-1]),dV2[0]);
    MyAtomicAdd(&(gradW[IDv2-1+nvertices]),dV2[1]);
    MyAtomicAdd(&(gradW[IDv2-1+2*nvertices]),dV2[2]);

    MyAtomicAdd(&(gradW[IDv3-1]),dV3[0]);
    MyAtomicAdd(&(gradW[IDv3-1+nvertices]),dV3[1]);
    MyAtomicAdd(&(gradW[IDv3-1+2*nvertices]),dV3[2]);

    MyAtomicAdd(&(gradW[IDv4-1]),dV4[0]);
    MyAtomicAdd(&(gradW[IDv4-1+nvertices]),dV4[1]);
    MyAtomicAdd(&(gradW[IDv4-1+2*nvertices]),dV4[2]);
    
    return;
}

__device__ double dot(double u[3], double v[3])
{
    double d = u[0]*v[0]+u[1]*v[1]+u[2]*v[2];
    return d;
}

__device__ void cross(double u[3], double v[3], double (&cp)[3])
{
    cp[0] = u[1]*v[2]-v[1]*u[2];
    cp[1] = u[2]*v[0]-u[0]*v[2];
    cp[2] = u[0]*v[1]-v[0]*u[1];
    return;
}

__device__ double norm(double vector[3])
{
    double n = sqrt(pow(vector[0],2)+pow(vector[1],2)+pow(vector[2],2));
    return n;
}

__device__ void computedV(double v1[3], double v2[3], double v3[3], double v4[3], double (&dV)[3], double cosbeta, double beta)
{
    double norm23, norm42, norm14, norm31, dotAC, dotBD, dotAB, dotCD, dotBC;
    norm23 = sqrt(pow((v2[0]-v3[0]),2)+pow((v2[1]-v3[1]),2)+pow((v2[2]-v3[2]),2));
    norm42 = sqrt(pow((v4[0]-v2[0]),2)+pow((v4[1]-v2[1]),2)+pow((v4[2]-v2[2]),2));
    norm14 = sqrt(pow((v1[0]-v4[0]),2)+pow((v1[1]-v4[1]),2)+pow((v1[2]-v4[2]),2));
    norm31 = sqrt(pow((v3[0]-v1[0]),2)+pow((v3[1]-v1[1]),2)+pow((v3[2]-v1[2]),2));
    double A[3] = {(v2[0]-v3[0])/norm23, (v2[1]-v3[1])/norm23, (v2[2]-v3[2])/norm23};
    double B[3] = {(v4[0]-v2[0])/norm42, (v4[1]-v2[1])/norm42, (v4[2]-v2[2])/norm42};
    double C[3] = {(v1[0]-v4[0])/norm14, (v1[1]-v4[1])/norm14, (v1[2]-v4[2])/norm14};
    double D[3] = {(v3[0]-v1[0])/norm31, (v3[1]-v1[1])/norm31, (v3[2]-v1[2])/norm31};
    dotAC = dot(A,C); dotBD = dot(B,D); dotAB = dot(A,B);
    dotCD = dot(C,D); dotBC = dot(B,C);
    dV[0] = ((cosbeta/norm23-dotBC/norm31)*A[0]+(dotAC/norm31+dotCD/norm23)*B[0]-(dotBD/norm23+dotAB/norm31)*C[0]-(cosbeta/norm31-dotBC/norm23)*D[0])/(-sin(beta));
    dV[1] = ((cosbeta/norm23-dotBC/norm31)*A[1]+(dotAC/norm31+dotCD/norm23)*B[1]-(dotBD/norm23+dotAB/norm31)*C[1]-(cosbeta/norm31-dotBC/norm23)*D[1])/(-sin(beta));
    dV[2] = ((cosbeta/norm23-dotBC/norm31)*A[2]+(dotAC/norm31+dotCD/norm23)*B[2]-(dotBD/norm23+dotAB/norm31)*C[2]-(cosbeta/norm31-dotBC/norm23)*D[2])/(-sin(beta));
    return;
}
void mexFunction( int nlhs, mxArray *plhs[],int nrhs, const mxArray *prhs[])
{
    double sumbeta;
    double *gradW, *vertices;
    double *edges;
    int nvertices, nfaces, nedges, maxval, dim;
    
    /**********************************************get all inputs**************************************/
    
    mxArray **mesh;
    mesh = 	(mxArray**)mxMalloc(4*sizeof(mxArray*));
    mesh[0] = mxGetCell(prhs[0], 0);
    mesh[1] = mxGetCell(prhs[0], 1);
    mesh[2] = mxGetCell(prhs[0], 2);
    mesh[3] = mxGetCell(mxGetCell(prhs[0], 3),0);

    vertices = mxGetPr(mesh[0]);
    nvertices = mxGetM(mesh[0]);
    nfaces = mxGetM(mesh[1]);
    maxval = mxGetN(mesh[2]);
    edges = mxGetPr(mesh[3]);
    nedges = mxGetM(mesh[3]);
    dim = mxGetN(mesh[0]);
    
    // Create Padded NL

    // First find the max valance
    mxArray ** NL = (mxArray **) mxGetData(mxGetCell(prhs[0],2));
    maxval = 0;
    for (int i=0; i < nvertices; i++) {
      int val = mxGetN(NL[i]);
      if (val > maxval)
        maxval = val;
    }

    // Create Padded NL List
    mxArray * NL_P = mxCreateDoubleMatrix(nvertices,maxval,mxREAL);
    double * NL_PT = (double *) mxCalloc(nvertices*maxval,sizeof(double));
    for (int i=0; i < nvertices; i++) {
      int val = mxGetN(NL[i]);
      double * NL_v = mxGetPr(NL[i]);
      for (int j=0;j<val;j++) {
        NL_PT[i+j*nvertices] = NL_v[j];
      }
    }
    
    mxSetPr(NL_P,NL_PT);
    double * h_NL = mxGetPr(NL_P);

    // Allocate Memory to GPU
    double *d_vertices, *d_NL, *d_edges, *d_sumbeta, *d_gradW;
    cudaMalloc((void**)&d_vertices,sizeof(double)*3*nvertices);
    cudaMalloc((void**)&d_edges,sizeof(double)*2*nedges);
    cudaMalloc((void**)&d_gradW,sizeof(double)*3*nvertices);
    cudaMalloc((void**)&d_NL,sizeof(double)*nvertices*maxval);
    cudaMalloc((void**)&d_sumbeta,sizeof(double));

    // Copy Data to GPU
    cudaMemset(d_sumbeta,0.0,sizeof(double));
    cudaMemset(d_gradW,0.0,sizeof(double)*3*nvertices);
    cudaMemcpy(d_vertices,vertices,sizeof(double)*3*nvertices,cudaMemcpyHostToDevice);
    cudaMemcpy(d_NL,h_NL,sizeof(double)*nvertices*maxval,cudaMemcpyHostToDevice);
    cudaMemcpy(d_edges,edges,sizeof(double)*2*nedges,cudaMemcpyHostToDevice);

    dim3 dimBlock(256);
    dim3 dimGrid(nedges/dimBlock.x + 1);

    ComputeW<<<dimGrid,dimBlock>>>(d_sumbeta,d_gradW,d_vertices,d_NL,d_edges,nvertices,maxval,nedges);

    cudaDeviceSynchronize();
    cudaMemcpy(&sumbeta,d_sumbeta,sizeof(double),cudaMemcpyDeviceToHost);

    int euler = nvertices - nedges + nfaces;
    double W = sumbeta - acos(-1) * nvertices + 2 * acos(-1) * euler;
    plhs[0] = mxCreateDoubleScalar(W);
    plhs[1] = mxCreateDoubleMatrix(nvertices,dim,mxREAL);
    gradW = mxGetPr(plhs[1]);
    cudaMemcpy(gradW,d_gradW,sizeof(double)*3*nvertices,cudaMemcpyDeviceToHost);

    cudaFree(d_vertices);
    cudaFree(d_gradW);
    cudaFree(d_NL);
    cudaFree(d_edges);
    cudaFree(d_sumbeta);
    
    return;
}
