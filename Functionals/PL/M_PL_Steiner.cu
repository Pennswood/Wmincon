// Implementation of M_PL_Edge
// Usage:
//   cmesh = MakeTriTorus(30,50);
//   cmesh = Precompute_PL(cmesh);
//   [W,dW] = M_PL_Edge(cmesh);
// #include <math.h>
#include <matrix.h>
#include "mex.h"
// #include <cuda.h>
// #include <cuda_runtime.h>
// #include <cmath>
// #include <complex>
// #include <algorithm>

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
__device__ int sizeOfNL(double *NL,int j,int nvertices,int maxval);
__device__ double atan2_shift(double y, double x);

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

__global__ void ComputeM(double * M,double *gradM, double *vertices,double *NL, double *edges, int nvertices, int maxval, int nedges)
{
    // Get edge index
    int i = (blockIdx.x*blockDim.x) + threadIdx.x;
    if (i >= nedges) {
      return;
    }
    
    int v0 = (int)edges[i+nedges];
    int v1 = (int)edges[i];
    int v2 = 0, v3 = 0;
    int j=v1-1;
    
    int val = sizeOfNL(NL,j,nvertices,maxval);

    for (int k = 1; k < val-1; k++) {
      if (NL[j+nvertices*k] == v0) {
        v2 = (int) NL[j+nvertices*(k-1)];
        v3 = (int) NL[j+nvertices*(k+1)];
      }
    }

    if (NL[j] == v0) {
      v2 = (int) NL[j+nvertices*(val-1)];
      v3 = (int) NL[j+nvertices];
    }
    else if ((int) NL[j+nvertices*(val-1)] == v0) {
      v2 = (int) NL[j+nvertices*(val-2)];
      v3 = (int) NL[j];
    }

    // Account for that c is 0 index based
    v0 = v0-1; v1 = v1-1; v2 = v2-1; v3 = v3-1;
        
    double V0[3] = {vertices[v0],vertices[v0+nvertices], vertices[v0+2*nvertices]};
    double V1[3] = {vertices[v1],vertices[v1+nvertices], vertices[v1+2*nvertices]};
    double V2[3] = {vertices[v2],vertices[v2+nvertices], vertices[v2+2*nvertices]};
    double V3[3] = {vertices[v3],vertices[v3+nvertices], vertices[v3+2*nvertices]};

    double b1[3] = {V1[0]-V0[0],V1[1]-V0[1],V1[2]-V0[2]};
    double b2[3] = {V2[0]-V0[0],V2[1]-V0[1],V2[2]-V0[2]};
    double b3[3] = {V3[0]-V0[0],V3[1]-V0[1],V3[2]-V0[2]};
    double l = norm(b1);
    double b1dot = dot(b1,b1), b2b1dot = dot(b2,b1);

    // Create reference frame
    double N1[3] = {b1dot*b2[0]-b2b1dot*b1[0],
                    b1dot*b2[1]-b2b1dot*b1[1],
                    b1dot*b2[2]-b2b1dot*b1[2]};
    
    double N2[3] = {};
    cross(b1,N1,N2);

    double y = dot(b3,N2);
    double x = dot(b3,N1)*l;
    
    // Compute M
    double theta = acos(-1.0)-atan2_shift(y,x);
    double Mi = l*theta;
    MyAtomicAdd(M,Mi/2);

    // Compute dM
    double dN1dv0x[3] = {-2*b1[0]*b2[0] - b1dot -((2*V0[0]-V1[0]-V2[0])*b1[0] - b2b1dot),
                         -2*b1[0]*b2[1] - ((2*V0[0]-V1[0]-V2[0])*b1[1]),
                         -2*b1[0]*b2[2] - ((2*V0[0]-V1[0]-V2[0])*b1[2])};
    double dN1dv0y[3] = {-2*b1[1]*b2[0] - ((2*V0[1]-V1[1]-V2[1])*b1[0]),
                         -2*b1[1]*b2[1] - b1dot - ((2*V0[1]-V1[1]-V2[1])*b1[1] - b2b1dot),
                         -2*b1[1]*b2[2] - ((2*V0[1]-V1[1]-V2[1])*b1[2])};
    double dN1dv0z[3] = {-2*b1[2]*b2[0] - ((2*V0[2]-V1[2]-V2[2])*b1[0]),
                         -2*b1[2]*b2[1] - ((2*V0[2]-V1[2]-V2[2])*b1[1]),
                         -2*b1[2]*b2[2] - b1dot - ((2*V0[2]-V1[2]-V2[2])*b1[2] - b2b1dot)};
    
    double dN1dv1x[3] = {2*b1[0]*b2[0] - b2[0]*b1[0] - b2b1dot,
                         2*b1[0]*b2[1] - b2[0]*b1[1],
                         2*b1[0]*b2[2] - b2[0]*b1[2]};
    double dN1dv1y[3] = {2*b1[1]*b2[0] - b2[1]*b1[0],
                         2*b1[1]*b2[1] - b2[1]*b1[1] - b2b1dot,
                         2*b1[1]*b2[2] - b2[1]*b1[2]};
    double dN1dv1z[3] = {2*b1[2]*b2[0] - b2[2]*b1[0],
                         2*b1[2]*b2[1] - b2[2]*b1[1],
                         2*b1[2]*b2[2] - b2[2]*b1[2] - b2b1dot};
        
    double dN1dv2x[3] = {-b1[0]*b1[0] + b1dot,
                         -b1[0]*b1[1],
                         -b1[0]*b1[2]};
    double dN1dv2y[3] = {-b1[1]*b1[0],
                         -b1[1]*b1[1]+b1dot,
                         -b1[1]*b1[2]};
    double dN1dv2z[3] = {-b1[2]*b1[0],
                         -b1[2]*b1[1],
                         -b1[2]*b1[2]+b1dot};
    
    double dXdv0x = ((b3[1]*b1[2]-b3[2]*b1[1])*dN1dv0x[0]) + \
    ((b3[2]*b1[0]-b3[0]*b1[2])*dN1dv0x[1]) + \
    ((b3[0]*b1[1]-b3[1]*b1[0])*dN1dv0x[2]) + N1[1]*(b1[2]-b3[2])+N1[2]*(b3[1]-b1[1]);
    double dXdv0y = ((b3[1]*b1[2]-b3[2]*b1[1])*dN1dv0y[0]) + \
    ((b3[2]*b1[0]-b3[0]*b1[2])*dN1dv0y[1]) + \
    ((b3[0]*b1[1]-b3[1]*b1[0])*dN1dv0y[2]) + N1[0]*(b3[2]-b1[2])+N1[2]*(b1[0]-b3[0]);
    double dXdv0z = ((b3[1]*b1[2]-b3[2]*b1[1])*dN1dv0z[0]) + \
    ((b3[2]*b1[0]-b3[0]*b1[2])*dN1dv0z[1]) + \
    ((b3[0]*b1[1]-b3[1]*b1[0])*dN1dv0z[2]) + N1[0]*(b1[1]-b3[1])+N1[1]*(b3[0]-b1[0]);
        
    double dXdv1x = ((b3[1]*b1[2]-b3[2]*b1[1])*dN1dv1x[0]) + \
    ((b3[2]*b1[0]-b3[0]*b1[2])*dN1dv1x[1]) + \
    ((b3[0]*b1[1]-b3[1]*b1[0])*dN1dv1x[2]) + N1[1]*b3[2]-N1[2]*b3[1];
    double dXdv1y = ((b3[1]*b1[2]-b3[2]*b1[1])*dN1dv1y[0]) + \
    ((b3[2]*b1[0]-b3[0]*b1[2])*dN1dv1y[1]) + \
    ((b3[0]*b1[1]-b3[1]*b1[0])*dN1dv1y[2]) + N1[2]*b3[0]-N1[0]*b3[2];
    double dXdv1z = ((b3[1]*b1[2]-b3[2]*b1[1])*dN1dv1z[0]) + \
    ((b3[2]*b1[0]-b3[0]*b1[2])*dN1dv1z[1]) + \
    ((b3[0]*b1[1]-b3[1]*b1[0])*dN1dv1z[2]) + N1[0]*b3[1]-N1[1]*b3[0];
        
    double dXdv2x = (b3[1]*b1[2]-b3[2]*b1[1])*dN1dv2x[0] + \
    (b3[2]*b1[0]-b3[0]*b1[2])*dN1dv2x[1] + \
    (b3[0]*b1[1]-b3[1]*b1[0])*dN1dv2x[2];
    double dXdv2y = (b3[1]*b1[2]-b3[2]*b1[1])*dN1dv2y[0] + \
    (b3[2]*b1[0]-b3[0]*b1[2])*dN1dv2y[1] + \
    (b3[0]*b1[1]-b3[1]*b1[0])*dN1dv2y[2];
    double dXdv2z = (b3[1]*b1[2]-b3[2]*b1[1])*dN1dv2z[0] + \
    (b3[2]*b1[0]-b3[0]*b1[2])*dN1dv2z[1] + \
    (b3[0]*b1[1]-b3[1]*b1[0])*dN1dv2z[2];
        
    double dXdv3x = N1[2]*b1[1]-N1[1]*b1[2];
    double dXdv3y = N1[0]*b1[2]-N1[2]*b1[0];
    double dXdv3z = N1[1]*b1[0]-N1[0]*b1[1];

    // Norm of b1
    double nb1 = norm(b1);

    double dYdv0x = (dot(b3,dN1dv0x)-N1[0])*nb1-((dot(b3,N1)*(b1[0]))/nb1);
    double dYdv0y = (dot(b3,dN1dv0y)-N1[1])*nb1-((dot(b3,N1)*(b1[1]))/nb1);
    double dYdv0z = (dot(b3,dN1dv0z)-N1[2])*nb1-((dot(b3,N1)*(b1[2]))/nb1);
        
    double dYdv1x = dot(b3,dN1dv1x)*nb1 + (dot(b3,N1)*(b1[0]))/nb1;
    double dYdv1y = dot(b3,dN1dv1y)*nb1 + (dot(b3,N1)*(b1[1]))/nb1;
    double dYdv1z = dot(b3,dN1dv1z)*nb1 + (dot(b3,N1)*(b1[2]))/nb1;
        
    double dYdv2x = dot(b3,dN1dv2x)*nb1;
    double dYdv2y = dot(b3,dN1dv2y)*nb1;
    double dYdv2z = dot(b3,dN1dv2z)*nb1;
        
    double dYdv3x = N1[0]*nb1;
    double dYdv3y = N1[1]*nb1;
    double dYdv3z = N1[2]*nb1;
        
    double dThetadX =  x/(pow(x,2.0)+pow(y,2.0));
    double dThetadY = -y/(pow(x,2.0)+pow(y,2.0));
        
    double dMV0[3] = {l*(dThetadX*dXdv0x + dThetadY*dYdv0x) - theta*b1[0]/l,
                      l*(dThetadX*dXdv0y + dThetadY*dYdv0y) - theta*b1[1]/l,
                      l*(dThetadX*dXdv0z + dThetadY*dYdv0z) - theta*b1[2]/l};
    
    double dMV1[3] = {l*(dThetadX*dXdv1x + dThetadY*dYdv1x) + theta*b1[0]/l,
                      l*(dThetadX*dXdv1y + dThetadY*dYdv1y) + theta*b1[1]/l,
                      l*(dThetadX*dXdv1z + dThetadY*dYdv1z) + theta*b1[2]/l};
        
    double dMV2[3] = {l*(dThetadX*dXdv2x + dThetadY*dYdv2x),
                      l*(dThetadX*dXdv2y + dThetadY*dYdv2y),
                      l*(dThetadX*dXdv2z + dThetadY*dYdv2z)};
        
    double dMV3[3] = {l*(dThetadX*dXdv3x + dThetadY*dYdv3x),
                      l*(dThetadX*dXdv3y + dThetadY*dYdv3y),
                      l*(dThetadX*dXdv3z + dThetadY*dYdv3z)};

    MyAtomicAdd(&(gradM[v0]),dMV0[0]/2);
    MyAtomicAdd(&(gradM[v0+nvertices]),dMV0[1]/2);
    MyAtomicAdd(&(gradM[v0+2*nvertices]),dMV0[2]/2);

    MyAtomicAdd(&(gradM[v1]),dMV1[0]/2);
    MyAtomicAdd(&(gradM[v1+nvertices]),dMV1[1]/2);
    MyAtomicAdd(&(gradM[v1+2*nvertices]),dMV1[2]/2);

    MyAtomicAdd(&(gradM[v2]),dMV2[0]/2);
    MyAtomicAdd(&(gradM[v2+nvertices]),dMV2[1]/2);
    MyAtomicAdd(&(gradM[v2+2*nvertices]),dMV2[2]/2);

    MyAtomicAdd(&(gradM[v3]),dMV3[0]/2);
    MyAtomicAdd(&(gradM[v3+nvertices]),dMV3[1]/2);
    MyAtomicAdd(&(gradM[v3+2*nvertices]),dMV3[2]/2);
    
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


__device__ double atan2_shift(double y, double x) {
  double alpha;
  alpha = atan2(y,x);
  if (alpha < 0)
    alpha = alpha+2*acos(-1.0);
  return alpha;
}

__device__ double norm(double vector[3])
{
    double n = sqrt(pow(vector[0],2)+pow(vector[1],2)+pow(vector[2],2));
    return n;
}

void mexFunction( int nlhs, mxArray *plhs[],int nrhs, const mxArray *prhs[])
{
    double M;
    double *gradM, *vertices;
    double *edges;
    int nvertices, nedges, maxval, dim;
    
    /**********************************************get all inputs**************************************/
    
    mxArray **mesh;
    mesh = 	(mxArray**)mxMalloc(4*sizeof(mxArray*));
    mesh[0] = mxGetCell(prhs[0], 0);
    mesh[1] = mxGetCell(prhs[0], 1);
    mesh[2] = mxGetCell(prhs[0], 2);
    mesh[3] = mxGetCell(mxGetCell(prhs[0], 3),0);

    vertices = mxGetPr(mesh[0]);
    nvertices = mxGetM(mesh[0]);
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
    double *d_vertices, *d_NL, *d_edges, *d_M, *d_gradM;
    cudaMalloc((void**)&d_vertices,sizeof(double)*3*nvertices);
    cudaMalloc((void**)&d_edges,sizeof(double)*2*nedges);
    cudaMalloc((void**)&d_gradM,sizeof(double)*3*nvertices);
    cudaMalloc((void**)&d_NL,sizeof(double)*nvertices*maxval);
    cudaMalloc((void**)&d_M,sizeof(double));

    // Copy Data to GPU
    cudaMemset(d_M,0.0,sizeof(double));
    cudaMemset(d_gradM,0.0,sizeof(double)*3*nvertices);
    cudaMemcpy(d_vertices,vertices,sizeof(double)*3*nvertices,cudaMemcpyHostToDevice);
    cudaMemcpy(d_NL,h_NL,sizeof(double)*nvertices*maxval,cudaMemcpyHostToDevice);
    cudaMemcpy(d_edges,edges,sizeof(double)*2*nedges,cudaMemcpyHostToDevice);

    dim3 dimBlock(256);
    dim3 dimGrid(nedges/dimBlock.x + 1);

    ComputeM<<<dimGrid,dimBlock>>>(d_M,d_gradM,d_vertices,d_NL,d_edges,nvertices,maxval,nedges);

    cudaDeviceSynchronize();
    cudaMemcpy(&M,d_M,sizeof(double),cudaMemcpyDeviceToHost);

    plhs[0] = mxCreateDoubleScalar(-M);
    plhs[1] = mxCreateDoubleMatrix(nvertices,dim,mxREAL);
    gradM = mxGetPr(plhs[1]);
    cudaMemcpy(gradM,d_gradM,sizeof(double)*3*nvertices,cudaMemcpyDeviceToHost);

    for (int i=0; i<nvertices*3; i++) {
      gradM[i] = -1*gradM[i];
    }

    cudaFree(d_vertices);
    cudaFree(d_gradM);
    cudaFree(d_NL);
    cudaFree(d_edges);
    cudaFree(d_M);
}
