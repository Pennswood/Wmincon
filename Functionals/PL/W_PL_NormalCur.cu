// Usage: CUDA Version without using c++ vector
//   cmesh = MakeTriTorus(30,50);
//   cmesh = Precompute_PL(cmesh);
//   [W,dW] = W_PL_NormalCur(cmesh);

#include <iostream>
using namespace std;

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <matrix.h>
#include "mex.h"
#include "cuda.h"
#include <cuda_runtime.h>
// #define _USE_MATH_DEFINES
#include <cmath>
#include <complex>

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
__device__ double TriArea(double T[3][3]);
__device__ double AreaStar(double * V,double * NL,int j,const int nvertices,const int maxval);
__device__ void DTriArea(double T[3][3], int i, double (&DA)[3]);
__device__ void grad_i_AreaStar(double * V,double * NL,double (&gradAS)[3],int i,int j,int nvertices,int maxval);
__device__ void D2TriArea(double T[3][3], int j, double (&H)[3][3]);
__device__ void diff_i_grad_AreaStar(double*V,double*NL,double (&DgradAS)[3][3], int i,int j,int nvertices,int maxval);
__device__ void grad_Volume(double*V,double*NL,double (&gV)[3], int j,int nvertices,int maxval);
__device__ void diff_i_grad_Volume(double *V, double *NL, double (&H)[3][3], int k, int i, int nvertices, int maxval);
__device__ int sizeOfNL(double*NL,int j,int nvertices, int maxval);

__device__ int sizeOfNL(double*NL,int j,int nvertices, int maxval) {
  int s = 0;
  for (int k = 0;k<maxval;k++) {
    if (NL[j+k*nvertices] == 0) {
      break;
    }
    else {
      s++;
    }
  }
  return s;
}

__global__ void ComputeW(double * W,double * gradW,double *vertices, double *NL, int nvertices, const int maxval) {

   // Get vertex index
   int i = (blockIdx.x*blockDim.x) + threadIdx.x;
   if (i>=nvertices) {
     return;
   }

   double AS, a_v, Wi;

   // Copmute the Area of Star
   AS = AreaStar(vertices,NL,i,nvertices,maxval);
   a_v = AS/3;

   // Compute Derivative of Area of Star
   double gA[3] = {};
   grad_i_AreaStar(vertices,NL,gA,0,i,nvertices,maxval);

   // Compute the grad volume
   double gV[3] = {};
   grad_Volume(vertices,NL,gV,i,nvertices,maxval);

   // Compute Discrete Mean Curvature
   double h_v = (-1.5)*dot(gA,gA)/dot(gV,gA);

   // Compute W
   Wi = pow(h_v,2)*a_v;
   MyAtomicAdd(W,Wi);

   // Compute dW
   double dW_v[3] = {};
   double Dv_gradAS[3][3] = {};
   diff_i_grad_AreaStar(vertices,NL,Dv_gradAS,0,i,nvertices,maxval);

   double T1[3] = {};
   double T2[3] = {};
   
   T1[0] = AS*2*dot(gA,gA)*2*(Dv_gradAS[0][0]*gA[0]+Dv_gradAS[1][0]*gA[1]+Dv_gradAS[2][0]*gA[2]) + pow(dot(gA,gA),2.0)*gA[0];
   T1[1] = AS*2*dot(gA,gA)*2*(Dv_gradAS[0][1]*gA[0]+Dv_gradAS[1][1]*gA[1]+Dv_gradAS[2][1]*gA[2]) + pow(dot(gA,gA),2.0)*gA[1];
   T1[2] = AS*2*dot(gA,gA)*2*(Dv_gradAS[0][2]*gA[0]+Dv_gradAS[1][2]*gA[1]+Dv_gradAS[2][2]*gA[2]) + pow(dot(gA,gA),2.0)*gA[2];
      
   T2[0] = 2*dot(gV,gA)*(Dv_gradAS[0][0]*gV[0]+Dv_gradAS[1][0]*gV[1]+Dv_gradAS[2][0]*gV[2]);
   T2[1] = 2*dot(gV,gA)*(Dv_gradAS[0][1]*gV[0]+Dv_gradAS[1][1]*gV[1]+Dv_gradAS[2][1]*gV[2]);
   T2[2] = 2*dot(gV,gA)*(Dv_gradAS[0][2]*gV[0]+Dv_gradAS[1][2]*gV[1]+Dv_gradAS[2][2]*gV[2]);
        
   dW_v[0] = (.75)/pow(dot(gV,gA),4.0)* (pow(dot(gV,gA),2.0)*T1[0] - pow(dot(gA,gA),2.0)*AS*T2[0]); 
   dW_v[1] = (.75)/pow(dot(gV,gA),4.0)* (pow(dot(gV,gA),2.0)*T1[1] - pow(dot(gA,gA),2.0)*AS*T2[1]); 
   dW_v[2] = (.75)/pow(dot(gV,gA),4.0)* (pow(dot(gV,gA),2.0)*T1[2] - pow(dot(gA,gA),2.0)*AS*T2[2]); 
   
   MyAtomicAdd(&(gradW[i]),dW_v[0]);
   MyAtomicAdd(&(gradW[i+nvertices]),dW_v[1]);
   MyAtomicAdd(&(gradW[i+2*nvertices]),dW_v[2]);

   // Neighbor vertices
   int val = sizeOfNL(NL,i,nvertices,maxval);
   for (int k = 1;k < val+1;k++) {
     double dW_i[3] = {}, di_AS[3] = {};
     double Di_gradAS[3][3] = {}; double Di_gradV[3][3] = {};
     grad_i_AreaStar(vertices,NL,di_AS,k,i,nvertices,maxval);
     diff_i_grad_AreaStar(vertices,NL,Di_gradAS,k,i,nvertices,maxval);
     diff_i_grad_Volume(vertices,NL,Di_gradV,k,i,nvertices,maxval);
            
     T1[0] = AS*2*dot(gA,gA)*2*(Di_gradAS[0][0]*gA[0]+Di_gradAS[1][0]*gA[1]+Di_gradAS[2][0]*gA[2]) + pow(dot(gA,gA),2.0)*di_AS[0];
     T1[1] = AS*2*dot(gA,gA)*2*(Di_gradAS[0][1]*gA[0]+Di_gradAS[1][1]*gA[1]+Di_gradAS[2][1]*gA[2]) + pow(dot(gA,gA),2.0)*di_AS[1];
     T1[2] = AS*2*dot(gA,gA)*2*(Di_gradAS[0][2]*gA[0]+Di_gradAS[1][2]*gA[1]+Di_gradAS[2][2]*gA[2]) + pow(dot(gA,gA),2.0)*di_AS[2];
          
     T2[0] = 2*dot(gV,gA)*(Di_gradAS[0][0]*gV[0] + 
         Di_gradAS[1][0]*gV[1] + Di_gradAS[2][0]*gV[2] + 
         Di_gradV[0][0]*gA[0] + Di_gradV[0][1]*gA[1] + 
         Di_gradV[0][2]*gA[2]);
     T2[1] = 2*dot(gV,gA)*(Di_gradAS[0][1]*gV[0] +
         Di_gradAS[1][1]*gV[1] + Di_gradAS[2][1]*gV[2] +
         Di_gradV[1][0]*gA[0] + Di_gradV[1][1]*gA[1] +
         Di_gradV[1][2]*gA[2]);
     T2[2] = 2*dot(gV,gA)*(Di_gradAS[0][2]*gV[0] +
         Di_gradAS[1][2]*gV[1] + Di_gradAS[2][2]*gV[2] +
         Di_gradV[2][0]*gA[0] + Di_gradV[2][1]*gA[1] +
         Di_gradV[2][2]*gA[2]);
    
     dW_i[0] = (.75)/pow(dot(gV,gA),4.0)* (pow(dot(gV,gA),2.0)*T1[0] - pow(dot(gA,gA),2.0)*AS*T2[0]); 
     dW_i[1] = (.75)/pow(dot(gV,gA),4.0)* (pow(dot(gV,gA),2.0)*T1[1] - pow(dot(gA,gA),2.0)*AS*T2[1]); 
     dW_i[2] = (.75)/pow(dot(gV,gA),4.0)* (pow(dot(gV,gA),2.0)*T1[2] - pow(dot(gA,gA),2.0)*AS*T2[2]); 

     int p = NL[i+(k-1)*nvertices]-1;
     MyAtomicAdd(&(gradW[p]),dW_i[0]);
     MyAtomicAdd(&(gradW[p+nvertices]),dW_i[1]);
     MyAtomicAdd(&(gradW[p+2*nvertices]),dW_i[2]);
   }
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

__device__ double TriArea(double T[3][3])
{
    double u[3] = {T[0][2]-T[0][0],T[1][2]-T[1][0],T[2][2]-T[2][0]};
    double v[3] = {T[0][1]-T[0][0],T[1][1]-T[1][0],T[2][1]-T[2][0]};
    double cp_uv[3] = {};
    cross(u,v,cp_uv);
    double n = norm(cp_uv);
    double A = n/2;
    return A;
}

__device__ double AreaStar(double * V,double * NL,int j,const int nvertices,const int maxval)
{
  double AS = 0;
  double V0[3] = {V[j],V[j+nvertices],V[j+nvertices*2]};
  for (int i = 0;i<maxval;i++) {
    // Index for vertex P
    int p = (int)NL[j+i*nvertices]-1;
    double P[3] = {V[p],V[p+nvertices],V[p+2*nvertices]};
    double Q[3] = {};
    if (i+1 == maxval || NL[j+(i+1)*nvertices] == 0) {
      int q = (int)NL[j]-1;
      Q[0] = V[q];
      Q[1] = V[q+nvertices];
      Q[2] = V[q+2*nvertices];
      i = maxval;
    }
    else {
      int q = (int)NL[j+(i+1)*nvertices]-1;
      Q[0] = V[q];
      Q[1] = V[q+nvertices];
      Q[2] = V[q+2*nvertices];
    }
    double triangle[3][3] = {V0[0],P[0],Q[0],V0[1],P[1],Q[1],V0[2],P[2],Q[2]};
    double triA = TriArea(triangle);
    AS = AS + triA;
  }
  return AS;
}

__device__ void DTriArea(double T[3][3], int i, double (&DA)[3])
{
    double e1[3] = {T[0][2]-T[0][1],T[1][2]-T[1][1],T[2][2]-T[2][1]};
    double e2[3] = {T[0][0]-T[0][2],T[1][0]-T[1][2],T[2][0]-T[2][2]};
    double e3[3] = {T[0][1]-T[0][0],T[1][1]-T[1][0],T[2][1]-T[2][0]};
    double cp_e2e3[3] = {};
    cross(e2, e3, cp_e2e3);
    double n = norm(cp_e2e3);
    double normal[3] = {cp_e2e3[0]/n, cp_e2e3[1]/n, cp_e2e3[2]/n};
    if (i == 1)
    {
        double cp_normale1[3] = {};
        cross(normal, e1, cp_normale1);
        DA[0] = cp_normale1[0]/2;
        DA[1] = cp_normale1[1]/2;
        DA[2] = cp_normale1[2]/2;
    }
    else if (i == 2)
    {
        double cp_normale2[3] = {};
        cross(normal, e2, cp_normale2);
        DA[0] = cp_normale2[0]/2;
        DA[1] = cp_normale2[1]/2;
        DA[2] = cp_normale2[2]/2;
    }
    else if (i == 3)
    {
        double cp_normale3[3] = {};
        cross(normal, e3, cp_normale3);
        DA[0] = cp_normale3[0]/2;
        DA[1] = cp_normale3[1]/2;
        DA[2] = cp_normale3[2]/2;
    }
    return;
}

__device__ void diff_i_grad_Volume(double *V, double *NL, double (&H)[3][3], int k, int i, int nvertices, int maxval) {
  int val = sizeOfNL(NL,i,nvertices,maxval);
  if (k==0) {
  } else {
    double Vnext[3] = {};
    double Vprev[3] = {};
    int p; int q;

    if (k == val) {
      p = (int) NL[i]-1;
    } else {
      p = (int) NL[i+k*nvertices]-1;
    }
    if (k>1) {
      q = (int) NL[i+(k-2)*nvertices]-1;
    } else {
      q = (int) NL[i+(val-1)*nvertices]-1;
    }
    Vnext[0] = V[p]; Vnext[1] = V[p+nvertices]; Vnext[2] = V[p+2*nvertices];
    Vprev[0] = V[q]; Vprev[1] = V[q+nvertices]; Vprev[2] = V[q+2*nvertices];
    
    H[0][0] = 0; H[0][1] = Vprev[2]-Vnext[2]; H[0][2] = Vnext[1]-Vprev[1];
    H[1][0] = Vnext[2]-Vprev[2]; H[1][1] = 0; H[1][2] = Vprev[0]-Vnext[0];
    H[2][0] = Vprev[1]-Vnext[1]; H[2][1] = Vnext[0]-Vprev[0]; H[2][2] = 0;

    H[0][0] = H[0][0]/2; H[0][1] = H[0][1]/2; H[0][2] = H[0][2]/2;
    H[1][0] = H[1][0]/2; H[1][1] = H[1][1]/2; H[1][2] = H[1][2]/2;
    H[2][0] = H[2][0]/2; H[2][1] = H[2][1]/2; H[2][2] = H[2][2]/2;
  }
}

__device__ void grad_Volume(double*V,double*NL,double (&gV)[3], int j,int nvertices,int maxval)
{
  for (int k=0;k < maxval;k++) {
    int p = (int) NL[j+k*nvertices]-1;
    double P[3] = {V[p],V[p+nvertices],V[p+2*nvertices]};
    double Q[3] = {};
    if (k+1 == maxval || NL[j+(k+1)*nvertices] == 0) {
      int q = (int)NL[j]-1;
      Q[0] = V[q]; Q[1] = V[q+nvertices]; Q[2] = V[q+2*nvertices];
      k = maxval;
    } else {
      int q = (int)NL[j+(k+1)*nvertices]-1;
      Q[0] = V[q]; Q[1] = V[q+nvertices]; Q[2] = V[q+2*nvertices];
    }
    gV[0] = gV[0] + (P[1]*Q[2]-P[2]*Q[1]);
    gV[1] = gV[1] + (P[2]*Q[0]-P[0]*Q[2]);
    gV[2] = gV[2] + (P[0]*Q[1]-P[1]*Q[0]);
  }
  gV[0] = gV[0]/2; gV[1] = gV[1]/2; gV[2] = gV[2]/2;
}

__device__ void grad_i_AreaStar(double * V,double * NL,double (&gradAS)[3],int i,int j,int nvertices,int maxval)
{
  int val = sizeOfNL(NL,j,nvertices,maxval);
  double V0[3] = {V[j],V[j+nvertices],V[j+2*nvertices]};
  if (i == 0)
  {
    for (int k=0;k < maxval;k++)
    {
      int p = (int)NL[j+k*nvertices]-1;
      double P[3] = {V[p], V[p+nvertices], V[p+2*nvertices]};
      double Q[3] = {};
      if (k+1 == maxval || NL[j+(k+1)*nvertices] == 0)
      {
        int q = (int)NL[j]-1;
        Q[0] = V[q];
        Q[1] = V[q+nvertices];
        Q[2] = V[q+2*nvertices];
        k = maxval;
      }
      else
      {
        int q = (int)NL[j+(k+1)*nvertices]-1;
        Q[0] = V[q];
        Q[1] = V[q+nvertices];
        Q[2] = V[q+2*nvertices];
      }
      double triangle[3][3] = {V0[0],P[0],Q[0],V0[1],P[1],Q[1],V0[2],P[2],Q[2]};
      double DA[3] = {};
      DTriArea(triangle, 1, DA);
      gradAS[0] = gradAS[0] + DA[0];
      gradAS[1] = gradAS[1] + DA[1];
      gradAS[2] = gradAS[2] + DA[2];
    }
  }
  else
  {
    // Index for vertex p
    int p = (int)NL[j+(i-1)*nvertices]-1;
    double P[3] = {V[p],V[p+nvertices],V[p+2*nvertices]};
    double Q[3] = {}, S[3] = {};
    if (i < val)
    {
      int q = (int)NL[j+i*nvertices]-1;
      Q[0] = V[q];
      Q[1] = V[q+nvertices];
      Q[2] = V[q+2*nvertices];
    }
    else
    {
      int q = (int)NL[j] - 1;
      Q[0] = V[q];
      Q[1] = V[q+nvertices];
      Q[2] = V[q+2*nvertices];
    }
    if (i > 1)
    {
      int s = (int)NL[j+(i-2)*nvertices]-1;
      S[0] = V[s];
      S[1] = V[s+nvertices];
      S[2] = V[s+2*nvertices];
    }
    else
    {
      int s = (int)NL[j+(val-1)*nvertices]-1;
      S[0] = V[s];
      S[1] = V[s+nvertices];;
      S[2] = V[s+2*nvertices];
    }
    double triangleVPQ[3][3] = {V0[0],P[0],Q[0],V0[1],P[1],Q[1],V0[2],P[2],Q[2]};
    double triangleVSP[3][3] = {V0[0],S[0],P[0],V0[1],S[1],P[1],V0[2],S[2],P[2]};
    double DA_VPQ[3] = {}, DA_VSP[3] = {};
    DTriArea(triangleVPQ, 2, DA_VPQ);
    DTriArea(triangleVSP, 3, DA_VSP);
    gradAS[0] = DA_VPQ[0] + DA_VSP[0];
    gradAS[1] = DA_VPQ[1] + DA_VSP[1];
    gradAS[2] = DA_VPQ[2] + DA_VSP[2];
  }

  return;
}

__device__ void D2TriArea(double T[3][3], int j, double (&H)[3][3])
{
    double e1[3] = {T[0][2]-T[0][1],T[1][2]-T[1][1],T[2][2]-T[2][1]};
    double e2[3] = {T[0][0]-T[0][2],T[1][0]-T[1][2],T[2][0]-T[2][2]};
    double e3[3] = {T[0][1]-T[0][0],T[1][1]-T[1][0],T[2][1]-T[2][0]};
    double cp_e2e3[3] = {};
    cross(e2, e3, cp_e2e3);
    if (j == 1)
    {
        double dot_e1 = dot(e1,e1);
        double dot_cp = dot(cp_e2e3,cp_e2e3);
        double coef = dot_e1/(2*pow(dot_cp, 1.5));
        H[0][0] = cp_e2e3[0]*cp_e2e3[0]*coef;
        H[0][1] = cp_e2e3[0]*cp_e2e3[1]*coef;
        H[0][2] = cp_e2e3[0]*cp_e2e3[2]*coef;
        H[1][0] = cp_e2e3[0]*cp_e2e3[1]*coef;
        H[1][1] = cp_e2e3[1]*cp_e2e3[1]*coef;
        H[1][2] = cp_e2e3[1]*cp_e2e3[2]*coef;
        H[2][0] = cp_e2e3[0]*cp_e2e3[2]*coef;
        H[2][1] = cp_e2e3[1]*cp_e2e3[2]*coef;
        H[2][2] = cp_e2e3[2]*cp_e2e3[2]*coef;
    }
    else if (j == 2)
    {
        double d[3][3] = {};
        d[0][0] = -(T[1][0]-T[1][2])*(T[1][1]-T[1][2])-(T[2][0]-T[2][2])*(T[2][1]-T[2][2]);
        d[0][1] = (T[0][0]-T[0][1])*(T[1][0]-T[1][2])-(T[0][0]-T[0][2])*(T[1][0]-T[1][1])+(T[0][0]-T[0][2])*(T[1][1]-T[1][2]);
        d[0][2] = (T[0][0]-T[0][1])*(T[2][0]-T[2][2])-(T[0][0]-T[0][2])*(T[2][0]-T[2][1])+(T[0][0]-T[0][2])*(T[2][1]-T[2][2]);
        d[1][0] = (T[0][0]-T[0][2])*(T[1][0]-T[1][1])-(T[0][0]-T[0][1])*(T[1][0]-T[1][2])+(T[0][1]-T[0][2])*(T[1][0]-T[1][2]);
        d[1][1] = -(T[0][0]-T[0][2])*(T[0][1]-T[0][2])-(T[2][0]-T[2][2])*(T[2][1]-T[2][2]);
        d[1][2] = (T[1][0]-T[1][1])*(T[2][0]-T[2][2])-(T[1][0]-T[1][2])*(T[2][0]-T[2][1])+(T[1][0]-T[1][2])*(T[2][1]-T[2][2]);
        d[2][0] = (T[0][0]-T[0][2])*(T[2][0]-T[2][1])-(T[0][0]-T[0][1])*(T[2][0]-T[2][2])+(T[0][1]-T[0][2])*(T[2][0]-T[2][2]);
        d[2][1] = (T[1][0]-T[1][2])*(T[2][0]-T[2][1])-(T[1][0]-T[1][1])*(T[2][0]-T[2][2])+(T[1][1]-T[1][2])*(T[2][0]-T[2][2]);
        d[2][2] = -(T[0][0]-T[0][2])*(T[0][1]-T[0][2])-(T[1][0]-T[1][2])*(T[1][1]-T[1][2]);
        double A = TriArea(T);
        double bottom = 4*pow(A,2);
        double cp_cpe1[3] = {}, DA[3] = {};
        cross(cp_e2e3, e1, cp_cpe1);
        DTriArea(T, 2, DA);
        H[0][0] = (d[0][0]*A - cp_cpe1[0]*DA[0])/bottom;
        H[0][1] = (d[0][1]*A - cp_cpe1[0]*DA[1])/bottom;
        H[0][2] = (d[0][2]*A - cp_cpe1[0]*DA[2])/bottom;
        H[1][0] = (d[1][0]*A - cp_cpe1[1]*DA[0])/bottom;
        H[1][1] = (d[1][1]*A - cp_cpe1[1]*DA[1])/bottom;
        H[1][2] = (d[1][2]*A - cp_cpe1[1]*DA[2])/bottom;
        H[2][0] = (d[2][0]*A - cp_cpe1[2]*DA[0])/bottom;
        H[2][1] = (d[2][1]*A - cp_cpe1[2]*DA[1])/bottom;
        H[2][2] = (d[2][2]*A - cp_cpe1[2]*DA[2])/bottom;
    }
    else if (j == 3)
    {
        double d[3][3] = {};
        d[0][0] = (T[1][0]-T[1][1])*(T[1][1]-T[1][2])+(T[2][0]-T[2][1])*(T[2][1]-T[2][2]);
        d[0][1] = (T[0][0]-T[0][2])*(T[1][0]-T[1][1])-(T[0][0]-T[0][1])*(T[1][0]-T[1][2])-(T[0][0]-T[0][1])*(T[1][1]-T[1][2]);
        d[0][2] = (T[0][0]-T[0][2])*(T[2][0]-T[2][1])-(T[0][0]-T[0][1])*(T[2][0]-T[2][2])-(T[0][0]-T[0][1])*(T[2][1]-T[2][2]);
        d[1][0] = (T[0][0]-T[0][1])*(T[1][0]-T[1][2])-(T[0][0]-T[0][2])*(T[1][0]-T[1][1])-(T[0][1]-T[0][2])*(T[1][0]-T[1][1]);
        d[1][1] = (T[0][0]-T[0][1])*(T[0][1]-T[0][2])+(T[2][0]-T[2][1])*(T[2][1]-T[2][2]);
        d[1][2] = (T[1][0]-T[1][2])*(T[2][0]-T[2][1])-(T[1][0]-T[1][1])*(T[2][0]-T[2][2])-(T[1][0]-T[1][1])*(T[2][1]-T[2][2]);
        d[2][0] = (T[0][0]-T[0][1])*(T[2][0]-T[2][2])-(T[0][0]-T[0][2])*(T[2][0]-T[2][1])-(T[0][1]-T[0][2])*(T[2][0]-T[2][1]);
        d[2][1] = (T[1][0]-T[1][1])*(T[2][0]-T[2][2])-(T[1][0]-T[1][2])*(T[2][0]-T[2][1])-(T[1][1]-T[1][2])*(T[2][0]-T[2][1]);
        d[2][2] = (T[0][0]-T[0][1])*(T[0][1]-T[0][2])+(T[1][0]-T[1][1])*(T[1][1]-T[1][2]);
        double A = TriArea(T);
        double bottom = 4*pow(A,2);
        double cp_cpe1[3] = {}, DA[3] = {};
        cross(cp_e2e3, e1, cp_cpe1);
        DTriArea(T, 3, DA);
        H[0][0] = (d[0][0]*A - cp_cpe1[0]*DA[0])/bottom;
        H[0][1] = (d[0][1]*A - cp_cpe1[0]*DA[1])/bottom;
        H[0][2] = (d[0][2]*A - cp_cpe1[0]*DA[2])/bottom;
        H[1][0] = (d[1][0]*A - cp_cpe1[1]*DA[0])/bottom;
        H[1][1] = (d[1][1]*A - cp_cpe1[1]*DA[1])/bottom;
        H[1][2] = (d[1][2]*A - cp_cpe1[1]*DA[2])/bottom;
        H[2][0] = (d[2][0]*A - cp_cpe1[2]*DA[0])/bottom;
        H[2][1] = (d[2][1]*A - cp_cpe1[2]*DA[1])/bottom;
        H[2][2] = (d[2][2]*A - cp_cpe1[2]*DA[2])/bottom;
    }
    return;
}

__device__ void diff_i_grad_AreaStar(double*V,double*NL,double (&DgradAS)[3][3],int i,int j,int nvertices,int maxval)
{
  double V0[3] = {V[j],V[j+nvertices],V[j+2*nvertices]};
  int val = sizeOfNL(NL,j,nvertices,maxval);
  if (i == 0)
  {
    for (int k=0;k<maxval;k++)
    {
      int p = (int)NL[j+k*nvertices]-1;
      double P[3] = {V[p],V[p+nvertices],V[p+2*nvertices]};
      double Q[3] = {};
      if (k+1 == maxval || NL[j+(k+1)*nvertices] == 0) {
        int q = (int)NL[j]-1;
        Q[0] = V[q];
        Q[1] = V[q+nvertices];
        Q[2] = V[q+2*nvertices];
        k = maxval;
      }
      else
      {
        int q = (int)NL[j+(k+1)*nvertices]-1;
        Q[0] = V[q];
        Q[1] = V[q+nvertices];
        Q[2] = V[q+2*nvertices];
      }

      double triangle[3][3] = {V0[0],P[0],Q[0],V0[1],P[1],Q[1],V0[2],P[2],Q[2]};
      double D2A[3][3] = {};
      D2TriArea(triangle, 1, D2A);
      DgradAS[0][0] = DgradAS[0][0] + D2A[0][0];
      DgradAS[0][1] = DgradAS[0][1] + D2A[0][1];
      DgradAS[0][2] = DgradAS[0][2] + D2A[0][2];
      DgradAS[1][0] = DgradAS[1][0] + D2A[1][0];
      DgradAS[1][1] = DgradAS[1][1] + D2A[1][1];
      DgradAS[1][2] = DgradAS[1][2] + D2A[1][2];
      DgradAS[2][0] = DgradAS[2][0] + D2A[2][0];
      DgradAS[2][1] = DgradAS[2][1] + D2A[2][1];
      DgradAS[2][2] = DgradAS[2][2] + D2A[2][2];
    }
  }
  else
  {
    int p = (int)NL[j+(i-1)*nvertices]-1;
    double P[3] = {V[p],V[p+nvertices],V[p+2*nvertices]};
    double Q[3] = {}, S[3] = {};
    if (i < val)
    {
      int q = (int)NL[j+i*nvertices]-1;;
      Q[0] = V[q];
      Q[1] = V[q+nvertices];
      Q[2] = V[q+2*nvertices];
    }
    else
    {
      int q = (int)NL[j]-1;
      Q[0] = V[q];
      Q[1] = V[q+nvertices];
      Q[2] = V[q+2*nvertices];
    }
    if (i > 1)
    {
      int s = (int)NL[j+(i-2)*nvertices]-1;
      S[0] = V[s];
      S[1] = V[s+nvertices];
      S[2] = V[s+2*nvertices];
    }
    else
    {
      int s = (int)NL[j+(val-1)*nvertices]-1;
      S[0] = V[s];
      S[1] = V[s+nvertices];
      S[2] = V[s+2*nvertices];
    }
    double triangleVPQ[3][3] = {V0[0],P[0],Q[0],V0[1],P[1],Q[1],V0[2],P[2],Q[2]};
    double triangleVSP[3][3] = {V0[0],S[0],P[0],V0[1],S[1],P[1],V0[2],S[2],P[2]};
    double D2A_VPQ[3][3] = {}, D2A_VSP[3][3] = {};
    D2TriArea(triangleVPQ, 2, D2A_VPQ);
    D2TriArea(triangleVSP, 3, D2A_VSP);

    DgradAS[0][0] = D2A_VPQ[0][0] + D2A_VSP[0][0];
    DgradAS[0][1] = D2A_VPQ[0][1] + D2A_VSP[0][1];
    DgradAS[0][2] = D2A_VPQ[0][2] + D2A_VSP[0][2];
    DgradAS[1][0] = D2A_VPQ[1][0] + D2A_VSP[1][0];
    DgradAS[1][1] = D2A_VPQ[1][1] + D2A_VSP[1][1];
    DgradAS[1][2] = D2A_VPQ[1][2] + D2A_VSP[1][2];
    DgradAS[2][0] = D2A_VPQ[2][0] + D2A_VSP[2][0];
    DgradAS[2][1] = D2A_VPQ[2][1] + D2A_VSP[2][1];
    DgradAS[2][2] = D2A_VPQ[2][2] + D2A_VSP[2][2];
  }

  return;
}


void mexFunction( int nlhs, mxArray *plhs[],int nrhs, const mxArray *prhs[])
{
    double W = 0;
    double *gradW, *vertices;
    int nvertices, maxval, dim;
    mxArray **mesh;
    mesh = 	(mxArray**)mxMalloc(2*sizeof(mxArray*));
    mesh[0] = mxGetCell(prhs[0], 0);
    mesh[1] = mxGetCell(prhs[0], 2);
    dim = mxGetN(mesh[0]);

    vertices = mxGetPr(mesh[0]);
    nvertices = mxGetM(mesh[0]);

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
    double * d_vertices, * d_NL, * d_W, *d_gradW;
    cudaMalloc((void**)&d_vertices,sizeof(double)*3*nvertices);
    cudaMalloc((void**)&d_gradW,sizeof(double)*3*nvertices);
    cudaMalloc((void**)&d_NL,sizeof(double)*nvertices*maxval);
    cudaMalloc((void**)&d_W,sizeof(double));

    // Copy Data to GPU
    cudaMemset(d_W,0.0,sizeof(double));
    cudaMemset(d_gradW,0.0,sizeof(double)*3*nvertices);
    cudaMemcpy(d_vertices,vertices,sizeof(double)*3*nvertices,cudaMemcpyHostToDevice);
    cudaMemcpy(d_NL,h_NL,sizeof(double)*nvertices*maxval,cudaMemcpyHostToDevice);

    dim3 dimBlock(256);
    dim3 dimGrid(nvertices/dimBlock.x + 1);

    ComputeW<<<dimGrid,dimBlock>>>(d_W,d_gradW,d_vertices,d_NL,nvertices,maxval);
    cudaDeviceSynchronize();
    cudaMemcpy(&W,d_W,sizeof(double),cudaMemcpyDeviceToHost);

    plhs[0] = mxCreateDoubleScalar(W);

    // get pointers to the gradient
    plhs[1] = mxCreateDoubleMatrix(nvertices,dim,mxREAL);
    gradW = mxGetPr(plhs[1]);

    cudaMemcpy(gradW,d_gradW,sizeof(double)*3*nvertices,cudaMemcpyDeviceToHost);

    // Cleaning Up Cuda Memory
    cudaFree(d_vertices);
    cudaFree(d_gradW);
    cudaFree(d_NL);
    cudaFree(d_W);

    return;
}
