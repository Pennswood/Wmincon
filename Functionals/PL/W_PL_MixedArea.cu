// Usage: CUDA Version without using c++ vector
//   cmesh = MakeTriTorus(30,50);
//   cmesh = Precompute_PL(cmesh);
//   [W,M,dW,dM] = WM_PL_H(cmesh);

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
__device__ int obtuseTriangle(double P[3],double Q[3],double R[3]);
__device__ double TriArea(double T[3][3]);
__device__ double AreaStar(double * V,double * NL,int j,const int nvertices,const int maxval);
__device__ double MixedArea(double *V, double *NL,int j,int nvertices,int maxval);
__device__ void DTriArea(double T[3][3], int i, double (&DA)[3]);
__device__ void grad_i_AreaStar(double * V,double * NL,double (&gradAS)[3],int i,int j,int nvertices,int maxval);
__device__ void D2TriArea(double T[3][3], int j, double (&H)[3][3]);
__device__ void diff_i_grad_AreaStar(double*V,double*NL,double (&DgradAS)[3][3], int i,int j,int nvertices,int maxval);
__device__ int sizeOfNL(double*NL,int j,int nvertices, int maxval);
__device__ void grad_voronoi_cell(double V[3],double P[3],double Q[3],double (&gradC)[3][3]);
__device__ void grad_i_MixedArea(double *V,double *NL,int i,int j,double (&gradAV)[3],int nvertices,int maxval);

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

   double a_v, discreteH, Wi;

   // Copmute the Area of Star
   a_v = MixedArea(vertices,NL,i,nvertices,maxval);

   // Compute Derivative of Area of Star
   double dv_AS[3] = {};
   grad_i_AreaStar(vertices,NL,dv_AS,0,i,nvertices,maxval);

   // Compute Dericative of Mixed Area
   double dv_AV[3] = {};
   grad_i_MixedArea(vertices,NL,0,i,dv_AV,nvertices,maxval);

   // Compute Discrete Mean Curvature
   double h_v[3] = {-dv_AS[0]/(2*a_v),-dv_AS[1]/(2*a_v), -dv_AS[2]/(2*a_v)};
   discreteH = norm(h_v);

   // Compute W
   Wi = pow(discreteH,2)*a_v;
   MyAtomicAdd(W,Wi);

   // Compute dW
   double dW_v[3] = {};
   double Dv_gradAS[3][3] = {};
   diff_i_grad_AreaStar(vertices,NL,Dv_gradAS,0,i,nvertices,maxval);
   double dot_dvAS = dot(dv_AS, dv_AS);
   double bottom = 4*pow(a_v,2);

   // Central vertex
   dW_v[0] = (2*a_v*(Dv_gradAS[0][0]*dv_AS[0]+Dv_gradAS[0][1]*dv_AS[1]+Dv_gradAS[0][2]*dv_AS[2])-dot_dvAS*dv_AV[0]/3)/bottom;
   dW_v[1] = (2*a_v*(Dv_gradAS[1][0]*dv_AS[0]+Dv_gradAS[1][1]*dv_AS[1]+Dv_gradAS[1][2]*dv_AS[2])-dot_dvAS*dv_AV[1]/3)/bottom;
   dW_v[2] = (2*a_v*(Dv_gradAS[2][0]*dv_AS[0]+Dv_gradAS[2][1]*dv_AS[1]+Dv_gradAS[2][2]*dv_AS[2])-dot_dvAS*dv_AV[2]/3)/bottom;

   MyAtomicAdd(&(gradW[i]),dW_v[0]);
   MyAtomicAdd(&(gradW[i+nvertices]),dW_v[1]);
   MyAtomicAdd(&(gradW[i+2*nvertices]),dW_v[2]);

   // Neighbor vertices
   int val = sizeOfNL(NL,i,nvertices,maxval);
   for (int k = 1;k < val+1;k++) {
     double dW_i[3] = {}, di_AS[3] = {},di_AV[3] = {};
     double Di_gradAS[3][3] = {};
     grad_i_MixedArea(vertices,NL,k,i,dv_AV,nvertices,maxval);
     grad_i_AreaStar(vertices,NL,di_AS,k,i,nvertices,maxval);
     diff_i_grad_AreaStar(vertices,NL,Di_gradAS,k,i,nvertices,maxval);

     dW_i[0] = (2*a_v*(Di_gradAS[0][0]*dv_AS[0]+Di_gradAS[1][0]*dv_AS[1]+Di_gradAS[2][0]*dv_AS[2])-dot_dvAS*di_AV[0]/3)/bottom;
     dW_i[1] = (2*a_v*(Di_gradAS[0][1]*dv_AS[0]+Di_gradAS[1][1]*dv_AS[1]+Di_gradAS[2][1]*dv_AS[2])-dot_dvAS*di_AV[1]/3)/bottom;
     dW_i[2] = (2*a_v*(Di_gradAS[0][2]*dv_AS[0]+Di_gradAS[1][2]*dv_AS[1]+Di_gradAS[2][2]*dv_AS[2])-dot_dvAS*di_AV[2]/3)/bottom;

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
__device__ double MixedArea(double *V, double *NL,int j,int nvertices,int maxval) {

  double A = 0;
  double V0[3] = {V[j],V[j+nvertices],V[j+2*nvertices]};

  for (int i = 0;i < maxval; i++) {

    int p = (int)NL[j+i*nvertices]-1;
    double P[3] = {V[p],V[p+nvertices],V[p+2*nvertices]};
    double Q[3] = {};

    if (i+1 == maxval || NL[j+(i+1)*nvertices] == 0) {
      int q = (int)NL[j] - 1;
      Q[0] = V[q]; Q[1] = V[q+nvertices]; Q[2] = V[q+2*nvertices];
      i = maxval;
    } else {
      int q = (int)NL[j+(i+1)*nvertices] - 1;
      Q[0] = V[q]; Q[1] = V[q+nvertices]; Q[2] = V[q+2*nvertices];
    }

    // Create vectors triangle section
    double V0P[3] = {P[0]-V0[0],P[1]-V0[1],P[2]-V0[2]};
    double V0Q[3] = {Q[0]-V0[0],Q[1]-V0[1],Q[2]-V0[2]};

    if (obtuseTriangle(V0,P,Q) == 1) {

      // Triangle Area
      double tA = 0;
      double cp[3] = {};
      cross(V0P,V0Q,cp);
      tA = .5*norm(cp);

      // Obtuse at x0
      if (dot(V0P,V0Q) < 0)
        A = A + (tA/2);
      else
        A = A + (tA/4);
    } else {

      // Finding the are of the Voronoi ce;;

      // Finding the circumcenter
      double E = dot(V0P,V0P);
      double F = dot(V0P,V0Q);
      double G = dot(V0Q,V0Q);
      double det = E*G - F*F;

      double c[3] = {};
      c[0] = (1/det)*( (V0P[0]*(G-F)*(E/2)) + (V0Q[0]*(E-F)*(G/2)) );
      c[1] = (1/det)*( (V0P[1]*(G-F)*(E/2)) + (V0Q[1]*(E-F)*(G/2)) );
      c[2] = (1/det)*( (V0P[2]*(G-F)*(E/2)) + (V0Q[2]*(E-F)*(G/2)) );

      double HV0P[3] = {V0P[0]*.5,V0P[1]*.5,V0P[2]*.5};
      double HV0Q[3] = {V0Q[0]*.5,V0Q[1]*.5,V0Q[2]*.5};

      double cp1[3] = {};
      double cp2[3] = {};
      cross(c,HV0P,cp1);
      cross(c,HV0Q,cp2);

      A = A + .5*norm(cp1) + .5*norm(cp2);
    }
  }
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

__device__ int obtuseTriangle(double P[3],double Q[3],double R[3]) {
  // Find the sides of the triangle
  double S1[3] = {P[0]-Q[0],P[1]-Q[1],P[2]-Q[2]};
  double S2[3] = {P[0]-R[0],P[1]-R[1],P[2]-R[2]};
  double S3[3] = {R[0]-Q[0],R[1]-Q[1],R[2]-Q[2]};

  // Compute the length of the sides
  double l1 = norm(S1);
  double l2 = norm(S2);
  double l3 = norm(S3);
  double L[3] = {};
  // Find the longest side
  if (l1 > l2 && l1 > l3) {
    L[2] = l1; L[0] = l2; L[1] = l3;
  } else if (l2 > l3) {
    L[2] = l2; L[0] = l1; L[1] = l3;
  } else {
    L[2] = l3; L[0] = l1; L[1] = l2;
  }
  if (pow(L[0],2.0) + pow(L[1],2.0) < pow(L[2],2.0))
    return 1;
  else
    return 0;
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

__device__ void grad_i_MixedArea(double *V,double *NL,int i,int j,double (&gradAV)[3],int nvertices,int maxval) {

  double V0[3] = {V[j],V[j+nvertices],V[j+2*nvertices]};

  if (i==0) {

    for (int k=0;k< maxval;k++) {

      int p = (int)NL[j+k*nvertices]-1;
      double P[3] = {V[p],V[p+nvertices],V[p+2*nvertices]};
      double Q[3] = {};

      if (i+1 == maxval || NL[j+(k+1)*nvertices] == 0) {
        int q = (int)NL[j] - 1;
        Q[0] = V[q]; Q[1] = V[q+nvertices]; Q[2] = V[q+2*nvertices];
        i = maxval;
      } else {
        int q = (int)NL[j+(k+1)*nvertices] - 1;
        Q[0] = V[q]; Q[1] = V[q+nvertices]; Q[2] = V[q+2*nvertices];
      }

      if (obtuseTriangle(V0,P,Q) == 1) {
        double V0P[3] = {V0[0]-P[0],V0[1]-P[1],V0[2]-P[2]};
        double V0Q[3] = {V0[0]-Q[0],V0[1]-Q[1],V0[2]-Q[2]};

        double triangle[3][3] = {V0[0],P[0],Q[0],
                                 V0[1],P[1],Q[1],
                                 V0[2],P[2],Q[2]};
        double DA[3] = {};
        DTriArea(triangle,1,DA);

        // Obtuse at x
        if (dot(V0P,V0Q) < 0) {
          gradAV[0] = gradAV[0] + (DA[0]/2);
          gradAV[1] = gradAV[1] + (DA[1]/2);
          gradAV[2] = gradAV[2] + (DA[2]/2);
        } else {
          gradAV[0] = gradAV[0] = (DA[0]/4);
          gradAV[1] = gradAV[1] = (DA[1]/4);
          gradAV[2] = gradAV[2] = (DA[2]/4);
        }
      } else {
        double gradC[3][3] = {};
        grad_voronoi_cell(V0,P,Q,gradC);
        gradAV[0] = gradAV[0] + gradC[0][0];
        gradAV[1] = gradAV[1] + gradC[0][1];
        gradAV[2] = gradAV[2] + gradC[0][2];
      }
    }
  } else {

    int p,q;
    int val = sizeOfNL(NL,j,nvertices,maxval);
    if (i+1 < val)
      p = (int)NL[j+(i+1)*nvertices]-1;
    else
      p = (int)NL[j]-1;

    if (i>1)
      q = (int)NL[j+(i-1)*nvertices]-1;
    else
      q = (int)NL[j+(val-1)*nvertices]-1;

    double P[3] = {V[p],V[p+nvertices],V[p+2*nvertices]};
    double Q[3] = {V[q],V[q+nvertices],V[q+2*nvertices]};
    i = (int) NL[j+i*nvertices]-1;
    double I[3] = {V[i],V[i+nvertices],V[i+2*nvertices]};

    if (obtuseTriangle(V0,Q,I) == 1) {
      double V0I[3] = {I[0]-V0[0],I[1]-V0[1],I[2]-V0[2]};
      double V0Q[3] = {Q[0]-V0[0],Q[1]-V0[1],Q[2]-V0[2]};
      double triangle[3][3] = {V0[0],Q[0],I[0],
                               V0[1],Q[1],I[1],
                               V0[2],Q[2],I[2]};
      double DA[3] = {};
      DTriArea(triangle,3,DA);

      // Obtuse at x
      if (dot(V0I,V0Q) < 0) {
        gradAV[0] = gradAV[0] + (DA[0]/2);
        gradAV[1] = gradAV[1] + (DA[1]/2);
        gradAV[2] = gradAV[2] + (DA[2]/2);
      } else {
        gradAV[0] = gradAV[0] + (DA[0]/4);
        gradAV[1] = gradAV[1] + (DA[1]/4);
        gradAV[2] = gradAV[2] + (DA[2]/4);
      }

    } else {
      double gradC[3][3] = {};
      grad_voronoi_cell(V0,Q,I,gradC);
      gradAV[0] = gradAV[0] + gradC[2][0];
      gradAV[1] = gradAV[1] + gradC[2][1];
      gradAV[2] = gradAV[2] + gradC[2][2];
    }

    if (obtuseTriangle(V0,I,P) == 1) {
      double V0I[3] = {I[0]-V0[0],I[1]-V0[1],I[2]-V0[2]};
      double V0P[3] = {P[0]-V0[0],P[1]-V0[1],P[2]-V0[2]};
      double triangle[3][3] = {V0[0],I[0],P[0],
                               V0[1],I[1],P[1],
                               V0[2],I[2],P[2]};
      double DA[3] = {};
      DTriArea(triangle,2,DA);
      // Obtuse at X
      if (dot(V0I,V0P) < 0) {
        gradAV[0] = gradAV[0] + (DA[0]/2);
        gradAV[1] = gradAV[1] + (DA[1]/2);
        gradAV[2] = gradAV[2] + (DA[2]/2);
      } else {
        gradAV[0] = gradAV[0] + (DA[0]/4);
        gradAV[1] = gradAV[1] + (DA[1]/4);
        gradAV[2] = gradAV[2] + (DA[2]/4);
      }
    } else {

      double gradC[3][3] = {};
      grad_voronoi_cell(V0,I,P,gradC);
      gradAV[0] = gradAV[0] + gradC[1][0];
      gradAV[1] = gradAV[1] + gradC[1][1];
      gradAV[2] = gradAV[2] + gradC[1][2];
    }
  }
}

__device__ void grad_voronoi_cell(double V[3],double P[3],double Q[3],double (&gradC)[3][3]) {
  double px = V[0], py = V[1], pz = V[2];
  double qx = P[0], qy = P[1], qz = P[2];
  double rx = Q[0], ry = Q[1], rz = Q[2];
  double t2 = px-qx;
  double t3 = py-qy;
  double t4 = pz-qz;
  double t5 = qx-rx;
  double t6 = qy-ry;
  double t7 = qz-rz;
  double t26 = t2*t5;
  double t27 = t3*t6;
  double t28 = t4*t7;
  double t8 = t26+t27+t28;
  double t9 = px-rx;
  double t10 = py-ry;
  double t11 = pz-rz;
  double t12 = t9*t9;
  double t13 = t10*t10;
  double t14 = t11*t11;
  double t15 = t12+t13+t14;
  double t16 = t5*t5;
  double t17 = t6*t6;
  double t18 = t7*t7;
  double t19 = t16+t17+t18;
  double t34 = t5*t9;
  double t35 = t6*t10;
  double t36 = t7*t11;
  double t20 = t34+t35+t36;
  double t21 = t2*t2;
  double t22 = t3*t3;
  double t23 = t4*t4;
  double t24 = t21+t22+t23;
  double t25 = t19*t24;
  double t29 = t8*t8;
  double t30 = t25-t29;
  double t31 = 1.0/sqrt(t30);
  double t32 = px*2.0;
  double t33 = t15*t19;
  double t37 = t20*t20;
  double t38 = t33-t37;
  double t39 = 1.0/sqrt(t38);
  double t40 = qx*2.0;
  double t41 = t32-t40;
  double t42 = rx*2.0;
  double t43 = t32-t42;
  double t44 = py*2.0;
  double t45 = qy*2.0;
  double t46 = t44-t45;
  double t47 = 1.0/pow(t30,3.0/2.0);
  double t48 = ry*2.0;
  double t49 = t44-t48;
  double t50 = 1.0/pow(t38,3.0/2.0);
  double t51 = pz*2.0;
  double t52 = qz*2.0;
  double t53 = t51-t52;
  double t54 = rz*2.0;
  double t55 = t51-t54;
  double t56 = t20*t39*t41*(1.0/8.0);
  double t57 = px+rx-t40;
  double t58 = t40-t42;
  double t59 = t20*t39*t46*(1.0/8.0);
  double t60 = py+ry-t45;
  double t61 = t45-t48;
  double t62 = t20*t39*t53*(1.0/8.0);
  double t63 = pz+rz-t52;
  double t64 = t52-t54;
  double t65 = px+qx-t42;
  double t66 = py+qy-t48;
  double t67 = pz+qz-t54;
  gradC[0][0] = t56-t5*t15*t31*(1.0/8.0)+t5*t24*t39*(1.0/8.0)-t8*t31*t43*(1.0/8.0)-t8*t15*t47*(t5*t8*2.0-t19*t41)*(1.0/1.6E1)+t20*t24*t50*(t5*t20*2.0-t19*t43)*(1.0/1.6E1);
  gradC[0][1] = t59-t6*t15*t31*(1.0/8.0)+t6*t24*t39*(1.0/8.0)-t8*t31*t49*(1.0/8.0)-t8*t15*t47*(t6*t8*2.0-t19*t46)*(1.0/1.6E1)+t20*t24*t50*(t6*t20*2.0-t19*t49)*(1.0/1.6E1);
  gradC[0][2] = t62-t7*t15*t31*(1.0/8.0)+t7*t24*t39*(1.0/8.0)-t8*t31*t55*(1.0/8.0)-t8*t15*t47*(t7*t8*2.0-t19*t53)*(1.0/1.6E1)+t20*t24*t50*(t7*t20*2.0-t19*t55)*(1.0/1.6E1);
  gradC[1][0] = -t56+t9*t24*t39*(1.0/8.0)-t15*t31*t57*(1.0/8.0)+t20*t24*t50*(t9*t20*2.0-t15*t58)*(1.0/1.6E1)-t8*t15*t47*(t19*t41+t8*t57*2.0-t24*t58)*(1.0/1.6E1);
  gradC[1][1] = -t59+t10*t24*t39*(1.0/8.0)-t15*t31*t60*(1.0/8.0)+t20*t24*t50*(t10*t20*2.0-t15*t61)*(1.0/1.6E1)-t8*t15*t47*(t19*t46+t8*t60*2.0-t24*t61)*(1.0/1.6E1);
  gradC[1][2] = -t62+t11*t24*t39*(1.0/8.0)-t15*t31*t63*(1.0/8.0)+t20*t24*t50*(t11*t20*2.0-t15*t64)*(1.0/1.6E1)-t8*t15*t47*(t8*t63*2.0+t19*t53-t24*t64)*(1.0/1.6E1);
  gradC[2][0] = t2*t15*t31*(1.0/8.0)+t8*t31*t43*(1.0/8.0)-t24*t39*t65*(1.0/8.0)+t8*t15*t47*(t2*t8*2.0-t24*t58)*(1.0/1.6E1)+t20*t24*t50*(t19*t43+t15*t58-t20*t65*2.0)*(1.0/1.6E1);
  gradC[2][1] = t3*t15*t31*(1.0/8.0)+t8*t31*t49*(1.0/8.0)-t24*t39*t66*(1.0/8.0)+t8*t15*t47*(t3*t8*2.0-t24*t61)*(1.0/1.6E1)+t20*t24*t50*(t19*t49+t15*t61-t20*t66*2.0)*(1.0/1.6E1);
  gradC[2][2] = t4*t15*t31*(1.0/8.0)+t8*t31*t55*(1.0/8.0)-t24*t39*t67*(1.0/8.0)+t8*t15*t47*(t4*t8*2.0-t24*t64)*(1.0/1.6E1)+t20*t24*t50*(t19*t55+t15*t64-t20*t67*2.0)*(1.0/1.6E1);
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
