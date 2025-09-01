// Implementation of Hsu-Kusner-Sullivan discrete W and its gradient
// Usage:
//   cmesh = MakeTriTorus(30,50);
//   cmesh = Precompute_PL(cmesh);
//   [W,dW] = W_PL_HKS(cmesh);

#include <iostream>
using namespace std;

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <matrix.h>
#include "mex.h"
#include <time.h>
#include <fstream>
#include <cmath>
#include <complex>
#include <algorithm>
#include <vector>

void cross(double u[3], double v[3], double (&cp)[3]);
int obtuseTriangle(vector<double> p,vector<double> q, vector<double> r);
double dot(double u[3], double v[3]);
double norm(double vector[3]);
double TriArea(double T[3][3]);
double AreaStar(vector<vector<double> > V);
double MixedArea(vector<vector<double> > V);
void DTriArea(double T[3][3], int i, double (&DA)[3]);
void grad_voronoi_cell(vector<double> V,vector<double> P,vector<double> Q,double (&gradC)[3][3]);
void grad_i_AreaStar(vector<vector<double> > V, int i, double (&gradAS)[3]);
void grad_i_MixedArea(vector<vector<double> > V, int i, double (&gradAV)[3]);
void D2TriArea(double T[3][3], int j, double (&H)[3][3]);
void diff_i_grad_AreaStar(vector<vector<double> > V, int i, double (&DgradAS)[3][3]);

void ComputeW(double &W, double *gradW, double *vertices,mxArray ** NL, int nvertices, int maxval)
{
  double AS, a_v, discreteH, Wi;
  for (int i = 0; i < nvertices; i++)
  {
    size_t val = mxGetN(NL[i]);

    // Create Local Vertex List
    vector<double> localVcol(3,0.0);
    vector<vector<double> > localV(val+1,localVcol);
    localV[0][0] = vertices[i];
    localV[0][1] = vertices[i+nvertices];
    localV[0][2] = vertices[i+2*nvertices];
    double * NV = mxGetPr(NL[i]);
    for (int m = 1; m < val+1; m++)
    {
      int v = (int) NV[m-1];
      localV[m][0] = vertices[v-1];
      localV[m][1] = vertices[v-1+nvertices];
      localV[m][2] = vertices[v-1+2*nvertices];
    }

    // Compute the Mixed Area.
    a_v = MixedArea(localV);

    // Compute Derivative of Area of Star
    double dv_AS[3] = {};
    grad_i_AreaStar(localV, 0, dv_AS);

    // Compute Derivative of Mixed Area
    double dv_AV[3] = {};
    grad_i_MixedArea(localV,0,dv_AV);

    // Compute Discrete Mean Curvature
    double h_v[3] = {-dv_AS[0]/(2*a_v), -dv_AS[1]/(2*a_v), -dv_AS[2]/(2*a_v)};
    discreteH = norm(h_v);

    // Compute Wi
    Wi = pow(discreteH,2)*a_v;
    W = W + Wi;

    // Compute dW
    double dW_v[3] = {}; 
    double Dv_gradAS[3][3] = {};
    diff_i_grad_AreaStar(localV, 0, Dv_gradAS);
    double dot_dvAS = dot(dv_AS, dv_AS);
    double bottom = 4*pow(a_v,2);

    // Central vertex
    dW_v[0] = (2*a_v*(Dv_gradAS[0][0]*dv_AS[0]+Dv_gradAS[0][1]*dv_AS[1]+Dv_gradAS[0][2]*dv_AS[2])-dot_dvAS*dv_AV[0])/bottom;
    dW_v[1] = (2*a_v*(Dv_gradAS[1][0]*dv_AS[0]+Dv_gradAS[1][1]*dv_AS[1]+Dv_gradAS[1][2]*dv_AS[2])-dot_dvAS*dv_AV[1])/bottom;
    dW_v[2] = (2*a_v*(Dv_gradAS[2][0]*dv_AS[0]+Dv_gradAS[2][1]*dv_AS[1]+Dv_gradAS[2][2]*dv_AS[2])-dot_dvAS*dv_AV[2])/bottom;

    gradW[i] = gradW[i] + dW_v[0];
    gradW[i+nvertices] = gradW[i+nvertices] + dW_v[1];
    gradW[i+2*nvertices] = gradW[i+2*nvertices] + dW_v[2];

    // Neighbor vertices
    for (int k = 1; k < val+1; k++)
    {
      int j = (int) NV[k-1];
      double dW_i[3] = {}, di_AS[3] = {},di_AV[3] = {};
      double Di_gradAS[3][3] = {};
      grad_i_AreaStar(localV, k, di_AS);
      grad_i_MixedArea(localV,k,di_AV);
      diff_i_grad_AreaStar(localV, k, Di_gradAS);
      dW_i[0] = (2*a_v*(Di_gradAS[0][0]*dv_AS[0]+Di_gradAS[1][0]*dv_AS[1]+Di_gradAS[2][0]*dv_AS[2])-dot_dvAS*di_AV[0])/bottom;
      dW_i[1] = (2*a_v*(Di_gradAS[0][1]*dv_AS[0]+Di_gradAS[1][1]*dv_AS[1]+Di_gradAS[2][1]*dv_AS[2])-dot_dvAS*di_AV[1])/bottom;
      dW_i[2] = (2*a_v*(Di_gradAS[0][2]*dv_AS[0]+Di_gradAS[1][2]*dv_AS[1]+Di_gradAS[2][2]*dv_AS[2])-dot_dvAS*di_AV[2])/bottom;
      gradW[j-1] = gradW[j-1] + dW_i[0];
      gradW[j-1+nvertices] = gradW[j-1+nvertices] + dW_i[1];
      gradW[j-1+2*nvertices] = gradW[j-1+2*nvertices] + dW_i[2];
    }
  }
  return;
}

double dot(double u[3], double v[3])
{
  double d = u[0]*v[0]+u[1]*v[1]+u[2]*v[2];
  return d;
}

void cross(double u[3], double v[3], double (&cp)[3])
{
  cp[0] = u[1]*v[2]-v[1]*u[2];
  cp[1] = u[2]*v[0]-u[0]*v[2];
  cp[2] = u[0]*v[1]-v[0]*u[1];
  return;
}

double norm(double vector[3])
{
  double n = sqrt(pow(vector[0],2)+pow(vector[1],2)+pow(vector[2],2));
  return n;
}

double TriArea(double T[3][3])
{
  double u[3] = {T[0][2]-T[0][0],T[1][2]-T[1][0],T[2][2]-T[2][0]};
  double v[3] = {T[0][1]-T[0][0],T[1][1]-T[1][0],T[2][1]-T[2][0]};
  double cp_uv[3] = {};
  cross(u,v,cp_uv);
  double n = norm(cp_uv);
  double A = n/2;
  return A;
}

int obtuseTriangle(vector<double> p,vector<double> q,vector<double> r) {
  // Find the sides of the triangle
  double S1[3] = {p[0]-q[0],p[1]-q[1],p[2]-q[2]};
  double S2[3] = {p[0]-r[0],p[1]-r[1],p[2]-r[2]};
  double S3[3] = {r[0]-q[0],r[1]-q[1],r[2]-q[2]};

  // Compute the length of the sides
  double l1 = norm(S1);
  double l2 = norm(S2);
  double l3 = norm(S3);
  double L[3] = {l1,l2,l3};
  sort(L,L+3);
  if (pow(L[0],2.0) + pow(L[1],2.0) < pow(L[2],2.0))
    return 1;
  else
    return 0;
}

// Compute the Area of the Voronoi Cell
double MixedArea(vector<vector<double> > V) {

  int k = 0;
  double A = 0;
  int val = V.size();

  for (int j=1; j < val; j++) {
    k = j+1;
    if (k==val) { k=1; }

    // Create vector for triangle
    double PQ[3] = {V[j][0]-V[0][0],V[j][1]-V[0][1],V[j][2]-V[0][2]};
    double PR[3] = {V[k][0]-V[0][0],V[k][1]-V[0][1],V[k][2]-V[0][2]};

    if (obtuseTriangle(V[0],V[j],V[k]) == 1) {

      // Triangle Area
      double tA = 0;
      double cp[3] = {};
      cross(PQ,PR,cp);
      tA = .5*norm(cp);

      // Obtuse at x0
      if (dot(PQ,PR) < 0)
        A = A + (tA/2);
      else
        A = A + (tA/4);
    } else {

      // Finding the area of Voronoi cell

      // Finding the circumcenter
      double E = dot(PQ,PQ);
      double F = dot(PQ,PR);
      double G = dot(PR,PR);
      double det = E*G - F*F;

      double c[3] = {};
      c[0] = (1/det)*( (PQ[0]*(G-F)*(E/2)) + (PR[0]*(E-F)*(G/2)) );
      c[1] = (1/det)*( (PQ[1]*(G-F)*(E/2)) + (PR[1]*(E-F)*(G/2)) );
      c[2] = (1/det)*( (PQ[2]*(G-F)*(E/2)) + (PR[2]*(E-F)*(G/2)) );

      double HPQ[3] = {PQ[0]*.5,PQ[1]*.5,PQ[2]*.5};
      double HPR[3] = {PR[0]*.5,PR[1]*.5,PR[2]*.5};

      double cp1[3] = {};
      double cp2[3] = {};
      cross(c,HPQ,cp1);
      cross(c,HPR,cp2);

      A = A + .5*norm(cp1) + .5*norm(cp2);

    }
  }

  return A;
}

double AreaStar(vector<vector<double> > V)
{
  double AS = 0;
  double V0[3] = {V[0][0], V[0][1], V[0][2]};

  for (int c1 = 1; c1 < V.size(); c1++)
  {
    double P[3] = {V[c1][0], V[c1][1], V[c1][2]};
    double Q[3] = {};
    if (c1+1 <= V.size()-1)
    {
      Q[0] = V[c1+1][0];
      Q[1] = V[c1+1][1];
      Q[2] = V[c1+1][2];
    }
    else
    {
      Q[0] = V[1][0];
      Q[1] = V[1][1];
      Q[2] = V[1][2];
    }
    double triangle[3][3] = {V0[0],P[0],Q[0],V0[1],P[1],Q[1],V0[2],P[2],Q[2]};
    double triA = TriArea(triangle);
    AS = AS + triA;
  }
  return AS;
}

void DTriArea(double T[3][3], int i, double (&DA)[3])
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

void grad_i_MixedArea(vector<vector<double> > V, int i, double (&gradAV)[3])
{

  double V0[3] = {V[0][0], V[0][1], V[0][2]};
  int k = 0;
  if (i == 0) {

    for (int j = 1; j < V.size(); j++) {

      double P[3] = {V[j][0],V[j][1],V[j][2]};
      double Q[3] = {};

      if (j+1 <= V.size()-1) {
        k = j+1;
        Q[0] = V[j+1][0];
        Q[1] = V[j+1][1];
        Q[2] = V[j+1][2];
      } else {
        k = 1;
        Q[0] = V[1][0];
        Q[1] = V[1][1];
        Q[2] = V[1][2];
      }

      double triangle[3][3] = {V0[0],P[0],Q[0],
        V0[1],P[1],Q[1],
        V0[2],P[2],Q[2]};
      double DA[3] = {};
      DTriArea(triangle,1,DA);

      if (obtuseTriangle(V[0],V[j],V[k]) == 1) {
        double PQ[3] = {V[j][0]-V[0][0],V[j][1]-V[0][1],V[j][2]-V[0][2]};
        double PR[3] = {V[k][0]-V[0][0],V[k][1]-V[0][1],V[k][2]-V[0][2]};

        // Obtuse at x
        if (dot(PQ,PR) < 0) {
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
        grad_voronoi_cell(V[0],V[j],V[k],gradC);
        gradAV[0] = gradAV[0] + gradC[0][0];
        gradAV[1] = gradAV[1] + gradC[0][1];
        gradAV[2] = gradAV[2] + gradC[0][2];
      }
    }
  } else {

    int j,k;

    if (i+1 <= V.size()-1) {
      j=i+1;
    } else {
      j = 1;
    }

    if (i > 1) {
      k = i-1;
    } else {
      k = V.size() - 1;
    }

    if (obtuseTriangle(V[0],V[k],V[i]) == 1) {
      double PQ[3] = {V[k][0]-V[0][0],V[k][1]-V[0][1],V[k][2]-V[0][2]};
      double PR[3] = {V[i][0]-V[0][0],V[i][1]-V[0][1],V[i][2]-V[0][2]};
      double triangle[3][3] = {V[0][0],V[k][0],V[i][0],
        V[0][1],V[k][1],V[i][1],
        V[0][2],V[k][2],V[i][2]};
      double DA[3] = {};
      DTriArea(triangle,3,DA);

      // Obtuse At X
      if (dot(PQ,PR) < 0) {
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
      grad_voronoi_cell(V[0],V[k],V[i],gradC);
      gradAV[0] = gradAV[0] + gradC[2][0];
      gradAV[1] = gradAV[1] + gradC[2][1];
      gradAV[2] = gradAV[2] + gradC[2][2];
    }

    if (obtuseTriangle(V[0],V[i],V[j]) == 1) {
      double PQ[3] = {V[j][0]-V[0][0],V[j][1]-V[0][1],V[j][2]-V[0][2]};
      double PR[3] = {V[i][0]-V[0][0],V[i][1]-V[0][1],V[i][2]-V[0][2]};
      double triangle[3][3] = {V[0][0],V[i][0],V[j][0],
        V[0][1],V[i][1],V[j][1],
        V[0][2],V[i][2],V[j][2]};
      double DA[3] = {};
      DTriArea(triangle,2,DA);
      // Obtuse At X
      if (dot(PQ,PR) < 0) {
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
        grad_voronoi_cell(V[0],V[i],V[j],gradC);
        gradAV[0] = gradAV[0] + gradC[1][0];
        gradAV[1] = gradAV[1] + gradC[1][1];
        gradAV[2] = gradAV[2] + gradC[1][2];
    }
  }
}

void grad_voronoi_cell(vector<double> V,vector<double> P,vector<double> Q,double (&gradC)[3][3]) {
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

void grad_i_AreaStar(vector<vector<double> > V, int i, double (&gradAS)[3])
{
  double V0[3] = {V[0][0], V[0][1], V[0][2]};
  if (i == 0)
  {
    for (int c2 = 1; c2 < V.size(); c2++)
    {
      double P[3] = {V[c2][0], V[c2][1], V[c2][2]};
      double Q[3] = {};
      if (c2+1 <= V.size()-1)
      {
        Q[0] = V[c2+1][0];
        Q[1] = V[c2+1][1];
        Q[2] = V[c2+1][2];
      }
      else
      {
        Q[0] = V[1][0];
        Q[1] = V[1][1];
        Q[2] = V[1][2];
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
    double P[3] = {V[i][0], V[i][1], V[i][2]};
    double Q[3] = {}, S[3] = {};
    if (i+1 <= V.size()-1)
    {
      Q[0] = V[i+1][0];
      Q[1] = V[i+1][1];
      Q[2] = V[i+1][2];
    }
    else
    {
      Q[0] = V[1][0];
      Q[1] = V[1][1];
      Q[2] = V[1][2];
    }
    if (i > 1)
    {
      S[0] = V[i-1][0];
      S[1] = V[i-1][1];
      S[2] = V[i-1][2];
    }
    else
    {
      S[0] = V[V.size()-1][0];
      S[1] = V[V.size()-1][1];
      S[2] = V[V.size()-1][2];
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

void D2TriArea(double T[3][3], int j, double (&H)[3][3])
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

void diff_i_grad_AreaStar(vector<vector<double> > V, int i, double (&DgradAS)[3][3])
{
  double V0[3] = {V[0][0], V[0][1], V[0][2]};
  if (i == 0)
  {
    for (int c3 = 1; c3 < V.size(); c3++)
    {
      double P[3] = {V[c3][0], V[c3][1], V[c3][2]};
      double Q[3] = {};
      if (c3+1 <= V.size()-1)
      {
        Q[0] = V[c3+1][0];
        Q[1] = V[c3+1][1];
        Q[2] = V[c3+1][2];
      }
      else
      {
        Q[0] = V[1][0];
        Q[1] = V[1][1];
        Q[2] = V[1][2];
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
    double P[3] = {V[i][0], V[i][1], V[i][2]};
    double Q[3] = {}, S[3] = {};
    if (i+1 <= V.size()-1)
    {
      Q[0] = V[i+1][0];
      Q[1] = V[i+1][1];
      Q[2] = V[i+1][2];
    }
    else
    {
      Q[0] = V[1][0];
      Q[1] = V[1][1];
      Q[2] = V[1][2];
    }
    if (i > 1)
    {
      S[0] = V[i-1][0];
      S[1] = V[i-1][1];
      S[2] = V[i-1][2];
    }
    else
    {
      S[0] = V[V.size()-1][0];
      S[1] = V[V.size()-1][1];
      S[2] = V[V.size()-1][2];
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
  double W;
  double *gradW, *vertices;
  mxArray ** NL = (mxArray **) mxGetData(mxGetCell(prhs[0],2));
  int nvertices, maxval, dim;

  /**********************************************get all inputs**************************************/

  mxArray **mesh;
  mesh = 	(mxArray**)mxMalloc(2*sizeof(mxArray*));
  mesh[0] = mxGetCell(prhs[0], 0);
  mesh[1] = mxGetCell(prhs[0], 2);

  vertices = mxGetPr(mesh[0]);
  nvertices = mxGetM(mesh[0]);
  maxval = mxGetN(mesh[1]);
  dim = mxGetN(mesh[0]);

  /*************************************get pointers to the gradient ouputs*****************************/
  // set W and gradient as output
  plhs[1] = mxCreateDoubleMatrix(nvertices, dim, mxREAL);
  W = 0;
  gradW = mxGetPr(plhs[1]);

  ComputeW(W, gradW, vertices, NL, nvertices, maxval);

  plhs[0] = mxCreateDoubleScalar(W);

  return;
}
