// Implementation of a discrete W-energy (based on 'normal curvature') and its gradient
// Usage:
//   cmesh = MakeTriTorus(30,50);
//   cmesh = Precompute_PL(cmesh);
//   [W,dW] = W_PL_NorMalCur(cmesh);

#include <iostream>
using namespace std;

#include <math.h>
#include <matrix.h>
#include "mex.h"
#include <vector>

double dot(double u[3], double v[3]);
void cross(double u[3], double v[3], double (&cp)[3]);
double norm(double vector[3]);
double TriArea(double T[3][3]);
double AreaStar(vector<vector<double> > V);
void grad_Volume(vector<vector<double> > V,double (&G)[3]);
void DTriArea(double T[3][3], int i, double (&DA)[3]);
void grad_i_AreaStar(vector<vector<double> > V, int i, double (&gradAS)[3]);
void diff_i_grad_Volume(vector<vector<double> > V, int i, double (&H)[3][3]);
void D2TriArea(double T[3][3], int j, double (&H)[3][3]);
void diff_i_grad_AreaStar(vector<vector<double> > V, int i, double (&DgradAS)[3][3]);

void ComputeW(double &W, double *gradW, double *vertices,mxArray ** NL, int nvertices, int maxval)
{
    double AS, Wi;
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
        
        // Compute Area of Star
        AS = AreaStar(localV);

        // Compute 'Effective Area'
        double gV[3] = {};
        grad_Volume(localV,gV);
        
        // Compute Derivative of Area of Star
        double dv_AS[3] = {};
        double gA[3] = {};
        grad_i_AreaStar(localV, 0, dv_AS);
        grad_i_AreaStar(localV, 0, gA);
        
        // Compute Discrete Mean Curvature
        double h_v = -(1.5)*dot(gA,gA)/dot(gV,gA);
        
        // Compute W
        Wi = pow(h_v,2.0)*AS/3;
        W = W + Wi;
        
        // Compute dW
        double dW_v[3] = {};
        double Dv_gradAS[3][3] = {};
        diff_i_grad_AreaStar(localV, 0, Dv_gradAS);

        double T1[3] = {};
        double T2[3] = {};

        T1[0] = AS*2*dot(gA,gA)*2*(Dv_gradAS[0][0]*gA[0]+Dv_gradAS[1][0]*gA[1]+Dv_gradAS[2][0]*gA[2]) + pow(dot(gA,gA),2.0)*dv_AS[0];
        T1[1] = AS*2*dot(gA,gA)*2*(Dv_gradAS[0][1]*gA[0]+Dv_gradAS[1][1]*gA[1]+Dv_gradAS[2][1]*gA[2]) + pow(dot(gA,gA),2.0)*dv_AS[1];
        T1[2] = AS*2*dot(gA,gA)*2*(Dv_gradAS[0][2]*gA[0]+Dv_gradAS[1][2]*gA[1]+Dv_gradAS[2][2]*gA[2]) + pow(dot(gA,gA),2.0)*dv_AS[2];
        
        T2[0] = 2*dot(gV,gA)*(Dv_gradAS[0][0]*gV[0]+Dv_gradAS[1][0]*gV[1]+Dv_gradAS[2][0]*gV[2]);
        T2[1] = 2*dot(gV,gA)*(Dv_gradAS[0][1]*gV[0]+Dv_gradAS[1][1]*gV[1]+Dv_gradAS[2][1]*gV[2]);
        T2[2] = 2*dot(gV,gA)*(Dv_gradAS[0][2]*gV[0]+Dv_gradAS[1][2]*gV[1]+Dv_gradAS[2][2]*gV[2]);


        // Central vertex
        dW_v[0] = (.75)/pow(dot(gV,gA),4.0)* (pow(dot(gV,gA),2.0)*T1[0] - pow(dot(gA,gA),2.0)*AS*T2[0]); 
        dW_v[1] = (.75)/pow(dot(gV,gA),4.0)* (pow(dot(gV,gA),2.0)*T1[1] - pow(dot(gA,gA),2.0)*AS*T2[1]); 
        dW_v[2] = (.75)/pow(dot(gV,gA),4.0)* (pow(dot(gV,gA),2.0)*T1[2] - pow(dot(gA,gA),2.0)*AS*T2[2]); 
        

        gradW[i] += dW_v[0];
        gradW[i+nvertices] += dW_v[1];
        gradW[i+2*nvertices] += dW_v[2];
        
        // Neighbor vertices
        for (int k = 1; k < val+1; k++)
        {
            int j = (int) NV[k-1];
            double dW_i[3] = {}, di_AS[3] = {}, di_AHKS[3] = {};
            double Di_gradAS[3][3] = {}; double Di_gradV[3][3] = {};
            double T1[3] = {};
            double T2[3] = {};
            grad_i_AreaStar(localV, k, di_AS);
            diff_i_grad_AreaStar(localV, k, Di_gradAS);
            diff_i_grad_Volume(localV,k,Di_gradV);
        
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

            gradW[j-1] += dW_i[0];
            gradW[j-1+nvertices] += dW_i[1];
            gradW[j-1+2*nvertices] += dW_i[2];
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

void grad_Volume(vector<vector<double> > V,double (&G)[3]) {
  
  int val = V.size();
  for (int i = 1; i < val; i++) {
    double P[3] = {V[i][0],V[i][1],V[i][2]};
    double Q[3] = {};
    if (i+1 < val) {
      Q[0] = V[i+1][0]; Q[1] = V[i+1][1]; Q[2] = V[i+1][2];
    }
    else {
      Q[0] = V[1][0]; Q[1] = V[1][1]; Q[2] = V[1][2];
    }

    G[0] = G[0] + P[1]*Q[2] - P[2]*Q[1];
    G[1] = G[1] + P[2]*Q[0] - P[0]*Q[2];
    G[2] = G[2] + P[0]*Q[1] - P[1]*Q[0];
  }
  
  G[0] = G[0]/2; G[1] = G[1]/2; G[2] = G[2]/2;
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
void diff_i_grad_Volume(vector<vector<double> > V, int i, double (&H)[3][3]) {
  int val = V.size();
  if (i==0) {
  } else {
    double Vnext[3] = {}; 
    double Vprev[3] = {};
    
    if (i<(val-1)) {
      Vnext[0] = V[i+1][0]; Vnext[1] = V[i+1][1]; Vnext[2] = V[i+1][2]; }
    else {
      Vnext[0] = V[1][0]; Vnext[1] = V[1][1]; Vnext[2] = V[1][2];
    }

    if (i>1) {
      Vprev[0] = V[i-1][0]; Vprev[1] = V[i-1][1]; Vprev[2] = V[i-1][2]; }
    else {
      Vprev[0] = V[val-1][0]; Vprev[1] = V[val-1][1]; Vprev[2] = V[val-1][2];
    }

    H[0][0] = 0; H[0][1] = Vprev[2]-Vnext[2]; H[0][2] = Vnext[1]-Vprev[1];
    H[1][0] = Vnext[2]-Vprev[2]; H[1][1] = 0; H[1][2] = Vprev[0]-Vnext[0];
    H[2][0] = Vprev[1]-Vnext[1]; H[2][1] = Vnext[0]-Vprev[0]; H[2][2] = 0;

    H[0][0] = H[0][0]/2; H[0][1] = H[0][1]/2; H[0][2] = H[0][2]/2;
    H[1][0] = H[1][0]/2; H[1][1] = H[1][1]/2; H[1][2] = H[1][2]/2;
    H[2][0] = H[2][0]/2; H[2][1] = H[2][1]/2; H[2][2] = H[2][2]/2;
  }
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

//
// Copyright (c) 2017 Patrick Brogan and Thomas Yu
//
