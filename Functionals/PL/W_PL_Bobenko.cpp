// Implementation of Bobenko discrete W and M and their gradients
// Usage:
//   cmesh = MakeTriTorus(30,50);
//   cmesh = Precompute_PL(cmesh);
//   [W,M,dW,dM] = WM_PL_Bobenko(cmesh);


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

double dot(double u[3], double v[3]);
void cross(double u[3], double v[3], double (&cp)[3]);
double norm(double vector[3]);
void computedV(double v1[3], double v2[3], double v3[3], double v4[3], double (&dV)[3], double cosbeta, double beta);

void ComputeW(double &W,double *gradW, double *vertices,mxArray **NL, double *edges, int nvertices, int nfaces, int maxval, int nedges)
{
    double sumbeta = 0;
    double cosbeta, beta, dotAC, dotBD, dotAB, dotCD, dotBC, dotDA;
    int euler = nvertices - nedges + nfaces;
    for (int i = 0; i < nedges; i++)
    {
        int IDv1 = (int)edges[i];
        int IDv2 = (int)edges[i+nedges];
        int IDv3 = 0, IDv4 = 0;
        int j=IDv1-1;
    
        size_t val = mxGetN(NL[j]);
        double * NV = mxGetPr(NL[j]);
        
        for (int k = 1; k < val-1; k++)
        {
            if (NV[k] == IDv2)
            {
                IDv3 = NV[k+1];
                IDv4 = NV[k-1];
            }
        }
        if (NV[0] == IDv2)
        {
            IDv3 = NV[1];
            IDv4 = NV[val-1];
        }
        else if (NV[val-1] == IDv2)
        {
            IDv3 = NV[0];
            IDv4 = NV[val-2];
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
        double e12[3] = {v1[0]-v2[0], v1[1]-v2[1], v1[2]-v2[2]};
        
        cosbeta = dotAC * dotBD - dotAB * dotCD - dotBC * dotDA;
        if (cosbeta < -1.0) cosbeta = -1.0;
        if (cosbeta > 1.0) cosbeta = 1.0;
        beta = acos(cosbeta);
        sumbeta = sumbeta + beta;
        
        double l, dotn1n2, ln1, ln2, costheta, theta, Mi;
        l = norm(e12);
        dotn1n2 = dot(n1,n2);
        ln1 = norm(n1);
        ln2 = norm(n2);
        costheta = dotn1n2/(ln1*ln2);
        if (costheta < -1.0) costheta = -1.0;
        if (costheta > 1.0) costheta = 1.0;
        theta = acos(costheta);
        
        double dV1[3] = {},dV2[3] = {},dV3[3] = {}, dV4[3] = {};
        computedV(v1,v2,v3,v4,dV3,cosbeta,beta);
        computedV(v2,v1,v4,v3,dV4,cosbeta,beta);
        computedV(v4,v3,v1,v2,dV1,cosbeta,beta);
        computedV(v3,v4,v2,v1,dV2,cosbeta,beta);
        gradW[IDv1-1]  = gradW[IDv1-1] + dV1[0];
        gradW[IDv1-1+nvertices] = gradW[IDv1-1+nvertices] + dV1[1];
        gradW[IDv1-1+2*nvertices] = gradW[IDv1-1+2*nvertices] + dV1[2];
        gradW[IDv2-1]  = gradW[IDv2-1] + dV2[0];
        gradW[IDv2-1+nvertices] = gradW[IDv2-1+nvertices] + dV2[1];
        gradW[IDv2-1+2*nvertices] = gradW[IDv2-1+2*nvertices] + dV2[2];
        gradW[IDv3-1]  = gradW[IDv3-1] + dV3[0];
        gradW[IDv3-1+nvertices] = gradW[IDv3-1+nvertices] + dV3[1];
        gradW[IDv3-1+2*nvertices] = gradW[IDv3-1+2*nvertices] + dV3[2];
        gradW[IDv4-1]  = gradW[IDv4-1] + dV4[0];
        gradW[IDv4-1+nvertices] = gradW[IDv4-1+nvertices] + dV4[1];
        gradW[IDv4-1+2*nvertices] = gradW[IDv4-1+2*nvertices] + dV4[2];
        
    }
    W = sumbeta - acos(-1) * nvertices + 2 * acos(-1) * euler;
    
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

void computedV(double v1[3], double v2[3], double v3[3], double v4[3], double (&dV)[3], double cosbeta, double beta)
{
    double norm23, norm42, norm14, norm31, dotAC, dotBD, dotAB, dotCD, dotBC, dotDA;
    norm23 = sqrt(pow((v2[0]-v3[0]),2)+pow((v2[1]-v3[1]),2)+pow((v2[2]-v3[2]),2));
    norm42 = sqrt(pow((v4[0]-v2[0]),2)+pow((v4[1]-v2[1]),2)+pow((v4[2]-v2[2]),2));
    norm14 = sqrt(pow((v1[0]-v4[0]),2)+pow((v1[1]-v4[1]),2)+pow((v1[2]-v4[2]),2));
    norm31 = sqrt(pow((v3[0]-v1[0]),2)+pow((v3[1]-v1[1]),2)+pow((v3[2]-v1[2]),2));
    double A[3] = {(v2[0]-v3[0])/norm23, (v2[1]-v3[1])/norm23, (v2[2]-v3[2])/norm23};
    double B[3] = {(v4[0]-v2[0])/norm42, (v4[1]-v2[1])/norm42, (v4[2]-v2[2])/norm42};
    double C[3] = {(v1[0]-v4[0])/norm14, (v1[1]-v4[1])/norm14, (v1[2]-v4[2])/norm14};
    double D[3] = {(v3[0]-v1[0])/norm31, (v3[1]-v1[1])/norm31, (v3[2]-v1[2])/norm31};
    dotAC = dot(A,C); dotBD = dot(B,D); dotAB = dot(A,B);
    dotCD = dot(C,D); dotBC = dot(B,C); dotDA = dot(D,A);
    dV[0] = ((cosbeta/norm23-dotBC/norm31)*A[0]+(dotAC/norm31+dotCD/norm23)*B[0]-(dotBD/norm23+dotAB/norm31)*C[0]-(cosbeta/norm31-dotBC/norm23)*D[0])/(-sin(beta));
    dV[1] = ((cosbeta/norm23-dotBC/norm31)*A[1]+(dotAC/norm31+dotCD/norm23)*B[1]-(dotBD/norm23+dotAB/norm31)*C[1]-(cosbeta/norm31-dotBC/norm23)*D[1])/(-sin(beta));
    dV[2] = ((cosbeta/norm23-dotBC/norm31)*A[2]+(dotAC/norm31+dotCD/norm23)*B[2]-(dotBD/norm23+dotAB/norm31)*C[2]-(cosbeta/norm31-dotBC/norm23)*D[2])/(-sin(beta));
    return;
}
void mexFunction( int nlhs, mxArray *plhs[],int nrhs, const mxArray *prhs[])
{
    double W;
    double *gradW, *vertices;
    double *edges;
    mxArray ** NL = (mxArray **) mxGetData(mxGetCell(prhs[0],2));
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
    
    /*************************************get pointers to the gradient ouputs*****************************/
    // set W, M and gradients as output
    plhs[1] = mxCreateDoubleMatrix(nvertices, dim, mxREAL);
    W = 0;
    gradW = mxGetPr(plhs[1]);
    
    ComputeW(W, gradW, vertices, NL, edges, nvertices, nfaces, maxval, nedges);
    
    plhs[0] = mxCreateDoubleScalar(W);
    
    return;
}
