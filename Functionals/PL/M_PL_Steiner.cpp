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
double atan2_shift(double y, double x);

void ComputeM(double &M, double *gradM, double *vertices, mxArray **NL, double *edges, int nvertices, int nfaces, int maxval, int nedges)
{
    double sumbeta = 0;
    double cosbeta, beta, dotAC, dotBD, dotAB, dotCD, dotBC, dotDA;
    int euler = nvertices - nedges + nfaces;
    for (int i = 0; i < nedges; i++)
    {
        // Calculate the index for the vertices
        int v1 = (int)edges[i];
        int v0 = (int)edges[i+nedges];
        int v2 = 0, v3 = 0;
        int j=v1-1;
    
        size_t val = mxGetN(NL[j]);
        double * NV = mxGetPr(NL[j]);
        
        for (int k = 1; k < val-1; k++)
        {
            if (NV[k] == v0)
            {
                v2 = NV[k-1];
                v3 = NV[k+1];
            }
        }
        if (NV[0] == v0)
        {
            v2 = NV[val-1];
            v3 = NV[1];
        }
        else if (NV[val-1] == v0)
        {
            v2 = NV[val-2];
            v3 = NV[0];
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
        double theta = acos(-1)-atan2_shift(y,x);
        M = M + -1*l*theta;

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
        
        double dThetadX =  x/(pow(x,2)+pow(y,2));
        double dThetadY = -y/(pow(x,2)+pow(y,2));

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

        gradM[v0] += -1*dMV0[0]/2; gradM[v0+nvertices] += -1*dMV0[1]/2; gradM[v0+2*nvertices] += -1*dMV0[2]/2;
        gradM[v1] += -1*dMV1[0]/2; gradM[v1+nvertices] += -1*dMV1[1]/2; gradM[v1+2*nvertices] += -1*dMV1[2]/2;
        gradM[v2] += -1*dMV2[0]/2; gradM[v2+nvertices] += -1*dMV2[1]/2; gradM[v2+2*nvertices] += -1*dMV2[2]/2;
        gradM[v3] += -1*dMV3[0]/2; gradM[v3+nvertices] += -1*dMV3[1]/2; gradM[v3+2*nvertices] += -1*dMV3[2]/2;

    }
    
    M = M/2;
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

double atan2_shift(double y, double x) {
  double alpha;
  alpha = atan2(y,x);
  if (alpha < 0)
    alpha=alpha+2*acos(-1);
  return alpha;
}

void mexFunction( int nlhs, mxArray *plhs[],int nrhs, const mxArray *prhs[])
{
    double M;
    double *gradM, *vertices;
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

    M = 0;
    
    plhs[1] = mxCreateDoubleMatrix(nvertices, dim, mxREAL);
    gradM = mxGetPr(plhs[1]);

    ComputeM(M, gradM, vertices, NL, edges, nvertices, nfaces, maxval, nedges);

    plhs[0] = mxCreateDoubleScalar(M);
    
    return;
}
