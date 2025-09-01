#include <iostream>
using namespace std;

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "matrix.h"
#include "mex.h"
#include <time.h>
#include <fstream>
// #define _USE_MATH_DEFINES
#include <cmath>
#include <complex>
#include <algorithm>
#include <vector>

void ComputeE(double &E, double *gradE, double *vertices, double *edges,double *cs, int nvertices, int nedges)
{
    for (int i = 0; i < nedges; i++)
    {
        int IDv1 = (int)edges[i];
        int IDv2 = (int)edges[i+nedges];
        
        double v1[3] = {vertices[IDv1-1],vertices[IDv1-1+nvertices], vertices[IDv1-1+2*nvertices]};
        double v2[3] = {vertices[IDv2-1],vertices[IDv2-1+nvertices], vertices[IDv2-1+2*nvertices]};
        double edge[3] = {v1[0]-v2[0],v1[1]-v2[1], v1[2]-v2[2]};

        double edgeLength = sqrt(pow(edge[0],2)+pow(edge[1],2)+pow(edge[2],2));
        
        E = E + pow(edgeLength,2)*cs[i];
        
        gradE[IDv1-1]  = gradE[IDv1-1] + 2*cs[i]*edge[0];
        gradE[IDv1-1+nvertices] = gradE[IDv1-1+nvertices] + 2*cs[i]*edge[1];
        gradE[IDv1-1+2*nvertices] = gradE[IDv1-1+2*nvertices] + 2*cs[i]*edge[2];
        gradE[IDv2-1]  = gradE[IDv2-1] - 2*cs[i]*edge[0];
        gradE[IDv2-1+nvertices] = gradE[IDv2-1+nvertices] - 2*cs[i]*edge[1];
        gradE[IDv2-1+2*nvertices] = gradE[IDv2-1+2*nvertices] - 2*cs[i]*edge[2];
        
    }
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
    if(n==4) {
      cs = (double *) mxMalloc(sizeof(double)*nedges);
      for (int i = 0; i < nedges; i++) {
        cs[i] = 1/sqrt(3);
      }
    }
    else {
      cs = mxGetPr(mesh[2]);
    }

    /*************************************get pointers to the gradient ouputs*****************************/
    // set A, Vol as output
    plhs[1] = mxCreateDoubleMatrix(nvertices, dim, mxREAL);
    E = 0;
    gradE = mxGetPr(plhs[1]);
    
    ComputeE(E, gradE, vertices, edges, cs, nvertices, nedges);
    
    plhs[0] = mxCreateDoubleScalar(E);

    if(n==4) {
      mxFree(cs);
    }
    
    return;
}
