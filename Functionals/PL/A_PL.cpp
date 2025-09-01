#include <iostream>
using namespace std;

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <matrix.h>
#include "mex.h"

void ComputeA(double &A, double *gradA, double *vertices, double *faces, int nvertices, int nfaces)
{
    for (int i = 0; i < nfaces; i++)
    {
        int IDv1 = (int)faces[i];
        int IDv2 = (int)faces[i+nfaces];
        int IDv3 = (int)faces[i+2*nfaces];
        double v1[3] = {vertices[IDv1-1],vertices[IDv1-1+nvertices], vertices[IDv1-1+2*nvertices]};
        double v2[3] = {vertices[IDv2-1],vertices[IDv2-1+nvertices], vertices[IDv2-1+2*nvertices]};
        double v3[3] = {vertices[IDv3-1],vertices[IDv3-1+nvertices], vertices[IDv3-1+2*nvertices]};
        double u[3] = {v2[0]-v1[0], v2[1]-v1[1], v2[2]-v1[2]};
        double v[3] = {v3[0]-v1[0], v3[1]-v1[1], v3[2]-v1[2]};
        double crossuv[3] = {u[1]*v[2]-v[1]*u[2], u[2]*v[0]-u[0]*v[2], u[0]*v[1]-v[0]*u[1]};
        A = A + sqrt(pow(crossuv[0],2)+pow(crossuv[1],2)+pow(crossuv[2],2))/2;
        
        double e3[3] = {v2[0]-v1[0], v2[1]-v1[1], v2[2]-v1[2]};
        double e2[3] = {v1[0]-v3[0], v1[1]-v3[1], v1[2]-v3[2]};
        double e1[3] = {v3[0]-v2[0], v3[1]-v2[1], v3[2]-v2[2]};
        double crosse2e3[3] = {e2[1]*e3[2]-e3[1]*e2[2], e2[2]*e3[0]-e2[0]*e3[2], e2[0]*e3[1]-e3[0]*e2[1]};
        double norm_crosse2e3 = sqrt(pow(crosse2e3[0],2)+pow(crosse2e3[1],2)+pow(crosse2e3[2],2));
        double n[3] = {crosse2e3[0]/norm_crosse2e3, crosse2e3[1]/norm_crosse2e3, crosse2e3[2]/norm_crosse2e3};
        double crossne1[3] = {n[1]*e1[2]-e1[1]*n[2], n[2]*e1[0]-n[0]*e1[2], n[0]*e1[1]-e1[0]*n[1]};
        double crossne2[3] = {n[1]*e2[2]-e2[1]*n[2], n[2]*e2[0]-n[0]*e2[2], n[0]*e2[1]-e2[0]*n[1]};
        double crossne3[3] = {n[1]*e3[2]-e3[1]*n[2], n[2]*e3[0]-n[0]*e3[2], n[0]*e3[1]-e3[0]*n[1]};
        gradA[IDv1-1]  = gradA[IDv1-1] + crossne1[0]/2;
        gradA[IDv1-1+nvertices] = gradA[IDv1-1+nvertices] + crossne1[1]/2;
        gradA[IDv1-1+2*nvertices] = gradA[IDv1-1+2*nvertices] + crossne1[2]/2;
        gradA[IDv2-1]  = gradA[IDv2-1] + crossne2[0]/2;
        gradA[IDv2-1+nvertices] = gradA[IDv2-1+nvertices] + crossne2[1]/2;
        gradA[IDv2-1+2*nvertices] = gradA[IDv2-1+2*nvertices] + crossne2[2]/2;
        gradA[IDv3-1]  = gradA[IDv3-1] + crossne3[0]/2;
        gradA[IDv3-1+nvertices] = gradA[IDv3-1+nvertices] + crossne3[1]/2;
        gradA[IDv3-1+2*nvertices] = gradA[IDv3-1+2*nvertices] + crossne3[2]/2;
    }
    return;
}
void mexFunction( int nlhs, mxArray *plhs[],int nrhs, const mxArray *prhs[])
{
	double A;
	double *gradA;
	double *faces;
	double *vertices;
	int nvertices, nfaces, dim;

	/**********************************************get all inputs**************************************/
	
    mxArray **mesh;	
	mesh = 	(mxArray**)mxMalloc(2*sizeof(mxArray*));
	mesh[0] = mxGetCell(prhs[0], 0);
    mesh[1] = mxGetCell(prhs[0], 1);
	vertices = mxGetPr(mesh[0]); 
	nvertices = mxGetM(mesh[0]);
    faces = mxGetPr(mesh[1]);
    nfaces = mxGetM(mesh[1]);
	dim = mxGetN(mesh[0]);

    /*************************************get pointers to the gradient ouputs*****************************/
	// set A,dA as output
	plhs[1] = mxCreateDoubleMatrix(nvertices, dim, mxREAL);
    A = 0;
	gradA = mxGetPr(plhs[1]);

    ComputeA(A, gradA, vertices, faces, nvertices, nfaces);
    
    plhs[0] = mxCreateDoubleScalar(A);
    
	return;
}
