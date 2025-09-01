#include <iostream>
using namespace std;

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <matrix.h>
#include "mex.h"
#include <time.h>
#include <fstream>

void ComputeV(double &Vol, double *gradVol, double *vertices, double *faces, int nvertices, int nfaces)
{
    for (int i = 0; i < nfaces; i++)
    {
        int IDv1 = (int)faces[i];
        int IDv2 = (int)faces[i+nfaces];
        int IDv3 = (int)faces[i+2*nfaces];
        double v1[3] = {vertices[IDv1-1],vertices[IDv1-1+nvertices], vertices[IDv1-1+2*nvertices]};
        double v2[3] = {vertices[IDv2-1],vertices[IDv2-1+nvertices], vertices[IDv2-1+2*nvertices]};
        double v3[3] = {vertices[IDv3-1],vertices[IDv3-1+nvertices], vertices[IDv3-1+2*nvertices]};
        Vol = Vol + (v1[0]*(v2[1]*v3[2]-v3[1]*v2[2])-v1[1]*(v2[0]*v3[2]-v3[0]*v2[2])+v1[2]*(v2[0]*v3[1]-v3[0]*v2[1]))/6;
        
        double crossv2v3[3] = {v2[1]*v3[2]-v3[1]*v2[2], v2[2]*v3[0]-v2[0]*v3[2], v2[0]*v3[1]-v3[0]*v2[1]};
        double crossv3v1[3] = {v3[1]*v1[2]-v1[1]*v3[2], v3[2]*v1[0]-v3[0]*v1[2], v3[0]*v1[1]-v1[0]*v3[1]};
        double crossv1v2[3] = {v1[1]*v2[2]-v2[1]*v1[2], v1[2]*v2[0]-v1[0]*v2[2], v1[0]*v2[1]-v2[0]*v1[1]};
        gradVol[IDv1-1]  = gradVol[IDv1-1] + crossv2v3[0]/6;
        gradVol[IDv1-1+nvertices] = gradVol[IDv1-1+nvertices] + crossv2v3[1]/6;
        gradVol[IDv1-1+2*nvertices] = gradVol[IDv1-1+2*nvertices] + crossv2v3[2]/6;
        gradVol[IDv2-1]  = gradVol[IDv2-1] + crossv3v1[0]/6;
        gradVol[IDv2-1+nvertices] = gradVol[IDv2-1+nvertices] + crossv3v1[1]/6;
        gradVol[IDv2-1+2*nvertices] = gradVol[IDv2-1+2*nvertices] + crossv3v1[2]/6;
        gradVol[IDv3-1]  = gradVol[IDv3-1] + crossv1v2[0]/6;
        gradVol[IDv3-1+nvertices] = gradVol[IDv3-1+nvertices] + crossv1v2[1]/6;
        gradVol[IDv3-1+2*nvertices] = gradVol[IDv3-1+2*nvertices] + crossv1v2[2]/6;
    }
    return;
}
void mexFunction( int nlhs, mxArray *plhs[],int nrhs, const mxArray *prhs[])
{
	double Vol;
	double *gradVol;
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
	// set A, Vol, dA, dVol as output
	plhs[1] = mxCreateDoubleMatrix(nvertices, dim, mxREAL);
  Vol = 0;
  gradVol = mxGetPr(plhs[1]);

  ComputeV(Vol, gradVol, vertices, faces, nvertices, nfaces);
  plhs[0] = mxCreateDoubleScalar(Vol);
    
	return;
}
