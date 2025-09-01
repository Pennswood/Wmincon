#include <iostream>
using namespace std;

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <cuda_runtime.h>
#include "cublas_v2.h"
#include "cuda.h"
#include "mex.h"
#include <time.h>
#include <fstream>
#define BLOCK_SIZE 16
#define IDX2D(i,j,d1) ((i)+(j)*(d1))
#define IDX3D(i,j,k,d1,d2) ((i)+((j)+(k)*(d2))*(d1))
#define IDX4D(i,j,k,l,d1,d2,d3) ( (i)+((j)+((k)+(l)*(d3))*(d2))*(d1))

__host__ void cleanUp()
{
	cudaDeviceReset();
}

__global__ void computePatch(double [], double [], double [], int[],  int, int, int, int);

__global__ void initArray(double [], size_t, double);

__global__ void computeHarmonicEnergy(double HE[], double gradHE[], double bv[], double bw[],
									  double Sv[], double Sw[], int nfaces, int npoints, int nbase);

__global__ void SumGradL2G(double *gradHEg, double *gradHEl, int *faces, 
						   size_t nfaces, size_t nbase, size_t nvertices);


int sumHE(double *HE_d, double &HE, size_t N);

int sumEachFace(double *HE_d, double *gradHE_d, double *QuadWeight, size_t nfaces, size_t nbase, size_t npoints);

void maxNFaces(int &maxnf, int nfaces, int nvertices, int nbase, int npoints);

int ComputeHE(double &HE, double *gradHEg, double *vertices, int *faces, double *basisData, double *QuadWeight, int nvertices, 
               int nfaces, int maxnf, int face_BlockIdx, int npoints, int nbase)
{	
	cudaError_t cudaStat; 

	//******************************device data***********************************/
	double *vertices_d;
	int *faces_d;
	double *Sv_d, *Sw_d; //patch data
	double *bv_d, *bw_d; // basis data
	double *HE_d; // harmonic energy
	double *gradHEg_d, *gradHEl_d;
	
	/**************************allocate memory on device**************************/
	// global data
	vertices_d = NULL;
	cudaMalloc ((void**)&vertices_d, (size_t)nvertices*3*sizeof(double));
	faces_d = NULL;
	cudaMalloc ((void**)&faces_d, (size_t)nbase*nfaces*sizeof(int));
	//patch data
	Sv_d = NULL;
	cudaMalloc ((void**)&Sv_d, (size_t)nfaces*3*npoints*sizeof(double));
	Sw_d = NULL;
	cudaMalloc ((void**)&Sw_d, (size_t)nfaces*3*npoints*sizeof(double));
	//basis data
	bv_d = NULL;
	cudaMalloc ((void**)&bv_d, (size_t)npoints*nbase*sizeof(double));
	bw_d = NULL;
	cudaMalloc ((void**)&bw_d, (size_t)npoints*nbase*sizeof(double));
	// HE
	HE_d = NULL;
	cudaMalloc ((void**)&HE_d, (size_t)nfaces*npoints*sizeof(double));	
	// gradient w.r.t. the local one ring control data
	gradHEl_d = NULL;
	cudaMalloc((void**)&gradHEl_d, (size_t)nfaces*nbase*3*npoints*sizeof(double));
	//gradient w.r.t. the global control data		
	gradHEg_d = NULL;
	cudaMalloc((void**)&gradHEg_d,(size_t)nvertices*3*sizeof(double));

	cudaStat = cudaGetLastError();
	if (cudaStat != cudaSuccess) {
		printf ("device memory allocation failed: %s\n", cudaGetErrorString(cudaStat));
		return EXIT_FAILURE;
	}

	/********************************copy the data on host to device****************************************/
	cudaMemcpy(vertices_d, vertices, (size_t)nvertices*3*sizeof(double), cudaMemcpyHostToDevice);
	cudaMemcpy(faces_d, faces, (size_t)nbase*nfaces*sizeof(int), cudaMemcpyHostToDevice);
	cudaMemcpy(bv_d, basisData+npoints*nbase, (size_t)npoints*nbase*sizeof(double), cudaMemcpyHostToDevice);
	cudaMemcpy(bw_d, basisData+2*npoints*nbase, (size_t)npoints*nbase*sizeof(double), cudaMemcpyHostToDevice);
	cudaMemcpy(gradHEg_d, gradHEg, (size_t)nvertices*3*sizeof(double), cudaMemcpyHostToDevice);

	cudaStat = cudaGetLastError();
	if (cudaStat != cudaSuccess) {
		printf ("cudaMemcoy failed: %s \n", cudaGetErrorString(cudaStat));
		return EXIT_FAILURE;
	}

	// dimensions of the blocks and grids
	dim3 dimBlock(BLOCK_SIZE, BLOCK_SIZE);
	dim3 dimGrid(ceil(double(npoints)/dimBlock.x), ceil((double)nfaces/dimBlock.y));

	/****************************************compute the patch data*********************************************/
	computePatch<<<dimGrid, dimBlock>>>(bv_d, Sv_d, vertices_d, faces_d, nvertices, nfaces, npoints, nbase);
	cudaDeviceSynchronize();
	computePatch<<<dimGrid, dimBlock>>>(bw_d, Sw_d, vertices_d, faces_d, nvertices, nfaces, npoints, nbase);
	cudaDeviceSynchronize();
	cudaStat = cudaGetLastError();
	if (cudaStat != cudaSuccess) 
	{
		printf("computePatch error: %s\n", cudaGetErrorString(cudaStat));
		return EXIT_FAILURE;
	}

	/**************************************compute HE and its gradient*****************************************/
	computeHarmonicEnergy<<<dimGrid, dimBlock>>>(HE_d, gradHEl_d, bv_d, bw_d, Sv_d, Sw_d, nfaces, npoints, nbase);

	cudaDeviceSynchronize();
	cudaStat = cudaGetLastError();
	if (cudaStat != cudaSuccess) 
	{
		printf("computeHarmonicEnergy error: %s\n", cudaGetErrorString(cudaStat));
		return EXIT_FAILURE;
	}



	/*************************sum up gradHE over all quardature points for each face***************************/
	int status;
	status = sumEachFace(HE_d, gradHEl_d,  QuadWeight, nfaces, nbase, npoints);

	if (status != EXIT_SUCCESS) {
		printf ("sumEachFace failed!");
		return EXIT_FAILURE;
	}	
	
	/***************************compute gradHE w.r.t. the global control data ********************************/
	/***************************(convert local gradients to global gradients)********************************/
	SumGradL2G<<<(int)ceil((double)nfaces/256), 256>>>(gradHEg_d, gradHEl_d, faces_d, nfaces, nbase, nvertices);
	cudaDeviceSynchronize();
	cudaStat = cudaGetLastError();
	if (cudaStat != cudaSuccess) 
	{
		printf("SumGradL2G error: %s\n", cudaGetErrorString(cudaStat));
		return EXIT_FAILURE;
	}	
	cudaMemcpy(gradHEg, gradHEg_d, (size_t)nvertices*3*sizeof(double), cudaMemcpyDeviceToHost);		
	cudaStat = cudaGetLastError();
	if (cudaStat != cudaSuccess) 
	{
		printf("cudaMemecpy error: %s\n", cudaGetErrorString(cudaStat));
		return EXIT_FAILURE;
	}	
	

	/*********************************add up HE for all faces in parallel*****************************/
	double HE_temp;
	sumHE(HE_d, HE_temp, (size_t)nfaces);
	HE += HE_temp;
	
    // Free host and device memory
	cudaFree(vertices_d);
	cudaFree(faces_d);
	cudaFree(Sv_d); cudaFree(Sw_d); 
	cudaFree(bv_d); cudaFree(bw_d); 
	cudaFree(HE_d); 
	cudaFree(gradHEl_d); 
	cudaFree(gradHEg_d);

	return EXIT_SUCCESS;
}

// form linear combination of base functions with control vertices 
// to get the patch information
__global__ void computePatch(double base[], double S[], double vertices[], int faces[], 
							int nvertices, int nfaces, int npoints, int nbase)
{
	// find out where I am
	int point_number=blockIdx.x * blockDim.x + threadIdx.x;
	if(point_number >= npoints) return; 
	int face_number=blockIdx.y * blockDim.y + threadIdx.y;
	if(face_number >= nfaces) return;  

	//form the linear combination
	for(int j=0; j<3; j++)
	{ 
		double temp = 0; 
		for (int i=0;i<nbase;i++)
		{      
			double b = base[IDX2D(point_number, i, npoints)];
			int vertex_number = faces[IDX2D(i, face_number, nbase)]-1;/////////////////
			double cd = vertices[IDX2D(vertex_number, j, nvertices)];
			temp+=b*cd;
		}		
		S[IDX3D(face_number, j, point_number, nfaces, 3)] = temp;
	}
}

__global__ void computeHarmonicEnergy(double HE[], double gradHE[], double bv[], double bw[],
									  double Sv[], double Sw[], int nfaces, int npoints, int nbase)
{
	// find out where I am
	int point_number=blockIdx.x * blockDim.x + threadIdx.x;
	if(point_number >= npoints) return; 
	int face_number=blockIdx.y * blockDim.y + threadIdx.y;
	if(face_number >= nfaces) return;  

	double Sv1[3], Sw1[3];
	for (int i=0; i<3; i++)
	{	 
		Sv1[i]=Sv[IDX3D(face_number, i, point_number, nfaces, 3)];
		Sw1[i]=Sw[IDX3D(face_number, i, point_number, nfaces, 3)];
	}

	// [Sv,Sw]'*[Sv,Sw] = [E F; F G]
	double E = Sv1[0]*Sv1[0]+Sv1[1]*Sv1[1]+Sv1[2]*Sv1[2];
	double F = Sv1[0]*Sw1[0]+Sv1[1]*Sw1[1]+Sv1[2]*Sw1[2];
	double G = Sw1[0]*Sw1[0]+Sw1[1]*Sw1[1]+Sw1[2]*Sw1[2];

	// trace of tao'*[E F; F G]*tao, where tao = [1 -1/sqrt(3); 0 2/sqrt(3)],
	// which maps [1;0] to [1;0] and [1/2; sqrt(3)/2] to [0;1]
	HE[IDX2D(face_number, point_number, nfaces)] = (E - F + G)*2.0/pow(3.0,0.5);  

	double grad_temp1[3];
	double grad_E[3], grad_F[3], grad_G[3];
	for (int i=0; i<nbase; i++)
	{
        // get the basis data
		double bv1 = bv[IDX2D(point_number, i, npoints)];
		double bw1 = bw[IDX2D(point_number, i, npoints)];

		for (int j=0; j<3; j++)
		{
			grad_E[j] = 2*bv1*Sv1[j];
			grad_F[j] = bv1*Sw1[j]+bw1*Sv1[j];
			grad_G[j] = 2*bw1*Sw1[j];

			grad_temp1[j] = (grad_E[j] - grad_F[j] + grad_G[j])*2.0/pow(3.0,0.5);

			gradHE[IDX4D(face_number, i, j, point_number, nfaces, nbase, 3)] = grad_temp1[j];			 
		}
	}
}

// creat a constant array
__global__ void initArray(double *arr, size_t length, double val) {
    int idx = blockIdx.x * blockDim.x + threadIdx.x;
	if(idx >= length) return;
	arr[idx] = val;
}

//sum up HE and gradHE at all quadrature points for each face
int sumEachFace(double *HE_d, double *gradHE_d, double *QuadWeight, size_t nfaces, size_t nbase, size_t npoints) 
{
	double *QuadWeight_d = NULL;
	cudaMalloc ((void**)&QuadWeight_d, (size_t)npoints*sizeof(double));
    cudaMemcpy(QuadWeight_d, QuadWeight, (size_t)npoints*sizeof(double), cudaMemcpyHostToDevice);
    
    // sum up HE over the quadrature points of each face
	cublasHandle_t handle;
	cublasStatus_t stat;
	double alpha = 1;
	double beta = 0;
	stat = cublasCreate(&handle);
	stat = cublasDgemv(handle, CUBLAS_OP_N, nfaces,npoints, &alpha, HE_d, nfaces, QuadWeight_d, 1, &beta, HE_d, 1);
	if (stat != CUBLAS_STATUS_SUCCESS) {
		printf ("Summing up HE for each face failed");
		return EXIT_FAILURE;
	}	

	// sum up gradHE over the quadrature points of each face
	stat = cublasDgemv(handle, CUBLAS_OP_N, nfaces*nbase*3,npoints, &alpha, gradHE_d, nfaces*nbase*3, QuadWeight_d, 1, &beta, gradHE_d, 1);
	if (stat != CUBLAS_STATUS_SUCCESS) {
		printf ("Summing up gradHE for each face failed");
		return EXIT_FAILURE;
	}
	
	cudaFree(QuadWeight_d);
	cublasDestroy(handle);
	return EXIT_SUCCESS;
}

__device__ double MyAtomicAdd(double* address, double val)
{
    unsigned long long int* address_as_ull =
                                          (unsigned long long int*)address;
    unsigned long long int old = *address_as_ull, assumed;
    do {
        assumed = old;
        old = atomicCAS(address_as_ull, assumed, 
                        __double_as_longlong(val + 
                        __longlong_as_double(assumed)));
    } while (assumed != old);
    return __longlong_as_double(old);
}

// sum up the local gradients for all faces
__global__ void SumGradL2G(double *gradHEg, double *gradHEl, int *faces, 
						   size_t nfaces, size_t nbase, size_t nvertices)
{
	// find out where i am
	int face_number=blockIdx.x * blockDim.x + threadIdx.x;
	if(face_number >= nfaces) return;

	double tempGrad;
	for(int j=0; j<nbase;j++)
	{
		int vertex_number = faces[IDX2D(j,face_number,nbase)]-1;

		for(int k=0; k<3; k++)
		{
			tempGrad = gradHEl[IDX3D(face_number,j,k,nfaces,nbase)];
			MyAtomicAdd(&gradHEg[IDX2D(vertex_number,k, nvertices)], tempGrad);
		}
	}
}

// sum up HE over all faces
int sumHE(double *HE_d, double &HE, size_t N)
{
	dim3 dimBlock(512);
	dim3 dimGrid((int)ceil((double)N/dimBlock.x));

	// set an array of N 1's
	double *ones;
	cudaMalloc((void **)&ones, (size_t)N*sizeof(double));	
	initArray<<<dimGrid, dimBlock>>>(ones, N, 1);
	cudaDeviceSynchronize();

	cudaError_t cudaStat;
	cudaStat = cudaGetLastError();
	if (cudaStat != cudaSuccess) 
	{
		printf("initArray error: %s\n", cudaGetErrorString(cudaStat));
		return EXIT_FAILURE;
	}

	//device data
	double *HE1;
	cudaMalloc((void **)&HE1, (size_t)1*sizeof(double));

	cublasHandle_t handle;
	cublasStatus_t stat;
	double alpha = 1;
	double beta = 0;
	stat = cublasCreate(&handle);
	stat = cublasDgemv(handle, CUBLAS_OP_N, 1,N, &alpha, HE_d, 1, ones, 1, &beta, HE1, 1);
	if (stat != CUBLAS_STATUS_SUCCESS) {
		printf ("Array summation failed");
		return EXIT_FAILURE;
	}
	
	cudaMemcpy(&HE, HE1, sizeof(double), cudaMemcpyDeviceToHost);
	
	cudaFree(ones);
	cudaFree(HE1); 
	cublasDestroy(handle);
	return EXIT_SUCCESS;
}

void mexFunction( int nlhs, mxArray *plhs[],int nrhs, const mxArray *prhs[])
{
	double HE;
	double *gradHE;
	int *faces;
	double *base, *vertices, *QuadWeight;
	int nvertices, nfaces, dim, npoints, nbase, nvalence;
	
	/*  check for the number of input  and output*/  
	if (nrhs!= 1 || nlhs !=2)
		mexErrMsgIdAndTxt("MATLAB:", "Invalid Input"); 
	
	/**********************************************get all inputs**************************************/
	const mwSize *cell_dims;
	cell_dims = mxGetDimensions(prhs[0]);
	mwSize total_num_of_cells;
	total_num_of_cells = mxGetNumberOfElements(prhs[0]);
	// number of all valences
	nvalence = cell_dims[1];

    // control mesh information
	/* prhs[0], a 4xnvalence cell, has the following structure:

		|[VertexList]					 |		    VertexList: the three coordinates of all vertices  
		|								 |
		|[FaceList1],  [FaceList2], ...	 |			FaceListk:  the indices of the one ring control 
		|								 |						vertices of the faces of valence k
		|[BasisInfo1], [BasisInfo2], ... |			BasisInfok: the basis and their first and second	
																derivatives for a patch of valence k 
        |[QuadWeight1],[QuadWeight2],... |          QuadWeightk: the Gauss Quadrature weights*the area of the domain triangles
	*/
	mxArray **mesh;	
	mesh = 	(mxArray**)mxMalloc(total_num_of_cells*sizeof(mxArray*));
	for (int i=0; i<total_num_of_cells; i++)
	{
		mesh[i] = mxGetCell(prhs[0], i);
	}
	vertices = mxGetPr(mesh[0]); 
	nvertices = mxGetM(mesh[0]);
	dim = mxGetN(mesh[0]);

    /*************************************get pointers to the gradient ouputs*****************************/

	plhs[1] = mxCreateDoubleMatrix (nvertices, dim, mxREAL);
	gradHE = mxGetPr(plhs[1]);	

	HE = 0;

	for (int i=0; i<nvalence; i++)
	{	
		faces = (int*)mxGetData(mesh[1+4*i]);
		base = mxGetPr(mesh[2+4*i]); 
        QuadWeight = mxGetPr(mesh[3+4*i]);
		nfaces = mxGetN(mesh[1+4*i]);
		nbase = mxGetN(mesh[2+4*i])/6;
		npoints = mxGetM(mesh[2+4*i]);

		// max number of faces that can be handled
		int maxnf;
		maxNFaces(maxnf, nfaces, nvertices, nbase, npoints);

		/********************************* partition the faces into blocks**********************************/
		// number of face blocks
		int face_nBlocks;
		face_nBlocks = ceil((double)nfaces/maxnf);

		for (int face_BlockIdx=0; face_BlockIdx < face_nBlocks; face_BlockIdx++)
		{
			// calculate the number of faces for each partitioning block
			// size of a face block (i.e. the number of faces being processed at a time)
			int face_BlockSize;

			if (face_nBlocks == 1)
			{
				//only one face block, then the size is the total number of faces
				face_BlockSize = nfaces;
			}
			else
			{
				//more than one face block
				if (face_BlockIdx < face_nBlocks-1)
					//face blocks except the last block
					face_BlockSize = maxnf;
				else if (face_BlockIdx == face_nBlocks-1)
				{
					//last face block
					face_BlockSize = nfaces%maxnf;
					if (face_BlockSize == 0)
						face_BlockSize = maxnf;
				}
			}
			
			//printf("nf_block = %d, nBlocks = %d, maxnf = %d, nv = %d\n\n", face_BlockSize,face_nBlocks, maxnf, nvertices);

			/* call the cpp subroutine */
			ComputeHE(HE, gradHE, vertices, faces+maxnf*nbase*face_BlockIdx, base,
                   QuadWeight, nvertices, face_BlockSize, maxnf, face_BlockIdx, npoints, nbase); 
		}
	}

	// set HE as output
	plhs[0] = mxCreateDoubleScalar(HE);

	mxFree(mesh);
	mexAtExit(cleanUp);
	return;
}

void maxNFaces(int &maxnf, int nfaces, int nvertices, int nbase, int npoints)
{
	int devCount;
	cudaGetDeviceCount(&devCount);
	size_t free_mem, total_mem;
    for(int i = 0; i < devCount; ++i)
    {
		cudaMemGetInfo(&free_mem, &total_mem);
    }

	maxnf = (free_mem - (15*nvertices+6*npoints*nbase +npoints+4)*sizeof(double))
		/((nbase+1)*sizeof(int)+(23*npoints+12*npoints*nbase)*sizeof(double))*0.9;
	return;
}
