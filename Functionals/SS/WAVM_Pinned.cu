#include <iostream>

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <cuda_runtime.h>
#include "cublas_v2.h"
#include "cuda.h"
#include "mex.h"
#include <fstream>
#define BLOCK_SIZE 16
#define IDX2D(i,j,d1) ((i)+(j)*(d1))
#define IDX3D(i,j,k,d1,d2) ((i)+((j)+(k)*(d2))*(d1))
#define IDX4D(i,j,k,l,d1,d2,d3) ( (i)+((j)+((k)+(l)*(d3))*(d2))*(d1))
#define MAX_NVALENCE 10

static int initialized = 0;
static int nvalence = 0;
static int init_nv[MAX_NVALENCE] = {0};
static double *S_d[MAX_NVALENCE];
static int *faces_d[MAX_NVALENCE];
// Patch Data
static double *Sv_d[MAX_NVALENCE];
static double *Sw_d[MAX_NVALENCE];
static double *Svv_d[MAX_NVALENCE];
static double *Svw_d[MAX_NVALENCE]; 
static double *Sww_d[MAX_NVALENCE];
// Basis Data
static double *bb_d[MAX_NVALENCE];
static double *bv_d[MAX_NVALENCE];
static double *bw_d[MAX_NVALENCE];
static double *bvv_d[MAX_NVALENCE]; 
static double *bvw_d[MAX_NVALENCE];
static double *bww_d[MAX_NVALENCE]; 
// the unnormalized normal vector (Sv x Sw)
static double *N_d[MAX_NVALENCE];
// Area Element and Volume Element
static double *AreaE_d[MAX_NVALENCE];
static double *VolE_d[MAX_NVALENCE];
// M and W
static double *W_d[MAX_NVALENCE];
static double *M_d[MAX_NVALENCE];
// gradients w.r.t. the local one ring control data
static double *gradAl_d[MAX_NVALENCE];
static double *gradVl_d[MAX_NVALENCE];
static double *gradMl_d[MAX_NVALENCE];
static double *gradWl_d[MAX_NVALENCE];
// gradient w.r.t. the global data
static double *gradAg_d[MAX_NVALENCE];
static double *gradVg_d[MAX_NVALENCE];
static double *gradMg_d[MAX_NVALENCE];
static double *gradWg_d[MAX_NVALENCE];
          

__host__ void cleanUp()
{
  for (int i = 0;i < MAX_NVALENCE;i++) {
    init_nv[i] = 0;
  }
  for (int i = 0;i < nvalence; i++) {
    cudaFree(S_d[i]);
    cudaFree(faces_d[i]);
    cudaFree(Sv_d[i]); cudaFree(Sw_d[i]); cudaFree(Svv_d[i]); cudaFree(Svw_d[i]); cudaFree(Sww_d[i]);
    cudaFree(bb_d[i]); cudaFree(bv_d[i]); cudaFree(bw_d[i]); cudaFree(bvv_d[i]); cudaFree(bvw_d[i]); cudaFree(bww_d[i]);
    cudaFree(N_d[i]);
    cudaFree(AreaE_d[i]); cudaFree(VolE_d[i]);
    cudaFree(M_d[i]); cudaFree(W_d[i]);
    cudaFree(gradAl_d[i]); cudaFree(gradVl_d[i]); cudaFree(gradMl_d[i]); cudaFree(gradWl_d[i]);
    cudaFree(gradWg_d[i]); cudaFree(gradAg_d[i]); cudaFree(gradVg_d[i]); cudaFree(gradMg_d[i]);
  }
}

__global__ void computePatch(double [], double [], double [], int[],  int, int, int, int);
__global__ void WAVMGradients(double [], double [], double [], double [], double [], double [],
    double [], double [], double [], double [], double [], double [],
    double [], double [], double [], double [], double [], double [],
    double [], double [],  int , int , int);
__global__ void initArray(double [], size_t, double);
__global__ void SumGradL2G(double [], double [], double [], double [], double [], double [],
    double [], double [], int [], size_t, size_t, size_t);

int sumWAVM(double *W_d, double *A_d, double *Vol_d, double *M_d, double &W, double &A, double &Vol, double &M, size_t N);
int sumEachFace(double *W_d, double *AreaE_d, double *VolE_d, double *M_d, double *gradW_d, double *gradAreaE_d,
    double*gradVolE_d, double *gradM_d, double *QuadWeight, size_t nfaces, size_t nbase, size_t npoints);

void maxNFaces(int &maxnf, int nfaces, int nvertices, int nbase, int npoints);

int ComputeWAVM(double &W, double &A, double &Vol, double &M, double *gradWg, double *gradAg, double *gradVg, double *gradMg,
    double *vertices, int *faces, double *basisData, double *QuadWeight, int nvertices,
    int nfaces, int maxnf, int face_BlockIdx, int npoints, int nbase,int id)
{
  cudaError_t cudaStat;
  
  if (initialized==0) {
    if (init_nv[id] == 0) {
      cudaMalloc((void**)&(S_d[id]),(size_t)nfaces*3*npoints*sizeof(double));
      cudaMalloc ((void**)&(faces_d[id]), (size_t)nbase*nfaces*sizeof(int));
      //patch data
      cudaMalloc((void**)&(Sv_d[id]), (size_t)nfaces*3*npoints*sizeof(double));
      cudaMalloc((void**)&(Sw_d[id]), (size_t)nfaces*3*npoints*sizeof(double));
      cudaMalloc((void**)&(Svv_d[id]), (size_t)nfaces*3*npoints*sizeof(double));
      cudaMalloc((void**)&(Svw_d[id]), (size_t)nfaces*3*npoints*sizeof(double));
      cudaMalloc((void**)&(Sww_d[id]), (size_t)nfaces*3*npoints*sizeof(double));
      // Basis data
      cudaMalloc ((void**)&(bb_d[id]), (size_t)npoints*nbase*sizeof(double));
      cudaMalloc ((void**)&(bv_d[id]), (size_t)npoints*nbase*sizeof(double));
      cudaMalloc ((void**)&(bw_d[id]), (size_t)npoints*nbase*sizeof(double));
      cudaMalloc ((void**)&(bvv_d[id]), (size_t)npoints*nbase*sizeof(double));
      cudaMalloc ((void**)&(bvw_d[id]), (size_t)npoints*nbase*sizeof(double));
      cudaMalloc ((void**)&(bww_d[id]), (size_t)npoints*nbase*sizeof(double));
      
      cudaMalloc ((void**)&(N_d[id]), (size_t)nfaces*3*npoints*sizeof(double));
      cudaMalloc ((void**)&(AreaE_d[id]), (size_t)nfaces*npoints*sizeof(double));
      cudaMalloc ((void**)&(VolE_d[id]), (size_t)nfaces*npoints*sizeof(double));
  
      cudaMalloc ((void**)&(M_d[id]), (size_t)nfaces*npoints*sizeof(double));
      cudaMalloc ((void**)&(W_d[id]), (size_t)nfaces*npoints*sizeof(double));
  
      // gradients w.r.t. the local one ring control data
      cudaMalloc((void**)&(gradAl_d[id]), (size_t)nfaces*nbase*3*npoints*sizeof(double));
      cudaMalloc((void**)&(gradVl_d[id]), (size_t)nfaces*nbase*3*npoints*sizeof(double));
      cudaMalloc((void**)&(gradMl_d[id]), (size_t)nfaces*nbase*3*npoints*sizeof(double));
      cudaMalloc((void**)&(gradWl_d[id]), (size_t)nfaces*nbase*3*npoints*sizeof(double));
  
      //gradients w.r.t. the global control data
      cudaMalloc((void**)&(gradWg_d[id]),(size_t)nvertices*3*sizeof(double));
      cudaMalloc((void**)&(gradAg_d[id]),(size_t)nvertices*3*sizeof(double));
      cudaMalloc((void**)&(gradVg_d[id]),(size_t)nvertices*3*sizeof(double));
      cudaMalloc((void**)&(gradMg_d[id]),(size_t)nvertices*3*sizeof(double));
  
          
      cudaMemcpy(faces_d[id], faces, (size_t)nbase*nfaces*sizeof(int), cudaMemcpyHostToDevice);
      cudaMemcpy(bb_d[id], basisData, (size_t)npoints*nbase*sizeof(double), cudaMemcpyHostToDevice);
      cudaMemcpy(bv_d[id], basisData+npoints*nbase, (size_t)npoints*nbase*sizeof(double), cudaMemcpyHostToDevice);
      cudaMemcpy(bw_d[id], basisData+2*npoints*nbase, (size_t)npoints*nbase*sizeof(double), cudaMemcpyHostToDevice);
      cudaMemcpy(bvv_d[id], basisData+3*npoints*nbase, (size_t)npoints*nbase*sizeof(double), cudaMemcpyHostToDevice);
      cudaMemcpy(bvw_d[id], basisData+4*npoints*nbase, (size_t)npoints*nbase*sizeof(double), cudaMemcpyHostToDevice);
      cudaMemcpy(bww_d[id], basisData+5*npoints*nbase, (size_t)npoints*nbase*sizeof(double), cudaMemcpyHostToDevice);
      init_nv[id] = 1;
    }
  }

  //******************************device data***********************************/
  double *vertices_d;

  /**************************allocate memory on device**************************/
  // global data
  vertices_d = NULL;
  cudaMalloc ((void**)&vertices_d, (size_t)nvertices*3*sizeof(double));

  cudaStat = cudaGetLastError();
  if (cudaStat != cudaSuccess) {
    printf ("device memory allocation failed: %s\n", cudaGetErrorString(cudaStat));
    return EXIT_FAILURE;
  }

  /********************************copy the data on host to device****************************************/
  cudaMemcpy(vertices_d, vertices, (size_t)nvertices*3*sizeof(double), cudaMemcpyHostToDevice);
  cudaMemcpy(gradWg_d[id], gradWg, (size_t)nvertices*3*sizeof(double), cudaMemcpyHostToDevice);
  cudaMemcpy(gradAg_d[id], gradAg, (size_t)nvertices*3*sizeof(double), cudaMemcpyHostToDevice);
  cudaMemcpy(gradVg_d[id], gradVg, (size_t)nvertices*3*sizeof(double), cudaMemcpyHostToDevice);
  cudaMemcpy(gradMg_d[id], gradMg, (size_t)nvertices*3*sizeof(double), cudaMemcpyHostToDevice);


  cudaStat = cudaGetLastError();
  if (cudaStat != cudaSuccess) {
    printf ("cudaMemcoy failed: %s \n", cudaGetErrorString(cudaStat));
    return EXIT_FAILURE;
  }

  // dimensions of the blocks and grids
  dim3 dimBlock(BLOCK_SIZE, BLOCK_SIZE);
  dim3 dimGrid(ceil(double(npoints)/dimBlock.x), ceil((double)nfaces/dimBlock.y));

  /****************************************compute the patch data*********************************************/
  computePatch<<<dimGrid, dimBlock>>>(bb_d[id], S_d[id], vertices_d, faces_d[id], nvertices, nfaces, npoints, nbase);
  cudaDeviceSynchronize();
  computePatch<<<dimGrid, dimBlock>>>(bv_d[id], Sv_d[id], vertices_d, faces_d[id], nvertices, nfaces, npoints, nbase);
  cudaDeviceSynchronize();
  computePatch<<<dimGrid, dimBlock>>>(bw_d[id], Sw_d[id], vertices_d, faces_d[id], nvertices, nfaces, npoints, nbase);
  cudaDeviceSynchronize();
  computePatch<<<dimGrid, dimBlock>>>(bvv_d[id], Svv_d[id], vertices_d, faces_d[id], nvertices, nfaces, npoints, nbase);
  cudaDeviceSynchronize();
  computePatch<<<dimGrid, dimBlock>>>(bvw_d[id], Svw_d[id], vertices_d, faces_d[id], nvertices, nfaces, npoints, nbase);
  cudaDeviceSynchronize();
  computePatch<<<dimGrid, dimBlock>>>(bww_d[id], Sww_d[id], vertices_d, faces_d[id], nvertices, nfaces, npoints, nbase);
  cudaDeviceSynchronize();
  cudaStat = cudaGetLastError();
  if (cudaStat != cudaSuccess)
  {
    printf("computePatch error: %s\n", cudaGetErrorString(cudaStat));
    return EXIT_FAILURE;
  }

  /**************************************compute WAVM and their gradients***************************************/
  WAVMGradients<<<dimGrid, dimBlock>>>(bb_d[id], bv_d[id], bw_d[id], bvv_d[id], bvw_d[id], bww_d[id], S_d[id], Sv_d[id], Sw_d[id], Svv_d[id], Svw_d[id], Sww_d[id],
      AreaE_d[id], gradAl_d[id], VolE_d[id], gradVl_d[id], M_d[id], gradMl_d[id], W_d[id], gradWl_d[id], nfaces, npoints, nbase);
  cudaDeviceSynchronize();
  cudaStat = cudaGetLastError();
  if (cudaStat != cudaSuccess)
  {
    printf("WAVMGradients error: %s\n", cudaGetErrorString(cudaStat));
    return EXIT_FAILURE;
  }

  /******************************sum up gradients over all quardature points for each face*******************************/
  int status;
  status = sumEachFace(W_d[id], AreaE_d[id], VolE_d[id], M_d[id], gradWl_d[id], gradAl_d[id], gradVl_d[id], gradMl_d[id], QuadWeight, nfaces, nbase, npoints);
  if (status != EXIT_SUCCESS) {
    printf ("sumEachFace failed!");
    return EXIT_FAILURE;
  }


  /*****************compute the gradients w.r.t. the global control data (convert local gradients to global gradients********************/
  SumGradL2G<<<(int)ceil((double)nfaces/256), 256>>>(gradWg_d[id], gradAg_d[id], gradVg_d[id], gradMg_d[id],
      gradWl_d[id], gradAl_d[id], gradVl_d[id], gradMl_d[id], faces_d[id], nfaces, nbase, nvertices);
  cudaDeviceSynchronize();
  cudaStat = cudaGetLastError();
  if (cudaStat != cudaSuccess)
  {
    printf("SumGradL2G error: %s\n", cudaGetErrorString(cudaStat));
    return EXIT_FAILURE;
  }
  cudaMemcpy(gradWg, gradWg_d[id], (size_t)nvertices*3*sizeof(double), cudaMemcpyDeviceToHost);
  cudaMemcpy(gradAg, gradAg_d[id], (size_t)nvertices*3*sizeof(double), cudaMemcpyDeviceToHost);
  cudaMemcpy(gradVg, gradVg_d[id], (size_t)nvertices*3*sizeof(double), cudaMemcpyDeviceToHost);
  cudaMemcpy(gradMg, gradMg_d[id], (size_t)nvertices*3*sizeof(double), cudaMemcpyDeviceToHost);

  cudaStat = cudaGetLastError();
  if (cudaStat != cudaSuccess)
  {
    printf("cudaMemecpy error: %s\n", cudaGetErrorString(cudaStat));
    return EXIT_FAILURE;
  }

  //printf("It takes %f s to calculate the gradients of WAVM w.r.t. the global data.\n",(double)(end - start)/CLOCKS_PER_SEC);

  /*********************************add up WAVM for all faces in parallel*****************************/
  double W_temp, A_temp, Vol_temp, M_temp;
  sumWAVM(W_d[id], AreaE_d[id], VolE_d[id], M_d[id], W_temp, A_temp, Vol_temp, M_temp, (size_t)nfaces);
  W += W_temp;
  A += A_temp;
  Vol += Vol_temp;
  M += M_temp;

  // Free host and device memory
  cudaFree(vertices_d);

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

// calculate the integrands of A,V, M, W at every face at every quadrature points
// as well as their gradients w.r.t. the local control vertices
__global__ void WAVMGradients(double bb[], double bv[], double bw[], double bvv[], double bvw[], double bww[],
    double S[], double Sv[], double Sw[], double Svv[], double Svw[], double Sww[],
    double AreaE[], double gradAreaE[], double VolE[], double gradVolE[],
    double M[], double gradM[], double W[], double gradW[],
    int nfaces, int npoints, int nbase)
{
  // find out where I am
  int point_number=blockIdx.x * blockDim.x + threadIdx.x;
  if(point_number >= npoints) return;
  int face_number=blockIdx.y * blockDim.y + threadIdx.y;
  if(face_number >= nfaces) return;

  // get the patch data
  double n1[3], S1[3], Sv1[3], Sw1[3], Svv1[3], Svw1[3], Sww1[3];
  for (int i=0; i<3; i++)
  {
    S1[i]=S[IDX3D(face_number, i, point_number, nfaces, 3)];
    Sv1[i]=Sv[IDX3D(face_number, i, point_number, nfaces, 3)];
    Sw1[i]=Sw[IDX3D(face_number, i, point_number, nfaces, 3)];
    Svv1[i]=Svv[IDX3D(face_number, i, point_number, nfaces, 3)];
    Svw1[i]=Svw[IDX3D(face_number, i, point_number, nfaces, 3)];
    Sww1[i]=Sww[IDX3D(face_number, i, point_number, nfaces, 3)];
  }

  // compute the cross product(the normal vector)
  n1[0] = Sv1[1]*Sw1[2] - Sw1[1]*Sv1[2];
  n1[1] = -Sv1[0]*Sw1[2] + Sw1[0]*Sv1[2];
  n1[2] = Sv1[0]*Sw1[1] - Sw1[0]*Sv1[1];

  // compute the area element and volume element
  double n_norm = sqrt(n1[0]*n1[0] + n1[1]*n1[1] + n1[2]*n1[2]);
  AreaE[IDX2D(face_number, point_number, nfaces)] = n_norm;
  double Vol =(S1[0]*n1[0] + S1[1]*n1[1] + S1[2]*n1[2])/3; //or Vol = S1[0]*n[0]; (Divergence Theorem)
  VolE[IDX2D(face_number, point_number, nfaces)] = Vol;

  // compute the first and second fundamental form
  double E = Sv1[0]*Sv1[0]+Sv1[1]*Sv1[1]+Sv1[2]*Sv1[2];
  double F = Sv1[0]*Sw1[0]+Sv1[1]*Sw1[1]+Sv1[2]*Sw1[2];
  double G = Sw1[0]*Sw1[0]+Sw1[1]*Sw1[1]+Sw1[2]*Sw1[2];
  double e = Svv1[0]*n1[0]+Svv1[1]*n1[1]+Svv1[2]*n1[2];
  double f = Svw1[0]*n1[0]+Svw1[1]*n1[1]+Svw1[2]*n1[2];
  double g = Sww1[0]*n1[0]+Sww1[1]*n1[1]+Sww1[2]*n1[2];

  double top = e*G-2*f*F+g*E;
  double bottom = 2*(E*G-F*F);

  // compute M and W
  double M1 = top/bottom;
  M[IDX2D(face_number, point_number, nfaces)] = M1;
  double W1 = M1*M1/n_norm;
  W[IDX2D(face_number, point_number, nfaces)] = W1;

  double gradTemp;
  double grad_n_x[3], grad_n_y[3], grad_n_z[3];
  double grad_E[3], grad_F[3], grad_G[3], grad_e[3], grad_f[3], grad_g[3];
  double grad_top[3], grad_bottom[3], grad_M[3], grad_W[3];
  for (int i=0; i<nbase; i++)
  {
    // get the basis data
    double b1 = bb[IDX2D(point_number, i, npoints)];
    double bv1 = bv[IDX2D(point_number, i, npoints)];
    double bw1 = bw[IDX2D(point_number, i, npoints)];
    double bvv1 = bvv[IDX2D(point_number, i, npoints)];
    double bvw1 = bvw[IDX2D(point_number, i, npoints)];
    double bww1 = bww[IDX2D(point_number, i, npoints)];

    //compute the gradients of the three coordinates of the normal vector
    grad_n_x[0] = 0;
    grad_n_x[1] = bv1*Sw1[2] - bw1*Sv1[2];
    grad_n_x[2] = bw1*Sv1[1] - bv1*Sw1[1];
    grad_n_y[0]= -grad_n_x[1];
    grad_n_y[1] = 0;
    grad_n_y[2] = -bw1*Sv1[0] + bv1*Sw1[0];
    grad_n_z[0] = -grad_n_x[2];
    grad_n_z[1] = -grad_n_y[2];
    grad_n_z[2] = 0;

    for (int j=0; j<3; j++)
    {
      // compute the gradients of the area element
      gradTemp = (n1[0]*grad_n_x[j] + n1[1]*grad_n_y[j] +
          n1[2]*grad_n_z[j])/sqrt(n1[0]*n1[0] + n1[1]*n1[1] + n1[2]*n1[2]);
      gradAreaE[IDX4D(face_number, i, j, point_number, nfaces, nbase, 3)] = gradTemp;

      //compute the gradients of the volume element
      gradTemp = (b1*n1[j]+S1[0]*grad_n_x[j]+S1[1]*grad_n_y[j]+S1[2]*grad_n_z[j])/3;
      gradVolE[IDX4D(face_number, i, j, point_number, nfaces, nbase, 3)] = gradTemp;
      // compute the gradients of the first and second fundamental form
      grad_E[j] = 2*bv1*Sv1[j];
      grad_F[j] = bv1*Sw1[j]+bw1*Sv1[j];
      grad_G[j] = 2*bw1*Sw1[j];
      grad_e[j] = bvv1*n1[j]+Svv1[0]*grad_n_x[j]+Svv1[1]*grad_n_y[j]+Svv1[2]*grad_n_z[j];
      grad_f[j] = bvw1*n1[j]+Svw1[0]*grad_n_x[j]+Svw1[1]*grad_n_y[j]+Svw1[2]*grad_n_z[j];
      grad_g[j] = bww1*n1[j]+Sww1[0]*grad_n_x[j]+Sww1[1]*grad_n_y[j]+Sww1[2]*grad_n_z[j];

      // compute the gradients of M and W
      grad_top[j] = e*grad_G[j]+grad_e[j]*G-2*(f*grad_F[j]+grad_f[j]*F)+g*grad_E[j]+grad_g[j]*E;
      grad_bottom[j] = 2*( (E*grad_G[j]+grad_E[j]*G) - 2*F*grad_F[j]);
      grad_M[j] = (grad_top[j]*bottom - top*grad_bottom[j])/(bottom*bottom);
      gradM[IDX4D(face_number, i, j, point_number, nfaces, nbase, 3)] = grad_M[j];
      double grad_nnorm = gradAreaE[IDX4D(face_number, i, j, point_number, nfaces, nbase, 3)];
      grad_W[j] = (2*M1*grad_M[j]*n_norm-M1*M1*grad_nnorm)/(n_norm*n_norm);
      gradW[IDX4D(face_number, i, j, point_number, nfaces, nbase, 3)] = grad_W[j];
    }
  }
}

// creat a constant array
__global__ void initArray(double *arr, size_t length, double val) {
  int idx = blockIdx.x * blockDim.x + threadIdx.x;
  if(idx >= length) return;
  arr[idx] = val;
}

//sum up the gradients at all quadrature points for each face
int sumEachFace(double *W_d, double *AreaE_d, double *VolE_d, double *M_d, double *gradW_d, double *gradAreaE_d,
    double*gradVolE_d, double *gradM_d, double *QuadWeight, size_t nfaces, size_t nbase, size_t npoints)
{
  double *QuadWeight_d = NULL;
  cudaMalloc ((void**)&QuadWeight_d, (size_t)npoints*sizeof(double));
  cudaMemcpy(QuadWeight_d, QuadWeight, (size_t)npoints*sizeof(double), cudaMemcpyHostToDevice);

  // sum up WAVM over the quadrature points of each face
  cublasHandle_t handle;
  cublasStatus_t stat;
  double alpha = 1;
  double beta = 0;
  stat = cublasCreate(&handle);
  stat = cublasDgemv(handle, CUBLAS_OP_N, nfaces,npoints, &alpha, W_d, nfaces, QuadWeight_d, 1, &beta, W_d, 1);
  if (stat != CUBLAS_STATUS_SUCCESS) {
    printf ("Summing up WAVM for each face failed");
    return EXIT_FAILURE;
  }
  stat = cublasDgemv(handle, CUBLAS_OP_N, nfaces,npoints, &alpha, AreaE_d, nfaces, QuadWeight_d, 1, &beta, AreaE_d, 1);
  if (stat != CUBLAS_STATUS_SUCCESS) {
    printf ("Summing up WAVM for each face failed");
    return EXIT_FAILURE;
  }
  stat = cublasDgemv(handle, CUBLAS_OP_N, nfaces,npoints, &alpha, VolE_d, nfaces, QuadWeight_d, 1, &beta, VolE_d, 1);
  if (stat != CUBLAS_STATUS_SUCCESS) {
    printf ("Summing up WAVM for each face failed");
    return EXIT_FAILURE;
  }
  stat = cublasDgemv(handle, CUBLAS_OP_N, nfaces,npoints, &alpha, M_d, nfaces, QuadWeight_d, 1, &beta, M_d, 1);
  if (stat != CUBLAS_STATUS_SUCCESS) {
    printf ("Summing up WAVM for each face failed");
    return EXIT_FAILURE;
  }

  // sum up the gradiens of WAVM over the quadrature points of each face
  stat = cublasDgemv(handle, CUBLAS_OP_N, nfaces*nbase*3,npoints, &alpha, gradW_d, nfaces*nbase*3, QuadWeight_d, 1, &beta, gradW_d, 1);
  if (stat != CUBLAS_STATUS_SUCCESS) {
    printf ("Summing up the gradients of WAVM for each face failed");
    return EXIT_FAILURE;
  }
  stat = cublasDgemv(handle, CUBLAS_OP_N, nfaces*nbase*3,npoints, &alpha, gradAreaE_d, nfaces*nbase*3, QuadWeight_d, 1, &beta, gradAreaE_d, 1);
  if (stat != CUBLAS_STATUS_SUCCESS) {
    printf ("Summing up the gradients of WAVM for each face failed");
    return EXIT_FAILURE;
  }
  stat = cublasDgemv(handle, CUBLAS_OP_N, nfaces*nbase*3,npoints, &alpha, gradVolE_d, nfaces*nbase*3, QuadWeight_d, 1, &beta, gradVolE_d, 1);
  if (stat != CUBLAS_STATUS_SUCCESS) {
    printf ("Summing up the gradients of WAVM for each face failed");
    return EXIT_FAILURE;
  }
  stat = cublasDgemv(handle, CUBLAS_OP_N, nfaces*nbase*3,npoints, &alpha, gradM_d, nfaces*nbase*3, QuadWeight_d, 1, &beta, gradM_d, 1);
  if (stat != CUBLAS_STATUS_SUCCESS) {
    printf ("Summing up the gradients of WAVM for each face failed");
    return EXIT_FAILURE;
  }

  cudaFree(QuadWeight_d);
  cublasDestroy(handle);
  return EXIT_SUCCESS;
}

__device__ double MyAtomicAdd(double* address, double val) { 
    unsigned long long int* address_as_ull = (unsigned long long int*)address; 
    unsigned long long int old = *address_as_ull, assumed;

    do { assumed = old; 
         old = atomicCAS(address_as_ull, assumed, __double_as_longlong(val + __longlong_as_double(assumed))); 
    } while (assumed != old);
    
    return __longlong_as_double(old);
}

// sum up the local gradients for all regular faces
__global__ void SumGradL2G(double *gradWg, double *gradAg, double *gradVg, double *gradMg,
    double *gradWl, double *gradAl, double *gradVl, double *gradMl,
    int *faces, size_t nfaces, size_t nbase, size_t nvertices)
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
      tempGrad = gradWl[IDX3D(face_number,j,k,nfaces,nbase)];
      MyAtomicAdd(&gradWg[IDX2D(vertex_number,k, nvertices)], tempGrad);

      tempGrad = gradAl[IDX3D(face_number,j,k,nfaces,nbase)];
      MyAtomicAdd(&gradAg[IDX2D(vertex_number,k, nvertices)], tempGrad);

      tempGrad = gradVl[IDX3D(face_number,j,k,nfaces,nbase)];
      MyAtomicAdd(&gradVg[IDX2D(vertex_number,k, nvertices)], tempGrad);

      tempGrad = gradMl[IDX3D(face_number,j,k,nfaces,nbase)];
      MyAtomicAdd(&gradMg[IDX2D(vertex_number,k, nvertices)], tempGrad);
    }
  }
}

// sum up WAVM over all faces
int sumWAVM(double *W_d, double *A_d, double *Vol_d, double *M_d, double &W, double &A, double &Vol, double &M, size_t N)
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
  double *W1, * A1, *Vol1, *M1;
  cudaMalloc((void **)&W1, (size_t)1*sizeof(double));
  cudaMalloc((void **)&A1, (size_t)1*sizeof(double));
  cudaMalloc((void **)&Vol1, (size_t)1*sizeof(double));
  cudaMalloc((void **)&M1, (size_t)1*sizeof(double));

  cublasHandle_t handle;
  cublasStatus_t stat;
  double alpha = 1;
  double beta = 0;
  stat = cublasCreate(&handle);
  stat = cublasDgemv(handle, CUBLAS_OP_N, 1,N, &alpha, W_d, 1, ones, 1, &beta, W1, 1);
  if (stat != CUBLAS_STATUS_SUCCESS) {
    printf ("Array summation failed");
    return EXIT_FAILURE;
  }
  stat = cublasDgemv(handle, CUBLAS_OP_N, 1,N, &alpha, A_d, 1, ones, 1, &beta, A1, 1);
  if (stat != CUBLAS_STATUS_SUCCESS) {
    printf ("Array summation failed");
    return EXIT_FAILURE;
  }
  stat = cublasDgemv(handle, CUBLAS_OP_N, 1,N, &alpha, Vol_d, 1, ones, 1, &beta, Vol1, 1);
  if (stat != CUBLAS_STATUS_SUCCESS) {
    printf ("Array summation failed");
    return EXIT_FAILURE;
  }
  stat = cublasDgemv(handle, CUBLAS_OP_N, 1,N, &alpha, M_d, 1, ones, 1, &beta, M1, 1);
  if (stat != CUBLAS_STATUS_SUCCESS) {
    printf ("Array summation failed");
    return EXIT_FAILURE;
  }

  cudaMemcpy(&W, W1, sizeof(double), cudaMemcpyDeviceToHost);
  cudaMemcpy(&A, A1, sizeof(double), cudaMemcpyDeviceToHost);
  cudaMemcpy(&Vol, Vol1, sizeof(double), cudaMemcpyDeviceToHost);
  cudaMemcpy(&M, M1, sizeof(double), cudaMemcpyDeviceToHost);

  cudaFree(ones);
  cudaFree(W1);
  cudaFree(A1);
  cudaFree(Vol1);
  cudaFree(M1);
  cublasDestroy(handle);
  return EXIT_SUCCESS;
}

void mexFunction( int nlhs, mxArray *plhs[],int nrhs, const mxArray *prhs[])
{
  double W, A, Vol, M;
  double *gradW, *gradA, *gradV, *gradM;
  int *faces;
  double *base, *vertices, *QuadWeight;
  int nvertices, nfaces, dim, npoints, nbase;

  /*  check for the number of input  and output*/
  if (nlhs !=8)
    mexErrMsgIdAndTxt("MATLAB:", "Invalid Input");
  if (nrhs == 2) {
    cleanUp();
    initialized = 0;
  }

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

  plhs[4] = mxCreateDoubleMatrix (nvertices, dim, mxREAL);
  gradW = mxGetPr(plhs[4]);
  plhs[5] = mxCreateDoubleMatrix (nvertices, dim, mxREAL);
  gradA = mxGetPr(plhs[5]);
  plhs[6] = mxCreateDoubleMatrix (nvertices, dim, mxREAL);
  gradV = mxGetPr(plhs[6]);
  plhs[7] = mxCreateDoubleMatrix (nvertices, dim, mxREAL);
  gradM = mxGetPr(plhs[7]);

  W = 0;
  A = 0;
  Vol = 0;
  M = 0;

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
      ComputeWAVM(W, A, Vol, M, gradW, gradA, gradV, gradM, vertices, faces+maxnf*nbase*face_BlockIdx, base,
          QuadWeight, nvertices, face_BlockSize, maxnf, face_BlockIdx, npoints, nbase, i);
    }
  }
  initialized = 1;

  // if V or M is negative, change the sign
  cudaError_t cudaStat;
  cublasHandle_t handle;
  cublasCreate(&handle);
  double alpha = -1;

  /* device data */
  double *gradM_d;
  M = -M;
  gradM_d = NULL;
  cudaMalloc((void**)&gradM_d, (size_t)nvertices*dim*sizeof(double));
  cudaMemcpy(gradM_d, gradM, (size_t)nvertices*dim*sizeof(double), cudaMemcpyHostToDevice);
  // multiply the gradient by -1
  cublasDscal(handle, nvertices*dim, &alpha, gradM_d, 1);
  cudaDeviceSynchronize();
  cudaStat = cudaGetLastError();
  if (cudaStat != cudaSuccess) {
    printf ("Failed at changing the sign of gradM");
  }
  cudaMemcpy(gradM, gradM_d, (size_t)nvertices*dim*sizeof(double), cudaMemcpyDeviceToHost);
  cudaFree(gradM_d);

  // set WAVM as outputs
  plhs[0] = mxCreateDoubleScalar(W);
  plhs[1] = mxCreateDoubleScalar(A);
  plhs[2] = mxCreateDoubleScalar(Vol);
  plhs[3] = mxCreateDoubleScalar(M);

  cublasDestroy(handle);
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
