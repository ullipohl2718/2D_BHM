#include <stdio.h>
#include <stdlib.h>
#include <lapacke.h>
#include <math.h>
#include <time.h>
#include <complex.h>

double norm_vector(double complex* v, int N){
double norm;
norm=0;
for(int i=0;i<N;i++){
    norm+= v[i]*conj(v[i]);
}
norm=sqrt(norm);
return norm;
}

double phase_complex(double complex c){
    double phase=atan(cimag(c)/creal(c));
return phase;
}

double modulus(double complex z){
double mod;
mod=sqrt(creal(z)*creal(z)+cimag(z)*cimag(z));
return mod;
}

double complex** scalmul(double complex** A, double complex a, int n){
    int i,j;
    for (i=0;i<n;i++){
        for (j=0;j<n;j++){ 
            A[i][j]=a*A[i][j];   
        }
    }
return A;
}

double complex** matmul(double complex** A, double complex** B, int n){
    int i,j,k;
    double complex** C=malloc(n*sizeof(double complex*));
    C[0]=malloc((n*n*sizeof(double complex)));
    for(i=0;i<n;i++){
        C[i]=&C[0][n*i];
    }
    for (i=0;i<n;i++){
        for (j=0;j<n;j++){ 
                C[i][j]=0;   
        }
    }
    for (i=0;i<n;i++){
        for (j=0;j<n;j++){ 
            for (k=0;k<n;k++){
                C[i][j]+=A[i][k]*B[k][j];
            }   
        }
    }
return C;
}

double complex trace2(double complex** A, double complex** B, int n){
    int i,j;
    double complex trace=0;
    for (i=0;i<n;i++){
        for (j=0;j<n;j++){ 
            trace+=A[i][j]*B[j][i]; 
        }
    }
return trace;
}
lapack_int matInv(double complex *A, unsigned n)
{
    int ipiv[n+1];
    lapack_int ret;

    ret =  LAPACKE_zgetrf(LAPACK_COL_MAJOR,
                          n,
                          n,
                          A,
                          n,
                          ipiv);

    if (ret !=0)
        return ret;


    ret = LAPACKE_zgetri(LAPACK_COL_MAJOR,
                       n,
                       A,
                       n,
                       ipiv);
    return ret;
}
double complex** mathexp(double complex** A, double* w,double complex** ExM, double complex** INVA, double complex **ExMd, int n){
    
    
    int lda = n;
    LAPACKE_zheev(LAPACK_ROW_MAJOR, 'V', 'L', n, A[0], lda,  w);
    for(int i=0;i<n;i++){
            for(int j=0;j<n;j++){
                if(i==j){ExMd[i][j]=exp(w[i]);}    
                else {ExMd[i][j]=0;}
                //printf("%g\n", ExMd[i][j]);
            }
    }

    for(int i=0;i<n;i++){    
            for(int j=0;j<n;j++){
                INVA[i][j]=A[i][j];
            }
    }

    matInv(INVA[0],n);

    for(int i=0;i<n;i++){
            for(int j=0;j<n;j++){
                for (int k=0;k<n;k++){
                    for (int l=0;l<n;l++){
                        ExM[i][j]+=A[i][k]*ExMd[k][l]*INVA[l][j];
                    }
                    
                }
            }
    } 
    
return ExM;
free(w);
}
double complex* sort_complex(double complex* a, int n){
  double h;
  for(int i = 0; (i + 1) < n ; i++) {
    if (creal(a[i + 1]) < creal(a[i])) {
      h = a[i];
      a[i] = a[i + 1];
      a[i + 1] = h;
      i = -1;
    }
  }
  return a;
}

double* sort_real(double* a, int n){
  double h;
  for(int i = 0; (i + 1) < n ; i++) {
    if (a[i + 1] < a[i]) {
      h = a[i];
      a[i] = a[i + 1];
      a[i + 1] = h;
      i = -1;
    }
  }
  return a;
}

double complex** matadd(double complex**A, double complex**B, int n){
   int i,j;
    double complex** C=malloc(n*sizeof(double complex*));
    C[0]=malloc((n*n*sizeof(double complex)));
    for(i=0;i<n;i++){
        C[i]=&C[0][n*i];
    }
    for (i=0;i<n;i++){
        for (j=0;j<n;j++){ 
            C[i][j]=A[i][j]+B[i][j];   
        }
    }
return C;
} 
double complex** matsub(double complex **A, double complex **B, int n){
   int i,j;
    double complex** C=malloc(n*sizeof(double complex*));
    C[0]=malloc((n*n*sizeof(double complex)));
    for(i=0;i<n;i++){
        C[i]=&C[0][n*i];
    }
    for (i=0;i<n;i++){
        for (j=0;j<n;j++){ 
                C[i][j]=0;   
        }
    }
    for (i=0;i<n;i++){
        for (j=0;j<n;j++){ 
            C[i][j]=A[i][j]-B[i][j];   
        }
    }
return C;
} 
double complex* diag(complex double** A, double complex* h, int n) {
        /* Locals */
        int N = n;
        int lda = n;
        int ldvl = n;
        int ldvr = n;
        int info;
        /* Local arrays */

        double complex w[N], vl[n*N], vr[n*N];
        //double complex* h=malloc(N*N*sizeof(double complex));

        /* Solve eigenproblem */
        info = LAPACKE_zgeev(LAPACK_ROW_MAJOR, 'V', 'V', n, A[0], lda, w, vl,
         ldvl, vr, ldvr );
        /* Check for convergence */
        if( info > 0 ) {
                printf( "The algorithm failed to compute eigenvalues.\n" );
                exit( 1 );
        }
        for(int i=0;i<n;i++){    
            for(int j=0;j<n;j++){
                A[i][j]=vr[j+i*n];
            }
    }
        for (int i=0;i<n;i++){
            h[i]=w[i];
            //if (creal(h[i])>0){printf("%g\n" ,creal(h[i]));} 
    }
    for (int i=0;i<n;i++){
        for (int j=0;j<n;j++){
         A[i][j]=vr[j+i*N];
        }
    }

    return h;
    //free(h);
}

double complex** matgexp(double complex** A, double complex* eigeng, double complex** ExM, double complex** INVA, int n){
    int N = n;
    int lda = n;
    int ldvl = n;
    int ldvr = n;
    /* Local arrays */

    double complex  vl[n*N], vr[n*N];
    
    double complex ExMD[N][N];

        /* Solve eigenproblem */
         LAPACKE_zgeev(LAPACK_ROW_MAJOR, 'V', 'V', n, A[0], lda, eigeng, vl,
         ldvl, vr, ldvr);

    for(int i=0;i<n;i++){
            for(int j=0;j<n;j++){
                if(i==j){ExMD[i][j]=cexp(eigeng[i]);}    
                else {ExMD[i][j]=0;}
            }
    }
    for(int i=0;i<n;i++){    
            for(int j=0;j<n;j++){
                A[i][j]=vr[j+i*n];
            }
    }
    for(int i=0;i<n;i++){    
            for(int j=0;j<n;j++){
                INVA[i][j]=A[i][j];
                //printf("(%d,%d): %g\n",i,j, creal(A[i][j]));
            }
    }

    matInv(INVA[0],n);

    for(int i=0;i<n;i++){
            for(int j=0;j<n;j++){
                ExM[i][j]=0;
                for (int k=0;k<n;k++){
                    for (int l=0;l<n;l++){
                        ExM[i][j]+=A[i][k]*ExMD[k][l]*INVA[l][j];
                    }
                    
                }
            }
    }     
return ExM;
}