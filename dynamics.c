#include "matrix2.h"
#include <gsl/gsl_sf_bessel.h>
#define pi (acos(-1))

double complex** H_BHM(double complex** H, double m, int z , double t , double U, int N, double complex alpha)
{
    for(int i=0;i<N;i++){
        for(int j=0;j<N;j++){
                if(i==j){H[i][j]=-i*m + (U/2)*i*(i-1);}
                else if(i==j-1){H[i][j]=(-1)*sqrt(j)*z*t*alpha;}
                else if(i==j+1){H[i][j]=(-1)*sqrt(i)*z*t*conj(alpha);}
                else{H[i][j]=0;}
        }
    }
    return H;
}


double str_function(double k1, double k2)\
{
    double f=0.5*(cos(k1)+cos(k2));
    return f;
}



double complex* GSE(double complex** H, double* w, double complex* HE, double complex** a, double** number,double m , int z, double t, double U, int N, double complex alpha0)
{
    double complex* alpha =malloc(2*sizeof(double complex)); 
    alpha[0]=alpha0;    
    double Eg,num;
    double diffE=1.0, diffn=1.0, Eg_old=1.0, n_old=1.0;
        
    for (int k=0;k<100000;k++){

        H=H_BHM(H,m,z,t,U,N,alpha[0]);
            
        int lda = N;
        LAPACKE_zheev(LAPACK_ROW_MAJOR, 'V', 'L', N, H[0], lda,  w);
        w=sort_real(w,N);
        Eg=w[0];
            
        alpha[0]=0;
        for(int i=0;i<N;i++){
            for(int j=0;j<N;j++){
                alpha[0] += H[i][0]* a[i][j]*H[j][0];
            }
        }

        num=0;
        for(int i=0;i<N;i++){
            for(int j=0;j<N;j++){
                num += H[i][0]* number[i][j]*H[j][0];
            }
        }
            
        diffE = fabs(Eg-Eg_old);
        Eg_old=Eg;
        diffn=fabs(num-n_old);
        n_old=num;

        if(diffE<1e-10 && diffn<1e-10){break;}
        else if(k==99999){printf("not converged...\n");}
    }
        
    for(int i=0;i<N;i++){  
         HE[i]=H[i][0];
    }
    HE[N]=Eg;
    HE[N+1]=alpha[0];
    HE[N+2]=num;
    return HE;
}

double ph_line_zero(double complex** H, double* w, double complex* HE, double complex** a, double** number, double m , int z, double t, double U, int N, double complex alpha0){
    double m0=m;
    for (int l=-100; l<100000; l++){
        m0=m+l*0.00001;
        HE=GSE(H,w,HE,a,number,m0,z,t,U,N,alpha0);
        double num=0;
        for(int i=0;i<N;i++){
            for(int j=0;j<N;j++){
            num += HE[i]* number[i][j]*HE[j];
            }
        }
        //printf("%g %g\n", m0, num);
        if(fabs(num-1)<10e-7){break;}
        if(fabs(num)>1.0+10e-8){printf("not density converged...\n"); break;}
        if(l==99999){printf("not converged...\n"); break;}
    }
return m0;
}


double complex** fluctuations(double complex** flm, double complex** H, double* w, double complex* HE,double complex** a, double** number, double complex alpha0, double t, double m, double U, double k1,double k2, int z, int N)
{
    double phi;
    double Ek=str_function(k1,k2);
    H=H_BHM(H,m,z,t,U,N,alpha0);
    HE=GSE(H,w,HE,a,number,m,z,t,U,N,alpha0);
    double complex Eg=HE[N];
    double complex f[N];
    for(int i=0;i<N;i++) f[i]=HE[i];

    phi=(conj(f[0])*f[1]+sqrt(2)*conj(f[1])*f[2]);
    flm[0][0]=z*t*Ek*f[1]*conj(f[1])+Eg;
    flm[0][1]=z*t*conj(phi)+sqrt(2.0)*z*t*conj(f[2])*f[1]*Ek; 
    flm[0][2]=flm[0][3]=0; 
    flm[0][4]=z*t*Ek*f[0]*f[1]; 
    flm[0][5]=z*t*Ek*sqrt(2.0)*f[1]*f[1];
    flm[1][0]=z*t*(phi+sqrt(2.0)*Ek*conj(f[1])*f[2]);
    flm[1][1]=z*t*Ek*(f[0]*conj(f[0])+2*f[2]*conj(f[2]))+m+Eg; 
    flm[1][2]=z*t*sqrt(2.0)*(conj(phi)+Ek*conj(f[1])*f[0]); 
    flm[1][3]=z*t*Ek*(f[0]*f[1]); 
    flm[1][4]=z*t*Ek*2.0*sqrt(2.0)*f[0]*f[2]; 
    flm[1][5]=z*t*2*Ek*f[1]*f[2];
    flm[2][0]=flm[2][5]=0; 
    flm[2][1]=z*t*sqrt(2)*(phi+conj(f[0])*f[1]*Ek); 
    flm[2][2]=z*t*2*Ek*f[1]*conj(f[1])+2*m-U+Eg; 
    flm[2][3]=z*t*Ek*sqrt(2)*f[1]*f[1]; 
    flm[2][4]=z*t*Ek*2*f[1]*f[2];
    flm[3][0]=flm[3][5]=0;
    flm[3][1]=-conj(f[0]*f[1])*z*t*Ek;
    flm[3][2]=-sqrt(2)*z*t*conj(f[1]*f[1])*Ek;
    flm[3][3]=-z*t*Ek*f[1]*conj(f[1])-Eg;
    flm[3][4]=-z*t*phi-sqrt(2)*z*t*conj(f[1])*f[2]*Ek;
    flm[4][0]=-z*t*Ek*conj(f[0])*f[1];
    flm[4][1]=-2.0*z*t*Ek*sqrt(2)*conj(f[0]*f[2]);
    flm[4][2]=-2.0*z*t*Ek*conj(f[1]*f[2]);
    flm[4][3]=-z*t*conj(phi)-z*t*Ek*sqrt(2)*conj(f[2])*f[1];
    flm[4][4]=-z*t*Ek*(f[0]*conj(f[0])+2*f[2]*conj(f[2]))-m-Eg;
    flm[4][5]=-sqrt(2)*z*t*(Ek*f[1]*conj(f[0])+phi);
    flm[5][0]=-sqrt(2)*z*t*Ek*conj(f[1]*f[1]);
    flm[5][1]=-2.0*t*z*Ek*conj(f[1]*f[2]);
    flm[5][2]=0;
    flm[5][3]=0;
    flm[5][4]=-z*t*sqrt(2)*(conj(phi)+Ek*conj(f[1])*f[0]);
    flm[5][5]=-2.0*z*t*Ek*f[1]*conj(f[1])-2.0*m+U-Eg;


    for (int i=3;i<6;i++){
        for(int j=0;j<6;j++){
            //flm[i][j]=flm[i][j]*(-1.);
        }
    }
    return flm;
}

void derivs(double x, double complex** flm, double complex y[], double complex dydx[], int n)
{
    int N=3;
    for(int i=0;i<N;i++){
        dydx[i]=0;
        dydx[i+N]=0;
        for(int j=0;j<2*N;j++){
            dydx[i]+=I*flm[i][j]*y[j];
            dydx[i+N]+=I*flm[i+N][j]*y[j];
        }
    }
}

void derivs2(double x, double complex** flm, double complex y[], double complex dydx[], int n)
{
    int N=3;
    for(int i=0;i<N;i++){
        dydx[i]=0;
        dydx[i+N]=0;
        for(int j=0;j<2*N;j++){
            dydx[i]+=-I*flm[i][j]*y[j];
            dydx[i+N]+=-I*flm[i+N][j]*y[j];
        }
    }
}

void rk4(double complex** flm, double complex y[], double complex dydx[], int n, double x, double h, double complex yout[],
	void (*derivs)(double, double complex** flm, double complex [], double complex [], int n))
{
	int i;
	float xh,hh,h6;
    double complex dym[n], dyt[n],yt[n];

	hh=h*0.5;
	h6=h/6.0;
	xh=x+hh;
	for (i=0;i<n;i++) yt[i]=y[i]+hh*dydx[i];
	(*derivs)(xh,flm,yt,dyt,n);
	for (i=0;i<n;i++) yt[i]=y[i]+hh*dyt[i];
	(*derivs)(xh,flm,yt,dym,n);
	for (i=0;i<n;i++) {
		yt[i]=y[i]+h*dym[i];
		dym[i] += dyt[i];
	}
	(*derivs)(x+h,flm,yt,dyt,n);
	for (i=0;i<n;i++)
		yout[i]=y[i]+h6*(dydx[i]+dyt[i]+2.0*dym[i]);
}



void dynamics(double complex** flm,double complex* dispersions, double complex** H, double* w, double complex* HE,double complex** a, double** number, double complex alpha0, double t, double m, double U, double k1,double k2, int z, int N)
{	
    FILE *realtime;
    realtime=fopen("data/timeEV.dat","w");
    double dt=0.001, eps=0.1;
    double complex x=1.0, dalpha=0.0;
    double complex *y = malloc(2*N*sizeof(double complex));
    double complex *y2 = malloc(2*N*sizeof(double complex));
    double complex *dydx = malloc(2*N*sizeof(double complex));
    double complex *dydx2 = malloc(2*N*sizeof(double complex));
    double complex *yout = malloc(2*N*sizeof(double complex));
    double complex *yout2 = malloc(2*N*sizeof(double complex));
    double complex alpha;
    alpha0=GSE(H,w,HE,a,number,m,z,t,U,N,alpha0)[N+1];
    printf("%g\n", creal(alpha0));

    //prepare initial states 

    flm=fluctuations(flm,H,w,HE,a,number,alpha0,t,m,U,k1,k2,z,N);
    dispersions=diagret(flm,dispersions,2*N);

    for(int i=0;i<N;i++){
        y[i] = eps * (flm[i+N][0]+flm[i][1]);
        y[i+N]=  eps * (flm[i+N][1]+flm[i][0]);
        y2[i] = eps * (flm[i+N][0]+flm[i][1]);
        y2[i+N]=  eps * (flm[i+N][1]+flm[i][0]);
    }

    //normalize initial state
    double norm=norm_vector(y,2*N);
    for(int i=0;i<2*N;i++){
       y[i] =y[i]/norm;
       y2[i] =y2[i]/norm;
    }
	

    //matrix for rhs of DE
    flm=fluctuations(flm,H,w,HE,a,number,alpha0,t,m,U,k1,k2,z,N);

    derivs(x,flm,y,dydx,N);
    //time-evolve
	for (int i=0;i<200000;i++){
        float time = dt*i;

        derivs(x,flm,y,dydx,N);
		rk4(flm,y,dydx,2*N,x,dt,yout,derivs);

        for (int j=0;j<2*N;j++){
            y[j]=yout[j];
        }

        derivs2(x,flm,y2,dydx2,N);
		rk4(flm,y2,dydx2,2*N,x,dt,yout2,derivs2);

        for (int j=0;j<2*N;j++){
            y2[j]=yout2[j];
        }
        dalpha=y[3]*HE[1]+sqrt(2)*y[4]*HE[2]+HE[0]*y[1]+sqrt(2)*HE[1]*y[2];
        double complex dalpha2=y2[3]*HE[1]+sqrt(2)*y2[4]*HE[2]+HE[0]*y2[1]+sqrt(2)*HE[1]*y2[2];
        dalpha = dalpha + dalpha2;
        double energy=dalpha*conj(alpha)+alpha*conj(dalpha);
        fprintf(realtime,"%g %g %g %g %g %g\n", time, creal(dalpha),cimag(dalpha), energy, modulus(dalpha), phase_complex(dalpha));
        //fprintf(realtime,"%g %g %g\n", time, creal(y[4]),cimag(y[4]));
	}

free(y);
free(dydx);
free(yout);
fclose(realtime);
}

void dispersion(double complex** flm,double complex* dispersions, double complex** H, double* w, double complex* HE,double complex** a, double** number, double complex alpha0, double t, double m, double U, double k1,double k2, int z, int N)
{    
    FILE *modes;
    modes=fopen("data/coll_modes.dat", "w");
    for(int j=0;j<30;j++){
        k1=k2=pi/30*j;
        flm=fluctuations(flm,H,w,HE,a,number,alpha0,t,m,U,k1,k2,z,N);
        dispersions=diagret(flm,dispersions,2*N);
        //eigeng=sort_complex(eigeng,2*N);
        fprintf(modes,"%g %g %g %g %g %g %g %g\n",k1, k2, creal(dispersions[2*N-2]),creal(dispersions[2*N-1]),creal(dispersions[2*N-3]),creal(dispersions[2*N-4]),creal(dispersions[2*N-5]),creal(dispersions[2*N-6]));
        printf("%g %g %g %g\n",k1,k2, creal(dispersions[2*N-1]),creal(dispersions[2*N-2]));
    }
    fprintf(modes,"\n");
    fclose(modes);
}

int main(){
int n=2; 
int N=n+1;
double* w=malloc(N*sizeof(double));
double complex* eigeng=malloc(2*N*sizeof(double complex));
double complex* HE=malloc((N+3)*sizeof(double complex));
double complex** H0=malloc(N*sizeof(double complex*));
double complex** flm=malloc(2*N*sizeof(double complex*));
H0[0]=malloc(N*N*sizeof(double complex));
flm[0]=malloc(4*N*N*sizeof(double complex));
double** number=malloc(N*sizeof(double*));
number[0]=malloc(N*N*sizeof(double));
double complex** a=malloc(N*sizeof(double complex*));
a[0]=malloc(N*N*sizeof(double complex));
for(int i=0;i<N;i++){
    H0[i]=&H0[0][N*i];
    number[i]=&number[0][N*i];
    a[i]=&a[0][N*i];
}
for(int i=0;i<2*N;i++){
    flm[i]=&flm[0][2*N*i];
}

for(int i=0;i<N;i++){
        for(int j=0;j<N;j++){
            if(i==j){number[i][j]=j; a[i][j]=0;}
            else if(i==j-1){number[i][j]=0; a[i][j]=sqrt(j); }
			else{number[i][j]=0; a[i][j]=0;}
        }
}


double complex alpha0 = 1.0;   
double m=0.5;
double U=1.0;
double k1,k2;
int z=4;
double t=0.1;

k1=k2=0.1;

dynamics(flm,eigeng,H0,w,HE,a,number,alpha0,t,m,U,k1,k2,z,N);

dispersion(flm,eigeng,H0,w,HE,a,number,alpha0,t,m,U,k1,k2,z,N);



free(number[0]);
free(number);
free (a[0]);
free (a);

return(0);
}