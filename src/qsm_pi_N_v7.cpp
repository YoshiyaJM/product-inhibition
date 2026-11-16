//quasi-species model with product inhibition (L+1 variables)
//without approximation (see appendix in the manuscript..
//
// Nondimensionalization used in this code:
//   time unit          = 1/k_p, where k_p is the baseline replication rate [1/time]
//   concentration unit = chi, the fixed total template concentration [concentration]
//   fitness f(i)       = dimensionless relative fitness (f0=1, f1=0.1)
//   const_kf           = k_f * chi / k_p  (dimensionless)
//   const_kr           = k_r / k_p        (dimensionless)
// Thus const_kr >> const_kf corresponds physically to k_r >> k_f * chi.
// Build (Linux/macOS with GSL installed):
//   g++ qsm_pi_N_v7.cpp -O3 -std=c++17 -lgsl -lgslcblas -lm -o qsm_pi_N_v7
// No Eigen or SFMT dependency is required.


#include <iostream>
#include <fstream>
#include <sstream>
#include <string>
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <random>
#include <vector>
#include <limits>

#include <gsl/gsl_vector.h>
#include <gsl/gsl_multiroots.h>

using namespace std;

typedef unsigned long long ULL;

std::mt19937_64 rng;
std::uniform_real_distribution<double> uniform01(0.0, 1.0);

int seed;

double h;

int max_length;
double const_kf, const_kr;
double const_chi;
double const_mrate;

double err_erg;

double **mat_omega;
double **mat_omega_dagger;

double *rep_rate;

double **omega, **omega_dagger, **domega,**domega_dagger;

double maxtime ;
double interval;

int init_seq;

int sim_type_flag;
int print_type_flag;

int dim;
int nspe;

double second_fitness = 1.0;


inline void func( double , double*, double*);


uintmax_t combination(unsigned int n, unsigned int r) {
    if ( r * 2 > n ) r = n - r;
    uintmax_t dividend = 1;
    uintmax_t divisor  = 1;
    for ( unsigned int i = 1; i <= r; ++i ) {
        dividend *= (n-i+1);
        divisor  *= i;
    }
    return dividend / divisor;
}

ULL bitmirror64(ULL n, int l){
    n = (n >> 32LLU) | (n << 32LLU);
    n = ( ( (n&0x0000ffff0000ffff)<<16LLU ) | ((n&0xffff0000ffff0000) >> 16LLU) );
    n = (((n & 0x00ff00ff00ff00ff)<<8LLU)  | ((n & 0xff00ff00ff00ff00)>> 8LLU) );
    n = (((n & 0x0f0f0f0f0f0f0f0f)<<4LLU)  | ((n & 0xf0f0f0f0f0f0f0f0)>> 4LLU) );
    n = (((n & 0x3333333333333333)<<2LLU)  | ((n & 0xcccccccccccccccc)>> 2LLU) );
    n = (((n & 0x5555555555555555)<<1LLU)  | ((n & 0xaaaaaaaaaaaaaaaa)>> 1LLU) );
    
    return n >> (64 - l);
}

inline double urd(){
    return uniform01(rng);
}

inline int idx (ULL s) {
    return  s;
}

inline int idx_cmp (ULL s, ULL t) {
    return  (1<<max_length) + (1<<max_length)*(s) + t;
}

double average(double *x, int n){
    double sum=0;
    for(int i=0;i<n;i++)
        sum += x[i];
    sum/=n;
    
    return sum;
}

double standard_deviation(double *x, int n, double a){
    double sum=0;
    for(int i=0;i<n;i++)
        sum+=(x[i]-a)*(x[i]-a);
    sum/=n;
    
    return sqrt(sum);
}

double gauss(){
    static int sw = 0;
    static double t,uu;
    
    if(sw == 0){
        sw = 1;
        t = sqrt(-2 * log(1 - urd()));
        uu = 2 * M_PI * urd();
        return t * cos(uu);
    }else{
        sw = 0;
        return t * sin(uu);
    }
}


inline int overlap (ULL a, ULL b) { // If a == b , then return is max_length
    int sum = 0;
    
    for (int i = 0; i < max_length; ++i) {
        sum += ((a%2) == (b%2));
        
        a = a >> 1;
        b = b >> 1;
    }
    
    return sum;
}

inline int ark(double *x, double *t, double *h, double *k1, double *k2, double *k3, double *k4, double *k5, double *k6, double *k7, double *yk0,double *yk1,double *yk2, double *yk3, double *yk4, double *yk5, double *yk6, double *err){
    double hmin = 1e-6,hmax = 1e-2;
    double eps = 1e-8;

    //double k1[dim],k2[dim],k3[dim],k4[dim],k5[dim],k6[dim],k7[dim];
    const double a2=1.0L/ 5,b21= 1.0L/ 5;
    const double a3=3.0L/10,b31= 3.0L/ 40,b32= 9.0L/ 40;
    const double a4=4.0L/ 5,b41= 44.0L/ 45,b42= -56.0L/ 15,b43= 32.0L/ 9;
    const double a5=8.0L/ 9,b51=19372.0L/ 6561,b52=-25360.0L/2187,b53=64448.0L/ 6561,b54=-212.0L/ 729;
    const double a6=1.0L ,b61= 9017.0L/ 3168,b62= -355.0L/ 33,b63=46732.0L/ 5247,b64= 49.0L/ 176,b65= -5103.0L/ 18656;
    const double a7=1.0L ,b71= 35.0L/ 384, b73= 500.0L/ 1113,b74= 125.0L/ 192,b75= -2187.0L/ 6784,b76= 11.0L/ 84;
    double c1= 35.0L/ 384, c3= 500.0L/ 1113, c4= 125.0L/ 192, c5= -2187.0L/ 6784, c6= 11.0L/ 84;
    //long double d1= 5179.0L/57600, d3= 7571.0L/16695, d4= 393.0L/ 640, d5=-92097.0L/339200, d6=187.0L/2100,d7= 1.0L/40;
    double e1= 71.0L/57600, e3= -71.0L/16695, e4= 71.0L/1920, e5=-17253.0L/339200, e6= 22.0L/ 525,e7=-1.0L/40;
    double tk0 ,tk1 ,tk2 ,tk3 ,tk4 ,tk5 ,tk6;
    //double yk0[dim],yk1[dim],yk2[dim],yk3[dim],yk4[dim],yk5[dim],yk6[dim];

    tk0= *t;
    for(int i=0;i<dim;i++)
        yk0[i]=x[i];
    func(tk0,yk0,k1);
    for(int i=0;i<dim;i++)
        k1[i]*= *h;
    tk1= *t+a2* *h;
    for(int i=0;i<dim;i++)
        yk1[i]=x[i] + b21*k1[i];
    func(tk1,yk1,k2);
    for(int i=0;i<dim;i++)
        k2[i]*= *h;
    tk2= *t+a3* *h;
    for(int i=0;i<dim;i++)
        yk2[i]=x[i] + b31*k1[i] + b32*k2[i];
    func(tk2,yk2,k3);
    for(int i=0;i<dim;i++)
        k3[i]*= *h;
    tk3= *t+a4* *h;
    for(int i=0;i<dim;i++)
        yk3[i]=x[i] + b41*k1[i] + b42*k2[i] + b43*k3[i];
    func(tk3,yk3,k4);
    for(int i=0;i<dim;i++)
        k4[i]*= *h;
    tk4= *t+a5* *h;
    for(int i=0;i<dim;i++)
        yk4[i]=x[i] + b51*k1[i] + b52*k2[i] + b53*k3[i] + b54*k4[i];
    func(tk4,yk4,k5);
    for(int i=0;i<dim;i++)
        k5[i]*= *h;
    tk5= *t+a6* *h;
    for(int i=0;i<dim;i++)
        yk5[i]=x[i] + b61*k1[i] + b62*k2[i] + b63*k3[i] + b64*k4[i] + b65*k5[i];
    func(tk5,yk5,k6);
    for(int i=0;i<dim;i++)
        k6[i]*= *h;
    tk6= *t+a7* *h;
    for(int i=0;i<dim;i++)
        yk6[i]=x[i] + b71*k1[i] + b73*k3[i] + b74*k4[i] + b75*k5[i] + b76*k6[i];

    func(tk6,yk6,k7);
    for(int i=0;i<dim;i++)
        k7[i]*= *h;
    *t = *t + *h;

    for(int i=0;i<dim;i++)
        x[i]=x[i] + c1*k1[i] + c3*k3[i] + c4*k4[i] + c5*k5[i] + c6*k6[i];

    //double err[dim];
    double s;

    for(int i=0;i<dim;i++)
        err[i]= e1*k1[i] + e3*k3[i] + e4*k4[i] + e5*k5[i] + e6*k6[i] + e7*k7[i];
    double erra=0.0L;
    for(int i=0;i<dim;i++)
        erra += (err[i])*(err[i]);
    erra=sqrtl(erra);

    if(erra > 0.0L){
        s=powl(eps* (*h)/(2.0L*(erra)),0.2L);
    }else{
        s=4.0L;
    }
    if(s<0.25L){
        s=0.25L;
    }else if(s>4.0L){
        s=4.0L;
    }

    *h=s* (*h);
    if(*h < hmin){
        *h =hmin;
    }else if(*h > hmax){
        *h =hmax;
    }

    return 0;
}

//non-complemental case
inline double bp_energy (ULL s, ULL t) {
    int sum = overlap(s, t);
    return exp(-err_erg * sum); // more error, easier to disolve
}

inline double fitness (ULL k) {
    if (k == 0)
        return 1.;
    else
        return .1;
}

void calc_omega(double **omega, double **omega_dagger, double **domega, double **domega_dagger, double phi) {
    
        
    for (int i = 0; i < dim; ++i) {
        for (int j = 0; j <= i; ++j) {
            int a = i > j ? j : i;
            int b = i+j-max_length > 0 ? i+j-max_length : 0;
            
            double sum1 = 0., sum2 = 0.;
            double sum3 = 0., sum4 = 0.;
            
            for (int k = b; k <= a; ++k) {
                double tmp1 = combination(j,k) * (double) combination(max_length-j, i-k);
                double tmp2 = exp (-err_erg * (i+j-2*k));
                double tmp3 = const_kr * exp (-err_erg * (max_length-i-j+2*k)) + phi;
                
                sum1 += tmp1 * tmp2 / tmp3;
                sum2 += tmp1 / tmp3;
                sum3 += tmp1 * tmp2 / tmp3 / tmp3;
                sum4 += tmp1 / tmp3 / tmp3;
            }
            
            double tmp4 = pow(1+exp(-err_erg), max_length);
            double combli = combination(max_length,i);
            double comblj = combination(max_length,j);
            omega[i][j] = phi * sum1 / tmp4;
            omega[j][i] = omega[i][j] * comblj / combli;
            omega_dagger[i][j] = phi * sum2 * const_kf / combli;
            omega_dagger[j][i] = omega_dagger[i][j];
            // Differentiate the explicit expressions directly.  This avoids
            // the numerically ill-conditioned omega/phi form as phi -> 0.
            domega[i][j] = sum1 / tmp4 - phi * sum3 / tmp4;
            domega[j][i] = domega[i][j] * comblj / combli;
            domega_dagger[i][j] = const_kf * sum2 / combli
                                  - phi * const_kf * sum4 / combli;
            domega_dagger[j][i] = domega_dagger[i][j];
                        
        }
    }
    
}

int function_f (const gsl_vector * gslx, void * gslp, gsl_vector * gslf) {
    // x[i]: i= 0~ nspe(=2^(L+1)-1) -1: polymers : nspe ~ nspe + (2^L)*nspe
    // 2^l - 1 + i : l-mer i seq. , nspe + (2^L)*(2^l-1+i) + j : complex of l-mer i seq and L-mer j seq.
    

    //double x[dim], xdash[dim];
    double *x = new double[dim];
    double *xdash = new double[dim];

    for (int i = 0; i < dim; ++i) {
        x[i] = gsl_vector_get(gslx,i);
        xdash[i] = 0;
    }
    
    omega = new double*[dim];
    omega_dagger = new double*[dim];
    domega = new double*[dim];
    domega_dagger = new double*[dim];
    for (int i = 0; i < dim; ++i) {
        omega[i] = new double[dim];
        omega_dagger[i] = new double[dim];
        domega[i] = new double[dim];
        domega_dagger[i] = new double[dim];
    }
    

    //const int m = (1<<max_length);
    double gr = 0.;
    
    
    for (int i = 0; i < dim; ++i) {
        for (int j = 0; j < dim; ++j) {
            gr += mat_omega[i][j] * x[j];
        }
    }
    
    calc_omega(omega, omega_dagger, domega, domega_dagger, gr);

    for (int i = 0; i < dim; ++i) {
        double tmp1 = 0., tmp2 = 0.;
        for (int j = 0; j < dim; ++j) {
            tmp1 += (mat_omega[i][j] - omega[i][j] *rep_rate[j] - omega_dagger[i][j] * (rep_rate[i] + rep_rate[j]) * x[i]) * x[j];
            tmp2 += omega[j][i] * rep_rate[i];
        }
        
        xdash[i] = tmp1 - (gr + tmp2) * x[i];
        
    }

    for (int i = 0; i < dim; ++i) {
        gsl_vector_set (gslf, i, xdash[i]);
    }

    delete[] x;
    delete[] xdash;
    
    for (int i = 0; i < dim; ++i) {
        delete[] omega[i];
        delete[] omega_dagger[i];
        delete[] domega[i];
        delete[] domega_dagger[i];
    }
    delete[] omega;
    delete[] omega_dagger;
    delete[] domega;
    delete[] domega_dagger;
    
    return GSL_SUCCESS;
}



int function_df (const gsl_vector *gslx, void *gslp, gsl_matrix *gslJ) {
    
    //double x[dim], xdash[dim];
    double *x = new double[dim];
    //double *xdash = new double[dim];
    
    for (int i = 0; i < dim; ++i) {
        x[i] = gsl_vector_get(gslx,i);
    }
  
 //   VectorXd jac = VectorXd::Zero(dim*dim);
    
    //double d[dim];
    double *d = new double[dim];
    for (int i = 0; i < dim; ++i) {
        d[i]=0;
    }
    //double jac[dim*dim];
    double *jac = new double[dim*dim];
    for (int i = 0; i < dim*dim; ++i) {
        jac[i]=0;
    }

    omega = new double*[dim];
    omega_dagger = new double*[dim];
    domega = new double*[dim];
    domega_dagger = new double*[dim];
    for (int i = 0; i < dim; ++i) {
        omega[i] = new double[dim];
        omega_dagger[i] = new double[dim];
        domega[i] = new double[dim];
        domega_dagger[i] = new double[dim];
    }
    
    double gr = 0.;
   
    for (int i = 0; i < dim; ++i) {
        for (int j = 0; j < dim; ++j) {
            gr += mat_omega[i][j] * x[j];
        }
    }
    
    calc_omega(omega, omega_dagger, domega, domega_dagger, gr);

    for (int i = 0; i < dim; ++i) {
        double tmp1 = 0.; double tmp3 = 0.;
        for (int k = 0; k < dim; ++k) {
            tmp1 += (domega[i][k] * rep_rate[k] + domega_dagger[i][k] * (rep_rate[i] + rep_rate[k]) * x[i]) * x[k] + rep_rate[i] * x[i] * domega[k][i];

            tmp3 += omega_dagger[i][k] * (rep_rate[i] + rep_rate[k]) * x[k] + omega[k][i] * rep_rate[i];
        }
        for (int j = 0; j < dim; ++j) {
            double tmp2 = 0.;
            for (int k = 0; k < dim; ++k) {
                tmp2 += mat_omega[k][j] ;
            }
            
            jac[i*dim+j] = (mat_omega[i][j] - omega[i][j] * rep_rate[j] - omega_dagger[i][j] * (rep_rate[i] + rep_rate[j]) * x[i]) - tmp2 * (tmp1 + x[i]);
            
            if(i == j)
                jac[i*dim+j] += - (gr + tmp3);
            
        }
    }
    
    for (int i = 0; i < dim; ++i) {
        for (int j = 0; j < dim; ++j) {
            gsl_matrix_set (gslJ, i, j, jac[i*dim+j]);
        }
    }
    
    delete[] jac;
    delete[] d;
    delete[] x;
    
    for (int i = 0; i < dim; ++i) {
        delete[] omega[i];
        delete[] omega_dagger[i];
        delete[] domega[i];
        delete[] domega_dagger[i];
    }
    delete[] omega;
    delete[] omega_dagger;
    delete[] domega;
    delete[] domega_dagger;
  

    return GSL_SUCCESS;
}

int function_fdf (const gsl_vector * x, void * p, gsl_vector * f, gsl_matrix * J) {
    function_f (x,p,f);
    function_df(x,p,J);
    
    return GSL_SUCCESS;
}



void print_state (const double *x) {
    // Only L+1 Hamming classes are stored here; do not allocate 2^L entries
    // on the stack (that caused a stack overflow around L=20).
    std::vector<double> xdash(dim, 0.0);
    

    omega = new double*[dim];
    omega_dagger = new double*[dim];
    domega = new double*[dim];
    domega_dagger = new double*[dim];
    for (int i = 0; i < dim; ++i) {
        omega[i] = new double[dim];
        omega_dagger[i] = new double[dim];
        domega[i] = new double[dim];
        domega_dagger[i] = new double[dim];
    }
    
    double gr = 0.;
   
    
    for (int i = 0; i < dim; ++i) {
        for (int j = 0; j < dim; ++j) {
            gr += mat_omega[i][j] * x[j];
        }
    }
    
    calc_omega(omega, omega_dagger, domega, domega_dagger, gr);
    
    for (int i = 0; i < dim; ++i) {
        
        double sum = 0.;
        for (int j = 0; j < dim; ++j) {
            sum += (omega[i][j] + omega_dagger[i][j] * x[i]) * x[j] * rep_rate[j] + (omega[j][i] + omega_dagger[j][i] * x[j]) * x[i] * rep_rate[i] ;
        }
        
        xdash[i] = x[i] + sum / gr;

    }
    
    double sum = 0, sum2=0;

    for (int i = 0; i < dim; ++i) {
        sum += xdash[i] * (1. - 2.*(double)i / max_length);
        sum2 += xdash[i];
    }
    cout << 1./(1+exp(err_erg)) << ' ' << sum ;
    
    
    for (int i = 0; i < dim; ++i)
        cout << ' ' << xdash[i]  ;
    cout << ' ' << sum2 << endl;

    for (int i = 0; i < dim; ++i) {
        delete[] omega[i];
        delete[] omega_dagger[i];
        delete[] domega[i];
        delete[] domega_dagger[i];
    }
    delete[] omega;
    delete[] omega_dagger;
    delete[] domega;
    delete[] domega_dagger;
    
}



bool polymer (double *a) {
    constexpr double solver_tol = 1e-12;
    constexpr size_t max_iter = 10000;

    // Keep the previous converged continuation point.  A failed solve must not
    // contaminate all subsequent parameter values.
    std::vector<double> old_a(dim);
    for (int i = 0; i < dim; ++i)
        old_a[i] = a[i];

    gsl_vector *x = gsl_vector_alloc(dim);
    for (int i = 0; i < dim; ++i)
        gsl_vector_set(x, i, a[i]);

    gsl_multiroot_function_fdf FDF;
    FDF.f = &function_f;
    FDF.df = &function_df;
    FDF.fdf = &function_fdf;
    FDF.n = dim;
    FDF.params = nullptr;

    // More robust than a pure Newton step near poorly conditioned threshold
    // regions, while still using the analytic Jacobian.
    const gsl_multiroot_fdfsolver_type *T = gsl_multiroot_fdfsolver_hybridj;
    gsl_multiroot_fdfsolver *s = gsl_multiroot_fdfsolver_alloc(T, dim);

    int status = gsl_multiroot_fdfsolver_set(s, &FDF, x);
    size_t iter = 0;

    if (status == GSL_SUCCESS) {
        do {
            ++iter;
            status = gsl_multiroot_fdfsolver_iterate(s);
            if (status != GSL_SUCCESS)
                break;

            status = gsl_multiroot_test_residual(s->f, solver_tol);
        } while (status == GSL_CONTINUE && iter < max_iter);
    }

    double max_residual = 0.0;
    bool finite_solution = true;
    for (int k = 0; k < dim; ++k) {
        const double fk = gsl_vector_get(s->f, k);
        const double xk = gsl_vector_get(s->x, k);
        if (!std::isfinite(fk) || !std::isfinite(xk))
            finite_solution = false;
        if (std::isfinite(fk))
            max_residual = std::max(max_residual, std::fabs(fk));
        else
            max_residual = std::numeric_limits<double>::infinity();
    }

    // Residual is the acceptance criterion.  GSL can still report CONTINUE or
    // ENOPROG at machine precision even when the root is already accurate.
    const bool converged = finite_solution && max_residual <= solver_tol;

    if (converged) {
        for (int i = 0; i < dim; ++i)
            a[i] = gsl_vector_get(s->x, i);
        print_state(a);
    } else {
        for (int i = 0; i < dim; ++i)
            a[i] = old_a[i];

        cerr << "# WARNING qsm solver failed at Delta=" << err_erg
             << " mu=" << 1.0/(1.0+std::exp(err_erg))
             << " status=" << gsl_strerror(status)
             << " iter=" << iter
             << " max|F|=" << max_residual
             << "; restoring previous converged state" << endl;
    }

    gsl_multiroot_fdfsolver_free(s);
    gsl_vector_free(x);
    return converged;
}




void set_matrix () {
    
    double mu = 1./(exp(err_erg)+1.);
    
    
    for (int i = 0; i < dim; ++i) {
        for (int j = 0; j < dim; ++j) {
            int a = i > j ? j : i;
            int b = i+j-max_length > 0 ? i+j-max_length : 0;
            
            double sum1 = 0., sum2 = 0.;
            
            for (int k = b; k <= a; ++k) {
                sum1 += combination(j,k) * combination(max_length-j, i-k) * pow(mu, i+j-2*k) * pow(1.-mu, max_length-i-j+2*k);
                sum2 += combination(j,k) * combination(max_length-j, i-k) * pow(1./mu-1., max_length-i-j+2*k);
            }
            mat_omega[i][j] = sum1 * rep_rate[j];
//            if (i==0 || j==0)
//                mat_omega_dagger[i][j] = 1;
//            else
//                mat_omega_dagger[i][j] = 0;
            mat_omega_dagger[i][j] = sum2 / combination(max_length,j) * rep_rate[j];
            
        }
    }
    
}

int main (int argc, char *argv[]) {
    double started_time= clock();
    
    cout << "# seed h maxlength f phi k_f k_b e dil_type pol_type sim_type pri_type maxtime interval init_seq (para_st para_end para_inc)" << endl;
    cout << "#";
    for(int i=1;i<argc;i++){
        cout << ' ' << argv[i];
    }
    cout << endl;

    int i = 1;
    //input of parameters
    seed = atoi(argv[i++]);
    //h  = atof(argv[i++]);
    
    max_length = atoi(argv[i++]);
    
    const_kf = atof(argv[i++]);
    const_kr = atof(argv[i++]);
    //const_chi = atof(argv[i++]);
    
    err_erg = atof(argv[i++]);
    
    const_mrate = 1./(exp(err_erg)+1.);
    
    //sim_type_flag = atoi(argv[i++]); // 0 -> time series, 1 -> parameters
    //print_type_flag = atoi(argv[i++]); // 0 -> all concentration, 1 -> fraction of ham. dist.
    
    //maxtime = atof(argv[i++]);  interval = atof(argv[i++]);
    
//    double param_srt,param_end,param_inc;
//    if(sim_type_flag==1){
//        param_srt = atof(argv[i++]);
//        param_end= atof(argv[i++]);
//        param_inc = atof(argv[i++]);
//    }
    
    //initialization
    rng.seed(static_cast<std::mt19937_64::result_type>(seed));
    
    //const int m = (1<<max_length);
    dim = max_length + 1;
    
    mat_omega = new double*[dim];
    mat_omega_dagger = new double*[dim];
    for (int i = 0; i < dim; ++i) {
        mat_omega[i] = new double[dim];
        mat_omega_dagger[i] = new double[dim];
    }
    
    rep_rate = new double[dim];
    for(int i=0;i<dim;i++)
        rep_rate[i] = 0.1;
    rep_rate[0] = 1.0;
    
    
    //const D = 1./mu - 1.;
    
    double *x = new double[dim];
    for(int i=0; i < dim; ++i) {
        x[i] = 0.1 /dim ;///dim;
    }
    x[0] = 1.;
    

    
//    for(err_erg = 5.; err_erg > 0.; err_erg -= 0.01){
//        set_matrix();
//        polymer(x);
//    }
    
   
    for(err_erg = 0.; err_erg < 5.; err_erg += 0.01){
        cerr << "# solving Delta=" << err_erg
             << " mu=" << 1.0/(1.0+std::exp(err_erg)) << endl;
        set_matrix();
        polymer(x);
    }

    
    
    cout << '#' << (clock() -started_time)/CLOCKS_PER_SEC << endl;

    delete[] x;
    delete[] rep_rate;
    for (int i = 0; i < dim; ++i) {
        delete[] mat_omega[i];
        delete[] mat_omega_dagger[i];
    }
    delete[] mat_omega;
    delete[] mat_omega_dagger;
}
