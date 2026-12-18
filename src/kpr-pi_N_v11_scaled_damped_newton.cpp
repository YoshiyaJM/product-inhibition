//solving the steady state in the innate proofreading with product inhibition with Newton method (2*2^L -2)  variables
// exact solution (*not* partial equilibrium approximation)
//
// v11 changes:
//   * uniform full-length initial guess for the forward branch
//   * length-aware scaled residuals and scaled Newton-step convergence
//   * ACTUAL row/column scaling of the Newton linear system
//   * positivity-preserving damped Newton with backtracking line search
//   * no 10000-iteration apparent hangs: failed Newton returns quickly so
//     continuation can retry with smaller Delta substeps
//   * diagnostics print max|F|, max_scaled_residual, max_scaled_step
//
// Nondimensionalization used in this code:
//   time unit          = 1/r (the baseline monomer-addition rate; r=1 in the code)
//   concentration unit = total polymer concentration chi
//   fitness f(S)       = dimensionless relative fitness (f0=1, f1=0.1)
//   const_kf           = k_f * chi / r  (dimensionless)
//   const_kr           = k_r / r        (dimensionless)
// Thus the dimensional comparison is k_r versus k_f*chi, not k_r versus k_f.
// Build:
//   g++ kpr-pi_N_v11_scaled_damped_newton.cpp -O3 -std=c++17 -lgsl -lgslcblas -lm -o kpr-pi_N_v11
// Dependencies: C++17 + GSL only (no Eigen, no SFMT, no RNG/seed).
// Note: the analytic Jacobian is dense (dim^2 memory), so large L becomes
// memory-intensive even though the state vector itself has dim=2^(L+1)-2.


#include <iostream>
#include <cstdint>
//#include <fstream>
//#include <sstream>
//#include <string>
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

#include <gsl/gsl_vector.h>
#include <gsl/gsl_multiroots.h>
#include <gsl/gsl_errno.h>
#include <gsl/gsl_eigen.h>
#include <gsl/gsl_complex.h>
#include <gsl/gsl_complex_math.h>
#include <gsl/gsl_matrix.h>
#include <gsl/gsl_linalg.h>
#include <gsl/gsl_permutation.h>

using namespace std;

typedef unsigned long long ULL;

double h;

int max_length;
double const_kf, const_kr;
double const_xp;

//double const_chi;
//pdouble const_mrate;


double err_erg;
double exp_err_erg;

//double **mat_omega;
//double **mat_omega_dagger;

double maxtime ;
double interval;

//int init_seq;

int sim_type_flag;
//int print_type_flag;

int dim;
int nspe;

//double *jac;

ULL bitmirror64(ULL n, int l){
    n = (n >> 32LLU) | (n << 32LLU);
    n = ( ( (n&0x0000ffff0000ffff)<<16LLU ) | ((n&0xffff0000ffff0000) >> 16LLU) );
    n = (((n & 0x00ff00ff00ff00ff)<<8LLU)  | ((n & 0xff00ff00ff00ff00)>> 8LLU) );
    n = (((n & 0x0f0f0f0f0f0f0f0f)<<4LLU)  | ((n & 0xf0f0f0f0f0f0f0f0)>> 4LLU) );
    n = (((n & 0x3333333333333333)<<2LLU)  | ((n & 0xcccccccccccccccc)>> 2LLU) );
    n = (((n & 0x5555555555555555)<<1LLU)  | ((n & 0xaaaaaaaaaaaaaaaa)>> 1LLU) );
    
    return n >> (64 - l);
}

inline int idx( int l, ULL s){
    return  ((1<<(l)) -2) + s; // (l,s) = (1,0) : 0-th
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


//the number of correct pair
inline int overlap (ULL s, int l , ULL t) {
    int sum = 0;
    
    //t = (1<<max_length) - 1 - t;
    
    ULL a = s;
    ULL b = t >> (max_length-l);
    
    for (int i = 0; i < l; ++i) {
        sum += ((a%2) == (b%2));
        
        a = a >> 1;
        b = b >> 1;
    }
    
    return sum;
}


//non-complemental case
inline double bp_energy (ULL s, int l, ULL t) {
    int sum = overlap(s, l, t);
    
    //return exp(-err_erg * (sum));  // more correct pair, harder to disolve
    return pow(1./exp_err_erg, sum);
}

inline double nu_rate (int l, ULL m_r, ULL k) {
    
    ULL a = (k >> (max_length-l)) % 2; // monomer at the l-th position
    ULL b = m_r;
    
    if (a == b)
//        return exp(err_erg + 0.);
        return exp_err_erg;
    else
//        return exp(0.);
        return 1.;
}

inline double fitness (ULL k) {
    if (k == 0)
        return 1.;
    else
        return 0.1;
}



//calclate concentraiton for C_{l,s, L, t}
inline double conc_complex (int l, ULL s, ULL t, const double *x, double phi) {
    double sum = 0.;
    
    ULL tmp = s;
    int m = s % 2;
    tmp = (tmp >> 1);
    
    double sum2=1;
        
    for (int i = 1; i <= l; ++i) {
        sum2 *= nu_rate(l-i+1, m, t) / (1. + exp_err_erg + phi + const_kr*bp_energy(tmp, l-i, t));
        sum += sum2 * (l-i == 0 ? const_xp : x[idx(l-i,tmp)]);
        
        m = tmp % 2;
        tmp = (tmp >> 1);
    }
    
    sum = const_kf * fitness(t) * ((l == 0 ? const_xp : x[idx(l,s)]) + sum);
    sum /= ((l < max_length ? 1.+exp_err_erg : 0) + phi + const_kr*bp_energy(s,l,t));
        
    return sum;
}

inline double d_conc_complex (int l, ULL s, ULL t, const double *x, double phi) {
    double sum = 0.;
    
    ULL tmp = s;
    int m = s % 2;
    tmp = (tmp >> 1);
    
    double sum2=1.;
    double sum3=1./((l < max_length ? 1.+exp_err_erg : 0) + phi + const_kr*bp_energy(s,l,t));
       
    for (int i = 1; i <= l; ++i) {
        double a = 1. / (1. + exp_err_erg + phi + const_kr*bp_energy(tmp, l-i, t));
        sum3 += a;
        sum2 *= nu_rate(l-i+1, m, t) * a;
        sum += sum2 * (l-i == 0 ? const_xp : x[idx(l-i,tmp)]) * sum3;
        
        m = tmp % 2;
        tmp = (tmp >> 1);
    }
    
    sum = const_kf * fitness(t) * x[idx(max_length,t)] * ((l == 0 ? const_xp : x[idx(l,s)])/((l < max_length ? 1.+exp_err_erg : 0) + phi + const_kr*bp_energy(s,l,t)) + sum);
    sum /= ((l < max_length ? 1.+exp_err_erg : 0) + phi + const_kr*bp_energy(s,l,t));
        
    return sum;
}

double growth_rate (const double *x) {
    // Let alpha = c * sum_S f(S) x_{L,S}, a = 1 + exp(Delta),
    // beta = a + k_r.  The positive root is
    //
    //   phi = 1/2 [alpha-beta + sqrt((alpha-beta)^2 + 4 alpha a)].
    //
    // Direct evaluation suffers catastrophic cancellation when phi << beta.
    // Use the algebraically equivalent rationalized expression instead.
    double sum = 0.0;
    for (int i = 0; i < (1 << max_length); ++i)
        sum += fitness(i) * x[idx(max_length,i)];

    const double c = const_kf * const_xp / (1.0 - const_xp);
    const double alpha = c * sum;
    const double a = 1.0 + exp_err_erg;
    const double beta = a + const_kr;
    const double root = std::sqrt((alpha-beta)*(alpha-beta) + 4.0*alpha*a);
    const double denom = root + beta - alpha;

    if (denom <= 0.0 || !std::isfinite(denom))
        return 0.5 * (alpha - beta + root);  // defensive fallback

    return 2.0 * alpha * a / denom;
}


// d phi / d x_{L,t} = d_growth_rate(x) * fitness(t)
double d_growth_rate (const double *x) {
    double sum = 0.0;
    for (int i = 0; i < (1 << max_length); ++i)
        sum += fitness(i) * x[idx(max_length,i)];

    const double c = const_kf * const_xp / (1.0 - const_xp);
    const double alpha = c * sum;
    const double a = 1.0 + exp_err_erg;
    const double beta = a + const_kr;
    const double root = std::sqrt((alpha-beta)*(alpha-beta) + 4.0*alpha*a);
    const double phi = growth_rate(x);

    if (!(root > 0.0) || !std::isfinite(root))
        return std::numeric_limits<double>::quiet_NaN();

    // d phi / d alpha = (phi + a)/root.
    return c * (phi + a) / root;
}


int function_f (const gsl_vector * gslx, void * gslp, gsl_vector * gslf) {
    // x[i]: i= 0~ nspe(=2^(L+1)-2) -1

    double *x = new double[dim];
    double *xdash = new double[dim];

    for (int i = 0; i < dim; ++i) {
        x[i] = gsl_vector_get(gslx,i);
        xdash[i] = 0;
    }

    double gr = growth_rate(x);

    for (int l = 1; l <= max_length; ++l) {
        for (int s = 0; s < (1<<l); ++s) {
            ULL left = (s >> 1);
            int m = s%2;
            for (int t = 0; t < (1<<max_length); ++t) {
                           
                double tmp = conc_complex(l-1,left,t,x,gr) * x[idx(max_length,t)];
                double tmp2 = nu_rate(l,m,t);
                xdash[idx(l,s)] += tmp2 * tmp;
                if (l>1) {
                    xdash[idx(l-1,left)] += - tmp2 * tmp;
                    xdash[idx(l-1,left)] += - .5 * gr * tmp;
                }
            }
            xdash[idx(l,s)] += - gr * x[idx(l,s)];
        }
    }
    
    for (int s = 0; s < (1<<max_length); ++s) {
        for (int t = 0; t < (1<<max_length); ++t) {
            xdash[idx(max_length,s)] += - conc_complex(max_length,s,t,x,gr) * x[idx(max_length,t)] * gr;
        }
    }
    for (int l = 0; l <= max_length; ++l)
        for (int s = 0; s < (1<<l); ++s)
            for (int t = 0; t < (1<<max_length); ++t)
                xdash[idx(max_length,t)] += - conc_complex(l,s,t,x,gr)*x[idx(max_length,t)] * gr;

    for (int i = 0; i < dim; ++i) {
        gsl_vector_set (gslf, i, xdash[i]);
    }

    delete[] x;
    delete[] xdash;

    return GSL_SUCCESS;
}


//
int function_df (const gsl_vector *gslx, void *gslp, gsl_matrix *gslJ) {
    double *x = new double[dim];
    for (int i = 0; i < dim; ++i) {
        x[i] = gsl_vector_get(gslx,i);
    }

    double *jac = new double[dim*dim];
    for (int i = 0; i < dim*dim; ++i) {
        jac[i]=0;
    }

    double gr = growth_rate(x);
    double gr_div = d_growth_rate(x);

    for (int l = 0; l <= max_length; ++l) {
        for (int s = 0; s < (1<<l); ++s) {
            ULL s1 = (s<<1) + 1, s0 = (s<<1) + 0;

            for (int t = 0; t < (1<<max_length); ++t) {
                //term of the derivative of c_{l,s,L,t} for l' <= L
                double sum2 = const_kf * fitness(t) * x[idx(max_length,t)];
                sum2 /= ((l<max_length ? 1.+exp_err_erg+gr : gr) + const_kr*bp_energy(s,l,t));
                
                ULL tmp = s;
                for (int i = 0; i < l; ++i) {

                    if(i>0) {
                        int m = tmp % 2;
                        tmp = (tmp >> 1);
                        
                        sum2 *= nu_rate(l-i+1, m, t) / (1.+exp_err_erg+gr+const_kr*bp_energy(tmp, l-i, t));
                    }
                    
                    if(l < max_length) {
                        jac[idx(l+1, s1)*dim+idx(l-i,tmp)] += nu_rate(l+1,1,t) * sum2;
                        jac[idx(l+1, s0)*dim+idx(l-i,tmp)] += nu_rate(l+1,0,t) * sum2;
                    }
                    if(l > 0) {
                        jac[idx(l,s)*dim+idx(l-i,tmp)] += - (l < max_length ? 1.+exp_err_erg+gr : gr) * sum2;
                    }
                }
            }
            
            double sum = 0.;
            double sum2 = 0.;
            double sum2_0 = 0.;
            double sum2_1 = 0.;
            for(int t = 0; t < (1<<max_length); ++t) {
                double tmp = conc_complex(l,s,t,x,gr);
                
                if(l < max_length) {
                    jac[idx(l+1,s1)*dim+idx(max_length,t)] += nu_rate(l+1,1,t) * tmp;
                    jac[idx(l+1,s0)*dim+idx(max_length,t)] += nu_rate(l+1,0,t) * tmp;
                }
                if(l > 0) {
                    jac[idx(l,s)*dim+idx(max_length,t)] += - (l < max_length ? 1.+exp_err_erg+gr : gr) * tmp;
                }
                
                sum += tmp * x[idx(max_length,t)];
                double tmp2 = d_conc_complex(l,s,t,x,gr);
                sum2 += tmp2;

                // nu_rate(l+1,...) is only defined for l < L.
                // Calling nu_rate(L+1,...) causes a negative bit shift
                // (max_length-(L+1) = -1), i.e. undefined behavior.
                if (l < max_length) {
                    sum2_0 += tmp2 * nu_rate(l+1,0,t);
                    sum2_1 += tmp2 * nu_rate(l+1,1,t);
                }
            }
            
            for(int t = 0; t < (1<<max_length); ++t) {
                if(l < max_length) {
                    jac[idx(l+1, s1)*dim+idx(max_length,t)] += - sum2_1 * gr_div * fitness(t);
                    jac[idx(l+1, s0)*dim+idx(max_length,t)] += - sum2_0 * gr_div * fitness(t);
                }
                if(l > 0) {
                    jac[idx(l,s)*dim+idx(max_length,t)] += (l < max_length ? 1.+exp_err_erg+gr : gr) * sum2 * gr_div * fitness(t);
                }

                if(l > 0)
                    jac[idx(l,s)*dim+idx(max_length,t)] += - fitness(t) * gr_div * (sum + x[idx(l,s)]);
            }
            
            if(l > 0)
                jac[idx(l,s)*dim+idx(l,s)] += -gr;
        }
    }
    
    // //
    for (int t = 0; t < (1<<max_length); ++t) {

        double sum = 0.;
        double sum2 = 0.;
        for (int l = 0; l <= max_length; ++l) {
            for (int s = 0; s < (1<<l); ++s) {
                
                //term of the derivative of c_{l,s,L,t} for l' <= L
                double sum3 = const_kf * fitness(t) * x[idx(max_length,t)];
                sum3 /= ((l<max_length ? 1.+exp_err_erg+gr : gr) + const_kr*bp_energy(s,l,t));
                
                ULL tmp = s;
                for (int i = 0; i < l; ++i) {

                    if(i>0) {
                        int m = tmp % 2;
                        tmp = (tmp >> 1);
                        
                        sum3 *= nu_rate(l-i+1, m, t) / (1.+exp_err_erg+gr+const_kr*bp_energy(tmp, l-i, t));
                    }
                    jac[idx(max_length,t)*dim+idx(l-i,tmp)] += - gr * sum3;
                }
                
                double tmp2 = conc_complex(l,s,t,x,gr);
                jac[idx(max_length,t)*dim+idx(max_length,t)] += - gr * tmp2;
                
                sum += tmp2 * x[idx(max_length,t)];
                sum2 += d_conc_complex(l,s,t,x,gr);
            }
        }
        
        for(int k = 0; k < (1<<max_length); ++k) {
            // derivative of -phi * sum(c): the first term is from dphi/dx_k.
            // d_conc_complex() is -dc/dphi (including x_{L,t}), so the
            // second contribution is +phi*(dphi/dx_k)*d_conc_complex.
            jac[idx(max_length,t)*dim + idx(max_length,k)] += - gr_div * fitness(k) * sum;
            jac[idx(max_length,t)*dim + idx(max_length,k)] += + gr * gr_div * fitness(k) * sum2;
        }
    }
    // //
            
    for (int i = 0; i < dim; ++i) {
        for (int j = 0; j < dim; ++j) {
            gsl_matrix_set (gslJ, i, j, jac[i*dim+j]);
        }
    }

    delete[] jac;
    delete[] x;

    return GSL_SUCCESS;
}



void check_jacobian_fd (const double *x, double delta) {
    // Compare selected analytic-Jacobian columns against finite differences.
    // This is a diagnostic, not part of the solver.
    //
    // We use central differences when the state is safely away from zero,
    // otherwise a forward difference to avoid perturbing a concentration
    // substantially negative.

    gsl_vector *gx = gsl_vector_alloc(dim);
    gsl_vector *f0 = gsl_vector_alloc(dim);
    gsl_vector *fp = gsl_vector_alloc(dim);
    gsl_vector *fm = gsl_vector_alloc(dim);
    gsl_matrix *J = gsl_matrix_alloc(dim, dim);

    for (int i = 0; i < dim; ++i)
        gsl_vector_set(gx, i, x[i]);

    function_f(gx, nullptr, f0);
    function_df(gx, nullptr, J);

    std::vector<int> cols;
    auto add_col = [&](int c) {
        if (c < 0 || c >= dim) return;
        if (std::find(cols.begin(), cols.end(), c) == cols.end())
            cols.push_back(c);
    };

    // A short-chain state, an intermediate-chain state, and representative
    // full-length sequences including the master and distant mutants.
    add_col(idx(1,0));
    add_col(idx(std::max(1, max_length/2), 0));
    add_col(idx(max_length,0));
    if ((1 << max_length) > 1)
        add_col(idx(max_length,1));
    add_col(idx(max_length,(1 << max_length)-1));

    cerr << "# JACOBIAN_FD Delta=" << delta
         << " columns=" << cols.size() << endl;

    for (int col : cols) {
        for (int i = 0; i < dim; ++i)
            gsl_vector_set(gx, i, x[i]);

        const double scale = std::max(1.0, std::fabs(x[col]));
        const double hfd = 1e-7 * scale;
        const bool use_central = (x[col] > 10.0*hfd);

        double max_abs_diff = 0.0;
        double max_abs_ref = 0.0;

        if (use_central) {
            gsl_vector_set(gx, col, x[col] + hfd);
            function_f(gx, nullptr, fp);

            gsl_vector_set(gx, col, x[col] - hfd);
            function_f(gx, nullptr, fm);

            for (int row = 0; row < dim; ++row) {
                const double jfd =
                    (gsl_vector_get(fp,row) - gsl_vector_get(fm,row))
                    / (2.0*hfd);
                const double jan = gsl_matrix_get(J,row,col);

                max_abs_diff = std::max(max_abs_diff, std::fabs(jan-jfd));
                max_abs_ref = std::max(max_abs_ref,
                                       std::max(std::fabs(jan), std::fabs(jfd)));
            }
        } else {
            gsl_vector_set(gx, col, x[col] + hfd);
            function_f(gx, nullptr, fp);

            for (int row = 0; row < dim; ++row) {
                const double jfd =
                    (gsl_vector_get(fp,row) - gsl_vector_get(f0,row))
                    / hfd;
                const double jan = gsl_matrix_get(J,row,col);

                max_abs_diff = std::max(max_abs_diff, std::fabs(jan-jfd));
                max_abs_ref = std::max(max_abs_ref,
                                       std::max(std::fabs(jan), std::fabs(jfd)));
            }
        }

        const double rel =
            max_abs_diff / std::max(1e-14, max_abs_ref);

        cerr << "# JACOBIAN_FD col=" << col
             << " x=" << x[col]
             << " scheme=" << (use_central ? "central" : "forward")
             << " h=" << hfd
             << " max_abs_diff=" << max_abs_diff
             << " max_scaled_rel=" << rel
             << endl;
    }

    gsl_matrix_free(J);
    gsl_vector_free(fm);
    gsl_vector_free(fp);
    gsl_vector_free(f0);
    gsl_vector_free(gx);
}


int function_fdf (const gsl_vector * x, void * p, gsl_vector * f, gsl_matrix * J) {
    function_f (x,p,f);
    function_df(x,p,J);
    
    return GSL_SUCCESS;
}


struct RightmostEigenEstimate {
    double real_part;
    double imag_part;
    double residual;
    bool ok;
};

RightmostEigenEstimate estimate_rightmost_eigenvalue(const double *x) {
    RightmostEigenEstimate out{
        std::numeric_limits<double>::quiet_NaN(),
        std::numeric_limits<double>::quiet_NaN(),
        std::numeric_limits<double>::quiet_NaN(),
        false
    };

    // The diagnostic is intended mainly for the difficult branch region.
    // A Krylov dimension of 20 is a compromise between cost and accuracy.
    const int krylov_max = std::min(20, dim);
    if (krylov_max < 2)
        return out;

    gsl_vector *gx = gsl_vector_alloc(dim);
    gsl_matrix *J = gsl_matrix_alloc(dim, dim);

    for (int i = 0; i < dim; ++i)
        gsl_vector_set(gx, i, x[i]);

    if (function_df(gx, nullptr, J) != GSL_SUCCESS) {
        gsl_matrix_free(J);
        gsl_vector_free(gx);
        return out;
    }

    // Infinity norm gives a safe scale for M = I + tau J.
    double norm_inf = 0.0;
    for (int i = 0; i < dim; ++i) {
        double rowsum = 0.0;
        for (int j = 0; j < dim; ++j)
            rowsum += std::fabs(gsl_matrix_get(J, i, j));
        norm_inf = std::max(norm_inf, rowsum);
    }

    if (!std::isfinite(norm_inf)) {
        gsl_matrix_free(J);
        gsl_vector_free(gx);
        return out;
    }

    const double tau = 0.10 / std::max(1.0, norm_inf);

    // q[0] is deterministic but non-special, avoiding an accidental exact
    // orthogonality to a relevant eigenvector.
    std::vector<std::vector<double>> q(
        krylov_max + 1, std::vector<double>(dim, 0.0));
    std::vector<std::vector<double>> h(
        krylov_max + 1, std::vector<double>(krylov_max, 0.0));
    std::vector<double> w(dim, 0.0);

    double qnorm = 0.0;
    for (int i = 0; i < dim; ++i) {
        q[0][i] = 1.0 + 0.1 * std::sin(0.371 * (i + 1));
        qnorm += q[0][i] * q[0][i];
    }
    qnorm = std::sqrt(qnorm);
    for (int i = 0; i < dim; ++i)
        q[0][i] /= qnorm;

    int kdim = 0;
    for (int j = 0; j < krylov_max; ++j) {
        // w = (I + tau J) q_j
        for (int row = 0; row < dim; ++row) {
            double jq = 0.0;
            for (int col = 0; col < dim; ++col)
                jq += gsl_matrix_get(J, row, col) * q[j][col];
            w[row] = q[j][row] + tau * jq;
        }

        // Modified Gram-Schmidt.
        for (int i = 0; i <= j; ++i) {
            double hij = 0.0;
            for (int r = 0; r < dim; ++r)
                hij += q[i][r] * w[r];
            h[i][j] = hij;
            for (int r = 0; r < dim; ++r)
                w[r] -= hij * q[i][r];
        }

        // One re-orthogonalization pass improves robustness for clustered
        // Ritz values near 1.
        for (int i = 0; i <= j; ++i) {
            double corr = 0.0;
            for (int r = 0; r < dim; ++r)
                corr += q[i][r] * w[r];
            h[i][j] += corr;
            for (int r = 0; r < dim; ++r)
                w[r] -= corr * q[i][r];
        }

        double beta = 0.0;
        for (int r = 0; r < dim; ++r)
            beta += w[r] * w[r];
        beta = std::sqrt(beta);
        h[j+1][j] = beta;
        kdim = j + 1;

        if (beta < 1e-13)
            break;

        for (int r = 0; r < dim; ++r)
            q[j+1][r] = w[r] / beta;
    }

    if (kdim < 2) {
        gsl_matrix_free(J);
        gsl_vector_free(gx);
        return out;
    }

    gsl_matrix *H = gsl_matrix_alloc(kdim, kdim);
    for (int i = 0; i < kdim; ++i)
        for (int j = 0; j < kdim; ++j)
            gsl_matrix_set(H, i, j, h[i][j]);

    gsl_vector_complex *eval = gsl_vector_complex_alloc(kdim);
    gsl_matrix_complex *evec = gsl_matrix_complex_alloc(kdim, kdim);
    gsl_eigen_nonsymmv_workspace *workspace =
        gsl_eigen_nonsymmv_alloc(kdim);

    int status = gsl_eigen_nonsymmv(H, eval, evec, workspace);

    if (status == GSL_SUCCESS) {
        int best = -1;
        double best_real = -std::numeric_limits<double>::infinity();
        double best_imag = 0.0;

        for (int i = 0; i < kdim; ++i) {
            gsl_complex mu = gsl_vector_complex_get(eval, i);
            const double lambda_re = (GSL_REAL(mu) - 1.0) / tau;
            const double lambda_im = GSL_IMAG(mu) / tau;

            if (std::isfinite(lambda_re) && lambda_re > best_real) {
                best_real = lambda_re;
                best_imag = lambda_im;
                best = i;
            }
        }

        if (best >= 0) {
            // Arnoldi Ritz residual:
            // ||J v - lambda v|| ~= |h_{k+1,k} y_k| / tau.
            const double hlast = h[kdim][kdim-1];
            gsl_complex ylast =
                gsl_matrix_complex_get(evec, kdim-1, best);
            const double ylast_abs =
                std::hypot(GSL_REAL(ylast), GSL_IMAG(ylast));

            out.real_part = best_real;
            out.imag_part = best_imag;
            out.residual = std::fabs(hlast) * ylast_abs / tau;
            out.ok = std::isfinite(out.real_part)
                  && std::isfinite(out.imag_part)
                  && std::isfinite(out.residual);
        }
    }

    gsl_eigen_nonsymmv_free(workspace);
    gsl_matrix_complex_free(evec);
    gsl_vector_complex_free(eval);
    gsl_matrix_free(H);
    gsl_matrix_free(J);
    gsl_vector_free(gx);

    return out;
}

void print_state (const double *x, size_t iter,
                  double max_abs_residual = std::numeric_limits<double>::quiet_NaN(),
                  double max_scaled_residual = std::numeric_limits<double>::quiet_NaN(),
                  double max_scaled_step = std::numeric_limits<double>::quiet_NaN()) {
    const int m = 1 << max_length;
    std::vector<double> xdash(m, 0.0);
    std::vector<double> xx(max_length + 1, 0.0);

    double sum = 0.0;

    for (int k = 0; k < m; ++k)
        xdash[k] = x[idx(max_length,k)];

    const double gr = growth_rate(x);

    for (int i = 0; i <= max_length; ++i) {
        for (int j = 0; j < (1 << i); ++j) {
            if (i > 0)
                sum += x[idx(i,j)];

            for (int k = 0; k < m; ++k) {
                const double tmp = conc_complex(i,j,k,x,gr) * x[idx(max_length,k)];
                sum += 2.0 * tmp;
                xdash[k] += tmp;
                if (i == max_length)
                    xdash[j] += tmp;
            }
        }
    }

    sum += const_xp;

    double sum2 = 0.0;
    for (int k = 0; k < m; ++k)
        sum2 += xdash[k];

    for (int i = 0; i < m; ++i)
        xx[max_length - overlap(0,max_length,i)] += xdash[i];

    double sum3 = 0.0;
    for (int i = 0; i <= max_length; ++i)
        sum3 += xx[i] * (1.0 - 2.0 * static_cast<double>(i) / max_length) / sum2;

    cout << 1.0/(1.0 + exp_err_erg) << ' ' << sum3 << ' ' << sum2;

    for (int i = 0; i <= max_length; ++i)
        cout << ' ' << xx[i] / sum2;

    RightmostEigenEstimate eig{
        std::numeric_limits<double>::quiet_NaN(),
        std::numeric_limits<double>::quiet_NaN(),
        std::numeric_limits<double>::quiet_NaN(),
        false
    };

    // The branch problem is around Delta ~ 0.3.  Computing the Arnoldi
    // diagnostic only in this window keeps the sweep reasonably fast.
    if (err_erg >= 0.20 && err_erg <= 0.40)
        eig = estimate_rightmost_eigenvalue(x);

    cout << ' ' << sum
         << ' ' << iter
         << ' ' << err_erg
         << ' ' << eig.real_part
         << ' ' << eig.imag_part
         << ' ' << eig.residual
         << ' ' << max_abs_residual
         << ' ' << max_scaled_residual
         << ' ' << max_scaled_step
         << endl;
}


struct ConvergenceMetrics {
    double max_abs_residual;
    double max_scaled_residual;
    double max_scaled_step;
    bool finite;
};

// Scale each component by a characteristic concentration for its length class.
// This prevents tiny but dynamically important long-polymer variables from being
// declared converged merely because their absolute residual is small.
ConvergenceMetrics convergence_metrics(const gsl_vector *gx,
                                       const gsl_vector *gf,
                                       const gsl_vector *gdx) {
    constexpr double residual_atol = 1e-15;
    constexpr double residual_rtol = 1e-8;
    constexpr double step_atol     = 1e-14;
    constexpr double step_rtol     = 1e-8;
    constexpr double scale_floor   = 1e-14;

    std::vector<double> length_scale(max_length + 1, scale_floor);

    // Mean absolute concentration per sequence in each polymer-length class.
    for (int l = 1; l <= max_length; ++l) {
        double acc = 0.0;
        const int nseq = 1 << l;
        for (int ss = 0; ss < nseq; ++ss)
            acc += std::fabs(gsl_vector_get(gx, idx(l, ss)));
        length_scale[l] = std::max(scale_floor, acc / static_cast<double>(nseq));
    }

    ConvergenceMetrics out{0.0, 0.0, 0.0, true};

    for (int l = 1; l <= max_length; ++l) {
        const int nseq = 1 << l;
        for (int ss = 0; ss < nseq; ++ss) {
            const int k = idx(l, ss);
            const double xk = gsl_vector_get(gx, k);
            const double fk = gsl_vector_get(gf, k);
            const double dxk = gdx ? gsl_vector_get(gdx, k) : 0.0;

            if (!std::isfinite(xk) || !std::isfinite(fk) ||
                (gdx && !std::isfinite(dxk))) {
                out.finite = false;
                out.max_abs_residual = std::numeric_limits<double>::infinity();
                out.max_scaled_residual = std::numeric_limits<double>::infinity();
                out.max_scaled_step = std::numeric_limits<double>::infinity();
                continue;
            }

            // Use the larger of the individual concentration and the typical
            // concentration in its length class.  Thus a rare sequence is not
            // forced to satisfy an absurdly tiny relative tolerance, while an
            // entire low-abundance length class is still treated accurately.
            const double scale = std::max({std::fabs(xk), length_scale[l], scale_floor});

            const double res_den = residual_atol + residual_rtol * scale;
            const double step_den = step_atol + step_rtol * scale;

            out.max_abs_residual = std::max(out.max_abs_residual, std::fabs(fk));
            out.max_scaled_residual = std::max(out.max_scaled_residual,
                                                std::fabs(fk) / res_den);
            if (gdx)
                out.max_scaled_step = std::max(out.max_scaled_step,
                                               std::fabs(dxk) / step_den);
        }
    }

    return out;
}

bool polymer (double *a, bool print_output = true) {
    constexpr double negative_tol = 1e-12;
    constexpr size_t max_iter = 120;
    constexpr int max_backtrack = 32;
    constexpr double armijo_c = 1e-4;
    constexpr double alpha_min = 1e-12;
    constexpr double scale_floor = 1e-14;

    // Preserve the last accepted continuation state.
    std::vector<double> old_a(dim);
    for (int i = 0; i < dim; ++i)
        old_a[i] = a[i];

    gsl_vector *gx = gsl_vector_alloc(dim);
    gsl_vector *gf = gsl_vector_alloc(dim);
    gsl_vector *gtrial = gsl_vector_alloc(dim);
    gsl_vector *gdx = gsl_vector_calloc(dim);
    gsl_vector *grhs = gsl_vector_alloc(dim);
    gsl_vector *gdy = gsl_vector_alloc(dim);

    gsl_matrix *J = gsl_matrix_alloc(dim, dim);
    gsl_matrix *Js = gsl_matrix_alloc(dim, dim);

    gsl_permutation *perm = gsl_permutation_alloc(dim);

    for (int i = 0; i < dim; ++i)
        gsl_vector_set(gx, i, a[i]);

    std::vector<double> col_scale(dim, scale_floor);
    std::vector<double> row_scale(dim, scale_floor);
    std::vector<double> trial(dim, 0.0);

    auto build_scales = [&](const gsl_vector *xv) {
        std::vector<double> length_scale(max_length + 1, scale_floor);

        // Typical concentration per sequence at each polymer length.
        for (int l = 1; l <= max_length; ++l) {
            double acc = 0.0;
            const int nseq = 1 << l;
            for (int ss = 0; ss < nseq; ++ss)
                acc += std::fabs(gsl_vector_get(xv, idx(l, ss)));

            length_scale[l] =
                std::max(scale_floor, acc / static_cast<double>(nseq));
        }

        for (int l = 1; l <= max_length; ++l) {
            const int nseq = 1 << l;
            for (int ss = 0; ss < nseq; ++ss) {
                const int k = idx(l, ss);
                const double xk = std::fabs(gsl_vector_get(xv, k));

                // Keep all sequences of a given length comparably scaled,
                // while still allowing an unusually abundant sequence to set
                // its own larger scale.
                const double s =
                    std::max({xk, length_scale[l], scale_floor});

                col_scale[k] = s;
                row_scale[k] = s; // F has concentration/time units; r=1.
            }
        }
    };

    auto merit_with_fixed_rows = [&](const gsl_vector *fv) {
        // RMS norm of row-scaled residual.  The row scale is held fixed
        // throughout one line search, so this is a proper descent merit.
        long double ss = 0.0L;
        for (int i = 0; i < dim; ++i) {
            const double fi = gsl_vector_get(fv, i);
            const double z = fi / row_scale[i];
            ss += static_cast<long double>(z) *
                  static_cast<long double>(z);
        }
        return std::sqrt(static_cast<double>(ss / dim));
    };

    int status = GSL_CONTINUE;
    size_t iter = 0;
    double last_alpha = 0.0;
    int no_progress_count = 0;

    ConvergenceMetrics metrics{
        std::numeric_limits<double>::infinity(),
        std::numeric_limits<double>::infinity(),
        std::numeric_limits<double>::infinity(),
        false
    };

    // Initial residual.
    function_f(gx, nullptr, gf);

    for (iter = 0; iter < max_iter; ++iter) {
        build_scales(gx);

        metrics = convergence_metrics(gx, gf, gdx);

        // After at least one Newton correction, require both the residual
        // and the accepted damped step to be small.
        const bool residual_ok =
            metrics.finite && metrics.max_scaled_residual <= 1.0;
        const bool step_ok =
            (iter == 0) ? false
                        : (metrics.finite && metrics.max_scaled_step <= 1.0);

        if (residual_ok && step_ok) {
            status = GSL_SUCCESS;
            break;
        }

        // Analytic Jacobian at current x.
        status = function_df(gx, nullptr, J);
        if (status != GSL_SUCCESS)
            break;

        // Build the preconditioned/scaled Newton system
        //
        //     (R^{-1} J S) dy = -R^{-1} F
        //     dx = S dy
        //
        // This is mathematically the same Newton equation, but numerically
        // avoids mixing ~1e-2 short-polymer and ~1e-9 long-polymer scales
        // directly in the same dense solve.
        for (int i = 0; i < dim; ++i) {
            gsl_vector_set(grhs, i,
                           -gsl_vector_get(gf, i) / row_scale[i]);

            for (int j = 0; j < dim; ++j) {
                const double Jij = gsl_matrix_get(J, i, j);
                gsl_matrix_set(Js, i, j,
                               Jij * col_scale[j] / row_scale[i]);
            }
        }

        int signum = 0;
        status = gsl_linalg_LU_decomp(Js, perm, &signum);
        if (status != GSL_SUCCESS)
            break;

        status = gsl_linalg_LU_solve(Js, perm, grhs, gdy);
        if (status != GSL_SUCCESS)
            break;

        // Convert scaled step dy back to physical concentration step dx.
        bool finite_step = true;
        double alpha = 1.0;

        for (int i = 0; i < dim; ++i) {
            const double dxi =
                col_scale[i] * gsl_vector_get(gdy, i);

            gsl_vector_set(gdx, i, dxi);

            const double xi = gsl_vector_get(gx, i);

            if (!std::isfinite(dxi)) {
                finite_step = false;
                break;
            }

            // Keep trial concentrations above -negative_tol.
            if (dxi < 0.0) {
                const double apos =
                    0.99 * (xi + negative_tol) / (-dxi);

                if (apos < alpha)
                    alpha = std::max(0.0, apos);
            }
        }

        if (!finite_step || !(alpha > alpha_min) ||
            !std::isfinite(alpha)) {
            status = GSL_ENOPROG;
            break;
        }

        // Backtracking line search on a fixed scaled-residual merit.
        const double merit0 = merit_with_fixed_rows(gf);
        bool accepted_step = false;
        double accepted_merit = merit0;

        for (int bt = 0; bt < max_backtrack; ++bt) {
            bool physical_trial = true;

            for (int i = 0; i < dim; ++i) {
                const double xi = gsl_vector_get(gx, i);
                const double dxi = gsl_vector_get(gdx, i);
                const double xt = xi + alpha * dxi;

                trial[i] = xt;

                if (!std::isfinite(xt) || xt < -negative_tol) {
                    physical_trial = false;
                    break;
                }

                gsl_vector_set(gtrial, i, xt);
            }

            if (physical_trial) {
                // Reuse grhs as temporary F(trial) storage.
                function_f(gtrial, nullptr, grhs);
                const double merit_trial = merit_with_fixed_rows(grhs);

                if (std::isfinite(merit_trial) &&
                    merit_trial <= (1.0 - armijo_c * alpha) * merit0) {
                    accepted_step = true;
                    accepted_merit = merit_trial;
                    break;
                }
            }

            alpha *= 0.5;

            if (!(alpha > alpha_min))
                break;
        }

        if (!accepted_step) {
            status = GSL_ENOPROG;
            break;
        }

        // Accept the damped Newton step.
        for (int i = 0; i < dim; ++i) {
            double xt = trial[i];

            // Only clip tiny negative roundoff.
            if (xt < 0.0 && xt >= -negative_tol)
                xt = 0.0;

            gsl_vector_set(gx, i, xt);

            // Store the ACTUAL accepted step for convergence diagnostics.
            gsl_vector_set(gdx, i, alpha * gsl_vector_get(gdx, i));

            // grhs currently contains F(trial).
            gsl_vector_set(gf, i, gsl_vector_get(grhs, i));
        }

        last_alpha = alpha;

        // Guard against spending minutes in a near-singular stalled solve.
        const double relative_merit_drop =
            (merit0 > 0.0) ? (merit0 - accepted_merit) / merit0 : 0.0;

        if (relative_merit_drop < 1e-8 || alpha < 1e-8)
            ++no_progress_count;
        else
            no_progress_count = 0;

        if (no_progress_count >= 6) {
            status = GSL_ENOPROG;
            break;
        }
    }

    // Re-evaluate final residual and diagnostics.
    function_f(gx, nullptr, gf);
    metrics = convergence_metrics(gx, gf, gdx);

    double min_x = std::numeric_limits<double>::infinity();
    bool finite_solution = metrics.finite;
    std::vector<double> candidate(dim);

    for (int k = 0; k < dim; ++k) {
        const double xk = gsl_vector_get(gx, k);
        candidate[k] = xk;

        if (!std::isfinite(xk))
            finite_solution = false;

        if (std::isfinite(xk))
            min_x = std::min(min_x, xk);
        else
            min_x = -std::numeric_limits<double>::infinity();
    }

    const bool residual_ok =
        finite_solution && metrics.max_scaled_residual <= 1.0;
    const bool step_ok =
        finite_solution && metrics.max_scaled_step <= 1.0;
    const bool physical =
        finite_solution && min_x >= -negative_tol;

    const double gr = finite_solution ? growth_rate(candidate.data())
                                      : std::numeric_limits<double>::quiet_NaN();

    const bool growth_ok =
        std::isfinite(gr) && gr >= -negative_tol;

    const bool accepted =
        residual_ok && step_ok && physical && growth_ok;

    if (accepted) {
        for (int i = 0; i < dim; ++i)
            a[i] = candidate[i];

        if (print_output)
            print_state(a, iter,
                        metrics.max_abs_residual,
                        metrics.max_scaled_residual,
                        metrics.max_scaled_step);
    } else {
        for (int i = 0; i < dim; ++i)
            a[i] = old_a[i];

        cerr << "# WARNING kpr solver rejected root at Delta=" << err_erg
             << " mu=" << 1.0/(1.0 + std::exp(err_erg))
             << " status=" << gsl_strerror(status)
             << " iter=" << iter
             << " max|F|=" << metrics.max_abs_residual
             << " max_scaled_F=" << metrics.max_scaled_residual
             << " max_scaled_dx=" << metrics.max_scaled_step
             << " min(x)=" << min_x
             << " phi=" << gr
             << " last_alpha=" << last_alpha
             << " residual_ok=" << residual_ok
             << " step_ok=" << step_ok
             << " physical=" << physical
             << " growth_ok=" << growth_ok
             << "; restoring previous accepted state" << endl;
    }

    gsl_permutation_free(perm);
    gsl_matrix_free(Js);
    gsl_matrix_free(J);
    gsl_vector_free(gdy);
    gsl_vector_free(grhs);
    gsl_vector_free(gdx);
    gsl_vector_free(gtrial);
    gsl_vector_free(gf);
    gsl_vector_free(gx);

    return accepted;
}

void set_initial_guess(double *x, int mode) {
    for (int i = 0; i < dim; ++i)
        x[i] = 0.0;

    const int nfull = 1 << max_length;

    if (mode == 0) {
        // Original master-heavy initialization.
        for (int s = 0; s < nfull; ++s)
            x[idx(max_length,s)] = 1.0 / dim;
        x[idx(max_length,0)] = 1.0;
    } else if (mode == 1) {
        // Uniform full-length population.
        for (int s = 0; s < nfull; ++s)
            x[idx(max_length,s)] = (1.0 - const_xp) / nfull;
    } else {
        // Pure master template.
        x[idx(max_length,0)] = std::max(1e-6, 1.0 - const_xp);
    }
}


bool initialize_backward_branch(double *x, double requested_delta,
                                double &actual_delta) {
    // Try the requested high-Delta endpoint first. If none of three simple
    // deterministic guesses converges to a physical root, scan downward in
    // 0.01 increments until a physical backward starting point is found.
    const int max_scan = static_cast<int>(std::round(requested_delta / 0.01));

    for (int scan = 0; scan <= max_scan; ++scan) {
        const double delta = requested_delta - 0.01 * scan;
        if (delta < 0.0)
            break;

        err_erg = delta;
        exp_err_erg = std::exp(err_erg);

        const int guess_order[3] = {1, 0, 2}; // uniform, master-heavy, pure master
        for (int g = 0; g < 3; ++g) {
            const int mode = guess_order[g];
            set_initial_guess(x, mode);

            cerr << "# backward initialization Delta=" << delta
                 << " guess=" << mode << endl;

            if (polymer(x, false)) {
                actual_delta = delta;
                cerr << "# backward branch initialized at Delta="
                     << actual_delta << " with guess=" << mode << endl;
                print_state(x, 0);
                return true;
            }
        }
    }

    return false;
}

bool advance_to_delta(double *x, double from_delta, double target_delta) {
    // Try the requested step directly first. If Newton hits a singular or
    // unphysical root, retry the same interval with progressively smaller
    // continuation substeps. Only the target point is printed.
    const int subdivisions[] = {1, 2, 4, 8, 16, 32, 64};

    std::vector<double> base(dim);
    for (int i = 0; i < dim; ++i)
        base[i] = x[i];

    for (int nsub : subdivisions) {
        // Restart every trial from the last accepted parameter point.
        for (int i = 0; i < dim; ++i)
            x[i] = base[i];

        bool ok = true;

        for (int s = 1; s <= nsub; ++s) {
            err_erg = from_delta
                    + (target_delta - from_delta)
                    * static_cast<double>(s) / static_cast<double>(nsub);
            exp_err_erg = std::exp(err_erg);

            const bool final_substep = (s == nsub);

            if (!polymer(x, final_substep)) {
                ok = false;
                break;
            }
        }

        if (ok) {
            if (nsub > 1) {
                cerr << "# continuation rescued target Delta=" << target_delta
                     << " using " << nsub << " substeps" << endl;
            }
            return true;
        }
    }

    // All trials failed: preserve the last accepted physical solution.
    for (int i = 0; i < dim; ++i)
        x[i] = base[i];

    err_erg = from_delta;
    exp_err_erg = std::exp(err_erg);

    cerr << "# ERROR could not continue physical branch from Delta="
         << from_delta << " to Delta=" << target_delta
         << "; target skipped" << endl;

    return false;
}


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


int main (int argc, char *argv[]) {
    double started_time = clock();

    gsl_set_error_handler_off();

    if (argc < 5) {
        cerr << "Usage: " << argv[0]
             << " L kf kr xp [Delta_max]" << endl;
        return 1;
    }

    cout << "# args: L kf kr xp [Delta_max]" << endl;
    cout << "#";
    for (int j = 1; j < argc; ++j)
        cout << ' ' << argv[j];
    cout << endl;

    int i = 1;
    max_length = atoi(argv[i++]);
    const_kf = atof(argv[i++]);
    const_kr = atof(argv[i++]);
    const_xp = atof(argv[i++]);
    const double delta_max = (argc > 5) ? atof(argv[i++]) : 0.60;

    if (max_length < 1 || max_length > 12) {
        cerr << "Error: L=" << max_length
             << " is outside the supported range 1..12 for this dense-Jacobian solver."
             << endl;
        return 1;
    }
    if (!(const_kf > 0.0) || !(const_kr > 0.0)) {
        cerr << "Error: kf and kr must be positive." << endl;
        return 1;
    }
    if (!(const_xp > 0.0 && const_xp < 1.0)) {
        cerr << "Error: xp must satisfy 0 < xp < 1." << endl;
        return 1;
    }
    if (!(delta_max > 0.0)) {
        cerr << "Error: Delta_max must be positive." << endl;
        return 1;
    }

    dim = (1 << (max_length + 1)) - 2;
    double *x = new double[dim];

    cout << "# columns: mu A X_L_tot";
    for (int hclass = 0; hclass <= max_length; ++hclass)
        cout << " p_h" << hclass;
    cout << " chi iterations Delta lambda_max_Re_est lambda_max_Im_est eig_residual"
         << " max_abs_residual max_scaled_residual max_scaled_step"
         << endl;

    // ================================================================
    // FORWARD continuation: Delta = 0 -> Delta_max
    // ================================================================
    cout << "# BEGIN FORWARD" << endl;
    // Uniform full-length population, not master-heavy.
    set_initial_guess(x, 1);

    err_erg = 0.0;
    exp_err_erg = 1.0;

    cerr << "# FORWARD solving Delta=0 mu=0.5" << endl;

    if (!polymer(x, true)) {
        cerr << "# ERROR: forward branch failed already at Delta=0." << endl;
    } else {
        double last_accepted_delta = 0.0;
        const int nsteps =
            static_cast<int>(std::floor(delta_max / 0.01 + 1e-9));

        for (int istep = 1; istep <= nsteps; ++istep) {
            const double target_delta = 0.01 * istep;

            cerr << "# FORWARD solving Delta=" << target_delta
                 << " mu=" << 1.0/(1.0 + std::exp(target_delta)) << endl;

            if (advance_to_delta(x, last_accepted_delta, target_delta)) {
                last_accepted_delta = target_delta;

                if (istep == 26 || istep == 28 ||
                    istep == 30 || istep == 32)
                    check_jacobian_fd(x, target_delta);
            } else {
                cerr << "# FORWARD branch terminated at Delta="
                     << last_accepted_delta << endl;
                break;
            }
        }
    }

    cout << endl << "# END FORWARD" << endl << endl;

    // ================================================================
    // BACKWARD continuation: independently initialize near Delta_max,
    // then Delta -> 0.  This is not seeded from the forward branch.
    // ================================================================
    cout << "# BEGIN BACKWARD" << endl;

    double backward_start = delta_max;
    if (!initialize_backward_branch(x, delta_max, backward_start)) {
        cerr << "# ERROR: could not initialize a physical backward branch at or below Delta_max="
             << delta_max << endl;
    } else {
        double last_accepted_delta = backward_start;
        int start_step =
            static_cast<int>(std::round(backward_start / 0.01));

        for (int istep = start_step - 1; istep >= 0; --istep) {
            const double target_delta = 0.01 * istep;

            cerr << "# BACKWARD solving Delta=" << target_delta
                 << " mu=" << 1.0/(1.0 + std::exp(target_delta)) << endl;

            if (advance_to_delta(x, last_accepted_delta, target_delta)) {
                last_accepted_delta = target_delta;

                if (istep == 26 || istep == 28 ||
                    istep == 30 || istep == 32)
                    check_jacobian_fd(x, target_delta);
            } else {
                cerr << "# BACKWARD branch terminated at Delta="
                     << last_accepted_delta << endl;
                break;
            }
        }
    }

    cout << endl << "# END BACKWARD" << endl;
    cout << "# runtime_seconds "
         << (clock() - started_time)/CLOCKS_PER_SEC << endl;

    delete[] x;
    return 0;
}

