//redued polymer model multi-step kinetic proofreading for each bit
// ( kinetic proofreading description of proto KP model)

#include <iostream>
#include <fstream>
#include <sstream>
#include <string>
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <vector>
#include <limits>
#include <iomanip>

using namespace std;

typedef unsigned long long ULL;

int max_length;
double h;
double maxtime ;


double delta_g;

int dim;

double interval;
int sim_type_flag;

double param_str, param_end, param_inc;

inline void func( double , double*, double*);

inline int ark(double *x, double *t, double *h, double *k1, double *k2, double *k3, double *k4, double *k5, double *k6, double *k7, double *yk0,double *yk1,double *yk2, double *yk3, double *yk4, double *yk5, double *yk6, double *err){
    double hmin = 1e-8,hmax = 100;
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


// ligation reactions in the limit of large k_backward
inline void func (double t, double *x, double *xdash) {
    for (int i = 0; i < dim; ++i) {
        xdash[i] = 0;
    }
    
    double mu = exp(delta_g);
    
    double r_dash = 0.1;
    
    for (int l = 0; l < max_length; ++l) {
        
        double x_master = 1.;
        for (int i = 0;i < max_length; ++i)
            x_master *= x[i];
        
        int m;
        m = max_length-l;
        
        double a = ((x_master*1.+(x[l]-x_master)*r_dash)/mu+r_dash*(1.-x[l])) / ((x_master*1.+(x[l]-x_master)*r_dash)+r_dash*(1.-x[l])/mu );
        
        xdash[l] = 1. - x[l] * (1.+ pow(a,m));
        
    }
}


double polymer (double *x) {
    double time;
    double prev_time = 0.0;

    const double eps = 1e-6;

    vector<double> k1(dim), k2(dim), k3(dim), k4(dim), k5(dim), k6(dim), k7(dim);
    vector<double> yk0(dim), yk1(dim), yk2(dim), yk3(dim), yk4(dim), yk5(dim), yk6(dim);
    vector<double> err(dim);
    vector<double> prev_x(dim);

    for (int i = 0; i < dim; ++i)
        prev_x[i] = x[i];

    for (time = 0.0; time < maxtime; ) {
        ark(x, &time, &h,
            k1.data(), k2.data(), k3.data(), k4.data(),
            k5.data(), k6.data(), k7.data(),
            yk0.data(), yk1.data(), yk2.data(), yk3.data(),
            yk4.data(), yk5.data(), yk6.data(), err.data());

        if (sim_type_flag == 0) {
            if (time - prev_time >= interval) {
                prev_time = time;

                cout << time;
                for (int i = 0; i < max_length; ++i)
                    cout << ' ' << x[i];

                double sum = 0.0;
                for (int i = 0; i < max_length; ++i)
                    sum += (2.0 * x[i] - 1.0);
                cout << ' ' << sum / max_length << endl;
            }
        }

        // modes 1, 2, and 3 all need a steady state
        if (sim_type_flag == 1 || sim_type_flag == 2 || sim_type_flag == 3) {
            if (time - prev_time >= interval) {
                prev_time = time;

                for (int i = 0; i < dim; ++i) {
                    if (isnan(x[i]) || isinf(x[i]))
                        return -1.0;
                }

                double diff = 0.0;
                for (int i = 0; i < dim; ++i)
                    diff += fabs(prev_x[i] - x[i]);

                if (diff < eps)
                    return time;

                for (int i = 0; i < dim; ++i)
                    prev_x[i] = x[i];
            }
        }
    }

    return maxtime;
}


// -----------------------------------------------------------------------------
// Accuracy A at a specified microscopic error rate mu for the reduced
// proofreading model.
// -----------------------------------------------------------------------------
double accuracy_at_mu(int L, double mu_target) {
    if (mu_target <= 0.0 || mu_target >= 0.5)
        return numeric_limits<double>::quiet_NaN();

    max_length = L;
    dim = L;

    // mu_target = 1/(1 + exp(Delta))
    delta_g = log(1.0 / mu_target - 1.0);

    // Reset the adaptive RK step for every independent steady-state calculation.
    h = 1e-2;

    vector<double> x(dim, 1.0);  // master-dominated initial condition

    if (polymer(x.data()) < 0.0)
        return numeric_limits<double>::quiet_NaN();

    double A = 0.0;
    for (int i = 0; i < dim; ++i)
        A += (2.0 * x[i] - 1.0);

    return A / static_cast<double>(L);
}


// -----------------------------------------------------------------------------
// Find the HIGH-error crossing A(mu) = Ac.
// In this reduced proofreading model A decreases on the high-mu side, so
// bisection gives the operational upper boundary.
// -----------------------------------------------------------------------------
double upper_mu_at_Ac(int L, double Ac) {
    const double mu_min = 1e-6;
    const double mu_max = 0.5 - 1e-6;
    const double mu_tol = 1e-7;
    const int max_iter = 60;

    double lo = mu_min;
    double hi = mu_max;

    double A_lo = accuracy_at_mu(L, lo);
    double A_hi = accuracy_at_mu(L, hi);

    if (isnan(A_lo) || isnan(A_hi))
        return numeric_limits<double>::quiet_NaN();

    // Need A(lo) >= Ac >= A(hi) for an upper crossing.
    if (A_lo < Ac || A_hi > Ac)
        return numeric_limits<double>::quiet_NaN();

    for (int iter = 0; iter < max_iter; ++iter) {
        const double mid = 0.5 * (lo + hi);
        const double A_mid = accuracy_at_mu(L, mid);

        if (isnan(A_mid))
            return numeric_limits<double>::quiet_NaN();

        if (A_mid > Ac)
            lo = mid;   // move toward larger error
        else
            hi = mid;

        if (hi - lo < mu_tol)
            break;
    }

    return 0.5 * (lo + hi);
}



int main (int argc, char *argv[]) {
    // Arguments:
    //   h  max_length  delta_g  maxtime  sim_type_flag  interval
    // For sim_type_flag == 1, append:
    //   param_start  param_end  param_increment
    cout << "#";
    for (int i = 1; i < argc; ++i) {
        cout << ' ' << argv[i];
    }
    cout << endl;
    
    int i = 1;
    h  = atof(argv[i++]);
    max_length = atoi(argv[i++]);
    delta_g = atof(argv[i++]);
    maxtime = atof(argv[i++]);
    sim_type_flag = atoi(argv[i++]); // 0 -> time series
    interval = atof(argv[i++]);
    
    dim = max_length;
    
    if (sim_type_flag == 1) {
        
        param_str = atof(argv[i++]);
        param_end = atof(argv[i++]);
        param_inc = atof(argv[i++]);
        
    }
    
    double *x;
    x = new double[dim];
    
    for (int i = 0; i < dim; ++i) {
        x[i] = 1.;
    }
    
    if (sim_type_flag == 0) {
      polymer(x);
    }

    if (sim_type_flag == 1) {
        double flag = (param_inc>0)-(param_inc<0); // + or - ?
        for (double mrate = param_str; mrate*flag < param_end; mrate += param_inc) {
//            delta_g = - log(mrate);
            delta_g = log(1./mrate -1.);
            if (polymer(x) != -1){
//                cout << mrate / (1.+mrate);
                cout << mrate;
                
                double sum0 = 0.;
                for (int i = 0; i < dim; ++i)
                    sum0 += x[i];
                sum0 = 2.*sum0 / max_length-1.;
                cout << ' ' << sum0;
                
                for (int i = 0; i < max_length; ++i)
                    cout << ' ' << x[i];
                
                double sum = x[0];
                for (int i = 1; i < max_length; ++i)
                    sum *= x[i];
                cout << ' ' << sum << endl;
                
            }else{
                for (int i = 0; i < max_length; ++i) {
                    x[i] = 1.;
                }
            }

        }
    }
    
    if (sim_type_flag == 2) {
        for (int l = 2; l <= 10; ++l) {
            
            h = 1e-2;
            max_length = l;
            
            dim = max_length;
            
            for (int i = 0; i < dim; ++i) {
                x[i] = 1.;
            }

            
            if (polymer(x) != -1){
                cout << l;
                
                double sum0 = 0.;
                for (int i = 0; i < dim; ++i)
                    sum0 += x[i];
                sum0 = 2.*sum0 / max_length-1.;
                cout << ' ' << sum0;
                
                for (int i = 0; i < max_length; ++i)
                    cout << ' ' << x[i];
                
                double sum = x[0];
                for (int i = 1; i < max_length; ++i)
                    sum *= x[i];
                cout << ' ' << sum << endl;
                
            }else{
                for (int i = 0; i < max_length; ++i) {
                    x[i] = 1.;
                }
            }
        }
    }
    
    

    // -------------------------------------------------------------------------
    // mode 3:
    // Calculate operational upper boundaries A(mu)=Ac for
    // Ac = 0.05, 0.10, 0.25, 0.50 as a function of template length.
    //
    // The command-line argument "max_length" is used as L_max.
    // L starts from 2.
    //
    // Output:
    // L  mu_Ac0.05  mu_Ac0.10  mu_Ac0.25  mu_Ac0.50
    // -------------------------------------------------------------------------
    if (sim_type_flag == 3) {
        const int L_max = max_length;
        const double Ac_values[] = {0.05, 0.10, 0.25, 0.50};
        const int nAc = 4;

        cout << "# L";
        for (int j = 0; j < nAc; ++j)
            cout << " mu_Ac" << Ac_values[j];
        cout << endl;

        cout << setprecision(10);

        for (int L = 2; L <= L_max; ++L) {
            cout << L;

            for (int j = 0; j < nAc; ++j) {
                const double mu_c = upper_mu_at_Ac(L, Ac_values[j]);

                if (isnan(mu_c))
                    cout << " nan";
                else
                    cout << ' ' << mu_c;
            }

            cout << endl;
        }
    }

}
