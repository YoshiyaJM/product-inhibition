//quasi-species model (L+1 variables) by adaptive runge-kutta
//alpha = 1 -> exponential, <1 -> parabolic, >1 hyperbolic...

#include <iostream>
#include <fstream>
#include <sstream>
#include <string>
#include <algorithm>
#include <cmath>
#include <cstdlib>


#include <cstdint>


using namespace std;
typedef unsigned long long ULL;


int seed;

int max_length=8;
double h ,init_h;
double maxtime ;

double mu;

double **matrix;
double *rep_rate;
int *nos;

double interval;

double alpha;

int mode_flag;

int dim;

double param_str, param_end, param_inc;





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

template <typename T>
inline std::string to_bin_str(T n, std::size_t digit_num) {
    std::string str;
    while (n > 0) {
        str.push_back('0' + (n & 1));
        n >>= 1;
    }
    str.resize(digit_num, '0');
    std::reverse(str.begin(), str.end());
    return str;
}


inline int hamming(ULL a, ULL b, int l){
    
    int sum=0;
    
    for(int i=0;i< l;i++){
        sum += ((a%2) == (b%2));
        
        a = a >> 1;
        b = b >> 1;
    }
    
    return l - sum;
}


inline void func( double t, double *x, double *xdash){
    
    double sum=0;
    for(int i=0;i<dim;i++){
        xdash[i]=0;
        for(int j=0;j<dim;j++)
//            xdash[i] += matrix[i][j]  * (double)nos[j] *  pow(x[j]/(double)nos[j],alpha) ;
            xdash[i] += matrix[i][j]  * x[j];
        sum+=xdash[i];
    }
    
    for(int i=0;i<dim;i++)
        xdash[i] += -sum * x[i];
    
    
    /*
    xdash[0]= pow(1.-mu_rate,max_length) * x[0] * rep_rate[0] +
    mu_rate*pow(1.-mu_rate,max_length-1) * x[1] * rep_rate[1];
    
    
    
    for(int i=1;i<max_length;i++){
        xdash[i] = pow(1.-mu_rate,max_length) * x[i] * rep_rate[i]+
         (max_length+1-i) * mu_rate *pow(1.-mu_rate,max_length-1)* x[i-1] * rep_rate[i-1]+
        (i+1) * mu_rate *pow(1.-mu_rate,max_length-1)* x[i+1] * rep_rate[i+1];
    }
    
    xdash[max_length] = pow(1.-mu_rate,max_length) * x[max_length]* rep_rate[max_length] +
    mu_rate * pow(1.-mu_rate,max_length-1)* x[max_length-1] * rep_rate[max_length-1];
    
    double growth_rate=0;
    
    for(int i=0;i<dim;i++){
        growth_rate += combination(max_length,i)* xdash[i];
    }
    
    for(int i=0;i<dim;i++){
        xdash[i] += -growth_rate * x[i];
    }*/
    
}


inline int ark(double *x, double *t, double *h){
    double hmin = 1e-4,hmax = 100.;
    double eps = 1e-6;
    
    double k1[dim],k2[dim],k3[dim],k4[dim],k5[dim],k6[dim],k7[dim];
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
    double yk0[dim],yk1[dim],yk2[dim],yk3[dim],yk4[dim],yk5[dim],yk6[dim];
    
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
    
    double err[dim];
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


double polymer(double *x){
    
    double time;
    double prev_time = 0;
    double sum=0.;
    
    const double eps = 1e-6;
    
    double *prev_x = new double[dim];
    
    for(int i=0;i<dim;i++)
        prev_x[i] = x[i];
        
    for(time = 0.;time < maxtime;time += h){        
        
        ark(x,&time, &h);
        
        for(int i=0;i<dim;i++)
            if(x[i] <0)
                x[i] = 0.;
        
        if(time - prev_time >= interval){
            prev_time = time;
            
            if(mode_flag==0){
                cout << time;
                for(int i=0;i<dim;i++)
                    cout << ' ' << x[i];
                cout << endl;
            }else if(mode_flag==1){
                double diff=0;
                for(int i=0;i<dim;i++)
                    diff += fabs(prev_x[i] - x[i]);
                if(diff < eps)
                    return time;
                for(int i=0;i<dim;i++)
                    prev_x[i] = x[i];
            }else if(mode_flag==2){
                if(x[0] > x[dim-1])
                    return time;
            }
            
         }
    
    }
    
    
    return maxtime;
    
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

void timeseries(double *x){
    
    
    for(int i=0;i<dim;i++){
        for(int j=0;j<dim;j++){
            double sum=0;
            if( i > j){
                for(int k=0;k<=j && k<=max_length-i ;k++)
                    //sum += combination(i,i-k) * combination(max_length-i, k) * pow(mu, i-j+2*k) * pow(1.-mu, max_length-i+j-2*k);
                    sum += combination(max_length-i,k) * combination(i, i-j+k) * pow(mu, i-j+2*k) * pow(1.-mu, max_length-i+j-2*k);
                
            }else{
                for(int k=0;k<=max_length-j && k<=i ;k++)
                    sum += combination(max_length-i, j-i+k) * combination(i,k) * pow(mu, j-i+2*k) * pow(1.-mu, max_length-j+i-2*k);
            }
            
            matrix[j][i] = rep_rate[i] * sum;
        }
    }
    
    polymer(x);
}

void sweep(double *x){
    
    int flag = (param_inc>0) - (param_inc<0);
    for(mu=param_str; mu*flag< param_end;mu+=param_inc){
        
        h = init_h;
        
        //initialization of matrix
        for(int i=0;i<dim;i++){
            for(int j=0;j<dim;j++){
                

                double sum=0;
                if( i > j){
                    for(int k=0;k<=j && k<=max_length-i ;k++)
                        //sum += combination(i,i-k) * combination(max_length-i, k) * pow(mu, i-j+2*k) * pow(1.-mu, max_length-i+j-2*k);
                        sum += combination(max_length-i,k) * combination(i, i-j+k) * pow(mu, i-j+2*k) * pow(1.-mu, max_length-i+j-2*k);
                    
                }else{
                    for(int k=0;k<=max_length-j && k<=i ;k++)
                        sum += combination(max_length-i, j-i+k) * combination(i,k) * pow(mu, j-i+2*k) * pow(1.-mu, max_length-j+i-2*k);
                }
                
                matrix[j][i] = rep_rate[i] * sum;
            }
        }
        
        
        double time = polymer(x);
        
        cout << mu;
        double sum=0;
        for(int i=0;i<dim;i++){
            cout << ' ' << x[i]  ;
            sum += x[i] * (1.-2.*i/max_length);
        }
        cout << ' ' << sum << ' ' << time <<  endl;
    }
    
}

void evolution(double *x){
    
    //initialization of matrix
    for(int i=0;i<dim;i++){
        for(int j=0;j<dim;j++){
            double sum=0;
            if( i > j){
                for(int k=0;k<=j && k<=max_length-i ;k++)
                    //sum += combination(i,i-k) * combination(max_length-i, k) * pow(mu, i-j+2*k) * pow(1.-mu, max_length-i+j-2*k);
                    sum += combination(max_length-i,k) * combination(i, i-j+k) * pow(mu, i-j+2*k) * pow(1.-mu, max_length-i+j-2*k);
                
            }else{
                for(int k=0;k<=max_length-j && k<=i ;k++)
                    sum += combination(max_length-i, j-i+k) * combination(i,k) * pow(mu, j-i+2*k) * pow(1.-mu, max_length-j+i-2*k);
            }
            matrix[j][i] = rep_rate[i] * sum;
        }
    }
    
    for(alpha=0.8; alpha < 1.1;alpha+=0.01){

        for(int i=0;i<dim;i++){
            x[i] = 0.0;
        }

        x[0]  = 0.0;
        x[dim-1] = 1.0;
        
        double time = polymer(x);
        
        cout << alpha << ' ' << time << endl;
        /*
        double sum=0;
        for(int i=0;i<dim;i++){
            cout << ' ' << x[i]  ;
            sum += x[i] * (1.-2.*i/max_length);
        }
        cout << ' ' << sum << ' ' << time <<  endl;*/
        
    }
    
}


int main(int argc, char *argv[]){
    
    cout << "# seed mode_f h maxtime interval maxlength alpha(i.e.x^a) (mu) (p_str p_end p_inc)" << endl;
    cout << "#";
    for(int i=1;i<argc;i++){
        cout << ' ' << argv[i];
    }
    cout << endl;

    int i = 1;
    int seed = atoi(argv[i++]);
    
    mode_flag = atoi(argv[i++]);

    h  = atof(argv[i++]); init_h = h;
    maxtime = atof(argv[i++]);
    interval = atof(argv[i++]);
    max_length = atoi(argv[i++]);
    dim = max_length+1;
    
    alpha = atof(argv[i++]);
    
    if(mode_flag==0){
        mu = atof(argv[i++]);
    }
    
    if(mode_flag == 1){
        param_str = atof(argv[i++]);
        param_end = atof(argv[i++]);
        param_inc = atof(argv[i++]);
    }
    
    // Deterministic simulation; no random-number generator required.
    
    
    double *x = new double[dim];
    
    //initialization of fitness of templates
    rep_rate = new double[dim];
    for(int i=0;i<dim;i++)
        rep_rate[i] = 0.1;
    rep_rate[0] = 1.0;
    //rep_rate[dim-1] = 0.9;
    
    //initialization of matrix
    matrix = new double*[dim];
    for(int i=0;i<dim;i++)
        matrix[i] = new double[dim];
    
    nos = new int[dim];
    for(int i=0;i<=max_length;i++){
        nos[i] = combination(max_length, i);
    }
    
    
    for(int i=0;i<dim;i++){
        x[i] = 0.0;
    }

    x[0]  = 1.0;
    //x[dim-1] = .0;
    
 
    
    if(mode_flag==0)
        timeseries(x);
    else if(mode_flag == 1){
        sweep(x);
    }else if (mode_flag==2){
        evolution(x);
    }
    

        
}
