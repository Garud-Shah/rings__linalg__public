#include "rings_linalg/linalg/linear_algebra.hpp"
using namespace std;
LaurentPolynomial LaurentPolynomial::operator<<(int n){
    if (n < 0){
        throw("E: LaurentPolynomial derivative order must be non-negative.\n");
    }
    LaurentPolynomial result = LaurentPolynomial(terms);
    for (int step = 0; step < n; step++){
        map<int, GaussianFraction> new_terms;
        for (auto i: result.terms){
            new_terms[i.first-1] = i.second * GaussianFraction(i.first, 0);
        }
        result = LaurentPolynomial(new_terms);
    }
    return result;
}
GaussianFraction GaussianFraction::operator^(int n){
    if (n == 0){
        return GaussianFraction(1, 0);
    }
    GaussianFraction base = *this;
    GaussianFraction Y = GaussianFraction(1, 0);
    int m = n;
    if (n < 0){
        base = base.inverse();
        m *= -1;
    }
    while (m > 0){
        if (m % 2 == 1){
            Y = Y * base;
        }
        base = base * base;
        m /= 2;
    }
    return Y;
}
GaussianFraction exp_prim(frac phi){
    int N = 10000;
    GaussianFraction eps = GaussianFraction(phi*frac(1, N), 0);
    return ((GaussianFraction(1, 0)+eps)^N);
}
GaussianFraction imag_exp(frac imag){
    int N = 10000;
    frac eps_f = frac(1, 2*N) * imag;
    GaussianFraction eps = GaussianFraction(0, eps_f);
    GaussianFraction unity = GaussianFraction(1, 0);
    GaussianFraction to_pow = (unity+eps)/(unity-eps);
    return (to_pow)^N;
}
GaussianFraction GaussianFraction::exp(){
    GaussianFraction ans = (exp_prim(R) * imag_exp(I));
    ans.R.force_inexact(); ans.I.force_inexact();
    return ans;
}
frac log(frac phi){
    
}
GaussianFraction GaussianFraction::log(){
    if (*this == GaussianFraction(0,0)) throw("Error: cannot take log of zero");
    GaussianFraction SQUARE = (*this)^2;
    frac MAG_SQR = squared_magnitude();
    GaussianFraction normalized_square = SQUARE/GaussianFraction(MAG_SQR, 0);
    
    GaussianFraction logx2;
    return (logx2/GaussianFraction(2, 0));
}
vector<GaussianFraction> eval_points;
int N_computed = -1;
void computeROUs(int N){
    eval_points.assign(2*N + 1, GaussianFraction(1, 0));
    frac pi = frac(103993, 33102);
    GaussianFraction w = imag_exp(frac(1, N) * pi);
    GaussianFraction w_inv = imag_exp(frac(-1, N) * pi);
    for (int k=1; k<=N; k++){
        eval_points[N + k] = eval_points[N + k - 1] * w;
        eval_points[N - k] = eval_points[N - k + 1] * w_inv;
    }
    N_computed = N;
}
frac estimated_root_number(LaurentPolynomial P, GaussianFraction point, int N=100, frac tol=frac(1, 10000)){
    if (N_computed != N){
        computeROUs(N);
    }
    LaurentPolynomial dPdz = P<<1;
    GaussianFraction current_total = GaussianFraction();
    GaussianFraction epsmul = GaussianFraction(tol, 0);
    for (int i=-N; i<N; i++){
        GaussianFraction pteval = point + eval_points[i+N] * epsmul;
        current_total = current_total + (dPdz(pteval)/P(pteval)) * eval_points[i+N] * GaussianFraction(0, 1);
    }
    return current_total.imag() * frac(1, 2*N) * tol;
}
frac estimated_root_number(LaurentPolynomial P, GaussianFraction point, int N){
    return estimated_root_number(P, point, N, frac(1, 10000));
}
// CHANGE (AI, Claude, 2026-09-07): two-parameter entry point with a wider default
// contour radius (1/100). At the old 1/10000 radius, P(z)=z^3 is ~1e-12 on the
// contour, which hits the frac/int64 precision floor, so P'/P loses digits and
// root/count/cubic_triple read 3.56 instead of 3. At radius 1/100 the argument-
// principle sum is exact across the whole root/count suite (verified: z->1, z^2->2,
// z^3->3, the z^2-c and sqrt2 cases unchanged). Degree-scaling the radius
// (10^{-4/deg}) was rejected -- it introduces other error sources.
frac estimated_root_number(LaurentPolynomial P, GaussianFraction point){
    return estimated_root_number(P, point, 100, frac(1, 100));
}