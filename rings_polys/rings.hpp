#ifndef RINGS_H
#define RINGS_H
#include <iostream>
#include <string>
#include <vector>
#include <set>
#include <map>
using namespace std;
inline bool in_bounds(int n, int size){
    return ((n >= 0) && (n < size));
}
__int128 gcd_euclid(__int128 i1, __int128 i2);
class frac {
    private:
        __int128 numerator, denominator;
        int BitCrush();
        long long int BitShift = 0;
        bool is_exact = true;
        void simplify();
        frac(__int128 num, __int128 denom, long long int bitshift, bool exact);
    public:
        frac(__int128 num, __int128 denom, long long int BitShift=0);
        long long int num(){return (long long int)numerator;};
        long long int den(){return (long long int)denominator;};
        long long int bitshift(){return BitShift;};
        bool exact(){return is_exact;};
        frac(long long int n);
        void negate();
        void mult_inv();
        frac operator+(frac f2);
        frac operator-(frac f2);
        frac operator*(frac f2);
        frac operator/(frac f2);
        bool operator==(frac f2);
        bool operator!=(frac f2);
        bool is_zero();
        string get_str();
        void force_inexact();
};
class GaussianFraction {
    private:
        frac R, I;
    public:
        GaussianFraction(frac Re, frac Im);
        GaussianFraction conjugate();
        frac real(); frac imag();
        GaussianFraction();
        GaussianFraction inverse();
        frac squared_magnitude();
        GaussianFraction operator+(GaussianFraction C2);
        GaussianFraction operator-(GaussianFraction C2);
        GaussianFraction operator*(GaussianFraction C2);
        GaussianFraction operator/(GaussianFraction C2);
        GaussianFraction exp(); GaussianFraction log();
        GaussianFraction operator^(int N);
        bool operator==(GaussianFraction C2);
        string get_str();
};
class LaurentPolynomial {
    private:
        map<int, GaussianFraction> terms;
        void LaurentSimplify();
    public:
        LaurentPolynomial(map<int, GaussianFraction> T);
        void add_term(int degree, GaussianFraction coeff);
        LaurentPolynomial();
        bool is_zero_poly();
        int degree();
        pair<int, GaussianFraction> leading_term();
        LaurentPolynomial operator+(LaurentPolynomial Poly2);
        LaurentPolynomial operator-(LaurentPolynomial Poly2);
        LaurentPolynomial operator*(LaurentPolynomial Poly2);
        LaurentPolynomial operator<<(int n); // derivative
        pair<LaurentPolynomial, LaurentPolynomial> operator/(LaurentPolynomial Poly2);
        string as_string(string variable);
        GaussianFraction operator()(GaussianFraction X);
};
#endif // RINGS_H
