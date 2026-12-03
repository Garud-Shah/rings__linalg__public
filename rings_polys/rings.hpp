#ifndef RINGS_H
#define RINGS_H
// HUMAN-WRITTEN FILE. Not FULLY or MOSTLY AI-generated: this is the
// original human design, with a small set of AI-assisted bugfixes applied
// on 2026-08-21 by agent Sonnet-numerics. Change made here:
//
//   The frac(num, denom, BitShift) constructors took `long long int` for
//   num/denom, even though the class stores them as __int128. Callers that
//   build a full-width __int128 product (e.g. frac::operator*, which was
//   already fixed to keep its intermediate products at __int128 width so
//   they would not silently overflow) still had to pass that __int128
//   through this narrow-typed constructor. The implicit conversion from
//   __int128 down to long long truncated the value BEFORE simplify()/
//   BitCrush() ever got a chance to see it and shrink it safely. That
//   defeated the entire point of widening the intermediate math: the
//   truncation just happened one step later, silently, with no BitShift
//   bookkeeping and no is_exact flag set.
//
//   Fixed by widening both constructors (the public 3-arg one and the
//   private 4-arg one) to take __int128 num/denom directly, matching the
//   member types. Now BitCrush() is the only place a large value ever gets
//   cut down, and it does so with is_exact correctly marked false. See
//   rings.cpp for the matching fix to frac::operator+ (and the mult_inv
//   swap), which had the same truncate-before-crush bug in its local
//   variables.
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
        // Narrowing here is safe: every constructor ends in simplify() ->
        // BitCrush(), so both parts are already inside the signed 64-bit range
        // by the time any caller can reach these.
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
        // degree() cannot signal "empty": -1 is a legitimate Laurent degree.
        // Ask is_zero_poly() first whenever the answer has to be unambiguous.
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
