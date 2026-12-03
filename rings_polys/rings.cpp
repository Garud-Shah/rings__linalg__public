#include <iostream>
#include <vector>
#include <set>
#include <map>
#include "rings_linalg/rings_polys/rings.hpp"
using namespace std;
// Arithmatic
    __int128 gcd_euclid(__int128 i1, __int128 i2){
        __int128 INTCOPY_1 = i1 < 0 ? -i1 : i1;
        __int128 INTCOPY_2 = i2 < 0 ? -i2 : i2;
        while (true){
            if (INTCOPY_1 == 0){
                return INTCOPY_2;
            } else if (INTCOPY_2 == 0){
                return INTCOPY_1;
            } else if (INTCOPY_1 >= INTCOPY_2){
                INTCOPY_1 %= INTCOPY_2;
            } else {
                INTCOPY_2 %= INTCOPY_1;
            }
        }
    }
    __int128 absolute(__int128 x){
        if (x >= 0){
            return x;
        } else {
            return -x;
        }
    }
void frac::simplify(){
    if (denominator == 0){
        throw("E: frac constructed with a zero denominator.\n");
    }
    if (numerator != 0){
        if (denominator < 0){
            numerator *= -1;
            denominator *= -1;
        }
    __int128 gcd = gcd_euclid(absolute(numerator), absolute(denominator));
    numerator /= gcd;
    denominator /= gcd;
    } else {
        denominator = 1;
    }
    BitCrush();
}
frac::frac(__int128 num, __int128 denom, long long int bitshift):
    numerator(num), denominator(denom), BitShift(bitshift)
{
    simplify();
    if (bitshift != 0){
        is_exact = false;
    }
}
frac::frac(long long int n): numerator(n), denominator(1) {}
void frac::negate(){
    numerator *= -1;
}
void frac::mult_inv(){
    // corrupted mid-swap.
    __int128 tmp = denominator;
    denominator = numerator;
    numerator = tmp;
    BitShift *= -1;
    simplify();
}
__int128_t shift(__int128_t x, int n){
    if (n <= 0) return x;
    if (n >= 127) return (x < 0) ? -1 : 0;
    return x >> n;
}
frac frac::operator+(frac f2){
    if (f2.numerator == 0) return *this;
    if (numerator == 0)   return f2;
    long long bmax = max(BitShift, f2.BitShift);
    long long s1 = bmax - BitShift;        // >= 0
    long long s2 = bmax - f2.BitShift;     // >= 0
    if (s1 >= 127){
        return f2;
    } else if (s2 >= 127){
        return *this;
    }
    __int128 n1 = shift(numerator, (int)s1);
    __int128 n2 = shift(f2.numerator, (int)s2);
    __int128 add_nm = n1 * f2.denominator + denominator * n2;
    __int128 add_dn = f2.denominator * denominator;
    frac r = frac(add_nm, add_dn, bmax);
    if (!is_exact || !f2.is_exact){
        r.force_inexact();
    }
    return r;
}
frac frac::operator-(frac f2){
    frac neg_frac = f2;
    neg_frac.negate();
    return (frac(numerator, denominator, BitShift) + neg_frac);
}
frac frac::operator*(frac f2){
    __int128 num = numerator*f2.numerator;
    __int128 den = denominator*f2.denominator;
    long long NewBitShift = BitShift + f2.BitShift;
    frac r = frac(num, den, NewBitShift);
    if (!is_exact || !f2.is_exact){
        r.force_inexact();
    }
    return r;
}
frac frac::operator/(frac f2){
    frac flip_frac = f2;
    flip_frac.mult_inv();
    frac lhs = frac(numerator, denominator, BitShift);
    if (!is_exact){
        lhs.force_inexact();
    }
    return (lhs * flip_frac);
}
bool frac::operator==(frac f2){
    return (
        (numerator==f2.numerator) && 
        (denominator==f2.denominator)
    );
}
bool frac::operator!=(frac f2){
    return !(
        (numerator==f2.numerator) && 
        (denominator==f2.denominator)
    );
}
bool frac::is_zero(){
    return (numerator == 0);
}
string frac::get_str(){
    if (denominator != 1){
        return ("\\frac{"+to_string((long long)numerator)+"}{"+to_string((long long)denominator)+"}");
    } else {
        return to_string((long long)numerator);
    }
}
frac GaussianFraction::real(){
    return R;
};
frac GaussianFraction::imag(){
    return I;
}
GaussianFraction GaussianFraction::conjugate(){
    return GaussianFraction(R, frac(-1) * I);
}
GaussianFraction::GaussianFraction(): R(frac(0)), I(frac(0)){}
GaussianFraction::GaussianFraction(frac Re, frac Im): R(Re), I(Im){}
GaussianFraction GaussianFraction::inverse(){
    return GaussianFraction(R / (R*R + I*I), frac(-1) * I / (R*R + I*I));
}
frac GaussianFraction::squared_magnitude(){
    return (R*R + I*I);
}
GaussianFraction GaussianFraction::operator+(GaussianFraction C2){
    return GaussianFraction(R + C2.R, I + C2.I);
}
GaussianFraction GaussianFraction::operator-(GaussianFraction C2){
    return GaussianFraction(R - C2.R, I - C2.I);
}
GaussianFraction GaussianFraction::operator*(GaussianFraction C2){
    return GaussianFraction(R * C2.R - I * C2.I, R * C2.I + I * C2.R);
}
GaussianFraction GaussianFraction::operator/(GaussianFraction C2){
    return GaussianFraction(R, I) * C2.inverse();
}
bool GaussianFraction::operator==(GaussianFraction C2){
    return ((R == C2.R) && (I == C2.I));
}
string GaussianFraction::get_str(){
    if (R == 0 && I == 0){
        return "0";
    } else if (R == 0){
        return (I.get_str() + "i");
    } else if (I == 0){
        return (R.get_str());
    } else {
        long long int lcm = (I.den() * R.den())/gcd_euclid(I.den(), R.den());
        long long int i_top = I.num() * (lcm / I.den());
        long long int r_top = R.num() * (lcm / R.den());
        string sign = (i_top >= 0) ? "+" : "";
        return ("\\frac{" + to_string(r_top) + sign + to_string(i_top) + "i}{" + to_string(lcm) + "}");
    }
}
void LaurentPolynomial::LaurentSimplify(){
    vector<int> to_erase = {};
    for (auto i: terms){
        if (i.second == GaussianFraction()){
            to_erase.push_back(i.first);
        }
    }
    for (auto i: to_erase){
        terms.erase(i);
    }
}

LaurentPolynomial::LaurentPolynomial(map<int, GaussianFraction> T): terms(T){
    LaurentSimplify();
}
void LaurentPolynomial::add_term(int degree, GaussianFraction coeff){
    if (terms.find(degree) == terms.end()){
        terms[degree] = coeff;
    } else {
        terms[degree] = terms[degree] + coeff;
    }
}
LaurentPolynomial::LaurentPolynomial(): terms({}){}
// Fix: is_zero_poly() was declared in rings.hpp (and relied on by the
// header's own comment on degree(), and now by operator/ above) but was
// never defined anywhere - a link error waiting to happen the moment
// anything called it. Added here: a polynomial is zero once
// LaurentSimplify() has dropped every explicit-zero coefficient and the
// term map is actually empty.
bool LaurentPolynomial::is_zero_poly(){
    LaurentSimplify();
    return terms.empty();
}
int LaurentPolynomial::degree(){
    if (!terms.empty()) {
        int kv = (prev(terms.end())->first);
        return kv;
    } else {
        return -1;
    }
}
pair<int, GaussianFraction> LaurentPolynomial::leading_term(){
    LaurentSimplify();
    if (!terms.empty()) {
        pair<int, GaussianFraction> kv = *prev(terms.end());
        return kv;
    } else {
        return {0, GaussianFraction(0,0)};
    }
}
LaurentPolynomial LaurentPolynomial::operator+(LaurentPolynomial Poly2){
    LaurentPolynomial output = LaurentPolynomial(terms);
    for (auto i: Poly2.terms){
        output.add_term(i.first, i.second);
    }
    output.LaurentSimplify();
    return output;
}
LaurentPolynomial LaurentPolynomial::operator-(LaurentPolynomial Poly2){
    LaurentPolynomial output = LaurentPolynomial(terms);
    for (auto i: Poly2.terms){
        output.add_term(i.first, GaussianFraction(-1, 0) * i.second);
    }
    output.LaurentSimplify();
    return output;
}
LaurentPolynomial LaurentPolynomial::operator*(LaurentPolynomial Poly2){
    LaurentPolynomial output = LaurentPolynomial();
    Poly2.LaurentSimplify();
    for (auto i: Poly2.terms){
        map<int, GaussianFraction> pre_Laurent = {};
        for (auto j: terms){
            output.add_term(i.first + j.first, i.second * j.second);
        }
    }
    output.LaurentSimplify();
    return output;
}
pair<LaurentPolynomial, LaurentPolynomial> LaurentPolynomial::operator/(LaurentPolynomial Poly2){
    Poly2.LaurentSimplify();
    if (Poly2.is_zero_poly()){
        cerr << "Divide by zero (LaurentPolynomial)!";
        throw("Divide by zero for Laurent Polynomial!");
    }
    LaurentPolynomial running = LaurentPolynomial(terms);
    LaurentPolynomial quotient = LaurentPolynomial();
    long long div_guard = (long long)running.degree() - (long long)Poly2.degree() + 2;
    if (div_guard < 1){
        div_guard = 1;
    }
    while (!running.is_zero_poly() && running.degree() >= Poly2.degree() && div_guard-- > 0){
        running.LaurentSimplify();
        LaurentPolynomial scale_factor = LaurentPolynomial({{running.degree() - Poly2.degree(), running.leading_term().second / Poly2.leading_term().second}});
        quotient = quotient + scale_factor;
        running = running - scale_factor * Poly2;
    }
    running.LaurentSimplify();
    return {quotient, running};
}
string LaurentPolynomial::as_string(string var){
    LaurentSimplify();
    string s = ""; bool first = true;
    if (terms.size() == 0){
        return "0";
    }
    for (auto i: terms){
        string coeff = i.second.get_str();
        string term_str = var + "^{" + to_string(i.first) + "}" + coeff;
        bool negative = (!coeff.empty()) && (coeff[0] == '-');
        if (!first && !negative){
            s += "+";
        }
        s += term_str;
        first = false;
    }
    return s;
}
GaussianFraction LaurentPolynomial::operator()(GaussianFraction X){
    GaussianFraction output = GaussianFraction();
    for (auto i: terms){
        output = output + (X^i.first) * i.second;
    }
    return output;
}