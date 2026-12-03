// CLAUDE REQUIRES PERMISSION TO EDIT
#include "rings_linalg/rings_polys/rings.hpp"
#include <cstdint>
void frac::force_inexact(){
    is_exact = false;
}
bool int128_in_ll(__int128 integer){
    __int128 lower_bound = (__int128)INT64_MIN;
    __int128 upper_bound = (__int128)INT64_MAX;
    return (integer >= lower_bound) && (integer <= upper_bound);
}
int frac::BitCrush(){
    if (int128_in_ll(numerator) && int128_in_ll(denominator)){
        return 0;
    }
    if (numerator == 0){
        return 0;
    }
    if (denominator == 0){
        cout << ":( fail: divide by zero";
        throw("divided by zero :(");
    }
    is_exact = false;
    vector<__int128_t> continued_fraction;
    while (true){
        if (!int128_in_ll(numerator/denominator)){
            __int128_t nd = numerator/denominator;
            while (!int128_in_ll(nd)){
                nd >>= 1;
                numerator >>= 1;
                BitShift++;
            }
        } else if (!int128_in_ll(denominator/numerator)){
            __int128_t dn = denominator/numerator;
            while (!int128_in_ll(dn)){
                dn >>= 1;
                denominator >>= 1;
                BitShift--;
            }
        } else {
            break;
        }
    }
    __int128_t num_current = numerator,
               den_current = denominator;
    while (num_current != 0){
        if (den_current == 0){
            break;
        }
        continued_fraction.push_back(num_current/den_current);
        num_current = num_current % den_current;
        __int128_t tmp = num_current; num_current = den_current;
        den_current = tmp;
    }
    long long current_num = 0; long long current_den = 1;
    for (int i=0; i<continued_fraction.size(); i++){
        __int128_t num_test = 0; __int128_t den_test = 1;
        for (int j=i; j>=0; j--){
            num_test += continued_fraction[j]*den_test;
            __int128_t tmp = num_test;
            num_test = den_test;
            den_test = tmp;
            __int128_t g = gcd_euclid(num_test, den_test);
            num_test /= g; den_test /= g;
        }
        if (int128_in_ll(num_test) && int128_in_ll(den_test)){
            current_num = den_test;
            current_den = num_test;
        } else {
            break;
        }
    }
    if ((current_num == 0) && (current_den == 1)){
        if (numerator == 0){
            return 1;
        }
    }
    numerator = current_num;
    denominator = current_den;
    return 2;
}