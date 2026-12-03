#include <iostream>
#include <vector>
#include <string>
#include "rings_linalg/linalg/linear_algebra.hpp"
using namespace std;
vec::vec(vector<frac> comp_vec): components(comp_vec), dimension(comp_vec.size()){}
frac vec::get_readout_elem(int i){
    if (!in_bounds(i, dimension)){
        throw("E: Cannot read out-of-bounds member of vector.\n");
    }
    return components[i];
}
int vec::dim(){
    return dimension;
}
bool vec::is_zero(){
    for (auto i: components){
        if (!i.is_zero()){
            return false;
        }
    }
    return true;
}
void vec::swap_rows(int row_1, int row_2){
    frac buff = components[row_2];
    components[row_2] = components[row_1];
    components[row_1] = buff;
}
void vec::add_scaled_row_to_row(int row_from, int row_modify, frac scale){
    components[row_modify] = components[row_modify] + components[row_from]*scale;
}
void vec::scale_row(int row, frac scale){
    components[row] = components[row]*scale;
}
vec vec::operator+(vec v2){
    if (v2.dimension != dimension){
        throw("E: Cannot add or subtract vectors with different dimension!\n");
    }
    vector<frac> new_vec;
    for (int i=0; i<dimension; i++){
        frac new_comp = components[i] + v2.components[i];
        new_vec.push_back(new_comp);
    }
    return vec(new_vec);
}
vec vec::operator-(vec v2){
    if (v2.dimension != dimension){
        throw("E: Cannot add or subtract vectors with different dimension!\n");
    }
    vector<frac> new_vec;
    for (int i=0; i<dimension; i++){
        frac new_comp = components[i] - v2.components[i];
        new_vec.push_back(new_comp);
    }
    return vec(new_vec);
}
frac vec::operator*(vec v2){
    frac running_total = 0;
    for (int i=0; i<dimension; i++){
        frac add = components[i]*v2.components[i];
        running_total = add + running_total;
    }
    return running_total;
}
vec vec::operator*(frac f){
    vector<frac> new_vec;
    for (int i=0; i<dimension; i++){
        frac new_comp = components[i]*f;
        new_vec.push_back(new_comp);
    }
    return vec(new_vec);
}
vec vec::operator/(frac f){
    vector<frac> new_vec;
    for (int i=0; i<dimension; i++){
        frac new_comp = components[i]/f;
        new_vec.push_back(new_comp);
    }
    return vec(new_vec);
}