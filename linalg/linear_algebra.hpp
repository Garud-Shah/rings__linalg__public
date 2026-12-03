#ifndef LIN_ALG_H
#define LIN_ALG_H
#include <iostream>
#include <vector>
#include <string>
#include "rings_linalg/rings_polys/rings.hpp"
using namespace std;
class vec {
    private:
        vector<frac> components;
        int dimension;
    public:
        vec(vector<frac> comp_vec);
        frac get_readout_elem(int i);
        int dim();
        bool is_zero();
        void swap_rows(int row_1, int row_2);
        void add_scaled_row_to_row(int row_from, int row_modify, frac scale);
        void scale_row(int row, frac scale);
        vec operator+(vec v2);
        vec operator-(vec v2);
        frac operator*(vec v2);
        vec operator*(frac f);
        vec operator/(frac f);
};
class matrix {
    private:
        vector<frac> vec_set;
        int rows; int cols;
        frac readout(int row, int col);
        vec get_row(int row);
        vec get_col(int col);
        void push_into_row(vector<frac>&push_vector, int push_row);
    public:
        frac get_elem(int row, int col);
        matrix(vector<frac> vs, int rw, int cl);
        int rw();
        int cl();
        matrix get_self();
        matrix operator*(frac fc);
        matrix operator+(matrix m2);
        matrix operator-(matrix m2);
        matrix operator*(matrix m2);
        bool operator==(matrix m2);
        void swap_rows(int row_1, int row_2);
        void scale_row(int row, frac scale);
        void add_scaled_row_to_row(int row_from, int row_modify, frac scale);
        void print_matrix();
        void print_matrix_aug_vector(vec vc);
        void print_matrix_aug_matrix(matrix M2);
        matrix invert();
        frac det();
};
string Gaussian_Solve(matrix& M, vec& post_transform);
#endif