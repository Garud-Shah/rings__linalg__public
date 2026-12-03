#include "rings_linalg/linalg/linear_algebra.hpp"
// HUMAN-WRITTEN FILE. Not FULLY or MOSTLY AI-generated: this is the
// original human design of matrix/vec/Gaussian_Solve, with a small set of
// AI-assisted bugfixes applied on 2026-08-21 by agent Sonnet-numerics-2.
// Summary of changes:
//  1. matrix::operator+(): the dimension check used `&&` instead of `||`,
//     so it only threw when BOTH row count and column count mismatched.
//     A matrix with the right column count but wrong row count (or vice
//     versa) passed the check and then read/wrote out of bounds. Now `||`.
//  2. matrix::det(): completely broken, now rewritten.
//     - It built a throwaway `inverse` matrix from an empty `pre_inverse`
//       vector (leftover copy-paste from invert()), which fails the
//       rows*cols size check in the constructor and throws on every call
//       before any determinant math runs. That dead matrix and its unused
//       add_scaled_row_to_row() calls are removed.
//     - It accumulated `sf` (1 / pivot) into the running product instead
//       of the pivot itself, so the result was the reciprocal of the
//       determinant, not the determinant.
//     - Row swaps (taken when the pivot column is zero) never flipped the
//       sign of the accumulator, so any matrix needing a swap got the
//       wrong sign.
//     - A singular matrix (a zero column with no row below to swap in)
//       left rows unprocessed but still returned the product of whatever
//       pivots were found instead of 0. Now returns frac(0) whenever not
//       every row was reduced to a pivot.
using namespace std;
frac matrix::readout(int row, int col){
    if (!in_bounds(row, rows)){
        throw("E: Cannot read out-of-bounds member of matrix.\n");
    }
    if (!in_bounds(col, cols)){
        throw("E: Cannot read out-of-bounds member of matrix.\n");
    }
    int index = row * cols + col;
    /* 
        Indexing sequence:
            cl\/
        0 rw -> 0   1   2   3
        1 rw -> 4   5   6   7
        2 rw -> 8   9   10  11
    */
    return vec_set[index];
}
vec matrix::get_row(int row){
    if (!in_bounds(row, rows)){
        throw("E: Cannot read out-of-bounds row or column of matrix.\n");
    }
    vector<frac> vc;
    for (int i=0; i<cols; i++){
        vc.push_back(readout(row, i));
    }
    return vec(vc);
}
vec matrix::get_col(int col){
    if (!in_bounds(col, cols)){
        throw("E: Cannot read out-of-bounds row or column of matrix.\n");
    }
    vector<frac> vc;
    for (int i=0; i<rows; i++){
        vc.push_back(readout(i, col));
    }
    return vec(vc);
}
void matrix::push_into_row(vector<frac>&push_vector, int push_row){
    if (!in_bounds(push_row, rows)){
        throw("E: Attempt to edit out-of-bounds element of matrix.");
    }
    if (push_vector.size() != cols){
        throw("E: Cannot force vector of bad length into row of matrix.");
    }
    for (int i=0; i<cols; i++){
        int index = push_row * cols + i;
        vec_set[index] = push_vector[i];
    }
}
frac matrix::get_elem(int row, int col){
    return readout(row, col);
}
matrix::matrix(vector<frac> vs, int rw, int cl): vec_set(vs), rows(rw), cols(cl){
    if (rw*cl != vs.size()){
        throw("E: Invalid dimensions for matrix.\n");
    }
}
int matrix::rw(){
    return rows;
}
int matrix::cl(){
    return cols;
}
matrix matrix::get_self(){
    return matrix(vec_set, rows, cols);
}
matrix matrix::operator*(frac fc){
    vector<frac> fracs = {};
    for (int i=0; i<rows; i++){
        for (int j=0; j<cols; j++){
            frac nw = fc*readout(i, j);
            fracs.push_back(nw);
        }
    }
    return matrix(fracs, rows, cols);
}
matrix matrix::operator+(matrix m2){
    if ((m2.rows != rows) || (m2.cols != cols)){
        throw("Cannot add or subtract matrices in distinct vector spaces.\n");
    }
    vector<frac> fracs = {};
    for (int i=0; i<rows; i++){
        for (int j=0; j<cols; j++){
            frac nw = readout(i, j) + m2.readout(i,j);
            fracs.push_back(nw);
        }
    }
    return matrix(fracs, rows, cols);
}
matrix matrix::operator-(matrix m2){
    return (matrix(vec_set, rows, cols)+m2*(-1));
}
matrix matrix::operator*(matrix m2){
    if (m2.rows != cols){
        throw("Cannot multiply matrices with incompatible domain and range.\n");
    }
    vector<frac> fracs = {};
    for (int i=0; i<rows; i++){
        for (int j=0; j<m2.cols; j++){
            vec row_curr_m1 = get_row(i);
            vec col_curr_m2 = m2.get_col(j);
            frac entry = row_curr_m1*col_curr_m2;
            fracs.push_back(entry);
        }
    }
    return matrix(fracs, rows, m2.cols);
}
bool matrix::operator==(matrix m2){
    if (m2.rows != rows){
        return false;
    }
    if (m2.cols != cols){
        return false;
    }
    for (int i=0; i<rows*cols; i++){
        if (!(m2.vec_set[i] == vec_set[i])){
            return false;
        }
    }
    return true;
}
void matrix::swap_rows(int row_1, int row_2){
    vector<frac> row_1_save, row_2_save;
    for (int i=0; i<cols; i++){
        row_1_save.push_back(readout(row_1, i));
        row_2_save.push_back(readout(row_2, i));
    }
    push_into_row(row_1_save, row_2);
    push_into_row(row_2_save, row_1);
}
void matrix::scale_row(int row, frac scale){
    for (int i=0; i<cols; i++){
        vec_set[row*cols + i] = vec_set[row*cols + i]*scale;
    }
}
void matrix::add_scaled_row_to_row(int row_from, int row_modify, frac scale){
    for (int i=0; i<cols; i++){
        vec_set[row_modify*cols + i] = vec_set[row_modify*cols + i] + vec_set[row_from*cols + i]*scale;
    }
}
void matrix::print_matrix(){
    cout << "\n";
    cout << "\\begin{array}{";
    matrix M = get_self();
    for (int i=0; i<M.cl(); i++){
        cout <<"c";
    }
    cout << "}\n";
    for (int i=0; i<M.rw(); i++){
        for (int j=0; j<M.cl(); j++){
            cout << (M.get_elem(i,j)).get_str();
            if (j != (M.cl()-1)){
                cout << " & ";
            }
        }
        if (i != (rows - 1)){
            cout << " \\\\";
        }
        cout << "\n";
    }
    cout << "\\end{array}";
}
void matrix::print_matrix_aug_vector(vec vc){
    if (vc.dim() != rows){
        throw("Cannot augment matrices with bad dimensions!");
    }
    cout << "\n";
    cout << "\\begin{array}{";
    matrix M = get_self();
    for (int i=0; i<M.cl(); i++){
        cout <<"c";
    }
    cout << "|c}\n";
    for (int i=0; i<M.rw(); i++){
        for (int j=0; j<M.cl(); j++){
            cout << (M.get_elem(i,j)).get_str() << " & ";
        }
        cout << (vc.get_readout_elem(i)).get_str();
        if (i != (M.rw() - 1)){
            cout << "\\\\";
        }
        cout << "\n";
    }
    cout << "\\end{array}";
}
void matrix::print_matrix_aug_matrix(matrix M2){
    if (M2.rw() != rows){
        throw("Cannot augment matrices with bad dimensions!");
    }
    cout << "\n";
    cout << "\\begin{array}{";
    matrix M = get_self();
    for (int i=0; i<M.cl(); i++){
        cout <<"c";
    }
    cout << "|";
    for (int i=0; i<M2.cl(); i++){
        cout <<"c";
    }
    cout << "}\n";
    for (int i=0; i<M.rw(); i++){
        for (int j=0; j<M.cl(); j++){
            cout << (M.get_elem(i,j)).get_str() << " & ";
        }
        for (int j=0; j<M2.cl(); j++){
            cout << (M2.get_elem(i,j)).get_str();
            if (j != (M2.cl() - 1)){
                cout << " & ";
            }
        }
        if (i != (M.rw() - 1)){
            cout << "\\\\";
        }
        cout << "\n";
    }
    cout << "\\end{array}";
}
matrix matrix::invert(){ // RREF form can be handled by ignoring the return value for "post_transform".
    if (rows != cols){
        throw("Cannot invert non-square matrix.\n");
    }
    int col_to_process = 0;
    int row_to_process = 0;
    string log = ""; 
    matrix M = get_self();
    int N = M.rw();
    vector<frac> pre_inverse;
    pre_inverse.push_back(frac(1));
    for (int i=0; i<(N-1); i++){
        for (int j=0; j<N; j++){
            pre_inverse.push_back(frac(0));
        }
        pre_inverse.push_back(frac(1));
    }
    matrix inverse = matrix(pre_inverse, N, N);
    matrix id = inverse;
    while ((row_to_process < N) && (col_to_process < N)){
        // Get pivot element
        if (row_to_process >= N){
            break;
        }
        if (col_to_process >= M.cl()){
            break;
        }
        if (M.get_elem(row_to_process, col_to_process) == frac(0)){
            bool need_to_advance = true;
            for (int i=(row_to_process+1); i<N; i++){
                if (M.get_elem(i, col_to_process) != frac(0)){
                    inverse.swap_rows(i, row_to_process);
                    M.swap_rows(i, row_to_process);
                    need_to_advance = false;
                    break;
                }
            }
            if (need_to_advance){
                col_to_process++;
            }
        } else { // Pivoting time!
            frac sf = frac(1)/(M.get_elem(row_to_process, col_to_process));
            M.scale_row(row_to_process, sf);
            inverse.scale_row(row_to_process, sf);
            for (int i=0; i<N; i++){
                if (i == row_to_process){
                    continue;
                }
                frac scale_factor = frac(-1)*M.get_elem(i, col_to_process);
                inverse.add_scaled_row_to_row(row_to_process, i, scale_factor);
                M.add_scaled_row_to_row(row_to_process, i, scale_factor);
            }
            row_to_process++; col_to_process++;
        }
    }
    if (M == id){
        return inverse;
    } else {
        throw("Non-invertible matrix; cannot invert.");
    }
}
frac matrix::det(){
    if (rows != cols){
        throw("Cannot compute determinant of non-square matrix.\n");
    }
    int col_to_process = 0;
    int row_to_process = 0;
    matrix M = get_self();
    int N = M.rw();
    frac determinant = 1;
    while ((row_to_process < N) && (col_to_process < N)){
        // Get pivot element
        if (M.get_elem(row_to_process, col_to_process) == frac(0)){
            bool need_to_advance = true;
            for (int i=(row_to_process+1); i<N; i++){
                if (M.get_elem(i, col_to_process) != frac(0)){
                    M.swap_rows(i, row_to_process);
                    determinant = determinant * frac(-1); // row swap flips the sign of det
                    need_to_advance = false;
                    break;
                }
            }
            if (need_to_advance){
                col_to_process++;
            }
        } else { // Pivoting time!
            frac pivot = M.get_elem(row_to_process, col_to_process);
            frac sf = frac(1)/pivot;
            determinant = determinant * pivot; // accumulate the pivot itself, not its reciprocal
            M.scale_row(row_to_process, sf);
            for (int i=0; i<N; i++){
                if (i == row_to_process){
                    continue;
                }
                frac scale_factor = frac(-1)*M.get_elem(i, col_to_process);
                M.add_scaled_row_to_row(row_to_process, i, scale_factor);
            }
            row_to_process++; col_to_process++;
        }
    }
    if (row_to_process < N){
        // Not every row found a pivot: the matrix is singular.
        return frac(0);
    }
    return determinant;
}
string Gaussian_Solve(matrix& M, vec& post_transform){ // RREF form can be handled by ignoring the return value for "post_transform".
    int col_to_process = 0;
    int row_to_process = 0;
    string log = "";
    while ((row_to_process < M.rw()) && (col_to_process < M.cl())){
        // Get pivot element
        if (row_to_process >= M.rw()){
            break;
        }
        if (col_to_process >= M.cl()){
            break;
        }
        if (M.get_elem(row_to_process, col_to_process) == frac(0)){
            bool need_to_advance = true;
            for (int i=(row_to_process+1); i<M.rw(); i++){
                if (M.get_elem(i, col_to_process) != frac(0)){
                    post_transform.swap_rows(i, row_to_process);
                    M.swap_rows(i, row_to_process);
                    string log_add = "Swapped rows R_"+to_string(i)+" and R_"+to_string(row_to_process);
                    log += (log_add+"\n");
                    need_to_advance = false;
                    break;
                }
            }
            if (need_to_advance){
                col_to_process++;
            }
        } else { // Pivoting time!
            frac sf = frac(1)/(M.get_elem(row_to_process, col_to_process));
            // cout << (M.get_elem(row_to_process, col_to_process)).get_str();
            // cout << (frac(1)/(M.get_elem(row_to_process, col_to_process))).get_str();
            M.scale_row(row_to_process, sf);
            post_transform.scale_row(row_to_process, sf);
            string log_add = "Multiplied row R_"+to_string(row_to_process+1)+" by "+sf.get_str();
            log += (log_add+"\n");
            for (int i=0; i<M.rw(); i++){
                if (i == row_to_process){
                    continue;
                }
                frac scale_factor = frac(-1)*M.get_elem(i, col_to_process);
                post_transform.add_scaled_row_to_row(row_to_process, i, scale_factor);
                M.add_scaled_row_to_row(row_to_process, i, scale_factor);
                string log_add = "Added "+scale_factor.get_str()+"R_"+to_string(row_to_process+1)+ " to R_"+to_string(i);
                log += (log_add+"\n");
            }
            row_to_process++; col_to_process++;
        }
        cout << "\n";
        cout << "\\begin{array}{";
        for (int i=0; i<M.cl(); i++){
            cout <<"c";
        }
        cout << "|c}\n";
        for (int i=0; i<M.rw(); i++){
            for (int j=0; j<M.cl(); j++){
                cout << (M.get_elem(i,j)).get_str() << "&";
            }
            if (i != M.rw()){
                cout << (post_transform.get_readout_elem(i)).get_str() << "\\\\\n";
            }
        }
        cout << "\\end{array}";
    }
    cout << "\n\n";
    return log;
}