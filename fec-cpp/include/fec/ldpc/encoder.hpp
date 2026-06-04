#pragma once
#include "matrix.hpp"
#include "../common/types.hpp"
#include <vector>
#include <numeric>
#include <stdexcept>
using namespace std;

namespace fec {
namespace ldpc {

// систематический LDPC энкодер через гаусса в GF(2).
// находит порождающую G=[I|P] из H.
class Encoder {
public:
    Encoder(const ParityCheckMatrix& H) : H_(H), N_(H.N), M_(H.M), K_(H.N-H.M) {
        build();
    }

    int N() const { return N_; }
    int K() const { return K_; }
    int M() const { return M_; }

    BitVec encode(const BitVec& info) const {
        if((int)info.size()!=K_)
            throw invalid_argument("LDPCEncoder: wrong input size");

        BitVec cw(N_, 0);
        // систематическая часть
        for(int i=0;i<K_;i++) cw[col_perm_[i]] = info[i];

        // паритет: p = U*info (mod 2)
        for(int i=0;i<M_;i++){
            Bit p = 0;
            for(int j=0;j<K_;j++)
                p ^= (G_parity_[i][j] & info[j]);
            cw[col_perm_[K_+i]] = p;
        }
        return cw;
    }

private:
    const ParityCheckMatrix& H_;
    int N_, M_, K_;
    vector<vector<Bit>> G_parity_;   // M x K матрица паритета
    vector<int> col_perm_;           // перестановка столбцов

    void build(){
        // плотная M x N матрица
        vector<vector<Bit>> A(M_, vector<Bit>(N_, 0));
        for(int r=0;r<M_;r++)
            for(int c : H_.rows[r]) A[r][c] = 1;

        col_perm_.resize(N_);
        iota(col_perm_.begin(), col_perm_.end(), 0);

        // гаусс чтобы получить [P | I_M]
        int pivot_col = N_-1;
        for(int row=M_-1; row>=0; row--){
            int pc = -1;
            for(int c=pivot_col; c>=row; c--){
                if(A[row][c]){ pc=c; break; }
            }
            if(pc==-1) continue;   // нулевая строка

            if(pc!=pivot_col){
                for(int r2=0;r2<M_;r2++) swap(A[r2][pc], A[r2][pivot_col]);
                swap(col_perm_[pc], col_perm_[pivot_col]);
            }
            for(int r2=0;r2<M_;r2++){
                if(r2!=row && A[r2][pivot_col])
                    for(int c=0;c<N_;c++) A[r2][c] ^= A[row][c];
            }
            pivot_col--;
        }

        // теперь A ~ [P | I_M], столбцы K_..N_-1 это единичная
        G_parity_.assign(M_, vector<Bit>(K_, 0));
        for(int i=0;i<M_;i++)
            for(int j=0;j<K_;j++)
                G_parity_[i][j] = A[i][j];
    }
};

}
}
