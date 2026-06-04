#pragma once
#include "../common/types.hpp"
#include <vector>
#include <random>
#include <stdexcept>
using namespace std;

namespace fec {
namespace ldpc {

// матрица проверок четности H. храним списками смежности (она разреженная)
struct ParityCheckMatrix {
    int M;   // строки (проверки)
    int N;   // столбцы (биты)
    vector<vector<int>> rows;   // проверка -> номера бит
    vector<vector<int>> cols;   // бит -> номера проверок

    void resize(int m, int n){
        M=m; N=n;
        rows.assign(m, {});
        cols.assign(n, {});
    }

    void set(int r, int c){
        rows[r].push_back(c);
        cols[c].push_back(r);
    }

    // синдром s = H*cw (mod 2)
    BitVec syndrome(const BitVec& cw) const {
        BitVec s(M, 0);
        for(int r=0;r<M;r++)
            for(int c : rows[r])
                s[r] ^= cw[c];
        return s;
    }
};

// генерим случайную регулярную LDPC матрицу
//   dv - вес столбца (степень бит-узла)
//   dc - вес строки (степень проверки)
// M = N*dv/dc проверок.
inline ParityCheckMatrix generate_regular(int N, int dv, int dc, unsigned seed=42){
    if((N*dv) % dc != 0)
        throw invalid_argument("generate_regular: N*dv must be divisible by dc");
    int M = N*dv/dc;

    ParityCheckMatrix H;
    H.resize(M, N);

    mt19937 rng(seed);

    // список ребер: каждый бит-узел дает dv ребер
    vector<int> edge_pool;
    edge_pool.reserve(N*dv);
    for(int i=0;i<N;i++)
        for(int j=0;j<dv;j++)
            edge_pool.push_back(i);
    shuffle(edge_pool.begin(), edge_pool.end(), rng);

    // раскидываем по dc ребер на проверку
    for(int r=0;r<M;r++){
        for(int d=0;d<dc;d++){
            int c = edge_pool[r*dc + d];
            // дубли пропускаем
            bool dup = false;
            for(int cc : H.rows[r]) if(cc==c){ dup=true; break; }
            if(!dup) H.set(r,c);
        }
    }
    return H;
}

}
}
