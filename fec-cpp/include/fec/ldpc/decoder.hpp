#pragma once
#include "matrix.hpp"
#include "../common/types.hpp"
#include <cmath>
#include <algorithm>
#include <vector>
using namespace std;

namespace fec {
namespace ldpc {

// LDPC декодер, sum-product belief propagation (в лог-области, flooding)
class BPDecoder {
public:
    BPDecoder(const ParityCheckMatrix& H, int max_iter=50) : H_(H), max_iter_(max_iter)
    {
        build_edge_list();
    }

    // декодим: на вход llr с канала, на выход жесткие биты
    BitVec decode(const LLRVec& llr_ch) const {
        int N = H_.N, M = H_.M;
        int E = (int)edges_.size();

        // сообщения бит->проверка Q, проверка->бит R
        vector<float> Q(E), R(E);
        for(int e=0;e<E;e++) Q[e] = llr_ch[edges_[e].var];   // инициализация с канала

        for(int iter=0; iter<max_iter_; iter++){

            // ---- шаг проверочных узлов ----
            for(int c=0;c<M;c++){
                const auto& elist = check_edges_[c];
                int ne = (int)elist.size();
                if(ne==0) continue;

                vector<float> phi_vals(ne);
                float sign_prod = 1.0f;
                for(int i=0;i<ne;i++){
                    float q = Q[elist[i]];
                    phi_vals[i] = phi(fabs(q));
                    if(q>=0) sign_prod *= 1.0f; else sign_prod *= -1.0f;
                }

                // префикс / суффикс суммы (чтобы брать всех кроме текущего)
                vector<float> prefix(ne+1,0.0f), suffix(ne+1,0.0f);
                for(int i=0;i<ne;i++) prefix[i+1] = prefix[i] + phi_vals[i];
                for(int i=ne-1;i>=0;i--) suffix[i] = suffix[i+1] + phi_vals[i];

                for(int i=0;i<ne;i++){
                    float phi_sum = prefix[i] + suffix[i+1];
                    float qi = Q[elist[i]];
                    float sign_i = sign_prod * ((qi>=0)?1.0f:-1.0f);
                    R[elist[i]] = sign_i * phi(phi_sum);
                }
            }

            // ---- шаг бит-узлов ----
            vector<float> total(N);
            for(int v=0;v<N;v++) total[v] = llr_ch[v];
            for(int e=0;e<E;e++) total[edges_[e].var] += R[e];

            for(int e=0;e<E;e++)
                Q[e] = total[edges_[e].var] - R[e];   // вычитаем свое ребро

            // жесткое решение + проверка синдрома
            BitVec hard(N);
            for(int v=0;v<N;v++){
                if(total[v]<0) hard[v]=1; else hard[v]=0;
            }

            BitVec synd = H_.syndrome(hard);
            bool valid = true;
            for(Bit s : synd) if(s){ valid=false; break; }
            if(valid) return hard;   // синдром нулевой - все ок, выходим
        }

        // если не сошлось - возвращаем что есть
        vector<float> total(H_.N);
        for(int v=0;v<H_.N;v++) total[v] = llr_ch[v];
        for(int e=0;e<E;e++) total[edges_[e].var] += R[e];
        BitVec hard(H_.N);
        for(int v=0;v<H_.N;v++) hard[v] = (total[v]<0)?1:0;
        return hard;
    }

private:
    const ParityCheckMatrix& H_;
    int max_iter_;

    struct Edge { int var, chk; };
    vector<Edge> edges_;
    vector<vector<int>> check_edges_;   // проверка -> номера ребер
    vector<float> R;

    void build_edge_list(){
        check_edges_.resize(H_.M);
        for(int c=0;c<H_.M;c++)
            for(int v : H_.rows[c]){
                int e = (int)edges_.size();
                edges_.push_back({v,c});
                check_edges_[c].push_back(e);
            }
    }

    // Phi(x) = -log(tanh(x/2)), сама себе обратная
    static float phi(float x){
        if(x < 1e-9f) return 20.0f;   // чтоб не делить на 0 по сути
        return -log(tanh(x*0.5f));
    }
};

}
}
