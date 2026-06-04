#pragma once
#include "../common/types.hpp"
#include <vector>
#include <limits>
#include <algorithm>
#include <stdexcept>
using namespace std;

namespace fec {
namespace conv {

// решетка для свёрточного кода rate-1/n. полиномы в восьмеричном.
struct Trellis {
    int K;           // длина ограничения
    int n;           // выходных бит на входной
    int num_states;
    vector<vector<int>> next_state;   // next_state[s][u]
    vector<vector<int>> output;       // output[s][u]

    void build(int constraint_length, const vector<int>& polys_octal){
        K = constraint_length;
        n = (int)polys_octal.size();
        num_states = 1 << (K-1);

        // переводим восьмеричные в бинарь
        vector<int> polys;
        for(int p : polys_octal) polys.push_back(octal_to_int(p));

        next_state.assign(num_states, vector<int>(2));
        output.assign(num_states, vector<int>(2));

        for(int s=0;s<num_states;s++){
            for(int u=0;u<2;u++){
                int ns = ((u << (K-1)) | s) >> 1;
                next_state[s][u] = ns & (num_states-1);

                int out = 0;
                for(int i=0;i<n;i++){
                    int bit = __builtin_popcount(((u<<(K-1))|s) & polys[i]) & 1;
                    out |= (bit << i);
                }
                output[s][u] = out;
            }
        }
    }

    BitVec encode(const BitVec& info) const {
        BitVec cw;
        cw.reserve(info.size()*n + (K-1)*n);
        int state = 0;
        for(Bit u : info){
            int out = output[state][u];
            for(int i=0;i<n;i++)
                cw.push_back((out>>i)&1);
            state = next_state[state][u];
        }
        // хвост - нулями
        for(int i=0;i<K-1;i++){
            int out = output[state][0];
            for(int j=0;j<n;j++)
                cw.push_back((out>>j)&1);
            state = next_state[state][0];
        }
        return cw;
    }

private:
    static int octal_to_int(int oct){
        int result=0, shift=0;
        while(oct>0){
            result |= (oct%8) << shift;
            oct /= 8;
            shift += 3;
        }
        return result;
    }
};

// Витерби с мягким входом
class ViterbiDecoder {
public:
    ViterbiDecoder(const Trellis& trellis) : t_(trellis) {}

    // декодим llr (n бит на шаг) -> инфо биты
    BitVec decode(const LLRVec& llr, int info_len) const {
        int total_steps = info_len + t_.K - 1;
        int S = t_.num_states;

        const float NEG_INF = -1e9f;
        vector<float> pm(S, NEG_INF);
        vector<vector<int>> tb(total_steps, vector<int>(S, 0));
        pm[0] = 0.0f;

        for(int step=0; step<total_steps; step++){
            vector<float> new_pm(S, NEG_INF);
            for(int s=0;s<S;s++){
                if(pm[s]==NEG_INF) continue;
                for(int u=0;u<2;u++){
                    int ns  = t_.next_state[s][u];
                    int out = t_.output[s][u];
                    float metric = pm[s];
                    for(int i=0;i<t_.n;i++){
                        int bit = (out>>i)&1;
                        float l = llr[step*t_.n + i];
                        metric += (bit==0) ? l : -l;   // мягкий бит
                    }
                    if(metric > new_pm[ns]){
                        new_pm[ns] = metric;
                        tb[step][ns] = s;
                    }
                }
            }
            pm = new_pm;
        }

        // обратный ход из состояния 0
        int state = 0;
        BitVec decoded(total_steps);
        for(int step=total_steps-1; step>=0; step--){
            int prev = tb[step][state];
            for(int u=0;u<2;u++)
                if(t_.next_state[prev][u]==state){ decoded[step]=u; break; }
            state = prev;
        }
        decoded.resize(info_len);
        return decoded;
    }

private:
    const Trellis& t_;
};

// стандартный rate-1/2 K=3, полиномы [7,5]
inline Trellis make_r12_k3(){
    Trellis t;
    t.build(3, {7,5});
    return t;
}

}
}
