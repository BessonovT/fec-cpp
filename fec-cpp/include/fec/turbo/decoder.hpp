#pragma once
#include "trellis.hpp"
#include "../common/types.hpp"
#include "../common/interleaver.hpp"
#include <cmath>
#include <algorithm>
#include <stdexcept>
using namespace std;

namespace fec {
namespace turbo {

// BCJR (MAP) декодер для одного RSC компонента
class BCJRDecoder {
public:
    BCJRDecoder(int K) : K_(K), S_(RSCTrellis::NUM_STATES) {}

    // на вход: систематика, паритет, априорная La. на выход - extrinsic Le.
    LLRVec decode(const LLRVec& llr_sys, const LLRVec& llr_par, const LLRVec& La) const {
        RSCTrellis tr;

        // метрика ветки gamma(s,u,t) - считаем на лету
        auto gamma = [&](int s, int u, int t){
            auto& trans = tr.tr[s][u];
            int sys = (trans.output >> 1) & 1;
            int par = trans.output & 1;
            float la = (t<K_) ? La[t] : 0.0f;
            float ls = (t<K_) ? llr_sys[t] : 0.0f;
            float lp = (t<(int)llr_par.size()) ? llr_par[t] : 0.0f;
            float lsys = (sys?-1.0f:1.0f)*(ls+la);
            float lpar = (par?-1.0f:1.0f)*lp;
            return 0.5f*lsys + 0.5f*lpar;
        };

        const float NEG_INF = -1e9f;

        // прямой проход alpha
        vector<vector<float>> alpha(K_+1, vector<float>(S_, NEG_INF));
        alpha[0][0] = 0.0f;
        for(int t=0;t<K_;t++)
            for(int s=0;s<S_;s++){
                if(alpha[t][s]==NEG_INF) continue;
                for(int u=0;u<2;u++){
                    int ns = tr.tr[s][u].next;
                    float g = gamma(s,u,t);
                    alpha[t+1][ns] = lse(alpha[t+1][ns], alpha[t][s]+g);
                }
            }

        // обратный проход beta
        vector<vector<float>> beta(K_+1, vector<float>(S_, NEG_INF));
        // решетка НЕ терминирована (хвост откинут вызывающим кодом), поэтому
        // beta в конце - равномерно, а не "точно в состоянии 0"
        for(int s=0;s<S_;s++) beta[K_][s] = 0.0f;
        for(int t=K_-1;t>=0;t--)
            for(int ns=0;ns<S_;ns++){
                for(int s=0;s<S_;s++)
                    for(int u=0;u<2;u++)
                        if(tr.tr[s][u].next==ns){
                            float g = gamma(s,u,t);
                            beta[t][s] = lse(beta[t][s], beta[t+1][ns]+g);
                        }
            }

        // считаем extrinsic LLR
        LLRVec Le(K_);
        for(int t=0;t<K_;t++){
            float L0 = NEG_INF, L1 = NEG_INF;
            for(int s=0;s<S_;s++){
                if(alpha[t][s]==NEG_INF) continue;
                for(int u=0;u<2;u++){
                    int ns = tr.tr[s][u].next;
                    float g = gamma(s,u,t);
                    float m = alpha[t][s] + g + beta[t+1][ns];
                    if(u==0) L0 = lse(L0,m); else L1 = lse(L1,m);
                }
            }
            float L_total = L0 - L1;
            Le[t] = L_total - La[t] - llr_sys[t];   // только добавленное знание
        }
        return Le;
    }

private:
    int K_, S_;

    // max* = log(exp(a)+exp(b))
    static float lse(float a, float b){
        if(a==-1e9f) return b;
        if(b==-1e9f) return a;
        float diff = fabs(a-b);
        return max(a,b) + log1p(exp(-diff));
    }
};

// итеративный турбо декодер
class Decoder {
public:
    Decoder(const RandomInterleaver& il, int iterations=6)
        : il_(il), K_(il.size()), iters_(iterations), bcjr_(il.size()), use_qpp_(false) {}

    Decoder(const QPPInterleaver& il, int iterations=6)
        : il2_(il), K_(il.K()), iters_(iterations), bcjr_(il.K()), use_qpp_(true) {}

    // декодим 3K перемешанных llr (sys,par1,par2) -> K бит
    BitVec decode(const LLRVec& llr) const {
        LLRVec llr_sys(K_), llr_par1(K_), llr_par2(K_);
        for(int i=0;i<K_;i++){
            llr_sys[i]  = llr[3*i];
            llr_par1[i] = llr[3*i+1];
            llr_par2[i] = llr[3*i+2];
        }

        LLRVec La(K_, 0.0f);
        for(int it=0;it<iters_;it++){
            // декодер 1
            LLRVec Le1 = bcjr_.decode(llr_sys, llr_par1, La);

            // перемешиваем для декодера 2
            LLRVec Le1_i = use_qpp_ ? il2_.interleave_llr(Le1) : il_.interleave_llr(Le1);
            LLRVec sys_i = use_qpp_ ? il2_.interleave_llr(llr_sys) : il_.interleave_llr(llr_sys);

            // декодер 2
            LLRVec Le2 = bcjr_.decode(sys_i, llr_par2, Le1_i);

            // обратно перемешиваем -> станет априорной на след итерации
            La = use_qpp_ ? il2_.deinterleave_llr(Le2) : il_.deinterleave_llr(Le2);
        }

        // жесткое решение
        BitVec out(K_);
        for(int i=0;i<K_;i++)
            out[i] = (llr_sys[i]+La[i] >= 0) ? 0 : 1;
        return out;
    }

    int K() const { return K_; }

private:
    RandomInterleaver il_;
    QPPInterleaver il2_{40};
    int K_, iters_;
    BCJRDecoder bcjr_;
    bool use_qpp_;
};

}
}
