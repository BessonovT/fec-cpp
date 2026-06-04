#pragma once
#include "../common/types.hpp"
#include <vector>
#include <algorithm>
#include <numeric>
#include <cmath>
#include <stdexcept>
using namespace std;

namespace fec {
namespace polar {

// полярное преобразование (бабочка), in-place, длина N=2^n
inline void polar_transform(BitVec& u){
    int N = (int)u.size();
    for(int step=N/2; step>=1; step/=2)
        for(int i=0;i<N;i+=2*step)
            for(int j=0;j<step;j++)
                u[i+j] ^= u[i+j+step];
}

// порядок надежности через параметр Бхаттачарьи.
// возвращает индексы от самого надежного к самому плохому.
inline vector<int> reliability_order(int N){
    // рекурсия удвоения каналов Арикана. стартуем с одного канала Z=0.5,
    // каждый уровень делит на "хуже" (2Z-Z^2) и "лучше" (Z^2).
    // натуральный порядок индексов (без bit-reversal) - под polar_transform.
    vector<double> Z(1, 0.5);
    while((int)Z.size() < N){
        int m = (int)Z.size();
        vector<double> next(2*m);
        for(int i=0;i<m;i++){
            double z = Z[i];
            next[2*i]   = 2*z - z*z;   // верхний (хуже)
            next[2*i+1] = z*z;         // нижний (лучше)
        }
        Z.swap(next);
    }

    vector<int> idx(N);
    iota(idx.begin(), idx.end(), 0);
    // меньше Z = надежнее = раньше в порядке (инфо позиции идут первыми)
    stable_sort(idx.begin(), idx.end(), [&](int a, int b){ return Z[a]<Z[b]; });
    return idx;
}

// полярный кодер
class PolarEncoder {
public:
    PolarEncoder(int N, int K, const vector<bool>& frozen) : N_(N), K_(K), frozen_(frozen) {
        if((int)frozen.size()!=N) throw invalid_argument("PolarEncoder: frozen size mismatch");
    }

    // строим из порядка надежности (K самых надежных = инфо)
    static PolarEncoder from_rate(int N, int K){
        auto order = reliability_order(N);
        vector<bool> frozen(N, true);
        for(int i=0;i<K;i++) frozen[order[i]] = false;
        return PolarEncoder(N,K,frozen);
    }

    BitVec encode(const BitVec& info) const {
        if((int)info.size()!=K_) throw invalid_argument("PolarEncoder::encode: wrong info size");
        BitVec u(N_, 0);
        int j=0;
        for(int i=0;i<N_;i++)
            if(!frozen_[i]) u[i] = info[j++];
        polar_transform(u);
        return u;
    }

    const vector<bool>& frozen() const { return frozen_; }
    int N() const { return N_; }
    int K() const { return K_; }

private:
    int N_, K_;
    vector<bool> frozen_;
};

// SC (Successive Cancellation) декодер
class SCDecoder {
public:
    SCDecoder(int N, int K, const vector<bool>& frozen) : N_(N), K_(K), frozen_(frozen) {}

    static SCDecoder from_rate(int N, int K){
        auto order = reliability_order(N);
        vector<bool> frozen(N, true);
        for(int i=0;i<K;i++) frozen[order[i]] = false;
        return SCDecoder(N,K,frozen);
    }

    BitVec decode(const LLRVec& channel_llr) const {
        if((int)channel_llr.size()!=N_) throw invalid_argument("SCDecoder::decode: LLR size mismatch");

        // u - решения на листьях (декодированный вектор)
        // beta - частичные суммы (для g-функции и наверх по рекурсии)
        BitVec u(N_,0), beta(N_,0);
        vector<bool> cur_frozen(frozen_.begin(), frozen_.end());
        sc_decode(channel_llr, 0, N_, cur_frozen, u, beta);

        // вытаскиваем инфо биты из u (а НЕ из beta)
        BitVec info;
        info.reserve(K_);
        for(int i=0;i<N_;i++)
            if(!frozen_[i]) info.push_back(u[i]);
        return info;
    }

private:
    int N_, K_;
    vector<bool> frozen_;

    static float f_func(float a, float b){
        // f = знак*знак*min(|a|,|b|)  (min-sum)
        float sa = (a>=0)?1.0f:-1.0f;
        float sb = (b>=0)?1.0f:-1.0f;
        return sa*sb*min(fabs(a), fabs(b));
    }
    static float g_func(float a, float b, Bit s){
        return b + (1 - 2*(int)s)*a;
    }

    void sc_decode(const LLRVec& llr, int offset, int size,
                   const vector<bool>& cur_frozen, BitVec& u, BitVec& beta) const
    {
        if(size==1){
            Bit bit = cur_frozen[0] ? 0 : ((llr[0]<0)?1:0);
            u[offset] = bit;
            beta[offset] = bit;
            return;
        }

        int half = size/2;

        // frozen маски на половины - простой сплит
        vector<bool> frozen_upper(cur_frozen.begin(), cur_frozen.begin()+half);
        vector<bool> frozen_lower(cur_frozen.begin()+half, cur_frozen.end());

        // верх: f-комбинация, декодим первую половину
        LLRVec llr_f(half);
        for(int i=0;i<half;i++) llr_f[i] = f_func(llr[i], llr[i+half]);
        sc_decode(llr_f, offset, half, frozen_upper, u, beta);

        // низ: g-комбинация с частичными суммами верха, декодим вторую половину
        LLRVec llr_g(half);
        for(int i=0;i<half;i++) llr_g[i] = g_func(llr[i], llr[i+half], beta[offset+i]);
        sc_decode(llr_g, offset+half, half, frozen_lower, u, beta);

        // combine: частичные суммы наверх (трогаем только beta, не u)
        for(int i=0;i<half;i++)
            beta[offset+i] = beta[offset+i] ^ beta[offset+half+i];
    }
};

}
}
