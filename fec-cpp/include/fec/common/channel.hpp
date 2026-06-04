#pragma once
#include "types.hpp"
#include <cmath>
#include <random>
using namespace std;

namespace fec {

// канал AWGN, на выходе сразу LLR-ы а не биты
class AWGNChannel {
public:
    AWGNChannel(float snr_db, unsigned seed=42) : rng_(seed), dist_(0.0f,1.0f)
    {
        float snr_linear = pow(10.0f, snr_db/10.0f);
        sigma_ = sqrt(0.5f/snr_linear);
        inv_sigma2_ = 1.0f/(sigma_*sigma_);
    }

    LLRVec transmit(const BitVec& bits) {
        LLRVec llr(bits.size());
        for(size_t i=0;i<bits.size();i++){
            float s;
            if(bits[i]==0) s=1.0f; else s=-1.0f;     // BPSK: 0 это +1, 1 это -1
            float y = s + sigma_*dist_(rng_);        // добавили шум
            llr[i] = 2.0f*y*inv_sigma2_;             // LLR = 2y/sigma^2
        }
        return llr;
    }

    // идеальный канал, без шума (для тестов)
    static LLRVec perfect(const BitVec& bits, float magnitude=10.0f){
        LLRVec llr(bits.size());
        for(size_t i=0;i<bits.size();i++)
            llr[i] = (bits[i]==0) ? magnitude : -magnitude;
        return llr;
    }

private:
    mt19937 rng_;
    normal_distribution<float> dist_;
    float sigma_;
    float inv_sigma2_;
};

}
