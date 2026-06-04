#pragma once
// 5G NR - конфиги канального кодирования. по 3GPP TS 38.212
#include "../include/fec/fec.hpp"
using namespace std;

namespace fec {
namespace nr {

// полярные коды 5G NR: PBCH, PUCCH, PDCCH
// PBCH: N=512, K=32 (с CRC-24C)
inline polar::PolarEncoder make_pbch_encoder(){
    return polar::PolarEncoder::from_rate(512, 32);
}

inline polar::SCDecoder make_pbch_decoder(){
    return polar::SCDecoder::from_rate(512, 32);
}

// PDCCH polar: N=64..512, K разный
inline polar::PolarEncoder make_pdcch_encoder(int N, int K){
    return polar::PolarEncoder::from_rate(N, K);
}

inline polar::SCDecoder make_pdcch_decoder(int N, int K){
    return polar::SCDecoder::from_rate(N, K);
}

// LDPC 5G NR: Base Graph 1 (большие блоки, K>308, R>2/3)
// приближенно: регулярная LDPC (без настоящего lifting), для учебы
inline ldpc::ParityCheckMatrix make_ldpc_bg1_approx(int N=68*22, int K=22*22){
    int dv=3, dc=6;
    int M = N - K;
    (void)M;
    return ldpc::generate_regular(N, dv, dc);
}

// BG2: малые блоки (K<=308)
inline ldpc::ParityCheckMatrix make_ldpc_bg2_approx(int N=52*10, int K=10*10){
    return ldpc::generate_regular(N, 3, 6);
}

}
}
