#pragma once
// LTE (4G) - конфиги канального кодирования. по 3GPP TS 36.212
#include "../include/fec/fec.hpp"
using namespace std;

namespace fec {
namespace lte {

// турбо код LTE: rate-1/3, QPP перемежитель
// размеры блоков: 40..6144 (часть из TS 36.212 Table 5.1.3-3)
inline turbo::Encoder make_turbo_encoder(int K){
    QPPInterleaver il(K);
    return turbo::Encoder(il);
}

inline turbo::Decoder make_turbo_decoder(int K, int iterations=8){
    QPPInterleaver il(K);
    return turbo::Decoder(il, iterations);
}

// PDCCH (управление вниз): rate-1/3 свёрточный [133,171,165] octal
inline conv::Trellis pdcch_trellis(){
    conv::Trellis t;
    t.build(7, {0133, 0171, 0165});
    return t;
}

// CRC хелперы для LTE
inline uint32_t tb_crc(const BitVec& bits)     { return crc24a(bits); }   // CRC-24A транспортный блок
inline uint16_t cb_crc16(const BitVec& bits)   { return crc16(bits);  }   // CRC-16 малые блоки
inline uint32_t cb_crc24b(const BitVec& bits)  { return crc24b(bits); }   // CRC-24B большие блоки

}
}
