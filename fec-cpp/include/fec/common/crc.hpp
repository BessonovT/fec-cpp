#pragma once
#include "types.hpp"
#include <array>
#include <cstdint>
using namespace std;

namespace fec {
namespace detail {

template<typename T, T Poly>
array<T,256> make_crc_table(){
    array<T,256> tbl{};
    const T top = T(1) << (8*sizeof(T) - 1);
    for(int i=0;i<256;i++){
        T rem = T(i) << (8*(sizeof(T)-1));
        for(int j=0;j<8;j++)
            rem = (rem & top) ? (rem<<1) ^ Poly : rem<<1;
        tbl[i] = rem;
    }
    return tbl;
}

}

// CRC-8 (CCITT, poly=0x07)
inline uint8_t crc8(const BitVec& data){
    static auto tbl = detail::make_crc_table<uint8_t, 0x07>();
    uint8_t crc = 0;
    for(Bit b : data) crc = tbl[(crc^b) & 0xFF];
    return crc;
}

// CRC-16 (poly=0x1021, CRC-CCITT)
inline uint16_t crc16(const BitVec& data){
    static auto tbl = detail::make_crc_table<uint16_t, 0x1021>();
    uint16_t crc = 0xFFFF;
    for(Bit b : data) crc = (crc<<8) ^ tbl[((crc>>8)^b) & 0xFF];
    return crc;
}

// CRC-24A (3GPP LTE, poly=0x864CFB)
inline uint32_t crc24a(const BitVec& data){
    const uint32_t poly = 0x864CFB;
    uint32_t crc = 0;
    for(Bit b : data){
        crc ^= uint32_t(b) << 16;
        for(int i=0;i<8;i++)
            crc = (crc & 0x800000) ? (crc<<1) ^ poly : crc<<1;
        crc &= 0xFFFFFF;
    }
    return crc;
}

// CRC-24B (3GPP LTE, poly=0x800063)
inline uint32_t crc24b(const BitVec& data){
    const uint32_t poly = 0x800063;
    uint32_t crc = 0;
    for(Bit b : data){
        crc ^= uint32_t(b) << 16;
        for(int i=0;i<8;i++)
            crc = (crc & 0x800000) ? (crc<<1) ^ poly : crc<<1;
        crc &= 0xFFFFFF;
    }
    return crc;
}

}
