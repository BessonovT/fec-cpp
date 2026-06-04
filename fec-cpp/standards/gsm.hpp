#pragma once
// GSM (2G) - конфиги канального кодирования. по 3GPP TS 05.03
#include "../include/fec/fec.hpp"
using namespace std;

namespace fec {
namespace gsm {

// TCH/FS (полноскоростная речь): 260 бит/фрейм, rate ~1/2
// Fire code (224,184) + перемежение + свёрточный (2,1,5) [171,133]
struct TCHFS {
    static const int K_total   = 260;   // всего инфо бит (с классами)
    static const int K_class1a = 50;    // класс 1a (самый защищенный)
    static const int K_class1b = 132;   // класс 1b
    static const int K_class2  = 78;    // класс 2 (без защиты)
    static const int N_coded   = 456;   // кодовых бит на фрейм
};

// TCH/EFR (улучшенная речь): как FS но кодирование сильнее
struct TCHEFR {
    static const int K_total = 244;
    static const int N_coded = 456;
};

// SACCH (медленный управляющий канал): (40,184) Fire + conv
struct SACCH {
    static const int K = 184;   // инфо бит
    static const int N = 456;   // кодовых бит
};

// GPRS CS-1: fire + conv, ~9.05 kbps
struct GPRS_CS1 {
    static const int K = 181;   // дата бит
    static const int N = 456;   // после кодирования
};

// свёрточный код GSM: rate-1/2, K=5 [133,171] octal
inline fec::conv::Trellis gsm_trellis(){
    fec::conv::Trellis t;
    t.build(5, {0133, 0171});   // octal: G0=1011011, G1=1111001
    return t;
}

}
}
