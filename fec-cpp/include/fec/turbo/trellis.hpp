#pragma once
#include <array>
#include <cstdint>
using namespace std;

namespace fec {
namespace turbo {

// RSC решетка для генератора [1, 5/7] octal. 4 состояния (память 2).
// 7 = 111b, 5 = 101b.
struct RSCTrellis {
    static const int NUM_STATES = 4;
    static const int G0 = 0b111;   // 7 - обратная связь
    static const int G1 = 0b101;   // 5 - прямая ветвь

    struct Transition {
        int next;     // след состояние
        int output;   // 2 бита: систематика + паритет
    };

    array<array<Transition,2>, NUM_STATES> tr;   // tr[state][input] для обычных бит
    array<Transition, NUM_STATES> tail_tr;       // для хвостовых бит (загон в 0)

    RSCTrellis(){
        for(int s=0;s<NUM_STATES;s++){
            for(int u=0;u<2;u++){
                int fb = u ^ parity(s, G0>>1);
                int ns = ((fb<<1) | (s>>1)) & 3;
                int p  = parity((fb<<2)|s, G1);
                tr[s][u] = {ns, (u<<1)|p};
            }
            // хвост: выбираем u так чтобы fb=0
            int u_tail = parity(s, G0>>1);
            int fb = 0;
            int ns = ((fb<<1)|(s>>1)) & 3;
            int p  = parity((fb<<2)|s, G1);
            tail_tr[s] = {ns, (u_tail<<1)|p};
        }
    }

private:
    static int parity(int x, int mask){
        return __builtin_popcount(x & mask) & 1;
    }
};

}
}
