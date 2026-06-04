#include "../include/fec/fec.hpp"
#include <iostream>
#include <iomanip>
using namespace fec;
using namespace std;

// свёрточный rate-1/2 K=3 + Витерби с мягким решением, AWGN.
// мягкое решение дает ~2 дБ против жесткого. рабочая лошадка 2G/GSM.
int main(){
    auto trellis = conv::make_r12_k3();
    conv::ViterbiDecoder dec(trellis);

    const int K = 200;   // инфо бит на фрейм

    cout << "Viterbi(r=1/2, K=3) BER simulation (BPSK/AWGN, soft decision)\n";
    cout << setw(8) << "SNR(dB)" << setw(12) << "BER\n";

    for(float snr=0.0f; snr<=6.0f; snr+=1.0f){
        AWGNChannel ch(snr, 42);
        int trials=300, bit_errors=0;

        for(int t=0;t<trials;t++){
            BitVec info(K);
            for(int i=0;i<K;i++) info[i] = (t*37 + i*13 + 7) & 1;

            auto cw = trellis.encode(info);
            auto llr = ch.transmit(cw);
            auto decoded = dec.decode(llr, K);

            for(int i=0;i<K;i++)
                if(decoded[i]!=info[i]) bit_errors++;
        }

        float ber = (float)bit_errors / (trials*K);
        cout << setw(8) << fixed << setprecision(1) << snr
             << setw(12) << scientific << setprecision(2) << ber << "\n";
    }
}
