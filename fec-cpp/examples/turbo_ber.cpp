#include "../include/fec/fec.hpp"
#include <iostream>
#include <iomanip>
using namespace fec;
using namespace std;

// BER для турбо кода (K=1024, QPP, rate ~1/3)
int main(){
    int K = 1024;
    QPPInterleaver il(K);
    turbo::Encoder enc(il);
    turbo::Decoder dec(il, 8);

    cout << "Turbo BER simulation: K=" << K << " rate~1/3\n";
    cout << setw(8) << "Eb/N0(dB)" << setw(12) << "BER\n";

    for(float snr=-2.0f; snr<=4.0f; snr+=1.0f){
        // Eb/N0 -> SNR: т.к. rate 1/3, сдвиг примерно -4.77 дБ
        float snr_ch = snr - 4.77f;
        AWGNChannel ch(snr_ch, 42);
        int trials=200, bit_errors=0;

        for(int t=0;t<trials;t++){
            BitVec info(K);
            for(int i=0;i<K;i++) info[i] = (t*31 + i*17 + 5) & 1;
            auto cw = enc.encode(info);
            // шлем только первые 3K бит (хвост игнорим)
            BitVec cw_trunc(cw.begin(), cw.begin()+3*K);
            auto llr = ch.transmit(cw_trunc);
            auto decoded = dec.decode(llr);
            for(int i=0;i<K;i++)
                if(decoded[i]!=info[i]) bit_errors++;
        }

        float ber = (float)bit_errors / (trials*K);
        cout << setw(8) << fixed << setprecision(1) << snr
             << setw(12) << scientific << setprecision(2) << ber << "\n";
    }
}
