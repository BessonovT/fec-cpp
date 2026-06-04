#include "../include/fec/fec.hpp"
#include <iostream>
#include <iomanip>
using namespace fec;
using namespace std;

// BER для LDPC (регулярная матрица) по синдрому
int main(){
    auto H = ldpc::generate_regular(100, 3, 5, 42);
    ldpc::Encoder enc(H);
    ldpc::BPDecoder dec(H, 50);

    int K = enc.K(), N = enc.N();
    cout << "LDPC BER simulation: N=" << N << " K=" << K << "\n";
    cout << setw(8) << "SNR(dB)" << setw(12) << "BER\n";

    for(float snr=0.0f; snr<=6.0f; snr+=1.0f){
        AWGNChannel ch(snr, 42);
        int trials=500, bit_errors=0;

        for(int t=0;t<trials;t++){
            BitVec info(K);
            for(int i=0;i<K;i++) info[i] = (t*37 + i*13 + 7) & 1;
            auto cw = enc.encode(info);
            auto llr = ch.transmit(cw);
            auto dec_cw = dec.decode(llr);

            // тут просто считаем по синдрому (упрощенно)
            auto synd = H.syndrome(dec_cw);
            for(auto s : synd) bit_errors += s;
        }

        float ber = (float)bit_errors / (trials*K);
        cout << setw(8) << fixed << setprecision(1) << snr
             << setw(12) << scientific << setprecision(2) << ber << "\n";
    }
}
