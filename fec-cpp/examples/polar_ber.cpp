#include "../include/fec/fec.hpp"
#include <iostream>
#include <iomanip>
using namespace fec;
using namespace std;

// BER для полярного кода (плоский SC), N=1024 K=512 R=1/2, AWGN.
// плоский SC заметно слабее LDPC/турбо при той же R - 5G добирает это
// списочным декодером SC-List + CRC.
int main(){
    int N=1024, K=512;
    auto enc = polar::PolarEncoder::from_rate(N, K);
    auto dec = polar::SCDecoder::from_rate(N, K);
    double R = (double)K/N;

    cout << "Polar(N=1024,K=512) SC BER simulation (BPSK/AWGN)\n";
    cout << setw(8) << "Eb/N0(dB)" << setw(12) << "BER\n";

    for(double ebn0=0.0; ebn0<=4.0001; ebn0+=0.5){
        double snr = ebn0 + 10.0*log10(R);
        int trials=300, errs=0, tot=0;
        for(int t=0;t<trials;t++){
            BitVec info(K);
            for(int i=0;i<K;i++) info[i] = (t*37 + i*13 + 7) & 1;
            auto cw = enc.encode(info);
            AWGNChannel ch((float)snr, 7000+t);
            auto llr = ch.transmit(cw);
            auto d = dec.decode(llr);
            for(int i=0;i<K;i++) if(d[i]!=info[i]) errs++;
            tot += K;
        }
        double ber = (double)errs/tot;
        cout << setw(8) << fixed << setprecision(1) << ebn0
             << setw(12) << scientific << setprecision(2) << ber << "\n";
    }
}
