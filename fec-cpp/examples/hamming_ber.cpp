#include "../include/fec/fec.hpp"
#include <iostream>
#include <iomanip>
using namespace fec;
using namespace std;

// BER для Хэмминга (7,4) в AWGN. чинит 1 ошибку на блок из 7 бит.
// колонка uncoded - те же биты без паритета, для сравнения (coding gain).
int main(){
    Hamming<3> h;                  // (7,4)
    const int k = Hamming<3>::k;   // 4 инфо бита

    cout << "Hamming(7,4) BER simulation (BPSK/AWGN)\n";
    cout << setw(8) << "SNR(dB)" << setw(14) << "BER(coded)"
         << setw(14) << "BER(uncoded)\n";

    for(float snr=0.0f; snr<=8.0f; snr+=1.0f){
        AWGNChannel ch(snr, 42);
        int trials=5000, coded_errors=0, uncoded_errors=0;

        for(int t=0;t<trials;t++){
            BitVec info(k);
            for(int i=0;i<k;i++) info[i] = (t*37 + i*13 + 7) & 1;

            // кодим -> канал -> жесткое решение -> декод
            auto cw = h.encode(info);
            auto llr = ch.transmit(cw);
            BitVec rx(cw.size());
            for(size_t i=0;i<cw.size();i++) rx[i] = (llr[i]<0.0f)?1:0;
            auto decoded = h.decode(rx);
            for(int i=0;i<k;i++)
                if(decoded[i]!=info[i]) coded_errors++;

            // без кодирования (те же биты)
            auto llr_u = ch.transmit(info);
            for(int i=0;i<k;i++)
                if(((llr_u[i]<0.0f)?1:0)!=info[i]) uncoded_errors++;
        }

        float coded   = (float)coded_errors / (trials*k);
        float uncoded = (float)uncoded_errors / (trials*k);
        cout << setw(8) << fixed << setprecision(1) << snr
             << setw(14) << scientific << setprecision(2) << coded
             << setw(14) << uncoded << "\n";
    }
}
