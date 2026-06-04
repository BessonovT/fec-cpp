// cpp_compare.cpp - прогоняет fec-cpp по трем кодам и пишет BER-таблицы в CSV.
// Для LDPC заодно экспортирует матрицу H (тот же код потом грузит MATLAB).
//
// сборка (из каталога matlab-compare/):
//   g++ -std=c++17 -O2 -I../fec-cpp/include cpp_compare.cpp -o cpp_compare
#include "fec/fec.hpp"
#include <iostream>
#include <fstream>
#include <random>
#include <cmath>
using namespace fec;
using namespace std;

static const char* OUT = "";   // папка вывода (рядом со скриптом)

// строим энкодабельную LDPC: H = [H1 | H2], H2 - нижняя бидиагональная (обратимая)
static ldpc::ParityCheckMatrix build_ldpc(int N, int K, unsigned seed){
    int M = N - K;
    ldpc::ParityCheckMatrix H;
    H.resize(M, N);
    mt19937 rng(seed);
    uniform_int_distribution<int> row(0, M-1);
    // H1: на каждый из K инфо-столбцов по 3 единицы в случайных строках
    for(int c=0;c<K;c++){
        int placed=0;
        while(placed<3){
            int r=row(rng);
            bool dup=false;
            for(int cc:H.rows[r]) if(cc==c){dup=true;break;}
            if(!dup){ H.set(r,c); placed++; }
        }
    }
    // H2: бидиагональ - столбец K+j имеет единицы в строках j и j+1
    for(int j=0;j<M;j++){
        H.set(j, K+j);
        if(j+1<M) H.set(j+1, K+j);
    }
    return H;
}

static void export_H(const ldpc::ParityCheckMatrix& H, const string& path){
    ofstream f(path);
    f << H.M << " " << H.N << "\n";
    for(int r=0;r<H.M;r++){
        f << H.rows[r].size();
        for(int c : H.rows[r]) f << " " << (c+1);   // 1-based для MATLAB
        f << "\n";
    }
}

int main(){
    // ===== LDPC =====
    {
        int N=1024, K=512;
        auto H = build_ldpc(N, K, 12345);
        export_H(H, "H_ldpc.txt");
        ldpc::Encoder enc(H);
        ldpc::BPDecoder dec(H, 50);
        double R = (double)K/N;

        ofstream csv("cpp_ldpc.csv");
        csv << "EbN0,BER\n";
        mt19937 rng(1);
        for(double ebn0=0.0; ebn0<=4.0001; ebn0+=0.5){
            double snr = ebn0 + 10.0*log10(R);
            int trials=2000, errs=0, tot=0;
            for(int t=0;t<trials;t++){
                BitVec info(K);
                for(int i=0;i<K;i++) info[i]=rng()&1;
                auto cw = enc.encode(info);
                AWGNChannel ch((float)snr, 1000+t);
                auto llr = ch.transmit(cw);
                auto d = dec.decode(llr);
                for(int i=0;i<N;i++) if(d[i]!=cw[i]) errs++;
                tot += N;
            }
            csv << ebn0 << "," << (double)errs/tot << "\n";
            cout << "LDPC  Eb/N0=" << ebn0 << "  BER=" << (double)errs/tot << "\n";
        }
    }

    // ===== Turbo =====
    {
        int K=256; QPPInterleaver il(K);
        turbo::Encoder enc(il); turbo::Decoder dec(il, 8);
        double R = 1.0/3;
        ofstream csv("cpp_turbo.csv");
        csv << "EbN0,BER\n";
        mt19937 rng(2);
        for(double ebn0=0.0; ebn0<=3.0001; ebn0+=0.5){
            double snr = ebn0 + 10.0*log10(R);
            int trials=1500, errs=0, tot=0;
            for(int t=0;t<trials;t++){
                BitVec info(K);
                for(int i=0;i<K;i++) info[i]=rng()&1;
                auto cw = enc.encode(info);
                BitVec cwt(cw.begin(), cw.begin()+3*K);
                AWGNChannel ch((float)snr, 2000+t);
                auto llr = ch.transmit(cwt);
                auto d = dec.decode(llr);
                for(int i=0;i<K;i++) if(d[i]!=info[i]) errs++;
                tot += K;
            }
            csv << ebn0 << "," << (double)errs/tot << "\n";
            cout << "TURBO Eb/N0=" << ebn0 << "  BER=" << (double)errs/tot << "\n";
        }
    }

    // ===== Polar (плоский SC) =====
    {
        int N=1024, K=512;
        auto enc = polar::PolarEncoder::from_rate(N, K);
        auto dec = polar::SCDecoder::from_rate(N, K);
        double R = 0.5;
        ofstream csv("cpp_polar.csv");
        csv << "EbN0,BER\n";
        mt19937 rng(3);
        for(double ebn0=0.0; ebn0<=4.0001; ebn0+=0.5){
            double snr = ebn0 + 10.0*log10(R);
            int trials=1500, errs=0, tot=0;
            for(int t=0;t<trials;t++){
                BitVec info(K);
                for(int i=0;i<K;i++) info[i]=rng()&1;
                auto cw = enc.encode(info);
                AWGNChannel ch((float)snr, 3000+t);
                auto llr = ch.transmit(cw);
                auto d = dec.decode(llr);
                for(int i=0;i<K;i++) if(d[i]!=info[i]) errs++;
                tot += K;
            }
            csv << ebn0 << "," << (double)errs/tot << "\n";
            cout << "POLAR Eb/N0=" << ebn0 << "  BER=" << (double)errs/tot << "\n";
        }
    }

    (void)OUT;
    return 0;
}
