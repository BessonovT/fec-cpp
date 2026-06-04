#include "../include/fec/fec.hpp"
#include <iostream>
#include <iomanip>
#include <random>
using namespace fec;
using namespace std;

// Рид-Соломон RS(255,239) над GF(2^8). 2T=16 паритетных символов -> чинит до
// T=8 символьных ошибок. меряем долю отказов декодера от числа вброшенных
// ошибок - видно резкий обрыв на T=8.
int main(){
    RS<8,8> rs;                  // (255,239), чинит до 8 символов
    const int N = RS<8,8>::N;
    const int K = RS<8,8>::K;
    const int T = 8;

    cout << "RS(255,239) decode failure rate vs. injected symbol errors\n";
    cout << "(corrects up to T=" << T << " errors per block)\n";
    cout << setw(12) << "errors/blk" << setw(16) << "block-fail-rate\n";

    mt19937 rng(42);
    uniform_int_distribution<int> pos_dist(0, N-1);
    uniform_int_distribution<int> sym_dist(1, 255);   // ненулевая ошибка

    for(int nerr=0; nerr<=12; nerr++){
        int trials=2000, failures=0;

        for(int t=0;t<trials;t++){
            RS<8,8>::SymVec msg(K);
            for(int i=0;i<K;i++) msg[i] = (t*31 + i*17 + 5) & 0xFF;

            auto cw = rs.encode(msg);

            // вбрасываем ровно nerr ошибок в разные позиции
            vector<bool> hit(N, false);
            for(int e=0;e<nerr;e++){
                int p;
                do { p = pos_dist(rng); } while(hit[p]);
                hit[p] = true;
                cw[p] ^= (RS<8,8>::Sym)sym_dist(rng);
            }

            auto decoded = rs.decode(cw);
            // decode() возвращает пусто если не починилось
            if(decoded.size()!=(size_t)K || decoded!=msg) failures++;
        }

        float rate = (float)failures / trials;
        cout << setw(12) << nerr
             << setw(16) << fixed << setprecision(4) << rate << "\n";
    }
}
