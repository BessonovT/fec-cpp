#pragma once
#include "../common/types.hpp"
#include <stdexcept>
using namespace std;

namespace fec {

// Хэмминг (2^R-1, 2^R-1-R), R - число проверочных бит.
// систематический: инфо биты на позициях не степень двойки (с 1).
template<int R>
class Hamming {
    static_assert(R>=2 && R<=16, "Hamming: R must be 2..16");
public:
    static const int r = R;
    static const int n = (1<<R) - 1;     // длина кодового слова
    static const int k = n - R;          // инфо бит

    BitVec encode(const BitVec& info) const {
        if((int)info.size()!=k)
            throw invalid_argument("Hamming::encode: wrong input size");

        BitVec cw(n, 0);
        // инфо биты на позиции не степень 2
        int j=0;
        for(int i=1;i<=n;i++)
            if(!is_power2(i)) cw[i-1] = info[j++];

        // проверочные биты на позициях степень 2
        for(int p=0;p<R;p++){
            int pos = (1<<p);
            Bit par = 0;
            for(int i=1;i<=n;i++)
                if(i & pos) par ^= cw[i-1];
            cw[pos-1] = par;
        }
        return cw;
    }

    // декод n бит -> k инфо, чинит 1 ошибку
    BitVec decode(const BitVec& cw_in) const {
        if((int)cw_in.size()!=n)
            throw invalid_argument("Hamming::decode: wrong input size");

        BitVec cw = cw_in;
        // синдром
        int syndrome = 0;
        for(int p=0;p<R;p++){
            int pos = (1<<p);
            Bit par = 0;
            for(int i=1;i<=n;i++)
                if(i & pos) par ^= cw[i-1];
            if(par) syndrome |= pos;
        }
        // чиним одну ошибку
        if(syndrome>0 && syndrome<=n)
            cw[syndrome-1] ^= 1;

        // вытаскиваем инфо
        BitVec info;
        info.reserve(k);
        for(int i=1;i<=n;i++)
            if(!is_power2(i)) info.push_back(cw[i-1]);
        return info;
    }

private:
    static bool is_power2(int x){ return x>0 && (x&(x-1))==0; }
};

}
