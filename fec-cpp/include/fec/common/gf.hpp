#pragma once
#include <array>
#include <cstdint>
#include <stdexcept>
using namespace std;

namespace fec {

// арифметика GF(2^m) через таблицы log/antilog.
template<int M>
class GF {
    static_assert(M>=2 && M<=16, "GF: m must be 2..16");
public:
    static constexpr int m    = M;
    static constexpr int q    = 1 << M;   // размер поля
    static constexpr int mask = q - 1;

    typedef uint32_t elem;

    GF(){ build_tables(); }

    elem add(elem a, elem b) const { return a ^ b; }
    elem sub(elem a, elem b) const { return a ^ b; }

    elem mul(elem a, elem b) const {
        if(a==0 || b==0) return 0;
        int exp = log_[a] + log_[b];
        if(exp >= mask) exp -= mask;
        return alog_[exp];
    }

    elem div(elem a, elem b) const {
        if(b==0) throw domain_error("GF: division by zero");
        if(a==0) return 0;
        int exp = log_[a] - log_[b];
        if(exp < 0) exp += mask;
        return alog_[exp];
    }

    elem inv(elem a) const {
        if(a==0) throw domain_error("GF: inverse of zero");
        return alog_[mask - log_[a]];
    }

    elem pow(elem a, int n) const {
        if(n==0) return 1;
        if(a==0) return 0;
        int exp = (log_[a]*(n%mask) + mask) % mask;
        return alog_[exp];
    }

    // a^n
    elem alpha(int n) const {
        n = ((n%mask) + mask) % mask;
        return alog_[n];
    }

    int log_elem(elem a) const { return log_[a]; }

private:
    array<elem, 1<<M> alog_{};
    array<int,  1<<M> log_{};

    static constexpr uint32_t primitive_poly(){
        // стандартные примитивные полиномы (бит 0 = x^0)
        switch(M){
            case  2: return 0x7;
            case  3: return 0xB;
            case  4: return 0x13;
            case  5: return 0x25;
            case  6: return 0x43;
            case  7: return 0x89;
            case  8: return 0x11D;   // x^8+x^4+x^3+x^2+1 (стандарт RS)
            case  9: return 0x211;
            case 10: return 0x409;
            case 11: return 0x805;
            case 12: return 0x1053;
            case 13: return 0x201B;
            case 14: return 0x4143;
            case 15: return 0x8003;
            case 16: return 0x1002D;
            default: return 0;
        }
    }

    void build_tables(){
        constexpr uint32_t prim = primitive_poly();
        uint32_t x = 1;
        for(int i=0;i<mask;i++){
            alog_[i] = x;
            log_[x]  = i;
            x <<= 1;
            if(x & q) x ^= prim;
        }
        alog_[mask] = alog_[0];   // заворот
        log_[0]     = -1;         // log(0) не определен
    }
};

typedef GF<8> GF8;

}
