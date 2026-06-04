#pragma once
#include "../common/types.hpp"
#include "../common/gf.hpp"
#include <vector>
#include <stdexcept>
using namespace std;

namespace fec {

// Рид-Соломон RS(N, N-2T) над GF(2^M). N=2^M-1, чинит до T символьных ошибок.
// символы - элементы GF(2^M) (uint32_t).
template<int M, int T>
class RS {
public:
    typedef uint32_t Sym;
    typedef vector<Sym> SymVec;

    static const int N = (1<<M) - 1;   // длина в символах
    static const int K = N - 2*T;      // сообщение в символах

    RS() : gf_() { build_generator(); }

    // кодим K символов -> N символов (систематически)
    SymVec encode(const SymVec& msg) const {
        if((int)msg.size()!=K)
            throw invalid_argument("RS::encode: wrong message length");

        SymVec cw(N, 0);
        for(int i=0;i<K;i++) cw[i] = msg[i];

        // делим x^(2T)*msg на g, остаток это паритет (LFSR деление)
        SymVec reg(2*T, 0);
        for(int i=0;i<K;i++){
            Sym feedback = gf_.add(msg[i], reg[2*T-1]);
            for(int j=2*T-1; j>0; j--)
                reg[j] = gf_.add(reg[j-1], gf_.mul(feedback, gen_[j]));
            reg[0] = gf_.mul(feedback, gen_[0]);
        }
        for(int i=0;i<2*T;i++)
            cw[K+i] = reg[2*T-1-i];

        return cw;
    }

    // декод N символов -> K символов. пусто если не починилось.
    SymVec decode(const SymVec& rx) const {
        if((int)rx.size()!=N)
            throw invalid_argument("RS::decode: wrong codeword length");

        // синдромы S[i] = R(a^i), i=1..2T
        SymVec S(2*T+1, 0);
        for(int i=1;i<=2*T;i++){
            Sym ai = gf_.alpha(i);
            Sym val = 0;
            for(int j=0;j<N;j++)
                val = gf_.add(gf_.mul(val, ai), rx[j]);
            S[i] = val;
        }

        // нулевой синдром = ошибок нет
        bool all_zero = true;
        for(int i=1;i<=2*T;i++)
            if(S[i]){ all_zero=false; break; }
        if(all_zero){
            SymVec msg(K);
            for(int i=0;i<K;i++) msg[i] = rx[i];
            return msg;
        }

        // Берлекэмп-Месси -> полином локаторов sigma(x)
        SymVec sigma = berlekamp_massey(S);
        int L = (int)sigma.size() - 1;   // сколько ошибок

        if(L>T) return {};   // слишком много ошибок

        // Chien search: корни sigma -> позиции ошибок
        vector<int> err_pos;
        for(int j=0;j<N;j++){
            Sym aj = gf_.alpha(-j);   // a^{-j}
            Sym val = 0;
            Sym apow = 1;
            for(int i=0;i<=L;i++){
                val = gf_.add(val, gf_.mul(sigma[i], apow));
                apow = gf_.mul(apow, aj);
            }
            if(val==0) err_pos.push_back(j);
        }

        if((int)err_pos.size()!=L) return {};   // нестыковка

        // Форни: величины ошибок
        SymVec omega = poly_mul_mod(S, sigma, 2*T);   // Omega = S*sigma mod x^2T
        SymVec sigma_prime(L, 0);                      // производная sigma
        for(int i=1;i<=L;i++)
            if(i%2==1) sigma_prime[i-1] = sigma[i];    // в GF(2^m) только нечетные

        SymVec corrected = rx;
        for(int pos : err_pos){
            Sym aj_inv = gf_.alpha(pos);    // a^{pos}
            Sym aj     = gf_.alpha(-pos);

            // Omega(a^{-pos})
            Sym omega_val = 0, apow = 1;
            for(size_t i=0;i<omega.size();i++){
                omega_val = gf_.add(omega_val, gf_.mul(omega[i], apow));
                apow = gf_.mul(apow, aj);
            }
            // sigma'(a^{-pos})
            Sym sp_val = 0; apow = 1;
            for(size_t i=0;i<sigma_prime.size();i++){
                sp_val = gf_.add(sp_val, gf_.mul(sigma_prime[i], apow));
                apow = gf_.mul(apow, aj);
            }
            if(sp_val==0) return {};
            Sym e = gf_.mul(aj_inv, gf_.div(omega_val, sp_val));
            // корень Chien это a^{-pos}, а индекс в массиве N-1-pos
            // (rx[0] это старший коэффициент)
            corrected[N-1-pos] = gf_.add(corrected[N-1-pos], e);
        }

        // проверка: пересчитываем синдромы
        for(int i=1;i<=2*T;i++){
            Sym ai = gf_.alpha(i);
            Sym val = 0;
            for(int j=0;j<N;j++)
                val = gf_.add(gf_.mul(val, ai), corrected[j]);
            if(val!=0) return {};
        }

        SymVec msg(K);
        for(int i=0;i<K;i++) msg[i] = corrected[i];
        return msg;
    }

private:
    GF<M> gf_;
    SymVec gen_;   // g(x), степень 2T

    void build_generator(){
        // g(x) = prod_{i=1..2T} (x - a^i)
        gen_ = {1};
        for(int i=1;i<=2*T;i++){
            Sym ai = gf_.alpha(i);
            SymVec root = {ai, 1};
            gen_ = poly_mul(gen_, root);
        }
    }

    SymVec poly_mul(const SymVec& a, const SymVec& b) const {
        SymVec c(a.size()+b.size()-1, 0);
        for(size_t i=0;i<a.size();i++)
            for(size_t j=0;j<b.size();j++)
                c[i+j] = gf_.add(c[i+j], gf_.mul(a[i], b[j]));
        return c;
    }

    // (s*sigma) mod x^deg
    SymVec poly_mul_mod(const SymVec& s, const SymVec& sigma, int deg) const {
        SymVec a(deg+1, 0);
        for(int i=1;i<=deg && i<(int)s.size();i++) a[i] = s[i];

        SymVec c(deg, 0);
        int lb = (int)sigma.size();
        for(int i=0;i<deg;i++)
            for(int j=0;j<lb && i-j>=0;j++)
                if(i-j < (int)a.size())
                    c[i] = gf_.add(c[i], gf_.mul(a[i-j], sigma[j]));
        return c;
    }

    SymVec berlekamp_massey(const SymVec& S) const {
        SymVec C = {1}, B = {1};
        int L = 0, m = 1;
        Sym b = 1;

        for(int n=1;n<=2*T;n++){
            // невязка
            Sym d = S[n];
            for(int j=1;j<=L;j++)
                if(j<(int)C.size())
                    d = gf_.add(d, gf_.mul(C[j], S[n-j]));

            if(d==0){
                m++;
            } else if(2*L <= n-1){
                SymVec T_poly = C;
                int shift = m;
                Sym coeff = gf_.div(d, b);
                if((int)C.size() < (int)B.size()+shift)
                    C.resize(B.size()+shift, 0);
                for(int i=0;i<(int)B.size();i++)
                    C[i+shift] = gf_.add(C[i+shift], gf_.mul(coeff, B[i]));
                L = n - L;
                B = T_poly;
                b = d;
                m = 1;
            } else {
                Sym coeff = gf_.div(d, b);
                if((int)C.size() < (int)B.size()+m)
                    C.resize(B.size()+m, 0);
                for(int i=0;i<(int)B.size();i++)
                    C[i+m] = gf_.add(C[i+m], gf_.mul(coeff, B[i]));
                m++;
            }
        }
        return C;
    }
};

}
