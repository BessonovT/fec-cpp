#pragma once
#include "trellis.hpp"
#include "../common/types.hpp"
#include "../common/interleaver.hpp"
#include <stdexcept>
using namespace std;

namespace fec {
namespace turbo {

// Турбо энкодер rate-1/3.
// выход = [систематика, паритет1, паритет2]
// паритет1 - с RSC1 по обычным битам, паритет2 - с RSC2 по перемешанным
class Encoder {
public:
    Encoder(const RandomInterleaver& il) : il_(il), K_(il.size()) {}
    Encoder(const QPPInterleaver& il) : il2_(il), K_(il.K()), use_qpp_(true) {}

    BitVec encode(const BitVec& info) const {
        if((int)info.size()!=K_)
            throw invalid_argument("TurboEncoder: wrong input size");

        BitVec parity1 = rsc_encode(info, false);
        BitVec interleaved;
        if(use_qpp_) interleaved = il2_.interleave(info);
        else interleaved = il_.interleave(info);
        BitVec parity2 = rsc_encode(interleaved, false);

        // мультиплексим: sys, p1, p2
        BitVec out;
        out.reserve(info.size()*3 + 12);
        for(int i=0;i<K_;i++){
            out.push_back(info[i]);
            out.push_back(parity1[i]);
            out.push_back(parity2[i]);
        }
        // хвостовые биты
        BitVec tail1 = rsc_encode(info, true);
        BitVec tail2 = rsc_encode(interleaved, true);
        for(size_t i=K_;i<tail1.size();i++) out.push_back(tail1[i]);
        for(size_t i=K_;i<tail2.size();i++) out.push_back(tail2[i]);

        return out;
    }

    int K() const { return K_; }

private:
    RandomInterleaver il_;
    QPPInterleaver il2_{40};
    int K_;
    bool use_qpp_ = false;
    RSCTrellis tr_;

    // RSC кодирование. отдаем ТОЛЬКО паритет (по биту на бит), + хвост если надо.
    // систематика равна входу, второй раз ее не пишем. out[i] - паритет для info[i].
    BitVec rsc_encode(const BitVec& info, bool include_tail) const {
        BitVec out;
        out.reserve(info.size()+2);
        int state = 0;
        for(Bit u : info){
            auto& t = tr_.tr[state][(int)u];
            out.push_back(t.output & 1);   // только паритет
            state = t.next;
        }
        if(include_tail){
            // загоняем в состояние 0 за <=2 шага, пишем хвостовой паритет
            for(int i=0;i<2 && state!=0;i++){
                auto& t = tr_.tail_tr[state];
                out.push_back(t.output & 1);
                state = t.next;
            }
        }
        return out;
    }
};

}
}
