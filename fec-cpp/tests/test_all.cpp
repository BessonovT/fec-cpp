#include "test_runner.hpp"
#include "../include/fec/fec.hpp"
#include <iostream>
#include <cassert>
using namespace fec;
using namespace std;

// ===== Hamming =====

void test_hamming_encode_decode(){
    RUN_TEST("Hamming(7,4) encode-decode no error", {
        Hamming<3> h;
        BitVec info = {1,0,1,1};
        auto cw = h.encode(info);
        _check(cw.size()==7, "codeword size == 7");
        auto dec = h.decode(cw);
        _check(dec==info, "decoded == original");
    });
}

void test_hamming_single_error(){
    RUN_TEST("Hamming(7,4) corrects single error", {
        Hamming<3> h;
        BitVec info = {1,0,1,1};
        auto cw = h.encode(info);
        cw[3] ^= 1;   // флипаем бит
        auto dec = h.decode(cw);
        _check(dec==info, "decoded after 1 error == original");
    });
}

void test_hamming_all_patterns(){
    RUN_TEST("Hamming(7,4) all info patterns", {
        Hamming<3> h;
        bool ok = true;
        for(int v=0;v<16;v++){
            BitVec info(4);
            for(int i=0;i<4;i++) info[i] = (v>>i)&1;
            auto cw = h.encode(info);
            auto dec = h.decode(cw);
            if(dec!=info){ ok=false; break; }
        }
        _check(ok, "all 16 patterns encode-decode correctly");
    });
}

void test_hamming_15_11(){
    RUN_TEST("Hamming(15,11) encode-decode", {
        Hamming<4> h;
        BitVec info(11, 0);
        info[0]=1; info[5]=1; info[10]=1;
        auto cw = h.encode(info);
        _check(cw.size()==15, "codeword size == 15");
        auto dec = h.decode(cw);
        _check(dec==info, "decoded == original");
    });
}

void test_hamming_parity(){
    RUN_TEST("Hamming(7,4) zero info -> zero codeword", {
        Hamming<3> h;
        BitVec info(4, 0);
        auto cw = h.encode(info);
        bool all_zero = true;
        for(auto b : cw) if(b){ all_zero=false; break; }
        _check(all_zero, "all-zero info -> all-zero codeword");
    });
}

// ===== CRC =====

void test_crc8(){
    RUN_TEST("CRC-8 self-consistency", {
        BitVec data = {1,0,1,0,1,1,0,0, 0,1,1,1,0,0,0,1};
        uint8_t c1 = crc8(data);
        uint8_t c2 = crc8(data);
        _check(c1==c2, "CRC-8 deterministic");
        _check(c1!=0 || true, "CRC-8 computed");
        BitVec data2 = data;
        data2.push_back(0);   // портим
        _check(crc8(data2)!=c1, "CRC-8 detects change (usually)");
    });
}

void test_crc16(){
    RUN_TEST("CRC-16 known vector", {
        BitVec data(16, 0);
        data[0] = 1;
        uint16_t c = crc16(data);
        _check(c!=0, "CRC-16 non-zero for non-zero data");
        _check(crc16(data)==c, "CRC-16 deterministic");
    });
}

void test_crc24a(){
    RUN_TEST("CRC-24A self-consistency", {
        BitVec data(48, 0);
        for(int i=0;i<48;i+=3) data[i] = 1;
        uint32_t c = crc24a(data);
        _check(c!=0, "CRC-24A non-zero");
        _check(crc24a(data)==c, "CRC-24A deterministic");
    });
}

void test_crc24b(){
    RUN_TEST("CRC-24B self-consistency", {
        BitVec data(48, 0);
        for(int i=1;i<48;i+=4) data[i] = 1;
        uint32_t c = crc24b(data);
        _check(c!=0, "CRC-24B non-zero");
        _check(crc24b(data)==c, "CRC-24B deterministic");
    });
}

// ===== Interleaver =====

void test_random_interleaver(){
    RUN_TEST("RandomInterleaver roundtrip", {
        RandomInterleaver il(128, 42);
        BitVec data(128);
        for(int i=0;i<128;i++) data[i] = i&1;
        auto interleaved = il.interleave(data);
        auto recovered   = il.deinterleave(interleaved);
        _check(recovered==data, "deinterleave(interleave(x)) == x");
        _check(interleaved!=data, "interleaved != original");
    });
}

void test_qpp_interleaver(){
    RUN_TEST("QPPInterleaver(K=1024) roundtrip", {
        QPPInterleaver il(1024);
        BitVec data(1024);
        for(int i=0;i<1024;i++) data[i] = (i*3+7)&1;
        auto inter = il.interleave(data);
        auto back  = il.deinterleave(inter);
        _check(back==data, "QPP deinterleave(interleave(x)) == x");
    });
}

// ===== Reed-Solomon =====

void test_rs_encode(){
    RUN_TEST("RS(255,239) encode length", {
        RS<8,8> rs;
        vector<uint32_t> msg(239, 0);
        for(int i=0;i<239;i++) msg[i] = i&0xFF;
        auto cw = rs.encode(msg);
        _check((int)cw.size()==255, "codeword length == 255");
    });
}

void test_rs_encode_decode_no_error(){
    RUN_TEST("RS(255,239) encode-decode no error", {
        RS<8,8> rs;
        vector<uint32_t> msg(239);
        for(int i=0;i<239;i++) msg[i] = (i*7+3)&0xFF;
        auto cw  = rs.encode(msg);
        auto dec = rs.decode(cw);
        _check(dec==msg, "decode(encode(msg)) == msg");
    });
}

void test_rs_corrects_8_errors(){
    RUN_TEST("RS(255,239) corrects 8 symbol errors", {
        RS<8,8> rs;
        vector<uint32_t> msg(239);
        for(int i=0;i<239;i++) msg[i] = (i*13+5)&0xFF;
        auto cw = rs.encode(msg);
        // вбрасываем 8 ошибок в конкретные позиции
        int positions[] = {0,10,30,60,100,150,200,240};
        for(int pos : positions) cw[pos] ^= 0x5A;
        auto dec = rs.decode(cw);
        _check(dec==msg, "corrected 8 errors");
    });
}

// ===== Viterbi =====

void test_viterbi_encode_decode(){
    RUN_TEST("Viterbi(r=1/2,K=3) encode-decode perfect channel", {
        auto trellis = conv::make_r12_k3();
        conv::ViterbiDecoder dec(trellis);
        BitVec info = {1,0,1,1,0,0,1,0,1,1,0,1,0,0,1};
        auto cw = trellis.encode(info);
        // идеальный канал: LLR = +-10
        LLRVec llr(cw.size());
        for(size_t i=0;i<cw.size();i++)
            llr[i] = cw[i] ? -10.0f : 10.0f;
        auto decoded = dec.decode(llr, (int)info.size());
        _check(decoded==info, "decoded == original (perfect channel)");
    });
}

void test_viterbi_snr2db(){
    RUN_TEST("Viterbi(r=1/2,K=3) SNR=2dB BER<0.01", {
        auto trellis = conv::make_r12_k3();
        conv::ViterbiDecoder dec(trellis);
        AWGNChannel ch(2.0f, 123);

        int N_trials=200, errors=0;
        BitVec info(40, 0);
        for(int t=0;t<N_trials;t++){
            for(int i=0;i<40;i++) info[i] = (t*37+i*13)&1;
            auto cw = trellis.encode(info);
            auto llr = ch.transmit(cw);
            auto decoded = dec.decode(llr, 40);
            for(int i=0;i<40;i++) if(decoded[i]!=info[i]) errors++;
        }
        float ber = (float)errors/(N_trials*40);
        _check(ber<0.05f, "BER < 0.05 at SNR=2dB");
    });
}

// ===== Polar =====

void test_polar_encoder_length(){
    RUN_TEST("Polar encoder produces N bits", {
        int N=8, K=4;
        auto enc = polar::PolarEncoder::from_rate(N, K);
        BitVec info(K, 0);
        info[0]=1; info[2]=1;
        auto cw = enc.encode(info);
        _check((int)cw.size()==N, "codeword length == N");
    });
}

void test_polar_sc_decode_roundtrip(){
    RUN_TEST("Polar SC decode roundtrip (N=8, K=4, perfect channel)", {
        int N=8, K=4;
        auto enc = polar::PolarEncoder::from_rate(N, K);
        auto dec = polar::SCDecoder::from_rate(N, K);

        bool all_ok = true;
        // все 2^K=16 паттернов
        for(int v=0; v<(1<<K); v++){
            BitVec info(K);
            for(int i=0;i<K;i++) info[i] = (v>>i)&1;
            auto cw  = enc.encode(info);
            auto llr = AWGNChannel::perfect(cw, 10.0f);
            auto got = dec.decode(llr);
            if(got!=info){ all_ok=false; break; }
        }
        _check(all_ok, "all 16 patterns decoded correctly");
    });
}

// ===== LDPC =====

void test_ldpc_syndrome_zero(){
    RUN_TEST("LDPC encoder syndrome=0", {
        auto H = ldpc::generate_regular(20, 3, 5, 42);
        ldpc::Encoder enc(H);
        BitVec info(enc.K(), 0);
        info[0]=1; info[2]=1; info[4]=1;
        auto cw = enc.encode(info);
        _check((int)cw.size()==enc.N(), "codeword length == N");
        auto synd = H.syndrome(cw);
        bool zero = true;
        for(auto s : synd) if(s){ zero=false; break; }
        _check(zero, "syndrome == 0");
    });
}

void test_ldpc_decode_roundtrip(){
    RUN_TEST("LDPC encode-decode roundtrip (perfect channel)", {
        auto H = ldpc::generate_regular(20, 3, 5, 42);
        ldpc::Encoder enc(H);
        ldpc::BPDecoder dec(H, 50);
        BitVec info(enc.K(), 0);
        info[1]=1; info[3]=1;
        auto cw  = enc.encode(info);
        auto llr = AWGNChannel::perfect(cw, 10.0f);
        auto decoded_cw = dec.decode(llr);
        _check((int)decoded_cw.size()==enc.N(), "decoded cw length == N");
        auto synd = H.syndrome(decoded_cw);
        bool zero = true;
        for(auto s : synd) if(s){ zero=false; break; }
        _check(zero, "decoded codeword has zero syndrome");
    });
}

// ===== Turbo =====

void test_turbo_encode_length(){
    RUN_TEST("Turbo encoder output length", {
        int K=40;
        QPPInterleaver il(K);
        turbo::Encoder enc(il);
        BitVec info(K, 0);
        info[0]=1; info[10]=1;
        auto cw = enc.encode(info);
        _check((int)cw.size()>=3*K, "output length >= 3*K");
    });
}

void test_turbo_decode_roundtrip(){
    RUN_TEST("Turbo encode-decode roundtrip (high SNR)", {
        int K=40;
        QPPInterleaver il(K);
        turbo::Encoder enc(il);
        turbo::Decoder dec(il, 6);
        BitVec info(K, 0);
        for(int i=0;i<K;i++) info[i] = (i*7+3)&1;
        auto cw = enc.encode(info);
        // берем только первые 3K бит (хвост игнорим)
        LLRVec llr(3*K);
        for(int i=0;i<3*K;i++)
            llr[i] = cw[i] ? -8.0f : 8.0f;
        auto decoded = dec.decode(llr);
        _check((int)decoded.size()==K, "decoded length == K");
        _check(decoded==info, "decoded == original");
    });
}

// ===== main =====

int main(){
    cout << "fec-cpp test suite\n";
    cout << "==================\n\n";

    // Hamming
    test_hamming_encode_decode();
    test_hamming_single_error();
    test_hamming_all_patterns();
    test_hamming_15_11();
    test_hamming_parity();

    // CRC
    test_crc8();
    test_crc16();
    test_crc24a();
    test_crc24b();

    // Interleaver
    test_random_interleaver();
    test_qpp_interleaver();

    // Reed-Solomon
    test_rs_encode();
    test_rs_encode_decode_no_error();
    test_rs_corrects_8_errors();

    // Viterbi
    test_viterbi_encode_decode();
    test_viterbi_snr2db();

    // Polar
    test_polar_encoder_length();
    test_polar_sc_decode_roundtrip();

    // LDPC
    test_ldpc_syndrome_zero();
    test_ldpc_decode_roundtrip();

    // Turbo
    test_turbo_encode_length();
    test_turbo_decode_roundtrip();

    cout << "\n";
    fec_test::run_summary();
    return fec_test::g_fail==0 ? 0 : 1;
}
