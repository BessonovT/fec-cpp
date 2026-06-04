#pragma once
#include <cstdint>
#include <vector>
using namespace std;

namespace fec {

// базовые типы которые везде юзаются
typedef uint8_t Bit;
typedef vector<Bit> BitVec;   // массив бит

typedef float LLR;
typedef vector<LLR> LLRVec;   // массив llr-ов

}
