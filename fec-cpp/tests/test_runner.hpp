#pragma once
#include <iostream>
#include <string>
#include <functional>
using namespace std;

namespace fec_test {

static int g_pass = 0;
static int g_fail = 0;
static string g_current_test;

inline void begin_test(const string& name){
    g_current_test = name;
}

inline void check(bool cond, const string& expr, const char* file, int line){
    if(cond){
        g_pass++;
    } else {
        g_fail++;
        cerr << "  FAIL " << g_current_test << " - " << expr
             << " (" << file << ":" << line << ")\n";
    }
}

inline void run_summary(){
    int total = g_pass + g_fail;
    cout << "\n=== " << g_pass << "/" << total << " passed";
    if(g_fail==0) cout << " ===\n";
    else cout << ", " << g_fail << " FAILED ===\n";
}

}

// макросы для тестов
#define TEST(name) \
    do { fec_test::begin_test(name); std::cout << "[....] " << name << "\r"; } while(0)

#define PASS(name) \
    do { std::cout << "[PASS] " << name << "\n"; ++fec_test::g_pass; } while(0)

#define FAIL(name) \
    do { std::cout << "[FAIL] " << name << "\n"; ++fec_test::g_fail; } while(0)

#define EXPECT_TRUE(expr) \
    fec_test::check(!!(expr), #expr, __FILE__, __LINE__)

#define EXPECT_EQ(a, b) \
    fec_test::check((a) == (b), #a " == " #b, __FILE__, __LINE__)

#define RUN_TEST(name, ...) \
    do { \
        fec_test::begin_test(name); \
        bool _ok = true; \
        auto _check = [&](bool c, const char* e) { if(!c){ _ok=false; \
            std::cout << "[FAIL] " << (name) << " - " << e << "\n"; ++fec_test::g_fail; } }; \
        (void)_check; \
        __VA_ARGS__ \
        if(_ok){ std::cout << "[PASS] " << (name) << "\n"; ++fec_test::g_pass; } \
    } while(0)
