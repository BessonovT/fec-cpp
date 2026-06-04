# matlab-compare

BER-сравнение библиотеки `fec-cpp` с тулбоксами MATLAB (Communications + 5G):
один и тот же код считается обеими реализациями, кривые накладываются на один
график.

- LDPC — одна и та же матрица H (C++ экспортирует, MATLAB загружает), оба декодера
  belief propagation;
- турбо — тот же RSC `[7,5]` и QPP-перемежитель K=256;
- polar — плоский SC (C++) против 5G NR SCL+CRC (MATLAB).

## Запуск

Из этого каталога:

```bash
# 1. C++: считает BER, экспортирует матрицу H и CSV-таблицы
g++ -std=c++17 -O2 -I../fec-cpp/include cpp_compare.cpp -o cpp_compare && ./cpp_compare

# 2. MATLAB: грузит те же данные, гоняет тулбокс, рисует обе кривые
matlab -batch run_compare
```

Нужен MATLAB с Communications Toolbox и 5G Toolbox. Результат — графики
`ldpc_compare.png`, `turbo_compare.png`, `polar_compare.png`, `all_compare.png`
в текущем каталоге.
