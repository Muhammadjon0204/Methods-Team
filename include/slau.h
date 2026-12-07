#ifndef SLAU_H
#define SLAU_H

#include <string>
#include <vector>

// Решение СЛАУ Ax = b.
//
// Матрица хранится в одномерном динамическом массиве (std::vector<double>),
// элемент A_ij лежит по адресу a[i * n + j].
// Почему одномерный массив, а не double** или vector<vector<double>>:
//   * одно выделение памяти вместо n + 1 и одно освобождение;
//   * все строки лежат в памяти подряд, поэтому проход по строке идёт
//     последовательно и хорошо использует кэш процессора;
//   * копирование всей матрицы (для сохранения исходных данных) - одна операция;
//   * std::vector сам освобождает память, утечек не бывает.

// ---------------------------------------------------------------- константы

constexpr int max_size = 5000;  // ограничение на n (5000^2 * 8 байт = 200 МБ)

// Машинное эпсилон для double (= std::numeric_limits<double>::epsilon()).
// Главный элемент считается нулевым, если |pivot| <= n * pivot_eps * max|a_ij|:
// меньшие значения неотличимы от ошибок округления.
constexpr double pivot_eps = 2.220446049250313e-16;

// ---------------------------------------------------------------- типы

// Исходная система. Методы её не меняют: они работают с копиями a и b,
// а исходные данные нужны для подсчёта невязки r = Ax - b.
struct linear_system {
    int n = 0;
    std::vector<double> a;        // матрица n * n
    std::vector<double> b;        // правая часть, n элементов
    std::vector<double> x_exact;  // точное решение (способы 3 и 4)
    bool has_exact = false;       // известно ли точное решение
};

enum class solve_status {
    ok,        // решение найдено
    singular   // главный элемент равен нулю или слишком близок к нулю
};

// Общий вид всех методов решения: a и b портятся, ответ пишется в x.
using solve_function = solve_status (*)(std::vector<double>& a,
                                        std::vector<double>& b,
                                        std::vector<double>& x,
                                        int n);

// ---------------------------------------------------------------- ввод (slau_io.cpp)

// Чтение числа с клавиатуры с проверкой. false - если ввод некорректен.
bool read_int(int& value, int min_value, int max_value);
bool read_double(double& value);

// Способ 1: ручной ввод матрицы и вектора b.
bool fill_keyboard(linear_system& sys, int n);
// Способ 2: файл в формате "n, затем n*n элементов A, затем n элементов b".
bool fill_from_file(linear_system& sys, const std::string& file_name);
// Способ 3: случайная матрица, точное решение x_i = (-1)^i, b = Ax.
void fill_random(linear_system& sys, int n);
// Способ 4: a_ij = 1 / (1 + i + j), точное решение x_j = (-1)^j, b = Ax.
void fill_formula(linear_system& sys, int n);

// ---------------------------------------------------------------- вывод (slau_io.cpp)

// Вывод матрицы и вектора b. Если n > k, выводятся первые k строк и столбцов,
// многоточия и последняя строка/столбец.
void print_system(const std::vector<double>& a, const std::vector<double>& b, int n, int k);
// Вывод вектора: первые k элементов, многоточие и последний элемент.
void print_vector(const std::vector<double>& v, int k);

// ---------------------------------------------------------------- метод Гаусса (slau.cpp)

double max_abs_element(const std::vector<double>& a);
// scale = n * max|a_ij| исходной матрицы
bool is_zero_pivot(double pivot, double scale);

// Обратный ход для верхнетреугольной матрицы (общий для всех прямых методов).
void back_substitution(const std::vector<double>& a, const std::vector<double>& b,
                       std::vector<double>& x, int n);

solve_status gauss_no_pivot(std::vector<double>& a, std::vector<double>& b,
                            std::vector<double>& x, int n);
// Выбор главного элемента по столбцу: переставляются строки.
solve_status gauss_col_pivot(std::vector<double>& a, std::vector<double>& b,
                             std::vector<double>& x, int n);
// Выбор главного элемента по строке: переставляются столбцы (меняется порядок неизвестных).
solve_status gauss_row_pivot(std::vector<double>& a, std::vector<double>& b,
                             std::vector<double>& x, int n);
// Выбор по всей оставшейся подматрице: переставляются и строки, и столбцы.
solve_status gauss_full_pivot(std::vector<double>& a, std::vector<double>& b,
                              std::vector<double>& x, int n);
// То же самое, но без физической перестановки: строки и столбцы
// переставляются через массивы индексов (для сравнения скорости).
solve_status gauss_full_pivot_indexed(std::vector<double>& a, std::vector<double>& b,
                                      std::vector<double>& x, int n);

// ---------------------------------------------------------------- метод отражений (slau_householder.cpp)

solve_status householder(std::vector<double>& a, std::vector<double>& b,
                         std::vector<double>& x, int n);

// ---------------------------------------------------------------- точность (slau_metrics.cpp)

// r = A0 * x - b0, где A0 и b0 - исходные (не изменённые методом) данные.
void compute_residual(const std::vector<double>& a0, const std::vector<double>& b0,
                      const std::vector<double>& x, std::vector<double>& r, int n);
// e = x_exact - x
void compute_error(const std::vector<double>& x_exact, const std::vector<double>& x,
                   std::vector<double>& e);

double norm_euclid(const std::vector<double>& v);     // sqrt(sum r_i^2)
double norm_manhattan(const std::vector<double>& v);  // sum |r_i|
double norm_chebyshev(const std::vector<double>& v);  // max |r_i|
double mean_abs_error(const std::vector<double>& v);  // sum |r_i| / n

#endif  // SLAU_H
