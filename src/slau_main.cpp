#include <cstddef>
#include <ctime>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

#include "slau.h"

namespace {

// ---------------------------------------------------------------- методы решения

struct method_info {
    const char* name;
    solve_function solve;
};

const method_info methods[] = {
    {"Gauss without pivoting", gauss_no_pivot},
    {"Gauss, pivoting by column (row swaps)", gauss_col_pivot},
    {"Gauss, pivoting by row (column swaps)", gauss_row_pivot},
    {"Gauss, full pivoting", gauss_full_pivot},
    {"Gauss, full pivoting (index arrays)", gauss_full_pivot_indexed},
    {"Householder reflections", householder},
};
constexpr int method_count = sizeof(methods) / sizeof(methods[0]);

// Результат одного запуска метода.
struct solve_result {
    solve_status status = solve_status::ok;
    std::vector<double> a, b;  // матрица и правая часть после работы метода
    std::vector<double> x;     // найденное решение
    std::vector<double> r;     // невязка r = A0 x - b0
    std::vector<double> e;     // ошибка e = x_exact - x (если точное решение известно)
    double time_sec = 0.0;
};

// ---------------------------------------------------------------- ввод

// Повторяет вопрос, пока не будет введено целое число из [min_value, max_value].
// false - если ввод закончился (Ctrl+D / Ctrl+Z), чтобы не зациклиться.
bool ask_int(const std::string& prompt, int& value, int min_value, int max_value)
{
    while (true) {
        std::cout << prompt;
        if (read_int(value, min_value, max_value))
            return true;
        if (std::cin.eof())
            return false;
        std::cout << "Wrong input: enter an integer from " << min_value
                  << " to " << max_value << "\n";
    }
}

// Формирование системы одним из четырёх способов.
bool read_system(linear_system& sys)
{
    std::cout << "Input matrix init type:\n"
              << "1 - keyboard\n"
              << "2 - file\n"
              << "3 - random (known solution)\n"
              << "4 - formula a_ij = 1 / (1 + i + j) (known solution)\n";
    int type = 0;
    if (!ask_int("Your choice: ", type, 1, 4))
        return false;

    if (type == 2) {
        std::string file_name;
        std::cout << "File name (e.g. data/input_example.txt): ";
        if (!(std::cin >> file_name))
            return false;
        return fill_from_file(sys, file_name);
    }

    int n = 0;
    if (!ask_int("Input system size n (1.." + std::to_string(max_size) + "): ", n, 1, max_size))
        return false;

    switch (type) {
    case 1:
        return fill_keyboard(sys, n);
    case 3:
        fill_random(sys, n);
        return true;
    default:
        fill_formula(sys, n);
        return true;
    }
}

// ---------------------------------------------------------------- решение

// Запуск метода на копиях исходных данных. Время измеряется только
// для самого метода: без копирования, вывода и подсчёта метрик.
solve_result run_method(const method_info& method, const linear_system& sys)
{
    solve_result result;
    result.a = sys.a;
    result.b = sys.b;

    const std::clock_t start = std::clock();
    result.status = method.solve(result.a, result.b, result.x, sys.n);
    const std::clock_t finish = std::clock();
    result.time_sec = static_cast<double>(finish - start) / CLOCKS_PER_SEC;

    if (result.status == solve_status::ok) {
        compute_residual(sys.a, sys.b, result.x, result.r, sys.n);
        if (sys.has_exact)
            compute_error(sys.x_exact, result.x, result.e);
    }
    return result;
}

void print_metric(const char* name, double value)
{
    std::cout << "  " << std::left << std::setw(28) << name << std::right
              << std::scientific << std::setprecision(7) << value << "\n";
}

void print_failure(int method_index)
{
    std::cout << "\nMethod failed: pivot element is zero or too close to zero.\n"
              << "The matrix is singular or too ill-conditioned for double precision.\n";
    if (method_index == 0)
        std::cout << "Gauss without pivoting stops at a zero diagonal element - "
                     "try a method with pivoting.\n";
}

// Решение одним методом с подробным выводом.
void solve_and_report(int method_index, const linear_system& sys, int k)
{
    const method_info& method = methods[method_index];
    const solve_result result = run_method(method, sys);

    std::cout << "\n========== " << method.name << " ==========\n";
    if (result.status != solve_status::ok) {
        print_failure(method_index);
        std::cout << "\nElapsed time: " << std::fixed << std::setprecision(6)
                  << result.time_sec << " seconds\n";
        return;
    }

    std::cout << "\nMatrix after the method:";
    print_system(result.a, result.b, sys.n, k);

    std::cout << "\nSolution x:\n";
    print_vector(result.x, k);

    std::cout << "\nResidual r = Ax - b (original A and b):\n";
    print_vector(result.r, k);

    std::cout << "\nResidual norms:\n";
    print_metric("Euclidean norm ||r||_2:", norm_euclid(result.r));
    print_metric("Manhattan norm ||r||_1:", norm_manhattan(result.r));
    print_metric("Chebyshev norm ||r||_inf:", norm_chebyshev(result.r));
    print_metric("Mean absolute error:", mean_abs_error(result.r));

    if (sys.has_exact) {
        std::cout << "\nError e = x_exact - x:\n";
        print_vector(result.e, k);
        std::cout << "\nError norms:\n";
        print_metric("Euclidean norm ||e||_2:", norm_euclid(result.e));
        print_metric("Chebyshev norm ||e||_inf:", norm_chebyshev(result.e));
        print_metric("Mean absolute error:", mean_abs_error(result.e));
    }

    std::cout << "\nElapsed time: " << std::fixed << std::setprecision(6)
              << result.time_sec << " seconds\n";
}

// ---------------------------------------------------------------- сравнение методов

// Один вектор (x или r) всех методов рядом: столбец = метод, строка = номер элемента.
// Выводятся первые k элементов, многоточие и последний элемент.
void print_vectors_side_by_side(const solve_result* results, int n, int k,
                                const std::string& title,
                                std::vector<double> solve_result::*vector_of,
                                int precision)
{
    std::vector<int> rows;
    if (k >= n - 1) {
        for (int i = 0; i < n; ++i)
            rows.push_back(i);
    } else {
        for (int i = 0; i < k; ++i)
            rows.push_back(i);
        rows.push_back(n - 1);
    }
    const bool cut = static_cast<int>(rows.size()) < n;
    const int width = precision + 9;

    std::cout << "\n" << title << " (column = method number from the menu):\n";
    std::cout << std::setw(7) << "i";
    for (int m = 0; m < method_count; ++m)
        std::cout << std::setw(width) << ("[" + std::to_string(m + 1) + "]");
    std::cout << "\n";

    for (std::size_t p = 0; p < rows.size(); ++p) {
        if (cut && p + 1 == rows.size()) {
            std::cout << std::setw(7) << "...";
            for (int m = 0; m < method_count; ++m)
                std::cout << std::setw(width) << "...";
            std::cout << "\n";
        }
        const int i = rows[p];
        std::cout << std::setw(7) << i;
        for (int m = 0; m < method_count; ++m) {
            if (results[m].status != solve_status::ok)
                std::cout << std::setw(width) << "failed";
            else
                std::cout << std::scientific << std::setprecision(precision)
                          << std::setw(width) << (results[m].*vector_of)[i];
        }
        std::cout << "\n";
    }
}

void compare_methods(const linear_system& sys, int k)
{
    solve_result results[method_count];
    for (int m = 0; m < method_count; ++m)
        results[m] = run_method(methods[m], sys);

    std::cout << "\n========== Comparison of methods (same system, n = " << sys.n << ") ==========\n";
    print_vectors_side_by_side(results, sys.n, k, "Solution x", &solve_result::x, 6);
    print_vectors_side_by_side(results, sys.n, k, "Residual r = Ax - b", &solve_result::r, 2);

    std::cout << "\n" << std::left << std::setw(43) << "Method" << std::right
              << std::setw(12) << "||r||_2" << std::setw(12) << "||r||_1"
              << std::setw(12) << "||r||_inf" << std::setw(12) << "E_avg";
    if (sys.has_exact)
        std::cout << std::setw(12) << "||e||_inf";
    std::cout << std::setw(12) << "time, s" << "\n";
    std::cout << std::string(sys.has_exact ? 115 : 103, '-') << "\n";

    for (int m = 0; m < method_count; ++m) {
        const solve_result& res = results[m];
        std::cout << std::left << std::setw(43)
                  << (std::to_string(m + 1) + ". " + methods[m].name) << std::right;
        if (res.status != solve_status::ok) {
            std::cout << std::setw(sys.has_exact ? 60 : 48) << "failed: singular / ill-conditioned";
        } else {
            std::cout << std::scientific << std::setprecision(3)
                      << std::setw(12) << norm_euclid(res.r)
                      << std::setw(12) << norm_manhattan(res.r)
                      << std::setw(12) << norm_chebyshev(res.r)
                      << std::setw(12) << mean_abs_error(res.r);
            if (sys.has_exact)
                std::cout << std::setw(12) << norm_chebyshev(res.e);
        }
        std::cout << std::fixed << std::setprecision(6) << std::setw(12) << res.time_sec << "\n";
    }
}

// ---------------------------------------------------------------- меню

bool ask_method(int& choice)
{
    std::cout << "\nSelect the method:\n";
    for (int m = 0; m < method_count; ++m)
        std::cout << m + 1 << " - " << methods[m].name << "\n";
    std::cout << method_count + 1 << " - Compare all methods\n"
              << "0 - Exit\n";
    return ask_int("Your choice: ", choice, 0, method_count + 1);
}

}  // namespace

int main()
{
    std::cout << "Solving linear system Ax = b\n\n";

    linear_system sys;
    if (!read_system(sys)) {
        std::cout << "Cannot form the system.\n";
        return 1;
    }

    int k = 0;
    if (!ask_int("\nEnter the size of matrix display (1.." + std::to_string(sys.n) + "): ",
                 k, 1, sys.n))
        return 1;

    std::cout << "\nSystem:";
    print_system(sys.a, sys.b, sys.n, k);

    // Можно решать одну и ту же систему разными методами, пока не выбран выход.
    int choice = 0;
    while (ask_method(choice) && choice != 0) {
        if (choice == method_count + 1)
            compare_methods(sys, k);
        else
            solve_and_report(choice - 1, sys, k);
    }

    return 0;
}
