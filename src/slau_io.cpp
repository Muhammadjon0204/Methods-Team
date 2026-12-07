#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstddef>
#include <ctime>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <string>

#include "slau.h"

// Вспомогательные функции, которые нужны только внутри этого файла.
namespace {

constexpr int fixed_precision = 4;      // знаков после точки при обычном выводе
constexpr double large_value = 1e5;     // начиная с этого числа выводим в виде 1.23e+05
constexpr int scientific_width = 11;    // ширина столбца для научной записи

// Сбрасывает ошибку потока и выбрасывает остаток неправильной строки.
void clear_input()
{
    std::cin.clear();
    std::cin.ignore(std::numeric_limits<std::streamsize>::max(), '\n');
}

// После числа должен идти пробел или конец строки: "12abc" считаем ошибкой.
bool number_is_complete()
{
    const int next = std::cin.peek();
    return next == EOF || std::isspace(next);
}

// b = A * x
void multiply(const std::vector<double>& a, const std::vector<double>& x,
              std::vector<double>& b, int n)
{
    b.assign(n, 0.0);
    for (int i = 0; i < n; ++i) {
        double sum = 0.0;
        for (int j = 0; j < n; ++j)
            sum += a[i * n + j] * x[j];
        b[i] = sum;
    }
}

// Заранее известное решение x_i = (-1)^i и правая часть b = A * x.
void set_alternating_solution(linear_system& sys)
{
    sys.x_exact.resize(sys.n);
    for (int i = 0; i < sys.n; ++i)
        sys.x_exact[i] = (i % 2 == 0) ? 1.0 : -1.0;
    sys.has_exact = true;
    multiply(sys.a, sys.x_exact, sys.b, sys.n);
}

// Подготовка пустой системы размера n.
void reset_system(linear_system& sys, int n)
{
    sys.n = n;
    sys.a.assign(static_cast<std::size_t>(n) * n, 0.0);
    sys.b.assign(n, 0.0);
    sys.x_exact.clear();
    sys.has_exact = false;
}

// Какие строки/столбцы показывать: все, если матрица маленькая,
// иначе первые k и последний.
std::vector<int> shown_indices(int n, int k)
{
    std::vector<int> indices;
    if (k >= n - 1) {
        for (int i = 0; i < n; ++i)
            indices.push_back(i);
    } else {
        for (int i = 0; i < k; ++i)
            indices.push_back(i);
        indices.push_back(n - 1);
    }
    return indices;
}

struct number_format {
    bool scientific;
    int width;
};

// Ширина столбца подбирается по самому большому выводимому числу,
// поэтому соседние числа никогда не "склеиваются".
number_format choose_format(const std::vector<double>& values)
{
    double max_value = 0.0;
    for (double v : values)
        if (std::isfinite(v))
            max_value = std::max(max_value, std::fabs(v));

    if (max_value >= large_value)
        return {true, scientific_width};

    const int integer_digits = (max_value < 1.0)
        ? 1
        : static_cast<int>(std::floor(std::log10(max_value))) + 1;
    // пробел-разделитель + знак + цифры + точка + дробная часть
    return {false, 1 + 1 + integer_digits + 1 + fixed_precision};
}

void print_number(double value, const number_format& format)
{
    // Числа, которые округляются до нуля, печатаем как 0, а не "-0.0000".
    const double zero_level = 0.5 * std::pow(10.0, -fixed_precision);
    if (value == 0.0 || (!format.scientific && std::fabs(value) < zero_level))
        value = 0.0;

    if (format.scientific)
        std::cout << std::scientific << std::setprecision(2);
    else
        std::cout << std::fixed << std::setprecision(fixed_precision);
    std::cout << std::setw(format.width) << value;
}

}  // namespace

// ---------------------------------------------------------------- ввод чисел

bool read_int(int& value, int min_value, int max_value)
{
    if (!(std::cin >> value) || !number_is_complete()
        || value < min_value || value > max_value) {
        clear_input();
        return false;
    }
    return true;
}

bool read_double(double& value)
{
    if (!(std::cin >> value) || !number_is_complete() || !std::isfinite(value)) {
        clear_input();
        return false;
    }
    return true;
}

// ---------------------------------------------------------------- способы заполнения

bool fill_keyboard(linear_system& sys, int n)
{
    reset_system(sys, n);

    std::cout << "Enter matrix A (" << n << " x " << n << "), row by row:\n";
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            if (!read_double(sys.a[i * n + j])) {
                std::cout << "Wrong value for A[" << i << "][" << j << "]\n";
                return false;
            }

    std::cout << "Enter vector b (" << n << " values):\n";
    for (int i = 0; i < n; ++i)
        if (!read_double(sys.b[i])) {
            std::cout << "Wrong value for b[" << i << "]\n";
            return false;
        }

    return true;
}

bool fill_from_file(linear_system& sys, const std::string& file_name)
{
    std::ifstream file(file_name);
    if (!file) {
        std::cout << "Cannot open file \"" << file_name << "\"\n";
        return false;
    }

    // Файл открывается один раз: размер читается здесь же, а не в main.
    int n = 0;
    if (!(file >> n) || n < 1 || n > max_size) {
        std::cout << "Wrong system size in file (must be from 1 to " << max_size << ")\n";
        return false;
    }

    reset_system(sys, n);

    for (int k = 0; k < n * n; ++k)
        if (!(file >> sys.a[k])) {
            std::cout << "Not enough numeric data for matrix A: expected " << n * n
                      << " numbers, read " << k << "\n";
            return false;
        }

    for (int i = 0; i < n; ++i)
        if (!(file >> sys.b[i])) {
            std::cout << "Not enough numeric data for vector b: expected " << n
                      << " numbers, read " << i << "\n";
            return false;
        }

    double extra = 0.0;
    if (file >> extra)
        std::cout << "Warning: extra data after vector b is ignored\n";

    return true;
}

void fill_random(linear_system& sys, int n)
{
    // Генератор создаётся один раз (static) и инициализируется временем
    // и random_device, поэтому при каждом запуске получается новая матрица.
    static std::mt19937 generator(std::random_device{}()
                                  ^ static_cast<unsigned>(std::time(nullptr)));
    std::uniform_real_distribution<double> distribution(-10.0, 10.0);

    reset_system(sys, n);
    for (double& element : sys.a)
        element = distribution(generator);

    set_alternating_solution(sys);
}

void fill_formula(linear_system& sys, int n)
{
    reset_system(sys, n);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            sys.a[i * n + j] = 1.0 / (1.0 + i + j);

    set_alternating_solution(sys);
}

// ---------------------------------------------------------------- вывод

void print_system(const std::vector<double>& a, const std::vector<double>& b, int n, int k)
{
    if (n <= 0)
        return;
    if (k < 1)
        k = 1;

    const std::vector<int> rows = shown_indices(n, k);  // для столбцов те же индексы
    const int shown = static_cast<int>(rows.size());
    const bool cut = shown < n;

    std::vector<double> a_shown, b_shown;
    for (int i : rows) {
        for (int j : rows)
            a_shown.push_back(a[i * n + j]);
        b_shown.push_back(b[i]);
    }
    const number_format a_format = choose_format(a_shown);
    const number_format b_format = choose_format(b_shown);

    std::ios state(nullptr);  // запоминаем формат cout, чтобы вернуть его в конце
    state.copyfmt(std::cout);

    // Заголовок: "A" по центру матрицы, "b" по центру правого столбца.
    const int matrix_width = (shown + (cut ? 1 : 0)) * a_format.width;
    std::cout << '\n'
              << std::string(matrix_width / 2, ' ') << 'A'
              << std::string(matrix_width - matrix_width / 2 - 1, ' ') << "  "
              << std::string(b_format.width / 2, ' ') << "b\n";

    for (int r = 0; r < shown; ++r) {
        if (cut && r == shown - 1) {
            // строка из многоточий перед последней строкой
            for (int c = 0; c <= shown; ++c)
                std::cout << std::setw(a_format.width) << "...";
            std::cout << " |" << std::setw(b_format.width) << "..." << '\n';
        }

        const int i = rows[r];
        for (int c = 0; c < shown; ++c) {
            if (cut && c == shown - 1)
                std::cout << std::setw(a_format.width) << "...";
            print_number(a[i * n + rows[c]], a_format);
        }
        std::cout << " |";
        print_number(b[i], b_format);
        std::cout << '\n';
    }

    std::cout.copyfmt(state);
}

void print_vector(const std::vector<double>& v, int k)
{
    const int n = static_cast<int>(v.size());
    if (n == 0)
        return;
    if (k < 1)
        k = 1;

    const std::vector<int> indices = shown_indices(n, k);
    const int shown = static_cast<int>(indices.size());
    const bool cut = shown < n;
    const int index_width = static_cast<int>(std::to_string(n - 1).size());

    std::ios state(nullptr);
    state.copyfmt(std::cout);

    for (int r = 0; r < shown; ++r) {
        if (cut && r == shown - 1)
            std::cout << std::setw(index_width + 4) << "..." << '\n';

        const int i = indices[r];
        double value = v[i];
        if (value == 0.0)
            value = 0.0;  // убираем "-0"
        std::cout << "  [" << std::setw(index_width) << i << "] "
                  << std::scientific << std::setprecision(8) << std::setw(16) << value << '\n';
    }

    std::cout.copyfmt(state);
}
