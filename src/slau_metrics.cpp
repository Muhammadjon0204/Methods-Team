#include <algorithm>
#include <cmath>
#include <cstddef>

#include "slau.h"

// Оценка точности найденного решения.
// Все нормы считаются для любого вектора: и для невязки r = Ax - b,
// и для ошибки e = x_exact - x.

// ---------------------------------------------------------------- векторы

// r = A0 * x - b0.
// Важно: сюда передаются ИСХОДНЫЕ матрица и вектор b, а не те,
// которые метод Гаусса превратил в треугольный вид.
void compute_residual(const std::vector<double>& a0, const std::vector<double>& b0,
                      const std::vector<double>& x, std::vector<double>& r, int n)
{
    r.assign(n, 0.0);
    for (int i = 0; i < n; ++i) {
        const int row = i * n;
        double sum = 0.0;
        for (int j = 0; j < n; ++j)
            sum += a0[row + j] * x[j];
        r[i] = sum - b0[i];
    }
}

// e = x_exact - x (только когда точное решение известно: способы 3 и 4).
void compute_error(const std::vector<double>& x_exact, const std::vector<double>& x,
                   std::vector<double>& e)
{
    e.assign(x.size(), 0.0);
    for (std::size_t i = 0; i < x.size(); ++i)
        e[i] = x_exact[i] - x[i];
}

// ---------------------------------------------------------------- нормы

// Евклидова норма: ||v||_2 = sqrt(v_1^2 + ... + v_n^2)
double norm_euclid(const std::vector<double>& v)
{
    double sum = 0.0;
    for (double value : v)
        sum += value * value;
    return std::sqrt(sum);
}

// Манхэттенская норма: ||v||_1 = |v_1| + ... + |v_n|
double norm_manhattan(const std::vector<double>& v)
{
    double sum = 0.0;
    for (double value : v)
        sum += std::fabs(value);
    return sum;
}

// Норма Чебышёва: ||v||_inf = max |v_i|
double norm_chebyshev(const std::vector<double>& v)
{
    double max_value = 0.0;
    for (double value : v)
        max_value = std::max(max_value, std::fabs(value));
    return max_value;
}

// Средняя абсолютная ошибка: E_avg = ||v||_1 / n
double mean_abs_error(const std::vector<double>& v)
{
    if (v.empty())
        return 0.0;
    return norm_manhattan(v) / static_cast<double>(v.size());
}
