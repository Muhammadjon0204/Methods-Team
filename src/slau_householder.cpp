#include <cmath>

#include "slau.h"

// Метод отражений (Хаусхолдера).
//
// Матрица приводится к верхнетреугольному виду R не вычитанием строк,
// как в методе Гаусса, а умножением на матрицы отражения
//     H = I - 2 * v * v^T / (v^T * v).
// H - ортогональная матрица: она не меняет длины векторов, поэтому
// ошибки округления не растут, и выбирать главный элемент не нужно.
//
// На шаге k отражение H_k переводит столбец (a_kk, ..., a_{n-1,k})
// в вектор (alpha, 0, ..., 0), где |alpha| = длина этого столбца.
// После n шагов:  H_{n-1} ... H_1 H_0 A = R,  и система Ax = b
// превращается в Rx = H_{n-1} ... H_0 b, которая решается обратным ходом.
solve_status householder(std::vector<double>& a, std::vector<double>& b,
                         std::vector<double>& x, int n)
{
    const double scale = n * max_abs_element(a);
    std::vector<double> v(n);  // вектор отражения (используются элементы k ... n-1)
    std::vector<double> w(n);  // w_j = v^T * (столбец j) для текущего шага

    for (int k = 0; k < n; ++k) {
        // 1. Длина столбца k ниже диагонали (включая a_kk).
        double column_norm = 0.0;
        for (int i = k; i < n; ++i)
            column_norm += a[i * n + k] * a[i * n + k];
        column_norm = std::sqrt(column_norm);

        // Если весь остаток столбца нулевой, на диагонали R будет 0 -
        // матрица вырождена (или неотличима от вырожденной).
        if (is_zero_pivot(column_norm, scale))
            return solve_status::singular;

        // 2. alpha берём со знаком, противоположным a_kk:
        // тогда v_k = a_kk - alpha не теряет точность из-за вычитания близких чисел.
        const double a_kk = a[k * n + k];
        const double alpha = (a_kk > 0.0) ? -column_norm : column_norm;

        // 3. Вектор отражения v = (столбец k) - alpha * e_k.
        for (int i = k; i < n; ++i)
            v[i] = a[i * n + k];
        v[k] -= alpha;

        double v_norm2 = 0.0;  // v^T * v
        for (int i = k; i < n; ++i)
            v_norm2 += v[i] * v[i];

        // 4. Столбец k после отражения известен заранее: (alpha, 0, ..., 0).
        a[k * n + k] = alpha;
        for (int i = k + 1; i < n; ++i)
            a[i * n + k] = 0.0;

        // 5. Отражение остальных столбцов: a_j = a_j - (2 * (v^T a_j) / (v^T v)) * v.
        // Сначала считаем все w_j = v^T a_j, проходя матрицу по строкам
        // (элементы строки лежат в памяти подряд - так быстрее, чем по столбцам).
        for (int j = k + 1; j < n; ++j)
            w[j] = 0.0;
        for (int i = k; i < n; ++i) {
            const int row = i * n;
            for (int j = k + 1; j < n; ++j)
                w[j] += v[i] * a[row + j];
        }
        for (int i = k; i < n; ++i) {
            const int row = i * n;
            const double factor = 2.0 * v[i] / v_norm2;
            for (int j = k + 1; j < n; ++j)
                a[row + j] -= factor * w[j];
        }

        // 6. То же отражение применяем к правой части b.
        double v_dot_b = 0.0;
        for (int i = k; i < n; ++i)
            v_dot_b += v[i] * b[i];
        const double factor_b = 2.0 * v_dot_b / v_norm2;
        for (int i = k; i < n; ++i)
            b[i] -= factor_b * v[i];
    }

    // 7. Rx = Hb - верхнетреугольная система, обратный ход общий с методом Гаусса.
    back_substitution(a, b, x, n);
    return solve_status::ok;
}
