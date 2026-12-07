#include <algorithm>
#include <cmath>
#include <utility>

#include "slau.h"

// Вспомогательные функции, которые нужны только внутри этого файла.
namespace {

// Меняет местами строки r1 и r2 матрицы и соответствующие элементы b.
// Столбцы левее from_col в обеих строках уже нулевые, поэтому их не трогаем.
void swap_rows(std::vector<double>& a, std::vector<double>& b, int n,
               int r1, int r2, int from_col)
{
    if (r1 == r2)
        return;
    for (int j = from_col; j < n; ++j)
        std::swap(a[r1 * n + j], a[r2 * n + j]);
    std::swap(b[r1], b[r2]);
}

// Один шаг прямого хода: исключаем x_k из строк k+1 ... n-1.
//   a_ij = a_ij - (a_ik / a_kk) * a_kj,   b_i = b_i - (a_ik / a_kk) * b_k
// Главный элемент a_kk к этому моменту уже проверен на ноль.
void eliminate_column(std::vector<double>& a, std::vector<double>& b, int n, int k)
{
    const int pivot_row = k * n;
    const double pivot = a[pivot_row + k];

    for (int i = k + 1; i < n; ++i) {
        const int row = i * n;
        const double factor = a[row + k] / pivot;
        if (factor == 0.0)
            continue;  // в строке уже ноль - вычитать нечего

        // Элемент под диагональю обнуляем явно, а не вычислением:
        // так не остаётся мусора вида -0.00 и не тратятся лишние операции.
        a[row + k] = 0.0;
        for (int j = k + 1; j < n; ++j)
            a[row + j] -= factor * a[pivot_row + j];
        b[i] -= factor * b[k];
    }
}

}  // namespace

// ---------------------------------------------------------------- общие функции

double max_abs_element(const std::vector<double>& a)
{
    double max_value = 0.0;
    for (double v : a)
        max_value = std::max(max_value, std::fabs(v));
    return max_value;
}

// Порог относительный: |pivot| <= n * eps * max|a_ij| (scale = n * max|a_ij|).
// Абсолютный порог (например, 1e-18) не работает: для матрицы из чисел
// порядка 1e-20 он отбросит всё, а для чисел порядка 1e+10 пропустит элемент,
// который на самом деле является ошибкой округления нуля.
bool is_zero_pivot(double pivot, double scale)
{
    return !std::isfinite(pivot) || std::fabs(pivot) <= pivot_eps * scale;
}

// Обратный ход: x_i = (b_i - sum_{j > i} a_ij * x_j) / a_ii
void back_substitution(const std::vector<double>& a, const std::vector<double>& b,
                       std::vector<double>& x, int n)
{
    x.assign(n, 0.0);
    for (int i = n - 1; i >= 0; --i) {
        const int row = i * n;
        double sum = b[i];
        for (int j = i + 1; j < n; ++j)
            sum -= a[row + j] * x[j];
        x[i] = sum / a[row + i];
    }
}

// ---------------------------------------------------------------- 5.1 без выбора главного элемента

solve_status gauss_no_pivot(std::vector<double>& a, std::vector<double>& b,
                            std::vector<double>& x, int n)
{
    const double scale = n * max_abs_element(a);

    for (int k = 0; k < n; ++k) {
        // Главный элемент берётся "как есть" с диагонали.
        // Если он ноль - метод неприменим, хотя система может быть разрешима.
        if (is_zero_pivot(a[k * n + k], scale))
            return solve_status::singular;
        eliminate_column(a, b, n, k);
    }

    back_substitution(a, b, x, n);
    return solve_status::ok;
}

// ---------------------------------------------------------------- 5.2 выбор по столбцу

solve_status gauss_col_pivot(std::vector<double>& a, std::vector<double>& b,
                             std::vector<double>& x, int n)
{
    const double scale = n * max_abs_element(a);

    for (int k = 0; k < n; ++k) {
        // Ищем максимальный по модулю элемент в столбце k среди строк k ... n-1.
        int max_row = k;
        double max_value = std::fabs(a[k * n + k]);
        for (int i = k + 1; i < n; ++i) {
            const double value = std::fabs(a[i * n + k]);
            if (value > max_value) {
                max_value = value;
                max_row = i;
            }
        }

        // Если даже максимальный элемент столбца ноль - матрица вырождена.
        if (is_zero_pivot(max_value, scale))
            return solve_status::singular;

        // Перестановка строк не меняет порядок неизвестных,
        // поэтому восстанавливать ничего не нужно.
        swap_rows(a, b, n, k, max_row, k);
        eliminate_column(a, b, n, k);
    }

    back_substitution(a, b, x, n);
    return solve_status::ok;
}
