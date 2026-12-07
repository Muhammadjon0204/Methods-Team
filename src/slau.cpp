#include <algorithm>
#include <cmath>
#include <cstddef>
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

// Меняет местами столбцы c1 и c2 во всех строках матрицы.
// При построчном хранении элементы столбца лежат с шагом n, поэтому
// эта операция заметно медленнее перестановки строк.
void swap_columns(std::vector<double>& a, int n, int c1, int c2)
{
    if (c1 == c2)
        return;
    for (int i = 0; i < n; ++i)
        std::swap(a[i * n + c1], a[i * n + c2]);
}

// После перестановки столбцов y_k - это неизвестная с номером order[k].
// Возвращаем компоненты на исходные места: x[order[k]] = y[k].
void restore_order(const std::vector<double>& y, const std::vector<int>& order,
                   std::vector<double>& x)
{
    x.assign(y.size(), 0.0);
    for (std::size_t k = 0; k < y.size(); ++k)
        x[order[k]] = y[k];
}

// max |a[row + j]| по столбцам j = from ... n-1. В цикле нет ветвлений,
// поэтому компилятор обрабатывает несколько элементов за одну инструкцию.
double row_max_abs(const std::vector<double>& a, int row, int from, int n)
{
    double max_value = 0.0;
    for (int j = from; j < n; ++j)
        max_value = std::max(max_value, std::fabs(a[row + j]));
    return max_value;
}

// Номер первого столбца j >= from, где |a[row + j]| == value.
int find_in_row(const std::vector<double>& a, int row, int from, int n, double value)
{
    for (int j = from; j < n; ++j)
        if (std::fabs(a[row + j]) == value)
            return j;
    return from;
}

std::vector<int> identity_order(int n)
{
    std::vector<int> order(n);
    for (int i = 0; i < n; ++i)
        order[i] = i;
    return order;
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

// ---------------------------------------------------------------- 5.3 выбор по строке

solve_status gauss_row_pivot(std::vector<double>& a, std::vector<double>& b,
                             std::vector<double>& x, int n)
{
    const double scale = n * max_abs_element(a);
    // order[k] - какая исходная неизвестная сейчас стоит в столбце k
    std::vector<int> order = identity_order(n);

    for (int k = 0; k < n; ++k) {
        // Ищем максимальный по модулю элемент в строке k среди столбцов k ... n-1.
        // Строка лежит в памяти подряд, поэтому поиск быстрый.
        const int row = k * n;
        int max_col = k;
        double max_value = std::fabs(a[row + k]);
        for (int j = k + 1; j < n; ++j) {
            const double value = std::fabs(a[row + j]);
            if (value > max_value) {
                max_value = value;
                max_col = j;
            }
        }

        if (is_zero_pivot(max_value, scale))
            return solve_status::singular;

        // Перестановка столбцов меняет порядок неизвестных - запоминаем её.
        swap_columns(a, n, k, max_col);
        std::swap(order[k], order[max_col]);
        eliminate_column(a, b, n, k);
    }

    std::vector<double> y;
    back_substitution(a, b, y, n);
    restore_order(y, order, x);
    return solve_status::ok;
}

// ---------------------------------------------------------------- 5.4 выбор по всей матрице

solve_status gauss_full_pivot(std::vector<double>& a, std::vector<double>& b,
                              std::vector<double>& x, int n)
{
    const double scale = n * max_abs_element(a);
    std::vector<int> order = identity_order(n);

    for (int k = 0; k < n; ++k) {
        // Ищем максимум в оставшейся подматрице (строки и столбцы k ... n-1).
        // Обходим по строкам: так элементы читаются из памяти подряд.
        // Поиск стоит ~ (n-k)^2 сравнений на шаге, всего ~ n^3 / 3 - столько же,
        // сколько само исключение. Поэтому сначала находим только максимум строки
        // (row_max_abs - простой цикл, процессор считает его быстро), а номер
        // столбца ищем лишь в той строке, где максимум оказался больше текущего.
        int max_row = k;
        int max_col = k;
        double max_value = -1.0;
        for (int i = k; i < n; ++i) {
            const int row = i * n;
            const double row_max = row_max_abs(a, row, k, n);
            if (row_max > max_value) {
                max_value = row_max;
                max_row = i;
                max_col = find_in_row(a, row, k, n, row_max);
            }
        }

        if (is_zero_pivot(max_value, scale))
            return solve_status::singular;

        // Переставляем и строки (вместе с b), и столбцы (с запоминанием порядка неизвестных).
        swap_rows(a, b, n, k, max_row, k);
        swap_columns(a, n, k, max_col);
        std::swap(order[k], order[max_col]);
        eliminate_column(a, b, n, k);
    }

    std::vector<double> y;
    back_substitution(a, b, y, n);
    restore_order(y, order, x);
    return solve_status::ok;
}

// ---------------------------------------------------------------- 5.4 через массивы индексов

// Тот же алгоритм, но строки и столбцы физически не переставляются.
// Логический элемент (i, j) лежит по адресу a[row_of[i] * n + col_of[j]],
// а перестановка строк или столбцов - это обмен двух чисел в row_of или col_of.
solve_status gauss_full_pivot_indexed(std::vector<double>& a, std::vector<double>& b,
                                      std::vector<double>& x, int n)
{
    const double scale = n * max_abs_element(a);
    std::vector<int> row_of = identity_order(n);
    std::vector<int> col_of = identity_order(n);

    for (int k = 0; k < n; ++k) {
        int max_row = k;
        int max_col = k;
        double max_value = -1.0;
        // Поиск в два шага, как в gauss_full_pivot: максимум строки, затем его столбец.
        for (int i = k; i < n; ++i) {
            const int row = row_of[i] * n;
            double row_max = 0.0;
            for (int j = k; j < n; ++j)
                row_max = std::max(row_max, std::fabs(a[row + col_of[j]]));
            if (row_max > max_value) {
                max_value = row_max;
                max_row = i;
                for (int j = k; j < n; ++j)
                    if (std::fabs(a[row + col_of[j]]) == row_max) {
                        max_col = j;
                        break;
                    }
            }
        }

        if (is_zero_pivot(max_value, scale))
            return solve_status::singular;

        // Вместо перестановки n элементов - обмен двух индексов.
        std::swap(row_of[k], row_of[max_row]);
        std::swap(col_of[k], col_of[max_col]);

        const int pivot_row = row_of[k] * n;
        const double pivot = a[pivot_row + col_of[k]];
        for (int i = k + 1; i < n; ++i) {
            const int row = row_of[i] * n;
            const double factor = a[row + col_of[k]] / pivot;
            if (factor == 0.0)
                continue;
            a[row + col_of[k]] = 0.0;
            for (int j = k + 1; j < n; ++j)
                a[row + col_of[j]] -= factor * a[pivot_row + col_of[j]];
            b[row_of[i]] -= factor * b[row_of[k]];
        }
    }

    // Обратный ход по логическим индексам.
    std::vector<double> y(n, 0.0);
    for (int i = n - 1; i >= 0; --i) {
        const int row = row_of[i] * n;
        double sum = b[row_of[i]];
        for (int j = i + 1; j < n; ++j)
            sum -= a[row + col_of[j]] * y[j];
        y[i] = sum / a[row + col_of[i]];
    }
    restore_order(y, col_of, x);

    // Записываем матрицу в итоговом порядке, чтобы её можно было вывести
    // так же, как после обычного метода (верхнетреугольный вид). Это O(n^2),
    // на фоне O(n^3) самого метода почти ничего не стоит.
    std::vector<double> a_sorted(a.size());
    std::vector<double> b_sorted(n);
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j)
            a_sorted[i * n + j] = a[row_of[i] * n + col_of[j]];
        b_sorted[i] = b[row_of[i]];
    }
    a.swap(a_sorted);
    b.swap(b_sorted);

    return solve_status::ok;
}
