//В этом файле лежат начальные и граничные условия системы

using namespace std;
#include <cmath>
#include "Parameters.h"

//Начальная концентрация эффекторных клеток
double E_init(const Params& p) {
    return p.s_E / p.d_E;
}

// Начальная концентрация хемоаттрактанта
double C_init(double x, double y, const Params& p, double x_0 = 5.0, double y_0 = 5.0, double T_0 = 1.0e8, double sigma_T = 1.0) {
    double T_val = T_0 * exp(-((x - x_0) * (x - x_0) + (y - y_0) * (y - y_0)) / (2.0 * sigma_T * sigma_T));
    return (p.q_C * T_val) / p.lambd_C;
}

// Начальная концентрация иммуносупрессивного фактора
double I_init(double x, double y, const Params& p, double x_0 = 5.0, double y_0 = 5.0, double T_0 = 1.0e8, double sigma_T = 1.0) {
    double T_val = T_0 * exp(-((x - x_0) * (x - x_0) + (y - y_0) * (y - y_0)) / (2.0 * sigma_T * sigma_T));
    double E_val = E_init(p);
    return (p.q_I * T_val + p.q_A * T_val * E_val / (p.h_I + T_val)) / p.lambd_I;
}

// Начальное распределение опухолевых клеток
double T_init(double x, double y, double x_0 = 5.0, double y_0 = 5.0, double T_0 = 1.0e8, double sigma_T = 1.0) {
    return T_0 * exp(-((x - x_0) * (x - x_0) + (y - y_0) * (y - y_0)) / (2.0 * sigma_T * sigma_T));
}

//Граничные условия
int get_left(int i)  { return (i == 0) ? 1 : i - 1; }
int get_right(int i, int Nx) { return (i == Nx - 1) ? Nx - 2 : i + 1; }