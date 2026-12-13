
// В этот файл вынесены функции для сохранения промежуточных значений и подсчета метрик

#include <vector>
#include <algorithm>
#include <fstream>
#include <iomanip>
using namespace std;

inline double node_weight(int i, int j, int Nx, int Ny) {
    double wij = 1.0;
    if (i == 0 || i == Nx - 1) wij *= 0.5;
    if (j == 0 || j == Ny - 1) wij *= 0.5;
    return wij;
}

void write_timeseries_header(ofstream& file) {
    file << "time,T_mean,E_mean,C_mean,I_mean,T_max,E_max,C_max,I_max\n";
}

void write_timeseries_row(ofstream& file, double t,
                          const vector<vector<double>>& T,
                          const vector<vector<double>>& E,
                          const vector<vector<double>>& C,
                          const vector<vector<double>>& I)
{
    file << setprecision(10);
    int Nx = T.size();
    int Ny = T[0].size();

    double T_max = T[0][0], E_max = E[0][0], C_max = C[0][0], I_max = I[0][0];
    double T_sum = 0.0, E_sum = 0.0, C_sum = 0.0, I_sum = 0.0;
    double w_sum = 0.0;

    for (int i = 0; i < Nx; ++i) {
        for (int j = 0; j < Ny; ++j) {
            double wij = node_weight(i, j, Nx, Ny);
            T_sum += wij * T[i][j];
            E_sum += wij * E[i][j];
            C_sum += wij * C[i][j];
            I_sum += wij * I[i][j];
            w_sum += wij;
            T_max = max(T_max, T[i][j]);
            E_max = max(E_max, E[i][j]);
            C_max = max(C_max, C[i][j]);
            I_max = max(I_max, I[i][j]);
        }
    }

    file << t << ","
         << T_sum / w_sum << "," << E_sum / w_sum << ","
         << C_sum / w_sum << "," << I_sum / w_sum << ","
         << T_max << "," << E_max << "," << C_max << "," << I_max << "\n";
}

void write_profile_row(ofstream& file, double t, int j,
                       const vector<vector<double>>& T,
                       const vector<vector<double>>& E,
                       const vector<vector<double>>& C,
                       const vector<vector<double>>& I)
{
    int Nx = T.size();
    file << t;
    for (int i = 0; i < Nx; ++i) file << "," << T[i][j];
    for (int i = 0; i < Nx; ++i) file << "," << E[i][j];
    for (int i = 0; i < Nx; ++i) file << "," << C[i][j];
    for (int i = 0; i < Nx; ++i) file << "," << I[i][j];
    file << "\n";
}

struct IntegralMetrics {
    double tumor_load;
    double effector_load;
    double I_avg;
};

IntegralMetrics compute_integrals(const vector<vector<double>>& T,
                                  const vector<vector<double>>& E,
                                  const vector<vector<double>>& I,
                                  double dx, double dy)
{
    int Nx = T.size();
    int Ny = T[0].size();
    double dA = dx * dy;
    double area = (Nx - 1) * (Ny - 1) * dA;

    double T_sum = 0.0, E_sum = 0.0, I_sum = 0.0;
    for (int i = 0; i < Nx; ++i) {
        for (int j = 0; j < Ny; ++j) {
            double wij = node_weight(i, j, Nx, Ny);
            T_sum += wij * T[i][j];
            E_sum += wij * E[i][j];
            I_sum += wij * I[i][j];
        }
    }

    IntegralMetrics m;
    m.tumor_load    = T_sum * dA;
    m.effector_load = E_sum * dA;
    m.I_avg         = I_sum * dA / area;
    return m;
}

void write_integrals_header(ofstream& file) {
    file << "time,M_T,M_E,I_avg\n";
}

void write_integrals_row(ofstream& file, double t,
                         const vector<vector<double>>& T,
                         const vector<vector<double>>& E,
                         const vector<vector<double>>& I,
                         double dx, double dy)
{
    file << setprecision(10);
    IntegralMetrics m = compute_integrals(T, E, I, dx, dy);
    file << t << "," << m.tumor_load << "," << m.effector_load << "," << m.I_avg << "\n";
}
