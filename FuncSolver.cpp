//В этом файле лежат вычислительные функции и метод Эйлера

#include <iostream>
#include <vector>
#include <cmath>
#include <fstream>
#include <string>
#include <algorithm>



#include "StartConditions.h"
#include "Writer.cpp"

using namespace std;

// Функция интенсивности терапии u(t), задания функциуй Хевисайда: u(t) = u_0 * H(t - t_start)
double get_therapy(double t, const Params& p) {
    if (!p.use_therapy) return 0.0;
    return (t >= p.t_start) ? p.u_0 : 0.0;
}

// Функция вычисляет эффективную иммуносупрессивную активность с учетом терапии
double I_eff(double I_val, double nu, double u) { return I_val / (1.0 + nu * u); }


// Функция реализует яный метод Эйлера
double Method_Euler(const Params& p, int Nx, int Ny, double dx, double dy, double dt, double t_max)
{
    vector<vector<double>> T(Nx, vector<double>(Ny, 0.0));
    vector<vector<double>> E(Nx, vector<double>(Ny, 0.0));
    vector<vector<double>> C(Nx, vector<double>(Ny, 0.0));
    vector<vector<double>> I(Nx, vector<double>(Ny, 0.0));

    for (int i = 0; i < Nx; ++i) {
        for (int j = 0; j < Ny; ++j) {
            double x = i * dx;
            double y = j * dy;
            T[i][j] = T_init(x, y);
            E[i][j] = E_init(p);
            C[i][j] = C_init(x, y, p);
            I[i][j] = I_init(x, y, p);
        }
    }

    string out_filename = p.use_therapy ? "timeseries_with_therapy.csv" : "timeseries_no_therapy.csv";
    ofstream ts_file(out_filename);
    if (!ts_file.is_open()) { cerr << "Can't open output file!" << endl; return 1; }
    
    write_timeseries_header(ts_file);
    string metrics_filename = p.use_therapy ? "metrics_with_therapy.csv": "metrics_no_therapy.csv";
    ofstream metrics_file(metrics_filename);
    if (!metrics_file.is_open()) { cerr << "Can't open metrics file!" << endl; return 1; }
    write_integrals_header(metrics_file);

    ofstream prof_file("profiles_tumor.csv");
    prof_file << "t";
    for (int i = 0; i < Nx; ++i) prof_file << ",T_x" << i;
    for (int i = 0; i < Nx; ++i) prof_file << ",E_x" << i;
    for (int i = 0; i < Nx; ++i) prof_file << ",C_x" << i;
    for (int i = 0; i < Nx; ++i) prof_file << ",I_x" << i;
    prof_file << "\n";

    int save_interval = static_cast<int>(0.1 / dt + 0.5);
    long long n_steps = (long long)(t_max / dt + 0.5);
    int j_center = Ny / 2;
    double next_profile_time = 0.0;

    cout << "Started calculations.." << endl;
    IntegralMetrics m0 = compute_integrals(T, E, I, dx, dy);
    double M_T_0 = m0.tumor_load;
    cout << " M_T(0) = " << M_T_0 << endl;

    for (long long step = 0; step <= n_steps; ++step) {
        double t = step * dt;
        double u_current = get_therapy(t, p); // Текущая интенсивность терапии по Хевисайду

        if (step % save_interval == 0) {
        write_timeseries_row(ts_file, t, T, E, C, I);
        write_integrals_row(metrics_file, t, T, E, I, dx, dy);}
        
        if (t >= next_profile_time - 1e-9) {
            write_profile_row(prof_file, t, j_center, T, E, C, I);
            next_profile_time += 10.0;
        }

        vector<vector<double>> T_next = T;
        vector<vector<double>> E_next = E;
        vector<vector<double>> C_next = C;
        vector<vector<double>> I_next = I;

        for (int i = 0; i < Nx; ++i) {
            for (int j = 0; j < Ny; ++j) {

                int i_m = get_left(i);
                int i_p = get_right(i, Nx);
                int j_m = get_left(j);
                int j_p = get_right(j, Ny);

                double lap_T = (T[i_p][j] - 2.0*T[i][j] + T[i_m][j]) / (dx*dx) + (T[i][j_p] - 2.0*T[i][j] + T[i][j_m]) / (dy*dy);
                double lap_C = (C[i_p][j] - 2.0*C[i][j] + C[i_m][j]) / (dx*dx) + (C[i][j_p] - 2.0*C[i][j] + C[i][j_m]) / (dy*dy);
                double lap_I = (I[i_p][j] - 2.0*I[i][j] + I[i_m][j]) / (dx*dx) + (I[i][j_p] - 2.0*I[i][j] + I[i][j_m]) / (dy*dy);

                // Консервативная дивергентная форма переноса E:
                // dE/dt = div(G),  G = D_E*grad(E) - X*E*grad(C) 
                // Прежняя развёрнутая форма X*(dE.dx*dC.dx + dE.dy*dC.dy + E*lap_C)
                // нарушает баланс массы E 
                // Дивергентная форма сохраняет трапециевидную массу точно
                double Gx_p = p.D_E * (E[i_p][j] - E[i][j]) / dx
                            - p.X * 0.5 * (E[i_p][j] + E[i][j]) * (C[i_p][j] - C[i][j]) / dx;
                double Gx_m = p.D_E * (E[i][j] - E[i_m][j]) / dx
                            - p.X * 0.5 * (E[i][j] + E[i_m][j]) * (C[i][j] - C[i_m][j]) / dx;
                double Gy_p = p.D_E * (E[i][j_p] - E[i][j]) / dy
                            - p.X * 0.5 * (E[i][j_p] + E[i][j]) * (C[i][j_p] - C[i][j]) / dy;
                double Gy_m = p.D_E * (E[i][j] - E[i][j_m]) / dy
                            - p.X * 0.5 * (E[i][j] + E[i][j_m]) * (C[i][j] - C[i][j_m]) / dy;
                double div_G_E = (Gx_p - Gx_m) / dx + (Gy_p - Gy_m) / dy;

                double I_eff_val = I_eff(I[i][j], p.nu, u_current);

                double dT_dt = p.D_T * lap_T + p.r * T[i][j] * (1.0 - T[i][j] / p.k_T) - (p.k * T[i][j] * E[i][j]) / (1.0 + p.a * I_eff_val);
                double dE_dt = div_G_E + p.p * (T[i][j] / (p.h_E + T[i][j])) * E[i][j] / (1.0 + p.B * I_eff_val) - p.d_E * E[i][j] + p.s_E;
                double dC_dt = p.D_C * lap_C + p.q_C * T[i][j] - p.lambd_C * C[i][j];
                double dI_dt = p.D_I * lap_I + p.q_I * T[i][j] + p.q_A * (T[i][j] * E[i][j]) / (p.h_I + T[i][j]) - p.lambd_I * I[i][j];

                T_next[i][j] = max(0.0, T[i][j] + dt * dT_dt);
                E_next[i][j] = max(0.0, E[i][j] + dt * dE_dt);
                C_next[i][j] = max(0.0, C[i][j] + dt * dC_dt);
                I_next[i][j] = max(0.0, I[i][j] + dt * dI_dt);
            }
        }

        T = T_next;
        E = E_next;
        C = C_next;
        I = I_next;
}

    ts_file.close();
    IntegralMetrics m_final = compute_integrals(T, E, I, dx, dy);
    double M_T_final = m_final.tumor_load;
    double R_T = M_T_final / M_T_0;
    metrics_file.close();

    cout << "M_T(0)     = " << M_T_0              << endl;
    cout << "M_T(t_30)   = " << M_T_final          << endl;
    cout << "M_E(t_30)   = " << m_final.effector_load << endl;
    cout << "I_avg(t_30) = " << m_final.I_avg      << endl;
    cout << "R_T = M_T(t_30)/M_T(0) = " << R_T     << endl;
    if (R_T < 1.0) cout << "R_T < 1" << endl;
    else cout << "R_T > 1"  << endl;
    
    prof_file.close();
    cout << "Calculations completed" << endl;
    return 0;
}
