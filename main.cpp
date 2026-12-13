//Файл для запуска
#include "FuncSolver.cpp"

int main() {
    Params p;

    p.use_therapy = true; 

    int Nx = 41;
    int Ny = 41;
    double dx = Lx / (Nx - 1);
    double dy = Ly / (Ny - 1);

    double dt = 0.00025;
    double t_max = 30.0;
    Method_Euler(p, Nx, Ny, dx, dy, dt, t_max);
    return 0;
}