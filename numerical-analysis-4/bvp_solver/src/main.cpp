#include "bvp_solver.h"
#include <fstream>
#include <vector>
#include <cmath>
#include <iostream>
#include <iomanip>

int main() {
    BVPParams base_params;
    base_params.a = 1.0;
    base_params.b = 4.0;
    base_params.alpha = 9.0;
    base_params.phi_a = 1.0;
    base_params.phi_b = 64.0 - 24.0 * std::log(4.0);

    std::vector<int> grid_sizes = {10, 20, 40, 80, 100, 200, 400};

    std::ofstream conv_file("bvp_convergence.txt");
    if (!conv_file.is_open()) {
        std::cerr << "Ошибка: не удалось открыть файл bvp_convergence.txt для записи.\n";
        return 1;
    }

    double prev_h = 0.0;
    double prev_err_phi = 0.0;
    double prev_err_u = 0.0;

    for (size_t idx = 0; idx < grid_sizes.size(); ++idx) {
        BVPParams params = base_params;
        params.N = grid_sizes[idx];

        BVPResult res = solve_bvp(params);

        double order_phi = 0.0;
        double order_u = 0.0;

        if (idx > 0) {
            double log_h_ratio = std::log(prev_h / res.h);
            order_phi = std::log(prev_err_phi / res.err_phi) / log_h_ratio;
            order_u = std::log(prev_err_u / res.err_u) / log_h_ratio;
        }

        conv_file << params.N << " "
                  << std::scientific << std::setprecision(8) << res.h << " "
                  << res.err_phi << " "
                  << std::fixed << std::setprecision(6) << order_phi << " "
                  << std::scientific << std::setprecision(8) << res.err_u << " "
                  << std::fixed << std::setprecision(6) << order_u << "\n";

        if (params.N == 40) {
            std::ofstream prof_file("bvp_profile_N40.txt");
            if (!prof_file.is_open()) {
                std::cerr << "Ошибка: не удалось открыть файл bvp_profile_N40.txt для записи.\n";
                return 1;
            }

            prof_file << std::scientific << std::setprecision(8);
            for (int i = 0; i <= params.N; ++i) {
                prof_file << res.R[i] << " "
                          << res.phi_num[i] << " "
                          << res.phi_exact[i] << " "
                          << res.u_num[i] << " "
                          << res.u_exact[i] << "\n";
            }
            prof_file.close();
        }

        prev_h = res.h;
        prev_err_phi = res.err_phi;
        prev_err_u = res.err_u;
    }

    conv_file.close();
    return 0;
}