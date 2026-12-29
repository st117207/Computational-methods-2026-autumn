#include "poisson_solver.h"


#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>


namespace fs = std::filesystem;
using namespace poisson;


static const std::string kResultsDir = "/home/st117207/numerical-analysis-5/results/";


using Table = std::vector<std::vector<double>>;


void save_table(const std::string& filename, const Table& rows) {
    const std::string path = kResultsDir + filename;
    std::ofstream file(path);
    if (!file.is_open()) throw std::runtime_error("cannot open file " + path);
    file << std::setprecision(10);
    for (const auto& row : rows) {
        for (std::size_t c = 0; c < row.size(); ++c) {
            if (c) file << ' ';
            file << row[c];
        }
        file << '\n';
    }
}


double field_max(const Field& f) {
    double m = f[0][0];
    for (const auto& col : f)
        for (double v : col) m = std::max(m, v);
    return m;
}


int main() {
    try {
        fs::create_directories(kResultsDir);


        const vortex_flow::Params vp;                        
        const Function2D g  = vortex_flow::make_rhs(vp);     
        const Function2D bc = vortex_flow::make_boundary();  
        const std::vector<int>    sizes   = {20, 40, 80, 100};
        const std::vector<Method> methods = {Method::Jacobi, Method::GaussSeidel, Method::SOR};


        Table iterations_table;
        for (int N : sizes) {
            const Domain d{1.0, 1.0, N, N};
            std::vector<double> row = {static_cast<double>(N)};


            for (Method m : methods) {
                IterSettings s;
                s.tol = 1e-6;
                const Result r = solve(m, d, g, bc, s);
                if (!r.converged)
                    std::cerr << "Warning: " << method_name(m) << ", N=" << N
                              << " did not converge\n";
                row.push_back(r.iterations);


                Table hist;
                for (std::size_t k = 0; k < r.residual_history.size(); ++k)
                    hist.push_back({static_cast<double>(k), r.residual_history[k]});
                save_table(std::string("residual_") + method_name(m) +
                           "_N" + std::to_string(N) + ".txt", hist);


                std::cout << "N=" << N << "  " << method_name(m)
                          << "  iterations=" << r.iterations << "\n";
            }
            iterations_table.push_back(row);
        }
        save_table("iterations_vs_N.txt", iterations_table);


        IterSettings tight;
        tight.tol = 1e-10;
        tight.record_history = false;


        std::map<int, Field> psi;
        Table psi_max_table;
        for (int N : sizes) {
            const Domain d{1.0, 1.0, N, N};
            const Result r = solve(Method::SOR, d, g, bc, tight);
            if (!r.converged)
                std::cerr << "Warning: field solve, N=" << N << " did not converge\n";
            psi[N] = r.u;


            const std::vector<double> prof = slice_at_y(d, r.u, 0.5);
            Table prof_table;
            for (int i = 0; i <= N; ++i) prof_table.push_back({d.x(i), prof[i]});
            save_table("psi_profile_N" + std::to_string(N) + ".txt", prof_table);


            psi_max_table.push_back({static_cast<double>(N), field_max(r.u)});
        }
        save_table("psi_max_vs_N.txt", psi_max_table);


        
        Table grid_conv;
        for (int N : sizes) {
            if (psi.count(2 * N)) {
                grid_conv.push_back({static_cast<double>(N), static_cast<double>(2 * N),
                                     max_diff_refined(psi.at(N), psi.at(2 * N), 2)});
            }
        }
        save_table("grid_convergence.txt", grid_conv);


        const int Nvis = 80;
        const Domain dv{1.0, 1.0, Nvis, Nvis};
        const Field& psi_vis = psi.at(Nvis);
        const vortex_flow::Velocity vel = vortex_flow::velocity(dv, psi_vis);


        Table field_table;
        for (int i = 0; i <= Nvis; ++i)
            for (int j = 0; j <= Nvis; ++j)
                field_table.push_back({dv.x(i), dv.y(j), psi_vis[i][j], vel.u[i][j], vel.v[i][j]});
        save_table("field_N80.txt", field_table);


        std::cout << "Results saved to " << kResultsDir << "\n";
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << "\n";
        return 1;
    }
    return 0;
}