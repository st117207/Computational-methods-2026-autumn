#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>
#include <filesystem> 

#include "ode_solver.h"

using namespace falling_body;

void save_solution(const std::string& filename, const ode::Solution& sol,
                   const std::vector<std::string>& columns) {
    std::ofstream file(filename);
    if (!file.is_open()) {
        std::cerr << "Ошибка: не удалось открыть файл " << filename << " для записи!\n";
        return;
    }
    file << "# t";
    for (const auto& c : columns) file << " " << c;
    file << "\n" << std::fixed << std::setprecision(6);
    for (std::size_t i = 0; i < sol.t.size(); ++i) {
        file << sol.t[i];
        for (double val : sol.y[i]) file << " " << val;
        file << "\n";
    }
    std::cout << "Данные успешно сохранены в файл: " << filename << "\n";
}

int main() {
    const std::string out_dir = "/home/st117207/numerical-analysis-3/results/";
    
    std::filesystem::create_directories(out_dir);

    const std::vector<std::string> cols = {"v", "z"};
    const ode::State y0 = {0.0, 0.0};  

    const Params p1{0.01, 8000.0, 1.22, 1.49e-5};
    std::cout << "--- Сценарий 1 (Стальной шар в воздухе) ---\n";
    auto s1 = ode::solve_rk4(make_rhs(p1), y0, 0.0, 10.0, 0.1);
    save_solution(out_dir + "scenario1.txt", s1, cols);
    std::cout << "v(10) из RK4:                    " << s1.y.back()[0] << " м/с\n"
              << "Аналитическая v_term (cd = 0.5): " << terminal_velocity(p1, 0.5) << " м/с\n\n";

    const Params p2{0.036, 1.22, 1000.0, 1e-6};
    std::cout << "--- Сценарий 2 (Шарик для пинг-понга в воде) ---\n";

    auto s2a = ode::solve_rk4(make_rhs(p2), y0, 0.0, 0.5, 0.1);
    save_solution(out_dir + "scenario2_rk4_bad_h0.1.txt", s2a, cols);
    std::cout << "RK4 (h=0.1), v(0.5) = " << s2a.y.back()[0]
              << " м/с (ожидается неустойчивость)\n";

    auto s2b = ode::solve_rk4(make_rhs(p2), y0, 0.0, 0.5, 0.01);
    save_solution(out_dir + "scenario2_rk4_good_h0.01.txt", s2b, cols);
    std::cout << "RK4 (h=0.01), v(0.5) = " << s2b.y.back()[0] << " м/с\n";

    auto s2c = ode::solve_implicit_euler(make_rhs(p2), make_jacobian(p2), y0, 0.0, 0.5, 0.1);
    save_solution(out_dir + "scenario2_implicit_h0.1.txt", s2c, cols);
    std::cout << "Неявный Эйлер (h=0.1), v(0.5) = " << s2c.y.back()[0] << " м/с\n";

    std::cout << "Аналитическая v_term (cd = 0.5): " << terminal_velocity(p2, 0.5) << " м/с\n";
    std::cout << "\nВсе данные сохранены в TXT-файлы в папку: " << out_dir << "\n";
    return 0;
}