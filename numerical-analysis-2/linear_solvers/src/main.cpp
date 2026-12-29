#include <iostream>
#include <Eigen/Dense>
#include "linear_solvers.h"

int main() {
    Eigen::MatrixXd A(3, 3);
    A << 2, 1, -1,
        -3, -1, 2,
        -2, 1, 2;

    Eigen::VectorXd x_true(3);
    x_true << 8, -11, -3;
    Eigen::VectorXd b = A * x_true;

    std::cout << "Матрица A:\n" << A << "\n\n";
    std::cout << "Вектор b:\n" << b << "\n\n";
    std::cout << "Точное решение:\n" << x_true.transpose() << "\n\n";

    std::cout << "Решение методом Крамера:\n"
              << solve_cramer(A, b).transpose() << "\n\n";

    std::cout << "Решение через LU-разложение:\n"
              << solve_lu(A, b).transpose() << "\n\n";

    std::cout << "Решение методом Якоби:\n"
              << solve_jacobi(A, b).transpose() << "\n";

    return 0;
}