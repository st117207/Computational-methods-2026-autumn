#include <cmath>
#include <string>
#include <vector>

using namespace std;

#include "test_eigen.hpp"

#include <gtest/gtest.h>

namespace {

constexpr double kTolerance = 1e-9;

vector<double> transpose(int n, const vector<double>& a) {
    vector<double> t(n * n);
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            t[i + j * n] = a[j + i * n];
        }
    }
    return t;
}

void multiplyMatrices(int n, const vector<double>& a, const vector<double>& b,
                      vector<double>& out) {
    out.assign(n * n, 0.0);
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            for (int k = 0; k < n; ++k) {
                out[i + j * n] += a[i + k * n] * b[k + j * n];
            }
        }
    }
}

void expectIdentity(int n, const vector<double>& m) {
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            const double expected = (i == j) ? 1.0 : 0.0;
            EXPECT_NEAR(m[i + j * n], expected, kTolerance)
                << "at (" << i << ", " << j << ")";
        }
    }
}

TEST(MatrixProperties, SymmetricGenProducesSymmetricMatrix) {
    const int n = 5;
    int seed = 12345;
    vector<double> a(n * n), q(n * n), lambda(n);

    r8symm_gen(n, 1.0, 2.0, seed, a.data(), q.data(), lambda.data());

    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            EXPECT_NEAR(a[i + j * n], a[j + i * n], kTolerance)
                << "at (" << i << ", " << j << ")";
        }
    }
}

TEST(MatrixProperties, SymmetricGenQIsOrthogonal) {
    const int n = 5;
    int seed = 12345;
    vector<double> a(n * n), q(n * n), lambda(n), qqt;

    r8symm_gen(n, 1.0, 2.0, seed, a.data(), q.data(), lambda.data());
    multiplyMatrices(n, q, transpose(n, q), qqt);

    expectIdentity(n, qqt);
}

TEST(MatrixProperties, SymmetricGenReconstructsA) {
    const int n = 5;
    int seed = 12345;
    vector<double> a(n * n), q(n * n), lambda(n), recon(n * n, 0.0);

    r8symm_gen(n, 1.0, 2.0, seed, a.data(), q.data(), lambda.data());

    // A = Q * diag(lambda) * Q^T
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            for (int k = 0; k < n; ++k) {
                recon[i + j * n] += q[i + k * n] * lambda[k] * q[j + k * n];
            }
        }
    }

    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            EXPECT_NEAR(a[i + j * n], recon[i + j * n], kTolerance)
                << "at (" << i << ", " << j << ")";
        }
    }
}

TEST(MatrixProperties, NonsymmetricGenQIsOrthogonal) {
    const int n = 5;
    int seed = 54321;
    vector<double> a(n * n), q(n * n), t(n * n), qqt;

    r8nsymm_gen(n, 1.0, 2.0, seed, a.data(), q.data(), t.data());
    multiplyMatrices(n, q, transpose(n, q), qqt);

    expectIdentity(n, qqt);
}

TEST(MatrixProperties, NonsymmetricGenTIsUpperTriangular) {
    const int n = 5;
    int seed = 54321;
    vector<double> a(n * n), q(n * n), t(n * n);

    r8nsymm_gen(n, 1.0, 2.0, seed, a.data(), q.data(), t.data());

    for (int i = 1; i < n; ++i) {
        for (int j = 0; j < i; ++j) {
            EXPECT_NEAR(t[i + j * n], 0.0, kTolerance)
                << "at (" << i << ", " << j << ")";
        }
    }
}

TEST(MatrixProperties, NonsymmetricGenReconstructsA) {
    const int n = 5;
    int seed = 54321;
    vector<double> a(n * n), q(n * n), t(n * n), recon(n * n, 0.0);

    r8nsymm_gen(n, 1.0, 2.0, seed, a.data(), q.data(), t.data());

    // A = Q^T * T * Q
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            for (int k = 0; k < n; ++k) {
                for (int l = 0; l < n; ++l) {
                    recon[i + j * n] += q[k + i * n] * t[k + l * n] * q[l + j * n];
                }
            }
        }
    }

    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            EXPECT_NEAR(a[i + j * n], recon[i + j * n], kTolerance)
                << "at (" << i << ", " << j << ")";
        }
    }
}

TEST(MatrixProperties, OrthUniformIsOrthogonal) {
    const int n = 6;
    int seed = 777;
    vector<double> a(n * n), aat;

    r8mat_orth_uniform(n, seed, a.data());
    multiplyMatrices(n, a, transpose(n, a), aat);

    expectIdentity(n, aat);
}

}  // namespace