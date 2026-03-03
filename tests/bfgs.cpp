#include "../src/optimization/bfgs.hpp"

#include <Eigen/Dense>
#include <cmath>
#include <gtest/gtest.h>

using namespace tds::internal;

GTEST_TEST(BFGS, simple)
{
    auto f = [](const Eigen::VectorXd &x, Eigen::VectorXd &g) {
        g(0) = 1 + 4 * x(0) + 2 * x(1);
        g(1) = -1 + 2 * (x(0) + x(1));
        return x(0) - x(1) + 2 * x(0) * x(0) + 2 * x(0) * x(1) + x(1) * x(1);
    };
    Eigen::VectorXd x = Eigen::VectorXd::Zero(2);
    BFGS optimizer(2);
    optimizer.solve(x, f);
    std::cout << x << std::endl;
}

GTEST_TEST(BFGS, Rosenbrock)
{
    auto rosenbrock = [](const Eigen::VectorXd &x, Eigen::VectorXd &g) {
        g(0) = -2 * (1. - x(0)) + 200. * (x(1) - std::pow(x(0), 2)) * (-2. * x(0));
        g(1) = 200. * (x(1) - std::pow(x(0), 2));
        return std::pow(1. - x(0), 2) + 100. * std::pow(x(1) - std::pow(x(0), 2), 2);
    };
    Eigen::VectorXd x = Eigen::VectorXd::Zero(2);
    BFGS optimizer(2);
    optimizer.solve(x, rosenbrock, Tolerance(1e-8), MaxIter(200));
    std::cout << x << std::endl;
}