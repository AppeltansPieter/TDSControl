#pragma once

#include <Eigen/Dense>
#include <functional>

namespace tds::internal {

struct Tolerance {
    double value;
};
struct MaxIter {
    std::size_t value;
};

class BFGS {
  private:
    Eigen::MatrixXd m_H;
    Eigen::VectorXd m_p;
    Eigen::VectorXd m_g;
    Eigen::VectorXd m_gn;
    Eigen::VectorXd m_y;
    Eigen::VectorXd m_Hy;
    double m_fx;
    double m_fn;

    /**
     * @brief Perform linesearch to find step size that satisfies the Wolfe conditions.
     *
     * @param f funtion to minimize.
     *
     * @return double The found step size.
     */
    double wolfe_linesearch(Eigen::VectorXd &x, std::function<double(const Eigen::VectorXd &, Eigen::VectorXd &)> &f);

  public:
    BFGS(std::size_t n) : m_H(n, n), m_p(n), m_g(n), m_gn(n), m_y(n), m_Hy(n), m_fx(0), m_fn(0) {}

    /**
     * @brief Implementaion of the BFGS algorithm for solving unconstrained nonlinear minimization problems.
     *
     * @details Solves min_{x \in Re^{n}} f(x) with f: R^{n} -> R^{n}.
     *
     * @param x [inout] In: the initial value for x, out: the minimizer.
     * @param f [in] Function to minimize.
     */
    void solve(Eigen::VectorXd &x, std::function<double(const Eigen::VectorXd &, Eigen::VectorXd &)> f,
               const Tolerance tolerance = Tolerance(1e-10), const MaxIter max_iter = MaxIter(10));
};

} // namespace tds::internal
