#include "bfgs.hpp"

#include <iostream> // TODO: Remove

namespace tds::internal {

void BFGS::solve(Eigen::VectorXd &x, std::function<double(const Eigen::VectorXd &, Eigen::VectorXd &)> f,
                 const Tolerance tolerance, const MaxIter max_iter)
{
    m_H = Eigen::MatrixXd::Identity(m_H.rows(), m_H.cols());
    std::size_t iteration = 0;
    m_fx = f(x, m_g);
    // TODO: other stopping criteria
    while (m_g.squaredNorm() > tolerance.value && iteration < max_iter.value) {
        m_p.noalias() = -m_H * m_g;
        const double step_size = wolfe_linesearch(x, f);
        m_y = m_gn - m_g;
        const double py = m_p.dot(m_y);
        m_Hy.noalias() = m_H * m_y;
        const double yHy = m_y.dot(m_Hy);
        m_H.noalias() += ((step_size * py + yHy) / (py * py)) * (m_p * m_p.transpose()) - m_Hy * m_p.transpose() / py -
                         m_p * m_Hy.transpose() / py;
        m_g = m_gn;
        m_fx = m_fn;
        iteration++;
        std::cout << "iteration " << iteration << ": error: " << m_g.squaredNorm() << std::endl;
    }
}

/*
 * Weak Wolfe condtions
 */
double BFGS::wolfe_linesearch(Eigen::VectorXd &x, std::function<double(const Eigen::VectorXd &, Eigen::VectorXd &)> &f)
{
    double alpha = 1.0;
    // How to make configurable?
    const double c1 = 1e-4;
    const double c2 = 0.9;
    const double factor = 0.5;
    const double pg = m_p.dot(m_g);
    x += alpha * m_p;
    while (alpha > 1e-5) {
        m_fn = f(x, m_gn);
        if (m_fn <= m_fx + c1 * alpha * pg && m_p.dot(m_gn) >= c2 * pg)
            return alpha;
        x += (factor - 1.) * alpha * m_p;
        alpha *= factor;
    }
    // TODO: what if line search does not find value that satisfies Wolfe conditions?
    return alpha;
}
} // namespace tds::internal