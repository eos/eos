/* vim: set sw=4 sts=4 et foldmethod=syntax : */

/*
 * Copyright (c) 2010-2026 Danny van Dyk
 *
 * This file is part of the EOS project. EOS is free software;
 * you can redistribute it and/or modify it under the terms of the GNU General
 * Public License version 2, as published by the Free Software Foundation.
 *
 * EOS is distributed in the hope that it will be useful, but WITHOUT ANY
 * WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
 * FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more
 * details.
 *
 * You should have received a copy of the GNU General Public License along with
 * this program; if not, write to the Free Software Foundation, Inc., 59 Temple
 * Place, Suite 330, Boston, MA  02111-1307  USA
 */

#include <eos/maths/power-of.hh>
#include <eos/utils/qcd.hh>
#include <eos/utils/stringify.hh>

#include <algorithm>
#include <cmath>

namespace eos
{
    namespace qcd_impl
    {
        /*
         * RGE for a = alpha_s / pi with t = ln(mu^2 / mu_0^2), cf. [CKS:2000A], Eq. (1):
         *
         *   da/dt = beta(a) = -beta0 a^2 P(a),   P(a) = 1 + b1 a + b2 a^2 + b3 a^3.
         *
         * Its exact solution is t = int_{a_0}^{a} da' / beta(a'), which we solve for a by Newton's
         * method, since d/da of the right-hand side is 1 / beta(a). Partial fractions give
         *
         *   1 / (a^2 P(a)) = 1 / a^2 - b1 / a + R(a),
         *   R(a) = [(b1^2 - b2) + (b1 b2 - b3) a + b1 b3 a^2] / P(a),
         *
         * so the singular terms integrate in closed form, and R is regular for a > 0 below the
         * Landau pole. We integrate R with an 8-point Gauss-Legendre rule, which is accurate to
         * double precision for all values of a that occur in practice.
         */
        struct RunningCoupling
        {
                double beta0, b1, b2, b3;

                inline double
                polynomial(const double & a) const
                {
                    return 1.0 + a * (b1 + a * (b2 + a * b3));
                }

                inline double
                beta(const double & a) const
                {
                    return -beta0 * a * a * polynomial(a);
                }

                inline double
                remainder(const double & a) const
                {
                    return ((b1 * b1 - b2) + a * ((b1 * b2 - b3) + a * b1 * b3)) / polynomial(a);
                }

                double
                integral(const double & a, const double & a_0) const
                {
                    static const std::array<double, 4> x{ 0.18343464249564980, 0.52553240991632899, 0.79666647741362674, 0.96028985649753623 };
                    static const std::array<double, 4> w{ 0.36268378337836198, 0.31370664587788729, 0.22238103445337447, 0.10122853629037626 };

                    const double center = 0.5 * (a + a_0), half_width = 0.5 * (a - a_0);

                    double r = 0.0;
                    for (unsigned i = 0; i < 4; ++i)
                    {
                        r += w[i] * (remainder(center - half_width * x[i]) + remainder(center + half_width * x[i]));
                    }

                    return (1.0 / a - 1.0 / a_0 + b1 * std::log(a / a_0) - half_width * r) / beta0;
                }
        };
    } // namespace qcd_impl

    const double QCD::casimir_f = 4.0 / 3.0;

    /* 6 flavor QCD constants */

    // cf. [CKS:2000A], Eq. (2), p. 2 with n_f = 6
    const QCD::BetaFunction QCD::beta_function_nf_6{
        {
         21.0 / 3.0,
         78.0 / 3.0,
         -65.0 / 2.0,
         2472.2837425797160, }
    };

    /* 5 flavor QCD constants */

    // cf. [CKS:2000A], Eq. (2), p. 2 with n_f = 5
    const QCD::BetaFunction QCD::beta_function_nf_5{
        {
         23.0 / 3.0,
         116.0 / 3.0,
         9769.0 / 54.0,
         4826.1563287908967, }
    };

    // cf. [CKS:2000A], Eq. (7), p. 5 with n_f = 5
    const QCD::AnomalousMassDimension QCD::gamma_m_nf_5{
        {
         1.0, 506.0 / 9.0,
         474.87124557719461, 2824.7862379694232,
         }
    };

    /* 4 flavor QCD constants */

    // cf. [CKS:2000A], Eq. (2), p. 2 with n_f = 4
    const QCD::BetaFunction QCD::beta_function_nf_4{
        {
         25.0 / 3.0,
         154.0 / 3.0,
         21943.0 / 54.0,
         8035.1864197901160, }
    };

    // cf. [CKS:2000A], Eq. (7), p. 5 with n_f = 4
    const QCD::AnomalousMassDimension QCD::gamma_m_nf_4{
        {
         1.0, 526.0 / 9.0,
         636.61057670866927, 6989.5510103599477,
         }
    };

    /* 3 flavor QCD constants */

    // cf. [CKS:2000A], Eq. (2), p. 2 with n_f = 3
    const QCD::BetaFunction QCD::beta_function_nf_3{
        {
         9.0, 64.0,
         3863.0 / 6.0,
         12090.378130803711, }
    };

    // cf. [CKS:2000A], Eq. (7), p. 5 with n_f = 3
    const QCD::AnomalousMassDimension QCD::gamma_m_nf_3{
        { 1.0, 182.0 / 3.0, 794.89311771668714, 11331.304567227756 }
    };

    double
    QCD::alpha_s(const double & mu, const double & alpha_s_0, const double & mu_0, const BetaFunction & beta, unsigned int loop_order)
    {
        if (loop_order == 0)
        {
            throw InternalError("QCD::alpha_s: zero loop order not implemented");
        }
        if (loop_order > 4)
        {
            throw InternalError("QCD::alpha_s: loop order " + stringify(loop_order) + " not yet implemented");
        }

        std::array<double, 4> switches;
        std::generate(switches.begin(), switches.end(), [i = 0u, l = loop_order]() mutable { return (i++ < l) ? 1.0 : 0.0; });

        // Adjust for a different convention on beta function coefficients
        const double                    beta0 = beta[0] / 4.0;
        const qcd_impl::RunningCoupling rc{ beta0, switches[1] * beta[1] / 16.0 / beta0, switches[2] * beta[2] / 64.0 / beta0, switches[3] * beta[3] / 256.0 / beta0 };

        const double a_0 = alpha_s_0 / M_PI;
        const double t   = 2.0 * std::log(mu / mu_0);

        // start from the one-loop solution
        if (1.0 + rc.beta0 * a_0 * t <= 0.0)
        {
            throw InternalError("QCD::alpha_s: Cannot run alpha_s across the Landau pole");
        }
        double a = a_0 / (1.0 + rc.beta0 * a_0 * t);

        for (unsigned i = 0; i < 50; ++i)
        {
            const double delta  = (rc.integral(a, a_0) - t) * rc.beta(a);
            a                  -= delta;

            if (! (a > 0.0))
            {
                break;
            }

            if (std::abs(delta) < 1.0e-14 * a)
            {
                return M_PI * a;
            }
        }

        throw InternalError("QCD::alpha_s: No perturbative solution for mu = " + stringify(mu));
    }

    double
    QCD::alpha_s_decouple_si(const double & alpha_s, const double & mu, const double & m_h, const double & n_l, unsigned int loop_order)
    {
        if ((loop_order == 0) || (loop_order > 4))
        {
            throw InternalError("QCD::alpha_s_decouple_si: loop order " + stringify(loop_order) + " not implemented");
        }

        static const double zeta3 = 1.2020569031595942;

        const double a = alpha_s / M_PI, L = 2.0 * std::log(mu / m_h);

        // cf. [CKS:2000A], Eq. (21)
        const std::array<double, 4> coefficients{ 1.0,
                                                  -L / 6.0,
                                                  L * L / 36.0 - 19.0 / 24.0 * L + 11.0 / 72.0,
                                                  -L * L * L / 216.0 - 131.0 / 576.0 * L * L + (-6793.0 + 281.0 * n_l) / 1728.0 * L - 82043.0 / 27648.0 * zeta3
                                                          + 564731.0 / 124416.0 - 2633.0 / 31104.0 * n_l };

        double result = 0.0;
        for (unsigned i = loop_order; i > 0; --i)
        {
            result = result * a + coefficients[i - 1];
        }

        return alpha_s * result;
    }

    double
    QCD::alpha_s_recouple_os(const double & alpha_s, const double & mu, const double & m_h, const double & n_l, unsigned int loop_order)
    {
        if ((loop_order == 0) || (loop_order > 4))
        {
            throw InternalError("QCD::alpha_s_recouple_os: loop order " + stringify(loop_order) + " not implemented");
        }

        static const double zeta2 = M_PI * M_PI / 6.0, zeta3 = 1.2020569031595942;

        const double a = alpha_s / M_PI, L = 2.0 * std::log(mu / m_h);

        // cf. [CKS:2000A], Eq. (25)
        const std::array<double, 4> coefficients{ 1.0,
                                                  L / 6.0,
                                                  7.0 / 24.0 + 19.0 / 24.0 * L + L * L / 36.0,
                                                  58933.0 / 124416.0 + 2.0 / 3.0 * zeta2 * (1.0 + std::log(2.0) / 3.0) + 80507.0 / 27648.0 * zeta3 + 8941.0 / 1728.0 * L
                                                          + 511.0 / 576.0 * L * L + L * L * L / 216.0 + n_l * (-2479.0 / 31104.0 - zeta2 / 9.0 - 409.0 / 1728.0 * L) };

        double result = 0.0;
        for (unsigned i = loop_order; i > 0; --i)
        {
            result = result * a + coefficients[i - 1];
        }

        return alpha_s * result;
    }

    double
    QCD::m_q_msbar(const double & m_q_0, const double & alpha_s_0, const double & alpha_s_mu, const BetaFunction & beta, const AnomalousMassDimension & gamma_m,
                   unsigned int loop_order)
    {
        if (loop_order == 0)
        {
            throw InternalError("QCD::alpha_s: zero loop order not implemented");
        }
        if (loop_order > 4)
        {
            throw InternalError("QCD::alpha_s: loop order " + stringify(loop_order) + " not yet implemented");
        }

        double                a_mu0 = alpha_s_0 / M_PI;
        double                a_mu  = alpha_s_mu / M_PI;
        std::array<double, 4> switches;
        std::generate(switches.begin(), switches.end(), [i = 0u, l = loop_order]() mutable { return (i++ < l) ? 1.0 : 0.0; });

        // Adjust for a different convention on beta function coefficients
        double beta0 = beta[0] / 4.0;
        double beta1 = switches[1] * beta[1] / 16.0;
        double beta2 = switches[2] * beta[2] / 64.0;
        double beta3 = switches[3] * beta[3] / 256.0;
        double b1    = beta1 / beta0;
        double b2    = beta2 / beta0;
        double b3    = beta3 / beta0;

        // Adjust for a different convention on gamma function coefficients
        double gamma0_m = gamma_m[0];
        double gamma1_m = switches[1] * gamma_m[1] / 16.0;
        double gamma2_m = switches[2] * gamma_m[2] / 64.0;
        double gamma3_m = switches[3] * gamma_m[3] / 256.0;
        double c0       = gamma0_m / beta0;
        double c1       = gamma1_m / beta0;
        double c2       = gamma2_m / beta0;
        double c3       = gamma3_m / beta0;

        // cf. [CKS:2000A], Eq. (10), p. 6
        double c_mu0 = pow(a_mu0, c0)
                       * (1.0 + a_mu0 * (c1 - b1 * c0) + a_mu0 * a_mu0 * 0.5 * (pow(c1 - b1 * c0, 2) + c2 - b1 * c1 + b1 * b1 * c0 - b2 * c0)
                          + a_mu0 * a_mu0 * a_mu0
                                    * (pow(c1 - b1 * c0, 3) / 6.0 + (c1 - b1 * c0) / 2.0 * (c2 - b1 * c1 + b1 * b1 * c0 - b2 * c0)
                                       + (c3 - b1 * c2 + b1 * b1 * c1 - b2 * c1 - b1 * b1 * b1 * c0 + 2.0 * b1 * b2 * c0 - b3 * c0) / 3.0));

        // cf. [CKS:2000A], Eq. (10), p. 6
        double c_mu = pow(a_mu, c0)
                      * (1.0 + a_mu * (c1 - b1 * c0) + a_mu * a_mu * 0.5 * (pow(c1 - b1 * c0, 2) + c2 - b1 * c1 + b1 * b1 * c0 - b2 * c0)
                         + a_mu * a_mu * a_mu
                                   * (pow(c1 - b1 * c0, 3) / 6.0 + (c1 - b1 * c0) / 2.0 * (c2 - b1 * c1 + b1 * b1 * c0 - b2 * c0)
                                      + (c3 - b1 * c2 + b1 * b1 * c1 - b2 * c1 - b1 * b1 * b1 * c0 + 2.0 * b1 * b2 * c0 - b3 * c0) / 3.0));

        // cf. [CKS:2000A], Eq. (9), p. 6
        return m_q_0 * c_mu / c_mu0;
    }

    double
    QCD::m_q_msbar(const double & m_q_pole, const double & alpha_s, const double & nf)
    {
        double a_s = alpha_s / M_PI;

        // cf. [MvR:1999A], Eq. (12), pp. 4-5 for alpha_s = alpha_s(m_q_pole)
        // thus we return m_b(mu)
        return m_q_pole * (1.0 + a_s * (-4.0 / 3.0 + a_s * (1.04 * nf - 14.3323 + a_s * (-0.65269 * nf * nf + 26.9239 * nf - 198.8068))));
    }

    double
    QCD::m_q_pole(const double & m_q_MSbar, const double & alpha_s_mb, const double & nf, unsigned int loop_order)
    {
        double a_s = alpha_s_mb / M_PI;

        // cf. [CERN2003-002], Eq. (16), p. 45
        // Collect result from the inside out: m_q_MSbar * (1.0 + a_s ... * (... + a_s ... ) )
        double result = 0.0;
        switch (loop_order)
        {
            case 3:
                result = 190.8 - 26.7 * nf + 0.65 * power_of<2>(nf);
                // fall through
            case 2:
                result = 13.44 - 1.04 * nf + a_s * result;
                // fall through
            case 1:
                result = 4.0 / 3.0 + a_s * result;
                // fall through
            case 0:  result = 1.0 + a_s * result; break;
            default: throw InternalError("QCD::m_q_pole: loop order " + stringify(loop_order) + " not yet implemented");
        }
        return m_q_MSbar * result;
    }

    double
    QCD::m_q_ps(const double & m_q_MSbar, const double & alpha_s_mb, const double & mu_f, const double & nf, const QCD::BetaFunction & beta)
    {
        double a_s = alpha_s_mb / M_PI;
        double K   = 13.44 - 1.04 * nf;
        double a_1 = 10.33 - 1.11 * nf;
        double b_0 = beta[0];
        double L   = log(mu_f / m_q_MSbar);

        // cf. [B:1998A], Eq. (25), p. 12
        return m_q_MSbar * (1.0 + a_s * (4.0 / 3.0 * (1.0 - mu_f / m_q_MSbar) + a_s * (K - (mu_f / 3.0 / m_q_MSbar) * (a_1 - 2.0 * b_0 * (L - 1.0)))));
    }

    double
    QCD::m_q_kin(const double & m_q_MSbar, const double & alpha_s_mq, const double & mu, const BetaFunction & beta)
    {
        static const double zeta3 = 1.20206;
        static const double ln2   = log(2.0);
        static const double pi = M_PI, pi2 = pi * pi;

        double a_s = alpha_s_mq / M_PI, r = mu / m_q_MSbar;
        double b_0 = beta[0]; // We do not need to adjust for a factor of 4 when using [BBMU:2003A], Eq. (A.8).
        double L   = log(m_q_MSbar / (2.0 * mu));

        // cf. [BBMU:2003A], Eq. (A.8) and the underlying work [MvR:1999A]. Note that
        // the latter does use 4 beta_0 = beta_0|here.
        return m_q_MSbar
               * (1.0
                  + a_s
                            * (4.0 / 3.0 * (1.0 - 4.0 / 3.0 * r - r * r / 2.0)
                               + a_s
                                         * (b_0 / 2.0 * (pi2 / 6.0 + 71.0 / 48.0) + 665.0 / 144.0 + pi2 / 18.0 * (2.0 * ln2 - 19.0 / 2.0) - zeta3 / 6.0 - 8.0 / 3.0
                                            - r * (8.0 * b_0 / 9.0 * (L + 8.0 / 3.0) - 8.0 * pi2 / 9.0 + 52.0 / 9.0)
                                            - r * r * (b_0 / 3.0 * (L + 13.0 / 6.0) - pi2 / 3.0 + 23.0 / 18.0)
                                            + a_s * b_0 * b_0 / 4.0
                                                      * (2353.0 / 2592.0 + 13.0 / 36.0 * pi2 + 7.0 / 6.0 * zeta3
                                                         - r * 16.0 / 9.0 * (power_of<2>(L + 8.0 / 3.0) + 67.0 / 36.0 - pi2 / 6.0)
                                                         - r * r * 2.0 / 3.0 * (power_of<2>(L + 13.0 / 6.0) + 10.0 / 9.0 - pi2 / 6.0)))));
    }
} // namespace eos
