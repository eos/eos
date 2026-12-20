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
#include <vector>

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

        /*
         * Coefficients of m_b^kin(mu) / m_b(mu_s) in scheme B of [FSS:2020A], i.e., with n_l = 3 massless quarks,
         * a massive charm quark, and alpha_s^(4)(mu_s). The ratio reads
         *
         *   sum_k a^k sum_j (mu / m_b)^j sum_terms l_mb^n_1 l_mu^n_2 l_x^n_3 l_c^n_4 P(x),
         *
         * with a = alpha_s^(4)(mu_s) / pi, x = m_c(mu_c) / m_b(mu_s), and the logarithms
         * l_mb = ln(mu_s^2 / m_b^2), l_mu = ln(2 mu / mu_s), l_x = ln(x), l_c = ln(mu_c^2 / mu_s^2).
         * Each entry holds k, j, (n_1, n_2, n_3, n_4) and the coefficients of the polynomial P(x) in
         * ascending powers of x. They are obtained from the ancillary file of [FSS:2020A].
         */
        struct KineticMassTerm
        {
                unsigned                order;
                unsigned                power_of_mu;
                std::array<unsigned, 4> powers_of_logs;
                std::vector<double>     coefficients;
        };

        // clang-format off
        static const std::vector<KineticMassTerm> kinetic_mass_terms{
            { 0, 0, { 0, 0, 0, 0 }, { +1.00000000000000000e+00 } },
            { 1, 0, { 0, 0, 0, 0 }, { +1.33333333333333326e+00 } },
            { 1, 0, { 1, 0, 0, 0 }, { +1.00000000000000000e+00 } },
            { 1, 1, { 0, 0, 0, 0 }, { -1.77777777777777768e+00 } },
            { 1, 2, { 0, 0, 0, 0 }, { -6.66666666666666630e-01 } },
            { 2, 0, { 0, 0, 0, 0 },
              { +9.27792861224523158e+00, +1.64493406684822641e+00, -1.00000000000000000e+00, +1.64493406684822641e+00, -1.24738542969014965e+00,
                +0.00000000000000000e+00, +8.44444444444444470e-02, +0.00000000000000000e+00, +1.18112244897959177e-02, +0.00000000000000000e+00,
                +3.34929033341731762e-03, +0.00000000000000000e+00, +1.30620174812094009e-03, +0.00000000000000000e+00, +6.13612162063710467e-04,
                +0.00000000000000000e+00, +3.26060157790927004e-04, +0.00000000000000000e+00, +1.89205675007839000e-04, +0.00000000000000000e+00,
                +1.17306190033451870e-04, +0.00000000000000000e+00, +7.65857712850393890e-05, +0.00000000000000000e+00, +5.21188311493469498e-05 } },
            { 2, 0, { 0, 0, 1, 0 },
              { +0.00000000000000000e+00, +0.00000000000000000e+00, +0.00000000000000000e+00, +0.00000000000000000e+00, +7.22222222222222210e-01,
                +0.00000000000000000e+00, -8.88888888888888923e-02, +0.00000000000000000e+00, -2.14285714285714288e-02, +0.00000000000000000e+00,
                -8.46560846560846618e-03, +0.00000000000000000e+00, -4.20875420875420868e-03, +0.00000000000000000e+00, -2.39760239760239760e-03,
                +0.00000000000000000e+00, -1.49572649572649583e-03, +0.00000000000000000e+00, -9.95953937130407722e-04, +0.00000000000000000e+00,
                -6.96594427244582085e-04, +0.00000000000000000e+00, -5.06316295789980002e-04, +0.00000000000000000e+00, -3.79572118702553487e-04 } },
            { 2, 0, { 0, 0, 2, 0 }, { +0.00000000000000000e+00, +0.00000000000000000e+00, +0.00000000000000000e+00, +0.00000000000000000e+00, -3.33333333333333315e-01 } },
            { 2, 0, { 1, 0, 0, 0 }, { +5.62500000000000000e+00 } },
            { 2, 0, { 2, 0, 0, 0 }, { +1.62500000000000000e+00 } },
            { 2, 1, { 0, 0, 0, 0 }, { -1.83381294212539032e+01 } },
            { 2, 1, { 0, 0, 1, 0 }, { -5.92592592592592560e-01 } },
            { 2, 1, { 0, 1, 0, 0 }, { +8.00000000000000000e+00 } },
            { 2, 1, { 1, 0, 0, 0 }, { +2.96296296296296280e-01 } },
            { 2, 2, { 0, 0, 0, 0 }, { -4.48790964408132531e+00 } },
            { 2, 2, { 0, 0, 1, 0 }, { -2.22222222222222210e-01 } },
            { 2, 2, { 0, 1, 0, 0 }, { +3.00000000000000000e+00 } },
            { 2, 2, { 1, 0, 0, 0 }, { +7.77777777777777790e-01 } },
            { 3, 0, { 0, 0, 0, 0 },
              { +9.42137767569694660e+01, +1.90731320077168682e+01, -1.27020843265838721e+01, +1.48275379922758717e+01, +2.18797411759414207e+00,
                +1.03920257844328963e-02, +4.52889067876773743e-01, -2.07411344313160502e-02, +1.91382513986056546e-01, -1.85759176907066385e-02,
                +9.14785501385863287e-02, -1.20773398019416254e-02, +4.88137122209835878e-02, -8.00991514724692932e-03, +2.90538963769746347e-02,
                -5.55731513455753542e-03, +1.87370196053298702e-02, -4.01910799355709256e-03, +1.28252730727206523e-02, -3.00948002240899104e-03,
                +9.18847671110873364e-03, -2.31914212917575403e-03, +6.82387569285511798e-03, -1.83031312249326626e-03, +5.21699744082761152e-03,
                -1.47373744375725590e-03 } },
            { 3, 0, { 0, 0, 0, 1 },
              { +0.00000000000000000e+00, +1.64493406684822641e+00, -2.00000000000000000e+00, +4.93480220054467900e+00, -4.26731949653837628e+00,
                +0.00000000000000000e+00, +4.17777777777777803e-01, +0.00000000000000000e+00, +7.30612244897959201e-02, +0.00000000000000000e+00,
                +2.50272948685647083e-02, +0.00000000000000000e+00, +1.14656667686970724e-02, +0.00000000000000000e+00, +6.19296787128954980e-03,
                +0.00000000000000000e+00, +3.72123602892833645e-03, +0.00000000000000000e+00, +2.40974821301069434e-03, +0.00000000000000000e+00,
                +1.64952937342445526e-03, +0.00000000000000000e+00, +1.17857067248088661e-03, +0.00000000000000000e+00, +8.71279828881773200e-04 } },
            { 3, 0, { 0, 0, 1, 0 },
              { +0.00000000000000000e+00, -1.69976520240983398e+01, -6.68698234880050180e+00, -2.30900004198325135e+01, +9.66896118279457717e+00,
                -2.85121904920359270e+00, -3.99243627907053977e-01, -5.45178147869697871e-01, -2.17127700707030552e-01, -2.37228586511444905e-01,
                -1.33416853916588668e-01, -1.34506393152572623e-01, -8.71387417143459769e-02, -8.71442078220081850e-02, -6.10339442799735024e-02,
                -6.12315424561039670e-02, -4.50834342910148081e-02, -4.54527784384004679e-02, -3.46627585783187697e-02, -3.51095014814445730e-02,
                -2.74876817732419253e-02, -2.79522770269141560e-02, -2.23380213049613925e-02, -2.27897588613602577e-02, -1.85165951453486015e-02,
                -1.89413957900103624e-02 } },
            { 3, 0, { 0, 0, 1, 1 },
              { +0.00000000000000000e+00, +0.00000000000000000e+00, +0.00000000000000000e+00, +0.00000000000000000e+00, +2.22222222222222232e+00,
                +0.00000000000000000e+00, -5.33333333333333326e-01, +0.00000000000000000e+00, -1.71428571428571430e-01, +0.00000000000000000e+00,
                -8.46560846560846514e-02, +0.00000000000000000e+00, -5.05050505050505041e-02, +0.00000000000000000e+00, -3.35664335664335664e-02,
                +0.00000000000000000e+00, -2.39316239316239333e-02, +0.00000000000000000e+00, -1.79271708683473377e-02, +0.00000000000000000e+00,
                -1.39318885448916404e-02, +0.00000000000000000e+00, -1.11389585073795594e-02, +0.00000000000000000e+00, -9.10973084886128326e-03 } },
            { 3, 0, { 0, 0, 2, 0 },
              { +0.00000000000000000e+00, +0.00000000000000000e+00, +0.00000000000000000e+00, +0.00000000000000000e+00, -4.73630260343136378e+00,
                +0.00000000000000000e+00, +2.44290123456790131e-01, +0.00000000000000000e+00, +3.03240740740740727e-02, +0.00000000000000000e+00,
                +5.30796835194983357e-03, +0.00000000000000000e+00, -9.42112928224039347e-04, +0.00000000000000000e+00, -2.66778525707097149e-03,
                +0.00000000000000000e+00, -3.03188380829159379e-03, +0.00000000000000000e+00, -2.94772458169935197e-03, +0.00000000000000000e+00,
                -2.72103878013822383e-03, +0.00000000000000000e+00, -2.46248982022328642e-03, +0.00000000000000000e+00, -2.21275907309210346e-03 } },
            { 3, 0, { 0, 0, 2, 1 }, { +0.00000000000000000e+00, +0.00000000000000000e+00, +0.00000000000000000e+00, +0.00000000000000000e+00, -1.33333333333333326e+00 } },
            { 3, 0, { 0, 0, 3, 0 }, { +0.00000000000000000e+00, +0.00000000000000000e+00, +0.00000000000000000e+00, +0.00000000000000000e+00, +2.70370370370370372e+00 } },
            { 3, 0, { 1, 0, 0, 0 },
              { +4.58882351161514350e+01, +8.49882601204916988e+00, -5.16666666666666696e+00, +8.49882601204916988e+00, -6.44482472006577289e+00,
                +0.00000000000000000e+00, +4.36296296296296293e-01, +0.00000000000000000e+00, +6.10246598639455767e-02, +0.00000000000000000e+00,
                +1.73046667226561396e-02, +0.00000000000000000e+00, +6.74870903195818987e-03, +0.00000000000000000e+00, +3.17032950399583763e-03,
                +0.00000000000000000e+00, +1.68464414858645619e-03, +0.00000000000000000e+00, +9.77562654207168218e-04, +0.00000000000000000e+00,
                +6.06081981839501371e-04, +0.00000000000000000e+00, +3.95693151639370190e-04, +0.00000000000000000e+00, +2.69280627604959210e-04 } },
            { 3, 0, { 1, 0, 1, 0 },
              { +0.00000000000000000e+00, +0.00000000000000000e+00, +0.00000000000000000e+00, +0.00000000000000000e+00, +3.73148148148148140e+00,
                +0.00000000000000000e+00, -4.59259259259259256e-01, +0.00000000000000000e+00, -1.10714285714285710e-01, +0.00000000000000000e+00,
                -4.37389770723104060e-02, +0.00000000000000000e+00, -2.17452300785634135e-02, +0.00000000000000000e+00, -1.23876123876123876e-02,
                +0.00000000000000000e+00, -7.72792022792022793e-03, +0.00000000000000000e+00, -5.14576200850710638e-03, +0.00000000000000000e+00,
                -3.59907120743034039e-03, +0.00000000000000000e+00, -2.61596752824823017e-03, +0.00000000000000000e+00, -1.96112261329652645e-03 } },
            { 3, 0, { 1, 0, 2, 0 }, { +0.00000000000000000e+00, +0.00000000000000000e+00, +0.00000000000000000e+00, +0.00000000000000000e+00, -1.72222222222222232e+00 } },
            { 3, 0, { 2, 0, 0, 0 }, { +1.54016203703703702e+01 } },
            { 3, 0, { 3, 0, 0, 0 }, { +2.86342592592592604e+00 } },
            { 3, 1, { 0, 0, 0, 0 }, { -2.22678329838952692e+02 } },
            { 3, 1, { 0, 0, 0, 1 }, { -5.92592592592592560e-01 } },
            { 3, 1, { 0, 0, 1, 0 }, { -1.38550492437988986e+01 } },
            { 3, 1, { 0, 0, 2, 0 }, { -1.97530864197530853e-01 } },
            { 3, 1, { 0, 1, 0, 0 }, { +1.79265387013507365e+02 } },
            { 3, 1, { 0, 1, 1, 0 }, { +5.33333333333333304e+00 } },
            { 3, 1, { 0, 2, 0, 0 }, { -3.60000000000000000e+01 } },
            { 3, 1, { 1, 0, 0, 0 }, { +6.92752462189944929e+00 } },
            { 3, 1, { 1, 0, 1, 0 }, { +1.97530864197530853e-01 } },
            { 3, 1, { 1, 1, 0, 0 }, { -2.66666666666666652e+00 } },
            { 3, 1, { 2, 0, 0, 0 }, { -4.93827160493827133e-02 } },
            { 3, 2, { 0, 0, 0, 0 },
              { -3.09729483576360458e+01, +1.09662271123215094e+00, -6.66666666666666630e-01, +1.09662271123215094e+00, -8.31590286460099692e-01,
                +0.00000000000000000e+00, +5.62962962962962957e-02, +0.00000000000000000e+00, +7.87414965986394516e-03, +0.00000000000000000e+00,
                +2.23286022227821160e-03, +0.00000000000000000e+00, +8.70801165413960022e-04, +0.00000000000000000e+00, +4.09074774709140365e-04,
                +0.00000000000000000e+00, +2.17373438527284669e-04, +0.00000000000000000e+00, +1.26137116671892676e-04, +0.00000000000000000e+00,
                +7.82041266889679088e-05, +0.00000000000000000e+00, +5.10571808566929260e-05, +0.00000000000000000e+00, +3.47458874328979665e-05 } },
            { 3, 2, { 0, 0, 0, 1 }, { -2.22222222222222210e-01 } },
            { 3, 2, { 0, 0, 1, 0 },
              { -3.89934717012829068e+00, +0.00000000000000000e+00, +0.00000000000000000e+00, +0.00000000000000000e+00, +4.81481481481481455e-01,
                +0.00000000000000000e+00, -5.92592592592592615e-02, +0.00000000000000000e+00, -1.42857142857142853e-02, +0.00000000000000000e+00,
                -5.64373897707231079e-03, +0.00000000000000000e+00, -2.80583613916947231e-03, +0.00000000000000000e+00, -1.59840159840159840e-03,
                +0.00000000000000000e+00, -9.97150997150997222e-04, +0.00000000000000000e+00, -6.63969291420271851e-04, +0.00000000000000000e+00,
                -4.64396284829721336e-04, +0.00000000000000000e+00, -3.37544197193320001e-04, +0.00000000000000000e+00, -2.53048079135035676e-04 } },
            { 3, 2, { 0, 0, 2, 0 }, { -7.40740740740740700e-02, +0.00000000000000000e+00, +0.00000000000000000e+00, +0.00000000000000000e+00, -2.22222222222222210e-01 } },
            { 3, 2, { 0, 1, 0, 0 }, { +4.97245201300652582e+01 } },
            { 3, 2, { 0, 1, 1, 0 }, { +2.00000000000000000e+00 } },
            { 3, 2, { 0, 2, 0, 0 }, { -1.35000000000000000e+01 } },
            { 3, 2, { 1, 0, 0, 0 }, { +9.29869434025658137e+00 } },
            { 3, 2, { 1, 0, 1, 0 }, { +2.96296296296296280e-01 } },
            { 3, 2, { 1, 1, 0, 0 }, { -4.00000000000000000e+00 } },
            { 3, 2, { 2, 0, 0, 0 }, { +2.87037037037037035e-01 } },
        };
        // clang-format on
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
        return m_q_pole * (1.0 + a_s * (-4.0 / 3.0 + a_s * (1.0414 * nf - 14.3323 + a_s * (-0.65269 * nf * nf + 26.9239 * nf - 198.7068))));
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

    double
    QCD::m_b_kin_with_charm(const double & m_b_msbar, const double & alpha_s_4, const double & mu_s, const double & m_c_msbar, const double & mu_c, const double & mu,
                            unsigned int loop_order)
    {
        if (loop_order > 3)
        {
            throw InternalError("QCD::m_b_kin_with_charm: loop order " + stringify(loop_order) + " not implemented");
        }

        const double                a = alpha_s_4 / M_PI, x = m_c_msbar / m_b_msbar, r = mu / m_b_msbar;
        const std::array<double, 4> logs{ 2.0 * std::log(mu_s / m_b_msbar), std::log(2.0 * mu / mu_s), std::log(x), 2.0 * std::log(mu_c / mu_s) };

        // cf. [FSS:2020A], scheme B
        double result = 0.0;
        for (const auto & term : qcd_impl::kinetic_mass_terms)
        {
            if (term.order > loop_order)
            {
                continue;
            }

            double polynomial = 0.0;
            for (auto c = term.coefficients.crbegin(); c != term.coefficients.crend(); ++c)
            {
                polynomial = polynomial * x + *c;
            }

            double value = polynomial * std::pow(a, term.order) * std::pow(r, term.power_of_mu);
            for (unsigned i = 0; i < 4; ++i)
            {
                value *= std::pow(logs[i], term.powers_of_logs[i]);
            }

            result += value;
        }

        return m_b_msbar * result;
    }
} // namespace eos
