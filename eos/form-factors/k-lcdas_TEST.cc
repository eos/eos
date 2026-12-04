/* vim: set sw=4 sts=4 et foldmethod=syntax : */

/*
 * Copyright (c) 2021-2026 Danny van Dyk
 * Copyright (c) 2022 Carolina Bolognani
 * Copyright (c) 2024 Stefan Meiser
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

#include <eos/form-factors/k-lcdas.hh>
#include <eos/models/model.hh>

#include <test/test.hh>

#include <cmath>
#include <limits>
#include <vector>

using namespace test;
using namespace eos;

class AntiKaonLCDAsTest : public TestCase
{
    public:
        AntiKaonLCDAsTest() :
            TestCase("k_lcdas_test")
        {
        }

        virtual void
        run() const
        {
            static const double eps = 1e-5;

            Parameters p             = Parameters::Defaults();
            p["QCD::alpha_s(MZ)"]    = 0.1176;
            p["mass::s(2GeV)"]       = 0.095;
            p["mass::u(2GeV)"]       = 0.0085; // we use 8.5 MeV for twice the average u/d quark mass
            p["mass::d(2GeV)"]       = 0.0;
            p["K::a1@1GeV"]          = -0.0525;
            p["K::a2@1GeV"]          = 0.106;
            p["K::f3@1GeV"]          = 0.0045;
            p["K::omega3@1GeV"]      = -1.5;
            p["K::lambda3@1GeV"]     = 1.6;
            p["K::delta4@1GeV"]      = 0.18;
            p["K::omega4@1GeV"]      = 0.2;
            p["mass::K_u"]           = 0.49368;
            p["decay-constant::K_u"] = 0.1561;

            /* Diagnostics */
            {
                AntiKaonLCDAs                                       k(p, Options{});
                Diagnostics                                         diagnostics = k.diagnostics();
                static const std::vector<std::pair<double, double>> reference{
                    // Using running alpha_s from eos these values are reproduced by Carolina Bolognani
                    std::make_pair(+1.00000, 1e-5),   // c_rge(mu = 1.0 GeV)
                    std::make_pair(+0.9511728, 1e-5), // c_rge(mu = 2.0 GeV)
                    std::make_pair(+0.931786, 1e-5),  // c_rge(mu = 3.0 GeV)
                    std::make_pair(+0.920251, 1e-5),  // c_rge(mu = 4.0 GeV)
                };

                TEST_CHECK_DIAGNOSTICS(diagnostics, reference);
            }

            /* Twist 2 */
            {
                AntiKaonLCDAs k(p, Options{});

                // coefficients at mu = 1.0 GeV, 2.0 GeV and 3.0 GeV
                TEST_CHECK_NEARLY_EQUAL(k.a1(1.0), -0.0525, eps);
                TEST_CHECK_NEARLY_EQUAL(k.a1(2.0), -0.04394, eps);
                TEST_CHECK_NEARLY_EQUAL(k.a1(3.0), -0.0408377, eps);

                TEST_CHECK_NEARLY_EQUAL(k.a2(1.0), 0.106, eps);
                TEST_CHECK_NEARLY_EQUAL(k.a2(2.0), 0.0802647, eps);
                TEST_CHECK_NEARLY_EQUAL(k.a2(3.0), 0.071588, eps);

                // scale mu = 1.0 GeV
                TEST_CHECK_NEARLY_EQUAL(k.phi(0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(k.phi(0.3, 1.0), 1.29931, eps);
                TEST_CHECK_NEARLY_EQUAL(k.phi(0.5, 1.0), 1.2615, eps);
                TEST_CHECK_NEARLY_EQUAL(k.phi(0.7, 1.0), 1.14055, eps);
                TEST_CHECK_NEARLY_EQUAL(k.phi(1.0, 1.0), 0.0, eps);

                // scale mu = 2.0 GeV
                TEST_CHECK_NEARLY_EQUAL(k.phi(0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(k.phi(0.3, 2.0), 1.2960971, eps);
                TEST_CHECK_NEARLY_EQUAL(k.phi(0.5, 2.0), 1.3194044, eps);
                TEST_CHECK_NEARLY_EQUAL(k.phi(0.7, 2.0), 1.1632228, eps);
                TEST_CHECK_NEARLY_EQUAL(k.phi(1.0, 2.0), 0.0, eps);
            }

            /* Twist 3 */
            {
                AntiKaonLCDAs k(p, Options{});

                // Using alpha_s, m_s_msbar, m_ud_msbar from eos, with omega3 and lambda3 tested as f3K.omega3(mu), reproduced by Carolina Bolognani
                // coefficients at mu = 1.0 GeV, 2.0 GeV and 3.0 GeV
                TEST_CHECK_NEARLY_EQUAL(k.f3(1.0), 0.00450, eps);
                TEST_CHECK_NEARLY_EQUAL(k.f3(2.0), 0.003483, eps);
                TEST_CHECK_NEARLY_EQUAL(k.f3(3.0), 0.0031375, eps);
                TEST_CHECK_NEARLY_EQUAL(k.mu3(1.0), 1.8931613, eps);
                TEST_CHECK_NEARLY_EQUAL(k.mu3(2.0), 2.45562, eps);
                TEST_CHECK_NEARLY_EQUAL(k.mu3(3.0), 2.7133898, eps);
                TEST_CHECK_NEARLY_EQUAL(k.eta3(1.0), 0.0152273, eps);
                TEST_CHECK_NEARLY_EQUAL(k.eta3(2.0), 0.0090866, eps);
                TEST_CHECK_NEARLY_EQUAL(k.eta3(3.0), 0.0074074, eps);
                TEST_CHECK_NEARLY_EQUAL(k.omega3(1.0), -1.5, eps);
                TEST_CHECK_NEARLY_EQUAL(k.omega3(2.0), -1.0765941, eps);
                TEST_CHECK_NEARLY_EQUAL(k.omega3(3.0), -0.9375603, eps);
                TEST_CHECK_NEARLY_EQUAL(k.lambda3(1.0), 1.6, eps);
                TEST_CHECK_NEARLY_EQUAL(k.lambda3(2.0), 1.2582692, eps);
                TEST_CHECK_NEARLY_EQUAL(k.lambda3(3.0), 1.1259657, eps);

                // phi3p, scale mu = 1.0 GeV
                TEST_CHECK_NEARLY_EQUAL(k.phi3p(0.1, 1.0), 1.042197, eps);
                TEST_CHECK_NEARLY_EQUAL(k.phi3p(0.2, 1.0), 1.0603128, eps);
                TEST_CHECK_NEARLY_EQUAL(k.phi3p(0.3, 1.0), 1.001617, eps);

                // phi3p, scale mu = 2.0 GeV
                TEST_CHECK_NEARLY_EQUAL(k.phi3p(0.1, 2.0), 1.02505906563346, 10.0 * eps);
                TEST_CHECK_NEARLY_EQUAL(k.phi3p(0.2, 2.0), 1.0244506874668, 10.0 * eps);
                TEST_CHECK_NEARLY_EQUAL(k.phi3p(0.3, 2.0), 0.9864369490229, 10.0 * eps);

                // phi3s, scale mu = 1.0 GeV
                TEST_CHECK_NEARLY_EQUAL(k.phi3s(0.1, 1.0), 0.444793, eps);
                TEST_CHECK_NEARLY_EQUAL(k.phi3s(0.2, 1.0), 0.8754404, eps);
                TEST_CHECK_NEARLY_EQUAL(k.phi3s(0.3, 1.0), 1.129987, eps);

                // phi3s, scale mu = 2.0 GeV
                TEST_CHECK_NEARLY_EQUAL(k.phi3s(0.1, 2.0), 0.48817485470923, 10.0 * eps);
                TEST_CHECK_NEARLY_EQUAL(k.phi3s(0.2, 2.0), 0.90492104955636, 10.0 * eps);
                TEST_CHECK_NEARLY_EQUAL(k.phi3s(0.3, 2.0), 1.17374938126405, 10.0 * eps);

                // phi3s first derivative, scale mu = 1.0 GeV
                TEST_CHECK_NEARLY_EQUAL(k.phi3s_d1(0.1, 1.0), 5.05415698117216, 50.0 * eps);
                TEST_CHECK_NEARLY_EQUAL(k.phi3s_d1(0.2, 1.0), 3.43546478643843, 50.0 * eps);
                TEST_CHECK_NEARLY_EQUAL(k.phi3s_d1(0.3, 1.0), 1.71325106403196, 50.0 * eps);

                // phi3s first derivative, scale mu = 2.0 GeV
                TEST_CHECK_NEARLY_EQUAL(k.phi3s_d1(0.1, 2.0), 4.86396743861668, 50.0 * eps);
                TEST_CHECK_NEARLY_EQUAL(k.phi3s_d1(0.2, 2.0), 3.421594, 50.0 * eps);
                TEST_CHECK_NEARLY_EQUAL(k.phi3s_d1(0.3, 2.0), 1.99254814541747, 50.0 * eps);
            }

            /* Twist 4 */
            {
                AntiKaonLCDAs k(p, Options{});

                // coefficients at mu = 1.0 GeV, 2.0 GeV and 3.0 GeV
                TEST_CHECK_NEARLY_EQUAL(k.delta4(1.0), 0.18, eps);
                TEST_CHECK_NEARLY_EQUAL(k.delta4(2.0), 0.1556185, eps);
                TEST_CHECK_NEARLY_EQUAL(k.delta4(3.0), 0.1467824, eps);

                TEST_CHECK_NEARLY_EQUAL(k.kappa4(1.0), -0.0713936, eps);
                TEST_CHECK_NEARLY_EQUAL(k.kappa4(2.0), -0.0835788, eps);
                TEST_CHECK_NEARLY_EQUAL(k.kappa4(3.0), -0.087433, eps);

                TEST_CHECK_NEARLY_EQUAL(k.omega4(1.0), 0.2, eps);
                TEST_CHECK_NEARLY_EQUAL(k.omega4(2.0), 0.1402282, eps);
                TEST_CHECK_NEARLY_EQUAL(k.omega4(3.0), 0.1210013, eps);

                // phi4, scale mu = 1.0 GeV
                TEST_CHECK_NEARLY_EQUAL(k.phi4(0.1, 1.0), 0.3545249, eps);
                TEST_CHECK_NEARLY_EQUAL(k.phi4(0.2, 1.0), 0.7867279, eps);
                TEST_CHECK_NEARLY_EQUAL(k.phi4(0.3, 1.0), 1.115723, eps);

                // phi4, scale mu = 2.0 GeV
                TEST_CHECK_NEARLY_EQUAL(k.phi4(0.1, 2.0), 0.3155536, eps);
                TEST_CHECK_NEARLY_EQUAL(k.phi4(0.2, 2.0), 0.6927382, eps);
                TEST_CHECK_NEARLY_EQUAL(k.phi4(0.3, 2.0), 0.9863838, eps);

                // phi4_d1, scale mu = 1.0 GeV
                TEST_CHECK_NEARLY_EQUAL(k.phi4_d1(0.1, 1.0), 4.3784852, eps);
                TEST_CHECK_NEARLY_EQUAL(k.phi4_d1(0.2, 1.0), 3.983106, eps);
                TEST_CHECK_NEARLY_EQUAL(k.phi4_d1(0.3, 1.0), 2.5008344, eps);

                // phi4_d1, scale mu = 2.0 GeV
                TEST_CHECK_NEARLY_EQUAL(k.phi4_d1(0.1, 2.0), 3.8060217, eps);
                TEST_CHECK_NEARLY_EQUAL(k.phi4_d1(0.2, 2.0), 3.5077793, eps);
                TEST_CHECK_NEARLY_EQUAL(k.phi4_d1(0.3, 2.0), 2.2722513, eps);

                // phi4_d2, scale mu = 1.0 GeV
                TEST_CHECK_NEARLY_EQUAL(k.phi4_d2(0.1, 1.0), 5.8808039, eps);
                TEST_CHECK_NEARLY_EQUAL(k.phi4_d2(0.2, 1.0), -11.2399473, eps);
                TEST_CHECK_NEARLY_EQUAL(k.phi4_d2(0.3, 1.0), -17.0855058, eps);

                // phi4_d2, scale mu = 2.0 GeV
                TEST_CHECK_NEARLY_EQUAL(k.phi4_d2(0.1, 2.0), 4.8725608, eps);
                TEST_CHECK_NEARLY_EQUAL(k.phi4_d2(0.2, 2.0), -9.0305848, eps);
                TEST_CHECK_NEARLY_EQUAL(k.phi4_d2(0.3, 2.0), -14.6602568, eps);

                // psi4, scale mu = 1.0 GeV
                TEST_CHECK_NEARLY_EQUAL(k.psi4(0.1, 1.0), 0.8032157057, eps);
                TEST_CHECK_NEARLY_EQUAL(k.psi4(0.2, 1.0), 0.0727652781, eps);
                TEST_CHECK_NEARLY_EQUAL(k.psi4(0.3, 1.0), -0.3927624849, eps);

                // psi4, scale mu = 2.0 GeV
                TEST_CHECK_NEARLY_EQUAL(k.psi4(0.1, 2.0), 0.682544314913, 5.0 * eps);
                TEST_CHECK_NEARLY_EQUAL(k.psi4(0.2, 2.0), 0.0468748101917, 5.0 * eps);
                TEST_CHECK_NEARLY_EQUAL(k.psi4(0.3, 2.0), -0.34384585374677, 5.0 * eps);

                // psi4_i, scale mu = 1.0 GeV
                TEST_CHECK_NEARLY_EQUAL(k.psi4_i(0.1, 1.0), 0.120411096, eps);
                TEST_CHECK_NEARLY_EQUAL(k.psi4_i(0.2, 1.0), 0.162094602, eps);
                TEST_CHECK_NEARLY_EQUAL(k.psi4_i(0.3, 1.0), 0.143883039, eps);

                // psi4_i, scale mu = 2.0 GeV
                TEST_CHECK_NEARLY_EQUAL(k.psi4_i(0.1, 2.0), 0.10665572380022, 5.0 * eps);
                TEST_CHECK_NEARLY_EQUAL(k.psi4_i(0.2, 2.0), 0.14108842446734, 5.0 * eps);
                TEST_CHECK_NEARLY_EQUAL(k.psi4_i(0.3, 2.0), 0.12424377792813, 5.0 * eps);
            }
        }
} anti_k_lcdas_test;

class KaonLCDAsTest : public TestCase
{
    public:
        KaonLCDAsTest() :
            TestCase("k_lcdas_test")
        {
        }

        virtual void
        run() const
        {
            static const double eps = 1e-5;

            Parameters p             = Parameters::Defaults();
            p["QCD::alpha_s(MZ)"]    = 0.1176;
            p["mass::s(2GeV)"]       = 0.5 * 0.0085;
            p["mass::u(2GeV)"]       = 2.0 * 0.095; // we use 8.5 MeV for twice the average u/d quark mass
            p["mass::d(2GeV)"]       = 0.0;
            p["K::a1@1GeV"]          = 0.0525;
            p["K::a2@1GeV"]          = 0.106;
            p["K::f3@1GeV"]          = 0.0045;
            p["K::omega3@1GeV"]      = -1.5;
            p["K::lambda3@1GeV"]     = -1.6;
            p["K::delta4@1GeV"]      = 0.18;
            p["K::omega4@1GeV"]      = 0.2;
            p["mass::K_u"]           = 0.49368;
            p["decay-constant::K_u"] = 0.1561;

            /* Diagnostics */
            {
                KaonLCDAs                                           k(p, Options{});
                Diagnostics                                         diagnostics = k.diagnostics();
                static const std::vector<std::pair<double, double>> reference{
                    // Using running alpha_s from eos these values are reproduced by Carolina Bolognani
                    std::make_pair(+1.00000, 1e-5),   // c_rge(mu = 1.0 GeV)
                    std::make_pair(+0.9511728, 1e-5), // c_rge(mu = 2.0 GeV)
                    std::make_pair(+0.931786, 1e-5),  // c_rge(mu = 3.0 GeV)
                    std::make_pair(+0.920251, 1e-5),  // c_rge(mu = 4.0 GeV)
                };

                TEST_CHECK_DIAGNOSTICS(diagnostics, reference);
            }

            /* Twist 2 */
            {
                KaonLCDAs k(p, Options{});

                // coefficients at mu = 1.0 GeV, 2.0 GeV and 3.0 GeV
                TEST_CHECK_NEARLY_EQUAL(k.a1(1.0), -0.0525, eps);
                TEST_CHECK_NEARLY_EQUAL(k.a1(2.0), -0.04394, eps);
                TEST_CHECK_NEARLY_EQUAL(k.a1(3.0), -0.0408377, eps);

                TEST_CHECK_NEARLY_EQUAL(k.a2(1.0), 0.106, eps);
                TEST_CHECK_NEARLY_EQUAL(k.a2(2.0), 0.0802647, eps);
                TEST_CHECK_NEARLY_EQUAL(k.a2(3.0), 0.071588, eps);

                // scale mu = 1.0 GeV
                TEST_CHECK_NEARLY_EQUAL(k.phi(0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(k.phi(0.3, 1.0), 1.29931, eps);
                TEST_CHECK_NEARLY_EQUAL(k.phi(0.5, 1.0), 1.2615, eps);
                TEST_CHECK_NEARLY_EQUAL(k.phi(0.7, 1.0), 1.14055, eps);
                TEST_CHECK_NEARLY_EQUAL(k.phi(1.0, 1.0), 0.0, eps);

                // scale mu = 2.0 GeV
                TEST_CHECK_NEARLY_EQUAL(k.phi(0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(k.phi(0.3, 2.0), 1.2960971, eps);
                TEST_CHECK_NEARLY_EQUAL(k.phi(0.5, 2.0), 1.3194044, eps);
                TEST_CHECK_NEARLY_EQUAL(k.phi(0.7, 2.0), 1.1632228, eps);
                TEST_CHECK_NEARLY_EQUAL(k.phi(1.0, 2.0), 0.0, eps);
            }

            /* Twist 3 */
            {
                const double eps = 1.0e-5;
                KaonLCDAs    k(p, Options{});

                // Using alpha_s, m_s_msbar, m_ud_msbar from eos, with omega3 and lambda3 tested as f3K.omega3(mu), reproduced by Carolina Bolognani
                // coefficients at mu = 1.0 GeV, 2.0 GeV and 3.0 GeV
                TEST_CHECK_NEARLY_EQUAL(k.f3(1.0), 0.00450, eps);
                TEST_CHECK_NEARLY_EQUAL(k.f3(2.0), 0.003483, eps);
                TEST_CHECK_NEARLY_EQUAL(k.f3(3.0), 0.0031375, eps);
                TEST_CHECK_NEARLY_EQUAL(k.mu3(1.0), 1.8931613, eps);
                TEST_CHECK_NEARLY_EQUAL(k.mu3(2.0), 2.45562, eps);
                TEST_CHECK_NEARLY_EQUAL(k.mu3(3.0), 2.7133898, eps);
                TEST_CHECK_NEARLY_EQUAL(k.eta3(1.0), 0.0152273, eps);
                TEST_CHECK_NEARLY_EQUAL(k.eta3(2.0), 0.0090866, eps);
                TEST_CHECK_NEARLY_EQUAL(k.eta3(3.0), 0.0074074, eps);
                TEST_CHECK_NEARLY_EQUAL(k.omega3(1.0), -1.5, eps);
                TEST_CHECK_NEARLY_EQUAL(k.omega3(2.0), -1.0765941, eps);
                TEST_CHECK_NEARLY_EQUAL(k.omega3(3.0), -0.9375603, eps);
                TEST_CHECK_NEARLY_EQUAL(k.lambda3(1.0), 1.6, eps);
                TEST_CHECK_NEARLY_EQUAL(k.lambda3(2.0), 1.2582692, eps);
                TEST_CHECK_NEARLY_EQUAL(k.lambda3(3.0), 1.1259657, eps);

                // phi3p, scale mu = 1.0 GeV
                TEST_CHECK_NEARLY_EQUAL(k.phi3p(0.1, 1.0), 1.042197, eps);
                TEST_CHECK_NEARLY_EQUAL(k.phi3p(0.2, 1.0), 1.0603128, eps);
                TEST_CHECK_NEARLY_EQUAL(k.phi3p(0.3, 1.0), 1.001617, eps);

                // phi3p, scale mu = 2.0 GeV
                TEST_CHECK_NEARLY_EQUAL(k.phi3p(0.1, 2.0), 1.02505906563346, 10.0 * eps);
                TEST_CHECK_NEARLY_EQUAL(k.phi3p(0.2, 2.0), 1.0244506874668, 10.0 * eps);
                TEST_CHECK_NEARLY_EQUAL(k.phi3p(0.3, 2.0), 0.9864369490229, 10.0 * eps);

                // phi3s, scale mu = 1.0 GeV
                TEST_CHECK_NEARLY_EQUAL(k.phi3s(0.1, 1.0), 0.444793, eps);
                TEST_CHECK_NEARLY_EQUAL(k.phi3s(0.2, 1.0), 0.8754404, eps);
                TEST_CHECK_NEARLY_EQUAL(k.phi3s(0.3, 1.0), 1.129987, eps);

                // phi3s, scale mu = 2.0 GeV
                TEST_CHECK_NEARLY_EQUAL(k.phi3s(0.1, 2.0), 0.48817485470923, 10.0 * eps);
                TEST_CHECK_NEARLY_EQUAL(k.phi3s(0.2, 2.0), 0.90492104955636, 10.0 * eps);
                TEST_CHECK_NEARLY_EQUAL(k.phi3s(0.3, 2.0), 1.17374938126405, 10.0 * eps);

                // phi3s first derivative, scale mu = 1.0 GeV
                TEST_CHECK_NEARLY_EQUAL(k.phi3s_d1(0.1, 1.0), 5.05415698117216, 50.0 * eps);
                TEST_CHECK_NEARLY_EQUAL(k.phi3s_d1(0.2, 1.0), 3.43546478643843, 50.0 * eps);
                TEST_CHECK_NEARLY_EQUAL(k.phi3s_d1(0.3, 1.0), 1.71325106403196, 50.0 * eps);

                // phi3s first derivative, scale mu = 2.0 GeV
                TEST_CHECK_NEARLY_EQUAL(k.phi3s_d1(0.1, 2.0), 4.86396743861668, 50.0 * eps);
                TEST_CHECK_NEARLY_EQUAL(k.phi3s_d1(0.2, 2.0), 3.421594, 50.0 * eps);
                TEST_CHECK_NEARLY_EQUAL(k.phi3s_d1(0.3, 2.0), 1.99254814541747, 50.0 * eps);
            }

            /* Twist 4 */
            {
                KaonLCDAs k(p, Options{});

                // coefficients at mu = 1.0 GeV, 2.0 GeV and 3.0 GeV
                TEST_CHECK_NEARLY_EQUAL(k.delta4(1.0), 0.18, eps);
                TEST_CHECK_NEARLY_EQUAL(k.delta4(2.0), 0.1556185, eps);
                TEST_CHECK_NEARLY_EQUAL(k.delta4(3.0), 0.1467824, eps);

                TEST_CHECK_NEARLY_EQUAL(k.kappa4(1.0), -0.0713936, eps);
                TEST_CHECK_NEARLY_EQUAL(k.kappa4(2.0), -0.0835788, eps);
                TEST_CHECK_NEARLY_EQUAL(k.kappa4(3.0), -0.087433, eps);

                TEST_CHECK_NEARLY_EQUAL(k.omega4(1.0), 0.2, eps);
                TEST_CHECK_NEARLY_EQUAL(k.omega4(2.0), 0.1402282, eps);
                TEST_CHECK_NEARLY_EQUAL(k.omega4(3.0), 0.1210013, eps);

                // phi4, scale mu = 1.0 GeV
                TEST_CHECK_NEARLY_EQUAL(k.phi4(0.1, 1.0), 0.3545249, eps);
                TEST_CHECK_NEARLY_EQUAL(k.phi4(0.2, 1.0), 0.7867279, eps);
                TEST_CHECK_NEARLY_EQUAL(k.phi4(0.3, 1.0), 1.115723, eps);

                // phi4, scale mu = 2.0 GeV
                TEST_CHECK_NEARLY_EQUAL(k.phi4(0.1, 2.0), 0.3155536, eps);
                TEST_CHECK_NEARLY_EQUAL(k.phi4(0.2, 2.0), 0.6927382, eps);
                TEST_CHECK_NEARLY_EQUAL(k.phi4(0.3, 2.0), 0.9863838, eps);

                // phi4_d1, scale mu = 1.0 GeV
                TEST_CHECK_NEARLY_EQUAL(k.phi4_d1(0.1, 1.0), 4.3784852, eps);
                TEST_CHECK_NEARLY_EQUAL(k.phi4_d1(0.2, 1.0), 3.983106, eps);
                TEST_CHECK_NEARLY_EQUAL(k.phi4_d1(0.3, 1.0), 2.5008344, eps);

                // phi4_d1, scale mu = 2.0 GeV
                TEST_CHECK_NEARLY_EQUAL(k.phi4_d1(0.1, 2.0), 3.8060217, eps);
                TEST_CHECK_NEARLY_EQUAL(k.phi4_d1(0.2, 2.0), 3.5077793, eps);
                TEST_CHECK_NEARLY_EQUAL(k.phi4_d1(0.3, 2.0), 2.2722513, eps);

                // phi4_d2, scale mu = 1.0 GeV
                TEST_CHECK_NEARLY_EQUAL(k.phi4_d2(0.1, 1.0), 5.8808039, eps);
                TEST_CHECK_NEARLY_EQUAL(k.phi4_d2(0.2, 1.0), -11.2399473, eps);
                TEST_CHECK_NEARLY_EQUAL(k.phi4_d2(0.3, 1.0), -17.0855058, eps);

                // phi4_d2, scale mu = 2.0 GeV
                TEST_CHECK_NEARLY_EQUAL(k.phi4_d2(0.1, 2.0), 4.8725608, eps);
                TEST_CHECK_NEARLY_EQUAL(k.phi4_d2(0.2, 2.0), -9.0305848, eps);
                TEST_CHECK_NEARLY_EQUAL(k.phi4_d2(0.3, 2.0), -14.6602568, eps);

                // psi4, scale mu = 1.0 GeV
                TEST_CHECK_NEARLY_EQUAL(k.psi4(0.1, 1.0), 0.8032157057, eps);
                TEST_CHECK_NEARLY_EQUAL(k.psi4(0.2, 1.0), 0.0727652781, eps);
                TEST_CHECK_NEARLY_EQUAL(k.psi4(0.3, 1.0), -0.3927624849, eps);

                // psi4, scale mu = 2.0 GeV
                TEST_CHECK_NEARLY_EQUAL(k.psi4(0.1, 2.0), 0.682544314913, 5.0 * eps);
                TEST_CHECK_NEARLY_EQUAL(k.psi4(0.2, 2.0), 0.0468748101917, 5.0 * eps);
                TEST_CHECK_NEARLY_EQUAL(k.psi4(0.3, 2.0), -0.34384585374677, 5.0 * eps);

                // psi4_i, scale mu = 1.0 GeV
                TEST_CHECK_NEARLY_EQUAL(k.psi4_i(0.1, 1.0), 0.120411096, eps);
                TEST_CHECK_NEARLY_EQUAL(k.psi4_i(0.2, 1.0), 0.162094602, eps);
                TEST_CHECK_NEARLY_EQUAL(k.psi4_i(0.3, 1.0), 0.143883039, eps);

                // psi4_i, scale mu = 2.0 GeV
                TEST_CHECK_NEARLY_EQUAL(k.psi4_i(0.1, 2.0), 0.10665572380022, 5.0 * eps);
                TEST_CHECK_NEARLY_EQUAL(k.psi4_i(0.2, 2.0), 0.14108842446734, 5.0 * eps);
                TEST_CHECK_NEARLY_EQUAL(k.psi4_i(0.3, 2.0), 0.12424377792813, 5.0 * eps);
            }
        }
} k_lcdas_test;
