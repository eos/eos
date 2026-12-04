/* vim: set sw=4 sts=4 et foldmethod=syntax : */

/*
 * Copyright (c) 2014-2026 Danny van Dyk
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

#include <eos/form-factors/pi-lcdas.hh>
#include <eos/models/model.hh>

#include <test/test.hh>

#include <cmath>
#include <limits>
#include <vector>

using namespace test;
using namespace eos;

class PionLCDAsTest : public TestCase
{
    public:
        PionLCDAsTest() :
            TestCase("pi_lcdas_test")
        {
        }

        virtual void
        run() const
        {
            static const double eps = 1e-5;

            Parameters p            = Parameters::Defaults();
            p["QCD::alpha_s(MZ)"]   = 0.1176;
            p["mass::d(2GeV)"]      = 0.0048;
            p["mass::u(2GeV)"]      = 0.0032;
            p["pi::a2@1GeV"]        = 0.17;
            p["pi::a4@1GeV"]        = 0.06;
            p["pi::f3@1GeV"]        = 0.0045;
            p["pi::omega3@1GeV"]    = -1.5;
            p["pi::delta4@1GeV"]    = 0.18;
            p["pi::omega4@1GeV"]    = 0.2;
            p["decay-constant::pi"] = 0.1302;
            p["mass::pi^+"]         = 0.13957;
            p["decay-constant::pi"] = 0.1304;

            /* Diagnostics */
            {
                PionLCDAs                                           pi(p, Options{});
                Diagnostics                                         diagnostics = pi.diagnostics();
                static const std::vector<std::pair<double, double>> reference{
                    std::make_pair(+1.00000, 1e-5),   // c_rge(mu = 1.0 GeV)
                    std::make_pair(+0.9511728, 1e-5), // c_rge(mu = 2.0 GeV)
                    std::make_pair(+0.931786, 1e-5),  // c_rge(mu = 3.0 GeV)
                    std::make_pair(+0.920251, 1e-5),  // c_rge(mu = 4.0 GeV)
                    std::make_pair(+0.9123826, 1e-5), // c_rge(mu = 5.0 GeV)
                };

                TEST_CHECK_DIAGNOSTICS(diagnostics, reference);
            }

            /* Twist 2 */
            {
                PionLCDAs pi(p, Options{});

                // coefficients at mu = 1.0 GeV, 2.0 GeV and 3.0 GeV
                TEST_CHECK_NEARLY_EQUAL(pi.a1(1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(pi.a1(2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(pi.a1(3.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(pi.a2(1.0), 0.17, eps);
                TEST_CHECK_NEARLY_EQUAL(pi.a2(2.0), 0.1287265, eps);
                TEST_CHECK_NEARLY_EQUAL(pi.a2(3.0), 0.1148109, eps);
                TEST_CHECK_NEARLY_EQUAL(pi.a3(1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(pi.a3(2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(pi.a3(3.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(pi.a4(1.0), 0.06, eps);
                TEST_CHECK_NEARLY_EQUAL(pi.a4(2.0), 0.0400216, eps);
                TEST_CHECK_NEARLY_EQUAL(pi.a4(3.0), 0.0338807, eps);

                // scale mu = 1.0 GeV
                TEST_CHECK_NEARLY_EQUAL(pi.phi(0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(pi.phi(0.3, 1.0), 1.09617, eps);
                TEST_CHECK_NEARLY_EQUAL(pi.phi(0.5, 1.0), 1.28625, eps);
                TEST_CHECK_NEARLY_EQUAL(pi.phi(0.7, 1.0), 1.09617, eps);
                TEST_CHECK_NEARLY_EQUAL(pi.phi(1.0, 1.0), 0.0, eps);

                // scale mu = 2.0 GeV
                TEST_CHECK_NEARLY_EQUAL(pi.phi(0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(pi.phi(0.3, 2.0), 1.1449288, eps);
                TEST_CHECK_NEARLY_EQUAL(pi.phi(0.5, 2.0), 1.322926, eps);
                TEST_CHECK_NEARLY_EQUAL(pi.phi(0.7, 2.0), 1.1449288, eps);
                TEST_CHECK_NEARLY_EQUAL(pi.phi(1.0, 2.0), 0.0, eps);
            }

            /* Twist 3 */
            {
                PionLCDAs pi(p, Options{});

                // coefficients at mu = 1.0 GeV, 2.0 GeV and 3.0 GeV
                TEST_CHECK_NEARLY_EQUAL(pi.f3(1.0), 0.0045, eps);
                TEST_CHECK_NEARLY_EQUAL(pi.f3(2.0), 0.003314006083, eps);
                TEST_CHECK_NEARLY_EQUAL(pi.f3(3.0), 0.002922133482, eps);
                TEST_CHECK_NEARLY_EQUAL(pi.mu3(1.0), 1.877246184, eps);
                TEST_CHECK_NEARLY_EQUAL(pi.mu3(2.0), 2.434973113, eps);
                TEST_CHECK_NEARLY_EQUAL(pi.mu3(3.0), 2.69057939, eps);
                TEST_CHECK_NEARLY_EQUAL(pi.eta3(1.0), 0.01838288593, eps);
                TEST_CHECK_NEARLY_EQUAL(pi.eta3(2.0), 0.0104371407, eps);
                TEST_CHECK_NEARLY_EQUAL(pi.eta3(3.0), 0.008328689047, eps);
                TEST_CHECK_NEARLY_EQUAL(pi.omega3(1.0), -1.5, eps);
                TEST_CHECK_NEARLY_EQUAL(pi.omega3(2.0), -1.142156929, eps);
                TEST_CHECK_NEARLY_EQUAL(pi.omega3(3.0), -1.021021062, eps);

                // phi3p, scale mu = 1.0 GeV
                TEST_CHECK_NEARLY_EQUAL(pi.phi3p(0.1, 1.0), 1.23440937, eps);
                TEST_CHECK_NEARLY_EQUAL(pi.phi3p(0.2, 1.0), 0.9883084845, eps);
                TEST_CHECK_NEARLY_EQUAL(pi.phi3p(0.3, 1.0), 0.8472657923, eps);

                // phi3p, scale mu = 2.0 GeV
                TEST_CHECK_NEARLY_EQUAL(pi.phi3p(0.1, 2.0), 1.135699866, eps);
                TEST_CHECK_NEARLY_EQUAL(pi.phi3p(0.2, 2.0), 0.9979334453, eps);
                TEST_CHECK_NEARLY_EQUAL(pi.phi3p(0.3, 2.0), 0.9145491332, eps);

                // phi3s, scale mu = 1.0 GeV
                TEST_CHECK_NEARLY_EQUAL(pi.phi3s(0.1, 1.0), 0.7283602407, eps);
                TEST_CHECK_NEARLY_EQUAL(pi.phi3s(0.2, 1.0), 1.081768236, eps);
                TEST_CHECK_NEARLY_EQUAL(pi.phi3s(0.3, 1.0), 1.220044797, eps);

                // phi3s, scale mu = 2.0 GeV
                TEST_CHECK_NEARLY_EQUAL(pi.phi3s(0.1, 2.0), 0.6436164037, eps);
                TEST_CHECK_NEARLY_EQUAL(pi.phi3s(0.2, 2.0), 1.026984342, eps);
                TEST_CHECK_NEARLY_EQUAL(pi.phi3s(0.3, 2.0), 1.238020763, eps);

                // phi3s first derivative, scale mu = 1.0 GeV
                TEST_CHECK_NEARLY_EQUAL(pi.phi3s_d1(0.1, 1.0), 5.104420591, eps);
                TEST_CHECK_NEARLY_EQUAL(pi.phi3s_d1(0.2, 1.0), 2.230107341, eps);
                TEST_CHECK_NEARLY_EQUAL(pi.phi3s_d1(0.3, 1.0), 0.7256867495, eps);

                // phi3s first derivative, scale mu = 2.0 GeV
                TEST_CHECK_NEARLY_EQUAL(pi.phi3s_d1(0.1, 2.0), 4.967460854, eps);
                TEST_CHECK_NEARLY_EQUAL(pi.phi3s_d1(0.2, 2.0), 2.846426155, eps);
                TEST_CHECK_NEARLY_EQUAL(pi.phi3s_d1(0.3, 2.0), 1.4789653, eps);
            }

            /* Twist 4 */
            {
                PionLCDAs pi(p, Options{});

                // psi4, scale mu = 1.0 GeV
                TEST_CHECK_NEARLY_EQUAL(pi.psi4(0.1, 1.0), 0.55200, eps);
                TEST_CHECK_NEARLY_EQUAL(pi.psi4(0.2, 1.0), 0.04800, eps);
                TEST_CHECK_NEARLY_EQUAL(pi.psi4(0.3, 1.0), -0.31200, eps);

                // psi4, scale mu = 2.0 GeV
                TEST_CHECK_NEARLY_EQUAL(pi.psi4(0.1, 2.0), 0.461997018, eps);
                TEST_CHECK_NEARLY_EQUAL(pi.psi4(0.2, 2.0), 0.04017365373, eps);
                TEST_CHECK_NEARLY_EQUAL(pi.psi4(0.3, 2.0), -0.2611287492, eps);

                // phi4, scale mu = 1.0 GeV
                TEST_CHECK_NEARLY_EQUAL(pi.phi4(0.1, 1.0), 0.1251436378, eps);
                TEST_CHECK_NEARLY_EQUAL(pi.phi4(0.2, 1.0), 0.3419189663, eps);
                TEST_CHECK_NEARLY_EQUAL(pi.phi4(0.3, 1.0), 0.5319181541, eps);

                // phi4, scale mu = 2.0 GeV
                TEST_CHECK_NEARLY_EQUAL(pi.phi4(0.1, 2.0), 0.0982902273, eps);
                TEST_CHECK_NEARLY_EQUAL(pi.phi4(0.2, 2.0), 0.2781569592, eps);
                TEST_CHECK_NEARLY_EQUAL(pi.phi4(0.3, 2.0), 0.4445621943, eps);

                // phi4_d1, scale mu = 1.0 GeV
                TEST_CHECK_NEARLY_EQUAL(pi.phi4_d1(0.1, 1.0), 2.009344535, eps);
                TEST_CHECK_NEARLY_EQUAL(pi.phi4_d1(0.2, 1.0), 2.145732807, eps);
                TEST_CHECK_NEARLY_EQUAL(pi.phi4_d1(0.3, 1.0), 1.591165695, eps);

                // phi4_d1, scale mu = 2.0 GeV
                TEST_CHECK_NEARLY_EQUAL(pi.phi4_d1(0.1, 2.0), 1.61679398, eps);
                TEST_CHECK_NEARLY_EQUAL(pi.phi4_d1(0.2, 2.0), 1.832398648, eps);
                TEST_CHECK_NEARLY_EQUAL(pi.phi4_d1(0.3, 2.0), 1.429771897, eps);

                // phi4_d2, scale mu = 1.0 GeV
                TEST_CHECK_NEARLY_EQUAL(pi.phi4_d2(0.1, 1.0), 7.725680617, eps);
                TEST_CHECK_NEARLY_EQUAL(pi.phi4_d2(0.2, 1.0), -3.251003946, eps);
                TEST_CHECK_NEARLY_EQUAL(pi.phi4_d2(0.3, 1.0), -7.102416399, eps);

                // phi4_d2, scale mu = 2.0 GeV
                TEST_CHECK_NEARLY_EQUAL(pi.phi4_d2(0.1, 2.0), 7.230901334, eps);
                TEST_CHECK_NEARLY_EQUAL(pi.phi4_d2(0.2, 2.0), -1.749108702, eps);
                TEST_CHECK_NEARLY_EQUAL(pi.phi4_d2(0.3, 2.0), -5.745345424, eps);
            }
        }
} pi_lcdas_test;
