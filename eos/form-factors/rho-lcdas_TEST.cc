/* vim: set sw=4 sts=4 et foldmethod=syntax : */

/*
 * Copyright (c) 2023-2026 Stefan Meiser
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

#include <eos/form-factors/rho-lcdas.hh>
#include <eos/models/model.hh>

#include <test/test.hh>

#include <cmath>
#include <limits>
#include <vector>

using namespace test;
using namespace eos;

class RhoLCDAsTest : public TestCase
{
    public:
        RhoLCDAsTest() :
            TestCase("rho_lcdas_test")
        {
        }

        virtual void
        run() const
        {
            static const double eps = 1e-5;

            Parameters p                   = Parameters::Defaults();
            p["QCD::alpha_s(MZ)"]          = 0.1176;
            p["mass::d(2GeV)"]             = 0.0048;
            p["mass::u(2GeV)"]             = 0.0032;
            p["rho::a2para@1GeV"]          = 0.22;
            p["rho::a4para@1GeV"]          = 0.16;
            p["rho::a2perp@1GeV"]          = 0.14;
            p["rho::a4perp@1GeV"]          = 0.25;
            p["rho::fperp@1GeV"]           = 0.16;
            p["rho::zeta3para@1GeV"]       = 0.03;
            p["rho::omega3paratilde@1GeV"] = -0.09;
            p["rho::omega3para@1GeV"]      = 0.15;
            p["rho::omega3perp@1GeV"]      = 0.55;
            p["rho::zeta4para@1GeV"]       = 0.07;
            p["rho::omega4paratilde@1GeV"] = -0.03;
            p["rho::zeta4perp@1GeV"]       = -0.03;
            p["rho::zeta4perptilde@1GeV"]  = -0.08;

            /* Diagnostics */
            {
                RhoLCDAs                                            rho(p, Options{});
                Diagnostics                                         diagnostics = rho.diagnostics();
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
                RhoLCDAs rho(p, Options{});

                // coefficients at mu = 1.0 GeV, 2.0 GeV, 3.0 GeV, 4.0 GeV and 5.0 GeV
                TEST_CHECK_NEARLY_EQUAL(rho.a1para(1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a1para(2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a1para(3.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a1para(4.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a1para(5.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a2para(1.0), 0.22, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a2para(2.0), 0.1665872, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a2para(3.0), 0.1485788, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a2para(4.0), 0.1386444, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a2para(5.0), 0.1321855, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a3para(1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a3para(2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a3para(3.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a3para(4.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a3para(5.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a4para(1.0), 0.16, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a4para(2.0), 0.1067241, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a4para(3.0), 0.0903486, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a4para(4.0), 0.0816887, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a4para(5.0), 0.0762072, eps);

                TEST_CHECK_NEARLY_EQUAL(rho.a1perp(1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a1perp(2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a1perp(3.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a1perp(4.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a1perp(5.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a2perp(1.0), 0.14, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a2perp(2.0), 0.1120736, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a2perp(3.0), 0.1022717, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a2perp(4.0), 0.0967635, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a2perp(5.0), 0.0931402, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a3perp(1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a3perp(2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a3perp(3.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a3perp(4.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a3perp(5.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a4perp(1.0), 0.25, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a4perp(2.0), 0.1774752, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a4perp(3.0), 0.1541438, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a4perp(4.0), 0.1415464, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a4perp(5.0), 0.133467, eps);

                TEST_CHECK_NEARLY_EQUAL(rho.fperp(1.0), 0.16, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.fperp(2.0), 0.1496692, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.fperp(3.0), 0.1456157, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.fperp(4.0), 0.1432172, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.fperp(5.0), 0.1415868, eps);

                // scale mu = 1.0 GeV
                TEST_CHECK_NEARLY_EQUAL(rho.phi2para(0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.phi2para(0.3, 1.0), 0.911333, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.phi2para(0.5, 1.0), 1.455, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.phi2para(0.7, 1.0), 0.911333, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.phi2para(1.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.phi2perp(0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.phi2perp(0.3, 1.0), 0.792225, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.phi2perp(0.5, 1.0), 1.88813, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.phi2perp(0.7, 1.0), 0.792225, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.phi2perp(1.0, 1.0), 0.0, eps);

                // scale mu = 2.0 GeV
                TEST_CHECK_NEARLY_EQUAL(rho.phi2para(0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.phi2para(0.3, 2.0), 1.0199299, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.phi2para(0.5, 2.0), 1.4253405, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.phi2para(0.7, 2.0), 1.0199299, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.phi2para(1.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.phi2perp(0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.phi2perp(0.3, 2.0), 0.9231303, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.phi2perp(0.5, 2.0), 1.7469835, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.phi2perp(0.7, 2.0), 0.9231303, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.phi2perp(1.0, 2.0), 0.0, eps);
            }

            /* Twist 3 */
            {
                RhoLCDAs rho(p, Options{});

                // parameters at mu = 1.0 GeV, 2.0 GeV, 3.0 GeV, 4.0 GeV and 5.0 GeV
                TEST_CHECK_NEARLY_EQUAL(rho.zeta3para(1.0), 0.03, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.zeta3para(2.0), 0.0195487, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.zeta3para(3.0), 0.0163909, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.zeta3para(4.0), 0.014734, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.zeta3para(5.0), 0.0136903, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.omega3paratilde(1.0), -0.09, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.omega3paratilde(2.0), -0.0487943, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.omega3paratilde(3.0), -0.037987, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.omega3paratilde(4.0), -0.0326624, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.omega3paratilde(5.0), -0.0294388, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.omega3para(1.0), 0.15, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.omega3para(2.0), 0.0957054, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.omega3para(3.0), 0.0793837, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.omega3para(4.0), 0.0708565, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.omega3para(5.0), 0.0655035, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.omega3perp(1.0), 0.55, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.omega3perp(2.0), 0.3917507, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.omega3perp(3.0), 0.3407174, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.omega3perp(4.0), 0.3131322, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.omega3perp(5.0), 0.2954277, eps);

                // two particle LCDAs at scale mu = 1.0 GeV
                TEST_CHECK_NEARLY_EQUAL(rho.psi3para(0.1, 1.0), 0.85383, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.psi3para(0.3, 1.0), 1.19343, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.psi3para(0.5, 1.0), 1.10375, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.psi3para(0.7, 1.0), 1.19343, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.psi3para(0.9, 1.0), 0.85383, eps);

                TEST_CHECK_NEARLY_EQUAL(rho.phi3para(0.1, 1.0), 1.30613, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.phi3para(0.3, 1.0), 0.09533, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.phi3para(0.5, 1.0), 1.03125, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.phi3para(0.7, 1.0), 0.09533, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.phi3para(0.9, 1.0), 1.30613, eps);

                TEST_CHECK_NEARLY_EQUAL(rho.psi3perp(0.1, 1.0), 0.80953, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.psi3perp(0.3, 1.0), 1.20283, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.psi3perp(0.5, 1.0), 1.15969, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.psi3perp(0.7, 1.0), 1.20283, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.psi3perp(0.9, 1.0), 0.80953, eps);

                TEST_CHECK_NEARLY_EQUAL(rho.phi3perp(0.1, 1.0), 1.25141, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.phi3perp(0.3, 1.0), 0.64436, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.phi3perp(0.5, 1.0), 0.83297, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.phi3perp(0.7, 1.0), 0.64436, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.phi3perp(0.9, 1.0), 1.25141, eps);

                // two particle LCDAs at scale mu = 2.0 GeV
                TEST_CHECK_NEARLY_EQUAL(rho.psi3para(0.1, 2.0), 0.7672024, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.psi3para(0.3, 2.0), 1.2118055, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.psi3para(0.5, 2.0), 1.2131282, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.psi3para(0.7, 2.0), 1.2118055, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.psi3para(0.9, 2.0), 0.7672024, eps);

                TEST_CHECK_NEARLY_EQUAL(rho.phi3para(0.1, 2.0), 1.4851286, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.phi3para(0.3, 2.0), 0.199486, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.phi3para(0.5, 2.0), 0.7345325, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.phi3para(0.7, 2.0), 0.199486, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.phi3para(0.9, 2.0), 1.4851286, eps);

                TEST_CHECK_NEARLY_EQUAL(rho.psi3perp(0.1, 2.0), 0.717359, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.psi3perp(0.3, 2.0), 1.2223784, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.psi3perp(0.5, 2.0), 1.2760618, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.psi3perp(0.7, 2.0), 1.2223784, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.psi3perp(0.9, 2.0), 0.717359, eps);

                TEST_CHECK_NEARLY_EQUAL(rho.phi3perp(0.1, 2.0), 1.255715, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.phi3perp(0.3, 2.0), 0.7190533, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.phi3perp(0.5, 2.0), 0.7899156, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.phi3perp(0.7, 2.0), 0.7190533, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.phi3perp(0.9, 2.0), 1.255715, eps);

                // three particle LCDA scale mu = 1.0 GeV
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3para(0.1, 0.1, 0.8, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3para(0.1, 0.3, 0.6, 1.0), -0.11664, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3para(0.1, 0.5, 0.4, 1.0), -0.1728, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3para(0.1, 0.7, 0.2, 1.0), -0.09072, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3para(0.1, 0.9, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3para(0.3, 0.1, 0.6, 1.0), 0.11664, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3para(0.3, 0.3, 0.4, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3para(0.3, 0.5, 0.2, 1.0), -0.0648, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3para(0.3, 0.7, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3para(0.5, 0.1, 0.4, 1.0), 0.1728, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3para(0.5, 0.3, 0.2, 1.0), 0.0648, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3para(0.5, 0.5, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3para(0.7, 0.1, 0.2, 1.0), 0.09072, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3para(0.7, 0.3, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3para(0.9, 0.0, 0.1, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3para(0.9, 0.1, 0.0, 1.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(rho.Phi3paratilde(0.1, 0.1, 0.8, 1.0), -0.200448, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3paratilde(0.1, 0.3, 0.6, 1.0), -0.093312, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3paratilde(0.1, 0.5, 0.4, 1.0), 0.11232, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3paratilde(0.1, 0.7, 0.2, 1.0), 0.102816, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3paratilde(0.1, 0.9, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3paratilde(0.3, 0.1, 0.6, 1.0), -0.093312, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3paratilde(0.3, 0.3, 0.4, 1.0), 0.202176, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3paratilde(0.3, 0.5, 0.2, 1.0), 0.22032, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3paratilde(0.3, 0.7, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3paratilde(0.5, 0.1, 0.4, 1.0), 0.11232, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3paratilde(0.5, 0.3, 0.2, 1.0), 0.22032, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3paratilde(0.5, 0.5, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3paratilde(0.7, 0.1, 0.2, 1.0), 0.102816, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3paratilde(0.7, 0.3, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3paratilde(0.9, 0.0, 0.1, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3paratilde(0.9, 0.1, 0.0, 1.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(rho.Phi3perp(0.1, 0.1, 0.8, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3perp(0.1, 0.3, 0.6, 1.0), -0.42768, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3perp(0.1, 0.5, 0.4, 1.0), -0.6336, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3perp(0.1, 0.7, 0.2, 1.0), -0.33264, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3perp(0.1, 0.9, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3perp(0.3, 0.1, 0.6, 1.0), 0.42768, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3perp(0.3, 0.3, 0.4, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3perp(0.3, 0.5, 0.2, 1.0), -0.2376, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3perp(0.3, 0.7, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3perp(0.5, 0.1, 0.4, 1.0), 0.6336, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3perp(0.5, 0.3, 0.2, 1.0), 0.2376, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3perp(0.5, 0.5, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3perp(0.7, 0.1, 0.2, 1.0), 0.33264, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3perp(0.7, 0.3, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3perp(0.9, 0.0, 0.1, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3perp(0.9, 0.1, 0.0, 1.0), 0.0, eps);

                // three particle LCDA scale mu = 2.0 GeV
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3para(0.1, 0.1, 0.8, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3para(0.1, 0.3, 0.6, 2.0), -0.07442054229213, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3para(0.1, 0.5, 0.4, 2.0), -0.1102526552476, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3para(0.1, 0.7, 0.2, 2.0), -0.05788264400499, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3para(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3para(0.3, 0.1, 0.6, 2.0), 0.07442054229213, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3para(0.3, 0.3, 0.4, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3para(0.3, 0.5, 0.2, 2.0), -0.04134474571785, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3para(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3para(0.5, 0.1, 0.4, 2.0), 0.1102526552476, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3para(0.5, 0.3, 0.2, 2.0), 0.04134474571785, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3para(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3para(0.7, 0.1, 0.2, 2.0), 0.05788264400499, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3para(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3para(0.9, 0.0, 0.1, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3para(0.9, 0.1, 0.0, 2.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(rho.Phi3paratilde(0.1, 0.1, 0.8, 2.0), -0.10110849160356, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3paratilde(0.1, 0.3, 0.6, 2.0), -0.03782195968841, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3paratilde(0.1, 0.5, 0.4, 2.0), 0.07035308163273, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3paratilde(0.1, 0.7, 0.2, 2.0), 0.05905285039546, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3paratilde(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3paratilde(0.3, 0.1, 0.6, 2.0), -0.03782195968841, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3paratilde(0.3, 0.3, 0.4, 2.0), 0.12663554693891, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3paratilde(0.3, 0.5, 0.2, 2.0), 0.126541822276, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3paratilde(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3paratilde(0.5, 0.1, 0.4, 2.0), 0.07035308163273, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3paratilde(0.5, 0.3, 0.2, 2.0), 0.126541822276, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3paratilde(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3paratilde(0.7, 0.1, 0.2, 2.0), 0.05905285039546, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3paratilde(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3paratilde(0.9, 0.0, 0.1, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3paratilde(0.9, 0.1, 0.0, 2.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(rho.Phi3perp(0.1, 0.1, 0.8, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3perp(0.1, 0.3, 0.6, 2.0), -0.30462531875387, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3perp(0.1, 0.5, 0.4, 2.0), -0.45129676852425, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3perp(0.1, 0.7, 0.2, 2.0), -0.23693080347523, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3perp(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3perp(0.3, 0.1, 0.6, 2.0), 0.30462531875387, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3perp(0.3, 0.3, 0.4, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3perp(0.3, 0.5, 0.2, 2.0), -0.1692362881966, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3perp(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3perp(0.5, 0.1, 0.4, 2.0), 0.45129676852425, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3perp(0.5, 0.3, 0.2, 2.0), 0.1692362881966, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3perp(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3perp(0.7, 0.1, 0.2, 2.0), 0.23693080347523, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3perp(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3perp(0.9, 0.0, 0.1, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3perp(0.9, 0.1, 0.0, 2.0), 0.0, eps);
            }

            /* Twist 4 */
            {
                RhoLCDAs rho(p, Options{});

                // parameters at mu = 1.0 GeV, 2.0 GeV, 3.0 GeV, 4.0 GeV and 5.0 GeV
                TEST_CHECK_NEARLY_EQUAL(rho.zeta4para(1.0), 0.07, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.zeta4para(2.0), 0.05858657835554, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.zeta4para(3.0), 0.05445025018522, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.zeta4para(4.0), 0.05209126999124, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.zeta4para(5.0), 0.05052486567053, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.omega4paratilde(1.0), -0.03, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.omega4paratilde(2.0), -0.01818508228904, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.omega4paratilde(3.0), -0.0148007144024, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.omega4paratilde(4.0), -0.01306725682947, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.omega4paratilde(5.0), -0.01199199119274, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.zeta4perp(1.0), -0.03, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.zeta4perp(2.0), -0.02397291811693, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.zeta4perp(3.0), -0.02182822769716, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.zeta4perp(4.0), -0.02061731963947, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.zeta4perp(5.0), -0.01981873779236, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.zeta4perptilde(1.0), -0.08, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.zeta4perptilde(2.0), -0.05978525668175, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.zeta4perptilde(3.0), -0.05304665016724, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.zeta4perptilde(4.0), -0.04934796970373, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.zeta4perptilde(5.0), -0.04695083525477, eps);

                // Two-particle LCDAs at mu = 1 GeV
                TEST_CHECK_NEARLY_EQUAL(rho.psi4para(0.1, 1.0), 0.56698, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.psi4para(0.3, 1.0), 1.33566, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.psi4para(0.5, 1.0), 1.42544, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.psi4para(0.7, 1.0), 1.33566, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.psi4para(0.9, 1.0), 0.56698, eps);

                TEST_CHECK_NEARLY_EQUAL(rho.phi4para(0.1, 1.0), 0.39426, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.phi4para(0.3, 1.0), 1.33561, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.phi4para(0.5, 1.0), 1.52617, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.phi4para(0.7, 1.0), 1.33561, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.phi4para(0.9, 1.0), 0.39426, eps);

                // Two-particle LCDAs at mu = 2 GeV
                TEST_CHECK_NEARLY_EQUAL(rho.psi4para(0.1, 2.0), 0.52122680763963, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.psi4para(0.3, 2.0), 1.33665545203022, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.psi4para(0.5, 2.0), 1.48754767510487, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.psi4para(0.7, 2.0), 1.33665545203022, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.psi4para(0.9, 2.0), 0.52122680763963, eps);

                TEST_CHECK_NEARLY_EQUAL(rho.phi4para(0.1, 2.0), 0.332039658855, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.phi4para(0.3, 2.0), 1.27875361049157, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.phi4para(0.5, 2.0), 1.57144990017069, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.phi4para(0.7, 2.0), 1.27875361049157, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.phi4para(0.9, 2.0), 0.332039658855, eps);

                // Three-particle LCDAs at mu = 1 GeV
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4para(0.1, 0.1, 0.8, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4para(0.1, 0.3, 0.6, 1.0), -0.01764, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4para(0.1, 0.5, 0.4, 1.0), -0.03920, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4para(0.1, 0.7, 0.2, 1.0), -0.04116, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4para(0.1, 0.9, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4para(0.3, 0.1, 0.6, 1.0), 0.01764, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4para(0.3, 0.3, 0.4, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4para(0.3, 0.5, 0.2, 1.0), -0.02940, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4para(0.3, 0.7, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4para(0.5, 0.1, 0.4, 1.0), 0.03920, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4para(0.5, 0.3, 0.2, 1.0), 0.02940, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4para(0.5, 0.5, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4para(0.7, 0.1, 0.2, 1.0), 0.04116, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4para(0.7, 0.3, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4para(0.9, 0.0, 0.1, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4para(0.9, 0.1, 0.0, 1.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(rho.Psi4paratilde(0.1, 0.1, 0.8, 1.0), -0.03248, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4paratilde(0.1, 0.3, 0.6, 1.0), -0.02016, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4paratilde(0.1, 0.5, 0.4, 1.0), 0.03640, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4paratilde(0.1, 0.7, 0.2, 1.0), 0.06664, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4paratilde(0.1, 0.9, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4paratilde(0.3, 0.1, 0.6, 1.0), -0.02016, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4paratilde(0.3, 0.3, 0.4, 1.0), 0.06552, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4paratilde(0.3, 0.5, 0.2, 1.0), 0.1428, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4paratilde(0.3, 0.7, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4paratilde(0.5, 0.1, 0.4, 1.0), 0.0364, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4paratilde(0.5, 0.3, 0.2, 1.0), 0.1428, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4paratilde(0.5, 0.5, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4paratilde(0.7, 0.1, 0.2, 1.0), 0.06664, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4paratilde(0.7, 0.3, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4paratilde(0.9, 0.0, 0.1, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4paratilde(0.9, 0.1, 0.0, 1.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(rho.Phi4para(0.1, 0.1, 0.8, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4para(0.1, 0.3, 0.6, 1.0), 0.01512, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4para(0.1, 0.5, 0.4, 1.0), 0.07616, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4para(0.1, 0.7, 0.2, 1.0), 0.05208, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4para(0.1, 0.9, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4para(0.3, 0.1, 0.6, 1.0), -0.01512, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4para(0.3, 0.3, 0.4, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4para(0.3, 0.5, 0.2, 1.0), 0.01736, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4para(0.3, 0.7, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4para(0.5, 0.1, 0.4, 1.0), -0.07616, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4para(0.5, 0.3, 0.2, 1.0), -0.01736, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4para(0.5, 0.5, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4para(0.7, 0.1, 0.2, 1.0), -0.05208, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4para(0.7, 0.3, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4para(0.9, 0.0, 0.1, 1.0), -0.02394, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4para(0.9, 0.1, 0.0, 1.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(rho.Phi4paratilde(0.1, 0.1, 0.8, 1.0), -0.09856, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4paratilde(0.1, 0.3, 0.6, 1.0), 0.03024, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4paratilde(0.1, 0.5, 0.4, 1.0), 0.11424, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4paratilde(0.1, 0.7, 0.2, 1.0), 0.06944, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4paratilde(0.1, 0.9, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4paratilde(0.3, 0.1, 0.6, 1.0), 0.03024, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4paratilde(0.3, 0.3, 0.4, 1.0), 0.11424, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4paratilde(0.3, 0.5, 0.2, 1.0), 0.06944, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4paratilde(0.3, 0.7, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4paratilde(0.5, 0.1, 0.4, 1.0), 0.11424, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4paratilde(0.5, 0.3, 0.2, 1.0), 0.06944, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4paratilde(0.5, 0.5, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4paratilde(0.7, 0.1, 0.2, 1.0), 0.06944, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4paratilde(0.7, 0.3, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4paratilde(0.9, 0.0, 0.1, 1.0), 0.02394, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4paratilde(0.9, 0.1, 0.0, 1.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perp(0.1, 0.1, 0.8, 1.0), 0.12672, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perp(0.1, 0.3, 0.6, 1.0), -0.03888, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perp(0.1, 0.5, 0.4, 1.0), -0.14688, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perp(0.1, 0.7, 0.2, 1.0), -0.08928, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perp(0.1, 0.9, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perp(0.3, 0.1, 0.6, 1.0), -0.03888, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perp(0.3, 0.3, 0.4, 1.0), -0.14688, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perp(0.3, 0.5, 0.2, 1.0), -0.08928, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perp(0.3, 0.7, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perp(0.5, 0.1, 0.4, 1.0), -0.14688, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perp(0.5, 0.3, 0.2, 1.0), -0.08928, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perp(0.5, 0.5, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perp(0.7, 0.1, 0.2, 1.0), -0.08928, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perp(0.7, 0.3, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perp(0.9, 0.0, 0.1, 1.0), -0.03078, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perp(0.9, 0.1, 0.0, 1.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perptilde(0.1, 0.1, 0.8, 1.0), -0.12672, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perptilde(0.1, 0.3, 0.6, 1.0), 0.03888, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perptilde(0.1, 0.5, 0.4, 1.0), 0.14688, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perptilde(0.1, 0.7, 0.2, 1.0), 0.08928, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perptilde(0.1, 0.9, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perptilde(0.3, 0.1, 0.6, 1.0), 0.03888, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perptilde(0.3, 0.3, 0.4, 1.0), 0.14688, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perptilde(0.3, 0.5, 0.2, 1.0), 0.08928, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perptilde(0.3, 0.7, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perptilde(0.5, 0.1, 0.4, 1.0), 0.14688, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perptilde(0.5, 0.3, 0.2, 1.0), 0.08928, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perptilde(0.5, 0.5, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perptilde(0.7, 0.1, 0.2, 1.0), 0.08928, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perptilde(0.7, 0.3, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perptilde(0.9, 0.0, 0.1, 1.0), 0.03078, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perptilde(0.9, 0.1, 0.0, 1.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp1(0.1, 0.1, 0.8, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp1(0.1, 0.3, 0.6, 1.0), 0.02268, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp1(0.1, 0.5, 0.4, 1.0), 0.0504, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp1(0.1, 0.7, 0.2, 1.0), 0.05292, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp1(0.1, 0.9, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp1(0.3, 0.1, 0.6, 1.0), -0.02268, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp1(0.3, 0.3, 0.4, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp1(0.3, 0.5, 0.2, 1.0), 0.0378, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp1(0.3, 0.7, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp1(0.5, 0.1, 0.4, 1.0), -0.0504, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp1(0.5, 0.3, 0.2, 1.0), -0.0378, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp1(0.5, 0.5, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp1(0.7, 0.1, 0.2, 1.0), -0.05292, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp1(0.7, 0.3, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp1(0.9, 0.0, 0.1, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp1(0.9, 0.1, 0.0, 1.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp2(0.1, 0.1, 0.8, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp2(0.1, 0.3, 0.6, 1.0), -0.01944, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp2(0.1, 0.5, 0.4, 1.0), -0.09792, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp2(0.1, 0.7, 0.2, 1.0), -0.06696, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp2(0.1, 0.9, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp2(0.3, 0.1, 0.6, 1.0), 0.01944, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp2(0.3, 0.3, 0.4, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp2(0.3, 0.5, 0.2, 1.0), -0.02232, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp2(0.3, 0.7, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp2(0.5, 0.1, 0.4, 1.0), 0.09792, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp2(0.5, 0.3, 0.2, 1.0), 0.02232, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp2(0.5, 0.5, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp2(0.7, 0.1, 0.2, 1.0), 0.06696, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp2(0.7, 0.3, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp2(0.9, 0.0, 0.1, 1.0), 0.03078, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp2(0.9, 0.1, 0.0, 1.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp3(0.1, 0.1, 0.8, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp3(0.1, 0.3, 0.6, 1.0), -0.02268, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp3(0.1, 0.5, 0.4, 1.0), -0.0504, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp3(0.1, 0.7, 0.2, 1.0), -0.05292, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp3(0.1, 0.9, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp3(0.3, 0.1, 0.6, 1.0), 0.02268, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp3(0.3, 0.3, 0.4, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp3(0.3, 0.5, 0.2, 1.0), -0.0378, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp3(0.3, 0.7, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp3(0.5, 0.1, 0.4, 1.0), 0.0504, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp3(0.5, 0.3, 0.2, 1.0), 0.0378, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp3(0.5, 0.5, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp3(0.7, 0.1, 0.2, 1.0), 0.05292, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp3(0.7, 0.3, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp3(0.9, 0.0, 0.1, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp3(0.9, 0.1, 0.0, 1.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp4(0.1, 0.1, 0.8, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp4(0.1, 0.3, 0.6, 1.0), -0.01944, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp4(0.1, 0.5, 0.4, 1.0), -0.09792, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp4(0.1, 0.7, 0.2, 1.0), -0.06696, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp4(0.1, 0.9, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp4(0.3, 0.1, 0.6, 1.0), 0.01944, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp4(0.3, 0.3, 0.4, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp4(0.3, 0.5, 0.2, 1.0), -0.02232, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp4(0.3, 0.7, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp4(0.5, 0.1, 0.4, 1.0), 0.09792, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp4(0.5, 0.3, 0.2, 1.0), 0.02232, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp4(0.5, 0.5, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp4(0.7, 0.1, 0.2, 1.0), 0.06696, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp4(0.7, 0.3, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp4(0.9, 0.0, 0.1, 1.0), 0.03078, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp4(0.9, 0.1, 0.0, 1.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde1(0.1, 0.1, 0.8, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde1(0.1, 0.3, 0.6, 1.0), 0.02268, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde1(0.1, 0.5, 0.4, 1.0), 0.0504, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde1(0.1, 0.7, 0.2, 1.0), 0.05292, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde1(0.1, 0.9, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde1(0.3, 0.1, 0.6, 1.0), -0.02268, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde1(0.3, 0.3, 0.4, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde1(0.3, 0.5, 0.2, 1.0), 0.0378, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde1(0.3, 0.7, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde1(0.5, 0.1, 0.4, 1.0), -0.0504, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde1(0.5, 0.3, 0.2, 1.0), -0.0378, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde1(0.5, 0.5, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde1(0.7, 0.1, 0.2, 1.0), -0.05292, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde1(0.7, 0.3, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde1(0.9, 0.0, 0.1, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde1(0.9, 0.1, 0.0, 1.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde2(0.1, 0.1, 0.8, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde2(0.1, 0.3, 0.6, 1.0), 0.01944, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde2(0.1, 0.5, 0.4, 1.0), 0.09792, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde2(0.1, 0.7, 0.2, 1.0), 0.06696, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde2(0.1, 0.9, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde2(0.3, 0.1, 0.6, 1.0), -0.01944, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde2(0.3, 0.3, 0.4, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde2(0.3, 0.5, 0.2, 1.0), 0.02232, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde2(0.3, 0.7, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde2(0.5, 0.1, 0.4, 1.0), -0.09792, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde2(0.5, 0.3, 0.2, 1.0), -0.02232, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde2(0.5, 0.5, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde2(0.7, 0.1, 0.2, 1.0), -0.06696, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde2(0.7, 0.3, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde2(0.9, 0.0, 0.1, 1.0), -0.03078, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde2(0.9, 0.1, 0.0, 1.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde3(0.1, 0.1, 0.8, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde3(0.1, 0.3, 0.6, 1.0), -0.02268, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde3(0.1, 0.5, 0.4, 1.0), -0.0504, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde3(0.1, 0.7, 0.2, 1.0), -0.05292, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde3(0.1, 0.9, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde3(0.3, 0.1, 0.6, 1.0), 0.02268, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde3(0.3, 0.3, 0.4, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde3(0.3, 0.5, 0.2, 1.0), -0.0378, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde3(0.3, 0.7, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde3(0.5, 0.1, 0.4, 1.0), 0.0504, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde3(0.5, 0.3, 0.2, 1.0), 0.0378, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde3(0.5, 0.5, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde3(0.7, 0.1, 0.2, 1.0), 0.05292, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde3(0.7, 0.3, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde3(0.9, 0.0, 0.1, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde3(0.9, 0.1, 0.0, 1.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde4(0.1, 0.1, 0.8, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde4(0.1, 0.3, 0.6, 1.0), 0.01944, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde4(0.1, 0.5, 0.4, 1.0), 0.09792, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde4(0.1, 0.7, 0.2, 1.0), 0.06696, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde4(0.1, 0.9, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde4(0.3, 0.1, 0.6, 1.0), -0.01944, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde4(0.3, 0.3, 0.4, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde4(0.3, 0.5, 0.2, 1.0), 0.02232, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde4(0.3, 0.7, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde4(0.5, 0.1, 0.4, 1.0), -0.09792, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde4(0.5, 0.3, 0.2, 1.0), -0.02232, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde4(0.5, 0.5, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde4(0.7, 0.1, 0.2, 1.0), -0.06696, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde4(0.7, 0.3, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde4(0.9, 0.0, 0.1, 1.0), -0.03078, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde4(0.9, 0.1, 0.0, 1.0), 0.0, eps);

                // Three-particle LCDAs at mu = 2 GeV
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4para(0.1, 0.1, 0.8, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4para(0.1, 0.3, 0.6, 2.0), -0.0147638177456, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4para(0.1, 0.5, 0.4, 2.0), -0.0328084838791, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4para(0.1, 0.7, 0.2, 2.0), -0.03444890807306, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4para(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4para(0.3, 0.1, 0.6, 2.0), 0.0147638177456, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4para(0.3, 0.3, 0.4, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4para(0.3, 0.5, 0.2, 2.0), -0.02460636290933, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4para(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4para(0.5, 0.1, 0.4, 2.0), 0.0328084838791, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4para(0.5, 0.3, 0.2, 2.0), 0.02460636290933, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4para(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4para(0.7, 0.1, 0.2, 2.0), 0.03444890807306, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4para(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4para(0.9, 0.0, 0.1, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4para(0.9, 0.1, 0.0, 2.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(rho.Psi4paratilde(0.1, 0.1, 0.8, 2.0), -0.02718417235697, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4paratilde(0.1, 0.3, 0.6, 2.0), -0.0168729345664, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4paratilde(0.1, 0.5, 0.4, 2.0), 0.03046502074488, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4paratilde(0.1, 0.7, 0.2, 2.0), 0.05577442259447, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4paratilde(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4paratilde(0.3, 0.1, 0.6, 2.0), -0.0168729345664, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4paratilde(0.3, 0.3, 0.4, 2.0), 0.05483703734078, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4paratilde(0.3, 0.5, 0.2, 2.0), 0.1195166198453, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4paratilde(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4paratilde(0.5, 0.1, 0.4, 2.0), 0.03046502074488, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4paratilde(0.5, 0.3, 0.2, 2.0), 0.1195166198453, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4paratilde(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4paratilde(0.7, 0.1, 0.2, 2.0), 0.05577442259447, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4paratilde(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4paratilde(0.9, 0.0, 0.1, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4paratilde(0.9, 0.1, 0.0, 2.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(rho.Phi4para(0.1, 0.1, 0.8, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4para(0.1, 0.3, 0.6, 2.0), 0.0126547009248, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4para(0.1, 0.5, 0.4, 2.0), 0.06374219725082, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4para(0.1, 0.7, 0.2, 2.0), 0.04358841429652, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4para(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4para(0.3, 0.1, 0.6, 2.0), -0.0126547009248, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4para(0.3, 0.3, 0.4, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4para(0.3, 0.5, 0.2, 2.0), 0.01452947143217, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4para(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4para(0.5, 0.1, 0.4, 2.0), -0.06374219725082, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4para(0.5, 0.3, 0.2, 2.0), -0.01452947143217, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4para(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4para(0.7, 0.1, 0.2, 2.0), -0.04358841429652, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4para(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4para(0.9, 0.0, 0.1, 2.0), -0.0200366097976, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4para(0.9, 0.1, 0.0, 2.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(rho.Phi4paratilde(0.1, 0.1, 0.8, 2.0), -0.0824899023246, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4paratilde(0.1, 0.3, 0.6, 2.0), 0.0253094018496, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4paratilde(0.1, 0.5, 0.4, 2.0), 0.09561329587623, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4paratilde(0.1, 0.7, 0.2, 2.0), 0.0581178857287, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4paratilde(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4paratilde(0.3, 0.1, 0.6, 2.0), 0.0253094018496, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4paratilde(0.3, 0.3, 0.4, 2.0), 0.09561329587623, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4paratilde(0.3, 0.5, 0.2, 2.0), 0.0581178857287, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4paratilde(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4paratilde(0.5, 0.1, 0.4, 2.0), 0.09561329587623, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4paratilde(0.5, 0.3, 0.2, 2.0), 0.0581178857287, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4paratilde(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4paratilde(0.7, 0.1, 0.2, 2.0), 0.0581178857287, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4paratilde(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4paratilde(0.9, 0.0, 0.1, 2.0), 0.0200366097976, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4paratilde(0.9, 0.1, 0.0, 2.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perp(0.1, 0.1, 0.8, 2.0), 0.10126160612593, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perp(0.1, 0.3, 0.6, 2.0), -0.03106890187955, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perp(0.1, 0.5, 0.4, 2.0), -0.11737140710051, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perp(0.1, 0.7, 0.2, 2.0), -0.071343404316, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perp(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perp(0.3, 0.1, 0.6, 2.0), -0.03106890187955, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perp(0.3, 0.3, 0.4, 2.0), -0.11737140710051, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perp(0.3, 0.5, 0.2, 2.0), -0.071343404316, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perp(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perp(0.5, 0.1, 0.4, 2.0), -0.11737140710051, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perp(0.5, 0.3, 0.2, 2.0), -0.071343404316, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perp(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perp(0.7, 0.1, 0.2, 2.0), -0.071343404316, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perp(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perp(0.9, 0.0, 0.1, 2.0), -0.02459621398798, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perp(0.9, 0.1, 0.0, 2.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perptilde(0.1, 0.1, 0.8, 2.0), -0.10126160612593, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perptilde(0.1, 0.3, 0.6, 2.0), 0.03106890187955, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perptilde(0.1, 0.5, 0.4, 2.0), 0.11737140710051, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perptilde(0.1, 0.7, 0.2, 2.0), 0.071343404316, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perptilde(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perptilde(0.3, 0.1, 0.6, 2.0), 0.03106890187955, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perptilde(0.3, 0.3, 0.4, 2.0), 0.11737140710051, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perptilde(0.3, 0.5, 0.2, 2.0), 0.071343404316, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perptilde(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perptilde(0.5, 0.1, 0.4, 2.0), 0.11737140710051, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perptilde(0.5, 0.3, 0.2, 2.0), 0.071343404316, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perptilde(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perptilde(0.7, 0.1, 0.2, 2.0), 0.071343404316, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perptilde(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perptilde(0.9, 0.0, 0.1, 2.0), 0.02459621398798, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perptilde(0.9, 0.1, 0.0, 2.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp1(0.1, 0.1, 0.8, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp1(0.1, 0.3, 0.6, 2.0), 0.0181235260964, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp1(0.1, 0.5, 0.4, 2.0), 0.04027450243645, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp1(0.1, 0.7, 0.2, 2.0), 0.04228822755827, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp1(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp1(0.3, 0.1, 0.6, 2.0), -0.0181235260964, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp1(0.3, 0.3, 0.4, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp1(0.3, 0.5, 0.2, 2.0), 0.03020587682734, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp1(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp1(0.5, 0.1, 0.4, 2.0), -0.04027450243645, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp1(0.5, 0.3, 0.2, 2.0), -0.03020587682734, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp1(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp1(0.7, 0.1, 0.2, 2.0), -0.04228822755827, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp1(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp1(0.9, 0.0, 0.1, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp1(0.9, 0.1, 0.0, 2.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp2(0.1, 0.1, 0.8, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp2(0.1, 0.3, 0.6, 2.0), -0.01553445093977, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp2(0.1, 0.5, 0.4, 2.0), -0.07824760473368, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp2(0.1, 0.7, 0.2, 2.0), -0.053507553237, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp2(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp2(0.3, 0.1, 0.6, 2.0), 0.01553445093977, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp2(0.3, 0.3, 0.4, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp2(0.3, 0.5, 0.2, 2.0), -0.017835851079, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp2(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp2(0.5, 0.1, 0.4, 2.0), 0.07824760473368, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp2(0.5, 0.3, 0.2, 2.0), 0.017835851079, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp2(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp2(0.7, 0.1, 0.2, 2.0), 0.053507553237, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp2(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp2(0.9, 0.0, 0.1, 2.0), 0.02459621398798, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp2(0.9, 0.1, 0.0, 2.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp3(0.1, 0.1, 0.8, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp3(0.1, 0.3, 0.6, 2.0), -0.0181235260964, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp3(0.1, 0.5, 0.4, 2.0), -0.04027450243645, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp3(0.1, 0.7, 0.2, 2.0), -0.04228822755827, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp3(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp3(0.3, 0.1, 0.6, 2.0), 0.0181235260964, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp3(0.3, 0.3, 0.4, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp3(0.3, 0.5, 0.2, 2.0), -0.03020587682734, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp3(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp3(0.5, 0.1, 0.4, 2.0), 0.04027450243645, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp3(0.5, 0.3, 0.2, 2.0), 0.03020587682734, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp3(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp3(0.7, 0.1, 0.2, 2.0), 0.04228822755827, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp3(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp3(0.9, 0.0, 0.1, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp3(0.9, 0.1, 0.0, 2.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp4(0.1, 0.1, 0.8, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp4(0.1, 0.3, 0.6, 2.0), -0.01553445093977, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp4(0.1, 0.5, 0.4, 2.0), -0.07824760473368, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp4(0.1, 0.7, 0.2, 2.0), -0.053507553237, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp4(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp4(0.3, 0.1, 0.6, 2.0), 0.01553445093977, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp4(0.3, 0.3, 0.4, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp4(0.3, 0.5, 0.2, 2.0), -0.017835851079, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp4(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp4(0.5, 0.1, 0.4, 2.0), 0.07824760473368, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp4(0.5, 0.3, 0.2, 2.0), 0.017835851079, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp4(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp4(0.7, 0.1, 0.2, 2.0), 0.053507553237, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp4(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp4(0.9, 0.0, 0.1, 2.0), 0.02459621398798, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp4(0.9, 0.1, 0.0, 2.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde1(0.1, 0.1, 0.8, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde1(0.1, 0.3, 0.6, 2.0), 0.0181235260964, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde1(0.1, 0.5, 0.4, 2.0), 0.04027450243645, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde1(0.1, 0.7, 0.2, 2.0), 0.04228822755827, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde1(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde1(0.3, 0.1, 0.6, 2.0), -0.0181235260964, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde1(0.3, 0.3, 0.4, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde1(0.3, 0.5, 0.2, 2.0), 0.03020587682734, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde1(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde1(0.5, 0.1, 0.4, 2.0), -0.04027450243645, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde1(0.5, 0.3, 0.2, 2.0), -0.03020587682734, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde1(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde1(0.7, 0.1, 0.2, 2.0), -0.04228822755827, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde1(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde1(0.9, 0.0, 0.1, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde1(0.9, 0.1, 0.0, 2.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde2(0.1, 0.1, 0.8, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde2(0.1, 0.3, 0.6, 2.0), 0.01553445093977, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde2(0.1, 0.5, 0.4, 2.0), 0.07824760473368, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde2(0.1, 0.7, 0.2, 2.0), 0.053507553237, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde2(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde2(0.3, 0.1, 0.6, 2.0), -0.01553445093977, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde2(0.3, 0.3, 0.4, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde2(0.3, 0.5, 0.2, 2.0), 0.017835851079, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde2(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde2(0.5, 0.1, 0.4, 2.0), -0.07824760473368, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde2(0.5, 0.3, 0.2, 2.0), -0.017835851079, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde2(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde2(0.7, 0.1, 0.2, 2.0), -0.053507553237, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde2(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde2(0.9, 0.0, 0.1, 2.0), -0.02459621398798, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde2(0.9, 0.1, 0.0, 2.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde3(0.1, 0.1, 0.8, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde3(0.1, 0.3, 0.6, 2.0), -0.0181235260964, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde3(0.1, 0.5, 0.4, 2.0), -0.04027450243645, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde3(0.1, 0.7, 0.2, 2.0), -0.04228822755827, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde3(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde3(0.3, 0.1, 0.6, 2.0), 0.0181235260964, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde3(0.3, 0.3, 0.4, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde3(0.3, 0.5, 0.2, 2.0), -0.03020587682734, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde3(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde3(0.5, 0.1, 0.4, 2.0), 0.04027450243645, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde3(0.5, 0.3, 0.2, 2.0), 0.03020587682734, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde3(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde3(0.7, 0.1, 0.2, 2.0), 0.04228822755827, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde3(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde3(0.9, 0.0, 0.1, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde3(0.9, 0.1, 0.0, 2.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde4(0.1, 0.1, 0.8, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde4(0.1, 0.3, 0.6, 2.0), 0.01553445093977, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde4(0.1, 0.5, 0.4, 2.0), 0.07824760473368, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde4(0.1, 0.7, 0.2, 2.0), 0.053507553237, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde4(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde4(0.3, 0.1, 0.6, 2.0), -0.01553445093977, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde4(0.3, 0.3, 0.4, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde4(0.3, 0.5, 0.2, 2.0), 0.017835851079, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde4(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde4(0.5, 0.1, 0.4, 2.0), -0.07824760473368, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde4(0.5, 0.3, 0.2, 2.0), -0.017835851079, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde4(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde4(0.7, 0.1, 0.2, 2.0), -0.053507553237, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde4(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde4(0.9, 0.0, 0.1, 2.0), -0.02459621398798, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde4(0.9, 0.1, 0.0, 2.0), 0.0, eps);
            }
        }
} rho_lcdas_test;
