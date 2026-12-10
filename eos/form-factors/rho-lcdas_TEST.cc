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
                    std::make_pair(+0.9510789, 1e-5), // c_rge(mu = 2.0 GeV)
                    std::make_pair(+0.93167, 1e-5),   // c_rge(mu = 3.0 GeV)
                    std::make_pair(+0.9201247, 1e-5), // c_rge(mu = 4.0 GeV)
                    std::make_pair(+0.9121646, 1e-5), // c_rge(mu = 5.0 GeV)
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
                TEST_CHECK_NEARLY_EQUAL(rho.a2para(2.0), 0.1664959, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a2para(3.0), 0.1484761, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a2para(4.0), 0.1385386, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a2para(5.0), 0.1320101, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a3para(1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a3para(2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a3para(3.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a3para(4.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a3para(5.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a4para(1.0), 0.16, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a4para(2.0), 0.106639, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a4para(3.0), 0.0902578, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a4para(4.0), 0.0815981, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a4para(5.0), 0.07606, eps);

                TEST_CHECK_NEARLY_EQUAL(rho.a1perp(1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a1perp(2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a1perp(3.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a1perp(4.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a1perp(5.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a2perp(1.0), 0.14, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a2perp(2.0), 0.1120244, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a2perp(3.0), 0.1022151, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a2perp(4.0), 0.0967045, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a2perp(5.0), 0.0930413, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a3perp(1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a3perp(2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a3perp(3.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a3perp(4.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a3perp(5.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a4perp(1.0), 0.25, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a4perp(2.0), 0.1773554, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a4perp(3.0), 0.1540126, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a4perp(4.0), 0.1414134, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.a4perp(5.0), 0.1332488, eps);

                TEST_CHECK_NEARLY_EQUAL(rho.fperp(1.0), 0.16, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.fperp(2.0), 0.1496495, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.fperp(3.0), 0.1455915, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.fperp(4.0), 0.1431909, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.fperp(5.0), 0.1415416, eps);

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
                TEST_CHECK_NEARLY_EQUAL(rho.phi2para(0.3, 2.0), 1.0201056, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.phi2para(0.5, 2.0), 1.4253065, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.phi2para(0.7, 2.0), 1.0201056, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.phi2para(1.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.phi2perp(0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.phi2perp(0.3, 2.0), 0.9233476, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.phi2perp(0.5, 2.0), 1.7467572, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.phi2perp(0.7, 2.0), 0.9233476, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.phi2perp(1.0, 2.0), 0.0, eps);
            }

            /* Twist 3 */
            {
                RhoLCDAs rho(p, Options{});

                // parameters at mu = 1.0 GeV, 2.0 GeV, 3.0 GeV, 4.0 GeV and 5.0 GeV
                TEST_CHECK_NEARLY_EQUAL(rho.zeta3para(1.0), 0.03, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.zeta3para(2.0), 0.0195322, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.zeta3para(3.0), 0.0163735, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.zeta3para(4.0), 0.0147167, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.zeta3para(5.0), 0.0136623, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.omega3paratilde(1.0), -0.09, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.omega3paratilde(2.0), -0.0487357, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.omega3paratilde(3.0), -0.0379297, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.omega3paratilde(4.0), -0.0326082, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.omega3paratilde(5.0), -0.0293539, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.omega3para(1.0), 0.15, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.omega3para(2.0), 0.09562, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.omega3para(3.0), 0.0792938, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.omega3para(4.0), 0.0707677, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.omega3para(5.0), 0.0653603, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.omega3perp(1.0), 0.55, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.omega3perp(2.0), 0.3914889, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.omega3perp(3.0), 0.3404303, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.omega3perp(4.0), 0.3128409, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.omega3perp(5.0), 0.2949495, eps);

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
                TEST_CHECK_NEARLY_EQUAL(rho.psi3para(0.1, 2.0), 0.7670583, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.psi3para(0.3, 2.0), 1.2118361, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.psi3para(0.5, 2.0), 1.2133103, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.psi3para(0.7, 2.0), 1.2118361, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.psi3para(0.9, 2.0), 0.7670583, eps);

                TEST_CHECK_NEARLY_EQUAL(rho.phi3para(0.1, 2.0), 1.4854241, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.phi3para(0.3, 2.0), 0.1996599, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.phi3para(0.5, 2.0), 0.7340417, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.phi3para(0.7, 2.0), 0.1996599, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.phi3para(0.9, 2.0), 1.4854241, eps);

                TEST_CHECK_NEARLY_EQUAL(rho.psi3perp(0.1, 2.0), 0.7172141, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.psi3perp(0.3, 2.0), 1.2224091, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.psi3perp(0.5, 2.0), 1.2762448, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.psi3perp(0.7, 2.0), 1.2224091, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.psi3perp(0.9, 2.0), 0.7172141, eps);

                TEST_CHECK_NEARLY_EQUAL(rho.phi3perp(0.1, 2.0), 1.255715, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.phi3perp(0.3, 2.0), 0.7191718, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.phi3perp(0.5, 2.0), 0.7898538, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.phi3perp(0.7, 2.0), 0.7191718, eps);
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
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3para(0.1, 0.3, 0.6, 2.0), -0.07435412943508, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3para(0.1, 0.5, 0.4, 2.0), -0.11015426582974, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3para(0.1, 0.7, 0.2, 2.0), -0.05783098956062, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3para(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3para(0.3, 0.1, 0.6, 2.0), 0.07435412943508, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3para(0.3, 0.3, 0.4, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3para(0.3, 0.5, 0.2, 2.0), -0.04130784968615, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3para(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3para(0.5, 0.1, 0.4, 2.0), 0.11015426582974, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3para(0.5, 0.3, 0.2, 2.0), 0.04130784968615, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3para(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3para(0.7, 0.1, 0.2, 2.0), 0.05783098956062, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3para(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3para(0.9, 0.0, 0.1, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3para(0.9, 0.1, 0.0, 2.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(rho.Phi3paratilde(0.1, 0.1, 0.8, 2.0), -0.10097103090975, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3paratilde(0.1, 0.3, 0.6, 2.0), -0.03774941773707, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3paratilde(0.1, 0.5, 0.4, 2.0), 0.07028872532301, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3paratilde(0.1, 0.7, 0.2, 2.0), 0.05898899380609, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3paratilde(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3paratilde(0.3, 0.1, 0.6, 2.0), -0.03774941773707, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3paratilde(0.3, 0.3, 0.4, 2.0), 0.12651970558142, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3paratilde(0.3, 0.5, 0.2, 2.0), 0.12640498672733, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3paratilde(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3paratilde(0.5, 0.1, 0.4, 2.0), 0.07028872532301, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3paratilde(0.5, 0.3, 0.2, 2.0), 0.12640498672733, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3paratilde(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3paratilde(0.7, 0.1, 0.2, 2.0), 0.05898899380609, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3paratilde(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3paratilde(0.9, 0.0, 0.1, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3paratilde(0.9, 0.1, 0.0, 2.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(rho.Phi3perp(0.1, 0.1, 0.8, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3perp(0.1, 0.3, 0.6, 2.0), -0.30442175552598, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3perp(0.1, 0.5, 0.4, 2.0), -0.45099519337182, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3perp(0.1, 0.7, 0.2, 2.0), -0.23677247652021, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3perp(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3perp(0.3, 0.1, 0.6, 2.0), 0.30442175552598, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3perp(0.3, 0.3, 0.4, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3perp(0.3, 0.5, 0.2, 2.0), -0.16912319751443, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3perp(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3perp(0.5, 0.1, 0.4, 2.0), 0.45099519337182, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3perp(0.5, 0.3, 0.2, 2.0), 0.16912319751443, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3perp(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3perp(0.7, 0.1, 0.2, 2.0), 0.23677247652021, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3perp(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3perp(0.9, 0.0, 0.1, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi3perp(0.9, 0.1, 0.0, 2.0), 0.0, eps);
            }

            /* Twist 4 */
            {
                RhoLCDAs rho(p, Options{});

                // parameters at mu = 1.0 GeV, 2.0 GeV, 3.0 GeV, 4.0 GeV and 5.0 GeV
                TEST_CHECK_NEARLY_EQUAL(rho.zeta4para(1.0), 0.07, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.zeta4para(2.0), 0.05856603740142, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.zeta4para(3.0), 0.05442617337302, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.zeta4para(4.0), 0.05206584572966, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.zeta4para(5.0), 0.05048194667776, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.omega4paratilde(1.0), -0.03, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.omega4paratilde(2.0), -0.01816715592224, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.omega4paratilde(3.0), -0.01478231514613, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.omega4paratilde(4.0), -0.01304932732658, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.omega4paratilde(5.0), -0.01196336300853, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.zeta4perp(1.0), -0.03, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.zeta4perp(2.0), -0.0239622061629, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.zeta4perp(3.0), -0.02181582112733, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.zeta4perp(4.0), -0.02060432181039, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.zeta4perp(5.0), -0.01979692186362, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.zeta4perptilde(1.0), -0.08, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.zeta4perptilde(2.0), -0.05975100563018, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.zeta4perptilde(3.0), -0.05300836580018, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.zeta4perptilde(4.0), -0.0493086850953, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.zeta4perptilde(5.0), -0.04688582093639, eps);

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
                TEST_CHECK_NEARLY_EQUAL(rho.psi4para(0.1, 2.0), 0.52116044795816, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.psi4para(0.3, 2.0), 1.33665545203022, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.psi4para(0.5, 2.0), 1.4876408180509, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.psi4para(0.7, 2.0), 1.33665545203022, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.psi4para(0.9, 2.0), 0.52116044795816, eps);

                TEST_CHECK_NEARLY_EQUAL(rho.phi4para(0.1, 2.0), 0.33194090661922, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.phi4para(0.3, 2.0), 1.2786561076103, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.phi4para(0.5, 2.0), 1.57150879161987, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.phi4para(0.7, 2.0), 1.2786561076103, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.phi4para(0.9, 2.0), 0.33194090661922, eps);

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
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4para(0.1, 0.5, 0.4, 2.0), -0.0327969809448, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4para(0.1, 0.7, 0.2, 2.0), -0.03443682999204, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4para(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4para(0.3, 0.1, 0.6, 2.0), 0.0147638177456, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4para(0.3, 0.3, 0.4, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4para(0.3, 0.5, 0.2, 2.0), -0.02460636290933, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4para(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4para(0.5, 0.1, 0.4, 2.0), 0.0327969809448, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4para(0.5, 0.3, 0.2, 2.0), 0.02460636290933, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4para(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4para(0.7, 0.1, 0.2, 2.0), 0.03443682999204, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4para(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4para(0.9, 0.0, 0.1, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4para(0.9, 0.1, 0.0, 2.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(rho.Psi4paratilde(0.1, 0.1, 0.8, 2.0), -0.02718417235697, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4paratilde(0.1, 0.3, 0.6, 2.0), -0.0168729345664, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4paratilde(0.1, 0.5, 0.4, 2.0), 0.03045433944874, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4paratilde(0.1, 0.7, 0.2, 2.0), 0.05575486760615, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4paratilde(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4paratilde(0.3, 0.1, 0.6, 2.0), -0.0168729345664, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4paratilde(0.3, 0.3, 0.4, 2.0), 0.05481781100773, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4paratilde(0.3, 0.5, 0.2, 2.0), 0.1194747162989, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4paratilde(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4paratilde(0.5, 0.1, 0.4, 2.0), 0.03045433944874, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4paratilde(0.5, 0.3, 0.2, 2.0), 0.1194747162989, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4paratilde(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4paratilde(0.7, 0.1, 0.2, 2.0), 0.05575486760615, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4paratilde(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4paratilde(0.9, 0.0, 0.1, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4paratilde(0.9, 0.1, 0.0, 2.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(rho.Phi4para(0.1, 0.1, 0.8, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4para(0.1, 0.3, 0.6, 2.0), 0.0126547009248, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4para(0.1, 0.5, 0.4, 2.0), 0.06371984869275, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4para(0.1, 0.7, 0.2, 2.0), 0.04357313182666, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4para(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4para(0.3, 0.1, 0.6, 2.0), -0.0126547009248, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4para(0.3, 0.3, 0.4, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4para(0.3, 0.5, 0.2, 2.0), 0.01452947143217, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4para(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4para(0.5, 0.1, 0.4, 2.0), -0.06371984869275, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4para(0.5, 0.3, 0.2, 2.0), -0.01452947143217, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4para(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4para(0.7, 0.1, 0.2, 2.0), -0.04357313182666, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4para(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4para(0.9, 0.0, 0.1, 2.0), -0.0200366097976, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4para(0.9, 0.1, 0.0, 2.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(rho.Phi4paratilde(0.1, 0.1, 0.8, 2.0), -0.0824609806612, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4paratilde(0.1, 0.3, 0.6, 2.0), 0.0253094018496, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4paratilde(0.1, 0.5, 0.4, 2.0), 0.09557977303912, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4paratilde(0.1, 0.7, 0.2, 2.0), 0.0580975091022, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4paratilde(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4paratilde(0.3, 0.1, 0.6, 2.0), 0.0253094018496, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4paratilde(0.3, 0.3, 0.4, 2.0), 0.09557977303912, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4paratilde(0.3, 0.5, 0.2, 2.0), 0.0580975091022, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4paratilde(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4paratilde(0.5, 0.1, 0.4, 2.0), 0.09557977303912, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4paratilde(0.5, 0.3, 0.2, 2.0), 0.0580975091022, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4paratilde(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4paratilde(0.7, 0.1, 0.2, 2.0), 0.0580975091022, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4paratilde(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4paratilde(0.9, 0.0, 0.1, 2.0), 0.0200366097976, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4paratilde(0.9, 0.1, 0.0, 2.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perp(0.1, 0.1, 0.8, 2.0), 0.10121635883211, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perp(0.1, 0.3, 0.6, 2.0), -0.03105501918712, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perp(0.1, 0.5, 0.4, 2.0), -0.11731896137358, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perp(0.1, 0.7, 0.2, 2.0), -0.0713115255408, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perp(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perp(0.3, 0.1, 0.6, 2.0), -0.03105501918712, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perp(0.3, 0.3, 0.4, 2.0), -0.11731896137358, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perp(0.3, 0.5, 0.2, 2.0), -0.0713115255408, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perp(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perp(0.5, 0.1, 0.4, 2.0), -0.11731896137358, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perp(0.5, 0.3, 0.2, 2.0), -0.0713115255408, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perp(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perp(0.7, 0.1, 0.2, 2.0), -0.0713115255408, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perp(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perp(0.9, 0.0, 0.1, 2.0), -0.02458522352314, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perp(0.9, 0.1, 0.0, 2.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perptilde(0.1, 0.1, 0.8, 2.0), -0.10121635883211, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perptilde(0.1, 0.3, 0.6, 2.0), 0.03105501918712, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perptilde(0.1, 0.5, 0.4, 2.0), 0.11731896137358, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perptilde(0.1, 0.7, 0.2, 2.0), 0.0713115255408, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perptilde(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perptilde(0.3, 0.1, 0.6, 2.0), 0.03105501918712, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perptilde(0.3, 0.3, 0.4, 2.0), 0.11731896137358, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perptilde(0.3, 0.5, 0.2, 2.0), 0.0713115255408, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perptilde(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perptilde(0.5, 0.1, 0.4, 2.0), 0.11731896137358, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perptilde(0.5, 0.3, 0.2, 2.0), 0.0713115255408, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perptilde(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perptilde(0.7, 0.1, 0.2, 2.0), 0.0713115255408, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perptilde(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perptilde(0.9, 0.0, 0.1, 2.0), 0.02458522352314, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Psi4perptilde(0.9, 0.1, 0.0, 2.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp1(0.1, 0.1, 0.8, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp1(0.1, 0.3, 0.6, 2.0), 0.0181235260964, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp1(0.1, 0.5, 0.4, 2.0), 0.04025650635368, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp1(0.1, 0.7, 0.2, 2.0), 0.04226933167136, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp1(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp1(0.3, 0.1, 0.6, 2.0), -0.0181235260964, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp1(0.3, 0.3, 0.4, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp1(0.3, 0.5, 0.2, 2.0), 0.03019237976526, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp1(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp1(0.5, 0.1, 0.4, 2.0), -0.04025650635368, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp1(0.5, 0.3, 0.2, 2.0), -0.03019237976526, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp1(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp1(0.7, 0.1, 0.2, 2.0), -0.04226933167136, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp1(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp1(0.9, 0.0, 0.1, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp1(0.9, 0.1, 0.0, 2.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp2(0.1, 0.1, 0.8, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp2(0.1, 0.3, 0.6, 2.0), -0.01553445093977, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp2(0.1, 0.5, 0.4, 2.0), -0.07821264091572, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp2(0.1, 0.7, 0.2, 2.0), -0.0534836441556, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp2(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp2(0.3, 0.1, 0.6, 2.0), 0.01553445093977, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp2(0.3, 0.3, 0.4, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp2(0.3, 0.5, 0.2, 2.0), -0.017835851079, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp2(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp2(0.5, 0.1, 0.4, 2.0), 0.07821264091572, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp2(0.5, 0.3, 0.2, 2.0), 0.017835851079, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp2(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp2(0.7, 0.1, 0.2, 2.0), 0.0534836441556, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp2(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp2(0.9, 0.0, 0.1, 2.0), 0.02458522352314, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp2(0.9, 0.1, 0.0, 2.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp3(0.1, 0.1, 0.8, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp3(0.1, 0.3, 0.6, 2.0), -0.0181235260964, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp3(0.1, 0.5, 0.4, 2.0), -0.04025650635368, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp3(0.1, 0.7, 0.2, 2.0), -0.04226933167136, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp3(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp3(0.3, 0.1, 0.6, 2.0), 0.0181235260964, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp3(0.3, 0.3, 0.4, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp3(0.3, 0.5, 0.2, 2.0), -0.03019237976526, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp3(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp3(0.5, 0.1, 0.4, 2.0), 0.04025650635368, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp3(0.5, 0.3, 0.2, 2.0), 0.03019237976526, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp3(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp3(0.7, 0.1, 0.2, 2.0), 0.04226933167136, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp3(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp3(0.9, 0.0, 0.1, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp3(0.9, 0.1, 0.0, 2.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp4(0.1, 0.1, 0.8, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp4(0.1, 0.3, 0.6, 2.0), -0.01553445093977, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp4(0.1, 0.5, 0.4, 2.0), -0.07821264091572, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp4(0.1, 0.7, 0.2, 2.0), -0.0534836441556, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp4(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp4(0.3, 0.1, 0.6, 2.0), 0.01553445093977, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp4(0.3, 0.3, 0.4, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp4(0.3, 0.5, 0.2, 2.0), -0.017835851079, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp4(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp4(0.5, 0.1, 0.4, 2.0), 0.07821264091572, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp4(0.5, 0.3, 0.2, 2.0), 0.017835851079, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp4(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp4(0.7, 0.1, 0.2, 2.0), 0.0534836441556, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp4(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp4(0.9, 0.0, 0.1, 2.0), 0.02458522352314, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perp4(0.9, 0.1, 0.0, 2.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde1(0.1, 0.1, 0.8, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde1(0.1, 0.3, 0.6, 2.0), 0.0181235260964, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde1(0.1, 0.5, 0.4, 2.0), 0.04025650635368, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde1(0.1, 0.7, 0.2, 2.0), 0.04226933167136, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde1(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde1(0.3, 0.1, 0.6, 2.0), -0.0181235260964, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde1(0.3, 0.3, 0.4, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde1(0.3, 0.5, 0.2, 2.0), 0.03019237976526, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde1(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde1(0.5, 0.1, 0.4, 2.0), -0.04025650635368, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde1(0.5, 0.3, 0.2, 2.0), -0.03019237976526, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde1(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde1(0.7, 0.1, 0.2, 2.0), -0.04226933167136, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde1(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde1(0.9, 0.0, 0.1, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde1(0.9, 0.1, 0.0, 2.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde2(0.1, 0.1, 0.8, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde2(0.1, 0.3, 0.6, 2.0), 0.01553445093977, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde2(0.1, 0.5, 0.4, 2.0), 0.07821264091572, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde2(0.1, 0.7, 0.2, 2.0), 0.0534836441556, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde2(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde2(0.3, 0.1, 0.6, 2.0), -0.01553445093977, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde2(0.3, 0.3, 0.4, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde2(0.3, 0.5, 0.2, 2.0), 0.017835851079, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde2(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde2(0.5, 0.1, 0.4, 2.0), -0.07821264091572, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde2(0.5, 0.3, 0.2, 2.0), -0.017835851079, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde2(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde2(0.7, 0.1, 0.2, 2.0), -0.0534836441556, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde2(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde2(0.9, 0.0, 0.1, 2.0), -0.02458522352314, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde2(0.9, 0.1, 0.0, 2.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde3(0.1, 0.1, 0.8, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde3(0.1, 0.3, 0.6, 2.0), -0.0181235260964, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde3(0.1, 0.5, 0.4, 2.0), -0.04025650635368, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde3(0.1, 0.7, 0.2, 2.0), -0.04226933167136, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde3(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde3(0.3, 0.1, 0.6, 2.0), 0.0181235260964, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde3(0.3, 0.3, 0.4, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde3(0.3, 0.5, 0.2, 2.0), -0.03019237976526, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde3(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde3(0.5, 0.1, 0.4, 2.0), 0.04025650635368, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde3(0.5, 0.3, 0.2, 2.0), 0.03019237976526, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde3(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde3(0.7, 0.1, 0.2, 2.0), 0.04226933167136, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde3(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde3(0.9, 0.0, 0.1, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde3(0.9, 0.1, 0.0, 2.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde4(0.1, 0.1, 0.8, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde4(0.1, 0.3, 0.6, 2.0), 0.01553445093977, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde4(0.1, 0.5, 0.4, 2.0), 0.07821264091572, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde4(0.1, 0.7, 0.2, 2.0), 0.0534836441556, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde4(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde4(0.3, 0.1, 0.6, 2.0), -0.01553445093977, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde4(0.3, 0.3, 0.4, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde4(0.3, 0.5, 0.2, 2.0), 0.017835851079, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde4(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde4(0.5, 0.1, 0.4, 2.0), -0.07821264091572, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde4(0.5, 0.3, 0.2, 2.0), -0.017835851079, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde4(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde4(0.7, 0.1, 0.2, 2.0), -0.0534836441556, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde4(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde4(0.9, 0.0, 0.1, 2.0), -0.02458522352314, eps);
                TEST_CHECK_NEARLY_EQUAL(rho.Phi4perptilde4(0.9, 0.1, 0.0, 2.0), 0.0, eps);
            }
        }
} rho_lcdas_test;
