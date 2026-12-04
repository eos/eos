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

#include <eos/form-factors/k-star-lcdas.hh>
#include <eos/models/model.hh>

#include <test/test.hh>

#include <cmath>
#include <limits>
#include <vector>

using namespace test;
using namespace eos;

class AntiKStarLCDAsTest : public TestCase
{
    public:
        AntiKStarLCDAsTest() :
            TestCase("kstar_lcdas_test")
        {
        }

        virtual void
        run() const
        {
            static const double eps = 1.0e-5;

            Parameters p                    = Parameters::Defaults();
            p["QCD::alpha_s(MZ)"]           = 0.1176;
            p["mass::s(2GeV)"]              = 0.095;
            p["mass::u(2GeV)"]              = 0.0032;
            p["mass::d(2GeV)"]              = 0.0032; // we use m_ud/2 = m_d = m_u = 3.2 MeV
            p["K^*::a1para@1GeV"]           = 0.03;
            p["K^*::a2para@1GeV"]           = 0.11;
            p["K^*::a3para@1GeV"]           = 0.21;
            p["K^*::a4para@1GeV"]           = 0.14;
            p["K^*::a1perp@1GeV"]           = 0.04;
            p["K^*::a2perp@1GeV"]           = 0.10;
            p["K^*::a3perp@1GeV"]           = 0.15;
            p["K^*::a4perp@1GeV"]           = 0.19;
            p["K^*::fperp@1GeV"]            = 0.159;
            p["K^*::zeta3para@1GeV"]        = 0.023;
            p["K^*::lambda3paratilde@1GeV"] = 0.035;
            p["K^*::omega3paratilde@1GeV"]  = -0.07;
            p["K^*::kappa3para@1GeV"]       = 0.000;
            p["K^*::omega3para@1GeV"]       = 0.1;
            p["K^*::lambda3para@1GeV"]      = -0.008;
            p["K^*::kappa3perp@1GeV"]       = 0.003;
            p["K^*::omega3perp@1GeV"]       = 0.3;
            p["K^*::lambda3perp@1GeV"]      = -0.025;
            p["K^*::zeta4para@1GeV"]        = 0.02;
            p["K^*::omega4paratilde@1GeV"]  = -0.02;
            p["K^*::zeta4perp@1GeV"]        = -0.01;
            p["K^*::zeta4perptilde@1GeV"]   = -0.05;
            p["K^*::fpara"]                 = 0.204;
            p["mass::K_u^*"]                = 0.89166;

            /* Diagnostics */
            {
                AntiKStarLCDAs                                      kstar(p, Options{});
                Diagnostics                                         diagnostics = kstar.diagnostics();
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
                AntiKStarLCDAs kstar(p, Options{});

                // coefficients at mu = 1.0 GeV, and 2.0 GeV
                TEST_CHECK_NEARLY_EQUAL(kstar.a1para(1.0), 0.03000, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.a1para(2.0), 0.0251085, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.a2para(1.0), 0.11000, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.a2para(2.0), 0.083248, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.a3para(1.0), 0.21000, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.a3para(2.0), 0.1479856, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.a4para(1.0), 0.14000, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.a4para(2.0), 0.0933092, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.a1perp(1.0), 0.04000, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.a1perp(2.0), 0.0350014, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.a2perp(1.0), 0.10000, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.a2perp(2.0), 0.0800175, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.a3perp(1.0), 0.15000, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.a3perp(2.0), 0.1122617, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.a4perp(1.0), 0.19000, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.a4perp(2.0), 0.1347901, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.fperp(1.0), 0.15900, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.fperp(2.0), 0.1487142, eps);

                // phipara LCDA at various u values for mu = 1.0
                TEST_CHECK_NEARLY_EQUAL(kstar.phi2para(0.1, 1.0), 0.45242, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi2para(0.3, 1.0), 1.43819, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi2para(0.5, 1.0), 1.64625, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi2para(0.7, 1.0), 0.53401, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi2para(0.9, 1.0), 1.20151, eps);

                // phipara LCDA at various u values for mu = 2.0
                TEST_CHECK_NEARLY_EQUAL(kstar.phi2para(0.1, 2.0), 0.479894, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi2para(0.3, 2.0), 1.3862906, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi2para(0.5, 2.0), 1.5751241, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi2para(0.7, 2.0), 0.7610958, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi2para(0.9, 2.0), 1.0180327, eps);

                // phiperp LCDA at various u values for mu = 1.0
                TEST_CHECK_NEARLY_EQUAL(kstar.phi2perp(0.1, 1.0), 0.55003, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi2perp(0.3, 1.0), 1.20175, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi2perp(0.5, 1.0), 1.80938, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi2perp(0.7, 1.0), 0.61207, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi2perp(0.9, 1.0), 1.13323, eps);

                // phiperp LCDA at various u values for mu = 2.0
                TEST_CHECK_NEARLY_EQUAL(kstar.phi2perp(0.1, 2.0), 0.545372, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi2perp(0.3, 2.0), 1.2190972, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi2perp(0.5, 2.0), 1.699058, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi2perp(0.7, 2.0), 0.7930627, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi2perp(0.9, 2.0), 0.9949424, eps);
            }

            /* Twist 3 */
            {
                AntiKStarLCDAs kstar(p, Options{});

                // parameters at mu = 1.0, 2.0, 3.0, 4.0, 5.0 GeV
                TEST_CHECK_NEARLY_EQUAL(kstar.zeta3para(1.0), 0.0230000, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.zeta3para(2.0), 0.0158706, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.zeta3para(3.0), 0.0136491, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.zeta3para(4.0), 0.0124656, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.zeta3para(5.0), 0.0117048, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.lambda3paratilde(1.0), 0.035, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.lambda3paratilde(2.0), 0.0191807, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.lambda3paratilde(3.0), 0.0147688, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.lambda3paratilde(4.0), 0.0125432, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.lambda3paratilde(5.0), 0.0111633, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.omega3paratilde(1.0), -0.07, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.omega3paratilde(2.0), -0.0374757, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.omega3paratilde(3.0), -0.0290208, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.omega3paratilde(4.0), -0.0248717, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.omega3paratilde(5.0), -0.0223401, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.kappa3para(1.0), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.kappa3para(2.0), -0.000838394, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.kappa3para(3.0), -0.001026, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.kappa3para(4.0), -0.0011074, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.kappa3para(5.0), -0.00115152, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.omega3para(1.0), 0.1, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.omega3para(2.0), 0.0669109, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.omega3para(3.0), 0.0566504, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.omega3para(4.0), 0.051215, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.omega3para(5.0), 0.0477365, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.lambda3para(1.0), -0.008, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.lambda3para(2.0), -0.00480286, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.lambda3para(3.0), -0.0038971, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.lambda3para(4.0), -0.00343509, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.lambda3para(5.0), -0.00314918, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.kappa3perp(1.0), +0.003, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.kappa3perp(2.0), -0.000859342, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.kappa3perp(3.0), -0.00206958, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.kappa3perp(4.0), -0.00271109, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.kappa3perp(5.0), -0.00313076, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.omega3perp(1.0), 0.3, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.omega3perp(2.0), 0.2237507, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.omega3perp(3.0), 0.1988605, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.omega3perp(4.0), 0.1853155, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.omega3perp(5.0), 0.1764889, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.lambda3perp(1.0), -0.025, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.lambda3perp(2.0), -0.0159923, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.lambda3perp(3.0), -0.0133637, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.lambda3perp(4.0), -0.012004, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.lambda3perp(5.0), -0.011146, eps);

                // two particle LCDAs at scale mu = 1.0 GeV
                TEST_CHECK_NEARLY_EQUAL(kstar.psi3para(0.1, 1.0), 0.4840698, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.psi3para(0.3, 1.0), 0.9361061, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.psi3para(0.5, 1.0), 1.0378511, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.psi3para(0.7, 1.0), 1.0755055, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.psi3para(0.9, 1.0), 0.676721, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.phi3para(0.1, 1.0), 1.3575935, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi3para(0.3, 1.0), 0.5217356, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi3para(0.5, 1.0), 0.7922034, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi3para(0.7, 1.0), 0.3548761, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi3para(0.9, 1.0), 1.5398008, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.psi3perp(0.1, 1.0), 0.5028644, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.psi3perp(0.3, 1.0), 1.0491689, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.psi3perp(0.5, 1.0), 1.1474041, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.psi3perp(0.7, 1.0), 1.146821, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.psi3perp(0.9, 1.0), 0.7306137, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.phi3perp(0.1, 1.0), 1.103457, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi3perp(0.3, 1.0), 0.8437251, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi3perp(0.5, 1.0), 0.8826246, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi3perp(0.7, 1.0), 0.7385794, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi3perp(0.9, 1.0), 1.3196585, eps);

                // two particle LCDAs at scale mu = 2.0 GeV
                TEST_CHECK_NEARLY_EQUAL(kstar.psi3para(0.1, 2.0), 0.4906833, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.psi3para(0.3, 2.0), 0.9994302, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.psi3para(0.5, 2.0), 1.1332873, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.psi3para(0.7, 2.0), 1.1052, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.psi3para(0.9, 2.0), 0.6350518, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.phi3para(0.1, 2.0), 1.4629687, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi3para(0.3, 2.0), 0.5058247, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi3para(0.5, 2.0), 0.6178463, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi3para(0.7, 2.0), 0.4144625, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi3para(0.9, 2.0), 1.6265914, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.psi3perp(0.1, 2.0), 0.5091872, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.psi3perp(0.3, 2.0), 1.1048427, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.psi3perp(0.5, 2.0), 1.2565933, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.psi3perp(0.7, 2.0), 1.184279, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.psi3perp(0.9, 2.0), 0.6655158, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.phi3perp(0.1, 2.0), 1.1384864, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi3perp(0.3, 2.0), 0.8419079, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi3perp(0.5, 2.0), 0.8353464, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi3perp(0.7, 2.0), 0.796055, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi3perp(0.9, 2.0), 1.3005551, eps);

                // three particle LCDA scale mu = 1.0 GeV
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3para(0.1, 0.1, 0.8, 1.0), -0.0239616, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3para(0.1, 0.3, 0.6, 1.0), -0.0964224, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3para(0.1, 0.5, 0.4, 1.0), -0.112896, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3para(0.1, 0.7, 0.2, 1.0), -0.0540288, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3para(0.1, 0.9, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3para(0.3, 0.1, 0.6, 1.0), 0.0590976, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3para(0.3, 0.3, 0.4, 1.0), 0.0041472, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3para(0.3, 0.5, 0.2, 1.0), -0.029376, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3para(0.3, 0.7, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3para(0.5, 0.1, 0.4, 1.0), 0.117504, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3para(0.5, 0.3, 0.2, 1.0), 0.057024, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3para(0.5, 0.5, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3para(0.7, 0.1, 0.2, 1.0), 0.0669312, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3para(0.7, 0.3, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3para(0.9, 0.0, 0.1, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3para(0.9, 0.1, 0.0, 1.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3paratilde(0.1, 0.1, 0.8, 1.0), -0.156672, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3paratilde(0.1, 0.3, 0.6, 1.0), -0.101088, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3paratilde(0.1, 0.5, 0.4, 1.0), 0.04608, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3paratilde(0.1, 0.7, 0.2, 1.0), 0.058464, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3paratilde(0.1, 0.9, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3paratilde(0.3, 0.1, 0.6, 1.0), -0.046656, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3paratilde(0.3, 0.3, 0.4, 1.0), 0.15552, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3paratilde(0.3, 0.5, 0.2, 1.0), 0.15552, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3paratilde(0.3, 0.7, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3paratilde(0.5, 0.1, 0.4, 1.0), 0.12672, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3paratilde(0.5, 0.3, 0.2, 1.0), 0.18576, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3paratilde(0.5, 0.5, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3paratilde(0.7, 0.1, 0.2, 1.0), 0.1008, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3paratilde(0.7, 0.3, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3paratilde(0.9, 0.0, 0.1, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3paratilde(0.9, 0.1, 0.0, 1.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3perp(0.1, 0.1, 0.8, 1.0), -0.067968, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3perp(0.1, 0.3, 0.6, 1.0), -0.279936, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3perp(0.1, 0.5, 0.4, 1.0), -0.32976, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3perp(0.1, 0.7, 0.2, 1.0), -0.158256, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3perp(0.1, 0.9, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3perp(0.3, 0.1, 0.6, 1.0), 0.186624, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3perp(0.3, 0.3, 0.4, 1.0), 0.028512, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3perp(0.3, 0.5, 0.2, 1.0), -0.07992, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3perp(0.3, 0.7, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3perp(0.5, 0.1, 0.4, 1.0), 0.36144, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3perp(0.5, 0.3, 0.2, 1.0), 0.17928, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3perp(0.5, 0.5, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3perp(0.7, 0.1, 0.2, 1.0), 0.204624, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3perp(0.7, 0.3, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3perp(0.9, 0.0, 0.1, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3perp(0.9, 0.1, 0.0, 1.0), 0.0, eps);

                // three particle LCDA scale mu = 2.0 GeV
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3para(0.1, 0.1, 0.8, 2.0), -0.01630696051809, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3para(0.1, 0.3, 0.6, 2.0), -0.0664891210481, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3para(0.1, 0.5, 0.4, 2.0), -0.07811870090514, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3para(0.1, 0.7, 0.2, 2.0), -0.03744517036186, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3para(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3para(0.3, 0.1, 0.6, 2.0), 0.03757076440826, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3para(0.3, 0.3, 0.4, 2.0), -0.00186714768743, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3para(0.3, 0.5, 0.2, 2.0), -0.02242860329967, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3para(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3para(0.5, 0.1, 0.4, 2.0), 0.07604409236355, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3para(0.5, 0.3, 0.2, 2.0), 0.03538244417609, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3para(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3para(0.7, 0.1, 0.2, 2.0), 0.0434902961042, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3para(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3para(0.9, 0.0, 0.1, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3para(0.9, 0.1, 0.0, 2.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3paratilde(0.1, 0.1, 0.8, 2.0), -0.07568139136775, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3paratilde(0.1, 0.3, 0.6, 2.0), -0.040633365748, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3paratilde(0.1, 0.5, 0.4, 2.0), 0.03440416032376, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3paratilde(0.1, 0.7, 0.2, 2.0), 0.03461748853167, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3paratilde(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3paratilde(0.3, 0.1, 0.6, 2.0), -0.01080346490322, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3paratilde(0.3, 0.3, 0.4, 2.0), 0.10170068970915, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3paratilde(0.3, 0.5, 0.2, 2.0), 0.09075249970386, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3paratilde(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3paratilde(0.5, 0.1, 0.4, 2.0), 0.07859660601973, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3paratilde(0.5, 0.3, 0.2, 2.0), 0.10732466683984, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3paratilde(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3paratilde(0.7, 0.1, 0.2, 2.0), 0.05781852252205, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3paratilde(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3paratilde(0.9, 0.0, 0.1, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3paratilde(0.9, 0.1, 0.0, 2.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3perp(0.1, 0.1, 0.8, 2.0), -0.0498990451041, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3perp(0.1, 0.3, 0.6, 2.0), -0.21466866073939, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3perp(0.1, 0.5, 0.4, 2.0), -0.2556538391597, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3perp(0.1, 0.7, 0.2, 2.0), -0.12330284944232, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3perp(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3perp(0.3, 0.1, 0.6, 2.0), 0.13330846884362, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3perp(0.3, 0.3, 0.4, 2.0), 0.00379259562321, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3perp(0.3, 0.5, 0.2, 2.0), -0.070899764116, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3perp(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3perp(0.5, 0.1, 0.4, 2.0), 0.25986783429661, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3perp(0.5, 0.3, 0.2, 2.0), 0.12242086343011, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3perp(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3perp(0.7, 0.1, 0.2, 2.0), 0.14734602912224, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3perp(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3perp(0.9, 0.0, 0.1, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3perp(0.9, 0.1, 0.0, 2.0), 0.0, eps);
            }

            /* Twist 4 */
            {
                AntiKStarLCDAs kstar(p, Options{});

                // parameters at mu = 1.0, 2.0, 3.0, 4.0, 5.0 GeV
                TEST_CHECK_NEARLY_EQUAL(kstar.zeta4para(1.0), 0.02, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.zeta4para(2.0), 0.0167390223873, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.zeta4para(3.0), 0.01555721433863, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.zeta4para(4.0), 0.0148832199975, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.zeta4para(5.0), 0.0144234133365, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.omega4paratilde(1.0), -0.02, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.omega4paratilde(2.0), -0.0121114372815, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.omega4paratilde(3.0), -0.00985487676409, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.omega4paratilde(4.0), -0.00869955155105, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.omega4paratilde(5.0), -0.00797557533902, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.zeta4perp(1.0), -0.01, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.zeta4perp(2.0), -0.00851820315553, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.zeta4perp(3.0), -0.00793305224772, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.zeta4perp(4.0), -0.00758918252244, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.zeta4perp(5.0), -0.00735704457335, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.zeta4perptilde(1.0), -0.05, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.zeta4perptilde(2.0), -0.03714639573048, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.zeta4perptilde(3.0), -0.03288361430391, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.zeta4perptilde(4.0), -0.03054892901551, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.zeta4perptilde(5.0), -0.02902176221093, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.kappa4para(1.0), -0.02098264810483, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.kappa4para(2.0), -0.01729946383623, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.kappa4para(3.0), -0.0159319119233, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.kappa4para(4.0), -0.01514690916423, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.kappa4para(5.0), -0.01461406976028, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.kappa4perp(1.0), 0.01350886929523, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.kappa4perp(2.0), 0.01279856121688, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.kappa4perp(3.0), 0.0124292863677, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.kappa4perp(4.0), 0.01219169623225, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.kappa4perp(5.0), 0.0120230135481, eps);

                // Two-particle LCDAs at mu = 1 GeV
                TEST_CHECK_NEARLY_EQUAL(kstar.psi4para(0.1, 1.0), 0.29008168965418, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.psi4para(0.3, 1.0), 1.25174079885133, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.psi4para(0.5, 1.0), 1.34010248315856, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.psi4para(0.7, 1.0), 1.21984983932004, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.psi4para(0.9, 1.0), 1.0412758338423, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.phi4para(0.1, 1.0), 0.49216889775211, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi4para(0.3, 1.0), 1.2859709382242, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi4para(0.5, 1.0), 1.45450557333486, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi4para(0.7, 1.0), 1.18802896461581, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi4para(0.9, 1.0), 0.32143942082905, eps);

                // Two-particle LCDAs at mu = 2 GeV
                TEST_CHECK_NEARLY_EQUAL(kstar.psi4para(0.1, 2.0), 0.36531802325817, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.psi4para(0.3, 2.0), 1.24838101956663, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.psi4para(0.5, 2.0), 1.39977854055467, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.psi4para(0.7, 2.0), 1.25804924464409, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.psi4para(0.9, 2.0), 0.86612555938427, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.phi4para(0.1, 2.0), 0.3964383742228, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi4para(0.3, 2.0), 1.23449951439202, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi4para(0.5, 2.0), 1.50112015931461, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi4para(0.7, 2.0), 1.16075273926151, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi4para(0.9, 2.0), 0.27954456466429, eps);

                // Three-particle LCDAs at mu = 1 GeV
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4para(0.1, 0.1, 0.8, 1.0), -0.00028224, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4para(0.1, 0.3, 0.6, 1.0), -0.00540288, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4para(0.1, 0.5, 0.4, 1.0), -0.0113008, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4para(0.1, 0.7, 0.2, 1.0), -0.0116189, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4para(0.1, 0.9, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4para(0.3, 0.1, 0.6, 1.0), 0.00467712, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4para(0.3, 0.3, 0.4, 1.0), -0.00018144, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4para(0.3, 0.5, 0.2, 1.0), -0.0080976, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4para(0.3, 0.7, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4para(0.5, 0.1, 0.4, 1.0), 0.0110992, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4para(0.5, 0.3, 0.2, 1.0), 0.0087024, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4para(0.5, 0.5, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4para(0.7, 0.1, 0.2, 1.0), 0.0119011, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4para(0.7, 0.3, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4para(0.9, 0.0, 0.1, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4para(0.9, 0.1, 0.0, 1.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4paratilde(0.1, 0.1, 0.8, 1.0), -0.00928, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4paratilde(0.1, 0.3, 0.6, 1.0), -0.0062136, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4paratilde(0.1, 0.5, 0.4, 1.0), 0.009392, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4paratilde(0.1, 0.7, 0.2, 1.0), 0.0179816, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4paratilde(0.1, 0.9, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4paratilde(0.3, 0.1, 0.6, 1.0), -0.0053064, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4paratilde(0.3, 0.3, 0.4, 1.0), 0.01872, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4paratilde(0.3, 0.5, 0.2, 1.0), 0.040044, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4paratilde(0.3, 0.7, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4paratilde(0.5, 0.1, 0.4, 1.0), 0.011408, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4paratilde(0.5, 0.3, 0.2, 1.0), 0.041556, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4paratilde(0.5, 0.5, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4paratilde(0.7, 0.1, 0.2, 1.0), 0.0200984, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4paratilde(0.7, 0.3, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4paratilde(0.9, 0.0, 0.1, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4paratilde(0.9, 0.1, 0.0, 1.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4para(0.1, 0.1, 0.8, 1.0), 0.00129024, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4para(0.1, 0.3, 0.6, 1.0), 0.00486432, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4para(0.1, 0.5, 0.4, 1.0), 0.0212762, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4para(0.1, 0.7, 0.2, 1.0), 0.0144163, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4para(0.1, 0.9, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4para(0.3, 0.1, 0.6, 1.0), -0.00377568, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4para(0.3, 0.3, 0.4, 1.0), 0.00048384, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4para(0.3, 0.5, 0.2, 1.0), 0.00498016, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4para(0.3, 0.7, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4para(0.5, 0.1, 0.4, 1.0), -0.0222438, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4para(0.5, 0.3, 0.2, 1.0), -0.00493984, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4para(0.5, 0.5, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4para(0.7, 0.1, 0.2, 1.0), -0.0153437, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4para(0.7, 0.3, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4para(0.9, 0.0, 0.1, 1.0), -0.00713484, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4para(0.9, 0.1, 0.0, 1.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4paratilde(0.1, 0.1, 0.8, 1.0), -0.02816, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4paratilde(0.1, 0.3, 0.6, 1.0), 0.00809568, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4paratilde(0.1, 0.5, 0.4, 1.0), 0.031511, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4paratilde(0.1, 0.7, 0.2, 1.0), 0.0191747, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4paratilde(0.1, 0.9, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4paratilde(0.3, 0.1, 0.6, 1.0), 0.00918432, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4paratilde(0.3, 0.3, 0.4, 1.0), 0.03264, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4paratilde(0.3, 0.5, 0.2, 1.0), 0.0196182, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4paratilde(0.3, 0.7, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4paratilde(0.5, 0.1, 0.4, 1.0), 0.033769, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4paratilde(0.5, 0.3, 0.2, 1.0), 0.0200618, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4paratilde(0.5, 0.5, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4paratilde(0.7, 0.1, 0.2, 1.0), 0.0205053, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4paratilde(0.7, 0.3, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4paratilde(0.9, 0.0, 0.1, 1.0), 0.00713484, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4paratilde(0.9, 0.1, 0.0, 1.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4para(0.1, 0.1, 0.8, 1.0), 0.000516096, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4para(0.1, 0.3, 0.6, 1.0), 0.000653184, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4para(0.1, 0.5, 0.4, 1.0), 0.00032256, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4para(0.1, 0.7, 0.2, 1.0), 0.000056448, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4para(0.1, 0.9, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4para(0.3, 0.1, 0.6, 1.0), 0.000653184, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4para(0.3, 0.3, 0.4, 1.0), 0.000580608, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4para(0.3, 0.5, 0.2, 1.0), 0.00012096, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4para(0.3, 0.7, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4para(0.5, 0.1, 0.4, 1.0), 0.00032256, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4para(0.5, 0.3, 0.2, 1.0), 0.00012096, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4para(0.5, 0.5, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4para(0.7, 0.1, 0.2, 1.0), 0.000056448, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4para(0.7, 0.3, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4para(0.9, 0.0, 0.1, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4para(0.9, 0.1, 0.0, 1.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perp(0.1, 0.1, 0.8, 1.0), 0.04224, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perp(0.1, 0.3, 0.6, 1.0), -0.0118714, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perp(0.1, 0.5, 0.4, 1.0), -0.0467021, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perp(0.1, 0.7, 0.2, 1.0), -0.0284294, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perp(0.1, 0.9, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perp(0.3, 0.1, 0.6, 1.0), -0.0140486, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perp(0.3, 0.3, 0.4, 1.0), -0.04896, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perp(0.3, 0.5, 0.2, 1.0), -0.0293165, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perp(0.3, 0.7, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perp(0.5, 0.1, 0.4, 1.0), -0.0512179, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perp(0.5, 0.3, 0.2, 1.0), -0.0302035, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perp(0.5, 0.5, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perp(0.7, 0.1, 0.2, 1.0), -0.0310906, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perp(0.7, 0.3, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perp(0.9, 0.0, 0.1, 1.0), -0.0108497, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perp(0.9, 0.1, 0.0, 1.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perptilde(0.1, 0.1, 0.8, 1.0), -0.04224, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perptilde(0.1, 0.3, 0.6, 1.0), 0.0118714, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perptilde(0.1, 0.5, 0.4, 1.0), 0.0467021, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perptilde(0.1, 0.7, 0.2, 1.0), 0.0284294, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perptilde(0.1, 0.9, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perptilde(0.3, 0.1, 0.6, 1.0), 0.0140486, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perptilde(0.3, 0.3, 0.4, 1.0), 0.04896, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perptilde(0.3, 0.5, 0.2, 1.0), 0.0293165, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perptilde(0.3, 0.7, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perptilde(0.5, 0.1, 0.4, 1.0), 0.0512179, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perptilde(0.5, 0.3, 0.2, 1.0), 0.0302035, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perptilde(0.5, 0.5, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perptilde(0.7, 0.1, 0.2, 1.0), 0.0310906, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perptilde(0.7, 0.3, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perptilde(0.9, 0.0, 0.1, 1.0), 0.0108497, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perptilde(0.9, 0.1, 0.0, 1.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp1(0.1, 0.1, 0.8, 1.0), 0.00056448, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp1(0.1, 0.3, 0.6, 1.0), 0.00828576, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp1(0.1, 0.5, 0.4, 1.0), 0.0170016, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp1(0.1, 0.7, 0.2, 1.0), 0.0173578, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp1(0.1, 0.9, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp1(0.3, 0.1, 0.6, 1.0), -0.0068342, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp1(0.3, 0.3, 0.4, 1.0), 0.00036288, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp1(0.3, 0.5, 0.2, 1.0), 0.0119952, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp1(0.3, 0.7, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp1(0.5, 0.1, 0.4, 1.0), -0.0165984, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp1(0.5, 0.3, 0.2, 1.0), -0.0132048, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp1(0.5, 0.5, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp1(0.7, 0.1, 0.2, 1.0), -0.0179222, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp1(0.7, 0.3, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp1(0.9, 0.0, 0.1, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp1(0.9, 0.1, 0.0, 1.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp2(0.1, 0.1, 0.8, 1.0), -0.00258048, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp2(0.1, 0.3, 0.6, 1.0), -0.00756864, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp2(0.1, 0.5, 0.4, 1.0), -0.0316723, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp2(0.1, 0.7, 0.2, 1.0), -0.0213926, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp2(0.1, 0.9, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp2(0.3, 0.1, 0.6, 1.0), 0.00539136, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp2(0.3, 0.3, 0.4, 1.0), -0.0009677, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp2(0.3, 0.5, 0.2, 1.0), -0.0074803, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp2(0.3, 0.7, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp2(0.5, 0.1, 0.4, 1.0), 0.0336077, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp2(0.5, 0.3, 0.2, 1.0), 0.00739968, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp2(0.5, 0.5, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp2(0.7, 0.1, 0.2, 1.0), 0.0232474, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp2(0.7, 0.3, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp2(0.9, 0.0, 0.1, 1.0), 0.0108497, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp2(0.9, 0.1, 0.0, 1.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp3(0.1, 0.1, 0.8, 1.0), -0.00056448, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp3(0.1, 0.3, 0.6, 1.0), -0.00828576, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp3(0.1, 0.5, 0.4, 1.0), -0.0170016, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp3(0.1, 0.7, 0.2, 1.0), -0.0173578, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp3(0.1, 0.9, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp3(0.3, 0.1, 0.6, 1.0), 0.00683424, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp3(0.3, 0.3, 0.4, 1.0), -0.00036288, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp3(0.3, 0.5, 0.2, 1.0), -0.0119952, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp3(0.3, 0.7, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp3(0.5, 0.1, 0.4, 1.0), 0.0165984, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp3(0.5, 0.3, 0.2, 1.0), 0.0132048, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp3(0.5, 0.5, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp3(0.7, 0.1, 0.2, 1.0), 0.0179222, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp3(0.7, 0.3, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp3(0.9, 0.0, 0.1, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp3(0.9, 0.1, 0.0, 1.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp4(0.1, 0.1, 0.8, 1.0), -0.00258048, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp4(0.1, 0.3, 0.6, 1.0), -0.00756864, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp4(0.1, 0.5, 0.4, 1.0), -0.0316723, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp4(0.1, 0.7, 0.2, 1.0), -0.0213926, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp4(0.1, 0.9, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp4(0.3, 0.1, 0.6, 1.0), 0.00539136, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp4(0.3, 0.3, 0.4, 1.0), -0.00096768, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp4(0.3, 0.5, 0.2, 1.0), -0.00748032, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp4(0.3, 0.7, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp4(0.5, 0.1, 0.4, 1.0), 0.0336077, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp4(0.5, 0.3, 0.2, 1.0), 0.00739968, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp4(0.5, 0.5, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp4(0.7, 0.1, 0.2, 1.0), 0.0232474, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp4(0.7, 0.3, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp4(0.9, 0.0, 0.1, 1.0), 0.0108497, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp4(0.9, 0.1, 0.0, 1.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde1(0.1, 0.1, 0.8, 1.0), 0.00056448, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde1(0.1, 0.3, 0.6, 1.0), 0.00828576, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde1(0.1, 0.5, 0.4, 1.0), 0.0170016, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde1(0.1, 0.7, 0.2, 1.0), 0.0173578, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde1(0.1, 0.9, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde1(0.3, 0.1, 0.6, 1.0), -0.00683424, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde1(0.3, 0.3, 0.4, 1.0), 0.00036288, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde1(0.3, 0.5, 0.2, 1.0), 0.0119952, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde1(0.3, 0.7, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde1(0.5, 0.1, 0.4, 1.0), -0.0165984, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde1(0.5, 0.3, 0.2, 1.0), -0.0132048, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde1(0.5, 0.5, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde1(0.7, 0.1, 0.2, 1.0), -0.0179222, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde1(0.7, 0.3, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde1(0.9, 0.0, 0.1, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde1(0.9, 0.1, 0.0, 1.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde2(0.1, 0.1, 0.8, 1.0), 0.00258048, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde2(0.1, 0.3, 0.6, 1.0), 0.00756864, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde2(0.1, 0.5, 0.4, 1.0), 0.0316723, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde2(0.1, 0.7, 0.2, 1.0), 0.0213926, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde2(0.1, 0.9, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde2(0.3, 0.1, 0.6, 1.0), -0.00539136, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde2(0.3, 0.3, 0.4, 1.0), 0.00096768, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde2(0.3, 0.5, 0.2, 1.0), 0.00748032, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde2(0.3, 0.7, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde2(0.5, 0.1, 0.4, 1.0), -0.0336077, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde2(0.5, 0.3, 0.2, 1.0), -0.00739968, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde2(0.5, 0.5, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde2(0.7, 0.1, 0.2, 1.0), -0.0232474, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde2(0.7, 0.3, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde2(0.9, 0.0, 0.1, 1.0), -0.0108497, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde2(0.9, 0.1, 0.0, 1.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde3(0.1, 0.1, 0.8, 1.0), -0.00056448, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde3(0.1, 0.3, 0.6, 1.0), -0.00828576, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde3(0.1, 0.5, 0.4, 1.0), -0.0170016, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde3(0.1, 0.7, 0.2, 1.0), -0.0173578, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde3(0.1, 0.9, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde3(0.3, 0.1, 0.6, 1.0), 0.0068342, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde3(0.3, 0.3, 0.4, 1.0), -0.00036288, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde3(0.3, 0.5, 0.2, 1.0), -0.0119952, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde3(0.3, 0.7, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde3(0.5, 0.1, 0.4, 1.0), 0.0165984, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde3(0.5, 0.3, 0.2, 1.0), 0.0132048, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde3(0.5, 0.5, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde3(0.7, 0.1, 0.2, 1.0), 0.0179222, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde3(0.7, 0.3, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde3(0.9, 0.0, 0.1, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde3(0.9, 0.1, 0.0, 1.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde4(0.1, 0.1, 0.8, 1.0), 0.00258048, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde4(0.1, 0.3, 0.6, 1.0), 0.00756864, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde4(0.1, 0.5, 0.4, 1.0), 0.0316723, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde4(0.1, 0.7, 0.2, 1.0), 0.0213926, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde4(0.1, 0.9, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde4(0.3, 0.1, 0.6, 1.0), -0.00539136, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde4(0.3, 0.3, 0.4, 1.0), 0.0009677, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde4(0.3, 0.5, 0.2, 1.0), 0.0074803, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde4(0.3, 0.7, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde4(0.5, 0.1, 0.4, 1.0), -0.0336077, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde4(0.5, 0.3, 0.2, 1.0), -0.00739968, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde4(0.5, 0.5, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde4(0.7, 0.1, 0.2, 1.0), -0.0232474, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde4(0.7, 0.3, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde4(0.9, 0.0, 0.1, 1.0), -0.0108497, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde4(0.9, 0.1, 0.0, 1.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4perp(0.1, 0.1, 0.8, 1.0), -0.00129024, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4perp(0.1, 0.3, 0.6, 1.0), -0.00217728, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4perp(0.1, 0.5, 0.4, 1.0), -0.0016128, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4perp(0.1, 0.7, 0.2, 1.0), -0.00056448, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4perp(0.1, 0.9, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4perp(0.3, 0.1, 0.6, 1.0), -0.00217728, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4perp(0.3, 0.3, 0.4, 1.0), -0.00290304, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4perp(0.3, 0.5, 0.2, 1.0), -0.0012096, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4perp(0.3, 0.7, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4perp(0.5, 0.1, 0.4, 1.0), -0.0016128, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4perp(0.5, 0.3, 0.2, 1.0), -0.0012096, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4perp(0.5, 0.5, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4perp(0.7, 0.1, 0.2, 1.0), -0.00056448, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4perp(0.7, 0.3, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4perp(0.9, 0.0, 0.1, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4perp(0.9, 0.1, 0.0, 1.0), 0.0, eps);

                // Three-particle LCDAs at mu = 2 GeV
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4para(0.1, 0.1, 0.8, 2.0), -0.00019379, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4para(0.1, 0.3, 0.6, 2.0), -0.0044724264281, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4para(0.1, 0.5, 0.4, 2.0), -0.00944446164425, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4para(0.1, 0.7, 0.2, 2.0), -0.00974369241342, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4para(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4para(0.3, 0.1, 0.6, 2.0), 0.0039640408551, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4para(0.3, 0.3, 0.4, 2.0), -0.00012458, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4para(0.3, 0.5, 0.2, 2.0), -0.00681856208058, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4para(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4para(0.5, 0.1, 0.4, 2.0), 0.00930324342952, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4para(0.5, 0.3, 0.2, 2.0), 0.00724221672475, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4para(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4para(0.7, 0.1, 0.2, 2.0), 0.00994139791404, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4para(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4para(0.9, 0.0, 0.1, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4para(0.9, 0.1, 0.0, 2.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4paratilde(0.1, 0.1, 0.8, 2.0), -0.0077669063877, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4paratilde(0.1, 0.3, 0.6, 2.0), -0.00513857943067, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4paratilde(0.1, 0.5, 0.4, 2.0), 0.00799820056778, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4paratilde(0.1, 0.7, 0.2, 2.0), 0.0151941536854, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4paratilde(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4paratilde(0.3, 0.1, 0.6, 2.0), -0.00450309746441, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4paratilde(0.3, 0.3, 0.4, 2.0), 0.0156677249545, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4paratilde(0.3, 0.5, 0.2, 2.0), 0.03360643620028, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4paratilde(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4paratilde(0.5, 0.1, 0.4, 2.0), 0.009410382715, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4paratilde(0.5, 0.3, 0.2, 2.0), 0.03466483025624, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4paratilde(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4paratilde(0.7, 0.1, 0.2, 2.0), 0.01667694494, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4paratilde(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4paratilde(0.9, 0.0, 0.1, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4paratilde(0.9, 0.1, 0.0, 2.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4para(0.1, 0.1, 0.8, 2.0), 0.00090379657423, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4para(0.1, 0.3, 0.6, 2.0), 0.0039969180154, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4para(0.1, 0.5, 0.4, 2.0), 0.01787313264204, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4para(0.1, 0.7, 0.2, 2.0), 0.01212903076228, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4para(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4para(0.3, 0.1, 0.6, 2.0), -0.0032343396559, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4para(0.3, 0.3, 0.4, 2.0), 0.000332212, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4para(0.3, 0.5, 0.2, 2.0), 0.00416539937352, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4para(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4para(0.5, 0.1, 0.4, 2.0), -0.01855098007271, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4para(0.5, 0.3, 0.2, 2.0), -0.00413715573058, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4para(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4para(0.7, 0.1, 0.2, 2.0), -0.01277863455001, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4para(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4para(0.9, 0.0, 0.1, 2.0), -0.00593127729549, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4para(0.9, 0.1, 0.0, 2.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4paratilde(0.1, 0.1, 0.8, 2.0), -0.02356854352131, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4paratilde(0.1, 0.3, 0.6, 2.0), 0.00684996849156, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4paratilde(0.1, 0.5, 0.4, 2.0), 0.02652726253362, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4paratilde(0.1, 0.7, 0.2, 2.0), 0.01613909009961, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4paratilde(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4paratilde(0.3, 0.1, 0.6, 2.0), 0.00761254685106, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4paratilde(0.3, 0.3, 0.4, 2.0), 0.02731808453607, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4paratilde(0.3, 0.5, 0.2, 2.0), 0.016449770172, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4paratilde(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4paratilde(0.5, 0.1, 0.4, 2.0), 0.02809877414439, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4paratilde(0.5, 0.3, 0.2, 2.0), 0.0167604502444, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4paratilde(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4paratilde(0.7, 0.1, 0.2, 2.0), 0.01707113031678, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4paratilde(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4paratilde(0.9, 0.0, 0.1, 2.0), 0.00593127729549, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4paratilde(0.9, 0.1, 0.0, 2.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4para(0.1, 0.1, 0.8, 2.0), 0.00035436, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4para(0.1, 0.3, 0.6, 2.0), 0.000448486, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4para(0.1, 0.5, 0.4, 2.0), 0.000221475, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4para(0.1, 0.7, 0.2, 2.0), 0.0000387581, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4para(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4para(0.3, 0.1, 0.6, 2.0), 0.000448486, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4para(0.3, 0.3, 0.4, 2.0), 0.000398655, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4para(0.3, 0.5, 0.2, 2.0), 0.0000830531, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4para(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4para(0.5, 0.1, 0.4, 2.0), 0.000221475, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4para(0.5, 0.3, 0.2, 2.0), 0.0000830531, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4para(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4para(0.7, 0.1, 0.2, 2.0), 0.0000387581, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4para(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4para(0.9, 0.0, 0.1, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4para(0.9, 0.1, 0.0, 2.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perp(0.1, 0.1, 0.8, 2.0), 0.03596886440572, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perp(0.1, 0.3, 0.6, 2.0), -0.01022814953397, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perp(0.1, 0.5, 0.4, 2.0), -0.04000919835754, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perp(0.1, 0.7, 0.2, 2.0), -0.02435841044513, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perp(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perp(0.3, 0.1, 0.6, 2.0), -0.01185103304518, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perp(0.3, 0.3, 0.4, 2.0), -0.041691183743, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perp(0.3, 0.5, 0.2, 2.0), -0.02501958520895, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perp(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perp(0.5, 0.1, 0.4, 2.0), -0.04337316912846, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perp(0.5, 0.3, 0.2, 2.0), -0.02568075997278, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perp(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perp(0.7, 0.1, 0.2, 2.0), -0.0263419347366, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perp(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perp(0.9, 0.0, 0.1, 2.0), -0.00917920738853, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perp(0.9, 0.1, 0.0, 2.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perptilde(0.1, 0.1, 0.8, 2.0), -0.03596886440572, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perptilde(0.1, 0.3, 0.6, 2.0), 0.01022814953397, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perptilde(0.1, 0.5, 0.4, 2.0), 0.04000919835754, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perptilde(0.1, 0.7, 0.2, 2.0), 0.02435841044513, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perptilde(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perptilde(0.3, 0.1, 0.6, 2.0), 0.01185103304518, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perptilde(0.3, 0.3, 0.4, 2.0), 0.041691183743, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perptilde(0.3, 0.5, 0.2, 2.0), 0.02501958520895, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perptilde(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perptilde(0.5, 0.1, 0.4, 2.0), 0.04337316912846, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perptilde(0.5, 0.3, 0.2, 2.0), 0.02568075997278, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perptilde(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perptilde(0.7, 0.1, 0.2, 2.0), 0.0263419347366, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perptilde(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perptilde(0.9, 0.0, 0.1, 2.0), 0.00917920738853, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perptilde(0.9, 0.1, 0.0, 2.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp1(0.1, 0.1, 0.8, 2.0), 0.00041363, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp1(0.1, 0.3, 0.6, 2.0), 0.00698072275599, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp1(0.1, 0.5, 0.4, 2.0), 0.01446084829307, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp1(0.1, 0.7, 0.2, 2.0), 0.01481573657787, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp1(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp1(0.3, 0.1, 0.6, 2.0), -0.00589880041518, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp1(0.3, 0.3, 0.4, 2.0), 0.00026591, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp1(0.3, 0.5, 0.2, 2.0), 0.01028213500064, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp1(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp1(0.5, 0.1, 0.4, 2.0), -0.01416031430952, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp1(0.5, 0.3, 0.2, 2.0), -0.0111837369513, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp1(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp1(0.7, 0.1, 0.2, 2.0), -0.01523648415485, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp1(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp1(0.9, 0.0, 0.1, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp1(0.9, 0.1, 0.0, 2.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp2(0.1, 0.1, 0.8, 2.0), -0.00192341749477, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp2(0.1, 0.3, 0.6, 2.0), -0.0063312374004, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp2(0.1, 0.5, 0.4, 2.0), -0.02708213353912, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp2(0.1, 0.7, 0.2, 2.0), -0.01832140128097, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp2(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp2(0.3, 0.1, 0.6, 2.0), 0.00470835388918, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp2(0.3, 0.3, 0.4, 2.0), -0.00072128156054, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp2(0.3, 0.5, 0.2, 2.0), -0.00636759654607, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp2(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp2(0.5, 0.1, 0.4, 2.0), 0.0285246966602, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp2(0.5, 0.3, 0.2, 2.0), 0.00630748974936, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp2(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp2(0.7, 0.1, 0.2, 2.0), 0.01970385760533, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp2(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp2(0.9, 0.0, 0.1, 2.0), 0.00917920738853, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp2(0.9, 0.1, 0.0, 2.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp3(0.1, 0.1, 0.8, 2.0), -0.00041363, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp3(0.1, 0.3, 0.6, 2.0), -0.00698072275599, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp3(0.1, 0.5, 0.4, 2.0), -0.01446084829307, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp3(0.1, 0.7, 0.2, 2.0), -0.01481573657787, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp3(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp3(0.3, 0.1, 0.6, 2.0), 0.00589880041518, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp3(0.3, 0.3, 0.4, 2.0), -0.00026591, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp3(0.3, 0.5, 0.2, 2.0), -0.01028213500064, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp3(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp3(0.5, 0.1, 0.4, 2.0), 0.01416031430952, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp3(0.5, 0.3, 0.2, 2.0), 0.0111837369513, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp3(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp3(0.7, 0.1, 0.2, 2.0), 0.01523648415485, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp3(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp3(0.9, 0.0, 0.1, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp3(0.9, 0.1, 0.0, 2.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp4(0.1, 0.1, 0.8, 2.0), -0.00192341749477, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp4(0.1, 0.3, 0.6, 2.0), -0.0063312374004, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp4(0.1, 0.5, 0.4, 2.0), -0.02708213353912, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp4(0.1, 0.7, 0.2, 2.0), -0.01832140128097, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp4(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp4(0.3, 0.1, 0.6, 2.0), 0.00470835388918, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp4(0.3, 0.3, 0.4, 2.0), -0.00072128156054, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp4(0.3, 0.5, 0.2, 2.0), -0.00636759654607, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp4(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp4(0.5, 0.1, 0.4, 2.0), 0.0285246966602, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp4(0.5, 0.3, 0.2, 2.0), 0.00630748974936, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp4(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp4(0.7, 0.1, 0.2, 2.0), 0.01970385760533, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp4(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp4(0.9, 0.0, 0.1, 2.0), 0.00917920738853, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp4(0.9, 0.1, 0.0, 2.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde1(0.1, 0.1, 0.8, 2.0), 0.00041363, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde1(0.1, 0.3, 0.6, 2.0), 0.00698072275599, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde1(0.1, 0.5, 0.4, 2.0), 0.01446084829307, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde1(0.1, 0.7, 0.2, 2.0), 0.01481573657787, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde1(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde1(0.3, 0.1, 0.6, 2.0), -0.00589880041518, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde1(0.3, 0.3, 0.4, 2.0), 0.00026591, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde1(0.3, 0.5, 0.2, 2.0), 0.01028213500064, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde1(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde1(0.5, 0.1, 0.4, 2.0), -0.01416031430952, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde1(0.5, 0.3, 0.2, 2.0), -0.0111837369513, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde1(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde1(0.7, 0.1, 0.2, 2.0), -0.01523648415485, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde1(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde1(0.9, 0.0, 0.1, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde1(0.9, 0.1, 0.0, 2.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde2(0.1, 0.1, 0.8, 2.0), 0.00192341749477, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde2(0.1, 0.3, 0.6, 2.0), 0.0063312374004, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde2(0.1, 0.5, 0.4, 2.0), 0.02708213353912, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde2(0.1, 0.7, 0.2, 2.0), 0.01832140128097, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde2(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde2(0.3, 0.1, 0.6, 2.0), -0.00470835388918, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde2(0.3, 0.3, 0.4, 2.0), 0.00072128156054, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde2(0.3, 0.5, 0.2, 2.0), 0.00636759654607, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde2(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde2(0.5, 0.1, 0.4, 2.0), -0.0285246966602, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde2(0.5, 0.3, 0.2, 2.0), -0.00630748974936, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde2(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde2(0.7, 0.1, 0.2, 2.0), -0.01970385760533, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde2(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde2(0.9, 0.0, 0.1, 2.0), -0.00917920738853, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde2(0.9, 0.1, 0.0, 2.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde3(0.1, 0.1, 0.8, 2.0), -0.00041363, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde3(0.1, 0.3, 0.6, 2.0), -0.00698072275599, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde3(0.1, 0.5, 0.4, 2.0), -0.01446084829307, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde3(0.1, 0.7, 0.2, 2.0), -0.01481573657787, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde3(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde3(0.3, 0.1, 0.6, 2.0), 0.00589880041518, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde3(0.3, 0.3, 0.4, 2.0), -0.00026591, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde3(0.3, 0.5, 0.2, 2.0), -0.01028213500064, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde3(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde3(0.5, 0.1, 0.4, 2.0), 0.01416031430952, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde3(0.5, 0.3, 0.2, 2.0), 0.0111837369513, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde3(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde3(0.7, 0.1, 0.2, 2.0), 0.01523648415485, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde3(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde3(0.9, 0.0, 0.1, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde3(0.9, 0.1, 0.0, 2.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde4(0.1, 0.1, 0.8, 2.0), 0.00192341749477, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde4(0.1, 0.3, 0.6, 2.0), 0.0063312374004, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde4(0.1, 0.5, 0.4, 2.0), 0.02708213353912, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde4(0.1, 0.7, 0.2, 2.0), 0.01832140128097, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde4(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde4(0.3, 0.1, 0.6, 2.0), -0.00470835388918, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde4(0.3, 0.3, 0.4, 2.0), 0.00072128156054, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde4(0.3, 0.5, 0.2, 2.0), 0.00636759654607, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde4(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde4(0.5, 0.1, 0.4, 2.0), -0.0285246966602, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde4(0.5, 0.3, 0.2, 2.0), -0.00630748974936, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde4(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde4(0.7, 0.1, 0.2, 2.0), -0.01970385760533, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde4(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde4(0.9, 0.0, 0.1, 2.0), -0.00917920738853, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde4(0.9, 0.1, 0.0, 2.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4perp(0.1, 0.1, 0.8, 2.0), -0.00096170874738, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4perp(0.1, 0.3, 0.6, 2.0), -0.00162288351121, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4perp(0.1, 0.5, 0.4, 2.0), -0.00120213593423, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4perp(0.1, 0.7, 0.2, 2.0), -0.000413631, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4perp(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4perp(0.3, 0.1, 0.6, 2.0), -0.00162288351121, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4perp(0.3, 0.3, 0.4, 2.0), -0.00216384468162, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4perp(0.3, 0.5, 0.2, 2.0), -0.00090160195067, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4perp(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4perp(0.5, 0.1, 0.4, 2.0), -0.00120213593423, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4perp(0.5, 0.3, 0.2, 2.0), -0.00090160195067, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4perp(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4perp(0.7, 0.1, 0.2, 2.0), -0.000413631, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4perp(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4perp(0.9, 0.0, 0.1, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4perp(0.9, 0.1, 0.0, 2.0), 0.0, eps);
            }
        }
} anti_kstar_lcdas_test;

class KStarLCDAsTest : public TestCase
{
    public:
        KStarLCDAsTest() :
            TestCase("kstar_lcdas_test")
        {
        }

        virtual void
        run() const
        {
            static const double eps         = 1.0e-5;
            Parameters          p           = Parameters::Defaults();
            // switch up and strange mass and flip sign of odd parameters
            p["QCD::alpha_s(MZ)"]           = 0.1176;
            p["mass::s(2GeV)"]              = 0.0032;
            p["mass::u(2GeV)"]              = 0.095;
            p["mass::d(2GeV)"]              = 0.095;
            p["K^*::a1para@1GeV"]           = -0.03;
            p["K^*::a2para@1GeV"]           = 0.11;
            p["K^*::a3para@1GeV"]           = -0.21;
            p["K^*::a4para@1GeV"]           = 0.14;
            p["K^*::a1perp@1GeV"]           = -0.04;
            p["K^*::a2perp@1GeV"]           = 0.10;
            p["K^*::a3perp@1GeV"]           = -0.15;
            p["K^*::a4perp@1GeV"]           = 0.19;
            p["K^*::fperp@1GeV"]            = 0.159;
            p["K^*::zeta3para@1GeV"]        = 0.023;
            p["K^*::lambda3paratilde@1GeV"] = -0.035;
            p["K^*::omega3paratilde@1GeV"]  = -0.07;
            p["K^*::kappa3para@1GeV"]       = -0.000;
            p["K^*::omega3para@1GeV"]       = 0.1;
            p["K^*::lambda3para@1GeV"]      = 0.008;
            p["K^*::kappa3perp@1GeV"]       = -0.003;
            p["K^*::omega3perp@1GeV"]       = 0.3;
            p["K^*::lambda3perp@1GeV"]      = 0.025;
            p["K^*::zeta4para@1GeV"]        = 0.02;
            p["K^*::omega4paratilde@1GeV"]  = -0.02;
            p["K^*::zeta4perp@1GeV"]        = -0.01;
            p["K^*::zeta4perptilde@1GeV"]   = -0.05;
            p["K^*::fpara"]                 = 0.204;
            p["mass::K_u^*"]                = 0.89166;

            /* Diagnostics */
            {
                KStarLCDAs                                          kstar(p, Options{});
                Diagnostics                                         diagnostics = kstar.diagnostics();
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
                KStarLCDAs kstar(p, Options{});

                // coefficients at mu = 1.0 GeV, and 2.0 GeV
                TEST_CHECK_NEARLY_EQUAL(kstar.a1para(1.0), 0.03000, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.a1para(2.0), 0.0251085, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.a2para(1.0), 0.11000, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.a2para(2.0), 0.083248, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.a3para(1.0), 0.21000, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.a3para(2.0), 0.1479856, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.a4para(1.0), 0.14000, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.a4para(2.0), 0.0933092, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.a1perp(1.0), 0.04000, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.a1perp(2.0), 0.0350014, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.a2perp(1.0), 0.10000, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.a2perp(2.0), 0.0800175, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.a3perp(1.0), 0.15000, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.a3perp(2.0), 0.1122617, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.a4perp(1.0), 0.19000, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.a4perp(2.0), 0.1347901, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.fperp(1.0), 0.15900, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.fperp(2.0), 0.1487142, eps);

                // phipara LCDA at various u values for mu = 1.0
                TEST_CHECK_NEARLY_EQUAL(kstar.phi2para(0.1, 1.0), 0.45242, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi2para(0.3, 1.0), 1.43819, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi2para(0.5, 1.0), 1.64625, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi2para(0.7, 1.0), 0.53401, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi2para(0.9, 1.0), 1.20151, eps);

                // phipara LCDA at various u values for mu = 2.0
                TEST_CHECK_NEARLY_EQUAL(kstar.phi2para(0.1, 2.0), 0.479894, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi2para(0.3, 2.0), 1.3862906, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi2para(0.5, 2.0), 1.5751241, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi2para(0.7, 2.0), 0.7610958, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi2para(0.9, 2.0), 1.0180327, eps);

                // phiperp LCDA at various u values for mu = 1.0
                TEST_CHECK_NEARLY_EQUAL(kstar.phi2perp(0.1, 1.0), 0.55003, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi2perp(0.3, 1.0), 1.20175, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi2perp(0.5, 1.0), 1.80938, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi2perp(0.7, 1.0), 0.61207, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi2perp(0.9, 1.0), 1.13323, eps);

                // phiperp LCDA at various u values for mu = 2.0
                TEST_CHECK_NEARLY_EQUAL(kstar.phi2perp(0.1, 2.0), 0.545372, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi2perp(0.3, 2.0), 1.2190972, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi2perp(0.5, 2.0), 1.699058, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi2perp(0.7, 2.0), 0.7930627, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi2perp(0.9, 2.0), 0.9949424, eps);
            }

            /* Twist 3 */
            {
                KStarLCDAs kstar(p, Options{});

                // parameters at mu = 1.0, 2.0, 3.0, 4.0, 5.0 GeV
                TEST_CHECK_NEARLY_EQUAL(kstar.zeta3para(1.0), 0.0230000, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.zeta3para(2.0), 0.0158706, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.zeta3para(3.0), 0.0136491, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.zeta3para(4.0), 0.0124656, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.zeta3para(5.0), 0.0117048, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.lambda3paratilde(1.0), 0.035, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.lambda3paratilde(2.0), 0.0191807, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.lambda3paratilde(3.0), 0.0147688, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.lambda3paratilde(4.0), 0.0125432, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.lambda3paratilde(5.0), 0.0111633, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.omega3paratilde(1.0), -0.07, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.omega3paratilde(2.0), -0.0374757, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.omega3paratilde(3.0), -0.0290208, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.omega3paratilde(4.0), -0.0248717, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.omega3paratilde(5.0), -0.0223401, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.kappa3para(1.0), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.kappa3para(2.0), -0.000838394, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.kappa3para(3.0), -0.001026, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.kappa3para(4.0), -0.0011074, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.kappa3para(5.0), -0.00115152, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.omega3para(1.0), 0.1, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.omega3para(2.0), 0.0669109, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.omega3para(3.0), 0.0566504, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.omega3para(4.0), 0.051215, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.omega3para(5.0), 0.0477365, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.lambda3para(1.0), -0.008, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.lambda3para(2.0), -0.00480286, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.lambda3para(3.0), -0.0038971, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.lambda3para(4.0), -0.00343509, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.lambda3para(5.0), -0.00314918, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.kappa3perp(1.0), +0.003, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.kappa3perp(2.0), -0.000859342, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.kappa3perp(3.0), -0.00206958, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.kappa3perp(4.0), -0.00271109, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.kappa3perp(5.0), -0.00313076, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.omega3perp(1.0), 0.3, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.omega3perp(2.0), 0.2237507, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.omega3perp(3.0), 0.1988605, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.omega3perp(4.0), 0.1853155, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.omega3perp(5.0), 0.1764889, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.lambda3perp(1.0), -0.025, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.lambda3perp(2.0), -0.0159923, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.lambda3perp(3.0), -0.0133637, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.lambda3perp(4.0), -0.012004, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.lambda3perp(5.0), -0.011146, eps);

                // two particle LCDAs at scale mu = 1.0 GeV
                TEST_CHECK_NEARLY_EQUAL(kstar.psi3para(0.1, 1.0), 0.4840698, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.psi3para(0.3, 1.0), 0.9361061, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.psi3para(0.5, 1.0), 1.0378511, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.psi3para(0.7, 1.0), 1.0755055, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.psi3para(0.9, 1.0), 0.676721, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.phi3para(0.1, 1.0), 1.3575935, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi3para(0.3, 1.0), 0.5217356, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi3para(0.5, 1.0), 0.7922034, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi3para(0.7, 1.0), 0.3548761, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi3para(0.9, 1.0), 1.5398008, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.psi3perp(0.1, 1.0), 0.5028644, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.psi3perp(0.3, 1.0), 1.0491689, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.psi3perp(0.5, 1.0), 1.1474041, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.psi3perp(0.7, 1.0), 1.146821, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.psi3perp(0.9, 1.0), 0.7306137, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.phi3perp(0.1, 1.0), 1.103457, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi3perp(0.3, 1.0), 0.8437251, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi3perp(0.5, 1.0), 0.8826246, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi3perp(0.7, 1.0), 0.7385794, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi3perp(0.9, 1.0), 1.3196585, eps);

                // two particle LCDAs at scale mu = 2.0 GeV
                TEST_CHECK_NEARLY_EQUAL(kstar.psi3para(0.1, 2.0), 0.4906833, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.psi3para(0.3, 2.0), 0.9994302, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.psi3para(0.5, 2.0), 1.1332873, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.psi3para(0.7, 2.0), 1.1052, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.psi3para(0.9, 2.0), 0.6350518, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.phi3para(0.1, 2.0), 1.4629687, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi3para(0.3, 2.0), 0.5058247, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi3para(0.5, 2.0), 0.6178463, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi3para(0.7, 2.0), 0.4144625, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi3para(0.9, 2.0), 1.6265914, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.psi3perp(0.1, 2.0), 0.5091872, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.psi3perp(0.3, 2.0), 1.1048427, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.psi3perp(0.5, 2.0), 1.2565933, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.psi3perp(0.7, 2.0), 1.184279, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.psi3perp(0.9, 2.0), 0.6655158, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.phi3perp(0.1, 2.0), 1.1384864, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi3perp(0.3, 2.0), 0.8419079, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi3perp(0.5, 2.0), 0.8353464, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi3perp(0.7, 2.0), 0.796055, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi3perp(0.9, 2.0), 1.3005551, eps);

                // three particle LCDA scale mu = 1.0 GeV
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3para(0.1, 0.1, 0.8, 1.0), -0.0239616, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3para(0.1, 0.3, 0.6, 1.0), -0.0964224, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3para(0.1, 0.5, 0.4, 1.0), -0.112896, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3para(0.1, 0.7, 0.2, 1.0), -0.0540288, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3para(0.1, 0.9, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3para(0.3, 0.1, 0.6, 1.0), 0.0590976, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3para(0.3, 0.3, 0.4, 1.0), 0.0041472, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3para(0.3, 0.5, 0.2, 1.0), -0.029376, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3para(0.3, 0.7, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3para(0.5, 0.1, 0.4, 1.0), 0.117504, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3para(0.5, 0.3, 0.2, 1.0), 0.057024, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3para(0.5, 0.5, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3para(0.7, 0.1, 0.2, 1.0), 0.0669312, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3para(0.7, 0.3, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3para(0.9, 0.0, 0.1, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3para(0.9, 0.1, 0.0, 1.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3paratilde(0.1, 0.1, 0.8, 1.0), -0.156672, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3paratilde(0.1, 0.3, 0.6, 1.0), -0.101088, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3paratilde(0.1, 0.5, 0.4, 1.0), 0.04608, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3paratilde(0.1, 0.7, 0.2, 1.0), 0.058464, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3paratilde(0.1, 0.9, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3paratilde(0.3, 0.1, 0.6, 1.0), -0.046656, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3paratilde(0.3, 0.3, 0.4, 1.0), 0.15552, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3paratilde(0.3, 0.5, 0.2, 1.0), 0.15552, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3paratilde(0.3, 0.7, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3paratilde(0.5, 0.1, 0.4, 1.0), 0.12672, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3paratilde(0.5, 0.3, 0.2, 1.0), 0.18576, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3paratilde(0.5, 0.5, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3paratilde(0.7, 0.1, 0.2, 1.0), 0.1008, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3paratilde(0.7, 0.3, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3paratilde(0.9, 0.0, 0.1, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3paratilde(0.9, 0.1, 0.0, 1.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3perp(0.1, 0.1, 0.8, 1.0), -0.067968, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3perp(0.1, 0.3, 0.6, 1.0), -0.279936, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3perp(0.1, 0.5, 0.4, 1.0), -0.32976, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3perp(0.1, 0.7, 0.2, 1.0), -0.158256, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3perp(0.1, 0.9, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3perp(0.3, 0.1, 0.6, 1.0), 0.186624, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3perp(0.3, 0.3, 0.4, 1.0), 0.028512, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3perp(0.3, 0.5, 0.2, 1.0), -0.07992, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3perp(0.3, 0.7, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3perp(0.5, 0.1, 0.4, 1.0), 0.36144, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3perp(0.5, 0.3, 0.2, 1.0), 0.17928, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3perp(0.5, 0.5, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3perp(0.7, 0.1, 0.2, 1.0), 0.204624, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3perp(0.7, 0.3, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3perp(0.9, 0.0, 0.1, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3perp(0.9, 0.1, 0.0, 1.0), 0.0, eps);

                // three particle LCDA scale mu = 2.0 GeV
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3para(0.1, 0.1, 0.8, 2.0), -0.01630696051809, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3para(0.1, 0.3, 0.6, 2.0), -0.0664891210481, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3para(0.1, 0.5, 0.4, 2.0), -0.07811870090514, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3para(0.1, 0.7, 0.2, 2.0), -0.03744517036186, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3para(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3para(0.3, 0.1, 0.6, 2.0), 0.03757076440826, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3para(0.3, 0.3, 0.4, 2.0), -0.00186714768743, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3para(0.3, 0.5, 0.2, 2.0), -0.02242860329967, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3para(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3para(0.5, 0.1, 0.4, 2.0), 0.07604409236355, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3para(0.5, 0.3, 0.2, 2.0), 0.03538244417609, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3para(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3para(0.7, 0.1, 0.2, 2.0), 0.0434902961042, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3para(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3para(0.9, 0.0, 0.1, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3para(0.9, 0.1, 0.0, 2.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3paratilde(0.1, 0.1, 0.8, 2.0), -0.07568139136775, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3paratilde(0.1, 0.3, 0.6, 2.0), -0.040633365748, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3paratilde(0.1, 0.5, 0.4, 2.0), 0.03440416032376, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3paratilde(0.1, 0.7, 0.2, 2.0), 0.03461748853167, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3paratilde(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3paratilde(0.3, 0.1, 0.6, 2.0), -0.01080346490322, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3paratilde(0.3, 0.3, 0.4, 2.0), 0.10170068970915, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3paratilde(0.3, 0.5, 0.2, 2.0), 0.09075249970386, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3paratilde(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3paratilde(0.5, 0.1, 0.4, 2.0), 0.07859660601973, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3paratilde(0.5, 0.3, 0.2, 2.0), 0.10732466683984, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3paratilde(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3paratilde(0.7, 0.1, 0.2, 2.0), 0.05781852252205, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3paratilde(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3paratilde(0.9, 0.0, 0.1, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3paratilde(0.9, 0.1, 0.0, 2.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3perp(0.1, 0.1, 0.8, 2.0), -0.0498990451041, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3perp(0.1, 0.3, 0.6, 2.0), -0.21466866073939, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3perp(0.1, 0.5, 0.4, 2.0), -0.2556538391597, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3perp(0.1, 0.7, 0.2, 2.0), -0.12330284944232, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3perp(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3perp(0.3, 0.1, 0.6, 2.0), 0.13330846884362, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3perp(0.3, 0.3, 0.4, 2.0), 0.00379259562321, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3perp(0.3, 0.5, 0.2, 2.0), -0.070899764116, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3perp(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3perp(0.5, 0.1, 0.4, 2.0), 0.25986783429661, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3perp(0.5, 0.3, 0.2, 2.0), 0.12242086343011, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3perp(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3perp(0.7, 0.1, 0.2, 2.0), 0.14734602912224, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3perp(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3perp(0.9, 0.0, 0.1, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi3perp(0.9, 0.1, 0.0, 2.0), 0.0, eps);
            }

            /* Twist 4 */
            {
                KStarLCDAs kstar(p, Options{});

                // parameters at mu = 1.0, 2.0, 3.0, 4.0, 5.0 GeV
                TEST_CHECK_NEARLY_EQUAL(kstar.zeta4para(1.0), 0.02, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.zeta4para(2.0), 0.0167390223873, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.zeta4para(3.0), 0.01555721433863, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.zeta4para(4.0), 0.0148832199975, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.zeta4para(5.0), 0.0144234133365, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.omega4paratilde(1.0), -0.02, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.omega4paratilde(2.0), -0.0121114372815, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.omega4paratilde(3.0), -0.00985487676409, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.omega4paratilde(4.0), -0.00869955155105, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.omega4paratilde(5.0), -0.00797557533902, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.zeta4perp(1.0), -0.01, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.zeta4perp(2.0), -0.00851820315553, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.zeta4perp(3.0), -0.00793305224772, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.zeta4perp(4.0), -0.00758918252244, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.zeta4perp(5.0), -0.00735704457335, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.zeta4perptilde(1.0), -0.05, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.zeta4perptilde(2.0), -0.03714639573048, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.zeta4perptilde(3.0), -0.03288361430391, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.zeta4perptilde(4.0), -0.03054892901551, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.zeta4perptilde(5.0), -0.02902176221093, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.kappa4para(1.0), -0.02098264810483, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.kappa4para(2.0), -0.01729946383623, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.kappa4para(3.0), -0.0159319119233, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.kappa4para(4.0), -0.01514690916423, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.kappa4para(5.0), -0.01461406976028, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.kappa4perp(1.0), 0.01350886929523, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.kappa4perp(2.0), 0.01279856121688, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.kappa4perp(3.0), 0.0124292863677, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.kappa4perp(4.0), 0.01219169623225, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.kappa4perp(5.0), 0.0120230135481, eps);

                // Three-particle LCDAs at mu = 1 GeV
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4para(0.1, 0.1, 0.8, 1.0), -0.00028224, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4para(0.1, 0.3, 0.6, 1.0), -0.00540288, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4para(0.1, 0.5, 0.4, 1.0), -0.0113008, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4para(0.1, 0.7, 0.2, 1.0), -0.0116189, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4para(0.1, 0.9, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4para(0.3, 0.1, 0.6, 1.0), 0.00467712, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4para(0.3, 0.3, 0.4, 1.0), -0.00018144, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4para(0.3, 0.5, 0.2, 1.0), -0.0080976, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4para(0.3, 0.7, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4para(0.5, 0.1, 0.4, 1.0), 0.0110992, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4para(0.5, 0.3, 0.2, 1.0), 0.0087024, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4para(0.5, 0.5, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4para(0.7, 0.1, 0.2, 1.0), 0.0119011, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4para(0.7, 0.3, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4para(0.9, 0.0, 0.1, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4para(0.9, 0.1, 0.0, 1.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4paratilde(0.1, 0.1, 0.8, 1.0), -0.00928, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4paratilde(0.1, 0.3, 0.6, 1.0), -0.0062136, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4paratilde(0.1, 0.5, 0.4, 1.0), 0.009392, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4paratilde(0.1, 0.7, 0.2, 1.0), 0.0179816, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4paratilde(0.1, 0.9, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4paratilde(0.3, 0.1, 0.6, 1.0), -0.0053064, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4paratilde(0.3, 0.3, 0.4, 1.0), 0.01872, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4paratilde(0.3, 0.5, 0.2, 1.0), 0.040044, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4paratilde(0.3, 0.7, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4paratilde(0.5, 0.1, 0.4, 1.0), 0.011408, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4paratilde(0.5, 0.3, 0.2, 1.0), 0.041556, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4paratilde(0.5, 0.5, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4paratilde(0.7, 0.1, 0.2, 1.0), 0.0200984, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4paratilde(0.7, 0.3, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4paratilde(0.9, 0.0, 0.1, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4paratilde(0.9, 0.1, 0.0, 1.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4para(0.1, 0.1, 0.8, 1.0), 0.00129024, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4para(0.1, 0.3, 0.6, 1.0), 0.00486432, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4para(0.1, 0.5, 0.4, 1.0), 0.0212762, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4para(0.1, 0.7, 0.2, 1.0), 0.0144163, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4para(0.1, 0.9, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4para(0.3, 0.1, 0.6, 1.0), -0.00377568, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4para(0.3, 0.3, 0.4, 1.0), 0.00048384, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4para(0.3, 0.5, 0.2, 1.0), 0.00498016, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4para(0.3, 0.7, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4para(0.5, 0.1, 0.4, 1.0), -0.0222438, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4para(0.5, 0.3, 0.2, 1.0), -0.00493984, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4para(0.5, 0.5, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4para(0.7, 0.1, 0.2, 1.0), -0.0153437, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4para(0.7, 0.3, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4para(0.9, 0.0, 0.1, 1.0), -0.00713484, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4para(0.9, 0.1, 0.0, 1.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4paratilde(0.1, 0.1, 0.8, 1.0), -0.02816, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4paratilde(0.1, 0.3, 0.6, 1.0), 0.00809568, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4paratilde(0.1, 0.5, 0.4, 1.0), 0.031511, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4paratilde(0.1, 0.7, 0.2, 1.0), 0.0191747, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4paratilde(0.1, 0.9, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4paratilde(0.3, 0.1, 0.6, 1.0), 0.00918432, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4paratilde(0.3, 0.3, 0.4, 1.0), 0.03264, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4paratilde(0.3, 0.5, 0.2, 1.0), 0.0196182, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4paratilde(0.3, 0.7, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4paratilde(0.5, 0.1, 0.4, 1.0), 0.033769, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4paratilde(0.5, 0.3, 0.2, 1.0), 0.0200618, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4paratilde(0.5, 0.5, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4paratilde(0.7, 0.1, 0.2, 1.0), 0.0205053, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4paratilde(0.7, 0.3, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4paratilde(0.9, 0.0, 0.1, 1.0), 0.00713484, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4paratilde(0.9, 0.1, 0.0, 1.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4para(0.1, 0.1, 0.8, 1.0), 0.000516096, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4para(0.1, 0.3, 0.6, 1.0), 0.000653184, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4para(0.1, 0.5, 0.4, 1.0), 0.00032256, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4para(0.1, 0.7, 0.2, 1.0), 0.000056448, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4para(0.1, 0.9, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4para(0.3, 0.1, 0.6, 1.0), 0.000653184, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4para(0.3, 0.3, 0.4, 1.0), 0.000580608, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4para(0.3, 0.5, 0.2, 1.0), 0.00012096, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4para(0.3, 0.7, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4para(0.5, 0.1, 0.4, 1.0), 0.00032256, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4para(0.5, 0.3, 0.2, 1.0), 0.00012096, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4para(0.5, 0.5, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4para(0.7, 0.1, 0.2, 1.0), 0.000056448, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4para(0.7, 0.3, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4para(0.9, 0.0, 0.1, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4para(0.9, 0.1, 0.0, 1.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perp(0.1, 0.1, 0.8, 1.0), 0.04224, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perp(0.1, 0.3, 0.6, 1.0), -0.0118714, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perp(0.1, 0.5, 0.4, 1.0), -0.0467021, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perp(0.1, 0.7, 0.2, 1.0), -0.0284294, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perp(0.1, 0.9, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perp(0.3, 0.1, 0.6, 1.0), -0.0140486, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perp(0.3, 0.3, 0.4, 1.0), -0.04896, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perp(0.3, 0.5, 0.2, 1.0), -0.0293165, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perp(0.3, 0.7, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perp(0.5, 0.1, 0.4, 1.0), -0.0512179, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perp(0.5, 0.3, 0.2, 1.0), -0.0302035, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perp(0.5, 0.5, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perp(0.7, 0.1, 0.2, 1.0), -0.0310906, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perp(0.7, 0.3, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perp(0.9, 0.0, 0.1, 1.0), -0.0108497, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perp(0.9, 0.1, 0.0, 1.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perptilde(0.1, 0.1, 0.8, 1.0), -0.04224, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perptilde(0.1, 0.3, 0.6, 1.0), 0.0118714, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perptilde(0.1, 0.5, 0.4, 1.0), 0.0467021, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perptilde(0.1, 0.7, 0.2, 1.0), 0.0284294, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perptilde(0.1, 0.9, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perptilde(0.3, 0.1, 0.6, 1.0), 0.0140486, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perptilde(0.3, 0.3, 0.4, 1.0), 0.04896, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perptilde(0.3, 0.5, 0.2, 1.0), 0.0293165, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perptilde(0.3, 0.7, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perptilde(0.5, 0.1, 0.4, 1.0), 0.0512179, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perptilde(0.5, 0.3, 0.2, 1.0), 0.0302035, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perptilde(0.5, 0.5, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perptilde(0.7, 0.1, 0.2, 1.0), 0.0310906, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perptilde(0.7, 0.3, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perptilde(0.9, 0.0, 0.1, 1.0), 0.0108497, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perptilde(0.9, 0.1, 0.0, 1.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp1(0.1, 0.1, 0.8, 1.0), 0.00056448, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp1(0.1, 0.3, 0.6, 1.0), 0.00828576, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp1(0.1, 0.5, 0.4, 1.0), 0.0170016, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp1(0.1, 0.7, 0.2, 1.0), 0.0173578, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp1(0.1, 0.9, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp1(0.3, 0.1, 0.6, 1.0), -0.0068342, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp1(0.3, 0.3, 0.4, 1.0), 0.00036288, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp1(0.3, 0.5, 0.2, 1.0), 0.0119952, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp1(0.3, 0.7, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp1(0.5, 0.1, 0.4, 1.0), -0.0165984, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp1(0.5, 0.3, 0.2, 1.0), -0.0132048, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp1(0.5, 0.5, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp1(0.7, 0.1, 0.2, 1.0), -0.0179222, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp1(0.7, 0.3, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp1(0.9, 0.0, 0.1, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp1(0.9, 0.1, 0.0, 1.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp2(0.1, 0.1, 0.8, 1.0), -0.00258048, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp2(0.1, 0.3, 0.6, 1.0), -0.00756864, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp2(0.1, 0.5, 0.4, 1.0), -0.0316723, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp2(0.1, 0.7, 0.2, 1.0), -0.0213926, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp2(0.1, 0.9, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp2(0.3, 0.1, 0.6, 1.0), 0.00539136, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp2(0.3, 0.3, 0.4, 1.0), -0.0009677, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp2(0.3, 0.5, 0.2, 1.0), -0.0074803, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp2(0.3, 0.7, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp2(0.5, 0.1, 0.4, 1.0), 0.0336077, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp2(0.5, 0.3, 0.2, 1.0), 0.00739968, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp2(0.5, 0.5, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp2(0.7, 0.1, 0.2, 1.0), 0.0232474, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp2(0.7, 0.3, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp2(0.9, 0.0, 0.1, 1.0), 0.0108497, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp2(0.9, 0.1, 0.0, 1.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp3(0.1, 0.1, 0.8, 1.0), -0.00056448, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp3(0.1, 0.3, 0.6, 1.0), -0.00828576, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp3(0.1, 0.5, 0.4, 1.0), -0.0170016, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp3(0.1, 0.7, 0.2, 1.0), -0.0173578, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp3(0.1, 0.9, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp3(0.3, 0.1, 0.6, 1.0), 0.00683424, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp3(0.3, 0.3, 0.4, 1.0), -0.00036288, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp3(0.3, 0.5, 0.2, 1.0), -0.0119952, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp3(0.3, 0.7, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp3(0.5, 0.1, 0.4, 1.0), 0.0165984, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp3(0.5, 0.3, 0.2, 1.0), 0.0132048, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp3(0.5, 0.5, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp3(0.7, 0.1, 0.2, 1.0), 0.0179222, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp3(0.7, 0.3, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp3(0.9, 0.0, 0.1, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp3(0.9, 0.1, 0.0, 1.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp4(0.1, 0.1, 0.8, 1.0), -0.00258048, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp4(0.1, 0.3, 0.6, 1.0), -0.00756864, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp4(0.1, 0.5, 0.4, 1.0), -0.0316723, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp4(0.1, 0.7, 0.2, 1.0), -0.0213926, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp4(0.1, 0.9, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp4(0.3, 0.1, 0.6, 1.0), 0.00539136, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp4(0.3, 0.3, 0.4, 1.0), -0.00096768, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp4(0.3, 0.5, 0.2, 1.0), -0.00748032, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp4(0.3, 0.7, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp4(0.5, 0.1, 0.4, 1.0), 0.0336077, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp4(0.5, 0.3, 0.2, 1.0), 0.00739968, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp4(0.5, 0.5, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp4(0.7, 0.1, 0.2, 1.0), 0.0232474, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp4(0.7, 0.3, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp4(0.9, 0.0, 0.1, 1.0), 0.0108497, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp4(0.9, 0.1, 0.0, 1.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde1(0.1, 0.1, 0.8, 1.0), 0.00056448, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde1(0.1, 0.3, 0.6, 1.0), 0.00828576, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde1(0.1, 0.5, 0.4, 1.0), 0.0170016, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde1(0.1, 0.7, 0.2, 1.0), 0.0173578, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde1(0.1, 0.9, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde1(0.3, 0.1, 0.6, 1.0), -0.00683424, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde1(0.3, 0.3, 0.4, 1.0), 0.00036288, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde1(0.3, 0.5, 0.2, 1.0), 0.0119952, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde1(0.3, 0.7, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde1(0.5, 0.1, 0.4, 1.0), -0.0165984, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde1(0.5, 0.3, 0.2, 1.0), -0.0132048, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde1(0.5, 0.5, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde1(0.7, 0.1, 0.2, 1.0), -0.0179222, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde1(0.7, 0.3, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde1(0.9, 0.0, 0.1, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde1(0.9, 0.1, 0.0, 1.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde2(0.1, 0.1, 0.8, 1.0), 0.00258048, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde2(0.1, 0.3, 0.6, 1.0), 0.00756864, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde2(0.1, 0.5, 0.4, 1.0), 0.0316723, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde2(0.1, 0.7, 0.2, 1.0), 0.0213926, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde2(0.1, 0.9, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde2(0.3, 0.1, 0.6, 1.0), -0.00539136, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde2(0.3, 0.3, 0.4, 1.0), 0.00096768, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde2(0.3, 0.5, 0.2, 1.0), 0.00748032, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde2(0.3, 0.7, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde2(0.5, 0.1, 0.4, 1.0), -0.0336077, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde2(0.5, 0.3, 0.2, 1.0), -0.00739968, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde2(0.5, 0.5, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde2(0.7, 0.1, 0.2, 1.0), -0.0232474, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde2(0.7, 0.3, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde2(0.9, 0.0, 0.1, 1.0), -0.0108497, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde2(0.9, 0.1, 0.0, 1.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde3(0.1, 0.1, 0.8, 1.0), -0.00056448, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde3(0.1, 0.3, 0.6, 1.0), -0.00828576, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde3(0.1, 0.5, 0.4, 1.0), -0.0170016, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde3(0.1, 0.7, 0.2, 1.0), -0.0173578, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde3(0.1, 0.9, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde3(0.3, 0.1, 0.6, 1.0), 0.0068342, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde3(0.3, 0.3, 0.4, 1.0), -0.00036288, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde3(0.3, 0.5, 0.2, 1.0), -0.0119952, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde3(0.3, 0.7, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde3(0.5, 0.1, 0.4, 1.0), 0.0165984, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde3(0.5, 0.3, 0.2, 1.0), 0.0132048, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde3(0.5, 0.5, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde3(0.7, 0.1, 0.2, 1.0), 0.0179222, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde3(0.7, 0.3, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde3(0.9, 0.0, 0.1, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde3(0.9, 0.1, 0.0, 1.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde4(0.1, 0.1, 0.8, 1.0), 0.00258048, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde4(0.1, 0.3, 0.6, 1.0), 0.00756864, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde4(0.1, 0.5, 0.4, 1.0), 0.0316723, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde4(0.1, 0.7, 0.2, 1.0), 0.0213926, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde4(0.1, 0.9, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde4(0.3, 0.1, 0.6, 1.0), -0.00539136, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde4(0.3, 0.3, 0.4, 1.0), 0.0009677, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde4(0.3, 0.5, 0.2, 1.0), 0.0074803, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde4(0.3, 0.7, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde4(0.5, 0.1, 0.4, 1.0), -0.0336077, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde4(0.5, 0.3, 0.2, 1.0), -0.00739968, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde4(0.5, 0.5, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde4(0.7, 0.1, 0.2, 1.0), -0.0232474, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde4(0.7, 0.3, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde4(0.9, 0.0, 0.1, 1.0), -0.0108497, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde4(0.9, 0.1, 0.0, 1.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4perp(0.1, 0.1, 0.8, 1.0), -0.00129024, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4perp(0.1, 0.3, 0.6, 1.0), -0.00217728, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4perp(0.1, 0.5, 0.4, 1.0), -0.0016128, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4perp(0.1, 0.7, 0.2, 1.0), -0.00056448, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4perp(0.1, 0.9, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4perp(0.3, 0.1, 0.6, 1.0), -0.00217728, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4perp(0.3, 0.3, 0.4, 1.0), -0.00290304, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4perp(0.3, 0.5, 0.2, 1.0), -0.0012096, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4perp(0.3, 0.7, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4perp(0.5, 0.1, 0.4, 1.0), -0.0016128, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4perp(0.5, 0.3, 0.2, 1.0), -0.0012096, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4perp(0.5, 0.5, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4perp(0.7, 0.1, 0.2, 1.0), -0.00056448, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4perp(0.7, 0.3, 0.0, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4perp(0.9, 0.0, 0.1, 1.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4perp(0.9, 0.1, 0.0, 1.0), 0.0, eps);

                // Three-particle LCDAs at mu = 2 GeV
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4para(0.1, 0.1, 0.8, 2.0), -0.00019379, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4para(0.1, 0.3, 0.6, 2.0), -0.0044724264281, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4para(0.1, 0.5, 0.4, 2.0), -0.00944446164425, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4para(0.1, 0.7, 0.2, 2.0), -0.00974369241342, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4para(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4para(0.3, 0.1, 0.6, 2.0), 0.0039640408551, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4para(0.3, 0.3, 0.4, 2.0), -0.00012458, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4para(0.3, 0.5, 0.2, 2.0), -0.00681856208058, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4para(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4para(0.5, 0.1, 0.4, 2.0), 0.00930324342952, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4para(0.5, 0.3, 0.2, 2.0), 0.00724221672475, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4para(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4para(0.7, 0.1, 0.2, 2.0), 0.00994139791404, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4para(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4para(0.9, 0.0, 0.1, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4para(0.9, 0.1, 0.0, 2.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4paratilde(0.1, 0.1, 0.8, 2.0), -0.0077669063877, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4paratilde(0.1, 0.3, 0.6, 2.0), -0.00513857943067, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4paratilde(0.1, 0.5, 0.4, 2.0), 0.00799820056778, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4paratilde(0.1, 0.7, 0.2, 2.0), 0.0151941536854, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4paratilde(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4paratilde(0.3, 0.1, 0.6, 2.0), -0.00450309746441, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4paratilde(0.3, 0.3, 0.4, 2.0), 0.0156677249545, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4paratilde(0.3, 0.5, 0.2, 2.0), 0.03360643620028, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4paratilde(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4paratilde(0.5, 0.1, 0.4, 2.0), 0.009410382715, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4paratilde(0.5, 0.3, 0.2, 2.0), 0.03466483025624, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4paratilde(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4paratilde(0.7, 0.1, 0.2, 2.0), 0.01667694494, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4paratilde(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4paratilde(0.9, 0.0, 0.1, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4paratilde(0.9, 0.1, 0.0, 2.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4para(0.1, 0.1, 0.8, 2.0), 0.00090379657423, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4para(0.1, 0.3, 0.6, 2.0), 0.0039969180154, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4para(0.1, 0.5, 0.4, 2.0), 0.01787313264204, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4para(0.1, 0.7, 0.2, 2.0), 0.01212903076228, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4para(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4para(0.3, 0.1, 0.6, 2.0), -0.0032343396559, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4para(0.3, 0.3, 0.4, 2.0), 0.000332212, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4para(0.3, 0.5, 0.2, 2.0), 0.00416539937352, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4para(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4para(0.5, 0.1, 0.4, 2.0), -0.01855098007271, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4para(0.5, 0.3, 0.2, 2.0), -0.00413715573058, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4para(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4para(0.7, 0.1, 0.2, 2.0), -0.01277863455001, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4para(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4para(0.9, 0.0, 0.1, 2.0), -0.00593127729549, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4para(0.9, 0.1, 0.0, 2.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4paratilde(0.1, 0.1, 0.8, 2.0), -0.02356854352131, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4paratilde(0.1, 0.3, 0.6, 2.0), 0.00684996849156, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4paratilde(0.1, 0.5, 0.4, 2.0), 0.02652726253362, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4paratilde(0.1, 0.7, 0.2, 2.0), 0.01613909009961, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4paratilde(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4paratilde(0.3, 0.1, 0.6, 2.0), 0.00761254685106, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4paratilde(0.3, 0.3, 0.4, 2.0), 0.02731808453607, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4paratilde(0.3, 0.5, 0.2, 2.0), 0.016449770172, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4paratilde(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4paratilde(0.5, 0.1, 0.4, 2.0), 0.02809877414439, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4paratilde(0.5, 0.3, 0.2, 2.0), 0.0167604502444, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4paratilde(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4paratilde(0.7, 0.1, 0.2, 2.0), 0.01707113031678, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4paratilde(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4paratilde(0.9, 0.0, 0.1, 2.0), 0.00593127729549, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4paratilde(0.9, 0.1, 0.0, 2.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4para(0.1, 0.1, 0.8, 2.0), 0.00035436, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4para(0.1, 0.3, 0.6, 2.0), 0.000448486, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4para(0.1, 0.5, 0.4, 2.0), 0.000221475, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4para(0.1, 0.7, 0.2, 2.0), 0.0000387581, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4para(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4para(0.3, 0.1, 0.6, 2.0), 0.000448486, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4para(0.3, 0.3, 0.4, 2.0), 0.000398655, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4para(0.3, 0.5, 0.2, 2.0), 0.0000830531, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4para(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4para(0.5, 0.1, 0.4, 2.0), 0.000221475, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4para(0.5, 0.3, 0.2, 2.0), 0.0000830531, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4para(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4para(0.7, 0.1, 0.2, 2.0), 0.0000387581, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4para(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4para(0.9, 0.0, 0.1, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4para(0.9, 0.1, 0.0, 2.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perp(0.1, 0.1, 0.8, 2.0), 0.03596886440572, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perp(0.1, 0.3, 0.6, 2.0), -0.01022814953397, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perp(0.1, 0.5, 0.4, 2.0), -0.04000919835754, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perp(0.1, 0.7, 0.2, 2.0), -0.02435841044513, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perp(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perp(0.3, 0.1, 0.6, 2.0), -0.01185103304518, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perp(0.3, 0.3, 0.4, 2.0), -0.041691183743, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perp(0.3, 0.5, 0.2, 2.0), -0.02501958520895, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perp(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perp(0.5, 0.1, 0.4, 2.0), -0.04337316912846, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perp(0.5, 0.3, 0.2, 2.0), -0.02568075997278, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perp(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perp(0.7, 0.1, 0.2, 2.0), -0.0263419347366, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perp(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perp(0.9, 0.0, 0.1, 2.0), -0.00917920738853, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perp(0.9, 0.1, 0.0, 2.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perptilde(0.1, 0.1, 0.8, 2.0), -0.03596886440572, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perptilde(0.1, 0.3, 0.6, 2.0), 0.01022814953397, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perptilde(0.1, 0.5, 0.4, 2.0), 0.04000919835754, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perptilde(0.1, 0.7, 0.2, 2.0), 0.02435841044513, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perptilde(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perptilde(0.3, 0.1, 0.6, 2.0), 0.01185103304518, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perptilde(0.3, 0.3, 0.4, 2.0), 0.041691183743, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perptilde(0.3, 0.5, 0.2, 2.0), 0.02501958520895, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perptilde(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perptilde(0.5, 0.1, 0.4, 2.0), 0.04337316912846, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perptilde(0.5, 0.3, 0.2, 2.0), 0.02568075997278, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perptilde(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perptilde(0.7, 0.1, 0.2, 2.0), 0.0263419347366, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perptilde(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perptilde(0.9, 0.0, 0.1, 2.0), 0.00917920738853, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Psi4perptilde(0.9, 0.1, 0.0, 2.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp1(0.1, 0.1, 0.8, 2.0), 0.00041363, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp1(0.1, 0.3, 0.6, 2.0), 0.00698072275599, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp1(0.1, 0.5, 0.4, 2.0), 0.01446084829307, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp1(0.1, 0.7, 0.2, 2.0), 0.01481573657787, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp1(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp1(0.3, 0.1, 0.6, 2.0), -0.00589880041518, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp1(0.3, 0.3, 0.4, 2.0), 0.00026591, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp1(0.3, 0.5, 0.2, 2.0), 0.01028213500064, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp1(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp1(0.5, 0.1, 0.4, 2.0), -0.01416031430952, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp1(0.5, 0.3, 0.2, 2.0), -0.0111837369513, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp1(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp1(0.7, 0.1, 0.2, 2.0), -0.01523648415485, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp1(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp1(0.9, 0.0, 0.1, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp1(0.9, 0.1, 0.0, 2.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp2(0.1, 0.1, 0.8, 2.0), -0.00192341749477, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp2(0.1, 0.3, 0.6, 2.0), -0.0063312374004, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp2(0.1, 0.5, 0.4, 2.0), -0.02708213353912, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp2(0.1, 0.7, 0.2, 2.0), -0.01832140128097, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp2(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp2(0.3, 0.1, 0.6, 2.0), 0.00470835388918, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp2(0.3, 0.3, 0.4, 2.0), -0.00072128156054, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp2(0.3, 0.5, 0.2, 2.0), -0.00636759654607, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp2(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp2(0.5, 0.1, 0.4, 2.0), 0.0285246966602, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp2(0.5, 0.3, 0.2, 2.0), 0.00630748974936, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp2(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp2(0.7, 0.1, 0.2, 2.0), 0.01970385760533, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp2(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp2(0.9, 0.0, 0.1, 2.0), 0.00917920738853, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp2(0.9, 0.1, 0.0, 2.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp3(0.1, 0.1, 0.8, 2.0), -0.00041363, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp3(0.1, 0.3, 0.6, 2.0), -0.00698072275599, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp3(0.1, 0.5, 0.4, 2.0), -0.01446084829307, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp3(0.1, 0.7, 0.2, 2.0), -0.01481573657787, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp3(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp3(0.3, 0.1, 0.6, 2.0), 0.00589880041518, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp3(0.3, 0.3, 0.4, 2.0), -0.00026591, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp3(0.3, 0.5, 0.2, 2.0), -0.01028213500064, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp3(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp3(0.5, 0.1, 0.4, 2.0), 0.01416031430952, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp3(0.5, 0.3, 0.2, 2.0), 0.0111837369513, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp3(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp3(0.7, 0.1, 0.2, 2.0), 0.01523648415485, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp3(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp3(0.9, 0.0, 0.1, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp3(0.9, 0.1, 0.0, 2.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp4(0.1, 0.1, 0.8, 2.0), -0.00192341749477, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp4(0.1, 0.3, 0.6, 2.0), -0.0063312374004, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp4(0.1, 0.5, 0.4, 2.0), -0.02708213353912, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp4(0.1, 0.7, 0.2, 2.0), -0.01832140128097, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp4(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp4(0.3, 0.1, 0.6, 2.0), 0.00470835388918, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp4(0.3, 0.3, 0.4, 2.0), -0.00072128156054, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp4(0.3, 0.5, 0.2, 2.0), -0.00636759654607, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp4(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp4(0.5, 0.1, 0.4, 2.0), 0.0285246966602, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp4(0.5, 0.3, 0.2, 2.0), 0.00630748974936, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp4(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp4(0.7, 0.1, 0.2, 2.0), 0.01970385760533, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp4(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp4(0.9, 0.0, 0.1, 2.0), 0.00917920738853, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perp4(0.9, 0.1, 0.0, 2.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde1(0.1, 0.1, 0.8, 2.0), 0.00041363, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde1(0.1, 0.3, 0.6, 2.0), 0.00698072275599, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde1(0.1, 0.5, 0.4, 2.0), 0.01446084829307, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde1(0.1, 0.7, 0.2, 2.0), 0.01481573657787, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde1(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde1(0.3, 0.1, 0.6, 2.0), -0.00589880041518, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde1(0.3, 0.3, 0.4, 2.0), 0.00026591, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde1(0.3, 0.5, 0.2, 2.0), 0.01028213500064, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde1(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde1(0.5, 0.1, 0.4, 2.0), -0.01416031430952, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde1(0.5, 0.3, 0.2, 2.0), -0.0111837369513, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde1(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde1(0.7, 0.1, 0.2, 2.0), -0.01523648415485, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde1(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde1(0.9, 0.0, 0.1, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde1(0.9, 0.1, 0.0, 2.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde2(0.1, 0.1, 0.8, 2.0), 0.00192341749477, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde2(0.1, 0.3, 0.6, 2.0), 0.0063312374004, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde2(0.1, 0.5, 0.4, 2.0), 0.02708213353912, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde2(0.1, 0.7, 0.2, 2.0), 0.01832140128097, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde2(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde2(0.3, 0.1, 0.6, 2.0), -0.00470835388918, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde2(0.3, 0.3, 0.4, 2.0), 0.00072128156054, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde2(0.3, 0.5, 0.2, 2.0), 0.00636759654607, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde2(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde2(0.5, 0.1, 0.4, 2.0), -0.0285246966602, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde2(0.5, 0.3, 0.2, 2.0), -0.00630748974936, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde2(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde2(0.7, 0.1, 0.2, 2.0), -0.01970385760533, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde2(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde2(0.9, 0.0, 0.1, 2.0), -0.00917920738853, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde2(0.9, 0.1, 0.0, 2.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde3(0.1, 0.1, 0.8, 2.0), -0.00041363, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde3(0.1, 0.3, 0.6, 2.0), -0.00698072275599, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde3(0.1, 0.5, 0.4, 2.0), -0.01446084829307, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde3(0.1, 0.7, 0.2, 2.0), -0.01481573657787, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde3(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde3(0.3, 0.1, 0.6, 2.0), 0.00589880041518, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde3(0.3, 0.3, 0.4, 2.0), -0.00026591, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde3(0.3, 0.5, 0.2, 2.0), -0.01028213500064, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde3(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde3(0.5, 0.1, 0.4, 2.0), 0.01416031430952, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde3(0.5, 0.3, 0.2, 2.0), 0.0111837369513, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde3(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde3(0.7, 0.1, 0.2, 2.0), 0.01523648415485, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde3(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde3(0.9, 0.0, 0.1, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde3(0.9, 0.1, 0.0, 2.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde4(0.1, 0.1, 0.8, 2.0), 0.00192341749477, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde4(0.1, 0.3, 0.6, 2.0), 0.0063312374004, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde4(0.1, 0.5, 0.4, 2.0), 0.02708213353912, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde4(0.1, 0.7, 0.2, 2.0), 0.01832140128097, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde4(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde4(0.3, 0.1, 0.6, 2.0), -0.00470835388918, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde4(0.3, 0.3, 0.4, 2.0), 0.00072128156054, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde4(0.3, 0.5, 0.2, 2.0), 0.00636759654607, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde4(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde4(0.5, 0.1, 0.4, 2.0), -0.0285246966602, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde4(0.5, 0.3, 0.2, 2.0), -0.00630748974936, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde4(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde4(0.7, 0.1, 0.2, 2.0), -0.01970385760533, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde4(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde4(0.9, 0.0, 0.1, 2.0), -0.00917920738853, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Phi4perptilde4(0.9, 0.1, 0.0, 2.0), 0.0, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4perp(0.1, 0.1, 0.8, 2.0), -0.00096170874738, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4perp(0.1, 0.3, 0.6, 2.0), -0.00162288351121, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4perp(0.1, 0.5, 0.4, 2.0), -0.00120213593423, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4perp(0.1, 0.7, 0.2, 2.0), -0.000413631, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4perp(0.1, 0.9, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4perp(0.3, 0.1, 0.6, 2.0), -0.00162288351121, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4perp(0.3, 0.3, 0.4, 2.0), -0.00216384468162, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4perp(0.3, 0.5, 0.2, 2.0), -0.00090160195067, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4perp(0.3, 0.7, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4perp(0.5, 0.1, 0.4, 2.0), -0.00120213593423, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4perp(0.5, 0.3, 0.2, 2.0), -0.00090160195067, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4perp(0.5, 0.5, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4perp(0.7, 0.1, 0.2, 2.0), -0.000413631, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4perp(0.7, 0.3, 0.0, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4perp(0.9, 0.0, 0.1, 2.0), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.Xi4perp(0.9, 0.1, 0.0, 2.0), 0.0, eps);

                // Two-particle LCDAs at mu = 1 GeV
                TEST_CHECK_NEARLY_EQUAL(kstar.psi4para(0.1, 1.0), 0.29008168965418, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.psi4para(0.3, 1.0), 1.25174079885133, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.psi4para(0.5, 1.0), 1.34010248315856, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.psi4para(0.7, 1.0), 1.21984983932004, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.psi4para(0.9, 1.0), 1.0412758338423, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.phi4para(0.1, 1.0), 0.49216889775211, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi4para(0.3, 1.0), 1.2859709382242, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi4para(0.5, 1.0), 1.45450557333486, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi4para(0.7, 1.0), 1.18802896461581, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi4para(0.9, 1.0), 0.32143942082905, eps);

                // Two-particle LCDAs at mu = 2 GeV
                TEST_CHECK_NEARLY_EQUAL(kstar.psi4para(0.1, 2.0), 0.36531802325817, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.psi4para(0.3, 2.0), 1.24838101956663, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.psi4para(0.5, 2.0), 1.39977854055467, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.psi4para(0.7, 2.0), 1.25804924464409, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.psi4para(0.9, 2.0), 0.86612555938427, eps);

                TEST_CHECK_NEARLY_EQUAL(kstar.phi4para(0.1, 2.0), 0.3964383742228, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi4para(0.3, 2.0), 1.23449951439202, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi4para(0.5, 2.0), 1.50112015931461, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi4para(0.7, 2.0), 1.16075273926151, eps);
                TEST_CHECK_NEARLY_EQUAL(kstar.phi4para(0.9, 2.0), 0.27954456466429, eps);
            }
        }
} kstar_lcdas_test;
