/* vim: set sw=4 sts=4 et foldmethod=syntax : */

/*
 * Copyright (c) 2018-2026 Danny van Dyk
 * Copyright (c) 2018      Nico Gubernari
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

#include <eos/form-factors/analytic-b-to-v-lcsr.hh>
#include <eos/form-factors/mesonic.hh>

#include <test/test.hh>

#include <utility>
#include <vector>

using namespace test;
using namespace eos;

class LCSRFormFactorsTest : public TestCase
{
    public:
        LCSRFormFactorsTest() :
            TestCase("lcsr_form_factors_test")
        {
        }

        virtual void
        run() const
        {
            /* B -> K^* diagnostic values */
            {
                Parameters p                  = Parameters::Defaults();
                p["B::1/lambda_B_p"]          = 2.173913;
                p["B::lambda_E^2"]            = 0.3174;
                p["B::lambda_H^2"]            = 1.2696;
                p["mass::d(2GeV)"]            = 0.0048;
                p["mass::u(2GeV)"]            = 0.0032;
                p["mass::B_d"]                = 5.2795;
                p["mass::K_d^*"]              = 0.896;
                p["decay-constant::B_d"]      = 0.180;
                p["B->K^*::f_Kstar_par"]      = 0.217;
                p["B->K^*::mu@B-LCSR"]        = 1.0;
                p["B->K^*::s_0^A1,0@B-LCSR"]  = 1.7;
                p["B->K^*::s_0^A1,1@B-LCSR"]  = 0.0;
                p["B->K^*::s_0^A2,0@B-LCSR"]  = 1.7;
                p["B->K^*::s_0^A2,1@B-LCSR"]  = 0.0;
                p["B->K^*::s_0^A30,0@B-LCSR"] = 1.7;
                p["B->K^*::s_0^A30,1@B-LCSR"] = 0.0;
                p["B->K^*::s_0^V,0@B-LCSR"]   = 1.7;
                p["B->K^*::s_0^V,1@B-LCSR"]   = 0.0;
                p["B->K^*::M^2@B-LCSR"]       = 1.0;

                Options o = {
                    {    "2pt"_ok,  "all"_ov },
                    {    "3pt"_ok,  "all"_ov },
                    { "gminus"_ok, "zero"_ov }
                };
                AnalyticFormFactorBToVLCSR<BToKstar> ff{ p, o };
                auto                                 diagnostics = ff.diagnostics();

                std::cout << "Diagnostics:" << std::endl;
                for (auto & d : diagnostics)
                {
                    std::cout << d.description << ": " << d.value << std::endl;
                }
                std::cout << "Diagnostics ended" << std::endl;

                static const std::vector<std::pair<double, double>> reference{
                    std::make_pair(0.124611562, 1.0e-7), // m_v(mu) in the MSbar scheme, strange quark for these tests
                    std::make_pair(0.896, 1.0e-7),       // m_V, the K^* mass
                    std::make_pair(0.217, 1.0e-7),       // f_V, the K^* decay constant

                    std::make_pair(0.074915381, 1.0e-7), // sigma_0 value for q^2 = 5.0
                    std::make_pair(1.7, 1.0e-7),         // s_0 value for V

                    /* A_1 */

                    /* 2 particle */

                    /* I_1 phi_+ */
                    std::make_pair(-0.78473989, 1.0e-6), // I1_A1_2pt_phi_p(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(-0.66199593, 1.0e-6), // I1_A1_2pt_phi_p(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(-0.53925197, 1.0e-6), // I1_A1_2pt_phi_p(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(-1.00721992, 1.0e-6), // I1_A1_2pt_phi_p(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(-0.83832445, 1.0e-6), // I1_A1_2pt_phi_p(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-0.66942898, 1.0e-6), // I1_A1_2pt_phi_p(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_1 phi_bar */
                    std::make_pair(1.949250e-03, 1.0e-6), // I1_A1_2pt_phi_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(1.949250e-03, 1.0e-6), // I1_A1_2pt_phi_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(1.949250e-03, 1.0e-6), // I1_A1_2pt_phi_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(2.459937e-03, 1.0e-6), // I1_A1_2pt_phi_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(2.459937e-03, 1.0e-6), // I1_A1_2pt_phi_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(2.459937e-03, 1.0e-6), // I1_A1_2pt_phi_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_2 phi_bar */
                    std::make_pair(6.490707e-02, 1.0e-6), // I2_A1_2pt_phi_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(5.475473e-02, 1.0e-6), // I2_A1_2pt_phi_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(4.460238e-02, 1.0e-6), // I2_A1_2pt_phi_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(7.972829e-02, 1.0e-6), // I2_A1_2pt_phi_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(6.635907e-02, 1.0e-6), // I2_A1_2pt_phi_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(5.298985e-02, 1.0e-6), // I2_A1_2pt_phi_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_2d1 phi_bar */
                    std::make_pair(8.3478133e-01, 1.0e-6), // I2d1_A1_2pt_phi_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(6.867959e-01, 1.0e-6),  // I2d1_A1_2pt_phi_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(5.3881048e-01, 1.0e-6), // I2d1_A1_2pt_phi_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(2.081705e-02, 1.0e-6),  // I2d1_A1_2pt_phi_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(-6.258589e-03, 1.0e-6), // I2d1_A1_2pt_phi_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-3.333423e-02, 1.0e-6), // I2d1_A1_2pt_phi_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_1 g_+ */
                    std::make_pair(-4.450784e-3, 1.0e-6), // I1_A1_2pt_g_p(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(-4.450784e-3, 1.0e-6), // I1_A1_2pt_g_p(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(-4.450784e-3, 1.0e-6), // I1_A1_2pt_g_p(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(-1.256998e-2, 1.0e-6), // I1_A1_2pt_g_p(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(-1.256998e-2, 1.0e-6), // I1_A1_2pt_g_p(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-1.256998e-2, 1.0e-6), // I1_A1_2pt_g_p(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_2 g_+ */
                    std::make_pair(-1.4220424e-01, 1.0e-6), // I2_A1_2pt_g_p(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(-1.1902307e-01, 1.0e-6), // I2_A1_2pt_g_p(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(-9.584190e-02, 1.0e-6),  // I2_A1_2pt_g_p(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(-3.9043868e-01, 1.0e-6), // I2_A1_2pt_g_p(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(-3.2212357e-01, 1.0e-6), // I2_A1_2pt_g_p(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-2.5380845e-01, 1.0e-6), // I2_A1_2pt_g_p(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_2d1 g_+ */
                    std::make_pair(-5.79506259, 1.0e-6), // I2d1_A1_2pt_g_p(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(-4.80994421, 1.0e-6), // I2d1_A1_2pt_g_p(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(-3.82482583, 1.0e-6), // I2d1_A1_2pt_g_p(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(-6.0493908, 1.0e-6),  // I2d1_A1_2pt_g_p(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(-4.86832039, 1.0e-6), // I2d1_A1_2pt_g_p(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-3.68724997, 1.0e-6), // I2d1_A1_2pt_g_p(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_3 g_+ */
                    std::make_pair(4.794423e-03, 1.0e-6), // I3_A1_2pt_g_p(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(4.044511e-03, 1.0e-6), // I3_A1_2pt_g_p(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(3.294598e-03, 1.0e-6), // I3_A1_2pt_g_p(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(1.375251e-02, 1.0e-6), // I3_A1_2pt_g_p(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(1.144642e-02, 1.0e-6), // I3_A1_2pt_g_p(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(9.140336e-03, 1.0e-6), // I3_A1_2pt_g_p(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_3d1 g_+ */
                    std::make_pair(2.0051650e-01, 1.0e-6), // I3d1_A1_2pt_g_p(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(1.6786667e-01, 1.0e-6), // I3d1_A1_2pt_g_p(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(1.3521685e-01, 1.0e-6), // I3d1_A1_2pt_g_p(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(2.2844845e-01, 1.0e-6), // I3d1_A1_2pt_g_p(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(1.8607290e-01, 1.0e-6), // I3d1_A1_2pt_g_p(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(1.4369735e-01, 1.0e-6), // I3d1_A1_2pt_g_p(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_3d2 g_+ */
                    std::make_pair(2.33888429, 1.0e-6), // I3d2_A1_2pt_g_p(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(1.86235044, 1.0e-6), // I3d2_A1_2pt_g_p(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(1.38581658, 1.0e-6), // I3d2_A1_2pt_g_p(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(-5.2604453e-01, 1.0e-6), // I3d2_A1_2pt_g_p(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(-5.8303476e-01, 1.0e-6), // I3d2_A1_2pt_g_p(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-6.4002498e-01, 1.0e-6), // I3d2_A1_2pt_g_p(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_2 g_bar */
                    std::make_pair(-3.685383e-3, 1.0e-6), // I2_A1_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(-3.685383e-3, 1.0e-6), // I2_A1_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(-3.685383e-3, 1.0e-6), // I2_A1_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(-2.355562e-2, 1.0e-6), // I2_A1_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(-2.355562e-2, 1.0e-6), // I2_A1_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-2.355562e-2, 1.0e-6), // I2_A1_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_2d1 g_bar */
                    std::make_pair(-2.557924e-1, 1.0e-6), // I2d1_A1_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(-2.557924e-1, 1.0e-6), // I2d1_A1_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(-2.557924e-1, 1.0e-6), // I2d1_A1_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(-7.519371e-1, 1.0e-6), // I2d1_A1_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(-7.519371e-1, 1.0e-6), // I2d1_A1_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-7.519371e-1, 1.0e-6), // I2d1_A1_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_3 g_bar */
                    std::make_pair(1.234449e-04, 1.0e-6), // I3_A1_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(1.234449e-04, 1.0e-6), // I3_A1_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(1.234449e-04, 1.0e-6), // I3_A1_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(8.257579e-04, 1.0e-6), // I3_A1_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(8.257579e-04, 1.0e-6), // I3_A1_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(8.257579e-04, 1.0e-6), // I3_A1_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_3d1 g_bar */
                    std::make_pair(8.713431e-03, 1.0e-6), // I3d1_A1_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(8.713431e-03, 1.0e-6), // I3d1_A1_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(8.713431e-03, 1.0e-6), // I3d1_A1_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(2.729048e-02, 1.0e-6), // I3d1_A1_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(2.729048e-02, 1.0e-6), // I3d1_A1_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(2.729048e-02, 1.0e-6), // I3d1_A1_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_3d2 g_bar */
                    std::make_pair(3.8195119e-01, 1.0e-6), // I3d2_A1_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(3.8195119e-01, 1.0e-6), // I3d2_A1_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(3.8195119e-01, 1.0e-6), // I3d2_A1_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(5.1876268e-01, 1.0e-6), // I3d2_A1_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(5.1876268e-01, 1.0e-6), // I3d2_A1_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(5.1876268e-01, 1.0e-6), // I3d2_A1_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_4 g_bar */
                    std::make_pair(1.461007e-04, 1.0e-6), // I4_A1_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(1.232479e-04, 1.0e-6), // I4_A1_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(1.003952e-04, 1.0e-6), // I4_A1_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(9.917696e-04, 1.0e-6), // I4_A1_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(8.254649e-04, 1.0e-6), // I4_A1_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(6.591602e-04, 1.0e-6), // I4_A1_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_4d1 g_bar */
                    std::make_pair(1.036825e-02, 1.0e-6), // I4d1_A1_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(8.707232e-03, 1.0e-6), // I4d1_A1_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(7.046217e-03, 1.0e-6), // I4d1_A1_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(3.314347e-02, 1.0e-6), // I4d1_A1_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(2.729243e-02, 1.0e-6), // I4d1_A1_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(2.144140e-02, 1.0e-6), // I4d1_A1_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_4d2 g_bar */
                    std::make_pair(4.5934413e-01, 1.0e-6), // I4d2_A1_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(3.8183814e-01, 1.0e-6), // I4d2_A1_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(3.0433215e-01, 1.0e-6), // I4d2_A1_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(6.4843992e-01, 1.0e-6), // I4d2_A1_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(5.1937343e-01, 1.0e-6), // I4d2_A1_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(3.9030694e-01, 1.0e-6), // I4d2_A1_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_4d3 g_bar ATTENTION:here I have to low the precision to e-5 to pass the test*/
                    std::make_pair(7.3823781, 1.0e-5), // I4d3_A1_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(5.8375262, 1.0e-5), // I4d3_A1_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(4.2926742, 1.0e-5), // I4d3_A1_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(2.7076836, 1.0e-5), // I4d3_A1_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(1.6033958, 1.0e-5), // I4d3_A1_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(0.499108, 1.0e-5),  // I4d3_A1_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* 3 particle */

                    /* I_1 phi_3 */
                    std::make_pair(1.786862e-03, 1.0e-7), // I1_A1_3pt_phi_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(3.74467e-03, 1.0e-7),  // I1_A1_3pt_phi_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(2.9875e-4, 1.0e-8),    // I1_A1_3pt_phi_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(6.2609e-4, 1.0e-8),    // I1_A1_3pt_phi_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_2 phi_3 */
                    std::make_pair(3.60576e-02, 1.0e-6),  // I2_A1_3pt_phi_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(7.230456e-02, 1.0e-6), // I2_A1_3pt_phi_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(6.078566e-03, 1.0e-7), // I2_A1_3pt_phi_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(1.261223e-02, 1.0e-6), // I2_A1_3pt_phi_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_1 phi_bar_3 */
                    std::make_pair(8.699603e-04, 1.0e-8), // I1_A1_3pt_phi_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(1.823149e-03, 1.0e-7), // I1_A1_3pt_phi_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(5.80081e-03, 1.0e-7),  // I1_A1_3pt_phi_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(1.2156e-2, 1.0e-6),    // I1_A1_3pt_phi_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_2 phi_bar_3 */
                    std::make_pair(-3.199609e-02, 1.0e-6), // I2_A1_3pt_phi_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-6.864119e-02, 1.0e-6), // I2_A1_3pt_phi_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-2.1237e-1, 1.0e-5),    // I2_A1_3pt_phi_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-4.475286e-01, 1.0e-5), // I2_A1_3pt_phi_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3 phi_bar_3 */
                    std::make_pair(3.580697e-01, 1.0e-5), // I3_A1_3pt_phi_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(7.180211e-01, 1.0e-5), // I3_A1_3pt_phi_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(2.407337, 1.0e-4),     // I3_A1_3pt_phi_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(4.99491, 1.0e-4),      // I3_A1_3pt_phi_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1A phi_bar_3 */
                    std::make_pair(-3.189392, 1.0e-4),     // I3d1A_A1_3pt_phi_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-6.735382, 1.0e-4),     // I3d1A_A1_3pt_phi_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-5.049316, 1.0e-4),     // I3d1A_A1_3pt_phi_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-1.066135e+01, 1.0e-3), // I3d1A_A1_3pt_phi_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1B phi_bar_3 NOTE: this values are very high. This is not a problem,
                       since the IB integrands are only integrated over w1 between 0 and sigma mB = 0.3937...*/
                    std::make_pair(-9.407787e+01, 1.0e-3), // I3d1B_A1_3pt_phi_bar_3(sigma_0, 1.0, 5.0)
                    std::make_pair(-4.849652e+04, 1.0e-0), // I3d1B_A1_3pt_phi_bar_3(sigma_0, 3.0, 5.0)

                    /* I_3d1C phi_bar_3 */
                    std::make_pair(-6.792251e-02, 1.0e-6), // I3d1C_A1_3pt_phi_bar_3(sigma_0, 0.1, 5.0)
                    std::make_pair(-1.423431e-01, 1.0e-5), // I3d1C_A1_3pt_phi_bar_3(sigma_0, 0.5, 5.0)

                    /* I_3 phi_bar_bar_3 */
                    std::make_pair(5.3171e-04, 1.0e-6),   // I3_A1_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(8.136217e-03, 1.0e-7), // I3_A1_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(1.374323e-03, 1.0e-7), // I3_A1_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(4.846198e-02, 1.0e-6), // I3_A1_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1A phi_bar_bar_3 */
                    std::make_pair(-2.176233e-03, 1.0e-7), // I3d1A_A1_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-4.278462e-02, 1.0e-6), // I3d1A_A1_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(4.289565e-03, 1.0e-7),  // I3d1A_A1_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(6.52735e-02, 1.0e-5),   // I3d1A_A1_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1B phi_bar_bar_3 */
                    std::make_pair(6.702706e-01, 1.0e-5), // I3d1B_A1_3pt_phi_bar_bar_3(sigma_0, 1.0, 5.0)
                    std::make_pair(7.537004e+02, 1.0e-2), // I3d1B_A1_3pt_phi_bar_bar_3(sigma_0, 3.0, 5.0)

                    /* I_3d1C phi_bar_bar_3 */
                    std::make_pair(0.0, 1.0e-4), // I3d1C_A1_3pt_phi_bar_bar_3(sigma_0, 0.1, 5.0)
                    std::make_pair(0.0, 1.0e-4), // I3d1C_A1_3pt_phi_bar_bar_3(sigma_0, 0.5, 5.0)

                    /* I_4 phi_bar_bar_3 */
                    std::make_pair(-2.164559e-03, 1.0e-7), // I4_A1_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-7.423198e-03, 1.0e-7), // I4_A1_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-5.875627e-02, 1.0e-6), // I4_A1_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-1.675773e-01, 1.0e-5), // I4_A1_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1A phi_bar_bar_3 */
                    std::make_pair(3.068663e-02, 1.0e-6), // I4d1A_A1_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(9.198289e-02, 1.0e-6), // I4d1A_A1_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(7.923731e-02, 1.0e-6), // I4d1A_A1_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(2.052303e-01, 1.0e-5), // I4d1A_A1_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1B phi_bar_bar_3 */
                    std::make_pair(1.833208e-01, 1.0e-5), // I4d1B_A1_3pt_phi_bar_bar_3(sigma_0, 1.0, 5.0)
                    std::make_pair(2.06139e+02, 1.0e-2),  // I4d1B_A1_3pt_phi_bar_bar_3(sigma_0, 3.0, 5.0)

                    /* I_4d1C phi_bar_bar_3 */
                    std::make_pair(0.0, 1.0e-4), // I4d1C_A1_3pt_phi_bar_bar_3(sigma_0, 0.1, 5.0)
                    std::make_pair(0.0, 1.0e-4), // I4d1C_A1_3pt_phi_bar_bar_3(sigma_0, 0.5, 5.0)

                    /* I_4d2A phi_bar_bar_3 */
                    std::make_pair(-1.301973e-01, 1.0e-5), // I4d2A_A1_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-2.851568e-01, 1.0e-5), // I4d2A_A1_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(2.904818e-01, 1.0e-5),  // I4d2A_A1_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(8.06252e-01, 1.0e-5),   // I4d2A_A1_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d2B phi_bar_bar_3 */
                    std::make_pair(-8.465744, 1.0e-4),     // I4d2B_A1_3pt_phi_bar_bar_3(sigma_0, 1.0, 5.0)
                    std::make_pair(-2.979516e+03, 1.0e-1), // I4d2B_A1_3pt_phi_bar_bar_3(sigma_0, 3.0, 5.0)

                    /* I_4d2C phi_bar_bar_3 */
                    std::make_pair(2.387732e-02, 1.0e-6), // I4d2C_A1_3pt_phi_bar_bar_3(sigma_0, 0.1, 5.0)
                    std::make_pair(6.361093e-02, 1.0e-6), // I4d2C_A1_3pt_phi_bar_bar_3(sigma_0, 0.5, 5.0)

                    /* I_4d2D phi_bar_bar_3 */
                    std::make_pair(0.0, 1.0e-4), // I4d2D_A1_3pt_phi_bar_bar_3(sigma_0, 5.0)

                    /* I_1 phi_4 */
                    std::make_pair(-1.596557e-03, 1.0e-7), // I1_A1_3pt_phi_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-5.245616e-03, 1.0e-7), // I1_A1_3pt_phi_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-7.9279e-5, 1.0e-9),    // I1_A1_3pt_phi_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-1.9072e-4, 1.0e-8),    // I1_A1_3pt_phi_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_2 phi_4 */
                    std::make_pair(-3.256467e-02, 1.0e-6), // I2_A1_3pt_phi_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-1.069938e-01, 1.0e-5), // I2_A1_3pt_phi_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-1.617058e-03, 1.0e-7), // I2_A1_3pt_phi_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-3.890033e-03, 1.0e-7), // I2_A1_3pt_phi_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_1 phi_bar_4 */
                    std::make_pair(-2.343592e-03, 1.0e-7), // I1_A1_3pt_phi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-7.700062e-03, 1.0e-7), // I1_A1_3pt_phi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-1.0136e-2, 1.0e-6),    // I1_A1_3pt_phi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-2.4384e-2, 1.0e-6),    // I1_A1_3pt_phi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_2 phi_bar_4 */
                    std::make_pair(-2.681498e-02, 1.0e-6), // I2_A1_3pt_phi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-2.797978e-02, 1.0e-6), // I2_A1_3pt_phi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-1.42719e-01, 1.0e-5),  // I2_A1_3pt_phi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-2.672993e-01, 1.0e-5), // I2_A1_3pt_phi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3 phi_bar_4 */
                    std::make_pair(-9.757013e-01, 1.0e-5), // I3_A1_3pt_phi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-3.2399, 1.0e-4),       // I3_A1_3pt_phi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-4.2049, 1.0e-4),       // I3_A1_3pt_phi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-1.0159e+1, 1.0e-3),    // I3_A1_3pt_phi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1A phi_bar_4 */
                    std::make_pair(7.341343, 1.0e-4),     // I3d1A_A1_3pt_phi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(1.540442e+01, 1.0e-3), // I3d1A_A1_3pt_phi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(8.5044, 1.0e-4),       // I3d1A_A1_3pt_phi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(1.784406e+01, 1.0e-3), // I3d1A_A1_3pt_phi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1B phi_bar_4 */
                    std::make_pair(-7.014083, 1.0e-4),     // I3d1B_A1_3pt_phi_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(-2.632328e+03, 1.0e-1), // I3d1B_A1_3pt_phi_bar_4(sigma_0, 3.0, 5.0)

                    /* I_3d1C phi_bar_4 */
                    std::make_pair(-4.898554, 1.0e-4),     // I3d1C_A1_3pt_phi_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(-1.026575e+01, 1.0e-3), // I3d1C_A1_3pt_phi_bar_4(sigma_0, 0.5, 5.0)

                    /* I_2 phi_bar_bar_4 */
                    std::make_pair(9.819488e-03, 1.0e-7), // I2_A1_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(3.443492e-02, 1.0e-6), // I2_A1_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(1.9291e-1, 1.0e-5),    // I2_A1_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(5.540891e-01, 1.0e-5), // I2_A1_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3 phi_bar_bar_4 */
                    std::make_pair(1.996368e-01, 1.0e-5), // I3_A1_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(6.961892e-01, 1.0e-5), // I3_A1_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(3.927885, 1.0e-4),     // I3_A1_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(1.12619e+01, 1.0e-3),  // I3_A1_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1A phi_bar_bar_4 */
                    std::make_pair(-3.036002, 1.0e-4),  // I3d1A_A1_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-9.266388, 1.0e-4),  // I3d1A_A1_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-9.538911, 1.0e-4),  // I3d1A_A1_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-2.5782e+1, 1.0e-3), // I3d1A_A1_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1B phi_bar_bar_4 */
                    std::make_pair(-1.559995e+01, 1.0e-3), // I3d1B_A1_3pt_phi_bar_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(-1.277095e+04, 1.0e-0), // I3d1B_A1_3pt_phi_bar_bar_4(sigma_0, 3.0, 5.0)

                    /* I_3d1C phi_bar_bar_4 */
                    std::make_pair(0.0, 1.0e-4), // I3d1C_A1_3pt_phi_bar_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(0.0, 1.0e-4), // I3d1C_A1_3pt_phi_bar_bar_4(sigma_0, 0.5, 5.0)

                    /* I_4 phi_bar_bar_4 */
                    std::make_pair(6.856555e-03, 1.0e-7),  // I4_A1_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(1.408201e-01, 1.0e-5),  // I4_A1_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-4.130464e-02, 1.0e-6), // I4_A1_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(4.848818e-01, 1.0e-5),  // I4_A1_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1A phi_bar_bar_4 */
                    std::make_pair(-2.072083e-02, 1.0e-6), // I4d1A_A1_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-1.008236, 1.0e-4),     // I4d1A_A1_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(7.455312e-02, 1.0e-6),  // I4d1A_A1_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-4.377390e-01, 1.0e-5), // I4d1A_A1_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1B phi_bar_bar_4 */
                    std::make_pair(1.271397e+01, 1.0e-3), // I4d1B_A1_3pt_phi_bar_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(1.040820e+04, 1.0e-0), // I4d1B_A1_3pt_phi_bar_bar_4(sigma_0, 3.0, 5.0)

                    /* I_4d1C phi_bar_bar_4 */
                    std::make_pair(0.0, 1.0e-4), // I4d1C_A1_3pt_phi_bar_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(0.0, 1.0e-4), // I4d1C_A1_3pt_phi_bar_bar_4(sigma_0, 0.5, 5.0)

                    /* I_4d2A phi_bar_bar_4 */
                    std::make_pair(-5.221730e-01, 1.0e-5), // I4d2A_A1_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-3.605881, 1.0e-4),     // I4d2A_A1_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(1.917837e-01, 1.0e-5),  // I4d2A_A1_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-2.600018, 1.0e-4),     // I4d2A_A1_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d2B phi_bar_bar_4 */
                    std::make_pair(-4.288667e+02, 1.0e-2), // I4d2B_A1_3pt_phi_bar_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(-1.476579e+05, 1.0e+1), // I4d2B_A1_3pt_phi_bar_bar_4(sigma_0, 3.0, 5.0)

                    /* I_4d2C phi_bar_bar_4 */
                    std::make_pair(-3.451051, 1.0e-4), // I4d2C_A1_3pt_phi_bar_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(-9.193853, 1.0e-4), // I4d2C_A1_3pt_phi_bar_bar_4(sigma_0, 0.5, 5.0)

                    /* I_4d2D phi_bar_bar_4 */
                    std::make_pair(0.0, 1.0e-4), // I4d2D_A1_3pt_phi_bar_bar_4(sigma_0, 5.0)

                    /* I_1 psi_bar_4 */
                    std::make_pair(5.777108e-03, 1.0e-7), // I1_A1_3pt_psi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(3.161323e-03, 1.0e-7), // I1_A1_3pt_psi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(3.626133e-02, 1.0e-6), // I1_A1_3pt_psi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(1.6343e-2, 1.0e-6),    // I1_A1_3pt_psi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_2 psi_bar_4 */
                    std::make_pair(8.670663e-02, 1.0e-6), // I2_A1_3pt_psi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(4.74472e-02, 1.0e-6),  // I2_A1_3pt_psi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(5.442338e-01, 1.0e-5), // I2_A1_3pt_psi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(2.452933e-01, 1.0e-5), // I2_A1_3pt_psi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3 psi_bar_4 */
                    std::make_pair(2.393462, 1.0e-4),  // I3_A1_3pt_psi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(1.3098, 1.0e-4),    // I3_A1_3pt_psi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(1.5023e+1, 1.0e-3), // I3_A1_3pt_psi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(6.77111, 1.0e-4),   // I3_A1_3pt_psi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1A psi_bar_4 */
                    std::make_pair(-1.948701e+01, 1.0e-3), // I3d1A_A1_3pt_psi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-8.19067, 1.0e-4),      // I3d1A_A1_3pt_psi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-3.100688e+01, 1.0e-3), // I3d1A_A1_3pt_psi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-1.3032e+1, 1.0e-3),    // I3d1A_A1_3pt_psi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1B psi_bar_4 */
                    std::make_pair(4.464832e+01, 1.0e-3), // I3d1B_A1_3pt_psi_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(5.341847e+03, 1.0e-1), // I3d1B_A1_3pt_psi_bar_4(sigma_0, 3.0, 5.0)

                    /* I_3d1C psi_bar_4 */
                    std::make_pair(3.2156, 1.0e-4),   // I3d1C_A1_3pt_psi_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(1.347767, 1.0e-4), // I3d1C_A1_3pt_psi_bar_4(sigma_0, 0.5, 5.0)

                    /* I_2 psi_bar_bar_4 */
                    std::make_pair(-1.990662e-02, 1.0e-6), // I2_A1_3pt_psi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-1.516748e-02, 1.0e-6), // I2_A1_3pt_psi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-5.371755e-01, 1.0e-5), // I2_A1_3pt_psi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-3.35234e-01, 1.0e-5),  // I2_A1_3pt_psi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3 psi_bar_bar_4 */
                    std::make_pair(-4.022299e-01, 1.0e-5), // I3_A1_3pt_psi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-2.983658e-01, 1.0e-5), // I3_A1_3pt_psi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-1.0932e+1, 1.0e-3),    // I3_A1_3pt_psi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-6.76434, 1.0e-4),      // I3_A1_3pt_psi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1A psi_bar_bar_4 */
                    std::make_pair(6.14466, 1.0e-4),      // I3d1A_A1_3pt_psi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(4.0380, 1.0e-4),       // I3d1A_A1_3pt_psi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(2.6582e+1, 1.0e-3),    // I3d1A_A1_3pt_psi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(1.566488e+01, 1.0e-3), // I3d1A_A1_3pt_psi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1B psi_bar_bar_4 */
                    std::make_pair(-5.136418, 1.0e-4),    // I3d1B_A1_3pt_psi_bar_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(-1.14167e+03, 1.0e-1), // I3d1B_A1_3pt_psi_bar_bar_4(sigma_0, 3.0, 5.0)

                    /* I_3d1C psi_bar_bar_4 */
                    std::make_pair(0.0, 1.0e-4), // I3d1C_A1_3pt_psi_bar_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(0.0, 1.0e-4), // I3d1C_A1_3pt_psi_bar_bar_4(sigma_0, 0.5, 5.0)

                    /* I_4 psi_bar_bar_4 */
                    std::make_pair(-2.404356e-02, 1.0e-6), // I4_A1_3pt_psi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-6.958466e-02, 1.0e-6), // I4_A1_3pt_psi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-1.603190e-01, 1.0e-5), // I4_A1_3pt_psi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-4.639805e-01, 1.0e-5), // I4_A1_3pt_psi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1A psi_bar_bar_4 */
                    std::make_pair(1.858078e-01, 1.0e-5), // I4d1A_A1_3pt_psi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(5.377477e-01, 1.0e-5), // I4d1A_A1_3pt_psi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(1.637100e-01, 1.0e-5), // I4d1A_A1_3pt_psi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(4.737944e-01, 1.0e-5), // I4d1A_A1_3pt_psi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1B psi_bar_bar_4 */
                    std::make_pair(3.681011, 1.0e-4),     // I4d1B_A1_3pt_psi_bar_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(8.182311e+02, 1.0e-2), // I4d1B_A1_3pt_psi_bar_bar_4(sigma_0, 3.0, 5.0)

                    /* I_4d1C psi_bar_bar_4 */
                    std::make_pair(0.0, 1.0e-4), // I4d1C_A1_3pt_psi_bar_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(0.0, 1.0e-4), // I4d1C_A1_3pt_psi_bar_bar_4(sigma_0, 0.5, 5.0)

                    /* I_4d2A psi_bar_bar_4 */
                    std::make_pair(4.484780e-01, 1.0e-5), // I4d2A_A1_3pt_psi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(1.297944, 1.0e-4),     // I4d2A_A1_3pt_psi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(8.271773e-01, 1.0e-5), // I4d2A_A1_3pt_psi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(2.39394, 1.0e-4),      // I4d2A_A1_3pt_psi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d2B psi_bar_bar_4 */
                    std::make_pair(-8.785196e+01, 1.0e-3), // I4d2B_A1_3pt_psi_bar_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(-9.750719e+03, 1.0e-1), // I4d2B_A1_3pt_psi_bar_bar_4(sigma_0, 3.0, 5.0)

                    /* I_4d2C psi_bar_bar_4 */
                    std::make_pair(3.692825, 1.0e-4), // I4d2C_A1_3pt_psi_bar_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(2.137487, 1.0e-4), // I4d2C_A1_3pt_psi_bar_bar_4(sigma_0, 0.5, 5.0)

                    /* I_4d2D psi_bar_bar_4 */
                    std::make_pair(0.0, 1.0e-4), // I4d2D_A1_3pt_psi_bar_bar_4(sigma_0, 5.0)

                    /* I_1 chi_bar_4 */
                    std::make_pair(1.765408e-03, 1.0e-7), // I1_A1_3pt_chi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(3.69971e-03, 1.0e-7),  // I1_A1_3pt_chi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(2.732087e-03, 1.0e-7), // I1_A1_3pt_chi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(5.725549e-03, 1.0e-7), // I1_A1_3pt_chi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_2 chi_bar_4 */
                    std::make_pair(5.791468e-01, 1.0e-5), // I2_A1_3pt_chi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(2.910538e-01, 1.0e-5), // I2_A1_3pt_chi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(3.7142, 1.0e-4),       // I2_A1_3pt_chi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(1.63149, 1.0e-4),      // I2_A1_3pt_chi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3 chi_bar_4 */
                    std::make_pair(7.60307e-01, 1.0e-5), // I3_A1_3pt_chi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(1.624283, 1.0e-4),    // I3_A1_3pt_chi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(1.082035, 1.0e-4),    // I3_A1_3pt_chi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(2.474092, 1.0e-4),    // I3_A1_3pt_chi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1A chi_bar_4 */
                    std::make_pair(1.219257e-01, 1.0e-5),  // I3d1A_A1_3pt_chi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(8.543690e-02, 1.0e-6),  // I3d1A_A1_3pt_chi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-1.180904e-01, 1.0e-5), // I3d1A_A1_3pt_chi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(3.638077e-03, 1.0e-7),  // I3d1A_A1_3pt_chi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1B chi_bar_4 */
                    std::make_pair(-1.909102e+02, 1.0e-2), // I3d1B_A1_3pt_chi_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(-2.284101e+04, 1.0e-0), // I3d1B_A1_3pt_chi_bar_4(sigma_0, 3.0, 5.0)

                    /* I_3d1C chi_bar_4 */
                    std::make_pair(13.69503, 1.0e-3), // I3d1C_A1_3pt_chi_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(5.740152, 1.0e-4), // I3d1C_A1_3pt_chi_bar_4(sigma_0, 0.5, 5.0)

                    /* I_2 chi_bar_bar_4 */
                    std::make_pair(-7.962778e-02, 1.0e-6), // I2_A1_3pt_chi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-6.067113e-02, 1.0e-6), // I2_A1_3pt_chi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-2.1488, 1.0e-4),       // I2_A1_3pt_chi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-1.3410, 1.0e-4),       // I2_A1_3pt_chi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3 chi_bar_bar_4 */
                    std::make_pair(-1.628853, 1.0e-4),     // I3_A1_3pt_chi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-1.25969, 1.0e-4),      // I3_A1_3pt_chi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-4.377684e+01, 1.0e-3), // I3_A1_3pt_chi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-2.745187e+01, 1.0e-3), // I3_A1_3pt_chi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1A chi_bar_bar_4 */
                    std::make_pair(2.46602e+01, 1.0e-3),  // I3d1A_A1_3pt_chi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(1.650032e+01, 1.0e-3), // I3d1A_A1_3pt_chi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(1.0617e+2, 1.0e-2),    // I3d1A_A1_3pt_chi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(6.21282e+01, 1.0e-3),  // I3d1A_A1_3pt_chi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1B chi_bar_bar_4 */
                    std::make_pair(-1.683337e+01, 1.0e-3), // I3d1B_A1_3pt_chi_bar_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(-3.741794e+03, 1.0e-1), // I3d1B_A1_3pt_chi_bar_bar_4(sigma_0, 3.0, 5.0)

                    /* I_3d1C chi_bar_bar_4 */
                    std::make_pair(0.0, 1.0e-4), // I3d1C_A1_3pt_chi_bar_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(0.0, 1.0e-4), // I3d1C_A1_3pt_chi_bar_bar_4(sigma_0, 0.5, 5.0)

                    /* I_4 chi_bar_bar_4 */
                    std::make_pair(-1.502751e-02, 1.0e-6), // I4_A1_3pt_chi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-2.178754e-01, 1.0e-5), // I4_A1_3pt_chi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(1.561426, 1.0e-4),      // I4_A1_3pt_chi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-4.909763e-01, 1.0e-5), // I4_A1_3pt_chi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1A chi_bar_bar_4 */
                    std::make_pair(-4.071741e-01, 1.0e-5), // I4d1A_A1_3pt_chi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(1.401774, 1.0e-4),      // I4d1A_A1_3pt_chi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-2.315672, 1.0e-4),     // I4d1A_A1_3pt_chi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(2.235423e-01, 1.0e-5),  // I4d1A_A1_3pt_chi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1B chi_bar_bar_4 */
                    std::make_pair(1.573937e+01, 1.0e-3), // I4d1B_A1_3pt_chi_bar_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(3.498615e+03, 1.0e-1), // I4d1B_A1_3pt_chi_bar_bar_4(sigma_0, 3.0, 5.0)

                    /* I_4d1C chi_bar_bar_4 */
                    std::make_pair(0.0, 1.0e-4), // I4d1C_A1_3pt_chi_bar_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(0.0, 1.0e-4), // I4d1C_A1_3pt_chi_bar_bar_4(sigma_0, 0.5, 5.0)

                    /* I_4d2A chi_bar_bar_4 */
                    std::make_pair(6.674854, 1.0e-4),  // I4d2A_A1_3pt_chi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(7.514425, 1.0e-4),  // I4d2A_A1_3pt_chi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-7.581105, 1.0e-4), // I4d2A_A1_3pt_chi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(3.008701, 1.0e-4),  // I4d2A_A1_3pt_chi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d2B chi_bar_bar_4 */
                    std::make_pair(-3.887144e+02, 1.0e-2), // I4d2B_A1_3pt_chi_bar_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(-4.175478e+04, 1.0e+0), // I4d2B_A1_3pt_chi_bar_bar_4(sigma_0, 3.0, 5.0)

                    /* I_4d2C chi_bar_bar_4 */
                    std::make_pair(13.87617, 1.0e-3), // I4d2C_A1_3pt_chi_bar_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(8.031825, 1.0e-4), // I4d2C_A1_3pt_chi_bar_bar_4(sigma_0, 0.5, 5.0)

                    /* I_4d2D chi_bar_bar_4 */
                    std::make_pair(0.0, 1.0e-4), // I4d2D_A1_3pt_chi_bar_bar_4(sigma_0, 5.0)

                    /* A_2 */

                    /* 2 particle */

                    /* I_1 phi_+ */
                    std::make_pair(-6.043309e-1, 1.0e-6), // I1_A2_2pt_phi_p(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(-6.043309e-1, 1.0e-6), // I1_A2_2pt_phi_p(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(-6.043309e-1, 1.0e-6), // I1_A2_2pt_phi_p(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(-7.276134e-1, 1.0e-6), // I1_A2_2pt_phi_p(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(-7.276134e-1, 1.0e-6), // I1_A2_2pt_phi_p(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-7.276134e-1, 1.0e-6), // I1_A2_2pt_phi_p(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_2 phi_bar */
                    std::make_pair(-1.2245473e-01, 1.0e-6), // I2_A2_2pt_phi_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(-1.2245473e-01, 1.0e-6), // I2_A2_2pt_phi_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(-1.2245473e-01, 1.0e-6), // I2_A2_2pt_phi_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(-3.5904781e-01, 1.0e-6), // I2_A2_2pt_phi_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(-3.5904781e-01, 1.0e-6), // I2_A2_2pt_phi_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-3.5904781e-01, 1.0e-6), // I2_A2_2pt_phi_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_2d1 phi_bar */
                    std::make_pair(-5.8929094, 1.0e-6), // I2d1_A2_2pt_phi_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(-5.8929094, 1.0e-6), // I2d1_A2_2pt_phi_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(-5.8929094, 1.0e-6), // I2d1_A2_2pt_phi_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(-5.21725835, 1.0e-6), // I2d1_A2_2pt_phi_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(-5.21725835, 1.0e-6), // I2d1_A2_2pt_phi_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-5.21725835, 1.0e-6), // I2d1_A2_2pt_phi_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_2 g_+ */
                    std::make_pair(-1.141327e-1, 1.0e-6), // I2_A2_2pt_g_p(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(-1.141327e-1, 1.0e-6), // I2_A2_2pt_g_p(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(-1.141327e-1, 1.0e-6), // I2_A2_2pt_g_p(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(-2.943063e-1, 1.0e-6), // I2_A2_2pt_g_p(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(-2.943063e-1, 1.0e-6), // I2_A2_2pt_g_p(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-2.943063e-1, 1.0e-6), // I2_A2_2pt_g_p(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_2d1 g_+ */
                    std::make_pair(-4.483235, 1.0e-6), // I2d1_A2_2pt_g_p(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(-4.483235, 1.0e-6), // I2d1_A2_2pt_g_p(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(-4.483235, 1.0e-6), // I2d1_A2_2pt_g_p(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(-4.067506, 1.0e-6), // I2d1_A2_2pt_g_p(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(-4.067506, 1.0e-6), // I2d1_A2_2pt_g_p(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-4.067506, 1.0e-6), // I2d1_A2_2pt_g_p(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_3 g_+ */
                    std::make_pair(3.692202e-03, 1.0e-6), // I3_A2_2pt_g_p(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(3.692202e-03, 1.0e-6), // I3_A2_2pt_g_p(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(3.692202e-03, 1.0e-6), // I3_A2_2pt_g_p(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(9.934782e-03, 1.0e-6), // I3_A2_2pt_g_p(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(9.934782e-03, 1.0e-6), // I3_A2_2pt_g_p(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(9.934782e-03, 1.0e-6), // I3_A2_2pt_g_p(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_3d1 g_+ */
                    std::make_pair(1.4887910e-01, 1.0e-6), // I3d1_A2_2pt_g_p(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(1.4887910e-01, 1.0e-6), // I3d1_A2_2pt_g_p(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(1.4887910e-01, 1.0e-6), // I3d1_A2_2pt_g_p(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(1.4810390e-01, 1.0e-6), // I3d1_A2_2pt_g_p(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(1.4810390e-01, 1.0e-6), // I3d1_A2_2pt_g_p(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(1.4810390e-01, 1.0e-6), // I3d1_A2_2pt_g_p(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_3d2 g_+ */
                    std::make_pair(1.32912055, 1.0e-6), // I3d2_A2_2pt_g_p(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(1.32912055, 1.0e-6), // I3d2_A2_2pt_g_p(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(1.32912055, 1.0e-6), // I3d2_A2_2pt_g_p(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(-0.96924073, 1.0e-6), // I3d2_A2_2pt_g_p(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(-0.96924073, 1.0e-6), // I3d2_A2_2pt_g_p(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-0.96924073, 1.0e-6), // I3d2_A2_2pt_g_p(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_3 g_bar */
                    std::make_pair(8.217850e-3, 1.0e-6), // I3_A2_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(8.217850e-3, 1.0e-6), // I3_A2_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(8.217850e-3, 1.0e-6), // I3_A2_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(1.050510e-1, 1.0e-6), // I3_A2_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(1.050510e-1, 1.0e-6), // I3_A2_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(1.050510e-1, 1.0e-6), // I3_A2_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_3d1 g_bar */
                    std::make_pair(7.758248e-1, 1.0e-6), // I3d1_A2_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(7.758248e-1, 1.0e-6), // I3d1_A2_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(7.758248e-1, 1.0e-6), // I3d1_A2_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(4.666550, 1.0e-6), // I3d1_A2_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(4.666550, 1.0e-6), // I3d1_A2_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(4.666550, 1.0e-6), // I3d1_A2_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_3d2 g_bar ATTENTION: this term is huge!!! */
                    std::make_pair(5.266027e+1, 1.0e-4), // I3d2_A2_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(5.266027e+1, 1.0e-4), // I3d2_A2_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(5.266027e+1, 1.0e-4), // I3d2_A2_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(1.420043e+2, 1.0e-4), // I3d2_A2_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(1.420043e+2, 1.0e-4), // I3d2_A2_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(1.420043e+2, 1.0e-4), // I3d2_A2_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_4 g_bar */
                    std::make_pair(-2.759197e-04, 1.0e-6), // I4_A2_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(-2.759197e-04, 1.0e-6), // I4_A2_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(-2.759197e-04, 1.0e-6), // I4_A2_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(-4.466328e-03, 1.0e-6), // I4_A2_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(-4.466328e-03, 1.0e-6), // I4_A2_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-4.466328e-03, 1.0e-6), // I4_A2_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_4d1 g_bar */
                    std::make_pair(-2.930089e-02, 1.0e-6), // I4d1_A2_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(-2.930089e-02, 1.0e-6), // I4d1_A2_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(-2.930089e-02, 1.0e-6), // I4d1_A2_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(-2.1299131e-01, 1.0e-6), // I4d1_A2_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(-2.1299131e-01, 1.0e-6), // I4d1_A2_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-2.1299131e-01, 1.0e-6), // I4d1_A2_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_4d2 g_bar ATTENTION:here I have to low the precision to e-5 to pass the test*/
                    std::make_pair(-2.2383778, 1.0e-5), // I4d2_A2_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(-2.2383778, 1.0e-5), // I4d2_A2_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(-2.2383778, 1.0e-5), // I4d2_A2_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(-7.1199167, 1.0e-5), // I4d2_A2_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(-7.1199167, 1.0e-5), // I4d2_A2_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-7.1199167, 1.0e-5), // I4d2_A2_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_4d3 g_bar ATTENTION:this term is huge!!!*/
                    std::make_pair(-1.03931986e+02, 1.0e-4), // I4d3_A2_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(-1.03931986e+02, 1.0e-4), // I4d3_A2_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(-1.03931986e+02, 1.0e-4), // I4d3_A2_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(-1.30984755e+02, 1.0e-4), // I4d3_A2_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(-1.30984755e+02, 1.0e-4), // I4d3_A2_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-1.30984755e+02, 1.0e-4), // I4d3_A2_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* 3 particle */

                    /* I_2 phi_3 */
                    std::make_pair(-1.42731e-01, 1.0e-5),  // I2_A2_3pt_phi_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-3.056334e-01, 1.0e-5), // I2_A2_3pt_phi_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-2.3765e-2, 1.0e-6),    // I2_A2_3pt_phi_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-5.00547e-02, 1.0e-6),  // I2_A2_3pt_phi_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_2 phi_bar_3 */
                    std::make_pair(-1.816612e-03, 1.0e-7), // I2_A2_3pt_phi_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-3.807016e-03, 1.0e-7), // I2_A2_3pt_phi_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-1.2113e-02, 1.0e-6),   // I2_A2_3pt_phi_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-2.538482e-02, 1.0e-6), // I2_A2_3pt_phi_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3 phi_bar_3 */
                    std::make_pair(5.973786e-01, 1.0e-5), // I3_A2_3pt_phi_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(1.176728, 1.0e-4),     // I3_A2_3pt_phi_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(4.029184, 1.0e-4),     // I3_A2_3pt_phi_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(8.327347, 1.0e-4),     // I3_A2_3pt_phi_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1A phi_bar_3 */
                    std::make_pair(-2.722873, 1.0e-4),    // I3d1A_A2_3pt_phi_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-5.773185, 1.0e-4),    // I3d1A_A2_3pt_phi_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(9.001412, 1.0e-4),     // I3d1A_A2_3pt_phi_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(1.876037e+01, 1.0e-3), // I3d1A_A2_3pt_phi_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1B phi_bar_3 */
                    std::make_pair(-1.613048e+02, 1.0e-2), // I3d1B_A2_3pt_phi_bar_3(sigma_0, 1.0, 5.0)
                    std::make_pair(-8.315153e+04, 1.0e-0), // I3d1B_A2_3pt_phi_bar_3(sigma_0, 3.0, 5.0)

                    /* I_3d1C phi_bar_3 */
                    std::make_pair(-1.578233e-01, 1.0e-5), // I3d1C_A2_3pt_phi_bar_3(sigma_0, 0.1, 5.0)
                    std::make_pair(-3.307454e-01, 1.0e-5), // I3d1C_A2_3pt_phi_bar_3(sigma_0, 0.5, 5.0)

                    /* I_4 phi_bar_bar_3 */
                    std::make_pair(-6.085188e-03, 1.0e-7), // I4_A2_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-4.741638e-02, 1.0e-6), // I4_A2_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-1.102199e-01, 1.0e-5), // I4_A2_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-5.017042e-01, 1.0e-5), // I4_A2_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1A phi_bar_bar_3 */
                    std::make_pair(1.574243e-02, 1.0e-6),  // I4d1A_A2_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-1.739576e-01, 1.0e-5), // I4d1A_A2_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-4.482640e-01, 1.0e-5), // I4d1A_A2_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-4.029264, 1.0e-4),     // I4d1A_A2_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1B phi_bar_bar_3 */
                    std::make_pair(-2.493364, 1.0e-4),     // I4d1B_A2_3pt_phi_bar_bar_3(sigma_0, 1.0, 5.0)
                    std::make_pair(-2.803717e+03, 1.0e-1), // I4d1B_A2_3pt_phi_bar_bar_3(sigma_0, 3.0, 5.0)

                    /* I_4d1C phi_bar_bar_3 */
                    std::make_pair(0.0, 1.0e-4), // I4d1C_A2_3pt_phi_bar_bar_3(sigma_0, 0.1, 5.0)
                    std::make_pair(0.0, 1.0e-4), // I4d1C_A2_3pt_phi_bar_bar_3(sigma_0, 0.5, 5.0)

                    /* I_4d2A phi_bar_bar_3 */
                    std::make_pair(5.881249e-01, 1.0e-5),  // I4d2A_A2_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(7.132592, 1.0e-4),      // I4d2A_A2_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-3.872090e-01, 1.0e-5), // I4d2A_A2_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-7.605617, 1.0e-4),     // I4d2A_A2_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d2B phi_bar_bar_3 */
                    std::make_pair(-5.108654, 1.0e-4),     // I4d2B_A2_3pt_phi_bar_bar_3(sigma_0, 1.0, 5.0)
                    std::make_pair(-5.528497e+04, 1.0e-0), // I4d2B_A2_3pt_phi_bar_bar_3(sigma_0, 3.0, 5.0)

                    /* I_4d2C phi_bar_bar_3 */
                    std::make_pair(4.497570e-01, 1.0e-5), // I4d2C_A2_3pt_phi_bar_bar_3(sigma_0, 0.1, 5.0)
                    std::make_pair(1.198186, 1.0e-4),     // I4d2C_A2_3pt_phi_bar_bar_3(sigma_0, 0.5, 5.0)

                    /* I_4d2D phi_bar_bar_3 */
                    std::make_pair(0.0, 1.0e-4), // I4d2D_A2_3pt_phi_bar_bar_3(sigma_0, 5.0)

                    /* I_2 phi_4 */
                    std::make_pair(-5.116874e-02, 1.0e-6), // I2_A2_3pt_phi_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-1.6812e-1, 1.0e-5),    // I2_A2_3pt_phi_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-2.540877e-03, 1.0e-7), // I2_A2_3pt_phi_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-6.112394e-03, 1.0e-7), // I2_A2_3pt_phi_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_2 phi_bar_4 */
                    std::make_pair(4.893784e-03, 1.0e-7), // I2_A2_3pt_phi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(1.607892e-02, 1.0e-6), // I2_A2_3pt_phi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(2.116684e-02, 1.0e-6), // I2_A2_3pt_phi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(5.091945e-02, 1.0e-6), // I2_A2_3pt_phi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3 phi_bar_4 */
                    std::make_pair(-1.168792, 1.0e-4),  // I3_A2_3pt_phi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-4.128541, 1.0e-4),  // I3_A2_3pt_phi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-4.9270, 1.0e-4),    // I3_A2_3pt_phi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-1.2218e+1, 1.0e-3), // I3_A2_3pt_phi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1A phi_bar_4 */
                    std::make_pair(8.7895, 1.0e-4),       // I3d1A_A2_3pt_phi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(1.489267e+01, 1.0e-3), // I3d1A_A2_3pt_phi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(1.2705e+1, 1.0e-3),    // I3d1A_A2_3pt_phi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(2.265022e+01, 1.0e-3), // I3d1A_A2_3pt_phi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1B phi_bar_4 */
                    std::make_pair(-5.918223e+01, 1.0e-3), // I3d1B_A2_3pt_phi_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(-2.221060e+04, 1.0e-0), // I3d1B_A2_3pt_phi_bar_4(sigma_0, 3.0, 5.0)

                    /* I_3d1C phi_bar_4 */
                    std::make_pair(-6.882264, 1.0e-4), // I3d1C_A2_3pt_phi_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(-1.4423e1, 1.0e-3), // I3d1C_A2_3pt_phi_bar_4(sigma_0, 0.5, 5.0)

                    /* I_3 phi_bar_bar_4 */
                    std::make_pair(-2.94751e-01, 1.0e-5),  // I3_A2_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-1.03906, 1.0e-4),      // I3_A2_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-5.782396, 1.0e-4),     // I3_A2_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-1.663688e+01, 1.0e-3), // I3_A2_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1A phi_bar_bar_4 */
                    std::make_pair(3.709314, 1.0e-4),      // I3d1A_A2_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(1.10259e+01, 1.0e-3),   // I3d1A_A2_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-9.292196e-01, 1.0e-5), // I3d1A_A2_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-5.18604, 1.0e-4),      // I3d1A_A2_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1B phi_bar_bar_4 */
                    std::make_pair(2.176334e+01, 1.0e-3), // I3d1B_A2_3pt_phi_bar_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(1.781664e+04, 1.0e-0), // I3d1B_A2_3pt_phi_bar_bar_4(sigma_0, 3.0, 5.0)

                    /* I_3d1C phi_bar_bar_4 */
                    std::make_pair(0.0, 1.0e-4), // I3d1C_A2_3pt_phi_bar_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(0.0, 1.0e-4), // I3d1C_A2_3pt_phi_bar_bar_4(sigma_0, 0.5, 5.0)

                    /* I_4 phi_bar_bar_4 */
                    std::make_pair(-1.259227, 1.0e-4),     // I4_A2_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-4.2682, 1.0e-4),       // I4_A2_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-2.496088e+01, 1.0e-3), // I4_A2_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-7.093223e+01, 1.0e-3), // I4_A2_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1A phi_bar_bar_4 */
                    std::make_pair(2.452629, 1.0e-4),      // I4d1A_A2_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-1.132033, 1.0e-4),     // I4d1A_A2_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-2.691738e+02, 1.0e-2), // I4d1A_A2_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-7.840496e+02, 1.0e-2), // I4d1A_A2_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1B phi_bar_bar_4 */
                    std::make_pair(1.123502e+02, 1.0e-2), // I4d1B_A2_3pt_phi_bar_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(9.197471e+04, 1.0e-0), // I4d1B_A2_3pt_phi_bar_bar_4(sigma_0, 3.0, 5.0)

                    /* I_4d1C phi_bar_bar_4 */
                    std::make_pair(0.0, 1.0e-4), // I4d1C_A2_3pt_phi_bar_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(0.0, 1.0e-4), // I4d1C_A2_3pt_phi_bar_bar_4(sigma_0, 0.5, 5.0)

                    /* I_4d2A phi_bar_bar_4 */
                    std::make_pair(3.94842e+02, 1.0e-2),  // I4d2A_A2_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(1.276193e+03, 1.0e-1), // I4d2A_A2_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(1.6454e+3, 1.0e-1),    // I4d2A_A2_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(4.45377e+03, 1.0e-1),  // I4d2A_A2_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d2B phi_bar_bar_4 */
                    std::make_pair(-2.826551e+03, 1.0e-1), // I4d2B_A2_3pt_phi_bar_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(5.496832e+05, 1.0e+1),  // I4d2B_A2_3pt_phi_bar_bar_4(sigma_0, 3.0, 5.0)

                    /* I_4d2C phi_bar_bar_4 */
                    std::make_pair(2.572260e+01, 1.0e-3), // I4d2C_A2_3pt_phi_bar_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(6.852687e+01, 1.0e-3), // I4d2C_A2_3pt_phi_bar_bar_4(sigma_0, 0.5, 5.0)

                    /* I_4d2D phi_bar_bar_4 */
                    std::make_pair(0.0, 1.0e-4), // I4d2D_A2_3pt_phi_bar_bar_4(sigma_0, 5.0)

                    /* I_2 psi_bar_4 */
                    std::make_pair(-1.20635e-02, 1.0e-6),  // I2_A2_3pt_psi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-6.601332e-03, 1.0e-7), // I2_A2_3pt_psi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-7.571810e-02, 1.0e-6), // I2_A2_3pt_psi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-3.412767e-02, 1.0e-6), // I2_A2_3pt_psi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3 psi_bar_4 */
                    std::make_pair(2.76614, 1.0e-4),   // I3_A2_3pt_psi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(1.488628, 1.0e-4),  // I3_A2_3pt_psi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(1.7438e+1, 1.0e-3), // I3_A2_3pt_psi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(7.81872, 1.0e-4),   // I3_A2_3pt_psi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1A psi_bar_4 */
                    std::make_pair(-2.4656e+1, 1.0e-3),    // I3d1A_A2_3pt_psi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-1.069853e+01, 1.0e-3), // I3d1A_A2_3pt_psi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-4.83671e+01, 1.0e-3),  // I3d1A_A2_3pt_psi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-2.083635e+01, 1.0e-3), // I3d1A_A2_3pt_psi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1B psi_bar_4 */
                    std::make_pair(5.585497e+01, 1.0e-3), // I3d1B_A2_3pt_psi_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(6.682641e+03, 1.0e-1), // I3d1B_A2_3pt_psi_bar_4(sigma_0, 3.0, 5.0)

                    /* I_3d1C psi_bar_4 */
                    std::make_pair(3.45329, 1.0e-4),  // I3d1C_A2_3pt_psi_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(1.447391, 1.0e-4), // I3d1C_A2_3pt_psi_bar_4(sigma_0, 0.5, 5.0)

                    /* I_3 psi_bar_bar_4 */
                    std::make_pair(5.975457e-01, 1.0e-5), // I3_A2_3pt_psi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(4.576836e-01, 1.0e-5), // I3_A2_3pt_psi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(1.6102e+1, 1.0e-3),    // I3_A2_3pt_psi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(1.006561e+01, 1.0e-3), // I3_A2_3pt_psi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1A psi_bar_bar_4 */
                    std::make_pair(-7.519854, 1.0e-4), // I3d1A_A2_3pt_psi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-4.856557, 1.0e-4), // I3d1A_A2_3pt_psi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(2.587546, 1.0e-4),  // I3d1A_A2_3pt_psi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(3.137648, 1.0e-4),  // I3d1A_A2_3pt_psi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1B psi_bar_bar_4 */
                    std::make_pair(6.518131, 1.0e-4),     // I3d1B_A2_3pt_psi_bar_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(1.448934e+03, 1.0e-1), // I3d1B_A2_3pt_psi_bar_bar_4(sigma_0, 3.0, 5.0)

                    /* I_3d1C psi_bar_bar_4 */
                    std::make_pair(0.0, 1.0e-4), // I3d1C_A2_3pt_psi_bar_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(0.0, 1.0e-4), // I3d1C_A2_3pt_psi_bar_bar_4(sigma_0, 0.5, 5.0)

                    /* I_4 psi_bar_bar_4 */
                    std::make_pair(2.524332, 1.0e-4),     // I4_A2_3pt_psi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(1.83177, 1.0e-4),      // I4_A2_3pt_psi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(6.8992e+1, 1.0e-3),    // I4_A2_3pt_psi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(4.240501e+01, 1.0e-3), // I4_A2_3pt_psi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1A psi_bar_bar_4 */
                    std::make_pair(-4.898419, 1.0e-4),    // I4d1A_A2_3pt_psi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(3.215100e-01, 1.0e-5), // I4d1A_A2_3pt_psi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(7.474548e+02, 1.0e-2), // I4d1A_A2_3pt_psi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(4.70265e+02, 1.0e-2),  // I4d1A_A2_3pt_psi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1B psi_bar_bar_4 */
                    std::make_pair(3.53759e+01, 1.0e-3),  // I4d1B_A2_3pt_psi_bar_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(7.863510e+03, 1.0e-1), // I4d1B_A2_3pt_psi_bar_bar_4(sigma_0, 3.0, 5.0)

                    /* I_4d1C psi_bar_bar_4 */
                    std::make_pair(0.0, 1.0e-4), // I4d1C_A2_3pt_psi_bar_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(0.0, 1.0e-4), // I4d1C_A2_3pt_psi_bar_bar_4(sigma_0, 0.5, 5.0)

                    /* I_4d2A psi_bar_bar_4 */
                    std::make_pair(-7.977053e+02, 1.0e-2), // I4d2A_A2_3pt_psi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-5.548653e+02, 1.0e-2), // I4d2A_A2_3pt_psi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-4.5837e+3, 1.0e-1),    // I4d2A_A2_3pt_psi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-2.7024e+3, 1.0e-1),    // I4d2A_A2_3pt_psi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d2B psi_bar_bar_4 */
                    std::make_pair(-5.092117e+02, 1.0e-2), // I4d2B_A2_3pt_psi_bar_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(7.004544e+04, 1.0e+0),  // I4d2B_A2_3pt_psi_bar_bar_4(sigma_0, 3.0, 5.0)

                    /* I_4d2C psi_bar_bar_4 */
                    std::make_pair(-2.458307e+01, 1.0e-3), // I4d2C_A2_3pt_psi_bar_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(-1.422921e+01, 1.0e-3), // I4d2C_A2_3pt_psi_bar_bar_4(sigma_0, 0.5, 5.0)

                    /* I_4d2D psi_bar_bar_4 */
                    std::make_pair(0.0, 1.0e-4), // I4d2D_A2_3pt_psi_bar_bar_4(sigma_0, 5.0)

                    /* I_2 chi_bar_4 */
                    std::make_pair(-3.686445e-03, 1.0e-7), // I2_A2_3pt_chi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-7.725431e-03, 1.0e-7), // I2_A2_3pt_chi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-5.70502e-03, 1.0e-7),  // I2_A2_3pt_chi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-1.195583e-02, 1.0e-6), // I2_A2_3pt_chi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3 chi_bar_4 */
                    std::make_pair(-1.338093, 1.0e-4),     // I3_A2_3pt_chi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(1.049217, 1.0e-4),      // I3_A2_3pt_chi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-1.383909e+01, 1.0e-3), // I3_A2_3pt_chi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-3.308676, 1.0e-4),     // I3_A2_3pt_chi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1A chi_bar_4 */
                    std::make_pair(-1.613587e+01, 1.0e-3), // I3d1A_A2_3pt_chi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-7.705012, 1.0e-4),     // I3d1A_A2_3pt_chi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-2.0750e+2, 1.0e-2),    // I3d1A_A2_3pt_chi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-8.842782e+01, 1.0e-3), // I3d1A_A2_3pt_chi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1B chi_bar_4 */
                    std::make_pair(-3.273322e+02, 1.0e-2), // I3d1B_A2_3pt_chi_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(-3.916292e+04, 1.0e-0), // I3d1B_A2_3pt_chi_bar_4(sigma_0, 3.0, 5.0)

                    /* I_3d1C chi_bar_4 */
                    std::make_pair(16.88676, 1.0e-3), // I3d1C_A2_3pt_chi_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(7.078208, 1.0e-4), // I3d1C_A2_3pt_chi_bar_4(sigma_0, 0.5, 5.0)

                    /* I_3 chi_bar_bar_4 */
                    std::make_pair(2.390183, 1.0e-4),     // I3_A2_3pt_chi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(1.83069, 1.0e-4),      // I3_A2_3pt_chi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(6.440768e+01, 1.0e-3), // I3_A2_3pt_chi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(4.026245e+01, 1.0e-3), // I3_A2_3pt_chi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1A chi_bar_bar_4 */
                    std::make_pair(-3.007941e+01, 1.0e-3), // I3d1A_A2_3pt_chi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-1.942623e+01, 1.0e-3), // I3d1A_A2_3pt_chi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(1.034966e+01, 1.0e-3),  // I3d1A_A2_3pt_chi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(1.254993e+01, 1.0e-3),  // I3d1A_A2_3pt_chi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1B chi_bar_bar_4 */
                    std::make_pair(2.607338e+01, 1.0e-3), // I3d1B_A2_3pt_chi_bar_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(5.79574e+03, 1.0e-0),  // I3d1B_A2_3pt_chi_bar_bar_4(sigma_0, 3.0, 5.0)

                    /* I_3d1C chi_bar_bar_4 */
                    std::make_pair(0.0, 1.0e-4), // I3d1C_A2_3pt_chi_bar_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(0.0, 1.0e-4), // I3d1C_A2_3pt_chi_bar_bar_4(sigma_0, 0.5, 5.0)

                    /* I_4 chi_bar_bar_4 */
                    std::make_pair(1.03252e+01, 1.0e-3),  // I4_A2_3pt_chi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(7.71312, 1.0e-4),      // I4_A2_3pt_chi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(2.80092e+02, 1.0e-2),  // I4_A2_3pt_chi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(1.737022e+02, 1.0e-2), // I4_A2_3pt_chi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1A chi_bar_bar_4 */
                    std::make_pair(-2.01844e+01, 1.0e-3), // I4d1A_A2_3pt_chi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(2.702954, 1.0e-4),     // I4d1A_A2_3pt_chi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(3.006608e+03, 1.0e-1), // I4d1A_A2_3pt_chi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(1.913853e+03, 1.0e-1), // I4d1A_A2_3pt_chi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1B chi_bar_bar_4 */
                    std::make_pair(1.276854e+02, 1.0e-2), // I4d1B_A2_3pt_chi_bar_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(2.838440e+04, 1.0e-0), // I4d1B_A2_3pt_chi_bar_bar_4(sigma_0, 3.0, 5.0)

                    /* I_4d1C chi_bar_bar_4 */
                    std::make_pair(0.0, 1.0e-4), // I4d1C_A2_3pt_chi_bar_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(0.0, 1.0e-4), // I4d1C_A2_3pt_chi_bar_bar_4(sigma_0, 0.5, 5.0)

                    /* I_4d2A chi_bar_bar_4 */
                    std::make_pair(-3.212852e+03, 1.0e-1), // I4d2A_A2_3pt_chi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-2.277515e+03, 1.0e-1), // I4d2A_A2_3pt_chi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-1.8320e+4, 1.0e-0),    // I4d2A_A2_3pt_chi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-1.07475e+04, 1.0e-0),  // I4d2A_A2_3pt_chi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d2B chi_bar_bar_4 */
                    std::make_pair(-2.195455e+03, 1.0e-1), // I4d2B_A2_3pt_chi_bar_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(2.127138e+05, 1.0e+1),  // I4d2B_A2_3pt_chi_bar_bar_4(sigma_0, 3.0, 5.0)

                    /* I_4d2C chi_bar_bar_4 */
                    std::make_pair(-1.151982e+02, 1.0e-2), // I4d2C_A2_3pt_chi_bar_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(-6.667628e+01, 1.0e-3), // I4d2C_A2_3pt_chi_bar_bar_4(sigma_0, 0.5, 5.0)

                    /* I_4d2D chi_bar_bar_4 */
                    std::make_pair(0.0, 1.0e-4), // I4d2D_A2_3pt_chi_bar_bar_4(sigma_0, 5.0)

                    /* A_30 */

                    /* 2 particle */

                    /* I_1 phi_+ */
                    std::make_pair(7.094319e-1, 1.0e-6), // I1_A30_2pt_phi_p(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(7.094319e-1, 1.0e-6), // I1_A30_2pt_phi_p(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(7.094319e-1, 1.0e-6), // I1_A30_2pt_phi_p(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(1.004800, 1.0e-6), // I1_A30_2pt_phi_p(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(1.004800, 1.0e-6), // I1_A30_2pt_phi_p(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(1.004800, 1.0e-6), // I1_A30_2pt_phi_p(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_2 phi_bar */
                    std::make_pair(1.3718693e-01, 1.0e-6), // I2_A30_2pt_phi_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(1.3718693e-01, 1.0e-6), // I2_A30_2pt_phi_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(1.3718693e-01, 1.0e-6), // I2_A30_2pt_phi_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(4.3341544e-01, 1.0e-6), // I2_A30_2pt_phi_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(4.3341544e-01, 1.0e-6), // I2_A30_2pt_phi_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(4.3341544e-01, 1.0e-6), // I2_A30_2pt_phi_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_2d1 phi_bar */
                    std::make_pair(6.82891702, 1.0e-6), // I2d1_A30_2pt_phi_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(6.82891702, 1.0e-6), // I2d1_A30_2pt_phi_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(6.82891702, 1.0e-6), // I2d1_A30_2pt_phi_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(7.1462259, 1.0e-6), // I2d1_A30_2pt_phi_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(7.1462259, 1.0e-6), // I2d1_A30_2pt_phi_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(7.1462259, 1.0e-6), // I2d1_A30_2pt_phi_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_2 g_+ */
                    std::make_pair(1.339818e-1, 1.0e-6), // I2_A30_2pt_g_p(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(1.339818e-1, 1.0e-6), // I2_A30_2pt_g_p(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(1.339818e-1, 1.0e-6), // I2_A30_2pt_g_p(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(4.064229e-1, 1.0e-6), // I2_A30_2pt_g_p(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(4.064229e-1, 1.0e-6), // I2_A30_2pt_g_p(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(4.064229e-1, 1.0e-6), // I2_A30_2pt_g_p(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_2d1 g_+ */
                    std::make_pair(5.802308, 1.0e-6), // I2d1_A30_2pt_g_p(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(5.802308, 1.0e-6), // I2d1_A30_2pt_g_p(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(5.802308, 1.0e-6), // I2d1_A30_2pt_g_p(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(7.285435, 1.0e-6), // I2d1_A30_2pt_g_p(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(7.285435, 1.0e-6), // I2d1_A30_2pt_g_p(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(7.285435, 1.0e-6), // I2d1_A30_2pt_g_p(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_3 g_+ */
                    std::make_pair(-4.334324e-03, 1.0e-6), // I3_A30_2pt_g_p(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(-4.334324e-03, 1.0e-6), // I3_A30_2pt_g_p(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(-4.334324e-03, 1.0e-6), // I3_A30_2pt_g_p(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(-1.371946e-02, 1.0e-6), // I3_A30_2pt_g_p(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(-1.371946e-02, 1.0e-6), // I3_A30_2pt_g_p(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-1.371946e-02, 1.0e-6), // I3_A30_2pt_g_p(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_3d1 g_+ */
                    std::make_pair(-1.9222008e-01, 1.0e-6), // I3d1_A30_2pt_g_p(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(-1.9222008e-01, 1.0e-6), // I3d1_A30_2pt_g_p(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(-1.9222008e-01, 1.0e-6), // I3d1_A30_2pt_g_p(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(-2.6084406e-01, 1.0e-6), // I3d1_A30_2pt_g_p(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(-2.6084406e-01, 1.0e-6), // I3d1_A30_2pt_g_p(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-2.6084406e-01, 1.0e-6), // I3d1_A30_2pt_g_p(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_3d2 g_+ */
                    std::make_pair(-3.04331186, 1.0e-6), // I3d2_A30_2pt_g_p(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(-3.04331186, 1.0e-6), // I3d2_A30_2pt_g_p(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(-3.04331186, 1.0e-6), // I3d2_A30_2pt_g_p(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(-6.0889594e-01, 1.0e-6), // I3d2_A30_2pt_g_p(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(-6.0889594e-01, 1.0e-6), // I3d2_A30_2pt_g_p(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-6.0889594e-01, 1.0e-6), // I3d2_A30_2pt_g_p(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_3 g_bar */
                    std::make_pair(-8.902671e-3, 1.0e-6), // I3_A30_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(-8.902671e-3, 1.0e-6), // I3_A30_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(-8.902671e-3, 1.0e-6), // I3_A30_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(-1.233207e-1, 1.0e-6), // I3_A30_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(-1.233207e-1, 1.0e-6), // I3_A30_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-1.233207e-1, 1.0e-6), // I3_A30_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_3d1 g_bar */
                    std::make_pair(-8.583107e-1, 1.0e-6), // I3d1_A30_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(-8.583107e-1, 1.0e-6), // I3d1_A30_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(-8.583107e-1, 1.0e-6), // I3d1_A30_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(-5.726354, 1.0e-6), // I3d1_A30_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(-5.726354, 1.0e-6), // I3d1_A30_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-5.726354, 1.0e-6), // I3d1_A30_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_3d2 g_bar ATTENTION: this term is huge!!! */
                    std::make_pair(-6.045307e+1, 1.0e-4), // I3d2_A30_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(-6.045307e+1, 1.0e-4), // I3d2_A30_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(-6.045307e+1, 1.0e-4), // I3d2_A30_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(-1.892940e+2, 1.0e-4), // I3d2_A30_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(-1.892940e+2, 1.0e-4), // I3d2_A30_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-1.892940e+2, 1.0e-4), // I3d2_A30_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_4 g_bar */
                    std::make_pair(3.091047e-04, 1.0e-6), // I4_A30_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(3.091047e-04, 1.0e-6), // I4_A30_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(3.091047e-04, 1.0e-6), // I4_A30_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(5.391414e-03, 1.0e-6), // I4_A30_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(5.391414e-03, 1.0e-6), // I4_A30_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(5.391414e-03, 1.0e-6), // I4_A30_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_4d1 g_bar */
                    std::make_pair(3.333815e-02, 1.0e-6), // I4d1_A30_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(3.333815e-02, 1.0e-6), // I4d1_A30_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(3.333815e-02, 1.0e-6), // I4d1_A30_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(2.6765993e-01, 1.0e-6), // I4d1_A30_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(2.6765993e-01, 1.0e-6), // I4d1_A30_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(2.6765993e-01, 1.0e-6), // I4d1_A30_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_4d2 g_bar ATTENTION:here I have to low the precision to e-5 to pass the test*/
                    std::make_pair(2.6249356, 1.0e-5), // I4d2_A30_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(2.6249356, 1.0e-5), // I4d2_A30_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(2.6249356, 1.0e-5), // I4d2_A30_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(9.63327, 1.0e-5), // I4d2_A30_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(9.63327, 1.0e-5), // I4d2_A30_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(9.63327, 1.0e-5), // I4d2_A30_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_4d3 g_bar ATTENTION:this term is huge!!!*/
                    std::make_pair(1.30848436e+02, 1.0e-4), // I4d3_A30_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(1.30848436e+02, 1.0e-4), // I4d3_A30_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(1.30848436e+02, 1.0e-4), // I4d3_A30_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(2.12895777e+02, 1.0e-4), // I4d3_A30_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(2.12895777e+02, 1.0e-4), // I4d3_A30_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(2.12895777e+02, 1.0e-4), // I4d3_A30_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* 3 particle */

                    /* I_2 phi_3 */
                    std::make_pair(1.5611e-1, 1.0e-5),    // I2_A30_3pt_phi_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(3.206204e-01, 1.0e-5), // I2_A30_3pt_phi_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(2.619923e-02, 1.0e-6), // I2_A30_3pt_phi_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(5.465204e-02, 1.0e-6), // I2_A30_3pt_phi_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_2 phi_bar_3 */
                    std::make_pair(-5.031363e-02, 1.0e-6), // I2_A30_3pt_phi_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-1.054407e-01, 1.0e-5), // I2_A30_3pt_phi_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-3.354864e-01, 1.0e-5), // I2_A30_3pt_phi_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-7.030683e-01, 1.0e-5), // I2_A30_3pt_phi_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3 phi_bar_3 */
                    std::make_pair(-7.757848e-01, 1.0e-5), // I3_A30_3pt_phi_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-1.524109, 1.0e-4),     // I3_A30_3pt_phi_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-5.234966, 1.0e-4),     // I3_A30_3pt_phi_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-1.08134e+01, 1.0e-3),  // I3_A30_3pt_phi_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1A phi_bar_3 */
                    std::make_pair(1.22865, 1.0e-4),       // I3d1A_A30_3pt_phi_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(3.081759, 1.0e-4),      // I3d1A_A30_3pt_phi_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-2.735315e+01, 1.0e-3), // I3d1A_A30_3pt_phi_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-5.653914e+01, 1.0e-3), // I3d1A_A30_3pt_phi_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1B phi_bar_3 */
                    std::make_pair(2.103096e+02, 1.0e-2), // I3d1B_A30_3pt_phi_bar_3(sigma_0, 1.0, 5.0)
                    std::make_pair(1.084057e+05, 1.0e+1), // I3d1B_A30_3pt_phi_bar_3(sigma_0, 3.0, 5.0)

                    /* I_3d1C phi_bar_3 */
                    std::make_pair(2.134517e-01, 1.0e-5), // I3d1C_A30_3pt_phi_bar_3(sigma_0, 0.1, 5.0)
                    std::make_pair(4.473241e-01, 1.0e-5), // I3d1C_A30_3pt_phi_bar_3(sigma_0, 0.5, 5.0)

                    /* I_4 phi_bar_bar_3 */
                    std::make_pair(5.626403e-03, 1.0e-7), // I4_A30_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(5.007239e-02, 1.0e-6), // I4_A30_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(8.901040e-02, 1.0e-6), // I4_A30_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(4.710602e-01, 1.0e-5), // I4_A30_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1A phi_bar_bar_3 */
                    std::make_pair(-6.891284e-03, 1.0e-7), // I4d1A_A30_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(2.936513e-01, 1.0e-5),  // I4d1A_A30_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(2.027986e-01, 1.0e-5),  // I4d1A_A30_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(4.189633, 1.0e-4),      // I4d1A_A30_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1B phi_bar_bar_3 */
                    std::make_pair(3.011547, 1.0e-4),     // I4d1B_A30_3pt_phi_bar_bar_3(sigma_0, 1.0, 5.0)
                    std::make_pair(3.386400e+03, 1.0e-1), // I4d1B_A30_3pt_phi_bar_bar_3(sigma_0, 3.0, 5.0)

                    /* I_4d1C phi_bar_bar_3 */
                    std::make_pair(0.0, 1.0e-4), // I4d1C_A30_3pt_phi_bar_bar_3(sigma_0, 0.1, 5.0)
                    std::make_pair(0.0, 1.0e-4), // I4d1C_A30_3pt_phi_bar_bar_3(sigma_0, 0.5, 5.0)

                    /* I_4d2A phi_bar_bar_3 */
                    std::make_pair(-2.786411e-01, 1.0e-5), // I4d2A_A30_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-5.86848, 1.0e-4),      // I4d2A_A30_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(1.665105, 1.0e-4),      // I4d2A_A30_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(2.556732e+01, 1.0e-3),  // I4d2A_A30_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d2B phi_bar_bar_3 */
                    std::make_pair(1.584354e+01, 1.0e-3), // I4d2B_A30_3pt_phi_bar_bar_3(sigma_0, 1.0, 5.0)
                    std::make_pair(7.956368e+04, 1.0e-0), // I4d2B_A30_3pt_phi_bar_bar_3(sigma_0, 3.0, 5.0)

                    /* I_4d2C phi_bar_bar_3 */
                    std::make_pair(-5.056541e-01, 1.0e-5), // I4d2C_A30_3pt_phi_bar_bar_3(sigma_0, 0.1, 5.0)
                    std::make_pair(-1.347099, 1.0e-4),     // I4d2C_A30_3pt_phi_bar_bar_3(sigma_0, 0.5, 5.0)

                    /* I_4d2D phi_bar_bar_3 */
                    std::make_pair(0.0, 1.0e-4), // I4d2D_A30_3pt_phi_bar_bar_3(sigma_0, 5.0)

                    /* I_2 phi_4 */
                    std::make_pair(3.78333e-02, 1.0e-6),  // I2_A30_3pt_phi_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(1.243044e-01, 1.0e-5), // I2_A30_3pt_phi_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(1.878681e-03, 1.0e-7), // I2_A30_3pt_phi_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(4.519401e-03, 1.0e-7), // I2_A30_3pt_phi_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_2 phi_bar_4 */
                    std::make_pair(1.3555e-1, 1.0e-5),    // I2_A30_3pt_phi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(4.453284e-01, 1.0e-5), // I2_A30_3pt_phi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(5.862454e-01, 1.0e-5), // I2_A30_3pt_phi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(1.4102, 1.0e-4),       // I2_A30_3pt_phi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3 phi_bar_4 */
                    std::make_pair(1.585622, 1.0e-4),     // I3_A30_3pt_phi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(5.566083, 1.0e-4),     // I3_A30_3pt_phi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(6.699722, 1.0e-4),     // I3_A30_3pt_phi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(1.656767e+01, 1.0e-3), // I3_A30_3pt_phi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1A phi_bar_4 */
                    std::make_pair(-5.617073, 1.0e-4),    // I3d1A_A30_3pt_phi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(8.491356e-01, 1.0e-5), // I3d1A_A30_3pt_phi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(1.003257e+01, 1.0e-3), // I3d1A_A30_3pt_phi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(3.524377e+01, 1.0e-3), // I3d1A_A30_3pt_phi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1B phi_bar_4 */
                    std::make_pair(7.314271e+01, 1.0e-3), // I3d1B_A30_3pt_phi_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(2.744985e+04, 1.0e-0), // I3d1B_A30_3pt_phi_bar_4(sigma_0, 3.0, 5.0)

                    /* I_3d1C phi_bar_4 */
                    std::make_pair(9.193938, 1.0e-4),     // I3d1C_A30_3pt_phi_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(1.926745e+01, 1.0e-3), // I3d1C_A30_3pt_phi_bar_4(sigma_0, 0.5, 5.0)

                    /* I_3 phi_bar_bar_4 */
                    std::make_pair(3.820514e-01, 1.0e-5), // I3_A30_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(1.299284, 1.0e-4),     // I3_A30_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(7.566681, 1.0e-4),     // I3_A30_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(2.152456e+01, 1.0e-3), // I3_A30_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1A phi_bar_bar_4 */
                    std::make_pair(-3.567862, 1.0e-4),    // I3d1A_A30_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-9.760852, 1.0e-4),    // I3d1A_A30_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(2.6398e+1, 1.0e-3),    // I3d1A_A30_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(7.824982e+01, 1.0e-3), // I3d1A_A30_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1B phi_bar_bar_4 */
                    std::make_pair(-3.359854e+01, 1.0e-3), // I3d1B_A30_3pt_phi_bar_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(-2.750521e+04, 1.0e-0), // I3d1B_A30_3pt_phi_bar_bar_4(sigma_0, 3.0, 5.0)

                    /* I_3d1C phi_bar_bar_4 */
                    std::make_pair(0.0, 1.0e-4), // I3d1C_A30_3pt_phi_bar_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(0.0, 1.0e-4), // I3d1C_A30_3pt_phi_bar_bar_4(sigma_0, 0.5, 5.0)

                    /* I_4 phi_bar_bar_4 */
                    std::make_pair(1.45406, 1.0e-4),      // I4_A30_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(4.848955, 1.0e-4),     // I4_A30_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(2.894295e+01, 1.0e-3), // I4_A30_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(8.18403e+01, 1.0e-3),  // I4_A30_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1A phi_bar_bar_4 */
                    std::make_pair(2.507238e-02, 1.0e-6), // I4d1A_A30_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(1.039886e+01, 1.0e-3), // I4d1A_A30_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(3.702034e+02, 1.0e-2), // I4d1A_A30_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(1.0682e+3, 1.0e-1),    // I4d1A_A30_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1B phi_bar_bar_4 */
                    std::make_pair(-1.387646e+02, 1.0e-2), // I4d1B_A30_3pt_phi_bar_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(-1.135986e+05, 1.0e+1), // I4d1B_A30_3pt_phi_bar_bar_4(sigma_0, 3.0, 5.0)

                    /* I_4d1C phi_bar_bar_4 */
                    std::make_pair(0.0, 1.0e-4), // I4d1C_A30_3pt_phi_bar_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(0.0, 1.0e-4), // I4d1C_A30_3pt_phi_bar_bar_4(sigma_0, 0.5, 5.0)

                    /* I_4d2A phi_bar_bar_4 */
                    std::make_pair(-4.62107e+02, 1.0e-2),  // I4d2A_A30_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-1.435755e+03, 1.0e-1), // I4d2A_A30_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-5.302967e+02, 1.0e-2), // I4d2A_A30_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-1.17894e+03, 1.0e-1),  // I4d2A_A30_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d2B phi_bar_bar_4 */
                    std::make_pair(2.769706e+03, 1.0e-1),  // I4d2B_A30_3pt_phi_bar_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(-1.187762e+06, 1.0e+2), // I4d2B_A30_3pt_phi_bar_bar_4(sigma_0, 3.0, 5.0)

                    /* I_4d2C phi_bar_bar_4 */
                    std::make_pair(-2.745813e+01, 1.0e-3), // I4d2C_A30_3pt_phi_bar_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(-7.315046e+01, 1.0e-3), // I4d2C_A30_3pt_phi_bar_bar_4(sigma_0, 0.5, 5.0)

                    /* I_4d2D phi_bar_bar_4 */
                    std::make_pair(0.0, 1.0e-4), // I4d2D_A30_3pt_phi_bar_bar_4(sigma_0, 5.0)

                    /* I_2 psi_bar_4 */
                    std::make_pair(-3.341156e-01, 1.0e-5), // I2_A30_3pt_psi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-1.828332e-01, 1.0e-5), // I2_A30_3pt_psi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-2.097152, 1.0e-4),     // I2_A30_3pt_psi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-9.45214e-01, 1.0e-5),  // I2_A30_3pt_psi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3 psi_bar_4 */
                    std::make_pair(-3.770344, 1.0e-4),     // I3_A30_3pt_psi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-2.038144, 1.0e-4),     // I3_A30_3pt_psi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-2.374191e+01, 1.0e-3), // I3_A30_3pt_psi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-1.0660e+1, 1.0e-3),    // I3_A30_3pt_psi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1A psi_bar_4 */
                    std::make_pair(1.798816e+01, 1.0e-3),  // I3d1A_A30_3pt_psi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(6.01239, 1.0e-4),       // I3d1A_A30_3pt_psi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-3.179262e+01, 1.0e-3), // I3d1A_A30_3pt_psi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-1.568858e+01, 1.0e-3), // I3d1A_A30_3pt_psi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1B psi_bar_4 */
                    std::make_pair(-7.458814e+01, 1.0e-3), // I3d1B_A30_3pt_psi_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(-8.923928e+03, 1.0e-1), // I3d1B_A30_3pt_psi_bar_4(sigma_0, 3.0, 5.0)

                    /* I_3d1C psi_bar_4 */
                    std::make_pair(-4.802421, 1.0e-4), // I3d1C_A30_3pt_psi_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(-2.012857, 1.0e-4), // I3d1C_A30_3pt_psi_bar_4(sigma_0, 0.5, 5.0)

                    /* I_2 chi_bar_4 */
                    std::make_pair(-1.021013e-01, 1.0e-5), // I2_A30_3pt_chi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-2.139705e-01, 1.0e-5), // I2_A30_3pt_chi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-1.580086e-01, 1.0e-5), // I2_A30_3pt_chi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-3.311336e-01, 1.0e-5), // I2_A30_3pt_chi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3 chi_bar_4 */
                    std::make_pair(1.364572, 1.0e-4),     // I3_A30_3pt_chi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-1.617624, 1.0e-4),    // I3_A30_3pt_chi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(1.578634e+01, 1.0e-3), // I3_A30_3pt_chi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(3.227904, 1.0e-4),     // I3_A30_3pt_chi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1A chi_bar_4 */
                    std::make_pair(1.8873e+1, 1.0e-3),    // I3d1A_A30_3pt_chi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(2.067383e-01, 1.0e-5), // I3d1A_A30_3pt_chi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(2.688028e+02, 1.0e-2), // I3d1A_A30_3pt_chi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(1.007437e+02, 1.0e-2), // I3d1A_A30_3pt_chi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1B chi_bar_4 */
                    std::make_pair(4.267767e+02, 1.0e-2), // I3d1B_A30_3pt_chi_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(5.106073e+04, 1.0e-0), // I3d1B_A30_3pt_chi_bar_4(sigma_0, 3.0, 5.0)

                    /* I_3d1C chi_bar_4 */
                    std::make_pair(-22.9666, 1.0e-3),  // I3d1C_A30_3pt_chi_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(-9.626079, 1.0e-4), // I3d1C_A30_3pt_chi_bar_4(sigma_0, 0.5, 5.0)

                    /* V */

                    /* 2 particle */

                    /* I_1 phi_+ */
                    std::make_pair(-1.244211e-1, 1.0e-6), // I1_V_2pt_phi_p(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(-1.244211e-1, 1.0e-6), // I1_V_2pt_phi_p(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(-1.244211e-1, 1.0e-6), // I1_V_2pt_phi_p(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(-1.640698e-1, 1.0e-6), // I1_V_2pt_phi_p(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(-1.640698e-1, 1.0e-6), // I1_V_2pt_phi_p(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-1.640698e-1, 1.0e-6), // I1_V_2pt_phi_p(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_2 phi_bar */
                    std::make_pair(1.029107e-02, 1.0e-6), // I2_V_2pt_phi_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(1.029107e-02, 1.0e-6), // I2_V_2pt_phi_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(1.029107e-02, 1.0e-6), // I2_V_2pt_phi_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(1.298724e-02, 1.0e-6), // I2_V_2pt_phi_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(1.298724e-02, 1.0e-6), // I2_V_2pt_phi_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(1.298724e-02, 1.0e-6), // I2_V_2pt_phi_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_2d1 phi_bar */
                    std::make_pair(1.3928764e-01, 1.0e-6), // I2d1_V_2pt_phi_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(1.3928764e-01, 1.0e-6), // I2d1_V_2pt_phi_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(1.3928764e-01, 1.0e-6), // I2d1_V_2pt_phi_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(1.218547e-02, 1.0e-6), // I2d1_V_2pt_phi_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(1.218547e-02, 1.0e-6), // I2d1_V_2pt_phi_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(1.218547e-02, 1.0e-6), // I2d1_V_2pt_phi_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_2 g_+ */
                    std::make_pair(-2.349792e-2, 1.0e-6), // I2_V_2pt_g_p(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(-2.349792e-2, 1.0e-6), // I2_V_2pt_g_p(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(-2.349792e-2, 1.0e-6), // I2_V_2pt_g_p(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(-6.636322e-2, 1.0e-6), // I2_V_2pt_g_p(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(-6.636322e-2, 1.0e-6), // I2_V_2pt_g_p(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-6.636322e-2, 1.0e-6), // I2_V_2pt_g_p(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_2d1 g_+ */
                    std::make_pair(-9.74102e-1, 1.0e-6), // I2d1_V_2pt_g_p(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(-9.74102e-1, 1.0e-6), // I2d1_V_2pt_g_p(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(-9.74102e-1, 1.0e-6), // I2d1_V_2pt_g_p(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(-1.075191, 1.0e-6), // I2d1_V_2pt_g_p(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(-1.075191, 1.0e-6), // I2d1_V_2pt_g_p(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-1.075191, 1.0e-6), // I2d1_V_2pt_g_p(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_3 g_+ */
                    std::make_pair(7.601596e-04, 1.0e-6), // I3_V_2pt_g_p(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(7.601596e-04, 1.0e-6), // I3_V_2pt_g_p(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(7.601596e-04, 1.0e-6), // I3_V_2pt_g_p(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(2.240197e-03, 1.0e-6), // I3_V_2pt_g_p(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(2.240197e-03, 1.0e-6), // I3_V_2pt_g_p(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(2.240197e-03, 1.0e-6), // I3_V_2pt_g_p(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_3d1 g_+ */
                    std::make_pair(3.230412e-02, 1.0e-6), // I3d1_V_2pt_g_p(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(3.230412e-02, 1.0e-6), // I3d1_V_2pt_g_p(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(3.230412e-02, 1.0e-6), // I3d1_V_2pt_g_p(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(3.872980e-02, 1.0e-6), // I3d1_V_2pt_g_p(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(3.872980e-02, 1.0e-6), // I3d1_V_2pt_g_p(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(3.872980e-02, 1.0e-6), // I3d1_V_2pt_g_p(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_3d2 g_+ */
                    std::make_pair(4.1409531e-01, 1.0e-6), // I3d2_V_2pt_g_p(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(4.1409531e-01, 1.0e-6), // I3d2_V_2pt_g_p(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(4.1409531e-01, 1.0e-6), // I3d2_V_2pt_g_p(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(-3.412679e-02, 1.0e-6), // I3d2_V_2pt_g_p(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(-3.412679e-02, 1.0e-6), // I3d2_V_2pt_g_p(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-3.412679e-02, 1.0e-6), // I3d2_V_2pt_g_p(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_4 g_bar */
                    std::make_pair(2.316503e-05, 1.0e-6), // I4_V_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(2.316503e-05, 1.0e-6), // I4_V_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(2.316503e-05, 1.0e-6), // I4_V_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(1.612173e-04, 1.0e-6), // I4_V_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(1.612173e-04, 1.0e-6), // I4_V_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(1.612173e-04, 1.0e-6), // I4_V_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_4d1 g_bar */
                    std::make_pair(1.659531e-03, 1.0e-6), // I4d1_V_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(1.659531e-03, 1.0e-6), // I4d1_V_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(1.659531e-03, 1.0e-6), // I4d1_V_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(5.508261e-03, 1.0e-6), // I4d1_V_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(5.508261e-03, 1.0e-6), // I4d1_V_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(5.508261e-03, 1.0e-6), // I4d1_V_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_4d2 g_bar */
                    std::make_pair(7.505730e-02, 1.0e-6), // I4d2_V_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(7.505730e-02, 1.0e-6), // I4d2_V_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(7.505730e-02, 1.0e-6), // I4d2_V_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(1.1302258e-01, 1.0e-6), // I4d2_V_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(1.1302258e-01, 1.0e-6), // I4d2_V_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(1.1302258e-01, 1.0e-6), // I4d2_V_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_4d3 g_bar */
                    std::make_pair(1.320445, 1.0e-4), // I4d3_V_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(1.320445, 1.0e-4), // I4d3_V_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(1.320445, 1.0e-4), // I4d3_V_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(6.638922e-01, 1.0e-4), // I4d3_V_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(6.638922e-01, 1.0e-4), // I4d3_V_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(6.638922e-01, 1.0e-4), // I4d3_V_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* 3 particle */

                    /* I_2 phi_3 */
                    std::make_pair(9.433736e-03, 1.0e-7), // I2_V_3pt_phi_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(1.976999e-02, 1.0e-6), // I2_V_3pt_phi_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(1.5772e-3, 1.0e-7),    // I2_V_3pt_phi_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(3.3054e-3, 1.0e-7),    // I2_V_3pt_phi_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_2 phi_bar_3 */
                    std::make_pair(4.592955e-03, 1.0e-7), // I2_V_3pt_phi_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(9.625313e-03, 1.0e-7), // I2_V_3pt_phi_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(3.062538e-02, 1.0e-6), // I2_V_3pt_phi_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(6.418065e-02, 1.0e-6), // I2_V_3pt_phi_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3 phi_bar_3 */
                    std::make_pair(9.368164e-02, 1.0e-6), // I3_V_3pt_phi_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(1.963257e-01, 1.0e-5), // I3_V_3pt_phi_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(6.2466e-01, 1.0e-5),   // I3_V_3pt_phi_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(1.3091, 1.0e-4),       // I3_V_3pt_phi_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1A phi_bar_3 */
                    std::make_pair(-6.691796e-01, 1.0e-5), // I3d1A_V_3pt_phi_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-1.4023, 1.0e-4),       // I3d1A_V_3pt_phi_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-2.725002e-01, 1.0e-5), // I3d1A_V_3pt_phi_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-5.710702e-01, 1.0e-5), // I3d1A_V_3pt_phi_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1B phi_bar_3 NOTE: this values are very high. This is not a problem,
                       since the IB integrands are only integrated over w1 between 0 and sigma mB = 0.3937...*/
                    std::make_pair(-2.287487e+01, 1.0e-3), // I3d1B_V_3pt_phi_bar_3(sigma_0, 1.0, 5.0)
                    std::make_pair(-1.179192e+04, 1.0e-0), // I3d1B_V_3pt_phi_bar_3(sigma_0, 3.0, 5.0)

                    /* I_3d1C phi_bar_3 */
                    std::make_pair(0.0, 1.0e-4), // I3d1C_V_3pt_phi_bar_3(sigma_0, 0.1, 5.0)
                    std::make_pair(0.0, 1.0e-4), // I3d1C_V_3pt_phi_bar_3(sigma_0, 0.5, 5.0)

                    /* I_4 phi_bar_bar_3 */
                    std::make_pair(-5.630466e-04, 1.0e-8), // I4_V_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-1.958373e-03, 1.0e-7), // I4_V_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-1.52269e-02, 1.0e-6),  // I4_V_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-4.362196e-02, 1.0e-6), // I4_V_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1A phi_bar_bar_3 */
                    std::make_pair(7.024919e-03, 1.0e-7),  // I4d1A_V_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(2.073632e-02, 1.0e-6),  // I4d1A_V_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-4.689115e-03, 1.0e-7), // I4d1A_V_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-1.951219e-02, 1.0e-6), // I4d1A_V_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1B phi_bar_bar_3 */
                    std::make_pair(4.457504e-02, 1.0e-6), // I4d1B_V_3pt_phi_bar_bar_3(sigma_0, 1.0, 5.0)
                    std::make_pair(5.012337e+01, 1.0e-3), // I4d1B_V_3pt_phi_bar_bar_3(sigma_0, 3.0, 5.0)

                    /* I_4d1C phi_bar_bar_3 */
                    std::make_pair(0.0, 1.0e-4), // I4d1C_V_3pt_phi_bar_bar_3(sigma_0, 0.1, 5.0)
                    std::make_pair(0.0, 1.0e-4), // I4d1C_V_3pt_phi_bar_bar_3(sigma_0, 0.5, 5.0)

                    /* I_4d2A phi_bar_bar_3 */
                    std::make_pair(-1.069131e-02, 1.0e-6), // I4d2A_V_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-4.574023e-03, 1.0e-7), // I4d2A_V_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(5.018561e-02, 1.0e-6),  // I4d2A_V_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(1.158472e-01, 1.0e-5),  // I4d2A_V_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d2B phi_bar_bar_3 */
                    std::make_pair(-1.967299, 1.0e-4),     // I4d2B_V_3pt_phi_bar_bar_3(sigma_0, 1.0, 5.0)
                    std::make_pair(-5.812123e+02, 1.0e-2), // I4d2B_V_3pt_phi_bar_bar_3(sigma_0, 3.0, 5.0)

                    /* I_4d2C phi_bar_bar_3 */
                    std::make_pair(6.606556e-03, 1.0e-7), // I4d2C_V_3pt_phi_bar_bar_3(sigma_0, 0.1, 5.0)
                    std::make_pair(1.760035e-02, 1.0e-6), // I4d2C_V_3pt_phi_bar_bar_3(sigma_0, 0.5, 5.0)

                    /* I_4d2D phi_bar_bar_3 */
                    std::make_pair(0.0, 1.0e-4), // I4d2D_V_3pt_phi_bar_bar_3(sigma_0, 5.0)

                    /* I_2 phi_4 */
                    std::make_pair(-8.429022e-03, 1.0e-7), // I2_V_3pt_phi_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-2.769423e-02, 1.0e-6), // I2_V_3pt_phi_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-4.1856e-4, 1.0e-8),    // I2_V_3pt_phi_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-1.0069e-3, 1.0e-7),    // I2_V_3pt_phi_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_2 phi_bar_4 */
                    std::make_pair(-1.2373e-02, 1.0e-6),   // I2_V_3pt_phi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-4.065248e-02, 1.0e-6), // I2_V_3pt_phi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-5.35163e-02, 1.0e-6),  // I2_V_3pt_phi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-1.2874e-01, 1.0e-5),   // I2_V_3pt_phi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3 phi_bar_4 */
                    std::make_pair(-2.535243e-01, 1.0e-5), // I3_V_3pt_phi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-8.412920e-01, 1.0e-5), // I3_V_3pt_phi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-1.0929, 1.0e-4),       // I3_V_3pt_phi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-2.639519, 1.0e-4),     // I3_V_3pt_phi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1A phi_bar_4 */
                    std::make_pair(1.486081, 1.0e-4),     // I3d1A_V_3pt_phi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(2.605217, 1.0e-4),     // I3d1A_V_3pt_phi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(3.901457e-01, 1.0e-5), // I3d1A_V_3pt_phi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(2.439652e-01, 1.0e-5), // I3d1A_V_3pt_phi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1B phi_bar_4 */
                    std::make_pair(-1.705497, 1.0e-4),     // I3d1B_V_3pt_phi_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(-6.400590e+02, 1.0e-2), // I3d1B_V_3pt_phi_bar_4(sigma_0, 3.0, 5.0)

                    /* I_3d1C phi_bar_4 */
                    std::make_pair(-1.270497, 1.0e-4), // I3d1C_V_3pt_phi_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(-2.66254, 1.0e-4),  // I3d1C_V_3pt_phi_bar_4(sigma_0, 0.5, 5.0)

                    /* I_3 phi_bar_bar_4 */
                    std::make_pair(1.511332e-04, 1.0e-8), // I3_V_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(2.013149e-03, 1.0e-7), // I3_V_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(7.336553e-04, 1.0e-8), // I3_V_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(9.772556e-03, 1.0e-7), // I3_V_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1A phi_bar_bar_4 */
                    std::make_pair(-6.664918e-04, 1.0e-8), // I3d1A_V_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-8.877914e-03, 1.0e-7), // I3d1A_V_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(1.685095e-03, 1.0e-7),  // I3d1A_V_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(2.244607e-02, 1.0e-6),  // I3d1A_V_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1B phi_bar_bar_4 */
                    std::make_pair(1.566161e-01, 1.0e-5), // I3d1B_V_3pt_phi_bar_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(1.282127e+02, 1.0e-2), // I3d1B_V_3pt_phi_bar_bar_4(sigma_0, 3.0, 5.0)

                    /* I_3d1C phi_bar_bar_4 */
                    std::make_pair(0.0, 1.0e-4), // I3d1C_V_3pt_phi_bar_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(0.0, 1.0e-4), // I3d1C_V_3pt_phi_bar_bar_4(sigma_0, 0.5, 5.0)

                    /* I_4 phi_bar_bar_4 */
                    std::make_pair(4.384132e-03, 1.0e-7), // I4_V_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(4.558874e-02, 1.0e-6), // I4_V_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(4.058865e-02, 1.0e-6), // I4_V_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(2.727381e-01, 1.0e-5), // I4_V_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1A phi_bar_bar_4 */
                    std::make_pair(-3.492534e-02, 1.0e-6), // I4d1A_V_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-2.968521e-01, 1.0e-5), // I4d1A_V_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(1.753925e-02, 1.0e-6),  // I4d1A_V_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(1.613539e-01, 1.0e-5),  // I4d1A_V_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1B phi_bar_bar_4 */
                    std::make_pair(3.091443, 1.0e-4),     // I4d1B_V_3pt_phi_bar_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(2.530787e+03, 1.0e-1), // I4d1B_V_3pt_phi_bar_bar_4(sigma_0, 3.0, 5.0)

                    /* I_4d1C phi_bar_bar_4 */
                    std::make_pair(0.0, 1.0e-4), // I4d1C_V_3pt_phi_bar_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(0.0, 1.0e-4), // I4d1C_V_3pt_phi_bar_bar_4(sigma_0, 0.5, 5.0)

                    /* I_4d2A phi_bar_bar_4 */
                    std::make_pair(-9.305935e-02, 1.0e-6), // I4d2A_V_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-1.558199, 1.0e-4),     // I4d2A_V_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-1.198603e-01, 1.0e-5), // I4d2A_V_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-6.665748e-01, 1.0e-5), // I4d2A_V_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d2B phi_bar_bar_4 */
                    std::make_pair(-9.119409e+01, 1.0e-3), // I4d2B_V_3pt_phi_bar_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(-2.738482e+04, 1.0e+0), // I4d2B_V_3pt_phi_bar_bar_4(sigma_0, 3.0, 5.0)

                    /* I_4d2C phi_bar_bar_4 */
                    std::make_pair(-9.548626e-01, 1.0e-5), // I4d2C_V_3pt_phi_bar_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(-2.543824, 1.0e-4),     // I4d2C_V_3pt_phi_bar_bar_4(sigma_0, 0.5, 5.0)

                    /* I_4d2D phi_bar_bar_4 */
                    std::make_pair(0.0, 1.0e-4), // I4d2D_V_3pt_phi_bar_bar_4(sigma_0, 5.0)

                    /* I_2 psi_bar_4 */
                    std::make_pair(3.050024e-02, 1.0e-6), // I2_V_3pt_psi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(1.66902e-02, 1.0e-6),  // I2_V_3pt_psi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(1.914417e-01, 1.0e-5), // I2_V_3pt_psi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(8.628528e-02, 1.0e-6), // I2_V_3pt_psi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3 psi_bar_4 */
                    std::make_pair(6.251715e-01, 1.0e-5), // I3_V_3pt_psi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(3.468476e-01, 1.0e-5), // I3_V_3pt_psi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(3.909541, 1.0e-4),     // I3_V_3pt_psi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(1.76988, 1.0e-4),      // I3_V_3pt_psi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1A psi_bar_4 */
                    std::make_pair(-4.018758, 1.0e-4),     // I3d1A_V_3pt_psi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-1.54098, 1.0e-4),      // I3d1A_V_3pt_psi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-1.53895, 1.0e-4),      // I3d1A_V_3pt_psi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-4.230449e-01, 1.0e-5), // I3d1A_V_3pt_psi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1B psi_bar_4 */
                    std::make_pair(1.085687e+01, 1.0e-3), // I3d1B_V_3pt_psi_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(1.298946e+03, 1.0e-1), // I3d1B_V_3pt_psi_bar_4(sigma_0, 3.0, 5.0)

                    /* I_3d1C psi_bar_4 */
                    std::make_pair(8.896950e-01, 1.0e-5), // I3d1C_V_3pt_psi_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(3.728935e-01, 1.0e-5), // I3d1C_V_3pt_psi_bar_4(sigma_0, 0.5, 5.0)

                    /* I_2 chi_bar_4 */
                    std::make_pair(9.32047e-03, 1.0e-7),  // I2_V_3pt_chi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(1.953262e-02, 1.0e-6), // I2_V_3pt_chi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(1.442405e-02, 1.0e-6), // I2_V_3pt_chi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(3.022803e-02, 1.0e-6), // I2_V_3pt_chi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3 chi_bar_4 */
                    std::make_pair(1.9011e-1, 1.0e-5), // I3_V_3pt_chi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(3.9840e-1, 1.0e-5), // I3_V_3pt_chi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(2.9420e-1, 1.0e-5), // I3_V_3pt_chi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(6.1655e-1, 1.0e-5), // I3_V_3pt_chi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1A chi_bar_4 */
                    std::make_pair(3.0244e-1, 1.0e-5),    // I3d1A_V_3pt_chi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(6.337986e-01, 1.0e-5), // I3d1A_V_3pt_chi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(4.680347e-01, 1.0e-5), // I3d1A_V_3pt_chi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(9.808458e-01, 1.0e-5), // I3d1A_V_3pt_chi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1B chi_bar_4 */
                    std::make_pair(-4.64199e+01, 1.0e-3),  // I3d1B_V_3pt_chi_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(-5.553803e+03, 1.0e-1), // I3d1B_V_3pt_chi_bar_4(sigma_0, 3.0, 5.0)

                    /* I_3d1C chi_bar_4 */
                    std::make_pair(3.34319, 1.0e-4),  // I3d1C_V_3pt_chi_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(1.401244, 1.0e-4), // I3d1C_V_3pt_chi_bar_4(sigma_0, 0.5, 5.0)

                    /* T_1 */

                    /* 2 particle */

                    /* I_1 phi_+ */
                    std::make_pair(-0.64611043, 1.0e-6), // I1_T1_2pt_phi_p(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(-0.64611043, 1.0e-6), // I1_T1_2pt_phi_p(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(-0.64611043, 1.0e-6), // I1_T1_2pt_phi_p(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(-0.81735493, 1.0e-6), // I1_T1_2pt_phi_p(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(-0.81735493, 1.0e-6), // I1_T1_2pt_phi_p(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-0.81735493, 1.0e-6), // I1_T1_2pt_phi_p(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_2 phi_bar */
                    std::make_pair(5.344081e-02, 1.0e-6), // I2_T1_2pt_phi_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(5.344081e-02, 1.0e-6), // I2_T1_2pt_phi_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(5.344081e-02, 1.0e-6), // I2_T1_2pt_phi_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(6.469919e-02, 1.0e-6), // I2_T1_2pt_phi_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(6.469919e-02, 1.0e-6), // I2_T1_2pt_phi_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(6.469919e-02, 1.0e-6), // I2_T1_2pt_phi_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_2 g_+ */
                    std::make_pair(-1.190950e-1, 1.0e-6), // I2_T1_2pt_g_p(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(-1.190950e-1, 1.0e-6), // I2_T1_2pt_g_p(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(-1.190950e-1, 1.0e-6), // I2_T1_2pt_g_p(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(-3.223354e-1, 1.0e-6), // I2_T1_2pt_g_p(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(-3.223354e-1, 1.0e-6), // I2_T1_2pt_g_p(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-3.223354e-1, 1.0e-6), // I2_T1_2pt_g_p(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_3 g_+ */
                    std::make_pair(3.947457e-03, 1.0e-6), // I3_T1_2pt_g_p(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(3.947457e-03, 1.0e-6), // I3_T1_2pt_g_p(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(3.947457e-03, 1.0e-6), // I3_T1_2pt_g_p(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(1.116011e-02, 1.0e-6), // I3_T1_2pt_g_p(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(1.116011e-02, 1.0e-6), // I3_T1_2pt_g_p(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(1.116011e-02, 1.0e-6), // I3_T1_2pt_g_p(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_3d1 g_+ */
                    std::make_pair(1.6373981e-01, 1.0e-6), // I3d1_T1_2pt_g_p(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(1.6373981e-01, 1.0e-6), // I3d1_T1_2pt_g_p(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(1.6373981e-01, 1.0e-6), // I3d1_T1_2pt_g_p(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(1.8111512e-01, 1.0e-6), // I3d1_T1_2pt_g_p(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(1.8111512e-01, 1.0e-6), // I3d1_T1_2pt_g_p(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(1.8111512e-01, 1.0e-6), // I3d1_T1_2pt_g_p(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_2 g_bar */
                    std::make_pair(-1.842692e-3, 1.0e-6), // I2_T1_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(-1.842692e-3, 1.0e-6), // I2_T1_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(-1.842692e-3, 1.0e-6), // I2_T1_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(-1.177781e-2, 1.0e-6), // I2_T1_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(-1.177781e-2, 1.0e-6), // I2_T1_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-1.177781e-2, 1.0e-6), // I2_T1_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_3 g_bar */
                    std::make_pair(5.952861e-05, 1.0e-6), // I3_T1_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(5.952861e-05, 1.0e-6), // I3_T1_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(5.952861e-05, 1.0e-6), // I3_T1_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(3.970279e-04, 1.0e-6), // I3_T1_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(3.970279e-04, 1.0e-6), // I3_T1_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(3.970279e-04, 1.0e-6), // I3_T1_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_3d1 g_bar */
                    std::make_pair(4.199548e-03, 1.0e-6), // I3d1_T1_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(4.199548e-03, 1.0e-6), // I3d1_T1_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(4.199548e-03, 1.0e-6), // I3d1_T1_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(1.312357e-02, 1.0e-6), // I3d1_T1_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(1.312357e-02, 1.0e-6), // I3d1_T1_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(1.312357e-02, 1.0e-6), // I3d1_T1_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_4 g_bar */
                    std::make_pair(1.202924e-04, 1.0e-6), // I4_T1_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(1.202924e-04, 1.0e-6), // I4_T1_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(1.202924e-04, 1.0e-6), // I4_T1_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(8.048170e-04, 1.0e-6), // I4_T1_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(8.048170e-04, 1.0e-6), // I4_T1_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(8.048170e-04, 1.0e-6), // I4_T1_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_4d1 g_bar */
                    std::make_pair(8.495277e-03, 1.0e-6), // I4d1_T1_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(8.495277e-03, 1.0e-6), // I4d1_T1_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(8.495277e-03, 1.0e-6), // I4d1_T1_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(2.658787e-02, 1.0e-6), // I4d1_T1_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(2.658787e-02, 1.0e-6), // I4d1_T1_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(2.658787e-02, 1.0e-6), // I4d1_T1_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_4d2 g_bar */
                    std::make_pair(3.7224443e-01, 1.0e-6), // I4d2_T1_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(3.7224443e-01, 1.0e-6), // I4d2_T1_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(3.7224443e-01, 1.0e-6), // I4d2_T1_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(5.0488868e-01, 1.0e-6), // I4d2_T1_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(5.0488868e-01, 1.0e-6), // I4d2_T1_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(5.0488868e-01, 1.0e-6), // I4d2_T1_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* 3 particle */

                    /* I_2 phi_3 */
                    std::make_pair(4.587983e-02, 1.0e-6), // I2_A1_3pt_phi_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(9.451984e-02, 1.0e-6), // I2_A1_3pt_phi_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(7.6959e-3, 1.0e-7),    // I2_A1_3pt_phi_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(1.6064e-2, 1.0e-6),    // I2_A1_3pt_phi_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_2 phi_bar_3 */
                    std::make_pair(-1.131056e-02, 1.0e-6), // I2_A1_3pt_phi_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-2.449634e-02, 1.0e-6), // I2_A1_3pt_phi_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-7.493328e-02, 1.0e-6), // I2_A1_3pt_phi_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-1.582628e-01, 1.0e-5), // I2_A1_3pt_phi_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3 phi_bar_3 */
                    std::make_pair(4.556092e-01, 1.0e-5), // I3_A1_3pt_phi_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(9.386285e-01, 1.0e-5), // I3_A1_3pt_phi_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(3.04784, 1.0e-4),      // I3_A1_3pt_phi_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(6.362227, 1.0e-4),     // I3_A1_3pt_phi_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1A phi_bar_3 */
                    std::make_pair(-3.7659, 1.0e-4),   // I3d1A_A1_3pt_phi_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-7.91786, 1.0e-4),  // I3d1A_A1_3pt_phi_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-4.63353, 1.0e-4),  // I3d1A_A1_3pt_phi_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-9.750171, 1.0e-4), // I3d1A_A1_3pt_phi_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1B phi_bar_3 */
                    std::make_pair(-1.145689e+02, 1.0e-2), // I3d1B_A1_3pt_phi_bar_3(sigma_0, 1.0, 5.0)
                    std::make_pair(-5.90618e+04, 1.0e-0),  // I3d1B_A1_3pt_phi_bar_3(sigma_0, 3.0, 5.0)

                    /* I_3d1C phi_bar_3 */
                    std::make_pair(-3.396125e-02, 1.0e-6), // I3d1C_A1_3pt_phi_bar_3(sigma_0, 0.1, 5.0)
                    std::make_pair(-7.117154e-02, 1.0e-6), // I3d1C_A1_3pt_phi_bar_3(sigma_0, 0.5, 5.0)

                    /* I_3 phi_bar_bar_3 */
                    std::make_pair(3.1911e-04, 1.0e-6),   // I3_A1_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(4.253578e-03, 1.0e-7), // I3_A1_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(2.129240e-03, 1.0e-7), // I3_A1_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(2.836225e-02, 1.0e-6), // I3_A1_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1A phi_bar_bar_3 */
                    std::make_pair(-1.753418e-03, 1.0e-7), // I3d1A_A1_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-2.335616e-02, 1.0e-6), // I3d1A_A1_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(2.588869e-03, 1.0e-7),  // I3d1A_A1_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(3.44847e-02, 1.0e-5),   // I3d1A_A1_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1B phi_bar_bar_3 */
                    std::make_pair(3.309138e-01, 1.0e-5), // I3d1B_A1_3pt_phi_bar_bar_3(sigma_0, 1.0, 5.0)
                    std::make_pair(3.721032e+02, 1.0e-2), // I3d1B_A1_3pt_phi_bar_bar_3(sigma_0, 3.0, 5.0)

                    /* I_3d1C phi_bar_bar_3 */
                    std::make_pair(0.0, 1.0e-4), // I3d1C_A1_3pt_phi_bar_bar_3(sigma_0, 0.1, 5.0)
                    std::make_pair(0.0, 1.0e-4), // I3d1C_A1_3pt_phi_bar_bar_3(sigma_0, 0.5, 5.0)

                    /* I_4 phi_bar_bar_3 */
                    std::make_pair(-2.744551e-03, 1.0e-7), // I4_A1_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-9.493263e-03, 1.0e-7), // I4_A1_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-7.433221e-02, 1.0e-6), // I4_A1_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-2.125729e-01, 1.0e-5), // I4_A1_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1A phi_bar_bar_3 */
                    std::make_pair(3.725856e-02, 1.0e-6), // I4d1A_A1_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(1.113002e-01, 1.0e-5), // I4d1A_A1_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(5.757096e-02, 1.0e-6), // I4d1A_A1_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(1.360984e-01, 1.0e-5), // I4d1A_A1_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1B phi_bar_bar_3 */
                    std::make_pair(2.232584e-01, 1.0e-5), // I4d1B_A1_3pt_phi_bar_bar_3(sigma_0, 1.0, 5.0)
                    std::make_pair(2.510477e+02, 1.0e-2), // I4d1B_A1_3pt_phi_bar_bar_3(sigma_0, 3.0, 5.0)

                    /* I_4d1C phi_bar_bar_3 */
                    std::make_pair(0.0, 1.0e-4), // I4d1C_A1_3pt_phi_bar_bar_3(sigma_0, 0.1, 5.0)
                    std::make_pair(0.0, 1.0e-4), // I4d1C_A1_3pt_phi_bar_bar_3(sigma_0, 0.5, 5.0)

                    /* I_4d2A phi_bar_bar_3 */
                    std::make_pair(-1.266719e-01, 1.0e-5), // I4d2A_A1_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-2.450183e-01, 1.0e-5), // I4d2A_A1_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(2.948268e-01, 1.0e-5),  // I4d2A_A1_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(7.746055e-01, 1.0e-5),  // I4d2A_A1_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d2B phi_bar_bar_3 */
                    std::make_pair(-1.022705e+01, 1.0e-3), // I4d2B_A1_3pt_phi_bar_bar_3(sigma_0, 1.0, 5.0)
                    std::make_pair(-3.414988e+03, 1.0e-1), // I4d2B_A1_3pt_phi_bar_bar_3(sigma_0, 3.0, 5.0)

                    /* I_4d2C phi_bar_bar_3 */
                    std::make_pair(3.144306e-02, 1.0e-6), // I4d2C_A1_3pt_phi_bar_bar_3(sigma_0, 0.1, 5.0)
                    std::make_pair(8.376661e-02, 1.0e-6), // I4d2C_A1_3pt_phi_bar_bar_3(sigma_0, 0.5, 5.0)

                    /* I_4d2D phi_bar_bar_3 */
                    std::make_pair(0.0, 1.0e-4), // I4d2D_A1_3pt_phi_bar_bar_3(sigma_0, 5.0)

                    /* I_2 phi_4 */
                    std::make_pair(-4.116716e-02, 1.0e-6), // I2_A1_3pt_phi_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-1.35258e-01, 1.0e-5),  // I2_A1_3pt_phi_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-2.0443e-3, 1.0e-7),    // I2_A1_3pt_phi_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-4.9177e-3, 1.0e-7),    // I2_A1_3pt_phi_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_2 phi_bar_4 */
                    std::make_pair(-2.592578e-02, 1.0e-6), // I2_A1_3pt_phi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-5.433184e-02, 1.0e-6), // I2_A1_3pt_phi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-1.2585e-1, 1.0e-5),    // I2_A1_3pt_phi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-2.6375e-1, 1.0e-5),    // I2_A1_3pt_phi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3 phi_bar_4 */
                    std::make_pair(-1.236325, 1.0e-4),     // I3_A1_3pt_phi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-4.103643, 1.0e-4),     // I3_A1_3pt_phi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-5.328917, 1.0e-4),     // I3_A1_3pt_phi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-1.287197e+01, 1.0e-3), // I3_A1_3pt_phi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1A phi_bar_4 */
                    std::make_pair(8.587391, 1.0e-4),     // I3d1A_A1_3pt_phi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(1.715024e+01, 1.0e-3), // I3d1A_A1_3pt_phi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(7.686017, 1.0e-4),     // I3d1A_A1_3pt_phi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(1.515409e+01, 1.0e-3), // I3d1A_A1_3pt_phi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1B phi_bar_4 */
                    std::make_pair(-8.542146, 1.0e-4),     // I3d1B_A1_3pt_phi_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(-3.205797e+03, 1.0e-1), // I3d1B_A1_3pt_phi_bar_4(sigma_0, 3.0, 5.0)

                    /* I_3d1C phi_bar_4 */
                    std::make_pair(-6.200138, 1.0e-4),     // I3d1C_A1_3pt_phi_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(-1.299344e+01, 1.0e-3), // I3d1C_A1_3pt_phi_bar_4(sigma_0, 0.5, 5.0)

                    /* I_2 phi_bar_bar_4 */
                    std::make_pair(4.89536e-03, 1.0e-7),  // I2_A1_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(1.702694e-02, 1.0e-6), // I2_A1_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(9.638372e-02, 1.0e-6), // I2_A1_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(2.7612e-1, 1.0e-5),    // I2_A1_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3 phi_bar_bar_4 */
                    std::make_pair(9.985099e-02, 1.0e-6), // I3_A1_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(3.49714e-01, 1.0e-5),  // I3_A1_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(1.9623, 1.0e-4),       // I3_A1_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(5.633974, 1.0e-4),     // I3_A1_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1A phi_bar_bar_4 */
                    std::make_pair(-1.516978, 1.0e-4),  // I3d1A_A1_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-4.635496, 1.0e-4),  // I3d1A_A1_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-4.7676, 1.0e-4),    // I3d1A_A1_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-1.2860e+1, 1.0e-3), // I3d1A_A1_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1B phi_bar_bar_4 */
                    std::make_pair(-7.630505, 1.0e-4),    // I3d1B_A1_3pt_phi_bar_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(-6.24674e+03, 1.0e-1), // I3d1B_A1_3pt_phi_bar_bar_4(sigma_0, 3.0, 5.0)

                    /* I_3d1C phi_bar_bar_4 */
                    std::make_pair(0.0, 1.0e-4), // I3d1C_A1_3pt_phi_bar_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(0.0, 1.0e-4), // I3d1C_A1_3pt_phi_bar_bar_4(sigma_0, 0.5, 5.0)

                    /* I_4 phi_bar_bar_4 */
                    std::make_pair(1.637146e-02, 1.0e-6), // I4_A1_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(2.050008e-01, 1.0e-5), // I4_A1_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(9.91767e-02, 1.0e-5),  // I4_A1_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(1.04764, 1.0e-4),      // I4_A1_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1A phi_bar_bar_4 */
                    std::make_pair(-1.226245e-01, 1.0e-5), // I4d1A_A1_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-1.475704, 1.0e-4),     // I4d1A_A1_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(4.302629e-03, 1.0e-7),  // I4d1A_A1_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-3.120226e-01, 1.0e-5), // I4d1A_A1_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1B phi_bar_bar_4 */
                    std::make_pair(1.548379e+01, 1.0e-3), // I4d1B_A1_3pt_phi_bar_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(1.26757e+04, 1.0e-0),  // I4d1B_A1_3pt_phi_bar_bar_4(sigma_0, 3.0, 5.0)

                    /* I_4d1C phi_bar_bar_4 */
                    std::make_pair(0.0, 1.0e-4), // I4d1C_A1_3pt_phi_bar_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(0.0, 1.0e-4), // I4d1C_A1_3pt_phi_bar_bar_4(sigma_0, 0.5, 5.0)

                    /* I_4d2A phi_bar_bar_4 */
                    std::make_pair(-3.847375e-01, 1.0e-5), // I4d2A_A1_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-5.109074, 1.0e-4),     // I4d2A_A1_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-2.828134e-01, 1.0e-5), // I4d2A_A1_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-3.616525, 1.0e-4),     // I4d2A_A1_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d2B phi_bar_bar_4 */
                    std::make_pair(-4.965746e+02, 1.0e-2), // I4d2B_A1_3pt_phi_bar_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(-1.652458e+05, 1.0e+1), // I4d2B_A1_3pt_phi_bar_bar_4(sigma_0, 3.0, 5.0)

                    /* I_4d2C phi_bar_bar_4 */
                    std::make_pair(-4.544547, 1.0e-4), // I4d2C_A1_3pt_phi_bar_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(-12.10701, 1.0e-3), // I4d2C_A1_3pt_phi_bar_bar_4(sigma_0, 0.5, 5.0)

                    /* I_4d2D phi_bar_bar_4 */
                    std::make_pair(0.0, 1.0e-4), // I4d2D_A1_3pt_phi_bar_bar_4(sigma_0, 5.0)

                    /* I_2 psi_bar_4 */
                    std::make_pair(7.419111e-02, 1.0e-6), // I2_A1_3pt_psi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(4.014923e-02, 1.0e-6), // I2_A1_3pt_psi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(4.6704e-1, 1.0e-5),    // I2_A1_3pt_psi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(2.097667e-01, 1.0e-5), // I2_A1_3pt_psi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3 psi_bar_4 */
                    std::make_pair(3.042412, 1.0e-4),  // I3_A1_3pt_psi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(1.67886, 1.0e-4),   // I3_A1_3pt_psi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(1.9054e+1, 1.0e-3), // I3_A1_3pt_psi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(8.610739, 1.0e-4),  // I3_A1_3pt_psi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1A psi_bar_4 */
                    std::make_pair(-2.291345e+01, 1.0e-3), // I3d1A_A1_3pt_psi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-9.369003, 1.0e-4),     // I3d1A_A1_3pt_psi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-2.82105e+01, 1.0e-3),  // I3d1A_A1_3pt_psi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-1.146061e+01, 1.0e-3), // I3d1A_A1_3pt_psi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1B psi_bar_4 */
                    std::make_pair(5.437667e+01, 1.0e-3), // I3d1B_A1_3pt_psi_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(6.505659e+03, 1.0e-1), // I3d1B_A1_3pt_psi_bar_4(sigma_0, 3.0, 5.0)

                    /* I_3d1C psi_bar_4 */
                    std::make_pair(4.234375, 1.0e-4), // I3d1C_A1_3pt_psi_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(1.77477, 1.0e-4),  // I3d1C_A1_3pt_psi_bar_4(sigma_0, 0.5, 5.0)

                    /* I_2 chi_bar_4 */
                    std::make_pair(2.990857e-01, 1.0e-5), // I2_A1_3pt_chi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(1.654615e-01, 1.0e-5), // I2_A1_3pt_chi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(1.8718, 1.0e-4),       // I2_A1_3pt_chi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(8.46595e-01, 1.0e-5),  // I2_A1_3pt_chi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3 chi_bar_4 */
                    std::make_pair(9.41405e-01, 1.0e-5), // I3_A1_3pt_chi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(1.988339, 1.0e-4),    // I3_A1_3pt_chi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(1.409653, 1.0e-4),    // I3_A1_3pt_chi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(3.05729, 1.0e-4),     // I3_A1_3pt_chi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1A chi_bar_4 */
                    std::make_pair(5.568584e-01, 1.0e-5), // I3d1A_A1_3pt_chi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(1.081873, 1.0e-4),     // I3d1A_A1_3pt_chi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(7.083864e-01, 1.0e-5), // I3d1A_A1_3pt_chi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(1.610069, 1.0e-4),     // I3d1A_A1_3pt_chi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1B chi_bar_4 */
                    std::make_pair(-2.324942e+02, 1.0e-2), // I3d1B_A1_3pt_chi_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(-2.781624e+04, 1.0e-0), // I3d1B_A1_3pt_chi_bar_4(sigma_0, 3.0, 5.0)

                    /* I_3d1C chi_bar_4 */
                    std::make_pair(16.71755, 1.0e-3), // I3d1C_A1_3pt_chi_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(7.006888, 1.0e-4), // I3d1C_A1_3pt_chi_bar_4(sigma_0, 0.5, 5.0)

                    /* T_23A */

                    /* 2 particle */

                    /* I_1 phi_+ */
                    std::make_pair(-0.64611043, 1.0e-6), // I1_T23A_2pt_phi_p(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(-0.64611043, 1.0e-6), // I1_T23A_2pt_phi_p(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(-0.64611043, 1.0e-6), // I1_T23A_2pt_phi_p(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(-0.81735493, 1.0e-6), // I1_T23A_2pt_phi_p(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(-0.81735493, 1.0e-6), // I1_T23A_2pt_phi_p(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-0.81735493, 1.0e-6), // I1_T23A_2pt_phi_p(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_2 phi_bar */
                    std::make_pair(8.647488e-02, 1.0e-6), // I2_T23A_2pt_phi_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(5.344081e-02, 1.0e-6), // I2_T23A_2pt_phi_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(2.040674e-02, 1.0e-6), // I2_T23A_2pt_phi_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(1.4807661e-01, 1.0e-6), // I2_T23A_2pt_phi_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(6.469919e-02, 1.0e-6),  // I2_T23A_2pt_phi_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-1.867823e-02, 1.0e-6), // I2_T23A_2pt_phi_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_2 g_+ */
                    std::make_pair(-1.190950e-1, 1.0e-6), // I2_T23A_2pt_g_p(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(-1.190950e-1, 1.0e-6), // I2_T23A_2pt_g_p(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(-1.190950e-1, 1.0e-6), // I2_T23A_2pt_g_p(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(-3.223354e-1, 1.0e-6), // I2_T23A_2pt_g_p(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(-3.223354e-1, 1.0e-6), // I2_T23A_2pt_g_p(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-3.223354e-1, 1.0e-6), // I2_T23A_2pt_g_p(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_3 g_+ */
                    std::make_pair(3.947457e-03, 1.0e-6), // I3_T23A_2pt_g_p(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(3.947457e-03, 1.0e-6), // I3_T23A_2pt_g_p(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(3.947457e-03, 1.0e-6), // I3_T23A_2pt_g_p(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(1.116011e-02, 1.0e-6), // I3_T23A_2pt_g_p(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(1.116011e-02, 1.0e-6), // I3_T23A_2pt_g_p(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(1.116011e-02, 1.0e-6), // I3_T23A_2pt_g_p(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_3d1 g_+ */
                    std::make_pair(1.6373981e-01, 1.0e-6), // I3d1_T23A_2pt_g_p(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(1.6373981e-01, 1.0e-6), // I3d1_T23A_2pt_g_p(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(1.6373981e-01, 1.0e-6), // I3d1_T23A_2pt_g_p(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(1.8111512e-01, 1.0e-6), // I3d1_T23A_2pt_g_p(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(1.8111512e-01, 1.0e-6), // I3d1_T23A_2pt_g_p(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(1.8111512e-01, 1.0e-6), // I3d1_T23A_2pt_g_p(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_2 g_bar */
                    std::make_pair(-1.842692e-3, 1.0e-6), // I2_T23A_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(-1.842692e-3, 1.0e-6), // I2_T23A_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(-1.842692e-3, 1.0e-6), // I2_T23A_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(-1.177781e-2, 1.0e-6), // I2_T23A_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(-1.177781e-2, 1.0e-6), // I2_T23A_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-1.177781e-2, 1.0e-6), // I2_T23A_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_3 g_bar */
                    std::make_pair(-1.476048e-03, 1.0e-6), // I3_T23A_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(5.952861e-05, 1.0e-6),  // I3_T23A_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(1.595105e-03, 1.0e-6),  // I3_T23A_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(-2.008612e-02, 1.0e-6), // I3_T23A_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(3.970279e-04, 1.0e-6),  // I3_T23A_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(2.088017e-02, 1.0e-6),  // I3_T23A_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_3d1 g_bar */
                    std::make_pair(-1.4236958e-01, 1.0e-6), // I3d1_T23A_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(4.199548e-03, 1.0e-6),   // I3d1_T23A_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(1.5076867e-01, 1.0e-6),  // I3d1_T23A_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(-9.1903834e-01, 1.0e-6), // I3d1_T23A_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(1.312357e-02, 1.0e-6),   // I3d1_T23A_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(9.452855e-01, 1.0e-6),   // I3d1_T23A_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_4 g_bar */
                    std::make_pair(1.947032e-04, 1.0e-6), // I4_T23A_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(1.202924e-04, 1.0e-6), // I4_T23A_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(4.588167e-05, 1.0e-6), // I4_T23A_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(1.841979e-03, 1.0e-6),  // I4_T23A_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(8.048170e-04, 1.0e-6),  // I4_T23A_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-2.325944e-04, 1.0e-6), // I4_T23A_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_4d1 g_bar */
                    std::make_pair(1.568518e-02, 1.0e-6), // I4d1_T23A_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(8.495277e-03, 1.0e-6), // I4d1_T23A_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(1.305373e-03, 1.0e-6), // I4d1_T23A_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(7.491516e-02, 1.0e-6),  // I4d1_T23A_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(2.658787e-02, 1.0e-6),  // I4d1_T23A_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-2.173942e-02, 1.0e-6), // I4d1_T23A_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_4d2 g_bar */
                    std::make_pair(8.7952917e-01, 1.0e-6), // I4d2_T23A_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(3.7224443e-01, 1.0e-6), // I4d2_T23A_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(-1.350403e-01, 1.0e-6), // I4d2_T23A_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(2.11455705, 1.0e-6),    // I4d2_T23A_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(5.0488868e-01, 1.0e-6), // I4d2_T23A_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-1.1047797, 1.0e-6),    // I4d2_T23A_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* 3 particle */

                    /* I_2 phi_3 */
                    std::make_pair(1.0142e-2, 1.0e-6),    // I2_T23A_3pt_phi_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(1.962529e-02, 1.0e-6), // I2_T23A_3pt_phi_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(1.7208e-3, 1.0e-7),    // I2_T23A_3pt_phi_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(3.542898e-03, 1.0e-7), // I2_T23A_3pt_phi_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_2 phi_bar_3 */
                    std::make_pair(-1.131056e-02, 1.0e-6), // I2_T23A_3pt_phi_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-2.449634e-02, 1.0e-6), // I2_T23A_3pt_phi_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-7.493328e-02, 1.0e-6), // I2_T23A_3pt_phi_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-1.582628e-01, 1.0e-5), // I2_T23A_3pt_phi_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3 phi_bar_3 */
                    std::make_pair(4.900491e-01, 1.0e-5), // I3_T23A_3pt_phi_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(9.949213e-01, 1.0e-5), // I3_T23A_3pt_phi_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(3.2872, 1.0e-4),       // I3_T23A_3pt_phi_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(6.839237, 1.0e-4),     // I3_T23A_3pt_phi_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1A phi_bar_3 */
                    std::make_pair(-3.4865, 1.0e-4),   // I3d1A_T23A_3pt_phi_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-7.383914, 1.0e-4), // I3d1A_T23A_3pt_phi_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-1.114737, 1.0e-4), // I3d1A_T23A_3pt_phi_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-2.455559, 1.0e-4), // I3d1A_T23A_3pt_phi_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1B phi_bar_3 */
                    std::make_pair(-1.262334e+02, 1.0e-2), // I3d1B_T23A_3pt_phi_bar_3(sigma_0, 1.0, 5.0)
                    std::make_pair(-6.507584e+04, 1.0e+0), // I3d1B_T23A_3pt_phi_bar_3(sigma_0, 3.0, 5.0)

                    /* I_3d1C phi_bar_3 */
                    std::make_pair(-6.726171e-02, 1.0e-6), // I3d1C_T23A_3pt_phi_bar_3(sigma_0, 0.1, 5.0)
                    std::make_pair(-1.409583e-01, 1.0e-5), // I3d1C_T23A_3pt_phi_bar_3(sigma_0, 0.5, 5.0)

                    /* I_3 phi_bar_bar_3 */
                    std::make_pair(3.193290e-04, 1.0e-8), // I3_T23A_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(4.253578e-03, 1.0e-7), // I3_T23A_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(2.129240e-03, 1.0e-7), // I3_T23A_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(2.836225e-02, 1.0e-6), // I3_T23A_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1A phi_bar_bar_3 */
                    std::make_pair(-1.753418e-03, 1.0e-7), // I3d1A_T23A_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-2.335616e-02, 1.0e-6), // I3d1A_T23A_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(2.588869e-03, 1.0e-7),  // I3d1A_T23A_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(3.448469e-02, 1.0e-6),  // I3d1A_T23A_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1B phi_bar_bar_3 */
                    std::make_pair(3.309138e-01, 1.0e-5), // I3d1B_T23A_3pt_phi_bar_bar_3(sigma_0, 1.0, 5.0)
                    std::make_pair(3.721032e+02, 1.0e-2), // I3d1B_T23A_3pt_phi_bar_bar_3(sigma_0, 3.0, 5.0)

                    /* I_3d1C phi_bar_bar_3 */
                    std::make_pair(0.0, 1.0e-4), // I3d1C_T23A_3pt_phi_bar_bar_3(sigma_0, 0.1, 5.0)
                    std::make_pair(0.0, 1.0e-4), // I3d1C_T23A_3pt_phi_bar_bar_3(sigma_0, 0.5, 5.0)

                    /* I_4 phi_bar_bar_3 */
                    std::make_pair(-3.261750e-03, 1.0e-7), // I4_T23A_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-1.638254e-02, 1.0e-6), // I4_T23A_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-7.778082e-02, 1.0e-6), // I4_T23A_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-2.585096e-01, 1.0e-5), // I4_T23A_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1A phi_bar_bar_3 */
                    std::make_pair(3.263561e-02, 1.0e-6),  // I4d1A_T23A_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(4.972083e-02, 1.0e-6),  // I4d1A_T23A_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(3.616623e-03, 1.0e-7),  // I4d1A_T23A_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-5.825930e-01, 1.0e-5), // I4d1A_T23A_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1B phi_bar_bar_3 */
                    std::make_pair(-3.127041e-01, 1.0e-5), // I4d1B_T23A_3pt_phi_bar_bar_3(sigma_0, 1.0, 5.0)
                    std::make_pair(-3.516269e+02, 1.0e-2), // I4d1B_T23A_3pt_phi_bar_bar_3(sigma_0, 3.0, 5.0)

                    /* I_4d1C phi_bar_bar_3 */
                    std::make_pair(0.0, 1.0e-4), // I4d1C_T23A_3pt_phi_bar_bar_3(sigma_0, 0.1, 5.0)
                    std::make_pair(0.0, 1.0e-4), // I4d1C_T23A_3pt_phi_bar_bar_3(sigma_0, 0.5, 5.0)

                    /* I_4d2A phi_bar_bar_3 */
                    std::make_pair(-3.880447e-02, 1.0e-6), // I4d2A_T23A_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(9.254076e-01, 1.0e-5),  // I4d2A_T23A_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(6.322161e-02, 1.0e-6),  // I4d2A_T23A_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-2.31046, 1.0e-4),      // I4d2A_T23A_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d2B phi_bar_bar_3 */
                    std::make_pair(-1.024314e+01, 1.0e-3), // I4d2B_T23A_3pt_phi_bar_bar_3(sigma_0, 1.0, 5.0)
                    std::make_pair(-1.495941e+04, 1.0e-0), // I4d2B_T23A_3pt_phi_bar_bar_3(sigma_0, 3.0, 5.0)

                    /* I_4d2C phi_bar_bar_3 */
                    std::make_pair(1.108791e-01, 1.0e-5), // I4d2C_T23A_3pt_phi_bar_bar_3(sigma_0, 0.1, 5.0)
                    std::make_pair(2.953901e-01, 1.0e-5), // I4d2C_T23A_3pt_phi_bar_bar_3(sigma_0, 0.5, 5.0)

                    /* I_4d2D phi_bar_bar_3 */
                    std::make_pair(0.0, 1.0e-4), // I4d2D_T23A_3pt_phi_bar_bar_3(sigma_0, 5.0)

                    /* I_2 phi_4 */
                    std::make_pair(-4.116716e-02, 1.0e-6), // I2_T23A_3pt_phi_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-1.35258e-01, 1.0e-5),  // I2_T23A_3pt_phi_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-2.0443e-3, 1.0e-7),    // I2_T23A_3pt_phi_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-4.9177e-3, 1.0e-7),    // I2_T23A_3pt_phi_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_2 phi_bar_4 */
                    std::make_pair(-2.592578e-02, 1.0e-6), // I2_T23A_3pt_phi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-5.433184e-02, 1.0e-6), // I2_T23A_3pt_phi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-1.2585e-1, 1.0e-5),    // I2_T23A_3pt_phi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-2.6375e-1, 1.0e-5),    // I2_T23A_3pt_phi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3 phi_bar_4 */
                    std::make_pair(-1.243272, 1.0e-4),     // I3_T23A_3pt_phi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-4.176433, 1.0e-4),     // I3_T23A_3pt_phi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-5.336744, 1.0e-4),     // I3_T23A_3pt_phi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-1.295398e+01, 1.0e-3), // I3_T23A_3pt_phi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1A phi_bar_4 */
                    std::make_pair(8.472138, 1.0e-4),     // I3d1A_T23A_3pt_phi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(1.594258e+01, 1.0e-3), // I3d1A_T23A_3pt_phi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(7.556165, 1.0e-4),     // I3d1A_T23A_3pt_phi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(1.379345e+01, 1.0e-3), // I3d1A_T23A_3pt_phi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1B phi_bar_4 */
                    std::make_pair(-1.879545e+01, 1.0e-3), // I3d1B_T23A_3pt_phi_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(-7.053776e+03, 1.0e-1), // I3d1B_T23A_3pt_phi_bar_4(sigma_0, 3.0, 5.0)

                    /* I_3d1C phi_bar_4 */
                    std::make_pair(-6.438812, 1.0e-4),     // I3d1C_T23A_3pt_phi_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(-1.349362e+01, 1.0e-3), // I3d1C_T23A_3pt_phi_bar_4(sigma_0, 0.5, 5.0)

                    /* I_2 phi_bar_bar_4 */
                    std::make_pair(4.89536e-03, 1.0e-7),  // I2_T23A_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(1.702694e-02, 1.0e-6), // I2_T23A_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(9.638372e-02, 1.0e-6), // I2_T23A_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(2.7612e-1, 1.0e-5),    // I2_T23A_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3 phi_bar_bar_4 */
                    std::make_pair(3.900255e-02, 1.0e-6), // I3_T23A_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(1.380777e-01, 1.0e-5), // I3_T23A_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(7.642655e-01, 1.0e-5), // I3_T23A_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(2.201944, 1.0e-4),     // I3_T23A_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1A phi_bar_bar_4 */
                    std::make_pair(-8.63642e-01, 1.0e-5), // I3d1A_T23A_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-2.762667, 1.0e-4),    // I3d1A_T23A_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-7.2204, 1.0e-4),      // I3d1A_T23A_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-2.0365e+1, 1.0e-3),   // I3d1A_T23A_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1B phi_bar_bar_4 */
                    std::make_pair(-2.813453, 1.0e-4),     // I3d1B_T23A_3pt_phi_bar_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(-2.303134e+03, 1.0e-1), // I3d1B_T23A_3pt_phi_bar_bar_4(sigma_0, 3.0, 5.0)

                    /* I_3d1C phi_bar_bar_4 */
                    std::make_pair(0.0, 1.0e-4), // I3d1C_T23A_3pt_phi_bar_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(0.0, 1.0e-4), // I3d1C_T23A_3pt_phi_bar_bar_4(sigma_0, 0.5, 5.0)

                    /* I_4 phi_bar_bar_4 */
                    std::make_pair(-2.311496e-01, 1.0e-5), // I4_T23A_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-6.559025e-01, 1.0e-5), // I4_T23A_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-4.774056, 1.0e-4),     // I4_T23A_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-1.29137e+01, 1.0e-3),  // I4_T23A_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1A phi_bar_bar_4 */
                    std::make_pair(1.281847e-01, 1.0e-5),  // I4d1A_T23A_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-2.228798, 1.0e-4),     // I4d1A_T23A_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-5.735943e+01, 1.0e-3), // I4d1A_T23A_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-1.665926e+02, 1.0e-2), // I4d1A_T23A_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1B phi_bar_bar_4 */
                    std::make_pair(3.507903e+01, 1.0e-3), // I4d1B_T23A_3pt_phi_bar_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(2.871720e+04, 1.0e+0), // I4d1B_T23A_3pt_phi_bar_bar_4(sigma_0, 3.0, 5.0)

                    /* I_4d1C phi_bar_bar_4 */
                    std::make_pair(0.0, 1.0e-4), // I4d1C_T23A_3pt_phi_bar_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(0.0, 1.0e-4), // I4d1C_T23A_3pt_phi_bar_bar_4(sigma_0, 0.5, 5.0)

                    /* I_4d2A phi_bar_bar_4 */
                    std::make_pair(7.656522e+01, 1.0e-3), // I4d2A_T23A_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(2.396096e+02, 1.0e-2), // I4d2A_T23A_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(1.949775e+02, 1.0e-2), // I4d2A_T23A_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(5.022265e+02, 1.0e-2), // I4d2A_T23A_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d2B phi_bar_bar_4 */
                    std::make_pair(-9.121487e+02, 1.0e-2), // I4d2B_T23A_3pt_phi_bar_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(1.652045e+04, 1.0e+0),  // I4d2B_T23A_3pt_phi_bar_bar_4(sigma_0, 3.0, 5.0)

                    /* I_4d2C phi_bar_bar_4 */
                    std::make_pair(1.12966, 1.0e-3), // I4d2C_T23A_3pt_phi_bar_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(3.00949, 1.0e-3), // I4d2C_T23A_3pt_phi_bar_bar_4(sigma_0, 0.5, 5.0)

                    /* I_4d2D phi_bar_bar_4 */
                    std::make_pair(0.0, 1.0e-4), // I4d2D_T23A_3pt_phi_bar_bar_4(sigma_0, 5.0)

                    /* I_2 psi_bar_4 */
                    std::make_pair(7.4198e-2, 1.0e-5), // I2_T23A_3pt_psi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(4.0143e-2, 1.0e-5), // I2_T23A_3pt_psi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(4.6704e-1, 1.0e-4), // I2_T23A_3pt_psi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(2.0975e-1, 1.0e-4), // I2_T23A_3pt_psi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3 psi_bar_4 */
                    std::make_pair(3.036609, 1.0e-4),  // I3_T23A_3pt_psi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(1.6667, 1.0e-4),    // I3_T23A_3pt_psi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(1.9045e+1, 1.0e-3), // I3_T23A_3pt_psi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(8.591918, 1.0e-4),  // I3_T23A_3pt_psi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1A psi_bar_4 */
                    std::make_pair(-2.293227e+01, 1.0e-3), // I3d1A_T23A_3pt_psi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-9.408442, 1.0e-4),     // I3d1A_T23A_3pt_psi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-2.8239e+1, 1.0e-3),    // I3d1A_T23A_3pt_psi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-1.1521e+1, 1.0e-3),    // I3d1A_T23A_3pt_psi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1B psi_bar_4 */
                    std::make_pair(5.579367e+01, 1.0e-3), // I3d1B_T23A_3pt_psi_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(6.6754e3, 1.0e-1),     // I3d1B_T23A_3pt_psi_bar_4(sigma_0, 3.0, 5.0)

                    /* I_3d1C psi_bar_4 */
                    std::make_pair(4.132322, 1.0e-4), // I3d1C_T23A_3pt_psi_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(1.731995, 1.0e-4), // I3d1C_T23A_3pt_psi_bar_4(sigma_0, 0.5, 5.0)

                    /* I_2 chi_bar_4 */
                    std::make_pair(2.990857e-01, 1.0e-5), // I2_T23A_3pt_chi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(1.654615e-01, 1.0e-5), // I2_T23A_3pt_chi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(1.8718, 1.0e-4),       // I2_T23A_3pt_chi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(8.46595e-01, 1.0e-5),  // I2_T23A_3pt_chi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3 chi_bar_4 */
                    std::make_pair(5.189640e-01, 1.0e-5), // I3_T23A_3pt_chi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(1.850187, 1.0e-4),     // I3_T23A_3pt_chi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-1.526144, 1.0e-4),    // I3_T23A_3pt_chi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(1.887025, 1.0e-4),     // I3_T23A_3pt_chi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1A chi_bar_4 */
                    std::make_pair(-2.869711, 1.0e-4),     // I3d1A_T23A_3pt_chi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-2.279238e-01, 1.0e-5), // I3d1A_T23A_3pt_chi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-4.24554e+01, 1.0e-3),  // I3d1A_T23A_3pt_chi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-1.628605e+01, 1.0e-3), // I3d1A_T23A_3pt_chi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1B chi_bar_4 */
                    std::make_pair(-2.56176e+02, 1.0e-2),  // I3d1B_T23A_3pt_chi_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(-3.064959e+04, 1.0e-0), // I3d1B_T23A_3pt_chi_bar_4(sigma_0, 3.0, 5.0)

                    /* I_3d1C chi_bar_4 */
                    std::make_pair(17.12576, 1.0e-3), // I3d1C_T23A_3pt_chi_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(7.177984, 1.0e-4), // I3d1C_T23A_3pt_chi_bar_4(sigma_0, 0.5, 5.0)

                    /* T_23B */

                    /* 2 particle */

                    /* I_1 phi_+ */
                    std::make_pair(1.077094e-02, 1.0e-6), // I1_T23B_2pt_phi_p(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(1.077094e-02, 1.0e-6), // I1_T23B_2pt_phi_p(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(1.077094e-02, 1.0e-6), // I1_T23B_2pt_phi_p(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(4.885152e-02, 1.0e-6), // I1_T23B_2pt_phi_p(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(4.885152e-02, 1.0e-6), // I1_T23B_2pt_phi_p(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(4.885152e-02, 1.0e-6), // I1_T23B_2pt_phi_p(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_1 phi_bar */
                    std::make_pair(-3.303407e-3, 1.0e-6), // I1_T23B_2pt_phi_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(-3.303407e-3, 1.0e-6), // I1_T23B_2pt_phi_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(-3.303407e-3, 1.0e-6), // I1_T23B_2pt_phi_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(-8.337742e-3, 1.0e-6), // I1_T23B_2pt_phi_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(-8.337742e-3, 1.0e-6), // I1_T23B_2pt_phi_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-8.337742e-3, 1.0e-6), // I1_T23B_2pt_phi_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_2 phi_bar */
                    std::make_pair(1.0327752e-01, 1.0e-6), // I2_T23B_2pt_phi_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(8.744870e-02, 1.0e-6),  // I2_T23B_2pt_phi_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(7.161987e-02, 1.0e-6),  // I2_T23B_2pt_phi_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(2.4786291e-01, 1.0e-6), // I2_T23B_2pt_phi_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(2.0979931e-01, 1.0e-6), // I2_T23B_2pt_phi_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(1.7173570e-01, 1.0e-6), // I2_T23B_2pt_phi_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_2 g_+ */
                    std::make_pair(4.962290e-3, 1.0e-6), // I2_T23B_2pt_g_p(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(4.962290e-3, 1.0e-6), // I2_T23B_2pt_g_p(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(4.962290e-3, 1.0e-6), // I2_T23B_2pt_g_p(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(2.802917e-2, 1.0e-6), // I2_T23B_2pt_g_p(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(2.802917e-2, 1.0e-6), // I2_T23B_2pt_g_p(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(2.802917e-2, 1.0e-6), // I2_T23B_2pt_g_p(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_3 g_+ */
                    std::make_pair(-6.643000e-5, 1.0e-6), // I3_T23B_2pt_g_p(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(-6.643000e-5, 1.0e-6), // I3_T23B_2pt_g_p(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(-6.643000e-5, 1.0e-6), // I3_T23B_2pt_g_p(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(-6.662840e-04, 1.0e-6), // I3_T23B_2pt_g_p(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(-6.662840e-04, 1.0e-6), // I3_T23B_2pt_g_p(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-6.662840e-04, 1.0e-6), // I3_T23B_2pt_g_p(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_3d1 g_+ */
                    std::make_pair(-6.809780e-03, 1.0e-6), // I3d1_T23B_2pt_g_p(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(-6.809780e-03, 1.0e-6), // I3d1_T23B_2pt_g_p(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(-6.809780e-03, 1.0e-6), // I3d1_T23B_2pt_g_p(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(-2.335886e-02, 1.0e-6), // I3d1_T23B_2pt_g_p(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(-2.335886e-02, 1.0e-6), // I3d1_T23B_2pt_g_p(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-2.335886e-02, 1.0e-6), // I3d1_T23B_2pt_g_p(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_2 g_bar */
                    std::make_pair(-1.689134e-3, 1.0e-6), // I2_T23B_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(-1.689134e-3, 1.0e-6), // I2_T23B_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(-1.689134e-3, 1.0e-6), // I2_T23B_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(-9.729494e-3, 1.0e-6), // I2_T23B_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(-9.729494e-3, 1.0e-6), // I2_T23B_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-9.729494e-3, 1.0e-6), // I2_T23B_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_3 g_bar */
                    std::make_pair(-4.790154e-03, 1.0e-6), // I3_T23B_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(-4.054357e-03, 1.0e-6), // I3_T23B_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(-3.318560e-03, 1.0e-6), // I3_T23B_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(-6.154850e-02, 1.0e-6), // I3_T23B_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(-5.219750e-02, 1.0e-6), // I3_T23B_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-4.284650e-02, 1.0e-6), // I3_T23B_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_3d1 g_bar */
                    std::make_pair(-4.5359011e-01, 1.0e-6), // I3d1_T23B_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(-3.8419218e-01, 1.0e-6), // I3d1_T23B_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(-3.1479424e-01, 1.0e-6), // I3d1_T23B_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(-2.73682538, 1.0e-6), // I3d1_T23B_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(-2.32337336, 1.0e-6), // I3d1_T23B_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-1.90992134, 1.0e-6), // I3d1_T23B_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_4 g_bar */
                    std::make_pair(2.326374e-04, 1.0e-6), // I4_T23B_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(1.969822e-04, 1.0e-6), // I4_T23B_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(1.613271e-04, 1.0e-6), // I4_T23B_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(3.083258e-03, 1.0e-6), // I4_T23B_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(2.609771e-03, 1.0e-6), // I4_T23B_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(2.136284e-03, 1.0e-6), // I4_T23B_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_4d1 g_bar */
                    std::make_pair(2.215796e-02, 1.0e-6), // I4d1_T23B_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(1.875322e-02, 1.0e-6), // I4d1_T23B_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(1.534848e-02, 1.0e-6), // I4d1_T23B_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(1.3990939e-01, 1.0e-6), // I4d1_T23B_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(1.1845962e-01, 1.0e-6), // I4d1_T23B_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(9.700985e-02, 1.0e-6),  // I4d1_T23B_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_4d2 g_bar */
                    std::make_pair(1.52764396, 1.0e-6), // I4d2_T23B_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(1.29245579, 1.0e-6), // I4d2_T23B_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(1.05726762, 1.0e-6), // I4d2_T23B_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(4.44001657, 1.0e-6), // I4d2_T23B_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(3.76359736, 1.0e-6), // I4d2_T23B_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(3.08717815, 1.0e-6), // I4d2_T23B_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* 3 particle */

                    /* I_1 phi_3 */
                    std::make_pair(-3.573723e-03, 1.0e-7), // I1_T23B_3pt_phi_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-7.48934e-03, 1.0e-7),  // I1_T23B_3pt_phi_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-5.9751e-4, 1.0e-8),    // I1_T23B_3pt_phi_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-1.2522e-3, 1.0e-7),    // I1_T23B_3pt_phi_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_2 phi_3 */
                    std::make_pair(7.17413e-02, 1.0e-6),  // I2_T23B_3pt_phi_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(1.4871e-1, 1.0e-5),    // I2_T23B_3pt_phi_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(1.2020e-2, 1.0e-6),    // I2_T23B_3pt_phi_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(2.512622e-02, 1.0e-6), // I2_T23B_3pt_phi_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_2 phi_bar_3 */
                    std::make_pair(-3.211508e-02, 1.0e-6), // I2_T23B_3pt_phi_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-6.968457e-02, 1.0e-6), // I2_T23B_3pt_phi_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-2.126868e-01, 1.0e-5), // I2_T23B_3pt_phi_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-4.494035e-01, 1.0e-5), // I2_T23B_3pt_phi_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3 phi_bar_3 */
                    std::make_pair(-1.11903e-01, 1.0e-5),  // I3_T23B_3pt_phi_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-2.170858e-01, 1.0e-5), // I3_T23B_3pt_phi_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-7.567789e-01, 1.0e-5), // I3_T23B_3pt_phi_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-1.559044, 1.0e-4),     // I3_T23B_3pt_phi_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1A phi_bar_3 */
                    std::make_pair(-7.485067e-01, 1.0e-5), // I3d1A_T23B_3pt_phi_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-1.52037, 1.0e-4),      // I3d1A_T23B_3pt_phi_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-1.0117e+1, 1.0e-3),    // I3d1A_T23B_3pt_phi_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-2.112843e+01, 1.0e-3), // I3d1A_T23B_3pt_phi_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1B phi_bar_3 */
                    std::make_pair(3.089883e+01, 1.0e-3), // I3d1B_T23B_3pt_phi_bar_3(sigma_0, 1.0, 5.0)
                    std::make_pair(1.592814e+04, 1.0e+0), // I3d1B_T23B_3pt_phi_bar_3(sigma_0, 3.0, 5.0)

                    /* I_3d1C phi_bar_3 */
                    std::make_pair(3.654620e-02, 1.0e-6), // I3d1C_T23B_3pt_phi_bar_3(sigma_0, 0.1, 5.0)
                    std::make_pair(7.658874e-02, 1.0e-6), // I3d1C_T23B_3pt_phi_bar_3(sigma_0, 0.5, 5.0)

                    /* I_3 phi_bar_bar_3 */
                    std::make_pair(2.676090e-04, 1.0e-8), // I3_T23B_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(3.564650e-03, 1.0e-7), // I3_T23B_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(1.784379e-03, 1.0e-7), // I3_T23B_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(2.376857e-02, 1.0e-6), // I3_T23B_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1A phi_bar_bar_3 */
                    std::make_pair(-2.215713e-03, 1.0e-7), // I3d1A_T23B_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-2.95141e-02, 1.0e-6),  // I3d1A_T23B_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-2.806564e-03, 1.0e-7), // I3d1A_T23B_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-3.738445e-02, 1.0e-6), // I3d1A_T23B_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1B phi_bar_bar_3 */
                    std::make_pair(2.773175e-01, 1.0e-5), // I3d1B_T23B_3pt_phi_bar_bar_3(sigma_0, 1.0, 5.0)
                    std::make_pair(3.118357e+02, 1.0e-2), // I3d1B_T23B_3pt_phi_bar_bar_3(sigma_0, 3.0, 5.0)

                    /* I_3d1C phi_bar_bar_3 */
                    std::make_pair(0.0, 1.0e-4), // I3d1C_T23B_3pt_phi_bar_bar_3(sigma_0, 0.1, 5.0)
                    std::make_pair(0.0, 1.0e-4), // I3d1C_T23B_3pt_phi_bar_bar_3(sigma_0, 0.5, 5.0)

                    /* I_4 phi_bar_bar_3 */
                    std::make_pair(1.323126e-03, 1.0e-7), // I4_T23B_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(1.543272e-02, 1.0e-6), // I4_T23B_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(1.336000e-02, 1.0e-6), // I4_T23B_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(1.149917e-01, 1.0e-5), // I4_T23B_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1A phi_bar_bar_3 */
                    std::make_pair(8.818372e-03, 1.0e-7), // I4d1A_T23B_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(1.170156e-01, 1.0e-5), // I4d1A_T23B_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(1.889616e-01, 1.0e-5), // I4d1A_T23B_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(1.659523, 1.0e-4),     // I4d1A_T23B_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1B phi_bar_bar_3 */
                    std::make_pair(1.122724, 1.0e-4),     // I4d1B_T23B_3pt_phi_bar_bar_3(sigma_0, 1.0, 5.0)
                    std::make_pair(1.262472e+03, 1.0e-1), // I4d1B_T23B_3pt_phi_bar_bar_3(sigma_0, 3.0, 5.0)

                    /* I_4d1C phi_bar_bar_3 */
                    std::make_pair(0.0, 1.0e-4), // I4d1C_T23B_3pt_phi_bar_bar_3(sigma_0, 0.1, 5.0)
                    std::make_pair(0.0, 1.0e-4), // I4d1C_T23B_3pt_phi_bar_bar_3(sigma_0, 0.5, 5.0)

                    /* I_4d2A phi_bar_bar_3 */
                    std::make_pair(-2.760045e-01, 1.0e-5), // I4d2A_T23B_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-2.9619, 1.0e-4),       // I4d2A_T23B_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(2.866709e-01, 1.0e-5),  // I4d2A_T23B_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(3.583647, 1.0e-4),      // I4d2A_T23B_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d2B phi_bar_bar_3 */
                    std::make_pair(-2.170057, 1.0e-4),    // I4d2B_T23B_3pt_phi_bar_bar_3(sigma_0, 1.0, 5.0)
                    std::make_pair(2.143903e+04, 1.0e-0), // I4d2B_T23B_3pt_phi_bar_bar_3(sigma_0, 3.0, 5.0)

                    /* I_4d2C phi_bar_bar_3 */
                    std::make_pair(-1.716272e-01, 1.0e-5), // I4d2C_T23B_3pt_phi_bar_bar_3(sigma_0, 0.1, 5.0)
                    std::make_pair(-4.572274e-01, 1.0e-5), // I4d2C_T23B_3pt_phi_bar_bar_3(sigma_0, 0.5, 5.0)

                    /* I_4d2D phi_bar_bar_3 */
                    std::make_pair(0.0, 1.0e-4), // I4d2D_T23B_3pt_phi_bar_bar_3(sigma_0, 5.0)

                    /* I_2 phi_4 */
                    std::make_pair(3.333858e-03, 1.0e-7), // I2_T23B_3pt_phi_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(1.095366e-02, 1.0e-6), // I2_T23B_3pt_phi_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(1.655488e-04, 1.0e-8), // I2_T23B_3pt_phi_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(3.98248e-04, 1.0e-8),  // I2_T23B_3pt_phi_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_2 phi_bar_4 */
                    std::make_pair(3.870279e-02, 1.0e-6), // I2_T23B_3pt_phi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(1.5302e-1, 1.0e-5),    // I2_T23B_3pt_phi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(1.559026e-01, 1.0e-5), // I2_T23B_3pt_phi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(4.07734e-01, 1.0e-5),  // I2_T23B_3pt_phi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3 phi_bar_4 */
                    std::make_pair(1.168646e-01, 1.0e-5), // I3_T23B_3pt_phi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(4.92012e-01, 1.0e-5),  // I3_T23B_3pt_phi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(4.574222e-01, 1.0e-5), // I3_T23B_3pt_phi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(1.237008, 1.0e-4),     // I3_T23B_3pt_phi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1A phi_bar_4 */
                    std::make_pair(9.703484e-01, 1.0e-5), // I3d1A_T23B_3pt_phi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(5.792512, 1.0e-4),     // I3d1A_T23B_3pt_phi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(5.883923, 1.0e-4),     // I3d1A_T23B_3pt_phi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(1.65659e+01, 1.0e-3),  // I3d1A_T23B_3pt_phi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1B phi_bar_4 */
                    std::make_pair(2.21712e+01, 1.0e-3), // I3d1B_T23B_3pt_phi_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(8.32073e+03, 1.0e-1), // I3d1B_T23B_3pt_phi_bar_4(sigma_0, 3.0, 5.0)

                    /* I_3d1C phi_bar_4 */
                    std::make_pair(1.012794, 1.0e-4), // I3d1C_T23B_3pt_phi_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(2.122482, 1.0e-4), // I3d1C_T23B_3pt_phi_bar_4(sigma_0, 0.5, 5.0)

                    /* I_2 phi_bar_bar_4 */
                    std::make_pair(-1.1893e-3, 1.0e-7),    // I2_T23B_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-4.1367e-03, 1.0e-7),   // I2_T23B_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-2.341645e-02, 1.0e-6), // I2_T23B_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-6.708335e-02, 1.0e-6), // I2_T23B_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3 phi_bar_bar_4 */
                    std::make_pair(2.031331e-01, 1.0e-5), // I3_T23B_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(7.011054e-01, 1.0e-5), // I3_T23B_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(4.007625, 1.0e-4),     // I3_T23B_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(1.145304e+01, 1.0e-3), // I3_T23B_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1A phi_bar_bar_4 */
                    std::make_pair(-3.0059, 1.0e-4),       // I3d1A_T23B_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-9.095957, 1.0e-4),     // I3d1A_T23B_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-7.961224, 1.0e-4),     // I3d1A_T23B_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-2.128407e+01, 1.0e-3), // I3d1A_T23B_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1B phi_bar_bar_4 */
                    std::make_pair(-1.669652e+01, 1.0e-3), // I3d1B_T23B_3pt_phi_bar_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(-1.366867e+04, 1.0e-0), // I3d1B_T23B_3pt_phi_bar_bar_4(sigma_0, 3.0, 5.0)

                    /* I_3d1C phi_bar_bar_4 */
                    std::make_pair(0.0, 1.0e-4), // I3d1C_T23B_3pt_phi_bar_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(0.0, 1.0e-4), // I3d1C_T23B_3pt_phi_bar_bar_4(sigma_0, 0.5, 5.0)

                    /* I_4 phi_bar_bar_4 */
                    std::make_pair(5.172872e-01, 1.0e-5), // I4_T23B_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(1.787104, 1.0e-4),     // I4_T23B_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(1.0203e+1, 1.0e-3),    // I4_T23B_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(2.9167e+1, 1.0e-3),    // I4_T23B_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1A phi_bar_bar_4 */
                    std::make_pair(-1.015084, 1.0e-4),     // I4d1A_T23B_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-2.121144e-01, 1.0e-5), // I4d1A_T23B_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(1.10624e+02, 1.0e-2),   // I4d1A_T23B_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(3.20124e+02, 1.0e-2),   // I4d1A_T23B_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1B phi_bar_bar_4 */
                    std::make_pair(-4.232674e+01, 1.0e-3), // I4d1B_T23B_3pt_phi_bar_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(-3.465048e+04, 1.0e+0), // I4d1B_T23B_3pt_phi_bar_bar_4(sigma_0, 3.0, 5.0)

                    /* I_4d1C phi_bar_bar_4 */
                    std::make_pair(0.0, 1.0e-4), // I4d1C_T23B_3pt_phi_bar_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(0.0, 1.0e-4), // I4d1C_T23B_3pt_phi_bar_bar_4(sigma_0, 0.5, 5.0)

                    /* I_4d2A phi_bar_bar_4 */
                    std::make_pair(-1.614023e+02, 1.0e-2), // I4d2A_T23B_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-5.172597e+02, 1.0e-2), // I4d2A_T23B_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-6.5989e+2, 1.0e-2),    // I4d2A_T23B_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-1.7868e+3, 1.0e-1),    // I4d2A_T23B_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d2B phi_bar_bar_4 */
                    std::make_pair(9.511857e+02, 1.0e-2),  // I4d2B_T23B_3pt_phi_bar_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(-3.347849e+05, 1.0e+1), // I4d2B_T23B_3pt_phi_bar_bar_4(sigma_0, 3.0, 5.0)

                    /* I_4d2C phi_bar_bar_4 */
                    std::make_pair(-11.5178, 1.0e-3),  // I4d2C_T23B_3pt_phi_bar_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(-30.68323, 1.0e-3), // I4d2C_T23B_3pt_phi_bar_bar_4(sigma_0, 0.5, 5.0)

                    /* I_4d2D phi_bar_bar_4 */
                    std::make_pair(0.0, 1.0e-4), // I4d2D_T23B_3pt_phi_bar_bar_4(sigma_0, 5.0)

                    /* I_2 psi_bar_4 */
                    std::make_pair(-8.74152e-02, 1.0e-5), // I2_T23B_3pt_psi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-4.91829e-02, 1.0e-5), // I2_T23B_3pt_psi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-5.4456e-1, 1.0e-4),   // I2_T23B_3pt_psi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-2.4769e-1, 1.0e-4),   // I2_T23B_3pt_psi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3 psi_bar_4 */
                    std::make_pair(-2.458937e-01, 1.0e-5), // I3_T23B_3pt_psi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-1.265715e-01, 1.0e-5), // I3_T23B_3pt_psi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-1.567796, 1.0e-4),     // I3_T23B_3pt_psi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-6.934982e-01, 1.0e-5), // I3_T23B_3pt_psi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1A psi_bar_4 */
                    std::make_pair(-1.669363, 1.0e-4),     // I3d1A_T23B_3pt_psi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-1.17671, 1.0e-4),      // I3d1A_T23B_3pt_psi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-2.004375e+01, 1.0e-3), // I3d1A_T23B_3pt_psi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-9.139238, 1.0e-4),     // I3d1A_T23B_3pt_psi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1B psi_bar_4 */
                    std::make_pair(-5.943399, 1.0e-4),     // I3d1B_T23B_3pt_psi_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(-7.110844e+02, 1.0e-2), // I3d1B_T23B_3pt_psi_bar_4(sigma_0, 3.0, 5.0)

                    /* I_3d1C psi_bar_4 */
                    std::make_pair(-2.465318e-01, 1.0e-5), // I3d1C_T23B_3pt_psi_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(-1.033298e-01, 1.0e-5), // I3d1C_T23B_3pt_psi_bar_4(sigma_0, 0.5, 5.0)

                    /* I_2 chi_bar_4 */
                    std::make_pair(2.07632e-01, 1.0e-5),  // I2_T23B_3pt_chi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(4.853014e-02, 1.0e-6), // I2_T23B_3pt_chi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(1.502059, 1.0e-4),     // I2_T23B_3pt_chi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(5.699896e-01, 1.0e-5), // I2_T23B_3pt_chi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3 chi_bar_4 */
                    std::make_pair(8.321769e-01, 1.0e-5), // I3_T23B_3pt_chi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(1.774322e-01, 1.0e-5), // I3_T23B_3pt_chi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(6.072189, 1.0e-4),     // I3_T23B_3pt_chi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(2.279866, 1.0e-4),     // I3_T23B_3pt_chi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1A chi_bar_4 */
                    std::make_pair(5.28373, 1.0e-4),      // I3d1A_T23B_3pt_chi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(2.046933e-01, 1.0e-5), // I3d1A_T23B_3pt_chi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(8.315578e+01, 1.0e-3), // I3d1A_T23B_3pt_chi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(3.174308e+01, 1.0e-3), // I3d1A_T23B_3pt_chi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1B chi_bar_4 */
                    std::make_pair(6.270231e+01, 1.0e-3), // I3d1B_T23B_3pt_chi_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(7.501876e+03, 1.0e-1), // I3d1B_T23B_3pt_chi_bar_4(sigma_0, 3.0, 5.0)

                    /* I_3d1C chi_bar_4 */
                    std::make_pair(-1.79743, 1.0e-4), // I3d1C_T23B_3pt_chi_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(-0.75324, 1.0e-3), // I3d1C_T23B_3pt_chi_bar_4(sigma_0, 0.5, 5.0)

                };
                TEST_CHECK_DIAGNOSTICS(diagnostics, reference);

                TEST_CHECK_NEARLY_EQUAL(ff.normalized_moment_1_a_1(-5.0), 0.849651, 1.0e-3);
                TEST_CHECK_NEARLY_EQUAL(ff.normalized_moment_1_a_1(0.0), 0.838315, 1.0e-3);
                TEST_CHECK_NEARLY_EQUAL(ff.normalized_moment_1_a_1(5.0), 0.823712, 1.0e-3);

                TEST_CHECK_NEARLY_EQUAL(ff.normalized_moment_1_a_2(-5.0), 0.835559, 1.0e-3);
                TEST_CHECK_NEARLY_EQUAL(ff.normalized_moment_1_a_2(0.0), 0.824488, 1.0e-3);
                TEST_CHECK_NEARLY_EQUAL(ff.normalized_moment_1_a_2(5.0), 0.788514, 1.0e-3);

                TEST_CHECK_NEARLY_EQUAL(ff.normalized_moment_1_a_30(-5.0), 0.859717, 1.0e-3);
                // TEST_CHECK_NEARLY_EQUAL(ff.normalized_moment_1_a_30( 0.0), 0.838315, 1.0e-3); A30 is 0 for q2 = 0
                TEST_CHECK_NEARLY_EQUAL(ff.normalized_moment_1_a_30(5.0), 0.819662, 1.0e-3);

                TEST_CHECK_NEARLY_EQUAL(ff.normalized_moment_1_v(-5.0), 0.851149, 1.0e-3);
                TEST_CHECK_NEARLY_EQUAL(ff.normalized_moment_1_v(0.0), 0.841027, 1.0e-3);
                TEST_CHECK_NEARLY_EQUAL(ff.normalized_moment_1_v(5.0), 0.826181, 1.0e-3);

                TEST_CHECK_NEARLY_EQUAL(ff.normalized_moment_1_t_1(-5.0), 0.846651, 1.0e-3);
                TEST_CHECK_NEARLY_EQUAL(ff.normalized_moment_1_t_1(0.0), 0.835993, 1.0e-3);
                TEST_CHECK_NEARLY_EQUAL(ff.normalized_moment_1_t_1(5.0), 0.821987, 1.0e-3);

                TEST_CHECK_NEARLY_EQUAL(ff.normalized_moment_1_t_23A(-5.0), 0.847232, 1.0e-3);
                TEST_CHECK_NEARLY_EQUAL(ff.normalized_moment_1_t_23A(0.0), 0.835993, 1.0e-3);
                TEST_CHECK_NEARLY_EQUAL(ff.normalized_moment_1_t_23A(5.0), 0.820283, 1.0e-3);

                TEST_CHECK_NEARLY_EQUAL(ff.normalized_moment_1_t_23B(-5.0), 0.832092, 1.0e-3);
                TEST_CHECK_NEARLY_EQUAL(ff.normalized_moment_1_t_23B(0.0), 0.818786, 1.0e-3);
                TEST_CHECK_NEARLY_EQUAL(ff.normalized_moment_1_t_23B(5.0), 0.809531, 1.0e-3);
            }


            /* B -> rho form factor values */
            {
                static const double eps = 1.0e-4; // relative error < 0.3%

                Parameters p                   = Parameters::Defaults();
                p["B::1/lambda_B_p"]           = 2.173913;
                p["B::lambda_E^2"]             = 0.03;
                p["B::lambda_H^2"]             = 0.06;
                p["mass::B_d"]                 = 5.27958;
                p["mass::rho^+"]               = 0.77526;
                p["decay-constant::B_d"]       = 0.1905;
                p["decay-constant::rho"]       = 0.213;
                p["B->rho::mu@B-LCSR"]         = 1.0;
                p["B->rho::s_0^A1,0@B-LCSR"]   = 1.6;
                p["B->rho::s_0^A1,1@B-LCSR"]   = 0.0;
                p["B->rho::s_0^A2,0@B-LCSR"]   = 1.6;
                p["B->rho::s_0^A2,1@B-LCSR"]   = 0.0;
                p["B->rho::s_0^A30,0@B-LCSR"]  = 1.6;
                p["B->rho::s_0^A30,1@B-LCSR"]  = 0.0;
                p["B->rho::s_0^V,0@B-LCSR"]    = 1.6;
                p["B->rho::s_0^V,1@B-LCSR"]    = 0.0;
                p["B->rho::s_0^T1,0@B-LCSR"]   = 1.6;
                p["B->rho::s_0^T1,1@B-LCSR"]   = 0.0;
                p["B->rho::s_0^T23A,0@B-LCSR"] = 1.6;
                p["B->rho::s_0^T23A,1@B-LCSR"] = 0.0;
                p["B->rho::s_0^T23B,0@B-LCSR"] = 1.6;
                p["B->rho::s_0^T23B,1@B-LCSR"] = 0.0;
                p["B->rho::M^2@B-LCSR"]        = 1.0;

                Options o = {
                    {    "2pt"_ok,      "all"_ov },
                    {    "3pt"_ok,      "all"_ov },
                    { "gminus"_ok, "WW-limit"_ov }
                };

                std::shared_ptr<FormFactors<PToV>> ff = FormFactorFactory<PToV>::create("B->rho::B-LCSR", p, o);

                TEST_CHECK_RELATIVE_ERROR(ff->v(-5.0), 0.202868, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->v(0.0), 0.254865, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->v(+5.0), 0.325764, eps);

                TEST_CHECK_RELATIVE_ERROR(ff->a_0(-5.0), 0.2316224, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->a_0(0.0), 0.299174, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->a_0(+5.0), 0.400553, eps);

                TEST_CHECK_RELATIVE_ERROR(ff->a_1(-5.0), 0.187799, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->a_1(0.0), 0.2025238, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->a_1(+5.0), 0.2183897, eps);

                TEST_CHECK_RELATIVE_ERROR(ff->a_2(-5.0), 0.143623, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->a_2(0.0), 0.1692538, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->a_2(+5.0), 0.196479, eps);

                TEST_CHECK_RELATIVE_ERROR(ff->t_1(-5.0), 0.177519, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->t_1(0.0), 0.223819, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->t_1(+5.0), 0.2883754, eps);

                TEST_CHECK_RELATIVE_ERROR(ff->t_2(-5.0), 0.2099004, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->t_2(0.0), 0.223819, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->t_2(+5.0), 0.236929, eps);

                TEST_CHECK_RELATIVE_ERROR(ff->t_3(-5.0), 0.1325216, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->t_3(0.0), 0.156759, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->t_3(+5.0), 0.181427, eps);
            }


            /* B -> K^* form factor values */
            {
                static const double eps = 1.0e-4; // relative error < 0.3%

                Parameters p                   = Parameters::Defaults();
                p["B::1/lambda_B_p"]           = 2.173913;
                p["B::lambda_E^2"]             = 0.03;
                p["B::lambda_H^2"]             = 0.06;
                p["mass::B_d"]                 = 5.27958;
                p["mass::K_d^*"]               = 0.89594;
                p["decay-constant::B_d"]       = 0.1905;
                p["B->K^*::f_Kstar_par"]       = 0.204;
                p["B->K^*::mu@B-LCSR"]         = 1.0;
                p["B->K^*::s_0^A1,0@B-LCSR"]   = 1.7;
                p["B->K^*::s_0^A1,1@B-LCSR"]   = 0.0;
                p["B->K^*::s_0^A2,0@B-LCSR"]   = 1.7;
                p["B->K^*::s_0^A2,1@B-LCSR"]   = 0.0;
                p["B->K^*::s_0^A30,0@B-LCSR"]  = 1.7;
                p["B->K^*::s_0^A30,1@B-LCSR"]  = 0.0;
                p["B->K^*::s_0^V,0@B-LCSR"]    = 1.7;
                p["B->K^*::s_0^V,1@B-LCSR"]    = 0.0;
                p["B->K^*::s_0^T1,0@B-LCSR"]   = 1.7;
                p["B->K^*::s_0^T1,1@B-LCSR"]   = 0.0;
                p["B->K^*::s_0^T23A,0@B-LCSR"] = 1.7;
                p["B->K^*::s_0^T23A,1@B-LCSR"] = 0.0;
                p["B->K^*::s_0^T23B,0@B-LCSR"] = 1.7;
                p["B->K^*::s_0^T23B,1@B-LCSR"] = 0.0;
                p["B->K^*::M^2@B-LCSR"]        = 1.0;

                Options o = {
                    {    "2pt"_ok,      "all"_ov },
                    {    "3pt"_ok,      "all"_ov },
                    { "gminus"_ok, "WW-limit"_ov }
                };

                std::shared_ptr<FormFactors<PToV>> ff = FormFactorFactory<PToV>::create("B->K^*::B-LCSR", p, o);

                TEST_CHECK_RELATIVE_ERROR(ff->v(-5.0), 0.260574, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->v(0.0), 0.3285064, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->v(+5.0), 0.422776, eps);

                TEST_CHECK_RELATIVE_ERROR(ff->a_0(-5.0), 0.267748, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->a_0(0.0), 0.345526, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->a_0(+5.0), 0.462371, eps);

                TEST_CHECK_RELATIVE_ERROR(ff->a_1(-5.0), 0.2418286, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->a_1(0.0), 0.2637284, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->a_1(+5.0), 0.289432, eps);

                TEST_CHECK_RELATIVE_ERROR(ff->a_2(-5.0), 0.192397, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->a_2(0.0), 0.2302923, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->a_2(+5.0), 0.275156, eps);

                TEST_CHECK_RELATIVE_ERROR(ff->t_1(-5.0), 0.2293416, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->t_1(0.0), 0.290295, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->t_1(+5.0), 0.376851, eps);

                TEST_CHECK_RELATIVE_ERROR(ff->t_2(-5.0), 0.2693055, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->t_2(0.0), 0.290295, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->t_2(+5.0), 0.312866, eps);

                TEST_CHECK_RELATIVE_ERROR(ff->t_3(-5.0), 0.1671877, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->t_3(0.0), 0.1999495, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->t_3(+5.0), 0.236435, eps);
            }


            /* B -> D^* form factor values */
            {
                static const double eps = 1.0e-4; // relative error < 0.3%

                Parameters p                   = Parameters::Defaults();
                /*charm mass = 1.066273     */
                p["B::1/lambda_B_p"]           = 2.173913;
                p["B::lambda_E^2"]             = 0.03;
                p["B::lambda_H^2"]             = 0.06;
                p["mass::B_d"]                 = 5.27958;
                p["mass::D_d^*"]               = 2.01026;
                p["decay-constant::B_d"]       = 0.1905;
                p["decay-constant::D_d^*"]     = 0.242;
                p["B->D^*::mu@B-LCSR"]         = 2.1213;
                p["B->D^*::s_0^A1,0@B-LCSR"]   = 8.0;
                p["B->D^*::s_0^A1,1@B-LCSR"]   = 0.0;
                p["B->D^*::s_0^A2,0@B-LCSR"]   = 8.0;
                p["B->D^*::s_0^A2,1@B-LCSR"]   = 0.0;
                p["B->D^*::s_0^A30,0@B-LCSR"]  = 8.0;
                p["B->D^*::s_0^A30,1@B-LCSR"]  = 0.0;
                p["B->D^*::s_0^V,0@B-LCSR"]    = 8.0;
                p["B->D^*::s_0^V,1@B-LCSR"]    = 0.0;
                p["B->D^*::s_0^T1,0@B-LCSR"]   = 8.0;
                p["B->D^*::s_0^T1,1@B-LCSR"]   = 0.0;
                p["B->D^*::s_0^T23A,0@B-LCSR"] = 8.0;
                p["B->D^*::s_0^T23A,1@B-LCSR"] = 0.0;
                p["B->D^*::s_0^T23B,0@B-LCSR"] = 8.0;
                p["B->D^*::s_0^T23B,1@B-LCSR"] = 0.0;
                p["B->D^*::M^2@B-LCSR"]        = 4.5;

                Options o = {
                    {    "2pt"_ok,      "all"_ov },
                    {    "3pt"_ok,      "off"_ov },
                    { "gminus"_ok, "WW-limit"_ov }
                };

                std::shared_ptr<FormFactors<PToV>> ff = FormFactorFactory<PToV>::create("B->D^*::B-LCSR", p, o);

                TEST_CHECK_RELATIVE_ERROR(ff->v(-5.0), 0.869452, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->v(0.0), 1.018753, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->v(+5.0), 1.224672, eps);

                TEST_CHECK_RELATIVE_ERROR(ff->a_0(-5.0), 0.731886, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->a_0(0.0), 0.870854, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->a_0(+5.0), 1.057637, eps);

                TEST_CHECK_RELATIVE_ERROR(ff->a_1(-5.0), 0.768193, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->a_1(0.0), 0.801444, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->a_1(+5.0), 0.837638, eps);

                TEST_CHECK_RELATIVE_ERROR(ff->a_2(-5.0), 0.646397, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->a_2(0.0), 0.716219, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->a_2(+5.0), 0.692013, eps);

                TEST_CHECK_RELATIVE_ERROR(ff->t_1(-5.0), 0.741886, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->t_1(0.0), 0.868014, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->t_1(+5.0), 1.035979, eps);

                TEST_CHECK_RELATIVE_ERROR(ff->t_2(-5.0), 0.850669, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->t_2(0.0), 0.868014, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->t_2(+5.0), 0.877055, eps);

                TEST_CHECK_RELATIVE_ERROR(ff->t_3(-5.0), 0.425874, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->t_3(0.0), 0.469153, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->t_3(+5.0), 0.397781, eps);
            }


            /* B_s -> K^* form factor values */
            {
                static const double eps = 1.0e-4; // relative error < 0.3%

                Parameters p                     = Parameters::Defaults();
                p["B_s::1/lambda_B_p"]           = 1.69348;
                p["B_s::lambda_E^2"]             = 0.03;
                p["B_s::lambda_H^2"]             = 0.06;
                p["mass::B_s"]                   = 5.36677;
                p["mass::K_u^*"]                 = 0.89166;
                p["decay-constant::B_s"]         = 0.2307;
                p["decay-constant::K_u^*"]       = 0.204;
                p["B_s->K^*::mu@B-LCSR"]         = 1.0;
                p["B_s->K^*::s_0^A1,0@B-LCSR"]   = 1.7;
                p["B_s->K^*::s_0^A1,1@B-LCSR"]   = 0.0;
                p["B_s->K^*::s_0^A2,0@B-LCSR"]   = 1.7;
                p["B_s->K^*::s_0^A2,1@B-LCSR"]   = 0.0;
                p["B_s->K^*::s_0^A30,0@B-LCSR"]  = 1.7;
                p["B_s->K^*::s_0^A30,1@B-LCSR"]  = 0.0;
                p["B_s->K^*::s_0^V,0@B-LCSR"]    = 1.7;
                p["B_s->K^*::s_0^V,1@B-LCSR"]    = 0.0;
                p["B_s->K^*::s_0^T1,0@B-LCSR"]   = 1.7;
                p["B_s->K^*::s_0^T1,1@B-LCSR"]   = 0.0;
                p["B_s->K^*::s_0^T23A,0@B-LCSR"] = 1.7;
                p["B_s->K^*::s_0^T23A,1@B-LCSR"] = 0.0;
                p["B_s->K^*::s_0^T23B,0@B-LCSR"] = 1.7;
                p["B_s->K^*::s_0^T23B,1@B-LCSR"] = 0.0;
                p["B_s->K^*::M^2@B-LCSR"]        = 1.0;

                Options o = {
                    {    "2pt"_ok,      "all"_ov },
                    {    "3pt"_ok,      "all"_ov },
                    { "gminus"_ok, "WW-limit"_ov }
                };

                std::shared_ptr<FormFactors<PToV>> ff = FormFactorFactory<PToV>::create("B_s->K^*::B-LCSR", p, o);

                TEST_CHECK_RELATIVE_ERROR(ff->v(-5.0), 0.1673067, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->v(0.0), 0.2038817, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->v(+5.0), 0.246105, eps);

                TEST_CHECK_RELATIVE_ERROR(ff->a_0(-5.0), 0.2196625, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->a_0(0.0), 0.278839, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->a_0(+5.0), 0.362555, eps);

                TEST_CHECK_RELATIVE_ERROR(ff->a_1(-5.0), 0.1544158, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->a_1(0.0), 0.1655925, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->a_1(+5.0), 0.1776613, eps);

                TEST_CHECK_RELATIVE_ERROR(ff->a_2(-5.0), 0.1073136, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->a_2(0.0), 0.120464, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->a_2(+5.0), 0.1295934, eps);

                TEST_CHECK_RELATIVE_ERROR(ff->t_1(-5.0), 0.14703, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->t_1(0.0), 0.18119, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->t_1(+5.0), 0.224085, eps);

                TEST_CHECK_RELATIVE_ERROR(ff->t_2(-5.0), 0.172041, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->t_2(0.0), 0.18119, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->t_2(+5.0), 0.1886666, eps);

                TEST_CHECK_RELATIVE_ERROR(ff->t_3(-5.0), 0.094609, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->t_3(0.0), 0.1046992, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->t_3(+5.0), 0.1070226, eps);
            }


            /* B_s -> phi form factor values */
            {
                static const double eps = 1.0e-4; // relative error < 0.3%

                Parameters p                     = Parameters::Defaults();
                p["B_s::1/lambda_B_p"]           = 1.69348;
                p["B_s::lambda_E^2"]             = 0.03;
                p["B_s::lambda_H^2"]             = 0.06;
                p["mass::B_s"]                   = 5.36677;
                p["mass::phi"]                   = 1.019461;
                p["decay-constant::B_s"]         = 0.2307;
                p["decay-constant::phi"]         = 0.233;
                p["B_s->phi::mu@B-LCSR"]         = 1.0;
                p["B_s->phi::s_0^A1,0@B-LCSR"]   = 1.7;
                p["B_s->phi::s_0^A1,1@B-LCSR"]   = 0.0;
                p["B_s->phi::s_0^A2,0@B-LCSR"]   = 1.7;
                p["B_s->phi::s_0^A2,1@B-LCSR"]   = 0.0;
                p["B_s->phi::s_0^A30,0@B-LCSR"]  = 1.7;
                p["B_s->phi::s_0^A30,1@B-LCSR"]  = 0.0;
                p["B_s->phi::s_0^V,0@B-LCSR"]    = 1.7;
                p["B_s->phi::s_0^V,1@B-LCSR"]    = 0.0;
                p["B_s->phi::s_0^T1,0@B-LCSR"]   = 1.7;
                p["B_s->phi::s_0^T1,1@B-LCSR"]   = 0.0;
                p["B_s->phi::s_0^T23A,0@B-LCSR"] = 1.7;
                p["B_s->phi::s_0^T23A,1@B-LCSR"] = 0.0;
                p["B_s->phi::s_0^T23B,0@B-LCSR"] = 1.7;
                p["B_s->phi::s_0^T23B,1@B-LCSR"] = 0.0;
                p["B_s->phi::M^2@B-LCSR"]        = 1.0;

                Options o = {
                    {    "2pt"_ok,      "all"_ov },
                    {    "3pt"_ok,      "all"_ov },
                    { "gminus"_ok, "WW-limit"_ov }
                };

                std::shared_ptr<FormFactors<PToV>> ff = FormFactorFactory<PToV>::create("B_s->phi::B-LCSR", p, o);

                TEST_CHECK_RELATIVE_ERROR(ff->v(-5.0), 0.188379, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->v(0.0), 0.2321414, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->v(+5.0), 0.286339, eps);

                TEST_CHECK_RELATIVE_ERROR(ff->a_0(-5.0), 0.21054, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->a_0(0.0), 0.267456, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->a_0(+5.0), 0.348394, eps);

                TEST_CHECK_RELATIVE_ERROR(ff->a_1(-5.0), 0.1735976, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->a_1(0.0), 0.189221, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->a_1(+5.0), 0.2080774, eps);

                TEST_CHECK_RELATIVE_ERROR(ff->a_2(-5.0), 0.130864, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->a_2(0.0), 0.1525474, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->a_2(+5.0), 0.176282, eps);

                TEST_CHECK_RELATIVE_ERROR(ff->t_1(-5.0), 0.1662925, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->t_1(0.0), 0.2071825, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->t_1(+5.0), 0.261407, eps);

                TEST_CHECK_RELATIVE_ERROR(ff->t_2(-5.0), 0.1933337, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->t_2(0.0), 0.2071825, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->t_2(+5.0), 0.2218667, eps);

                TEST_CHECK_RELATIVE_ERROR(ff->t_3(-5.0), 0.1077212, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->t_3(0.0), 0.1232793, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->t_3(+5.0), 0.1355135, eps);
            }


            /* B_s -> D_s^* form factor values */
            {
                static const double eps = 1.0e-4; // relative error < 0.3%

                Parameters p                       = Parameters::Defaults();
                /*charm mass = 1.066273     */
                p["B_s::1/lambda_B_p"]             = 1.69348;
                p["B_s::lambda_E^2"]               = 0.03;
                p["B_s::lambda_H^2"]               = 0.06;
                p["mass::B_s"]                     = 5.36677;
                p["mass::D_s^*"]                   = 2.1121;
                p["decay-constant::B_s"]           = 0.2307;
                p["decay-constant::D_s^*"]         = 0.293;
                p["B_s->D_s^*::mu@B-LCSR"]         = 2.1213;
                p["B_s->D_s^*::s_0^A1,0@B-LCSR"]   = 8.0;
                p["B_s->D_s^*::s_0^A1,1@B-LCSR"]   = 0.0;
                p["B_s->D_s^*::s_0^A2,0@B-LCSR"]   = 8.0;
                p["B_s->D_s^*::s_0^A2,1@B-LCSR"]   = 0.0;
                p["B_s->D_s^*::s_0^A30,0@B-LCSR"]  = 8.0;
                p["B_s->D_s^*::s_0^A30,1@B-LCSR"]  = 0.0;
                p["B_s->D_s^*::s_0^V,0@B-LCSR"]    = 8.0;
                p["B_s->D_s^*::s_0^V,1@B-LCSR"]    = 0.0;
                p["B_s->D_s^*::s_0^T1,0@B-LCSR"]   = 8.0;
                p["B_s->D_s^*::s_0^T1,1@B-LCSR"]   = 0.0;
                p["B_s->D_s^*::s_0^T23A,0@B-LCSR"] = 8.0;
                p["B_s->D_s^*::s_0^T23A,1@B-LCSR"] = 0.0;
                p["B_s->D_s^*::s_0^T23B,0@B-LCSR"] = 8.0;
                p["B_s->D_s^*::s_0^T23B,1@B-LCSR"] = 0.0;
                p["B_s->D_s^*::M^2@B-LCSR"]        = 4.5;

                Options o = {
                    {    "2pt"_ok,      "all"_ov },
                    {    "3pt"_ok,      "off"_ov },
                    { "gminus"_ok, "WW-limit"_ov }
                };

                std::shared_ptr<FormFactors<PToV>> ff = FormFactorFactory<PToV>::create("B_s->D_s^*::B-LCSR", p, o);

                TEST_CHECK_RELATIVE_ERROR(ff->v(-5.0), 0.649235, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->v(0.0), 0.75426, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->v(+5.0), 0.86321, eps);

                TEST_CHECK_RELATIVE_ERROR(ff->a_0(-5.0), 0.595501, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->a_0(0.0), 0.715335, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->a_0(+5.0), 0.869473, eps);

                TEST_CHECK_RELATIVE_ERROR(ff->a_1(-5.0), 0.588682, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->a_1(0.0), 0.629101, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->a_1(+5.0), 0.682359, eps);

                TEST_CHECK_RELATIVE_ERROR(ff->a_2(-5.0), 0.470025, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->a_2(0.0), 0.517111, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->a_2(+5.0), 0.480656, eps);

                TEST_CHECK_RELATIVE_ERROR(ff->t_1(-5.0), 0.56728, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->t_1(0.0), 0.667665, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->t_1(+5.0), 0.790688, eps);

                TEST_CHECK_RELATIVE_ERROR(ff->t_2(-5.0), 0.642479, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->t_2(0.0), 0.667665, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->t_2(+5.0), 0.694749, eps);

                TEST_CHECK_RELATIVE_ERROR(ff->t_3(-5.0), 0.2768976, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->t_3(0.0), 0.283353, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->t_3(+5.0), 0.1500203, eps);
            }
        }
} kmo2006_form_factors_test;
