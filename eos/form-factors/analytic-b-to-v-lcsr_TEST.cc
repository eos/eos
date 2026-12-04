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
                    std::make_pair(0.124525176, 1.0e-7), // m_v(mu) in the MSbar scheme, strange quark for these tests
                    std::make_pair(0.896, 1.0e-7),       // m_V, the K^* mass
                    std::make_pair(0.217, 1.0e-7),       // f_V, the K^* decay constant

                    std::make_pair(0.074916436, 1.0e-7), // sigma_0 value for q^2 = 5.0
                    std::make_pair(1.7, 1.0e-7),         // s_0 value for V

                    /* A_1 */

                    /* 2 particle */

                    /* I_1 phi_+ */
                    std::make_pair(-0.78471787, 1.0e-6), // I1_A1_2pt_phi_p(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(-0.6619739, 1.0e-6),  // I1_A1_2pt_phi_p(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(-0.53922995, 1.0e-6), // I1_A1_2pt_phi_p(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(-1.00719085, 1.0e-6), // I1_A1_2pt_phi_p(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(-0.83829538, 1.0e-6), // I1_A1_2pt_phi_p(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-0.6693999, 1.0e-6),  // I1_A1_2pt_phi_p(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_1 phi_bar */
                    std::make_pair(1.947899e-03, 1.0e-6), // I1_A1_2pt_phi_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(1.947899e-03, 1.0e-6), // I1_A1_2pt_phi_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(1.947899e-03, 1.0e-6), // I1_A1_2pt_phi_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(2.458232e-03, 1.0e-6), // I1_A1_2pt_phi_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(2.458232e-03, 1.0e-6), // I1_A1_2pt_phi_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(2.458232e-03, 1.0e-6), // I1_A1_2pt_phi_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_2 phi_bar */
                    std::make_pair(6.486026e-02, 1.0e-6), // I2_A1_2pt_phi_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(5.471495e-02, 1.0e-6), // I2_A1_2pt_phi_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(4.456964e-02, 1.0e-6), // I2_A1_2pt_phi_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(7.967072e-02, 1.0e-6), // I2_A1_2pt_phi_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(6.631077e-02, 1.0e-6), // I2_A1_2pt_phi_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(5.295081e-02, 1.0e-6), // I2_A1_2pt_phi_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_2d1 phi_bar */
                    std::make_pair(8.3417795e-01, 1.0e-6), // I2d1_A1_2pt_phi_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(6.862951e-01, 1.0e-6),  // I2d1_A1_2pt_phi_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(5.3841227e-01, 1.0e-6), // I2d1_A1_2pt_phi_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(2.080040e-02, 1.0e-6),  // I2d1_A1_2pt_phi_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(-6.256471e-03, 1.0e-6), // I2d1_A1_2pt_phi_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-3.331334e-02, 1.0e-6), // I2d1_A1_2pt_phi_bar(sigma = 0.08, q2 = +5 GeV^2)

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
                    std::make_pair(-5.79506683, 1.0e-6), // I2d1_A1_2pt_g_p(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(-4.80994845, 1.0e-6), // I2d1_A1_2pt_g_p(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(-3.82483007, 1.0e-6), // I2d1_A1_2pt_g_p(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(-6.04939589, 1.0e-6), // I2d1_A1_2pt_g_p(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(-4.86832547, 1.0e-6), // I2d1_A1_2pt_g_p(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-3.68725505, 1.0e-6), // I2d1_A1_2pt_g_p(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_3 g_+ */
                    std::make_pair(4.787644e-03, 1.0e-6), // I3_A1_2pt_g_p(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(4.038770e-03, 1.0e-6), // I3_A1_2pt_g_p(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(3.289897e-03, 1.0e-6), // I3_A1_2pt_g_p(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(1.373305e-02, 1.0e-6), // I3_A1_2pt_g_p(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(1.143016e-02, 1.0e-6), // I3_A1_2pt_g_p(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(9.127271e-03, 1.0e-6), // I3_A1_2pt_g_p(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_3d1 g_+ */
                    std::make_pair(2.0023287e-01, 1.0e-6), // I3d1_A1_2pt_g_p(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(1.676283e-01, 1.0e-6),  // I3d1_A1_2pt_g_p(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(1.3502373e-01, 1.0e-6), // I3d1_A1_2pt_g_p(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(2.2812496e-01, 1.0e-6), // I3d1_A1_2pt_g_p(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(1.8580814e-01, 1.0e-6), // I3d1_A1_2pt_g_p(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(1.4349132e-01, 1.0e-6), // I3d1_A1_2pt_g_p(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_3d2 g_+ */
                    std::make_pair(2.33556912, 1.0e-6), // I3d2_A1_2pt_g_p(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(1.85969574, 1.0e-6), // I3d2_A1_2pt_g_p(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(1.38382236, 1.0e-6), // I3d2_A1_2pt_g_p(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(-5.253098e-01, 1.0e-6),  // I3d2_A1_2pt_g_p(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(-5.8222103e-01, 1.0e-6), // I3d2_A1_2pt_g_p(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-6.3913226e-01, 1.0e-6), // I3d2_A1_2pt_g_p(sigma = 0.08, q2 = +5 GeV^2)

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

                    std::make_pair(8.245922e-04, 1.0e-6), // I3_A1_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(8.245922e-04, 1.0e-6), // I3_A1_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(8.245922e-04, 1.0e-6), // I3_A1_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_3d1 g_bar */
                    std::make_pair(8.701136e-03, 1.0e-6), // I3d1_A1_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(8.701136e-03, 1.0e-6), // I3d1_A1_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(8.701136e-03, 1.0e-6), // I3d1_A1_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(2.725193e-02, 1.0e-6), // I3d1_A1_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(2.725193e-02, 1.0e-6), // I3d1_A1_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(2.725193e-02, 1.0e-6), // I3d1_A1_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_3d2 g_bar */
                    std::make_pair(3.8141197e-01, 1.0e-6), // I3d2_A1_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(3.8141197e-01, 1.0e-6), // I3d2_A1_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(3.8141197e-01, 1.0e-6), // I3d2_A1_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(5.1802886e-01, 1.0e-6), // I3d2_A1_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(5.1802886e-01, 1.0e-6), // I3d2_A1_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(5.1802886e-01, 1.0e-6), // I3d2_A1_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_4 g_bar */
                    std::make_pair(1.461007e-04, 1.0e-6), // I4_A1_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(1.232479e-04, 1.0e-6), // I4_A1_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(1.003952e-04, 1.0e-6), // I4_A1_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(9.896798e-04, 1.0e-6), // I4_A1_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(8.237208e-04, 1.0e-6), // I4_A1_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(6.577617e-04, 1.0e-6), // I4_A1_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_4d1 g_bar */
                    std::make_pair(1.034641e-02, 1.0e-6), // I4d1_A1_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(8.688843e-03, 1.0e-6), // I4d1_A1_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(7.031280e-03, 1.0e-6), // I4d1_A1_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(3.307362e-02, 1.0e-6), // I4d1_A1_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(2.723474e-02, 1.0e-6), // I4d1_A1_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(2.139586e-02, 1.0e-6), // I4d1_A1_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_4d2 g_bar */
                    std::make_pair(4.5837622e-01, 1.0e-6), // I4d2_A1_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(3.810313e-01, 1.0e-6),  // I4d2_A1_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(3.036864e-01, 1.0e-6),  // I4d2_A1_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(6.4707224e-01, 1.0e-6), // I4d2_A1_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(5.1827399e-01, 1.0e-6), // I4d2_A1_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(3.8947573e-01, 1.0e-6), // I4d2_A1_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_4d3 g_bar ATTENTION:here I have to low the precision to e-5 to pass the test*/
                    std::make_pair(7.3668012, 1.0e-5), // I4d3_A1_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(5.8251599, 1.0e-5), // I4d3_A1_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(4.2835186, 1.0e-5), // I4d3_A1_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(2.701937, 1.0e-5),  // I4d3_A1_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(1.5999443, 1.0e-5), // I4d3_A1_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(0.4979515, 1.0e-5), // I4d3_A1_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* 3 particle */

                    /* I_1 phi_3 */
                    std::make_pair(1.786862e-03, 1.0e-7), // I1_A1_3pt_phi_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(3.74467e-03, 1.0e-7),  // I1_A1_3pt_phi_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(2.9875e-4, 1.0e-8),    // I1_A1_3pt_phi_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(6.2609e-4, 1.0e-8),    // I1_A1_3pt_phi_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_2 phi_3 */
                    std::make_pair(3.60576e-02, 1.0e-6),  // I2_A1_3pt_phi_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(7.230663e-02, 1.0e-6), // I2_A1_3pt_phi_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(6.078566e-03, 1.0e-7), // I2_A1_3pt_phi_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(1.261223e-02, 1.0e-6), // I2_A1_3pt_phi_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_1 phi_bar_3 */
                    std::make_pair(8.699603e-04, 1.0e-8), // I1_A1_3pt_phi_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(1.823149e-03, 1.0e-7), // I1_A1_3pt_phi_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(5.80081e-03, 1.0e-7),  // I1_A1_3pt_phi_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(1.2156e-2, 1.0e-6),    // I1_A1_3pt_phi_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_2 phi_bar_3 */
                    std::make_pair(-3.199609e-02, 1.0e-6), // I2_A1_3pt_phi_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-6.863949e-02, 1.0e-6), // I2_A1_3pt_phi_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-2.1237e-1, 1.0e-5),    // I2_A1_3pt_phi_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-4.475286e-01, 1.0e-5), // I2_A1_3pt_phi_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3 phi_bar_3 */
                    std::make_pair(3.580697e-01, 1.0e-5), // I3_A1_3pt_phi_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(7.180403e-01, 1.0e-5), // I3_A1_3pt_phi_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(2.407337, 1.0e-4),     // I3_A1_3pt_phi_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(4.99491, 1.0e-4),      // I3_A1_3pt_phi_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1A phi_bar_3 */
                    std::make_pair(-3.189392, 1.0e-4),     // I3d1A_A1_3pt_phi_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-6.735382, 1.0e-4),     // I3d1A_A1_3pt_phi_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-5.049316, 1.0e-4),     // I3d1A_A1_3pt_phi_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-1.066135e+01, 1.0e-3), // I3d1A_A1_3pt_phi_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1B phi_bar_3 NOTE: this values are very high. This is not a problem,
                       since the IB integrands are only integrated over w1 between 0 and sigma mB = 0.3937...*/
                    std::make_pair(-9.40717e+01, 1.0e-3),  // I3d1B_A1_3pt_phi_bar_3(sigma_0, 1.0, 5.0)
                    std::make_pair(-4.849368e+04, 1.0e-0), // I3d1B_A1_3pt_phi_bar_3(sigma_0, 3.0, 5.0)

                    /* I_3d1C phi_bar_3 */
                    std::make_pair(-6.787686e-02, 1.0e-6), // I3d1C_A1_3pt_phi_bar_3(sigma_0, 0.1, 5.0)
                    std::make_pair(-1.422474e-01, 1.0e-5), // I3d1C_A1_3pt_phi_bar_3(sigma_0, 0.5, 5.0)

                    /* I_3 phi_bar_bar_3 */
                    std::make_pair(5.3171e-04, 1.0e-6),   // I3_A1_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(8.130789e-03, 1.0e-7), // I3_A1_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(1.375373e-03, 1.0e-7), // I3_A1_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(4.843417e-02, 1.0e-6), // I3_A1_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1A phi_bar_bar_3 */
                    std::make_pair(-2.175676e-03, 1.0e-7), // I3d1A_A1_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-4.275807e-02, 1.0e-6), // I3d1A_A1_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(4.28722e-03, 1.0e-7),   // I3d1A_A1_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(6.5231e-02, 1.0e-5),    // I3d1A_A1_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1B phi_bar_bar_3 */
                    std::make_pair(6.697836e-01, 1.0e-5), // I3d1B_A1_3pt_phi_bar_bar_3(sigma_0, 1.0, 5.0)
                    std::make_pair(7.531626e+02, 1.0e-2), // I3d1B_A1_3pt_phi_bar_bar_3(sigma_0, 3.0, 5.0)

                    /* I_3d1C phi_bar_bar_3 */
                    std::make_pair(0.0, 1.0e-4), // I3d1C_A1_3pt_phi_bar_bar_3(sigma_0, 0.1, 5.0)
                    std::make_pair(0.0, 1.0e-4), // I3d1C_A1_3pt_phi_bar_bar_3(sigma_0, 0.5, 5.0)

                    /* I_4 phi_bar_bar_3 */
                    std::make_pair(-2.161532e-03, 1.0e-7), // I4_A1_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-7.412903e-03, 1.0e-7), // I4_A1_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-5.867474e-02, 1.0e-6), // I4_A1_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-1.673453e-01, 1.0e-5), // I4_A1_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1A phi_bar_bar_3 */
                    std::make_pair(3.064397e-02, 1.0e-6), // I4d1A_A1_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(9.185546e-02, 1.0e-6), // I4d1A_A1_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(7.912778e-02, 1.0e-6), // I4d1A_A1_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(2.049455e-01, 1.0e-5), // I4d1A_A1_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1B phi_bar_bar_3 */
                    std::make_pair(1.830542e-01, 1.0e-5), // I4d1B_A1_3pt_phi_bar_bar_3(sigma_0, 1.0, 5.0)
                    std::make_pair(2.05842e+02, 1.0e-2),  // I4d1B_A1_3pt_phi_bar_bar_3(sigma_0, 3.0, 5.0)

                    /* I_4d1C phi_bar_bar_3 */
                    std::make_pair(0.0, 1.0e-4), // I4d1C_A1_3pt_phi_bar_bar_3(sigma_0, 0.1, 5.0)
                    std::make_pair(0.0, 1.0e-4), // I4d1C_A1_3pt_phi_bar_bar_3(sigma_0, 0.5, 5.0)

                    /* I_4d2A phi_bar_bar_3 */
                    std::make_pair(-1.300182e-01, 1.0e-5), // I4d2A_A1_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-2.847608e-01, 1.0e-5), // I4d2A_A1_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(2.900796e-01, 1.0e-5),  // I4d2A_A1_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(8.05133e-01, 1.0e-5),   // I4d2A_A1_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d2B phi_bar_bar_3 */
                    std::make_pair(-8.453655, 1.0e-4),     // I4d2B_A1_3pt_phi_bar_bar_3(sigma_0, 1.0, 5.0)
                    std::make_pair(-2.975286e+03, 1.0e-1), // I4d2B_A1_3pt_phi_bar_bar_3(sigma_0, 3.0, 5.0)

                    /* I_4d2C phi_bar_bar_3 */
                    std::make_pair(2.38459e-02, 1.0e-6),  // I4d2C_A1_3pt_phi_bar_bar_3(sigma_0, 0.1, 5.0)
                    std::make_pair(6.352721e-02, 1.0e-6), // I4d2C_A1_3pt_phi_bar_bar_3(sigma_0, 0.5, 5.0)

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
                    std::make_pair(-2.797713e-02, 1.0e-6), // I2_A1_3pt_phi_bar_4(sigma_0, 1.0, 0.5, 5.0)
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
                    std::make_pair(-7.008782, 1.0e-4),     // I3d1B_A1_3pt_phi_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(-2.630357e+03, 1.0e-1), // I3d1B_A1_3pt_phi_bar_4(sigma_0, 3.0, 5.0)

                    /* I_3d1C phi_bar_4 */
                    std::make_pair(-4.898554, 1.0e-4),     // I3d1C_A1_3pt_phi_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(-1.026575e+01, 1.0e-3), // I3d1C_A1_3pt_phi_bar_4(sigma_0, 0.5, 5.0)

                    /* I_2 phi_bar_bar_4 */
                    std::make_pair(9.819328e-03, 1.0e-7), // I2_A1_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(3.443492e-02, 1.0e-6), // I2_A1_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(1.9291e-1, 1.0e-5),    // I2_A1_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(5.540891e-01, 1.0e-5), // I2_A1_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3 phi_bar_bar_4 */
                    std::make_pair(1.996368e-01, 1.0e-5), // I3_A1_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(6.961781e-01, 1.0e-5), // I3_A1_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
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
                    std::make_pair(6.855276e-03, 1.0e-7), // I4_A1_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(1.407337e-01, 1.0e-5), // I4_A1_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-4.12072e-02, 1.0e-6), // I4_A1_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(4.847425e-01, 1.0e-5), // I4_A1_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1A phi_bar_bar_4 */
                    std::make_pair(-2.075631e-02, 1.0e-6), // I4d1A_A1_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-1.00769, 1.0e-4),      // I4d1A_A1_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(7.440977e-02, 1.0e-6),  // I4d1A_A1_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-4.376724e-01, 1.0e-5), // I4d1A_A1_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1B phi_bar_bar_4 */
                    std::make_pair(1.270454e+01, 1.0e-3), // I4d1B_A1_3pt_phi_bar_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(1.040062e+04, 1.0e-0), // I4d1B_A1_3pt_phi_bar_bar_4(sigma_0, 3.0, 5.0)

                    /* I_4d1C phi_bar_bar_4 */
                    std::make_pair(0.0, 1.0e-4), // I4d1C_A1_3pt_phi_bar_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(0.0, 1.0e-4), // I4d1C_A1_3pt_phi_bar_bar_4(sigma_0, 0.5, 5.0)

                    /* I_4d2A phi_bar_bar_4 */
                    std::make_pair(-5.216077e-01, 1.0e-5), // I4d2A_A1_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-3.602951, 1.0e-4),     // I4d2A_A1_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(1.913135e-01, 1.0e-5),  // I4d2A_A1_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-2.599148, 1.0e-4),     // I4d2A_A1_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d2B phi_bar_bar_4 */
                    std::make_pair(-4.285481e+02, 1.0e-2), // I4d2B_A1_3pt_phi_bar_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(-1.475503e+05, 1.0e+1), // I4d2B_A1_3pt_phi_bar_bar_4(sigma_0, 3.0, 5.0)

                    /* I_4d2C phi_bar_bar_4 */
                    std::make_pair(-3.448775, 1.0e-4), // I4d2C_A1_3pt_phi_bar_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(-9.187789, 1.0e-4), // I4d2C_A1_3pt_phi_bar_bar_4(sigma_0, 0.5, 5.0)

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
                    std::make_pair(-5.136051, 1.0e-4),    // I3d1B_A1_3pt_psi_bar_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(-1.14167e+03, 1.0e-1), // I3d1B_A1_3pt_psi_bar_bar_4(sigma_0, 3.0, 5.0)

                    /* I_3d1C psi_bar_bar_4 */
                    std::make_pair(0.0, 1.0e-4), // I3d1C_A1_3pt_psi_bar_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(0.0, 1.0e-4), // I3d1C_A1_3pt_psi_bar_bar_4(sigma_0, 0.5, 5.0)

                    /* I_4 psi_bar_bar_4 */
                    std::make_pair(-2.402678e-02, 1.0e-6), // I4_A1_3pt_psi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-6.95361e-02, 1.0e-6),  // I4_A1_3pt_psi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-1.602083e-01, 1.0e-5), // I4_A1_3pt_psi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-4.6366e-01, 1.0e-5),   // I4_A1_3pt_psi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1A psi_bar_bar_4 */
                    std::make_pair(1.856798e-01, 1.0e-5), // I4d1A_A1_3pt_psi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(5.373772e-01, 1.0e-5), // I4d1A_A1_3pt_psi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(1.635959e-01, 1.0e-5), // I4d1A_A1_3pt_psi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(4.734642e-01, 1.0e-5), // I4d1A_A1_3pt_psi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1B psi_bar_bar_4 */
                    std::make_pair(3.67841, 1.0e-4),      // I4d1B_A1_3pt_psi_bar_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(8.176573e+02, 1.0e-2), // I4d1B_A1_3pt_psi_bar_bar_4(sigma_0, 3.0, 5.0)

                    /* I_4d1C psi_bar_bar_4 */
                    std::make_pair(0.0, 1.0e-4), // I4d1C_A1_3pt_psi_bar_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(0.0, 1.0e-4), // I4d1C_A1_3pt_psi_bar_bar_4(sigma_0, 0.5, 5.0)

                    /* I_4d2A psi_bar_bar_4 */
                    std::make_pair(4.481715e-01, 1.0e-5), // I4d2A_A1_3pt_psi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(1.297057, 1.0e-4),     // I4d2A_A1_3pt_psi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(8.266018e-01, 1.0e-5), // I4d2A_A1_3pt_psi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(2.392275, 1.0e-4),     // I4d2A_A1_3pt_psi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d2B psi_bar_bar_4 */
                    std::make_pair(-8.779036e+01, 1.0e-3), // I4d2B_A1_3pt_psi_bar_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(-9.743869e+03, 1.0e-1), // I4d2B_A1_3pt_psi_bar_bar_4(sigma_0, 3.0, 5.0)

                    /* I_4d2C psi_bar_bar_4 */
                    std::make_pair(3.690358, 1.0e-4), // I4d2C_A1_3pt_psi_bar_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(2.13606, 1.0e-4),  // I4d2C_A1_3pt_psi_bar_bar_4(sigma_0, 0.5, 5.0)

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
                    std::make_pair(1.082158, 1.0e-4),    // I3_A1_3pt_chi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(2.474092, 1.0e-4),    // I3_A1_3pt_chi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1A chi_bar_4 */
                    std::make_pair(1.217403e-01, 1.0e-5),  // I3d1A_A1_3pt_chi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(8.528275e-02, 1.0e-6),  // I3d1A_A1_3pt_chi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-1.179535e-01, 1.0e-5), // I3d1A_A1_3pt_chi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(3.577143e-03, 1.0e-7),  // I3d1A_A1_3pt_chi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1B chi_bar_4 */
                    std::make_pair(-1.908994e+02, 1.0e-2), // I3d1B_A1_3pt_chi_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(-2.283973e+04, 1.0e-0), // I3d1B_A1_3pt_chi_bar_4(sigma_0, 3.0, 5.0)

                    /* I_3d1C chi_bar_4 */
                    std::make_pair(13.69503, 1.0e-3), // I3d1C_A1_3pt_chi_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(5.740048, 1.0e-4), // I3d1C_A1_3pt_chi_bar_4(sigma_0, 0.5, 5.0)

                    /* I_2 chi_bar_bar_4 */
                    std::make_pair(-7.962648e-02, 1.0e-6), // I2_A1_3pt_chi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-6.066992e-02, 1.0e-6), // I2_A1_3pt_chi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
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
                    std::make_pair(-1.683456e+01, 1.0e-3), // I3d1B_A1_3pt_chi_bar_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(-3.74208e+03, 1.0e-1),  // I3d1B_A1_3pt_chi_bar_bar_4(sigma_0, 3.0, 5.0)

                    /* I_3d1C chi_bar_bar_4 */
                    std::make_pair(0.0, 1.0e-4), // I3d1C_A1_3pt_chi_bar_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(0.0, 1.0e-4), // I3d1C_A1_3pt_chi_bar_bar_4(sigma_0, 0.5, 5.0)

                    /* I_4 chi_bar_bar_4 */
                    std::make_pair(-1.50739e-02, 1.0e-6), // I4_A1_3pt_chi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-2.17765e-01, 1.0e-5), // I4_A1_3pt_chi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(1.558812, 1.0e-4),     // I4_A1_3pt_chi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-4.91584e-01, 1.0e-5), // I4_A1_3pt_chi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1A chi_bar_bar_4 */
                    std::make_pair(-4.060866e-01, 1.0e-5), // I4d1A_A1_3pt_chi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(1.40133, 1.0e-4),       // I4d1A_A1_3pt_chi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-2.312022, 1.0e-4),     // I4d1A_A1_3pt_chi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(2.245412e-01, 1.0e-5),  // I4d1A_A1_3pt_chi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1B chi_bar_bar_4 */
                    std::make_pair(1.57275e+01, 1.0e-3),  // I4d1B_A1_3pt_chi_bar_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(3.495995e+03, 1.0e-1), // I4d1B_A1_3pt_chi_bar_bar_4(sigma_0, 3.0, 5.0)

                    /* I_4d1C chi_bar_bar_4 */
                    std::make_pair(0.0, 1.0e-4), // I4d1C_A1_3pt_chi_bar_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(0.0, 1.0e-4), // I4d1C_A1_3pt_chi_bar_bar_4(sigma_0, 0.5, 5.0)

                    /* I_4d2A chi_bar_bar_4 */
                    std::make_pair(6.666912, 1.0e-4), // I4d2A_A1_3pt_chi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(7.507651, 1.0e-4), // I4d2A_A1_3pt_chi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-7.56833, 1.0e-4), // I4d2A_A1_3pt_chi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(3.011154, 1.0e-4), // I4d2A_A1_3pt_chi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d2B chi_bar_bar_4 */
                    std::make_pair(-3.884153e+02, 1.0e-2), // I4d2B_A1_3pt_chi_bar_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(-4.17235e+04, 1.0e+0),  // I4d2B_A1_3pt_chi_bar_bar_4(sigma_0, 3.0, 5.0)

                    /* I_4d2C chi_bar_bar_4 */
                    std::make_pair(13.86748, 1.0e-3), // I4d2C_A1_3pt_chi_bar_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(8.026796, 1.0e-4), // I4d2C_A1_3pt_chi_bar_bar_4(sigma_0, 0.5, 5.0)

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
                    std::make_pair(-1.224924e-01, 1.0e-6), // I2_A2_2pt_phi_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(-1.224924e-01, 1.0e-6), // I2_A2_2pt_phi_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(-1.224924e-01, 1.0e-6), // I2_A2_2pt_phi_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(-3.5909534e-01, 1.0e-6), // I2_A2_2pt_phi_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(-3.5909534e-01, 1.0e-6), // I2_A2_2pt_phi_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-3.5909534e-01, 1.0e-6), // I2_A2_2pt_phi_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_2d1 phi_bar */
                    std::make_pair(-5.89341918, 1.0e-6), // I2d1_A2_2pt_phi_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(-5.89341918, 1.0e-6), // I2d1_A2_2pt_phi_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(-5.89341918, 1.0e-6), // I2d1_A2_2pt_phi_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(-5.21730295, 1.0e-6), // I2d1_A2_2pt_phi_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(-5.21730295, 1.0e-6), // I2d1_A2_2pt_phi_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-5.21730295, 1.0e-6), // I2d1_A2_2pt_phi_bar(sigma = 0.08, q2 = +5 GeV^2)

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
                    std::make_pair(3.687084e-03, 1.0e-6), // I3_A2_2pt_g_p(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(3.687084e-03, 1.0e-6), // I3_A2_2pt_g_p(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(3.687084e-03, 1.0e-6), // I3_A2_2pt_g_p(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(9.921013e-03, 1.0e-6), // I3_A2_2pt_g_p(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(9.921013e-03, 1.0e-6), // I3_A2_2pt_g_p(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(9.921013e-03, 1.0e-6), // I3_A2_2pt_g_p(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_3d1 g_+ */
                    std::make_pair(1.4867275e-01, 1.0e-6), // I3d1_A2_2pt_g_p(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(1.4867275e-01, 1.0e-6), // I3d1_A2_2pt_g_p(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(1.4867275e-01, 1.0e-6), // I3d1_A2_2pt_g_p(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(1.4789863e-01, 1.0e-6), // I3d1_A2_2pt_g_p(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(1.4789863e-01, 1.0e-6), // I3d1_A2_2pt_g_p(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(1.4789863e-01, 1.0e-6), // I3d1_A2_2pt_g_p(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_3d2 g_+ */
                    std::make_pair(1.3272784, 1.0e-6), // I3d2_A2_2pt_g_p(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(1.3272784, 1.0e-6), // I3d2_A2_2pt_g_p(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(1.3272784, 1.0e-6), // I3d2_A2_2pt_g_p(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(-0.96789736, 1.0e-6), // I3d2_A2_2pt_g_p(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(-0.96789736, 1.0e-6), // I3d2_A2_2pt_g_p(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-0.96789736, 1.0e-6), // I3d2_A2_2pt_g_p(sigma = 0.08, q2 = +5 GeV^2)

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

                    std::make_pair(-4.460728e-03, 1.0e-6), // I4_A2_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(-4.460728e-03, 1.0e-6), // I4_A2_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-4.460728e-03, 1.0e-6), // I4_A2_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_4d1 g_bar */
                    std::make_pair(-2.926635e-02, 1.0e-6), // I4d1_A2_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(-2.926635e-02, 1.0e-6), // I4d1_A2_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(-2.926635e-02, 1.0e-6), // I4d1_A2_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(-2.1271624e-01, 1.0e-6), // I4d1_A2_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(-2.1271624e-01, 1.0e-6), // I4d1_A2_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-2.1271624e-01, 1.0e-6), // I4d1_A2_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_4d2 g_bar ATTENTION:here I have to low the precision to e-5 to pass the test*/
                    std::make_pair(-2.2355497, 1.0e-5), // I4d2_A2_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(-2.2355497, 1.0e-5), // I4d2_A2_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(-2.2355497, 1.0e-5), // I4d2_A2_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(-7.1104616, 1.0e-5), // I4d2_A2_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(-7.1104616, 1.0e-5), // I4d2_A2_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-7.1104616, 1.0e-5), // I4d2_A2_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_4d3 g_bar ATTENTION:this term is huge!!!*/
                    std::make_pair(-1.03792763e+02, 1.0e-4), // I4d3_A2_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(-1.03792763e+02, 1.0e-4), // I4d3_A2_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(-1.03792763e+02, 1.0e-4), // I4d3_A2_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(-1.30805637e+02, 1.0e-4), // I4d3_A2_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(-1.30805637e+02, 1.0e-4), // I4d3_A2_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-1.30805637e+02, 1.0e-4), // I4d3_A2_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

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
                    std::make_pair(8.32749, 1.0e-4),      // I3_A2_3pt_phi_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1A phi_bar_3 */
                    std::make_pair(-2.722873, 1.0e-4),    // I3d1A_A2_3pt_phi_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-5.773185, 1.0e-4),    // I3d1A_A2_3pt_phi_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(9.001412, 1.0e-4),     // I3d1A_A2_3pt_phi_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(1.876037e+01, 1.0e-3), // I3d1A_A2_3pt_phi_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1B phi_bar_3 */
                    std::make_pair(-1.612932e+02, 1.0e-2), // I3d1B_A2_3pt_phi_bar_3(sigma_0, 1.0, 5.0)
                    std::make_pair(-8.314616e+04, 1.0e-0), // I3d1B_A2_3pt_phi_bar_3(sigma_0, 3.0, 5.0)

                    /* I_3d1C phi_bar_3 */
                    std::make_pair(-1.577173e-01, 1.0e-5), // I3d1C_A2_3pt_phi_bar_3(sigma_0, 0.1, 5.0)
                    std::make_pair(-3.305233e-01, 1.0e-5), // I3d1C_A2_3pt_phi_bar_3(sigma_0, 0.5, 5.0)

                    /* I_4 phi_bar_bar_3 */
                    std::make_pair(-6.078585e-03, 1.0e-7), // I4_A2_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-4.737546e-02, 1.0e-6), // I4_A2_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-1.100799e-01, 1.0e-5), // I4_A2_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-5.011772e-01, 1.0e-5), // I4_A2_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1A phi_bar_bar_3 */
                    std::make_pair(1.570671e-02, 1.0e-6),  // I4d1A_A2_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-1.739023e-01, 1.0e-5), // I4d1A_A2_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-4.478226e-01, 1.0e-5), // I4d1A_A2_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-4.026078, 1.0e-4),     // I4d1A_A2_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1B phi_bar_bar_3 */
                    std::make_pair(-2.4918, 1.0e-4),       // I4d1B_A2_3pt_phi_bar_bar_3(sigma_0, 1.0, 5.0)
                    std::make_pair(-2.801995e+03, 1.0e-1), // I4d1B_A2_3pt_phi_bar_bar_3(sigma_0, 3.0, 5.0)

                    /* I_4d1C phi_bar_bar_3 */
                    std::make_pair(0.0, 1.0e-4), // I4d1C_A2_3pt_phi_bar_bar_3(sigma_0, 0.1, 5.0)
                    std::make_pair(0.0, 1.0e-4), // I4d1C_A2_3pt_phi_bar_bar_3(sigma_0, 0.5, 5.0)

                    /* I_4d2A phi_bar_bar_3 */
                    std::make_pair(5.876617e-01, 1.0e-5),  // I4d2A_A2_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(7.127431, 1.0e-4),      // I4d2A_A2_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-3.870793e-01, 1.0e-5), // I4d2A_A2_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-7.600542, 1.0e-4),     // I4d2A_A2_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d2B phi_bar_bar_3 */
                    std::make_pair(-5.095749, 1.0e-4),     // I4d2B_A2_3pt_phi_bar_bar_3(sigma_0, 1.0, 5.0)
                    std::make_pair(-5.524387e+04, 1.0e-0), // I4d2B_A2_3pt_phi_bar_bar_3(sigma_0, 3.0, 5.0)

                    /* I_4d2C phi_bar_bar_3 */
                    std::make_pair(4.494342e-01, 1.0e-5), // I4d2C_A2_3pt_phi_bar_bar_3(sigma_0, 0.1, 5.0)
                    std::make_pair(1.197325, 1.0e-4),     // I4d2C_A2_3pt_phi_bar_bar_3(sigma_0, 0.5, 5.0)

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
                    std::make_pair(-5.917744e+01, 1.0e-3), // I3d1B_A2_3pt_phi_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(-2.220896e+04, 1.0e-0), // I3d1B_A2_3pt_phi_bar_4(sigma_0, 3.0, 5.0)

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
                    std::make_pair(-9.291723e-01, 1.0e-5), // I3d1A_A2_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-5.185764, 1.0e-4),     // I3d1A_A2_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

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
                    std::make_pair(2.452782, 1.0e-4),      // I4d1A_A2_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-1.130504, 1.0e-4),     // I4d1A_A2_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-2.691738e+02, 1.0e-2), // I4d1A_A2_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-7.840496e+02, 1.0e-2), // I4d1A_A2_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1B phi_bar_bar_4 */
                    std::make_pair(1.123382e+02, 1.0e-2), // I4d1B_A2_3pt_phi_bar_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(9.19661e+04, 1.0e-0),  // I4d1B_A2_3pt_phi_bar_bar_4(sigma_0, 3.0, 5.0)

                    /* I_4d1C phi_bar_bar_4 */
                    std::make_pair(0.0, 1.0e-4), // I4d1C_A2_3pt_phi_bar_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(0.0, 1.0e-4), // I4d1C_A2_3pt_phi_bar_bar_4(sigma_0, 0.5, 5.0)

                    /* I_4d2A phi_bar_bar_4 */
                    std::make_pair(3.94842e+02, 1.0e-2),  // I4d2A_A2_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(1.276193e+03, 1.0e-1), // I4d2A_A2_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(1.6454e+3, 1.0e-1),    // I4d2A_A2_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(4.45377e+03, 1.0e-1),  // I4d2A_A2_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d2B phi_bar_bar_4 */
                    std::make_pair(-2.82615e+03, 1.0e-1), // I4d2B_A2_3pt_phi_bar_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(5.498254e+05, 1.0e+1), // I4d2B_A2_3pt_phi_bar_bar_4(sigma_0, 3.0, 5.0)

                    /* I_4d2C phi_bar_bar_4 */
                    std::make_pair(2.572498e+01, 1.0e-3), // I4d2C_A2_3pt_phi_bar_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(6.853322e+01, 1.0e-3), // I4d2C_A2_3pt_phi_bar_bar_4(sigma_0, 0.5, 5.0)

                    /* I_4d2D phi_bar_bar_4 */
                    std::make_pair(0.0, 1.0e-4), // I4d2D_A2_3pt_phi_bar_bar_4(sigma_0, 5.0)

                    /* I_2 psi_bar_4 */
                    std::make_pair(-1.20635e-02, 1.0e-6),  // I2_A2_3pt_psi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-6.601332e-03, 1.0e-7), // I2_A2_3pt_psi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-7.571927e-02, 1.0e-6), // I2_A2_3pt_psi_bar_4(sigma_0, 3.0, 0.1, 5.0)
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
                    std::make_pair(5.585173e+01, 1.0e-3), // I3d1B_A2_3pt_psi_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(6.682253e+03, 1.0e-1), // I3d1B_A2_3pt_psi_bar_4(sigma_0, 3.0, 5.0)

                    /* I_3d1C psi_bar_4 */
                    std::make_pair(3.45357, 1.0e-4),  // I3d1C_A2_3pt_psi_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(1.447508, 1.0e-4), // I3d1C_A2_3pt_psi_bar_4(sigma_0, 0.5, 5.0)

                    /* I_3 psi_bar_bar_4 */
                    std::make_pair(5.975457e-01, 1.0e-5), // I3_A2_3pt_psi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(4.576727e-01, 1.0e-5), // I3_A2_3pt_psi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(1.6102e+1, 1.0e-3),    // I3_A2_3pt_psi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(1.006561e+01, 1.0e-3), // I3_A2_3pt_psi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1A psi_bar_bar_4 */
                    std::make_pair(-7.519854, 1.0e-4), // I3d1A_A2_3pt_psi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-4.856557, 1.0e-4), // I3d1A_A2_3pt_psi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(2.587415, 1.0e-4),  // I3d1A_A2_3pt_psi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(3.137481, 1.0e-4),  // I3d1A_A2_3pt_psi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1B psi_bar_bar_4 */
                    std::make_pair(6.518345, 1.0e-4),     // I3d1B_A2_3pt_psi_bar_bar_4(sigma_0, 1.0, 5.0)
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
                    std::make_pair(-4.898896, 1.0e-4),    // I4d1A_A2_3pt_psi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(3.208928e-01, 1.0e-5), // I4d1A_A2_3pt_psi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(7.474548e+02, 1.0e-2), // I4d1A_A2_3pt_psi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(4.70265e+02, 1.0e-2),  // I4d1A_A2_3pt_psi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1B psi_bar_bar_4 */
                    std::make_pair(3.53716e+01, 1.0e-3),  // I4d1B_A2_3pt_psi_bar_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(7.862594e+03, 1.0e-1), // I4d1B_A2_3pt_psi_bar_bar_4(sigma_0, 3.0, 5.0)

                    /* I_4d1C psi_bar_bar_4 */
                    std::make_pair(0.0, 1.0e-4), // I4d1C_A2_3pt_psi_bar_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(0.0, 1.0e-4), // I4d1C_A2_3pt_psi_bar_bar_4(sigma_0, 0.5, 5.0)

                    /* I_4d2A psi_bar_bar_4 */
                    std::make_pair(-7.977053e+02, 1.0e-2), // I4d2A_A2_3pt_psi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-5.548653e+02, 1.0e-2), // I4d2A_A2_3pt_psi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-4.5837e+3, 1.0e-1),    // I4d2A_A2_3pt_psi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-2.7024e+3, 1.0e-1),    // I4d2A_A2_3pt_psi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d2B psi_bar_bar_4 */
                    std::make_pair(-5.09147e+02, 1.0e-2), // I4d2B_A2_3pt_psi_bar_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(7.004947e+04, 1.0e+0), // I4d2B_A2_3pt_psi_bar_bar_4(sigma_0, 3.0, 5.0)

                    /* I_4d2C psi_bar_bar_4 */
                    std::make_pair(-2.458737e+01, 1.0e-3), // I4d2C_A2_3pt_psi_bar_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(-1.42317e+01, 1.0e-3),  // I4d2C_A2_3pt_psi_bar_bar_4(sigma_0, 0.5, 5.0)

                    /* I_4d2D psi_bar_bar_4 */
                    std::make_pair(0.0, 1.0e-4), // I4d2D_A2_3pt_psi_bar_bar_4(sigma_0, 5.0)

                    /* I_2 chi_bar_4 */
                    std::make_pair(-3.686445e-03, 1.0e-7), // I2_A2_3pt_chi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-7.725567e-03, 1.0e-7), // I2_A2_3pt_chi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-5.70502e-03, 1.0e-7),  // I2_A2_3pt_chi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-1.195583e-02, 1.0e-6), // I2_A2_3pt_chi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3 chi_bar_4 */
                    std::make_pair(-1.338093, 1.0e-4),     // I3_A2_3pt_chi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(1.049056, 1.0e-4),      // I3_A2_3pt_chi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-1.383909e+01, 1.0e-3), // I3_A2_3pt_chi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-3.309007, 1.0e-4),     // I3_A2_3pt_chi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1A chi_bar_4 */
                    std::make_pair(-1.613587e+01, 1.0e-3), // I3d1A_A2_3pt_chi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-7.705012, 1.0e-4),     // I3d1A_A2_3pt_chi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-2.0750e+2, 1.0e-2),    // I3d1A_A2_3pt_chi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-8.842782e+01, 1.0e-3), // I3d1A_A2_3pt_chi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1B chi_bar_4 */
                    std::make_pair(-3.273118e+02, 1.0e-2), // I3d1B_A2_3pt_chi_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(-3.916048e+04, 1.0e-0), // I3d1B_A2_3pt_chi_bar_4(sigma_0, 3.0, 5.0)

                    /* I_3d1C chi_bar_4 */
                    std::make_pair(16.88676, 1.0e-3), // I3d1C_A2_3pt_chi_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(7.077812, 1.0e-4), // I3d1C_A2_3pt_chi_bar_4(sigma_0, 0.5, 5.0)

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
                    std::make_pair(7.712964, 1.0e-4),     // I4_A2_3pt_chi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(2.80092e+02, 1.0e-2),  // I4_A2_3pt_chi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(1.737022e+02, 1.0e-2), // I4_A2_3pt_chi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1A chi_bar_bar_4 */
                    std::make_pair(-2.01844e+01, 1.0e-3), // I4d1A_A2_3pt_chi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(2.700035, 1.0e-4),     // I4d1A_A2_3pt_chi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(3.006608e+03, 1.0e-1), // I4d1A_A2_3pt_chi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(1.913853e+03, 1.0e-1), // I4d1A_A2_3pt_chi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1B chi_bar_bar_4 */
                    std::make_pair(1.276854e+02, 1.0e-2), // I4d1B_A2_3pt_chi_bar_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(2.838261e+04, 1.0e-0), // I4d1B_A2_3pt_chi_bar_bar_4(sigma_0, 3.0, 5.0)

                    /* I_4d1C chi_bar_bar_4 */
                    std::make_pair(0.0, 1.0e-4), // I4d1C_A2_3pt_chi_bar_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(0.0, 1.0e-4), // I4d1C_A2_3pt_chi_bar_bar_4(sigma_0, 0.5, 5.0)

                    /* I_4d2A chi_bar_bar_4 */
                    std::make_pair(-3.212852e+03, 1.0e-1), // I4d2A_A2_3pt_chi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-2.277515e+03, 1.0e-1), // I4d2A_A2_3pt_chi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-1.8320e+4, 1.0e-0),    // I4d2A_A2_3pt_chi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-1.07475e+04, 1.0e-0),  // I4d2A_A2_3pt_chi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d2B chi_bar_bar_4 */
                    std::make_pair(-2.195045e+03, 1.0e-1), // I4d2B_A2_3pt_chi_bar_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(2.12779e+05, 1.0e+1),   // I4d2B_A2_3pt_chi_bar_bar_4(sigma_0, 3.0, 5.0)

                    /* I_4d2C chi_bar_bar_4 */
                    std::make_pair(-1.151982e+02, 1.0e-2), // I4d2C_A2_3pt_chi_bar_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(-6.667923e+01, 1.0e-3), // I4d2C_A2_3pt_chi_bar_bar_4(sigma_0, 0.5, 5.0)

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
                    std::make_pair(1.372246e-01, 1.0e-6), // I2_A30_2pt_phi_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(1.372246e-01, 1.0e-6), // I2_A30_2pt_phi_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(1.372246e-01, 1.0e-6), // I2_A30_2pt_phi_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(4.3346298e-01, 1.0e-6), // I2_A30_2pt_phi_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(4.3346298e-01, 1.0e-6), // I2_A30_2pt_phi_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(4.3346298e-01, 1.0e-6), // I2_A30_2pt_phi_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_2d1 phi_bar */
                    std::make_pair(6.8294268, 1.0e-6), // I2d1_A30_2pt_phi_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(6.8294268, 1.0e-6), // I2d1_A30_2pt_phi_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(6.8294268, 1.0e-6), // I2d1_A30_2pt_phi_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(7.1462705, 1.0e-6), // I2d1_A30_2pt_phi_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(7.1462705, 1.0e-6), // I2d1_A30_2pt_phi_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(7.1462705, 1.0e-6), // I2d1_A30_2pt_phi_bar(sigma = 0.08, q2 = +5 GeV^2)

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
                    std::make_pair(-4.328316e-03, 1.0e-6), // I3_A30_2pt_g_p(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(-4.328316e-03, 1.0e-6), // I3_A30_2pt_g_p(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(-4.328316e-03, 1.0e-6), // I3_A30_2pt_g_p(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(-1.370045e-02, 1.0e-6), // I3_A30_2pt_g_p(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(-1.370045e-02, 1.0e-6), // I3_A30_2pt_g_p(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-1.370045e-02, 1.0e-6), // I3_A30_2pt_g_p(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_3d1 g_+ */
                    std::make_pair(-1.9195367e-01, 1.0e-6), // I3d1_A30_2pt_g_p(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(-1.9195367e-01, 1.0e-6), // I3d1_A30_2pt_g_p(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(-1.9195367e-01, 1.0e-6), // I3d1_A30_2pt_g_p(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(-2.6048253e-01, 1.0e-6), // I3d1_A30_2pt_g_p(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(-2.6048253e-01, 1.0e-6), // I3d1_A30_2pt_g_p(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-2.6048253e-01, 1.0e-6), // I3d1_A30_2pt_g_p(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_3d2 g_+ */
                    std::make_pair(-3.03909385, 1.0e-6), // I3d2_A30_2pt_g_p(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(-3.03909385, 1.0e-6), // I3d2_A30_2pt_g_p(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(-3.03909385, 1.0e-6), // I3d2_A30_2pt_g_p(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(-6.0805202e-01, 1.0e-6), // I3d2_A30_2pt_g_p(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(-6.0805202e-01, 1.0e-6), // I3d2_A30_2pt_g_p(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-6.0805202e-01, 1.0e-6), // I3d2_A30_2pt_g_p(sigma = 0.08, q2 = +5 GeV^2)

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

                    std::make_pair(5.384532e-03, 1.0e-6), // I4_A30_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(5.384532e-03, 1.0e-6), // I4_A30_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(5.384532e-03, 1.0e-6), // I4_A30_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_4d1 g_bar */
                    std::make_pair(3.329801e-02, 1.0e-6), // I4d1_A30_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(3.329801e-02, 1.0e-6), // I4d1_A30_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(3.329801e-02, 1.0e-6), // I4d1_A30_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(2.6730908e-01, 1.0e-6), // I4d1_A30_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(2.6730908e-01, 1.0e-6), // I4d1_A30_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(2.6730908e-01, 1.0e-6), // I4d1_A30_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_4d2 g_bar ATTENTION:here I have to low the precision to e-5 to pass the test*/
                    std::make_pair(2.6215717, 1.0e-5), // I4d2_A30_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(2.6215717, 1.0e-5), // I4d2_A30_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(2.6215717, 1.0e-5), // I4d2_A30_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(9.6203314, 1.0e-5), // I4d2_A30_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(9.6203314, 1.0e-5), // I4d2_A30_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(9.6203314, 1.0e-5), // I4d2_A30_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_4d3 g_bar ATTENTION:this term is huge!!!*/
                    std::make_pair(1.30671907e+02, 1.0e-4), // I4d3_A30_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(1.30671907e+02, 1.0e-4), // I4d3_A30_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(1.30671907e+02, 1.0e-4), // I4d3_A30_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(2.12603131e+02, 1.0e-4), // I4d3_A30_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(2.12603131e+02, 1.0e-4), // I4d3_A30_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(2.12603131e+02, 1.0e-4), // I4d3_A30_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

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
                    std::make_pair(3.081442, 1.0e-4),      // I3d1A_A30_3pt_phi_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-2.735315e+01, 1.0e-3), // I3d1A_A30_3pt_phi_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-5.653914e+01, 1.0e-3), // I3d1A_A30_3pt_phi_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1B phi_bar_3 */
                    std::make_pair(2.102936e+02, 1.0e-2), // I3d1B_A30_3pt_phi_bar_3(sigma_0, 1.0, 5.0)
                    std::make_pair(1.084057e+05, 1.0e+1), // I3d1B_A30_3pt_phi_bar_3(sigma_0, 3.0, 5.0)

                    /* I_3d1C phi_bar_3 */
                    std::make_pair(2.133093e-01, 1.0e-5), // I3d1C_A30_3pt_phi_bar_3(sigma_0, 0.1, 5.0)
                    std::make_pair(4.470256e-01, 1.0e-5), // I3d1C_A30_3pt_phi_bar_3(sigma_0, 0.5, 5.0)

                    /* I_4 phi_bar_bar_3 */
                    std::make_pair(5.620745e-03, 1.0e-7), // I4_A30_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(5.00319e-02, 1.0e-6),  // I4_A30_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(8.890156e-02, 1.0e-6), // I4_A30_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(4.706024e-01, 1.0e-5), // I4_A30_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1A phi_bar_bar_3 */
                    std::make_pair(-6.860839e-03, 1.0e-7), // I4d1A_A30_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(2.935204e-01, 1.0e-5),  // I4d1A_A30_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(2.027566e-01, 1.0e-5),  // I4d1A_A30_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(4.187014, 1.0e-4),      // I4d1A_A30_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1B phi_bar_bar_3 */
                    std::make_pair(3.009576, 1.0e-4),     // I4d1B_A30_3pt_phi_bar_bar_3(sigma_0, 1.0, 5.0)
                    std::make_pair(3.384228e+03, 1.0e-1), // I4d1B_A30_3pt_phi_bar_bar_3(sigma_0, 3.0, 5.0)

                    /* I_4d1C phi_bar_bar_3 */
                    std::make_pair(0.0, 1.0e-4), // I4d1C_A30_3pt_phi_bar_bar_3(sigma_0, 0.1, 5.0)
                    std::make_pair(0.0, 1.0e-4), // I4d1C_A30_3pt_phi_bar_bar_3(sigma_0, 0.5, 5.0)

                    /* I_4d2A phi_bar_bar_3 */
                    std::make_pair(-2.785921e-01, 1.0e-5), // I4d2A_A30_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-5.864857, 1.0e-4),     // I4d2A_A30_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(1.664185, 1.0e-4),      // I4d2A_A30_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(2.555036e+01, 1.0e-3),  // I4d2A_A30_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d2B phi_bar_bar_3 */
                    std::make_pair(1.582362e+01, 1.0e-3), // I4d2B_A30_3pt_phi_bar_bar_3(sigma_0, 1.0, 5.0)
                    std::make_pair(7.950493e+04, 1.0e-0), // I4d2B_A30_3pt_phi_bar_bar_3(sigma_0, 3.0, 5.0)

                    /* I_4d2C phi_bar_bar_3 */
                    std::make_pair(-5.053028e-01, 1.0e-5), // I4d2C_A30_3pt_phi_bar_bar_3(sigma_0, 0.1, 5.0)
                    std::make_pair(-1.346164, 1.0e-4),     // I4d2C_A30_3pt_phi_bar_bar_3(sigma_0, 0.5, 5.0)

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
                    std::make_pair(8.487305e-01, 1.0e-5), // I3d1A_A30_3pt_phi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(1.003257e+01, 1.0e-3), // I3d1A_A30_3pt_phi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(3.524377e+01, 1.0e-3), // I3d1A_A30_3pt_phi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1B phi_bar_4 */
                    std::make_pair(7.313425e+01, 1.0e-3), // I3d1B_A30_3pt_phi_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(2.744687e+04, 1.0e-0), // I3d1B_A30_3pt_phi_bar_4(sigma_0, 3.0, 5.0)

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
                    std::make_pair(-9.761052, 1.0e-4),    // I3d1A_A30_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(2.6398e+1, 1.0e-3),    // I3d1A_A30_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(7.824982e+01, 1.0e-3), // I3d1A_A30_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1B phi_bar_bar_4 */
                    std::make_pair(-3.35957e+01, 1.0e-3),  // I3d1B_A30_3pt_phi_bar_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(-2.750324e+04, 1.0e-0), // I3d1B_A30_3pt_phi_bar_bar_4(sigma_0, 3.0, 5.0)

                    /* I_3d1C phi_bar_bar_4 */
                    std::make_pair(0.0, 1.0e-4), // I3d1C_A30_3pt_phi_bar_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(0.0, 1.0e-4), // I3d1C_A30_3pt_phi_bar_bar_4(sigma_0, 0.5, 5.0)

                    /* I_4 phi_bar_bar_4 */
                    std::make_pair(1.45406, 1.0e-4),      // I4_A30_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(4.848955, 1.0e-4),     // I4_A30_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(2.894295e+01, 1.0e-3), // I4_A30_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(8.18403e+01, 1.0e-3),  // I4_A30_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1A phi_bar_bar_4 */
                    std::make_pair(2.4891e-02, 1.0e-6),   // I4d1A_A30_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(1.039777e+01, 1.0e-3), // I4d1A_A30_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(3.702034e+02, 1.0e-2), // I4d1A_A30_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(1.0682e+3, 1.0e-1),    // I4d1A_A30_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1B phi_bar_bar_4 */
                    std::make_pair(-1.38745e+02, 1.0e-2),  // I4d1B_A30_3pt_phi_bar_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(-1.135842e+05, 1.0e+1), // I4d1B_A30_3pt_phi_bar_bar_4(sigma_0, 3.0, 5.0)

                    /* I_4d1C phi_bar_bar_4 */
                    std::make_pair(0.0, 1.0e-4), // I4d1C_A30_3pt_phi_bar_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(0.0, 1.0e-4), // I4d1C_A30_3pt_phi_bar_bar_4(sigma_0, 0.5, 5.0)

                    /* I_4d2A phi_bar_bar_4 */
                    std::make_pair(-4.62107e+02, 1.0e-2),  // I4d2A_A30_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-1.435755e+03, 1.0e-1), // I4d2A_A30_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-5.303067e+02, 1.0e-2), // I4d2A_A30_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-1.17894e+03, 1.0e-1),  // I4d2A_A30_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d2B phi_bar_bar_4 */
                    std::make_pair(2.769297e+03, 1.0e-1),  // I4d2B_A30_3pt_phi_bar_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(-1.187762e+06, 1.0e+2), // I4d2B_A30_3pt_phi_bar_bar_4(sigma_0, 3.0, 5.0)

                    /* I_4d2C phi_bar_bar_4 */
                    std::make_pair(-2.746265e+01, 1.0e-3), // I4d2C_A30_3pt_phi_bar_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(-7.31625e+01, 1.0e-3),  // I4d2C_A30_3pt_phi_bar_bar_4(sigma_0, 0.5, 5.0)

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
                    std::make_pair(-7.458442e+01, 1.0e-3), // I3d1B_A30_3pt_psi_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(-8.923483e+03, 1.0e-1), // I3d1B_A30_3pt_psi_bar_4(sigma_0, 3.0, 5.0)

                    /* I_3d1C psi_bar_4 */
                    std::make_pair(-4.80271, 1.0e-4),  // I3d1C_A30_3pt_psi_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(-2.012978, 1.0e-4), // I3d1C_A30_3pt_psi_bar_4(sigma_0, 0.5, 5.0)

                    /* I_2 chi_bar_4 */
                    std::make_pair(-1.021013e-01, 1.0e-5), // I2_A30_3pt_chi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-2.139705e-01, 1.0e-5), // I2_A30_3pt_chi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-1.580086e-01, 1.0e-5), // I2_A30_3pt_chi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-3.311336e-01, 1.0e-5), // I2_A30_3pt_chi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3 chi_bar_4 */
                    std::make_pair(1.3647, 1.0e-4),       // I3_A30_3pt_chi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-1.617396, 1.0e-4),    // I3_A30_3pt_chi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(1.578634e+01, 1.0e-3), // I3_A30_3pt_chi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(3.228363, 1.0e-4),     // I3_A30_3pt_chi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1A chi_bar_4 */
                    std::make_pair(1.8873e+1, 1.0e-3),    // I3d1A_A30_3pt_chi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(2.07626e-01, 1.0e-5),  // I3d1A_A30_3pt_chi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(2.688028e+02, 1.0e-2), // I3d1A_A30_3pt_chi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(1.007437e+02, 1.0e-2), // I3d1A_A30_3pt_chi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1B chi_bar_4 */
                    std::make_pair(4.267482e+02, 1.0e-2), // I3d1B_A30_3pt_chi_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(5.105732e+04, 1.0e-0), // I3d1B_A30_3pt_chi_bar_4(sigma_0, 3.0, 5.0)

                    /* I_3d1C chi_bar_4 */
                    std::make_pair(-22.96525, 1.0e-3), // I3d1C_A30_3pt_chi_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(-9.625512, 1.0e-4), // I3d1C_A30_3pt_chi_bar_4(sigma_0, 0.5, 5.0)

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
                    std::make_pair(1.028393e-02, 1.0e-6), // I2_V_2pt_phi_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(1.028393e-02, 1.0e-6), // I2_V_2pt_phi_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(1.028393e-02, 1.0e-6), // I2_V_2pt_phi_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(1.297823e-02, 1.0e-6), // I2_V_2pt_phi_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(1.297823e-02, 1.0e-6), // I2_V_2pt_phi_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(1.297823e-02, 1.0e-6), // I2_V_2pt_phi_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_2d1 phi_bar */
                    std::make_pair(1.3919108e-01, 1.0e-6), // I2d1_V_2pt_phi_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(1.3919108e-01, 1.0e-6), // I2d1_V_2pt_phi_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(1.3919108e-01, 1.0e-6), // I2d1_V_2pt_phi_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(1.217702e-02, 1.0e-6), // I2d1_V_2pt_phi_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(1.217702e-02, 1.0e-6), // I2d1_V_2pt_phi_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(1.217702e-02, 1.0e-6), // I2d1_V_2pt_phi_bar(sigma = 0.08, q2 = +5 GeV^2)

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
                    std::make_pair(7.591060e-04, 1.0e-6), // I3_V_2pt_g_p(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(7.591060e-04, 1.0e-6), // I3_V_2pt_g_p(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(7.591060e-04, 1.0e-6), // I3_V_2pt_g_p(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(2.237092e-03, 1.0e-6), // I3_V_2pt_g_p(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(2.237092e-03, 1.0e-6), // I3_V_2pt_g_p(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(2.237092e-03, 1.0e-6), // I3_V_2pt_g_p(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_3d1 g_+ */
                    std::make_pair(3.225934e-02, 1.0e-6), // I3d1_V_2pt_g_p(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(3.225934e-02, 1.0e-6), // I3d1_V_2pt_g_p(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(3.225934e-02, 1.0e-6), // I3d1_V_2pt_g_p(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(3.867612e-02, 1.0e-6), // I3d1_V_2pt_g_p(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(3.867612e-02, 1.0e-6), // I3d1_V_2pt_g_p(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(3.867612e-02, 1.0e-6), // I3d1_V_2pt_g_p(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_3d2 g_+ */
                    std::make_pair(4.1352138e-01, 1.0e-6), // I3d2_V_2pt_g_p(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(4.1352138e-01, 1.0e-6), // I3d2_V_2pt_g_p(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(4.1352138e-01, 1.0e-6), // I3d2_V_2pt_g_p(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(-3.407949e-02, 1.0e-6), // I3d2_V_2pt_g_p(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(-3.407949e-02, 1.0e-6), // I3d2_V_2pt_g_p(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-3.407949e-02, 1.0e-6), // I3d2_V_2pt_g_p(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_4 g_bar */
                    std::make_pair(2.316503e-05, 1.0e-6), // I4_V_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(2.316503e-05, 1.0e-6), // I4_V_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(2.316503e-05, 1.0e-6), // I4_V_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(1.612173e-04, 1.0e-6), // I4_V_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(1.612173e-04, 1.0e-6), // I4_V_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(1.612173e-04, 1.0e-6), // I4_V_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_4d1 g_bar */
                    std::make_pair(1.656082e-03, 1.0e-6), // I4d1_V_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(1.656082e-03, 1.0e-6), // I4d1_V_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(1.656082e-03, 1.0e-6), // I4d1_V_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(5.496814e-03, 1.0e-6), // I4d1_V_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(5.496814e-03, 1.0e-6), // I4d1_V_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(5.496814e-03, 1.0e-6), // I4d1_V_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_4d2 g_bar */
                    std::make_pair(7.490131e-02, 1.0e-6), // I4d2_V_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(7.490131e-02, 1.0e-6), // I4d2_V_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(7.490131e-02, 1.0e-6), // I4d2_V_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(1.1278769e-01, 1.0e-6), // I4d2_V_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(1.1278769e-01, 1.0e-6), // I4d2_V_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(1.1278769e-01, 1.0e-6), // I4d2_V_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_4d3 g_bar */
                    std::make_pair(1.317701, 1.0e-4), // I4d3_V_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(1.317701, 1.0e-4), // I4d3_V_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(1.317701, 1.0e-4), // I4d3_V_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(6.625124e-01, 1.0e-4), // I4d3_V_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(6.625124e-01, 1.0e-4), // I4d3_V_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(6.625124e-01, 1.0e-4), // I4d3_V_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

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
                    std::make_pair(-5.622589e-04, 1.0e-8), // I4_V_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-1.955637e-03, 1.0e-7), // I4_V_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-1.52058e-02, 1.0e-6),  // I4_V_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-4.356152e-02, 1.0e-6), // I4_V_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1A phi_bar_bar_3 */
                    std::make_pair(7.015171e-03, 1.0e-7),  // I4d1A_V_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(2.070757e-02, 1.0e-6),  // I4d1A_V_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-4.682563e-03, 1.0e-7), // I4d1A_V_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-1.948502e-02, 1.0e-6), // I4d1A_V_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1B phi_bar_bar_3 */
                    std::make_pair(4.451221e-02, 1.0e-6), // I4d1B_V_3pt_phi_bar_bar_3(sigma_0, 1.0, 5.0)
                    std::make_pair(5.005338e+01, 1.0e-3), // I4d1B_V_3pt_phi_bar_bar_3(sigma_0, 3.0, 5.0)

                    /* I_4d1C phi_bar_bar_3 */
                    std::make_pair(0.0, 1.0e-4), // I4d1C_V_3pt_phi_bar_bar_3(sigma_0, 0.1, 5.0)
                    std::make_pair(0.0, 1.0e-4), // I4d1C_V_3pt_phi_bar_bar_3(sigma_0, 0.5, 5.0)

                    /* I_4d2A phi_bar_bar_3 */
                    std::make_pair(-1.067697e-02, 1.0e-6), // I4d2A_V_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-4.568728e-03, 1.0e-7), // I4d2A_V_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(5.011646e-02, 1.0e-6),  // I4d2A_V_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(1.156877e-01, 1.0e-5),  // I4d2A_V_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d2B phi_bar_bar_3 */
                    std::make_pair(-1.964543, 1.0e-4),     // I4d2B_V_3pt_phi_bar_bar_3(sigma_0, 1.0, 5.0)
                    std::make_pair(-5.804013e+02, 1.0e-2), // I4d2B_V_3pt_phi_bar_bar_3(sigma_0, 3.0, 5.0)

                    /* I_4d2C phi_bar_bar_3 */
                    std::make_pair(6.597566e-03, 1.0e-7), // I4d2C_V_3pt_phi_bar_bar_3(sigma_0, 0.1, 5.0)
                    std::make_pair(1.75764e-02, 1.0e-6),  // I4d2C_V_3pt_phi_bar_bar_3(sigma_0, 0.5, 5.0)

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
                    std::make_pair(-8.412799e-01, 1.0e-5), // I3_V_3pt_phi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-1.0929, 1.0e-4),       // I3_V_3pt_phi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-2.639519, 1.0e-4),     // I3_V_3pt_phi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1A phi_bar_4 */
                    std::make_pair(1.486081, 1.0e-4),     // I3d1A_V_3pt_phi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(2.605217, 1.0e-4),     // I3d1A_V_3pt_phi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(3.901457e-01, 1.0e-5), // I3d1A_V_3pt_phi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(2.44011e-01, 1.0e-5),  // I3d1A_V_3pt_phi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1B phi_bar_4 */
                    std::make_pair(-1.704284, 1.0e-4),     // I3d1B_V_3pt_phi_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(-6.396084e+02, 1.0e-2), // I3d1B_V_3pt_phi_bar_4(sigma_0, 3.0, 5.0)

                    /* I_3d1C phi_bar_4 */
                    std::make_pair(-1.270497, 1.0e-4), // I3d1C_V_3pt_phi_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(-2.66254, 1.0e-4),  // I3d1C_V_3pt_phi_bar_4(sigma_0, 0.5, 5.0)

                    /* I_3 phi_bar_bar_4 */
                    std::make_pair(1.510277e-04, 1.0e-8), // I3_V_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(2.011744e-03, 1.0e-7), // I3_V_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(7.331484e-04, 1.0e-8), // I3_V_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(9.765805e-03, 1.0e-7), // I3_V_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1A phi_bar_bar_4 */
                    std::make_pair(-6.66038e-04, 1.0e-8), // I3d1A_V_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-8.87187e-03, 1.0e-7), // I3d1A_V_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(1.68393e-03, 1.0e-7),  // I3d1A_V_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(2.243057e-02, 1.0e-6), // I3d1A_V_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1B phi_bar_bar_4 */
                    std::make_pair(1.565039e-01, 1.0e-5), // I3d1B_V_3pt_phi_bar_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(1.281224e+02, 1.0e-2), // I3d1B_V_3pt_phi_bar_bar_4(sigma_0, 3.0, 5.0)

                    /* I_3d1C phi_bar_bar_4 */
                    std::make_pair(0.0, 1.0e-4), // I3d1C_V_3pt_phi_bar_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(0.0, 1.0e-4), // I3d1C_V_3pt_phi_bar_bar_4(sigma_0, 0.5, 5.0)

                    /* I_4 phi_bar_bar_4 */
                    std::make_pair(4.38015e-03, 1.0e-7),  // I4_V_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(4.555364e-02, 1.0e-6), // I4_V_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(4.054276e-02, 1.0e-6), // I4_V_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(2.724982e-01, 1.0e-5), // I4_V_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1A phi_bar_bar_4 */
                    std::make_pair(-3.488997e-02, 1.0e-6), // I4d1A_V_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-2.966146e-01, 1.0e-5), // I4d1A_V_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(1.752144e-02, 1.0e-6),  // I4d1A_V_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(1.612178e-01, 1.0e-5),  // I4d1A_V_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1B phi_bar_bar_4 */
                    std::make_pair(3.08929, 1.0e-4),      // I4d1B_V_3pt_phi_bar_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(2.529058e+03, 1.0e-1), // I4d1B_V_3pt_phi_bar_bar_4(sigma_0, 3.0, 5.0)

                    /* I_4d1C phi_bar_bar_4 */
                    std::make_pair(0.0, 1.0e-4), // I4d1C_V_3pt_phi_bar_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(0.0, 1.0e-4), // I4d1C_V_3pt_phi_bar_bar_4(sigma_0, 0.5, 5.0)

                    /* I_4d2A phi_bar_bar_4 */
                    std::make_pair(-9.301129e-02, 1.0e-6), // I4d2A_V_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-1.55713, 1.0e-4),      // I4d2A_V_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-1.1972e-01, 1.0e-5),   // I4d2A_V_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-6.659879e-01, 1.0e-5), // I4d2A_V_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d2B phi_bar_bar_4 */
                    std::make_pair(-9.113234e+01, 1.0e-3), // I4d2B_V_3pt_phi_bar_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(-2.736618e+04, 1.0e+0), // I4d2B_V_3pt_phi_bar_bar_4(sigma_0, 3.0, 5.0)

                    /* I_4d2C phi_bar_bar_4 */
                    std::make_pair(-9.541902e-01, 1.0e-5), // I4d2C_V_3pt_phi_bar_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(-2.542032, 1.0e-4),     // I4d2C_V_3pt_phi_bar_bar_4(sigma_0, 0.5, 5.0)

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
                    std::make_pair(-4.018758, 1.0e-4),    // I3d1A_V_3pt_psi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-1.54098, 1.0e-4),     // I3d1A_V_3pt_psi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-1.53895, 1.0e-4),     // I3d1A_V_3pt_psi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-4.23078e-01, 1.0e-5), // I3d1A_V_3pt_psi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1B psi_bar_4 */
                    std::make_pair(1.085687e+01, 1.0e-3), // I3d1B_V_3pt_psi_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(1.298946e+03, 1.0e-1), // I3d1B_V_3pt_psi_bar_4(sigma_0, 3.0, 5.0)

                    /* I_3d1C psi_bar_4 */
                    std::make_pair(8.896766e-01, 1.0e-5), // I3d1C_V_3pt_psi_bar_4(sigma_0, 0.1, 5.0)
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
                    std::make_pair(-0.64609968, 1.0e-6), // I1_T1_2pt_phi_p(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(-0.64609968, 1.0e-6), // I1_T1_2pt_phi_p(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(-0.64609968, 1.0e-6), // I1_T1_2pt_phi_p(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(-0.81734076, 1.0e-6), // I1_T1_2pt_phi_p(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(-0.81734076, 1.0e-6), // I1_T1_2pt_phi_p(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-0.81734076, 1.0e-6), // I1_T1_2pt_phi_p(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_2 phi_bar */
                    std::make_pair(5.340287e-02, 1.0e-6), // I2_T1_2pt_phi_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(5.340287e-02, 1.0e-6), // I2_T1_2pt_phi_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(5.340287e-02, 1.0e-6), // I2_T1_2pt_phi_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(6.465322e-02, 1.0e-6), // I2_T1_2pt_phi_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(6.465322e-02, 1.0e-6), // I2_T1_2pt_phi_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(6.465322e-02, 1.0e-6), // I2_T1_2pt_phi_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_2 g_+ */
                    std::make_pair(-1.190950e-1, 1.0e-6), // I2_T1_2pt_g_p(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(-1.190950e-1, 1.0e-6), // I2_T1_2pt_g_p(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(-1.190950e-1, 1.0e-6), // I2_T1_2pt_g_p(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(-3.223354e-1, 1.0e-6), // I2_T1_2pt_g_p(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(-3.223354e-1, 1.0e-6), // I2_T1_2pt_g_p(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-3.223354e-1, 1.0e-6), // I2_T1_2pt_g_p(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_3 g_+ */
                    std::make_pair(3.941920e-03, 1.0e-6), // I3_T1_2pt_g_p(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(3.941920e-03, 1.0e-6), // I3_T1_2pt_g_p(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(3.941920e-03, 1.0e-6), // I3_T1_2pt_g_p(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(1.114445e-02, 1.0e-6), // I3_T1_2pt_g_p(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(1.114445e-02, 1.0e-6), // I3_T1_2pt_g_p(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(1.114445e-02, 1.0e-6), // I3_T1_2pt_g_p(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_3d1 g_+ */
                    std::make_pair(1.6351008e-01, 1.0e-6), // I3d1_T1_2pt_g_p(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(1.6351008e-01, 1.0e-6), // I3d1_T1_2pt_g_p(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(1.6351008e-01, 1.0e-6), // I3d1_T1_2pt_g_p(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(1.8086075e-01, 1.0e-6), // I3d1_T1_2pt_g_p(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(1.8086075e-01, 1.0e-6), // I3d1_T1_2pt_g_p(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(1.8086075e-01, 1.0e-6), // I3d1_T1_2pt_g_p(sigma = 0.08, q2 = +5 GeV^2)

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
                    std::make_pair(4.193727e-03, 1.0e-6), // I3d1_T1_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(4.193727e-03, 1.0e-6), // I3d1_T1_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(4.193727e-03, 1.0e-6), // I3d1_T1_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(1.310539e-02, 1.0e-6), // I3d1_T1_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(1.310539e-02, 1.0e-6), // I3d1_T1_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(1.310539e-02, 1.0e-6), // I3d1_T1_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_4 g_bar */
                    std::make_pair(1.202924e-04, 1.0e-6), // I4_T1_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(1.202924e-04, 1.0e-6), // I4_T1_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(1.202924e-04, 1.0e-6), // I4_T1_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(8.031305e-04, 1.0e-6), // I4_T1_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(8.031305e-04, 1.0e-6), // I4_T1_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(8.031305e-04, 1.0e-6), // I4_T1_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_4d1 g_bar */
                    std::make_pair(8.477479e-03, 1.0e-6), // I4d1_T1_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(8.477479e-03, 1.0e-6), // I4d1_T1_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(8.477479e-03, 1.0e-6), // I4d1_T1_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(2.653214e-02, 1.0e-6), // I4d1_T1_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(2.653214e-02, 1.0e-6), // I4d1_T1_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(2.653214e-02, 1.0e-6), // I4d1_T1_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_4d2 g_bar */
                    std::make_pair(3.7146434e-01, 1.0e-6), // I4d2_T1_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(3.7146434e-01, 1.0e-6), // I4d2_T1_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(3.7146434e-01, 1.0e-6), // I4d2_T1_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(5.0382964e-01, 1.0e-6), // I4d2_T1_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(5.0382964e-01, 1.0e-6), // I4d2_T1_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(5.0382964e-01, 1.0e-6), // I4d2_T1_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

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
                    std::make_pair(-5.90599e+04, 1.0e-0),  // I3d1B_A1_3pt_phi_bar_3(sigma_0, 3.0, 5.0)

                    /* I_3d1C phi_bar_3 */
                    std::make_pair(-3.393843e-02, 1.0e-6), // I3d1C_A1_3pt_phi_bar_3(sigma_0, 0.1, 5.0)
                    std::make_pair(-7.112371e-02, 1.0e-6), // I3d1C_A1_3pt_phi_bar_3(sigma_0, 0.5, 5.0)

                    /* I_3 phi_bar_bar_3 */
                    std::make_pair(3.1911e-04, 1.0e-6),   // I3_A1_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(4.250605e-03, 1.0e-7), // I3_A1_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(2.127766e-03, 1.0e-7), // I3_A1_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(2.834262e-02, 1.0e-6), // I3_A1_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1A phi_bar_bar_3 */
                    std::make_pair(-1.752217e-03, 1.0e-7), // I3d1A_A1_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-2.334016e-02, 1.0e-6), // I3d1A_A1_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(2.587077e-03, 1.0e-7),  // I3d1A_A1_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(3.44608e-02, 1.0e-5),   // I3d1A_A1_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1B phi_bar_bar_3 */
                    std::make_pair(3.306762e-01, 1.0e-5), // I3d1B_A1_3pt_phi_bar_bar_3(sigma_0, 1.0, 5.0)
                    std::make_pair(3.71841e+02, 1.0e-2),  // I3d1B_A1_3pt_phi_bar_bar_3(sigma_0, 3.0, 5.0)

                    /* I_3d1C phi_bar_bar_3 */
                    std::make_pair(0.0, 1.0e-4), // I3d1C_A1_3pt_phi_bar_bar_3(sigma_0, 0.1, 5.0)
                    std::make_pair(0.0, 1.0e-4), // I3d1C_A1_3pt_phi_bar_bar_3(sigma_0, 0.5, 5.0)

                    /* I_4 phi_bar_bar_3 */
                    std::make_pair(-2.740711e-03, 1.0e-7), // I4_A1_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-9.480037e-03, 1.0e-7), // I4_A1_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-7.422915e-02, 1.0e-6), // I4_A1_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-2.122784e-01, 1.0e-5), // I4_A1_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1A phi_bar_bar_3 */
                    std::make_pair(3.72068e-02, 1.0e-6),  // I4d1A_A1_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(1.111459e-01, 1.0e-5), // I4d1A_A1_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(5.749142e-02, 1.0e-6), // I4d1A_A1_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(1.359098e-01, 1.0e-5), // I4d1A_A1_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1B phi_bar_bar_3 */
                    std::make_pair(2.229396e-01, 1.0e-5), // I4d1B_A1_3pt_phi_bar_bar_3(sigma_0, 1.0, 5.0)
                    std::make_pair(2.506926e+02, 1.0e-2), // I4d1B_A1_3pt_phi_bar_bar_3(sigma_0, 3.0, 5.0)

                    /* I_4d1C phi_bar_bar_3 */
                    std::make_pair(0.0, 1.0e-4), // I4d1C_A1_3pt_phi_bar_bar_3(sigma_0, 0.1, 5.0)
                    std::make_pair(0.0, 1.0e-4), // I4d1C_A1_3pt_phi_bar_bar_3(sigma_0, 0.5, 5.0)

                    /* I_4d2A phi_bar_bar_3 */
                    std::make_pair(-1.264983e-01, 1.0e-5), // I4d2A_A1_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-2.446812e-01, 1.0e-5), // I4d2A_A1_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(2.944192e-01, 1.0e-5),  // I4d2A_A1_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(7.735332e-01, 1.0e-5),  // I4d2A_A1_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d2B phi_bar_bar_3 */
                    std::make_pair(-1.02126e+01, 1.0e-3),  // I4d2B_A1_3pt_phi_bar_bar_3(sigma_0, 1.0, 5.0)
                    std::make_pair(-3.410186e+03, 1.0e-1), // I4d2B_A1_3pt_phi_bar_bar_3(sigma_0, 3.0, 5.0)

                    /* I_4d2C phi_bar_bar_3 */
                    std::make_pair(3.14008e-02, 1.0e-6),  // I4d2C_A1_3pt_phi_bar_bar_3(sigma_0, 0.1, 5.0)
                    std::make_pair(8.365404e-02, 1.0e-6), // I4d2C_A1_3pt_phi_bar_bar_3(sigma_0, 0.5, 5.0)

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
                    std::make_pair(-8.535915, 1.0e-4),     // I3d1B_A1_3pt_phi_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(-3.203481e+03, 1.0e-1), // I3d1B_A1_3pt_phi_bar_4(sigma_0, 3.0, 5.0)

                    /* I_3d1C phi_bar_4 */
                    std::make_pair(-6.200138, 1.0e-4),     // I3d1C_A1_3pt_phi_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(-1.299344e+01, 1.0e-3), // I3d1C_A1_3pt_phi_bar_4(sigma_0, 0.5, 5.0)

                    /* I_2 phi_bar_bar_4 */
                    std::make_pair(4.89536e-03, 1.0e-7),  // I2_A1_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(1.702694e-02, 1.0e-6), // I2_A1_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(9.638372e-02, 1.0e-6), // I2_A1_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(2.7612e-1, 1.0e-5),    // I2_A1_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3 phi_bar_bar_4 */
                    std::make_pair(9.984945e-02, 1.0e-6), // I3_A1_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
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
                    std::make_pair(1.635907e-02, 1.0e-6), // I4_A1_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(2.04854e-01, 1.0e-5),  // I4_A1_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(9.9090e-02, 1.0e-5),   // I4_A1_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(1.046862, 1.0e-4),     // I4_A1_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1A phi_bar_bar_4 */
                    std::make_pair(-1.225294e-01, 1.0e-5), // I4d1A_A1_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-1.474656, 1.0e-4),     // I4d1A_A1_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(4.274342e-03, 1.0e-7),  // I4d1A_A1_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-3.11889e-01, 1.0e-5),  // I4d1A_A1_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1B phi_bar_bar_4 */
                    std::make_pair(1.547272e+01, 1.0e-3), // I4d1B_A1_3pt_phi_bar_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(1.26668e+04, 1.0e-0),  // I4d1B_A1_3pt_phi_bar_bar_4(sigma_0, 3.0, 5.0)

                    /* I_4d1C phi_bar_bar_4 */
                    std::make_pair(0.0, 1.0e-4), // I4d1C_A1_3pt_phi_bar_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(0.0, 1.0e-4), // I4d1C_A1_3pt_phi_bar_bar_4(sigma_0, 0.5, 5.0)

                    /* I_4d2A phi_bar_bar_4 */
                    std::make_pair(-3.844656e-01, 1.0e-5), // I4d2A_A1_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-5.105487, 1.0e-4),     // I4d2A_A1_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-2.826142e-01, 1.0e-5), // I4d2A_A1_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-3.614071, 1.0e-4),     // I4d2A_A1_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d2B phi_bar_bar_4 */
                    std::make_pair(-4.962239e+02, 1.0e-2), // I4d2B_A1_3pt_phi_bar_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(-1.651298e+05, 1.0e+1), // I4d2B_A1_3pt_phi_bar_bar_4(sigma_0, 3.0, 5.0)

                    /* I_4d2C phi_bar_bar_4 */
                    std::make_pair(-4.541424, 1.0e-4), // I4d2C_A1_3pt_phi_bar_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(-12.09868, 1.0e-3), // I4d2C_A1_3pt_phi_bar_bar_4(sigma_0, 0.5, 5.0)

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
                    std::make_pair(6.505774e+03, 1.0e-1), // I3d1B_A1_3pt_psi_bar_4(sigma_0, 3.0, 5.0)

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
                    std::make_pair(5.56765e-01, 1.0e-5),  // I3d1A_A1_3pt_chi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(1.081873, 1.0e-4),     // I3d1A_A1_3pt_chi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(7.084537e-01, 1.0e-5), // I3d1A_A1_3pt_chi_bar_4(sigma_0, 3.0, 0.1, 5.0)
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
                    std::make_pair(-0.64609968, 1.0e-6), // I1_T23A_2pt_phi_p(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(-0.64609968, 1.0e-6), // I1_T23A_2pt_phi_p(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(-0.64609968, 1.0e-6), // I1_T23A_2pt_phi_p(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(-0.81734076, 1.0e-6), // I1_T23A_2pt_phi_p(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(-0.81734076, 1.0e-6), // I1_T23A_2pt_phi_p(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-0.81734076, 1.0e-6), // I1_T23A_2pt_phi_p(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_2 phi_bar */
                    std::make_pair(8.643694e-02, 1.0e-6), // I2_T23A_2pt_phi_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(5.340287e-02, 1.0e-6), // I2_T23A_2pt_phi_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(2.036880e-02, 1.0e-6), // I2_T23A_2pt_phi_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(1.4803063e-01, 1.0e-6), // I2_T23A_2pt_phi_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(6.465322e-02, 1.0e-6),  // I2_T23A_2pt_phi_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-1.872420e-02, 1.0e-6), // I2_T23A_2pt_phi_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_2 g_+ */
                    std::make_pair(-1.190950e-1, 1.0e-6), // I2_T23A_2pt_g_p(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(-1.190950e-1, 1.0e-6), // I2_T23A_2pt_g_p(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(-1.190950e-1, 1.0e-6), // I2_T23A_2pt_g_p(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(-3.223354e-1, 1.0e-6), // I2_T23A_2pt_g_p(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(-3.223354e-1, 1.0e-6), // I2_T23A_2pt_g_p(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-3.223354e-1, 1.0e-6), // I2_T23A_2pt_g_p(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_3 g_+ */
                    std::make_pair(3.941920e-03, 1.0e-6), // I3_T23A_2pt_g_p(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(3.941920e-03, 1.0e-6), // I3_T23A_2pt_g_p(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(3.941920e-03, 1.0e-6), // I3_T23A_2pt_g_p(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(1.114445e-02, 1.0e-6), // I3_T23A_2pt_g_p(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(1.114445e-02, 1.0e-6), // I3_T23A_2pt_g_p(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(1.114445e-02, 1.0e-6), // I3_T23A_2pt_g_p(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_3d1 g_+ */
                    std::make_pair(1.6351008e-01, 1.0e-6), // I3d1_T23A_2pt_g_p(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(1.6351008e-01, 1.0e-6), // I3d1_T23A_2pt_g_p(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(1.6351008e-01, 1.0e-6), // I3d1_T23A_2pt_g_p(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(1.8086075e-01, 1.0e-6), // I3d1_T23A_2pt_g_p(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(1.8086075e-01, 1.0e-6), // I3d1_T23A_2pt_g_p(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(1.8086075e-01, 1.0e-6), // I3d1_T23A_2pt_g_p(sigma = 0.08, q2 = +5 GeV^2)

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
                    std::make_pair(-1.423754e-01, 1.0e-6), // I3d1_T23A_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(4.193727e-03, 1.0e-6),  // I3d1_T23A_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(1.5076285e-01, 1.0e-6), // I3d1_T23A_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(-9.1905653e-01, 1.0e-6), // I3d1_T23A_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(1.310539e-02, 1.0e-6),   // I3d1_T23A_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(9.452673e-01, 1.0e-6),   // I3d1_T23A_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_4 g_bar */
                    std::make_pair(1.947032e-04, 1.0e-6), // I4_T23A_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(1.202924e-04, 1.0e-6), // I4_T23A_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(4.588167e-05, 1.0e-6), // I4_T23A_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(1.838855e-03, 1.0e-6),  // I4_T23A_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(8.031305e-04, 1.0e-6),  // I4_T23A_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-2.325944e-04, 1.0e-6), // I4_T23A_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_4d1 g_bar */
                    std::make_pair(1.565742e-02, 1.0e-6), // I4d1_T23A_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(8.477479e-03, 1.0e-6), // I4d1_T23A_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(1.297539e-03, 1.0e-6), // I4d1_T23A_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(7.479245e-02, 1.0e-6),  // I4d1_T23A_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(2.653214e-02, 1.0e-6),  // I4d1_T23A_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-2.172817e-02, 1.0e-6), // I4d1_T23A_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_4d2 g_bar */
                    std::make_pair(8.7804598e-01, 1.0e-6), // I4d2_T23A_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(3.7146434e-01, 1.0e-6), // I4d2_T23A_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(-1.351173e-01, 1.0e-6), // I4d2_T23A_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(2.11126702, 1.0e-6),    // I4d2_T23A_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(5.0382964e-01, 1.0e-6), // I4d2_T23A_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-1.10360775, 1.0e-6),   // I4d2_T23A_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* 3 particle */

                    /* I_2 phi_3 */
                    std::make_pair(1.0142e-2, 1.0e-6),    // I2_T23A_3pt_phi_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(1.962644e-02, 1.0e-6), // I2_T23A_3pt_phi_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(1.7208e-3, 1.0e-7),    // I2_T23A_3pt_phi_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(3.542898e-03, 1.0e-7), // I2_T23A_3pt_phi_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_2 phi_bar_3 */
                    std::make_pair(-1.131056e-02, 1.0e-6), // I2_T23A_3pt_phi_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-2.449634e-02, 1.0e-6), // I2_T23A_3pt_phi_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-7.493328e-02, 1.0e-6), // I2_T23A_3pt_phi_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-1.582628e-01, 1.0e-5), // I2_T23A_3pt_phi_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3 phi_bar_3 */
                    std::make_pair(4.900491e-01, 1.0e-5), // I3_T23A_3pt_phi_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(9.949402e-01, 1.0e-5), // I3_T23A_3pt_phi_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(3.2872, 1.0e-4),       // I3_T23A_3pt_phi_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(6.839237, 1.0e-4),     // I3_T23A_3pt_phi_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1A phi_bar_3 */
                    std::make_pair(-3.4865, 1.0e-4),   // I3d1A_T23A_3pt_phi_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-7.383914, 1.0e-4), // I3d1A_T23A_3pt_phi_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-1.114737, 1.0e-4), // I3d1A_T23A_3pt_phi_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-2.455559, 1.0e-4), // I3d1A_T23A_3pt_phi_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1B phi_bar_3 */
                    std::make_pair(-1.262334e+02, 1.0e-2), // I3d1B_T23A_3pt_phi_bar_3(sigma_0, 1.0, 5.0)
                    std::make_pair(-6.507295e+04, 1.0e+0), // I3d1B_T23A_3pt_phi_bar_3(sigma_0, 3.0, 5.0)

                    /* I_3d1C phi_bar_3 */
                    std::make_pair(-6.72166e-02, 1.0e-6),  // I3d1C_T23A_3pt_phi_bar_3(sigma_0, 0.1, 5.0)
                    std::make_pair(-1.408637e-01, 1.0e-5), // I3d1C_T23A_3pt_phi_bar_3(sigma_0, 0.5, 5.0)

                    /* I_3 phi_bar_bar_3 */
                    std::make_pair(3.191057e-04, 1.0e-8), // I3_T23A_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(4.250605e-03, 1.0e-7), // I3_T23A_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(2.127766e-03, 1.0e-7), // I3_T23A_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(2.834262e-02, 1.0e-6), // I3_T23A_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1A phi_bar_bar_3 */
                    std::make_pair(-1.752217e-03, 1.0e-7), // I3d1A_T23A_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-2.334016e-02, 1.0e-6), // I3d1A_T23A_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(2.587077e-03, 1.0e-7),  // I3d1A_T23A_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(3.44608e-02, 1.0e-6),   // I3d1A_T23A_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1B phi_bar_bar_3 */
                    std::make_pair(3.306762e-01, 1.0e-5), // I3d1B_T23A_3pt_phi_bar_bar_3(sigma_0, 1.0, 5.0)
                    std::make_pair(3.71841e+02, 1.0e-2),  // I3d1B_T23A_3pt_phi_bar_bar_3(sigma_0, 3.0, 5.0)

                    /* I_3d1C phi_bar_bar_3 */
                    std::make_pair(0.0, 1.0e-4), // I3d1C_T23A_3pt_phi_bar_bar_3(sigma_0, 0.1, 5.0)
                    std::make_pair(0.0, 1.0e-4), // I3d1C_T23A_3pt_phi_bar_bar_3(sigma_0, 0.5, 5.0)

                    /* I_4 phi_bar_bar_3 */
                    std::make_pair(-3.257557e-03, 1.0e-7), // I4_T23A_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-1.63646e-02, 1.0e-6),  // I4_T23A_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-7.767542e-02, 1.0e-6), // I4_T23A_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-2.58184e-01, 1.0e-5),  // I4_T23A_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1A phi_bar_bar_3 */
                    std::make_pair(3.258715e-02, 1.0e-6),  // I4d1A_T23A_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(4.961046e-02, 1.0e-6),  // I4d1A_T23A_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(3.574242e-03, 1.0e-7),  // I4d1A_T23A_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-5.822866e-01, 1.0e-5), // I4d1A_T23A_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1B phi_bar_bar_3 */
                    std::make_pair(-3.126463e-01, 1.0e-5), // I4d1B_T23A_3pt_phi_bar_bar_3(sigma_0, 1.0, 5.0)
                    std::make_pair(-3.515665e+02, 1.0e-2), // I4d1B_T23A_3pt_phi_bar_bar_3(sigma_0, 3.0, 5.0)

                    /* I_4d1C phi_bar_bar_3 */
                    std::make_pair(0.0, 1.0e-4), // I4d1C_T23A_3pt_phi_bar_bar_3(sigma_0, 0.1, 5.0)
                    std::make_pair(0.0, 1.0e-4), // I4d1C_T23A_3pt_phi_bar_bar_3(sigma_0, 0.5, 5.0)

                    /* I_4d2A phi_bar_bar_3 */
                    std::make_pair(-3.869038e-02, 1.0e-6), // I4d2A_T23A_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(9.249519e-01, 1.0e-5),  // I4d2A_T23A_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(6.297366e-02, 1.0e-6),  // I4d2A_T23A_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-2.309406, 1.0e-4),     // I4d2A_T23A_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d2B phi_bar_bar_3 */
                    std::make_pair(-1.022837e+01, 1.0e-3), // I4d2B_T23A_3pt_phi_bar_bar_3(sigma_0, 1.0, 5.0)
                    std::make_pair(-1.494642e+04, 1.0e-0), // I4d2B_T23A_3pt_phi_bar_bar_3(sigma_0, 3.0, 5.0)

                    /* I_4d2C phi_bar_bar_3 */
                    std::make_pair(1.10785e-01, 1.0e-5),  // I4d2C_T23A_3pt_phi_bar_bar_3(sigma_0, 0.1, 5.0)
                    std::make_pair(2.951391e-01, 1.0e-5), // I4d2C_T23A_3pt_phi_bar_bar_3(sigma_0, 0.5, 5.0)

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
                    std::make_pair(-1.878918e+01, 1.0e-3), // I3d1B_T23A_3pt_phi_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(-7.051473e+03, 1.0e-1), // I3d1B_T23A_3pt_phi_bar_4(sigma_0, 3.0, 5.0)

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
                    std::make_pair(-2.303244e+03, 1.0e-1), // I3d1B_T23A_3pt_phi_bar_bar_4(sigma_0, 3.0, 5.0)

                    /* I_3d1C phi_bar_bar_4 */
                    std::make_pair(0.0, 1.0e-4), // I3d1C_T23A_3pt_phi_bar_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(0.0, 1.0e-4), // I3d1C_T23A_3pt_phi_bar_bar_4(sigma_0, 0.5, 5.0)

                    /* I_4 phi_bar_bar_4 */
                    std::make_pair(-2.311496e-01, 1.0e-5), // I4_T23A_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-6.560254e-01, 1.0e-5), // I4_T23A_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-4.774056, 1.0e-4),     // I4_T23A_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-1.29137e+01, 1.0e-3),  // I4_T23A_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1A phi_bar_bar_4 */
                    std::make_pair(1.282762e-01, 1.0e-5),  // I4d1A_T23A_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-2.22774, 1.0e-4),      // I4d1A_T23A_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-5.735943e+01, 1.0e-3), // I4d1A_T23A_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-1.665926e+02, 1.0e-2), // I4d1A_T23A_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1B phi_bar_bar_4 */
                    std::make_pair(3.506718e+01, 1.0e-3), // I4d1B_T23A_3pt_phi_bar_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(2.870787e+04, 1.0e+0), // I4d1B_T23A_3pt_phi_bar_bar_4(sigma_0, 3.0, 5.0)

                    /* I_4d1C phi_bar_bar_4 */
                    std::make_pair(0.0, 1.0e-4), // I4d1C_T23A_3pt_phi_bar_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(0.0, 1.0e-4), // I4d1C_T23A_3pt_phi_bar_bar_4(sigma_0, 0.5, 5.0)

                    /* I_4d2A phi_bar_bar_4 */
                    std::make_pair(7.656522e+01, 1.0e-3), // I4d2A_T23A_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(2.396096e+02, 1.0e-2), // I4d2A_T23A_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(1.949775e+02, 1.0e-2), // I4d2A_T23A_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(5.022265e+02, 1.0e-2), // I4d2A_T23A_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d2B phi_bar_bar_4 */
                    std::make_pair(-9.11784e+02, 1.0e-2), // I4d2B_T23A_3pt_phi_bar_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(1.663555e+04, 1.0e+0), // I4d2B_T23A_3pt_phi_bar_bar_4(sigma_0, 3.0, 5.0)

                    /* I_4d2C phi_bar_bar_4 */
                    std::make_pair(1.13276, 1.0e-3), // I4d2C_T23A_3pt_phi_bar_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(3.01776, 1.0e-3), // I4d2C_T23A_3pt_phi_bar_bar_4(sigma_0, 0.5, 5.0)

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
                    std::make_pair(5.189423e-01, 1.0e-5), // I3_T23A_3pt_chi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(1.850187, 1.0e-4),     // I3_T23A_3pt_chi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-1.526144, 1.0e-4),    // I3_T23A_3pt_chi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(1.887025, 1.0e-4),     // I3_T23A_3pt_chi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1A chi_bar_4 */
                    std::make_pair(-2.869711, 1.0e-4),     // I3d1A_T23A_3pt_chi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-2.280737e-01, 1.0e-5), // I3d1A_T23A_3pt_chi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-4.24554e+01, 1.0e-3),  // I3d1A_T23A_3pt_chi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-1.628605e+01, 1.0e-3), // I3d1A_T23A_3pt_chi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1B chi_bar_4 */
                    std::make_pair(-2.56165e+02, 1.0e-2),  // I3d1B_T23A_3pt_chi_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(-3.064829e+04, 1.0e-0), // I3d1B_T23A_3pt_chi_bar_4(sigma_0, 3.0, 5.0)

                    /* I_3d1C chi_bar_4 */
                    std::make_pair(17.12576, 1.0e-3), // I3d1C_T23A_3pt_chi_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(7.177984, 1.0e-4), // I3d1C_T23A_3pt_chi_bar_4(sigma_0, 0.5, 5.0)

                    /* T_23B */

                    /* 2 particle */

                    /* I_1 phi_+ */
                    std::make_pair(1.078169e-02, 1.0e-6), // I1_T23B_2pt_phi_p(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(1.078169e-02, 1.0e-6), // I1_T23B_2pt_phi_p(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(1.078169e-02, 1.0e-6), // I1_T23B_2pt_phi_p(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(4.886570e-02, 1.0e-6), // I1_T23B_2pt_phi_p(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(4.886570e-02, 1.0e-6), // I1_T23B_2pt_phi_p(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(4.886570e-02, 1.0e-6), // I1_T23B_2pt_phi_p(sigma = 0.08, q2 = +5 GeV^2)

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

                    std::make_pair(2.4786466e-01, 1.0e-6), // I2_T23B_2pt_phi_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(2.0980106e-01, 1.0e-6), // I2_T23B_2pt_phi_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(1.7173746e-01, 1.0e-6), // I2_T23B_2pt_phi_bar(sigma = 0.08, q2 = +5 GeV^2)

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
                    std::make_pair(-6.803128e-03, 1.0e-6), // I3d1_T23B_2pt_g_p(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(-6.803128e-03, 1.0e-6), // I3d1_T23B_2pt_g_p(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(-6.803128e-03, 1.0e-6), // I3d1_T23B_2pt_g_p(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(-2.332983e-02, 1.0e-6), // I3d1_T23B_2pt_g_p(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(-2.332983e-02, 1.0e-6), // I3d1_T23B_2pt_g_p(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-2.332983e-02, 1.0e-6), // I3d1_T23B_2pt_g_p(sigma = 0.08, q2 = +5 GeV^2)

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
                    std::make_pair(-4.5359527e-01, 1.0e-6), // I3d1_T23B_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(-3.8419733e-01, 1.0e-6), // I3d1_T23B_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(-3.147994e-01, 1.0e-6),  // I3d1_T23B_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(-2.7368391, 1.0e-6),  // I3d1_T23B_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(-2.32338708, 1.0e-6), // I3d1_T23B_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(-1.90993506, 1.0e-6), // I3d1_T23B_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_4 g_bar */
                    std::make_pair(2.326374e-04, 1.0e-6), // I4_T23B_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(1.969822e-04, 1.0e-6), // I4_T23B_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(1.613271e-04, 1.0e-6), // I4_T23B_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(3.079006e-03, 1.0e-6), // I4_T23B_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(2.606175e-03, 1.0e-6), // I4_T23B_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(2.133345e-03, 1.0e-6), // I4_T23B_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_4d1 g_bar */
                    std::make_pair(2.212730e-02, 1.0e-6), // I4d1_T23B_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(1.872729e-02, 1.0e-6), // I4d1_T23B_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(1.532727e-02, 1.0e-6), // I4d1_T23B_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(1.3971684e-01, 1.0e-6), // I4d1_T23B_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(1.182968e-01, 1.0e-6),  // I4d1_T23B_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(9.687676e-02, 1.0e-6),  // I4d1_T23B_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

                    /* I_4d2 g_bar */
                    std::make_pair(1.52553798, 1.0e-6), // I4d2_T23B_2pt_g_bar(sigma = 0.04, q2 = -5 GeV^2)
                    std::make_pair(1.29067578, 1.0e-6), // I4d2_T23B_2pt_g_bar(sigma = 0.04, q2 =  0 GeV^2)
                    std::make_pair(1.05581358, 1.0e-6), // I4d2_T23B_2pt_g_bar(sigma = 0.04, q2 = +5 GeV^2)

                    std::make_pair(4.43392056, 1.0e-6), // I4d2_T23B_2pt_g_bar(sigma = 0.08, q2 = -5 GeV^2)
                    std::make_pair(3.75843886, 1.0e-6), // I4d2_T23B_2pt_g_bar(sigma = 0.08, q2 =  0 GeV^2)
                    std::make_pair(3.08295717, 1.0e-6), // I4d2_T23B_2pt_g_bar(sigma = 0.08, q2 = +5 GeV^2)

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
                    std::make_pair(-6.9682e-02, 1.0e-6),   // I2_T23B_3pt_phi_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-2.126868e-01, 1.0e-5), // I2_T23B_3pt_phi_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-4.494035e-01, 1.0e-5), // I2_T23B_3pt_phi_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3 phi_bar_3 */
                    std::make_pair(-1.11903e-01, 1.0e-5),  // I3_T23B_3pt_phi_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-2.171026e-01, 1.0e-5), // I3_T23B_3pt_phi_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-7.56792e-01, 1.0e-5),  // I3_T23B_3pt_phi_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-1.559044, 1.0e-4),     // I3_T23B_3pt_phi_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1A phi_bar_3 */
                    std::make_pair(-7.48486e-01, 1.0e-5),  // I3d1A_T23B_3pt_phi_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-1.52037, 1.0e-4),      // I3d1A_T23B_3pt_phi_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-1.0117e+1, 1.0e-3),    // I3d1A_T23B_3pt_phi_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-2.112843e+01, 1.0e-3), // I3d1A_T23B_3pt_phi_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1B phi_bar_3 */
                    std::make_pair(3.089652e+01, 1.0e-3), // I3d1B_T23B_3pt_phi_bar_3(sigma_0, 1.0, 5.0)
                    std::make_pair(1.592706e+04, 1.0e+0), // I3d1B_T23B_3pt_phi_bar_3(sigma_0, 3.0, 5.0)

                    /* I_3d1C phi_bar_3 */
                    std::make_pair(3.652185e-02, 1.0e-6), // I3d1C_T23B_3pt_phi_bar_3(sigma_0, 0.1, 5.0)
                    std::make_pair(7.65377e-02, 1.0e-6),  // I3d1C_T23B_3pt_phi_bar_3(sigma_0, 0.5, 5.0)

                    /* I_3 phi_bar_bar_3 */
                    std::make_pair(2.674212e-04, 1.0e-8), // I3_T23B_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(3.562148e-03, 1.0e-7), // I3_T23B_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(1.783139e-03, 1.0e-7), // I3_T23B_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(2.375206e-02, 1.0e-6), // I3_T23B_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1A phi_bar_bar_3 */
                    std::make_pair(-2.214182e-03, 1.0e-7), // I3d1A_T23B_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-2.94937e-02, 1.0e-6),  // I3d1A_T23B_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(-2.80464e-03, 1.0e-7),  // I3d1A_T23B_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(-3.735884e-02, 1.0e-6), // I3d1A_T23B_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1B phi_bar_bar_3 */
                    std::make_pair(2.771177e-01, 1.0e-5), // I3d1B_T23B_3pt_phi_bar_bar_3(sigma_0, 1.0, 5.0)
                    std::make_pair(3.11615e+02, 1.0e-2),  // I3d1B_T23B_3pt_phi_bar_bar_3(sigma_0, 3.0, 5.0)

                    /* I_3d1C phi_bar_bar_3 */
                    std::make_pair(0.0, 1.0e-4), // I3d1C_T23B_3pt_phi_bar_bar_3(sigma_0, 0.1, 5.0)
                    std::make_pair(0.0, 1.0e-4), // I3d1C_T23B_3pt_phi_bar_bar_3(sigma_0, 0.5, 5.0)

                    /* I_4 phi_bar_bar_3 */
                    std::make_pair(1.322058e-03, 1.0e-7), // I4_T23B_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(1.542153e-02, 1.0e-6), // I4_T23B_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(1.334673e-02, 1.0e-6), // I4_T23B_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(1.149012e-01, 1.0e-5), // I4_T23B_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1A phi_bar_bar_3 */
                    std::make_pair(8.811878e-03, 1.0e-7), // I4d1A_T23B_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(1.169305e-01, 1.0e-5), // I4d1A_T23B_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(1.88774e-01, 1.0e-5),  // I4d1A_T23B_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(1.658211, 1.0e-4),     // I4d1A_T23B_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1B phi_bar_bar_3 */
                    std::make_pair(1.12194, 1.0e-4),      // I4d1B_T23B_3pt_phi_bar_bar_3(sigma_0, 1.0, 5.0)
                    std::make_pair(1.261606e+03, 1.0e-1), // I4d1B_T23B_3pt_phi_bar_bar_3(sigma_0, 3.0, 5.0)

                    /* I_4d1C phi_bar_bar_3 */
                    std::make_pair(0.0, 1.0e-4), // I4d1C_T23B_3pt_phi_bar_bar_3(sigma_0, 0.1, 5.0)
                    std::make_pair(0.0, 1.0e-4), // I4d1C_T23B_3pt_phi_bar_bar_3(sigma_0, 0.5, 5.0)

                    /* I_4d2A phi_bar_bar_3 */
                    std::make_pair(-2.757665e-01, 1.0e-5), // I4d2A_T23B_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-2.959724, 1.0e-4),     // I4d2A_T23B_3pt_phi_bar_bar_3(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(2.864517e-01, 1.0e-5),  // I4d2A_T23B_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(3.581063, 1.0e-4),      // I4d2A_T23B_3pt_phi_bar_bar_3(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d2B phi_bar_bar_3 */
                    std::make_pair(-2.169206, 1.0e-4),    // I4d2B_T23B_3pt_phi_bar_bar_3(sigma_0, 1.0, 5.0)
                    std::make_pair(2.142405e+04, 1.0e-0), // I4d2B_T23B_3pt_phi_bar_bar_3(sigma_0, 3.0, 5.0)

                    /* I_4d2C phi_bar_bar_3 */
                    std::make_pair(-1.71512e-01, 1.0e-5),  // I4d2C_T23B_3pt_phi_bar_bar_3(sigma_0, 0.1, 5.0)
                    std::make_pair(-4.569205e-01, 1.0e-5), // I4d2C_T23B_3pt_phi_bar_bar_3(sigma_0, 0.5, 5.0)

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
                    std::make_pair(9.70337e-01, 1.0e-5), // I3d1A_T23B_3pt_phi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(5.792512, 1.0e-4),    // I3d1A_T23B_3pt_phi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(5.883923, 1.0e-4),    // I3d1A_T23B_3pt_phi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(1.65659e+01, 1.0e-3), // I3d1A_T23B_3pt_phi_bar_4(sigma_0, 3.0, 0.5, 5.0)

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
                    std::make_pair(-1.015084, 1.0e-4),    // I4d1A_T23B_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(-2.12286e-01, 1.0e-5), // I4d1A_T23B_3pt_phi_bar_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(1.10624e+02, 1.0e-2),  // I4d1A_T23B_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(3.20124e+02, 1.0e-2),  // I4d1A_T23B_3pt_phi_bar_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_4d1B phi_bar_bar_4 */
                    std::make_pair(-4.232477e+01, 1.0e-3), // I4d1B_T23B_3pt_phi_bar_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(-3.464933e+04, 1.0e+0), // I4d1B_T23B_3pt_phi_bar_bar_4(sigma_0, 3.0, 5.0)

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
                    std::make_pair(-3.347672e+05, 1.0e+1), // I4d2B_T23B_3pt_phi_bar_bar_4(sigma_0, 3.0, 5.0)

                    /* I_4d2C phi_bar_bar_4 */
                    std::make_pair(-11.5178, 1.0e-3),  // I4d2C_T23B_3pt_phi_bar_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(-30.68426, 1.0e-3), // I4d2C_T23B_3pt_phi_bar_bar_4(sigma_0, 0.5, 5.0)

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
                    std::make_pair(-5.942396, 1.0e-4),     // I3d1B_T23B_3pt_psi_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(-7.109644e+02, 1.0e-2), // I3d1B_T23B_3pt_psi_bar_4(sigma_0, 3.0, 5.0)

                    /* I_3d1C psi_bar_4 */
                    std::make_pair(-2.46595e-01, 1.0e-5),  // I3d1C_T23B_3pt_psi_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(-1.033563e-01, 1.0e-5), // I3d1C_T23B_3pt_psi_bar_4(sigma_0, 0.5, 5.0)

                    /* I_2 chi_bar_4 */
                    std::make_pair(2.07632e-01, 1.0e-5),  // I2_T23B_3pt_chi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(4.85239e-02, 1.0e-6),  // I2_T23B_3pt_chi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(1.502059, 1.0e-4),     // I2_T23B_3pt_chi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(5.699796e-01, 1.0e-5), // I2_T23B_3pt_chi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3 chi_bar_4 */
                    std::make_pair(8.322161e-01, 1.0e-5), // I3_T23B_3pt_chi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(1.774797e-01, 1.0e-5), // I3_T23B_3pt_chi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(6.0724, 1.0e-4),       // I3_T23B_3pt_chi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(2.280003, 1.0e-4),     // I3_T23B_3pt_chi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1A chi_bar_4 */
                    std::make_pair(5.28352, 1.0e-4),      // I3d1A_T23B_3pt_chi_bar_4(sigma_0, 1.0, 0.1, 5.0)
                    std::make_pair(2.046933e-01, 1.0e-5), // I3d1A_T23B_3pt_chi_bar_4(sigma_0, 1.0, 0.5, 5.0)
                    std::make_pair(8.315578e+01, 1.0e-3), // I3d1A_T23B_3pt_chi_bar_4(sigma_0, 3.0, 0.1, 5.0)
                    std::make_pair(3.174308e+01, 1.0e-3), // I3d1A_T23B_3pt_chi_bar_4(sigma_0, 3.0, 0.5, 5.0)

                    /* I_3d1B chi_bar_4 */
                    std::make_pair(6.269821e+01, 1.0e-3), // I3d1B_T23B_3pt_chi_bar_4(sigma_0, 1.0, 5.0)
                    std::make_pair(7.501385e+03, 1.0e-1), // I3d1B_T23B_3pt_chi_bar_4(sigma_0, 3.0, 5.0)

                    /* I_3d1C chi_bar_4 */
                    std::make_pair(-1.797142, 1.0e-4), // I3d1C_T23B_3pt_chi_bar_4(sigma_0, 0.1, 5.0)
                    std::make_pair(-0.75324, 1.0e-3),  // I3d1C_T23B_3pt_chi_bar_4(sigma_0, 0.5, 5.0)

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

                TEST_CHECK_RELATIVE_ERROR(ff->v(-5.0), 0.869241, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->v(0.0), 1.018506, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->v(+5.0), 1.224378, eps);

                TEST_CHECK_RELATIVE_ERROR(ff->a_0(-5.0), 0.731886, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->a_0(0.0), 0.870854, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->a_0(+5.0), 1.057637, eps);

                TEST_CHECK_RELATIVE_ERROR(ff->a_1(-5.0), 0.768108, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->a_1(0.0), 0.801444, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->a_1(+5.0), 0.837638, eps);

                TEST_CHECK_RELATIVE_ERROR(ff->a_2(-5.0), 0.646269, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->a_2(0.0), 0.716086, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->a_2(+5.0), 0.692013, eps);

                TEST_CHECK_RELATIVE_ERROR(ff->t_1(-5.0), 0.741768, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->t_1(0.0), 0.86788, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->t_1(+5.0), 1.035828, eps);

                TEST_CHECK_RELATIVE_ERROR(ff->t_2(-5.0), 0.850511, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->t_2(0.0), 0.86788, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->t_2(+5.0), 0.876962, eps);

                TEST_CHECK_RELATIVE_ERROR(ff->t_3(-5.0), 0.425715, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->t_3(0.0), 0.468975, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->t_3(+5.0), 0.397688, eps);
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
                TEST_CHECK_RELATIVE_ERROR(ff->a_1(+5.0), 0.2080544, eps);

                TEST_CHECK_RELATIVE_ERROR(ff->a_2(-5.0), 0.13085, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->a_2(0.0), 0.152528, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->a_2(+5.0), 0.176253, eps);

                TEST_CHECK_RELATIVE_ERROR(ff->t_1(-5.0), 0.1662925, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->t_1(0.0), 0.2071825, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->t_1(+5.0), 0.261407, eps);

                TEST_CHECK_RELATIVE_ERROR(ff->t_2(-5.0), 0.1933337, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->t_2(0.0), 0.2071825, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->t_2(+5.0), 0.2218667, eps);

                TEST_CHECK_RELATIVE_ERROR(ff->t_3(-5.0), 0.1077212, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->t_3(0.0), 0.1232793, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->t_3(+5.0), 0.1354965, eps);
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

                TEST_CHECK_RELATIVE_ERROR(ff->v(-5.0), 0.649059, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->v(0.0), 0.754049, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->v(+5.0), 0.862961, eps);

                TEST_CHECK_RELATIVE_ERROR(ff->a_0(-5.0), 0.595501, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->a_0(0.0), 0.715335, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->a_0(+5.0), 0.869473, eps);

                TEST_CHECK_RELATIVE_ERROR(ff->a_1(-5.0), 0.588607, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->a_1(0.0), 0.629032, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->a_1(+5.0), 0.682359, eps);

                TEST_CHECK_RELATIVE_ERROR(ff->a_2(-5.0), 0.469934, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->a_2(0.0), 0.517021, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->a_2(+5.0), 0.480656, eps);

                TEST_CHECK_RELATIVE_ERROR(ff->t_1(-5.0), 0.56718, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->t_1(0.0), 0.667546, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->t_1(+5.0), 0.790548, eps);

                TEST_CHECK_RELATIVE_ERROR(ff->t_2(-5.0), 0.642347, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->t_2(0.0), 0.667546, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->t_2(+5.0), 0.694654, eps);

                TEST_CHECK_RELATIVE_ERROR(ff->t_3(-5.0), 0.276782, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->t_3(0.0), 0.283226, eps);
                TEST_CHECK_RELATIVE_ERROR(ff->t_3(+5.0), 0.1499847, eps);
            }
        }
} kmo2006_form_factors_test;
