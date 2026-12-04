/* vim: set sw=4 sts=4 et foldmethod=syntax : */

/*
 * Copyright (c) 2016-2026 Danny van Dyk
 * Copyright (c) 2018      Danny van Dyk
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

#include <eos/form-factors/analytic-b-to-pi-pi.hh>
#include <eos/form-factors/mesonic.hh>
#include <eos/maths/integrate.hh>

#include <test/test.hh>

#include <cmath>
#include <limits>
#include <vector>

using namespace test;
using namespace eos;

class AnalyticFormFactorBToPiPiBFvD2016Test : public TestCase
{
    public:
        AnalyticFormFactorBToPiPiBFvD2016Test() :
            TestCase("analytic_form_factor_b_to_pi_pi_BFvD2016_test")
        {
        }

        virtual void
        run() const
        {
            static const double eps = 1.1e-5;

            Parameters p               = Parameters::Defaults();
            p["mass::B_d"]             = 5.2795;
            p["mass::pi^+"]            = 0.13957;
            p["mass::d(2GeV)"]         = 0.0048;
            p["mass::u(2GeV)"]         = 0.0032;
            p["pi::a2@1GeV"]           = 0.17;
            p["pi::a4@1GeV"]           = 0.06;
            p["decay-constant::pi"]    = 0.1304;
            p["B->pipi::mu@BFvD2016"]  = 1.5;
            p["B->pi::f_+(0)@BCL2008"] = +2.6000e-01;
            p["B->pi::b_+^1@BCL2008"]  = +0.0000e+00;
            p["B->pi::b_+^2@BCL2008"]  = +0.0000e+00;
            p["B->pi::b_0^1@BCL2008"]  = +0.0000e+00;
            p["B->pi::b_0^2@BCL2008"]  = +0.0000e+00;

            /* Factory */
            {
                Parameters                          p  = Parameters::Defaults();
                std::shared_ptr<FormFactors<PToPP>> ff = FormFactorFactory<PToPP>::create("B->pipi::BFvD2016", p, Options{});

                TEST_CHECK(0 != ff.get());
            }

            /* Internal Diagonostics: Integrals */
            {
                AnalyticFormFactorBToPiPiBFvD2016 ff(p, Options{});

                Diagnostics                                         diagnostics = ff.diagnostics();
                static const std::vector<std::pair<double, double>> reference{
                    // LO, tw2, I_1: integral over f_1
                    std::make_pair(+0.682961, eps),  // q2 = 0.0112245 M_B^2, k2 = 0.6666667 M_B^2, z = -1)
                    std::make_pair(+0.735448, eps),  // q2 = 0.0112245 M_B^2, k2 = 0.6666667 M_B^2, z =  0)
                    std::make_pair(+0.7995886, eps), // q2 = 0.0112245 M_B^2, k2 = 0.6666667 M_B^2, z = +1)
                    std::make_pair(+0.703571, eps),  // q2 = 0.0224490 M_B^2, k2 = 0.6666667 M_B^2, z = -1)
                    std::make_pair(+0.742255, eps),  // q2 = 0.0224490 M_B^2, k2 = 0.6666667 M_B^2, z =  0)
                    std::make_pair(+0.786845, eps),  // q2 = 0.0224490 M_B^2, k2 = 0.6666667 M_B^2, z = +1)
                                                     // LO, tw2, I_2: integral over f_2
                    std::make_pair(+3.3974686, eps), // q2 = 0.0112245 M_B^2, k2 = 0.6666667 M_B^2, z = -1)
                    std::make_pair(+3.2456164, eps), // q2 = 0.0112245 M_B^2, k2 = 0.6666667 M_B^2, z =  0)
                    std::make_pair(+3.0671847, eps), // q2 = 0.0112245 M_B^2, k2 = 0.6666667 M_B^2, z = +1)
                    std::make_pair(+3.3604468, eps), // q2 = 0.0224490 M_B^2, k2 = 0.6666667 M_B^2, z = -1)
                    std::make_pair(+3.2502207, eps), // q2 = 0.0224490 M_B^2, k2 = 0.6666667 M_B^2, z =  0)
                    std::make_pair(+3.1266364, eps), // q2 = 0.0224490 M_B^2, k2 = 0.6666667 M_B^2, z = +1)
                                                     // LO, tw3, I_{sigma,1}: integral over f_{sigma,1}
                    std::make_pair(-0.433019, eps),  // q2 = 0.0112245 M_B^2, k2 = 0.6666667 M_B^2, z = -1)
                    std::make_pair(-0.4783633, eps), // q2 = 0.0112245 M_B^2, k2 = 0.6666667 M_B^2, z =  0)
                    std::make_pair(-0.536208, eps),  // q2 = 0.0112245 M_B^2, k2 = 0.6666667 M_B^2, z = +1)
                    std::make_pair(-0.4488552, eps), // q2 = 0.0224490 M_B^2, k2 = 0.6666667 M_B^2, z = -1)
                    std::make_pair(-0.4824137, eps), // q2 = 0.0224490 M_B^2, k2 = 0.6666667 M_B^2, z =  0)
                    std::make_pair(-0.5222919, eps), // q2 = 0.0224490 M_B^2, k2 = 0.6666667 M_B^2, z = +1)
                                                     // LO, tw3, I_{sigma,2}: integral over f_{sigma,2}
                    std::make_pair(-0.4293082, eps), // q2 = 0.0112245 M_B^2, k2 = 0.6666667 M_B^2, z = -1)
                    std::make_pair(-0.4508436, eps), // q2 = 0.0112245 M_B^2, k2 = 0.6666667 M_B^2, z =  0)
                    std::make_pair(-0.4760921, eps), // q2 = 0.0112245 M_B^2, k2 = 0.6666667 M_B^2, z = +1)
                    std::make_pair(-0.4395502, eps), // q2 = 0.0224490 M_B^2, k2 = 0.6666667 M_B^2, z = -1)
                    std::make_pair(-0.4553603, eps), // q2 = 0.0224490 M_B^2, k2 = 0.6666667 M_B^2, z =  0)
                    std::make_pair(-0.4730597, eps), // q2 = 0.0224490 M_B^2, k2 = 0.6666667 M_B^2, z = +1)
                                                     // LO, tw3, I_{finite}: integral over f_{finite} @ tw3
                    std::make_pair(+1.278972, eps),  // q2 = 0.0112245 M_B^2, k2 = 0.6666667 M_B^2, z = -1)
                    std::make_pair(+1.3781654, eps), // q2 = 0.0112245 M_B^2, k2 = 0.6666667 M_B^2, z =  0)
                    std::make_pair(+1.5014063, eps), // q2 = 0.0112245 M_B^2, k2 = 0.6666667 M_B^2, z = +1)
                    std::make_pair(+1.3026923, eps), // q2 = 0.0224490 M_B^2, k2 = 0.6666667 M_B^2, z = -1)
                    std::make_pair(+1.3750828, eps), // q2 = 0.0224490 M_B^2, k2 = 0.6666667 M_B^2, z =  0)
                    std::make_pair(+1.4595104, eps), // q2 = 0.0224490 M_B^2, k2 = 0.6666667 M_B^2, z = +1)
                };

                TEST_CHECK_DIAGNOSTICS(diagnostics, reference);
            }

            /* F_perp, fixed scale */
            {
                AnalyticFormFactorBToPiPiBFvD2016 ff(p, Options{});

                TEST_CHECK_NEARLY_EQUAL(std::real(ff.f_perp(0.30, 18.60, -1.0)), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(std::imag(ff.f_perp(0.30, 18.60, -1.0)), +0.001570723, eps);
                TEST_CHECK_NEARLY_EQUAL(std::real(ff.f_perp(0.30, 18.60, 0.0)), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(std::imag(ff.f_perp(0.30, 18.60, 0.0)), +0.002332754, eps);
                TEST_CHECK_NEARLY_EQUAL(std::real(ff.f_perp(0.30, 18.60, +1.0)), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(std::imag(ff.f_perp(0.30, 18.60, +1.0)), +0.00360081, eps);
                TEST_CHECK_NEARLY_EQUAL(std::real(ff.f_perp(0.60, 18.60, -1.0)), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(std::imag(ff.f_perp(0.60, 18.60, -1.0)), +0.001304082, eps);
                TEST_CHECK_NEARLY_EQUAL(std::real(ff.f_perp(0.60, 18.60, 0.0)), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(std::imag(ff.f_perp(0.60, 18.60, 0.0)), +0.001741769, eps);
                TEST_CHECK_NEARLY_EQUAL(std::real(ff.f_perp(0.60, 18.60, +1.0)), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(std::imag(ff.f_perp(0.60, 18.60, +1.0)), +0.002374963, eps);
            }

            /* F_para, fixed scale */
            {
                AnalyticFormFactorBToPiPiBFvD2016 ff(p, Options{});

                TEST_CHECK_NEARLY_EQUAL(std::real(ff.f_para(0.30, 18.60, -1.0)), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(std::imag(ff.f_para(0.30, 18.60, -1.0)), -0.014496986, eps);
                TEST_CHECK_NEARLY_EQUAL(std::real(ff.f_para(0.30, 18.60, 0.0)), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(std::imag(ff.f_para(0.30, 18.60, 0.0)), -0.021278725, eps);
                TEST_CHECK_NEARLY_EQUAL(std::real(ff.f_para(0.30, 18.60, +1.0)), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(std::imag(ff.f_para(0.30, 18.60, +1.0)), -0.032271187, eps);
                TEST_CHECK_NEARLY_EQUAL(std::real(ff.f_para(0.60, 18.60, -1.0)), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(std::imag(ff.f_para(0.60, 18.60, -1.0)), -0.016329833, eps);
                TEST_CHECK_NEARLY_EQUAL(std::real(ff.f_para(0.60, 18.60, 0.0)), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(std::imag(ff.f_para(0.60, 18.60, 0.0)), -0.021633592, eps);
                TEST_CHECK_NEARLY_EQUAL(std::real(ff.f_para(0.60, 18.60, +1.0)), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(std::imag(ff.f_para(0.60, 18.60, +1.0)), -0.029164298, eps);
            }

            /* F_long, fixed scale */
            {
                AnalyticFormFactorBToPiPiBFvD2016 ff(p, Options{});

                TEST_CHECK_NEARLY_EQUAL(std::real(ff.f_long(0.30, 18.60, -1.0)), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(std::imag(ff.f_long(0.30, 18.60, -1.0)), +0.115835277, eps);
                TEST_CHECK_NEARLY_EQUAL(std::real(ff.f_long(0.30, 18.60, 0.0)), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(std::imag(ff.f_long(0.30, 18.60, 0.0)), +0.101369122, eps);
                TEST_CHECK_NEARLY_EQUAL(std::real(ff.f_long(0.30, 18.60, +1.0)), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(std::imag(ff.f_long(0.30, 18.60, +1.0)), 0.0589124, eps);
                TEST_CHECK_NEARLY_EQUAL(std::real(ff.f_long(0.60, 18.60, -1.0)), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(std::imag(ff.f_long(0.60, 18.60, -1.0)), +0.068282503, eps);
                TEST_CHECK_NEARLY_EQUAL(std::real(ff.f_long(0.60, 18.60, 0.0)), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(std::imag(ff.f_long(0.60, 18.60, 0.0)), +0.052216324, eps);
                TEST_CHECK_NEARLY_EQUAL(std::real(ff.f_long(0.60, 18.60, +1.0)), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(std::imag(ff.f_long(0.60, 18.60, +1.0)), +0.021049466, eps);
            }

            /* F_time, fixed scale */
            {
                AnalyticFormFactorBToPiPiBFvD2016 ff(p, Options{});

                TEST_CHECK_NEARLY_EQUAL(std::real(ff.f_time(0.30, 18.60, -1.0)), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(std::imag(ff.f_time(0.30, 18.60, -1.0)), +0.124600728, eps);
                TEST_CHECK_NEARLY_EQUAL(std::real(ff.f_time(0.30, 18.60, 0.0)), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(std::imag(ff.f_time(0.30, 18.60, 0.0)), +0.115963894, eps);
                TEST_CHECK_NEARLY_EQUAL(std::real(ff.f_time(0.30, 18.60, +1.0)), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(std::imag(ff.f_time(0.30, 18.60, +1.0)), +0.085068518, eps);
                TEST_CHECK_NEARLY_EQUAL(std::real(ff.f_time(0.60, 18.60, -1.0)), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(std::imag(ff.f_time(0.60, 18.60, -1.0)), +0.08331664, eps);
                TEST_CHECK_NEARLY_EQUAL(std::real(ff.f_time(0.60, 18.60, 0.0)), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(std::imag(ff.f_time(0.60, 18.60, 0.0)), +0.077183983, eps);
                TEST_CHECK_NEARLY_EQUAL(std::real(ff.f_time(0.60, 18.60, +1.0)), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(std::imag(ff.f_time(0.60, 18.60, +1.0)), +0.062616367, eps);
            }

            /* F_long, variable scale */
            {
                AnalyticFormFactorBToPiPiBFvD2016 ff(p,
                                                     Options{
                                                         { "scale"_ok, "variable"_ov }
                });

                TEST_CHECK_NEARLY_EQUAL(std::real(ff.f_long(0.30, 18.60, -1.0)), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(std::imag(ff.f_long(0.30, 18.60, -1.0)), +0.151831628, eps);
                TEST_CHECK_NEARLY_EQUAL(std::real(ff.f_long(0.30, 18.60, 0.0)), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(std::imag(ff.f_long(0.30, 18.60, 0.0)), +0.129722235, eps);
                TEST_CHECK_NEARLY_EQUAL(std::real(ff.f_long(0.30, 18.60, +1.0)), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(std::imag(ff.f_long(0.30, 18.60, +1.0)), +0.069198485, eps);
                TEST_CHECK_NEARLY_EQUAL(std::real(ff.f_long(0.60, 18.60, -1.0)), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(std::imag(ff.f_long(0.60, 18.60, -1.0)), +0.090142068, eps);
                TEST_CHECK_NEARLY_EQUAL(std::real(ff.f_long(0.60, 18.60, 0.0)), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(std::imag(ff.f_long(0.60, 18.60, 0.0)), +0.066813808, eps);
                TEST_CHECK_NEARLY_EQUAL(std::real(ff.f_long(0.60, 18.60, +1.0)), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(std::imag(ff.f_long(0.60, 18.60, +1.0)), +0.022851604, eps);
            }

            /* F_time, variable scale */
            {
                AnalyticFormFactorBToPiPiBFvD2016 ff(p,
                                                     Options{
                                                         { "scale"_ok, "variable"_ov }
                });

                TEST_CHECK_NEARLY_EQUAL(std::real(ff.f_time(0.30, 18.60, -1.0)), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(std::imag(ff.f_time(0.30, 18.60, -1.0)), +0.162196019, eps);
                TEST_CHECK_NEARLY_EQUAL(std::real(ff.f_time(0.30, 18.60, 0.0)), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(std::imag(ff.f_time(0.30, 18.60, 0.0)), +0.148189655, eps);
                TEST_CHECK_NEARLY_EQUAL(std::real(ff.f_time(0.30, 18.60, +1.0)), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(std::imag(ff.f_time(0.30, 18.60, +1.0)), +0.103527679, eps);
                TEST_CHECK_NEARLY_EQUAL(std::real(ff.f_time(0.60, 18.60, -1.0)), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(std::imag(ff.f_time(0.60, 18.60, -1.0)), +0.107961125, eps);
                TEST_CHECK_NEARLY_EQUAL(std::real(ff.f_time(0.60, 18.60, 0.0)), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(std::imag(ff.f_time(0.60, 18.60, 0.0)), +0.0984633375, eps);
                TEST_CHECK_NEARLY_EQUAL(std::real(ff.f_time(0.60, 18.60, +1.0)), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(std::imag(ff.f_time(0.60, 18.60, +1.0)), +0.077363018, eps);
            }

            p["B->pipi::mu@BFvD2016"] = 5.2795 / 2.0; /* for tests with Thorsten */

            /* F_perp, comparison with Thorsten */
            {
                AnalyticFormFactorBToPiPiBFvD2016 ff(p, Options{});

                TEST_CHECK_NEARLY_EQUAL(std::real(ff.f_perp(0.30, 20.00, -0.25)), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(std::imag(ff.f_perp(0.30, 20.00, -0.25)), +0.000950503, eps);
                TEST_CHECK_NEARLY_EQUAL(std::real(ff.f_perp(0.60, 18.60, +0.50)), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(std::imag(ff.f_perp(0.60, 18.60, +0.50)), +0.001190890, eps);
            }

            /* F_para, comparison with Thorsten */
            {
                AnalyticFormFactorBToPiPiBFvD2016 ff(p, Options{});

                TEST_CHECK_NEARLY_EQUAL(std::real(ff.f_para(0.30, 20.00, -0.25)), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(std::imag(ff.f_para(0.30, 20.00, -0.25)), -0.01357322974321, eps);
                TEST_CHECK_NEARLY_EQUAL(std::real(ff.f_para(0.60, 18.60, +0.50)), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(std::imag(ff.f_para(0.60, 18.60, +0.50)), -0.01797424880007, eps);
            }

            /* F_long, comparison with Thorsten */
            {
                AnalyticFormFactorBToPiPiBFvD2016 ff(p, Options{});

                TEST_CHECK_NEARLY_EQUAL(std::real(ff.f_long(0.30, 20.00, -0.25)), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(std::imag(ff.f_long(0.30, 20.00, -0.25)), +0.0576134715155, eps);
                TEST_CHECK_NEARLY_EQUAL(std::real(ff.f_long(0.60, 18.60, +0.50)), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(std::imag(ff.f_long(0.60, 18.60, +0.50)), +0.03190487835258, eps);
            }

            /* F_time, comparison with Thorsten */
            {
                AnalyticFormFactorBToPiPiBFvD2016 ff(p, Options{});

                TEST_CHECK_NEARLY_EQUAL(std::real(ff.f_time(0.30, 20.00, -0.25)), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(std::imag(ff.f_time(0.30, 20.00, -0.25)), +0.0703872991189, eps);
                TEST_CHECK_NEARLY_EQUAL(std::real(ff.f_time(0.60, 18.60, +0.50)), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(std::imag(ff.f_time(0.60, 18.60, +0.50)), +0.05705645067151, eps);
            }
        }
} analytic_form_factor_b_to_pi_pi_BFvD2016_test;

class AnalyticFormFactorBToPiPiFvDV2018Test : public TestCase
{
    public:
        AnalyticFormFactorBToPiPiFvDV2018Test() :
            TestCase("analytic_form_factor_b_to_pi_pi_FvDV2018_test")
        {
        }

        virtual void
        run() const
        {
            static const double eps = 1.0e-3;

            /* Factory */
            {
                Parameters p     = Parameters::Defaults();
                p["mass::B_d"]   = 5.27958;
                p["mass::B_d^*"] = 5.32465;

                std::shared_ptr<FormFactors<PToPP>> ff = FormFactorFactory<PToPP>::create("B->pipi::FvDV2018-Dispersive", p, Options{});
                TEST_CHECK(0 != ff.get());
            }

            /* Internal Diagnostics */
            {
                Parameters p     = Parameters::Defaults();
                p["mass::B_d"]   = 5.27958;
                p["mass::B_d^*"] = 5.32465;

                AnalyticFormFactorBToPiPiFvDV2018                   ff(p, Options{});
                Diagnostics                                         diagnostics = ff.diagnostics();
                static const std::vector<std::pair<double, double>> reference{
                    std::make_pair(2910.308, eps), // f_time_im_res_qhat2(q2 = 0.05, k2 = 13.0)
                    std::make_pair(2927.843, eps), // f_long_im_res_qhat2(q2 = 0.05, k2 = 13.0)
                    std::make_pair(-46.067, eps),  // f_perp_im_res_qhat2(q2 = 0.05, k2 = 13.0)
                    std::make_pair(129.103, eps),  // f_para_im_res_qhat2(q2 = 0.05, k2 = 13.0)
                };
                TEST_CHECK_DIAGNOSTICS(diagnostics, reference);
            }
        }
} analytic_form_factor_b_to_pi_pi_FvDV2018_test;
