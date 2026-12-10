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

#include <eos/utils/qcd.hh>

#include <test/test.hh>

#include <array>
#include <cmath>
#include <vector>

using namespace test;
using namespace eos;

class QCDMassesTest : public TestCase
{
    public:
        QCDMassesTest() :
            TestCase("qcd_masses_test")
        {
        }

        virtual void
        run() const
        {
            // alpha_s running; reference values from a high-precision numerical solution of the RGE
            {
                static const double eps = 1e-14;

                TEST_CHECK_NEARLY_EQUAL(QCD::alpha_s(4.18, 0.12, 91.2, QCD::beta_function_nf_5, 1), 0.2187319006947108, eps);
                TEST_CHECK_NEARLY_EQUAL(QCD::alpha_s(4.18, 0.12, 91.2, QCD::beta_function_nf_5, 2), 0.2311951831771731, eps);
                TEST_CHECK_NEARLY_EQUAL(QCD::alpha_s(4.18, 0.12, 91.2, QCD::beta_function_nf_5, 3), 0.2320482514491371, eps);
                TEST_CHECK_NEARLY_EQUAL(QCD::alpha_s(4.18, 0.12, 91.2, QCD::beta_function_nf_5, 4), 0.2323685965234457, eps);
                TEST_CHECK_NEARLY_EQUAL(QCD::alpha_s(1.0, 0.2243, 4.2, QCD::beta_function_nf_4, 4), 0.4601571684253920, eps);
                TEST_CHECK_NEARLY_EQUAL(QCD::alpha_s(91.1876, 0.2243, 4.2, QCD::beta_function_nf_5, 4), 0.1180018619775482, eps);
                TEST_CHECK_NEARLY_EQUAL(QCD::alpha_s(1.0, 0.47, 1.5, QCD::beta_function_nf_3, 4), 0.8783244598871528, eps);
                TEST_CHECK_NEARLY_EQUAL(QCD::alpha_s(4.2, 0.2243, 4.2, QCD::beta_function_nf_4, 4), 0.2243, eps);
            }

            // alpha_s decoupling at orders 1 to 4; reference values from RunDec's DecAsDownSI and DecAsUpOS
            {
                static const double eps = 1e-15;

                TEST_CHECK_NEARLY_EQUAL(QCD::alpha_s_decouple_si(0.2243, 4.2, 4.18, 4.0, 1), 0.2243, eps);
                TEST_CHECK_NEARLY_EQUAL(QCD::alpha_s_decouple_si(0.2243, 4.2, 4.18, 4.0, 2), 0.2242745197187719, eps);
                TEST_CHECK_NEARLY_EQUAL(QCD::alpha_s_decouple_si(0.2243, 4.2, 4.18, 4.0, 3), 0.2244405633938279, eps);
                TEST_CHECK_NEARLY_EQUAL(QCD::alpha_s_decouple_si(0.2243, 4.2, 4.18, 4.0, 4), 0.2244897157051388, eps);
                TEST_CHECK_NEARLY_EQUAL(QCD::alpha_s_decouple_si(0.47, 1.0, 1.275, 3.0, 2), 0.4756942254850377, eps);
                TEST_CHECK_NEARLY_EQUAL(QCD::alpha_s_decouple_si(0.47, 1.0, 1.275, 3.0, 3), 0.4814168236421155, eps);
                TEST_CHECK_NEARLY_EQUAL(QCD::alpha_s_decouple_si(0.47, 1.0, 1.275, 3.0, 4), 0.4850963116381351, eps);
                TEST_CHECK_NEARLY_EQUAL(QCD::alpha_s_recouple_os(0.1085, 170.0, 172.5, 5.0, 1), 0.1085, eps);
                TEST_CHECK_NEARLY_EQUAL(QCD::alpha_s_recouple_os(0.1085, 170.0, 172.5, 5.0, 2), 0.1084817650116320, eps);
                TEST_CHECK_NEARLY_EQUAL(QCD::alpha_s_recouple_os(0.1085, 170.0, 172.5, 5.0, 3), 0.1085165231088673, eps);
                TEST_CHECK_NEARLY_EQUAL(QCD::alpha_s_recouple_os(0.1085, 170.0, 172.5, 5.0, 4), 0.1085339356798065, eps);
            }

            // mass running from m_b(m_b) to m_b(m_Z)
            {
                static const double eps = 1e-10;

                TEST_CHECK_NEARLY_EQUAL(QCD::m_q_msbar(4.18, 0.2187319006947108, 0.12, QCD::beta_function_nf_5, QCD::gamma_m_nf_5, 1), 3.055925614959463, eps);
                TEST_CHECK_NEARLY_EQUAL(QCD::m_q_msbar(4.18, 0.231689606286231, 0.12, QCD::beta_function_nf_5, QCD::gamma_m_nf_5, 2), 2.851980190583699, eps);
                TEST_CHECK_NEARLY_EQUAL(QCD::m_q_msbar(4.18, 0.232060563128784, 0.12, QCD::beta_function_nf_5, QCD::gamma_m_nf_5, 3), 2.833395418373546, eps);
                TEST_CHECK_NEARLY_EQUAL(QCD::m_q_msbar(4.18, 0.2329548830209454, 0.12, QCD::beta_function_nf_5, QCD::gamma_m_nf_5, 4), 2.826500455559605, eps);
            }

            // m_q_msbar(m_q_pole) at 3-loop
            {
                static const double                             eps = 1e-7;
                static const std::vector<std::array<double, 5>> tests{
                    // pole,  nf, alpha_s,   MSbar-ref
                    std::array<double, 5>{ { 172.0, 5.0, 0.10, 162.6637798 } }, std::array<double, 5>{ { 170.0, 5.0, 0.10, 160.7723405 } },
                    std::array<double, 5>{ { 168.0, 5.0, 0.10, 158.8809012 } }, std::array<double, 5>{ { 4.9, 4.0, 0.22, 4.027463462 } },
                    std::array<double, 5>{ { 4.8, 4.0, 0.22, 3.94527033 } },    std::array<double, 5>{ { 4.7, 4.0, 0.22, 3.863077198 } },
                };

                for (const auto & test : tests)
                {
                    double m_q_pole_input = test[0], nf = test[1], alpha_s = test[2], m_q_msbar_ref = test[3];
                    double m_q_msbar = QCD::m_q_msbar(m_q_pole_input, alpha_s, nf);

                    TEST_CHECK_RELATIVE_ERROR(m_q_msbar, m_q_msbar_ref, eps);
                }
            }

            // m_q_pole(m_q_msbar) at orders 1 to 3
            {
                static const double eps = 1e-15; // exact to float precision
                TEST_CHECK_NEARLY_EQUAL(QCD::m_q_pole(4.0, 0.22, 5.0, 0), 4.0, eps);
                TEST_CHECK_NEARLY_EQUAL(QCD::m_q_pole(4.0, 0.22, 5.0, 1), 4.373483599788981, eps);
                TEST_CHECK_NEARLY_EQUAL(QCD::m_q_pole(4.0, 0.22, 5.0, 2), 4.535117636490992, eps);
                TEST_CHECK_NEARLY_EQUAL(QCD::m_q_pole(4.0, 0.22, 5.0, 3), 4.636150134920265, eps);
            }

            // m_b^kin(m_b^MSbar) with charm-mass effects at orders 0 to 3; order 3 agrees with RunDec's mMS2mKIN (case B)
            {
                static const double                              eps = 1e-14;
                static const std::vector<std::array<double, 10>> tests{
                    // m_b,  alpha_s^(4),         mu_s,  m_c,   mu_c, mu,   order 0, order 1,           order 2,           order 3
                    // cf. [FSS:2020A], Sec. 6.2: 4163 + 258.5 + 77.8 + 26.4 MeV
                    std::array<double, 10>{ { 4.163, 0.22478302608629339, 4.163, 0.993, 3.0, 1.0, 4.163, 4.421494499311975, 4.499261499381152, 4.525650502409039 } },
                    std::array<double, 10>{ { 4.196, 0.22462769252824447, 4.196, 0.989, 3.0, 0.75, 4.196, 4.494300388979696, 4.597163385002141, 4.639019967069426 } },
                    std::array<double, 10>{ { 4.196, 0.22462769252824447, 4.196, 0.989, 3.0, 1.0, 4.196, 4.457551975500204, 4.536504989563608, 4.563406982791326 } },
                    std::array<double, 10>{ { 4.196, 0.22462769252824447, 4.196, 0.989, 3.0, 1.25, 4.196, 4.419383534708142, 4.476719880960571, 4.492434294045295 } },
                    std::array<double, 10>{ { 4.6, 0.2535, 3.0, 0.989, 2.0, 1.0, 4.6, 4.622443798192167, 4.656595938119874, 4.677602368042116 } },
                };

                for (const auto & t : tests)
                {
                    for (unsigned order = 0; order < 4; ++order)
                    {
                        TEST_CHECK_RELATIVE_ERROR(QCD::m_b_kin_with_charm(t[0], t[1], t[2], t[3], t[4], t[5], order), t[6 + order], eps);
                    }
                }
            }

            // Safety check: higher-than-implemented loop order throws error
            {
                const constexpr unsigned int zero_loop_order        = 0;
                const constexpr unsigned int higher_loop_order      = 4;
                const constexpr unsigned int even_higher_loop_order = 5;

                TEST_CHECK_THROWS(InternalError, QCD::m_q_pole(4.0, 0.22, 5.0, higher_loop_order));
                TEST_CHECK_THROWS(InternalError, QCD::alpha_s(4.0, 0.22, 2.0, QCD::beta_function_nf_4, zero_loop_order));
                TEST_CHECK_THROWS(InternalError, QCD::alpha_s(4.0, 0.22, 2.0, QCD::beta_function_nf_4, even_higher_loop_order));
                TEST_CHECK_THROWS(InternalError, QCD::alpha_s_decouple_si(0.22, 4.2, 4.18, 4.0, zero_loop_order));
                TEST_CHECK_THROWS(InternalError, QCD::alpha_s_decouple_si(0.22, 4.2, 4.18, 4.0, even_higher_loop_order));
                TEST_CHECK_THROWS(InternalError, QCD::alpha_s_recouple_os(0.11, 170.0, 172.5, 5.0, zero_loop_order));
                TEST_CHECK_THROWS(InternalError, QCD::alpha_s_recouple_os(0.11, 170.0, 172.5, 5.0, even_higher_loop_order));
                TEST_CHECK_THROWS(InternalError, QCD::m_b_kin_with_charm(4.18, 0.22, 4.18, 0.99, 3.0, 1.0, higher_loop_order));
            }
        }
} qcd_masses_test;
