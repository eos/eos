/* vim: set sw=4 sts=4 et foldmethod=syntax : */

/*
 * Copyright (c) 2010-2026 Danny van Dyk
 * Copyright (c) 2026 Dominik Suelmann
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

#include <eos/models/model.hh>
#include <eos/models/standard-model.hh>

#include <test/test.hh>

#include <cmath>

using namespace test;
using namespace eos;

Parameters
reference_parameters()
{
    Parameters result           = Parameters::Defaults();
    result["QCD::alpha_s(MZ)"]  = 0.117620;
    result["QCD::mu_t"]         = 170.0;
    result["QCD::mu_b"]         = 4.2;
    result["QCD::mu_c"]         = 1.2;
    result["mass::t(pole)"]     = 173.3;
    result["mass::b(MSbar)"]    = 4.2;
    result["mass::c"]           = 1.27;
    result["mass::s(2GeV)"]     = 0.101;
    result["mass::d(2GeV)"]     = 0.0048;
    result["mass::u(2GeV)"]     = 0.0032;
    result["mass::W"]           = 80.398;
    result["mass::Z"]           = 91.1876;
    result["GSW::sin^2(theta)"] = 0.23116;
    result["CKM::A"]            = 0.812;
    result["CKM::lambda"]       = 0.22543;
    result["CKM::rhobar"]       = 0.144;
    result["CKM::etabar"]       = 0.342;
    // WET sectors
    result["sbsb::mu"]          = 4.2;
    result["sbcu::mu_0"]        = 80.0;
    result["sbcu::mu"]          = 4.2;
    result["dbcu::mu_0"]        = 80.0;
    result["dbcu::mu"]          = 4.2;

    return result;
}

class MakeTest : public TestCase
{
    public:
        MakeTest() :
            TestCase("sm_make_test")
        {
        }

        virtual void
        run() const
        {
            try
            {
                std::shared_ptr<Model> m = Model::make("SM"_ov, reference_parameters(), Options());
            }
            catch (NoSuchModelError &)
            {
                TEST_CHECK_FAILED("Model::make does not know the model 'SM'");
            }
            catch (...)
            {
                TEST_CHECK_FAILED("Unknown Exception while making 'SM'");
            }
        }
} sm_make_test;

class AlphaSTest : public TestCase
{
    public:
        AlphaSTest() :
            TestCase("sm_alpha_s_test")
        {
        }

        virtual void
        run() const
        {
            static const double eps = 1e-6;

            StandardModel model(reference_parameters());

            // The input value is reproduced at mu = m_Z
            TEST_CHECK_RELATIVE_ERROR(model.alpha_s(91.1876), 0.117620, 1e-14);

            // Data in agreement with RunDec, cf. [CKS:2000A]
            TEST_CHECK_NEARLY_EQUAL(model.alpha_s(120.0), 0.11295209, eps);
            TEST_CHECK_NEARLY_EQUAL(model.alpha_s(80.403), 0.11989475, eps);
            TEST_CHECK_NEARLY_EQUAL(model.alpha_s(80.0), 0.11998744, eps);
            TEST_CHECK_NEARLY_EQUAL(model.alpha_s(40.0), 0.1343585, eps);
            TEST_CHECK_NEARLY_EQUAL(model.alpha_s(20.0), 0.15278785, eps);
            TEST_CHECK_NEARLY_EQUAL(model.alpha_s(10.0), 0.17734227, eps);
            TEST_CHECK_NEARLY_EQUAL(model.alpha_s(9.6), 0.17904734, eps);
            TEST_CHECK_NEARLY_EQUAL(model.alpha_s(4.8), 0.21431235, eps);
            TEST_CHECK_NEARLY_EQUAL(model.alpha_s(4.45), 0.2190713, eps);
            TEST_CHECK_NEARLY_EQUAL(model.alpha_s(4.2), 0.22285807, eps);
            TEST_CHECK_NEARLY_EQUAL(model.alpha_s(3.0), 0.2516336, eps);
            TEST_CHECK_NEARLY_EQUAL(model.alpha_s(2.4), 0.27541022, eps);
            TEST_CHECK_NEARLY_EQUAL(model.alpha_s(2.0), 0.29884445, eps);
            TEST_CHECK_NEARLY_EQUAL(model.alpha_s(1.2), 0.39736985, eps);
            TEST_CHECK_NEARLY_EQUAL(model.alpha_s(1.0), 0.46868345, eps);
            TEST_CHECK_NEARLY_EQUAL(model.alpha_s(0.7), 0.77072201, eps);
            TEST_CHECK_NEARLY_EQUAL(model.alpha_s(0.6), 1.45699433, eps);
            TEST_CHECK_THROWS(InternalError, model.alpha_s(0.5));

            // fixed number of flavors; agrees with alpha_s(mu) in the natural ranges
            TEST_CHECK_EQUAL(model.alpha_s(200.0, 6), model.alpha_s(200.0));
            TEST_CHECK_EQUAL(model.alpha_s(91.1876, 5), model.alpha_s(91.1876));
            TEST_CHECK_EQUAL(model.alpha_s(3.0, 4), model.alpha_s(3.0));
            TEST_CHECK_EQUAL(model.alpha_s(1.0, 3), model.alpha_s(1.0));

            // fixed number of flavors outside the natural ranges; RunDec's AlphasExact, DecAsDownSI and DecAsUpOS, cf. [CKS:2000A]
            TEST_CHECK_RELATIVE_ERROR(model.alpha_s(91.1876, 6), 0.1165637734708808, 1e-8);
            TEST_CHECK_RELATIVE_ERROR(model.alpha_s(200.0, 5), 0.1052051159219368, 1e-8);
            TEST_CHECK_RELATIVE_ERROR(model.alpha_s(1.0, 5), 0.4013994236192882, 1e-8);
            TEST_CHECK_RELATIVE_ERROR(model.alpha_s(91.1876, 4), 0.1121873173436126, 1e-8);
            TEST_CHECK_RELATIVE_ERROR(model.alpha_s(4.563, 4), 0.2170743122328519, 1e-8);
            TEST_CHECK_RELATIVE_ERROR(model.alpha_s(1.0, 4), 0.4541393039430079, 1e-8);
            TEST_CHECK_RELATIVE_ERROR(model.alpha_s(4.2, 3), 0.2136985469223733, 1e-8);
            TEST_CHECK_RELATIVE_ERROR(model.alpha_s(1.5, 3), 0.3433055497766984, 1e-8);
            TEST_CHECK_THROWS(InternalError, model.alpha_s(4.2, 2));
            TEST_CHECK_THROWS(InternalError, model.alpha_s(4.2, 7));
            TEST_CHECK_THROWS(InternalError, model.alpha_s(0.5, 4));
        }
} sm_alpha_s_test;

class TMassesTest : public TestCase
{
    public:
        TMassesTest() :
            TestCase("sm_t_masses_test")
        {
        }

        virtual void
        run() const
        {
            static const double eps = 1e-5;

            StandardModel model(reference_parameters());

            TEST_CHECK_RELATIVE_ERROR(model.m_t_msbar(120.0), 167.830448, eps);
            TEST_CHECK_RELATIVE_ERROR(model.m_t_msbar(80.0), 173.683862, eps);
        }
} sm_t_masses_test;

class BMassesTest : public TestCase
{
    public:
        BMassesTest() :
            TestCase("sm_b_masses_test")
        {
        }

        virtual void
        run() const
        {
            static const double eps = 1e-5;

            Parameters    p = reference_parameters();
            StandardModel model(p);

            TEST_CHECK_NEARLY_EQUAL(model.m_b_msbar(9.6), 3.68113877, eps);
            TEST_CHECK_NEARLY_EQUAL(model.m_b_msbar(4.8), 4.10095742, eps);
            TEST_CHECK_NEARLY_EQUAL(model.m_b_msbar(4.2), 4.20000, eps);
            TEST_CHECK_NEARLY_EQUAL(model.m_b_msbar(2.4), 4.73708209, eps);

            TEST_CHECK_NEARLY_EQUAL(model.m_b_pole(), 4.93613, 1e-3); // Precision is hard-limited in fixed-point routine

            TEST_CHECK_NEARLY_EQUAL(model.m_b_ps(1.0), 4.62138295, eps);
            TEST_CHECK_NEARLY_EQUAL(model.m_b_ps(1.5), 4.55202506, eps);
            TEST_CHECK_NEARLY_EQUAL(model.m_b_ps(2.0), 4.48742642, eps);

            TEST_CHECK_NEARLY_EQUAL(model.m_b_kin(0.75), 4.63232536, eps);
            TEST_CHECK_NEARLY_EQUAL(model.m_b_kin(1.00), 4.56010896, eps);
            TEST_CHECK_NEARLY_EQUAL(model.m_b_kin(1.25), 4.49124452, eps);
            TEST_CHECK_NEARLY_EQUAL(model.m_b_kin(1.50), 4.42464444, eps);

            // RunDec's mMS2mKIN, scheme B, from m_b(m_b), alpha_s^(4)(m_b) and m_c(3 GeV)
            TEST_CHECK_RELATIVE_ERROR(model.m_b_kin_with_charm(0.75), 4.639314251861035, 1e-8);
            TEST_CHECK_RELATIVE_ERROR(model.m_b_kin_with_charm(1.00), 4.564576082171510, 1e-8);
            TEST_CHECK_RELATIVE_ERROR(model.m_b_kin_with_charm(1.25), 4.494381304041534, 1e-8);
        }
} sm_b_masses_test;

class CMassesTest : public TestCase
{
    public:
        CMassesTest() :
            TestCase("sm_c_masses_test")
        {
        }

        virtual void
        run() const
        {
            static const double eps = 1e-6;

            Parameters    p = reference_parameters();
            StandardModel model(p);

            TEST_CHECK_NEARLY_EQUAL(model.m_c_msbar(4.8), 0.90106667, eps);
            TEST_CHECK_NEARLY_EQUAL(model.m_c_msbar(4.2), 0.92282841, eps);
            TEST_CHECK_NEARLY_EQUAL(model.m_c_msbar(1.27), 1.270000, eps);

            TEST_CHECK_NEARLY_EQUAL(model.m_c_pole(), 1.94345035, eps);

            TEST_CHECK_NEARLY_EQUAL(model.m_c_kin(0.75), 1.20757081, eps);
            TEST_CHECK_NEARLY_EQUAL(model.m_c_kin(1.00), 1.06864415, eps);
            TEST_CHECK_NEARLY_EQUAL(model.m_c_kin(1.25), 0.94295769, eps);
            TEST_CHECK_NEARLY_EQUAL(model.m_c_kin(1.50), 0.82707036, eps);
        }
} sm_c_masses_test;

class SMassesTest : public TestCase
{
    public:
        SMassesTest() :
            TestCase("sm_s_masses_test")
        {
        }

        virtual void
        run() const
        {
            static const double eps = 1e-6;

            Parameters    p = reference_parameters();
            StandardModel model(p);

            TEST_CHECK_NEARLY_EQUAL(model.m_s_msbar(1.0), 0.13231858, eps);
            TEST_CHECK_NEARLY_EQUAL(model.m_s_msbar(1.7), 0.1059589, eps);
            TEST_CHECK_NEARLY_EQUAL(model.m_s_msbar(2.0), 0.101000, eps);
            TEST_CHECK_NEARLY_EQUAL(model.m_s_msbar(4.2), 0.08535701, eps);
            TEST_CHECK_NEARLY_EQUAL(model.m_s_msbar(4.8), 0.08334416, eps);
        }
} sm_s_masses_test;

class UDMassesTest : public TestCase
{
    public:
        UDMassesTest() :
            TestCase("sm_ud_masses_test")
        {
        }

        virtual void
        run() const
        {
            static const double eps = 1e-6;

            Parameters    p = reference_parameters();
            StandardModel model(p);

            TEST_CHECK_NEARLY_EQUAL(model.m_ud_msbar(1.0), 0.01048068, eps);
            TEST_CHECK_NEARLY_EQUAL(model.m_ud_msbar(2.0), 0.008000, eps);
            TEST_CHECK_NEARLY_EQUAL(model.m_ud_msbar(3.0), 0.0072383, eps);
            TEST_CHECK_NEARLY_EQUAL(model.m_ud_msbar(4.0), 0.00682376, eps);
            TEST_CHECK_NEARLY_EQUAL(model.m_ud_msbar(5.0), 0.00655502, eps);
        }
} sm_ud_masses_test;

class CKMElementsTest : public TestCase
{
    public:
        CKMElementsTest() :
            TestCase("ckm_elements_test")
        {
        }

        virtual void
        run() const
        {
            static const double eps = 1e-8;

            // central values
            {
                Parameters    parameters = reference_parameters();
                StandardModel model(parameters);

                // values
                TEST_CHECK_NEARLY_EQUAL(real(model.ckm_ud()), +0.974253267, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(model.ckm_ud()), +0.000000000, eps);
                TEST_CHECK_NEARLY_EQUAL(abs(model.ckm_ud()), +0.97425, 1e-5);

                TEST_CHECK_NEARLY_EQUAL(real(model.ckm_us()), +0.225428590, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(model.ckm_us()), +0.000000000, eps);
                TEST_CHECK_NEARLY_EQUAL(abs(model.ckm_us()), +0.22543, 1e-5);

                TEST_CHECK_NEARLY_EQUAL(real(model.ckm_ub()), +0.001372189, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(model.ckm_ub()), -0.003264270, eps);
                TEST_CHECK_NEARLY_EQUAL(abs(model.ckm_ub()), +0.00354, 1e-5);

                TEST_CHECK_NEARLY_EQUAL(real(model.ckm_cd()), -0.225293255, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(model.ckm_cd()), -0.000131277, eps);
                TEST_CHECK_NEARLY_EQUAL(abs(model.ckm_cd()), +0.22529, 1e-5);

                TEST_CHECK_NEARLY_EQUAL(real(model.ckm_cs()), +0.973416767, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(model.ckm_cs()), -0.000030365, eps);
                TEST_CHECK_NEARLY_EQUAL(abs(model.ckm_cs()), +0.97342, 1e-5);

                TEST_CHECK_NEARLY_EQUAL(real(model.ckm_cb()), +0.041264513, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(model.ckm_cb()), +0.000000000, eps);
                TEST_CHECK_NEARLY_EQUAL(abs(model.ckm_cb()), +0.04126, 1e-5);

                TEST_CHECK_NEARLY_EQUAL(real(model.ckm_td()), +0.007966605, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(model.ckm_td()), -0.003177489, eps);
                TEST_CHECK_NEARLY_EQUAL(abs(model.ckm_td()), +0.00858, 1e-5);

                TEST_CHECK_NEARLY_EQUAL(real(model.ckm_ts()), -0.040511671, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(model.ckm_ts()), -0.000735237, eps);
                TEST_CHECK_NEARLY_EQUAL(abs(model.ckm_ts()), +0.04052, 1e-5);

                TEST_CHECK_NEARLY_EQUAL(real(model.ckm_tb()), +0.999141977, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(model.ckm_tb()), +0.000000000, eps);
                TEST_CHECK_NEARLY_EQUAL(abs(model.ckm_tb()), +0.999141, 1e-6);

                // angles
                double alpha = arg(-1.0 * model.ckm_td() * conj(model.ckm_tb()) / model.ckm_ud() / conj(model.ckm_ub()));
                TEST_CHECK_NEARLY_EQUAL(alpha, +1.589220699, eps);
                TEST_CHECK_NEARLY_EQUAL(std::sin(2.0 * alpha), -0.036840406, eps);

                double beta = arg(-1.0 * model.ckm_cd() * conj(model.ckm_cb()) / model.ckm_td() / conj(model.ckm_tb()));
                TEST_CHECK_NEARLY_EQUAL(beta, +0.380098271, eps);
                TEST_CHECK_NEARLY_EQUAL(std::sin(2.0 * beta), +0.689063892, eps);

                double gamma = arg(-1.0 * model.ckm_ud() * conj(model.ckm_ub()) / model.ckm_cd() / conj(model.ckm_cb()));
                TEST_CHECK_NEARLY_EQUAL(gamma, +1.172273683, eps);
                TEST_CHECK_NEARLY_EQUAL(std::abs(std::sin(2.0 * beta + gamma)), +0.935305841, eps);

                complex<double> lambda_t = model.ckm_tb() * conj(model.ckm_ts());
                TEST_CHECK_NEARLY_EQUAL(std::abs(lambda_t), +0.040483577, eps);
                complex<double> lambda_c = model.ckm_cb() * conj(model.ckm_cs());
                TEST_CHECK_NEARLY_EQUAL(std::abs(lambda_c), +0.040167570, eps);
                complex<double> lambda_u = model.ckm_ub() * conj(model.ckm_us());
                TEST_CHECK_NEARLY_EQUAL(std::abs(lambda_u), +0.000798232, eps);

                // unitarity
                TEST_CHECK_NEARLY_EQUAL(real(lambda_t + lambda_c + lambda_u), -1.131956683e-8, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(lambda_t + lambda_c + lambda_u), +0.0, eps);
            }
        }
} ckm_elements_test;

class WilsonCoefficientsBToSTest : public TestCase
{
    public:
        WilsonCoefficientsBToSTest() :
            TestCase("wilson_coefficients_b_to_s_test")
        {
        }

        virtual void
        run() const
        {
            /* Test for 5 active flavors, evolving from mu_0c = 80, mu_0t = 120 to mu = 4.350516515 */
            {
                static const double eps = 1e-4;
                static const double mu  = 4.350516515; // Stems from older, lower-order calculations of alpha_s

                Parameters parameters = reference_parameters();
                parameters["sb::mu"]  = mu;
                StandardModel model(parameters);

                TEST_CHECK_NEARLY_EQUAL(model.alpha_s(mu), +0.2205358416, eps);

                WilsonCoefficients<BToS> wc = model.wilson_coefficients_b_to_s(mu, LeptonFlavor::muon, false);
                TEST_CHECK_RELATIVE_ERROR(real(wc.c1()), -0.278439376, eps);
                TEST_CHECK_RELATIVE_ERROR(real(wc.c2()), +1.009683640, eps);
                TEST_CHECK_RELATIVE_ERROR(real(wc.c3()), -0.0057348175, eps);
                TEST_CHECK_RELATIVE_ERROR(real(wc.c4()), -0.08362068, eps);
                TEST_CHECK_RELATIVE_ERROR(real(wc.c5()), +0.00039843734, eps);
                TEST_CHECK_RELATIVE_ERROR(real(wc.c6()), +0.00106283023, eps);
                TEST_CHECK_RELATIVE_ERROR(real(wc.c7()), -0.334079673, eps);
                TEST_CHECK_RELATIVE_ERROR(real(wc.c8()), -0.180751801, eps);
                TEST_CHECK_RELATIVE_ERROR(real(wc.c9()), +4.254071605, eps);
                TEST_CHECK_RELATIVE_ERROR(real(wc.c10()), -4.161484385, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c1()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c2()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c3()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c4()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c5()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c6()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c7()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c8()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c9()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c10()), +0.0, eps);
            }

            /* Test for 5 active flavors, evolving from mu_0c = 80, mu_0t = 120 to mu = 4.2 */
            {
                static const double eps = 1e-4;
                static const double mu  = 4.2; // approximate m_b(m_b) MSbar mass

                Parameters    parameters = reference_parameters();
                StandardModel model(parameters);

                TEST_CHECK_NEARLY_EQUAL(model.alpha_s(mu), +0.2228580718, eps);

                WilsonCoefficients<BToS> wc = model.wilson_coefficients_b_to_s(mu, LeptonFlavor::muon, false);
                TEST_CHECK_RELATIVE_ERROR(real(wc.c1()), -0.286260093, eps);
                TEST_CHECK_RELATIVE_ERROR(real(wc.c2()), +1.01013250, eps);
                TEST_CHECK_RELATIVE_ERROR(real(wc.c3()), -0.0059630736, eps);
                TEST_CHECK_RELATIVE_ERROR(real(wc.c4()), -0.08559339, eps);
                TEST_CHECK_RELATIVE_ERROR(real(wc.c5()), +0.00041507001, eps);
                TEST_CHECK_RELATIVE_ERROR(real(wc.c6()), +0.00111421535, eps);
                TEST_CHECK_RELATIVE_ERROR(real(wc.c7()), -0.33580836, eps);
                TEST_CHECK_RELATIVE_ERROR(real(wc.c8()), -0.181843017, eps);
                TEST_CHECK_RELATIVE_ERROR(real(wc.c9()), +4.27171566, eps);
                TEST_CHECK_RELATIVE_ERROR(real(wc.c10()), -4.16148438, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c1()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c2()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c3()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c4()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c5()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c6()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c7()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c8()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c9()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c10()), +0.0, eps);
            }

            /* Test for equality between SM Wilson coefficients and default parameter values */
            {
                // Do NOT use the reference parameters here!
                static const double eps = 1e-4;
                static const double mu  = 4.2; // approximate m_b(m_b) MSbar mass

                Parameters parameters = Parameters::Defaults();
                parameters["sb::mu"]  = mu;
                StandardModel model(parameters);

                TEST_CHECK_NEARLY_EQUAL(model.alpha_s(mu), +0.2258140889, eps);

                WilsonCoefficients<BToS> wc = model.wilson_coefficients_b_to_s(mu, LeptonFlavor::muon, false);
                TEST_CHECK_RELATIVE_ERROR(parameters["b->s::c1"], real(wc.c1()), eps);
                TEST_CHECK_RELATIVE_ERROR(parameters["b->s::c2"], real(wc.c2()), eps);
                TEST_CHECK_RELATIVE_ERROR(parameters["b->s::c3"], real(wc.c3()), eps);
                TEST_CHECK_RELATIVE_ERROR(parameters["b->s::c4"], real(wc.c4()), eps);
                TEST_CHECK_RELATIVE_ERROR(parameters["b->s::c5"], real(wc.c5()), eps);
                TEST_CHECK_RELATIVE_ERROR(parameters["b->s::c6"], real(wc.c6()), eps);
                TEST_CHECK_RELATIVE_ERROR(parameters["b->s::Re{c7}"], real(wc.c7()), eps);
                TEST_CHECK_RELATIVE_ERROR(parameters["b->s::c8"], real(wc.c8()), eps);
                TEST_CHECK_RELATIVE_ERROR(parameters["b->smumu::Re{c9}"], real(wc.c9()), eps);
                TEST_CHECK_RELATIVE_ERROR(parameters["b->smumu::Re{c10}"], real(wc.c10()), eps);

                TEST_CHECK_NEARLY_EQUAL(parameters["b->s::Im{c7}"], imag(wc.c7()), eps);
                TEST_CHECK_NEARLY_EQUAL(parameters["b->smumu::Im{c9}"], imag(wc.c9()), eps);
                TEST_CHECK_NEARLY_EQUAL(parameters["b->smumu::Im{c10}"], imag(wc.c10()), eps);
            }

            /* alpha_s with 5 active flavors, also below mu_b */
            {
                StandardModel model(reference_parameters());

                TEST_CHECK_RELATIVE_ERROR(model.wilson_coefficients_b_to_s(3.0, LeptonFlavor::muon, false)._alpha_s, model.alpha_s(3.0, 5), 1e-14);
                TEST_CHECK_RELATIVE_ERROR(model.wilson_coefficients_b_to_s(4.8, LeptonFlavor::muon, false)._alpha_s, model.alpha_s(4.8), 1e-14);
            }
        }
} wilson_coefficients_b_to_s_test;

class WilsonCoefficientsUCTest : public TestCase
{
    public:
        WilsonCoefficientsUCTest() :
            TestCase("wilson_coefficients_uc_test")
        {
        }

        virtual void
        run() const
        {
            /* Test for 5 active flavors, evolving from mu_0 = 80.398 to mu = 80.398 */
            {
                static const double eps = 1e-5;
                static const double mu  = 80.398;

                Parameters parameters  = reference_parameters();
                parameters["uc::mu"]   = mu;
                parameters["uc::mu_0"] = mu;
                parameters["uc::mu_b"] = 0.0;
                StandardModel model(parameters);

                WilsonCoefficients<wc::UC> wc = model.wilson_coefficients_uc(LeptonFlavor::muon, false);
                TEST_CHECK_RELATIVE_ERROR(real(wc.c1()), +0.1582390063, eps);
                TEST_CHECK_RELATIVE_ERROR(real(wc.c2()), +1.001840898, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c3()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c4()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c5()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c6()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c7()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c8()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c9()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c10()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c1()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c2()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c3()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c4()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c5()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c6()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c7()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c8()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c9()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c10()), +0.0, eps);
            }

            /* Test for 5 active flavors, evolving from mu_0 = 80.398 to mu = 4.18 */
            {
                static const double eps = 1e-5;
                static const double mu  = 4.18;

                Parameters parameters  = reference_parameters();
                parameters["uc::mu"]   = mu;
                parameters["uc::mu_0"] = 80.398;
                parameters["uc::mu_b"] = 0.0;
                StandardModel model(parameters);

                WilsonCoefficients<wc::UC> wc = model.wilson_coefficients_uc(LeptonFlavor::muon, false);
                TEST_CHECK_RELATIVE_ERROR(real(wc.c1()), -0.2873439269, eps);
                TEST_CHECK_RELATIVE_ERROR(real(wc.c2()), +1.010106808, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c3()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c4()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c5()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c6()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c7()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c8()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c9()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c10()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c1()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c2()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c3()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c4()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c5()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c6()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c7()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c8()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c9()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c10()), +0.0, eps);
            }

            /* Test matching from 5 active flavors to 4 active flavors, evolving from mu_0 = 80.398 to mu = 4.18 */
            {
                static const double eps = 1e-5;
                static const double mu  = 4.18;

                Parameters parameters  = reference_parameters();
                parameters["uc::mu"]   = mu;
                parameters["uc::mu_0"] = 80.398;
                parameters["uc::mu_b"] = mu;
                StandardModel model(parameters);

                WilsonCoefficients<wc::UC> wc = model.wilson_coefficients_uc(LeptonFlavor::muon, false);
                TEST_CHECK_RELATIVE_ERROR(real(wc.c1()), -0.2882541456, eps);
                TEST_CHECK_RELATIVE_ERROR(real(wc.c2()), +1.010219426, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c3()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c4()), -0.01336248198, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c5()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c6()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c7()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c8()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c9()) * wc._alpha_s / (4.0 * M_PI), -0.001262659765, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c10()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c1()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c2()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c3()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c4()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c5()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c6()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c7()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c8()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c9()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c10()), +0.0, eps);
            }

            /* Test for 4 active flavors, evolving from mu_0 = 80.398 to mu = 2 */
            {
                static const double eps = 1e-5;
                static const double mu  = 1.275;

                Parameters parameters  = reference_parameters();
                parameters["uc::mu"]   = mu;
                parameters["uc::mu_0"] = 80.398;
                parameters["uc::mu_b"] = 4.18;
                StandardModel model(parameters);

                TEST_CHECK_NEARLY_EQUAL(model.alpha_s(mu), +0.3819149620955742, eps);

                WilsonCoefficients<wc::UC> wc = model.wilson_coefficients_uc(LeptonFlavor::muon, false);
                TEST_CHECK_RELATIVE_ERROR(real(wc.c1()), -0.6410056166, eps);
                TEST_CHECK_RELATIVE_ERROR(real(wc.c2()), +1.035053683, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c3()), -0.008428849428, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c4()), -0.09566609371, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c5()), +0.0005107304748, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c6()), +0.0009206347855, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c7()) * wc._alpha_s / (4.0 * M_PI), +0.00380937457, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c8()) * wc._alpha_s / (4.0 * M_PI), -0.002391400329, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c9()) * wc._alpha_s / (4.0 * M_PI), -0.01337941182, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c7()), +0.1253427084, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c8()), -0.07868603841, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c9()), -0.4402328206, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c10()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c1()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c2()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c3()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c4()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c5()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c6()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c7()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c8()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c9()), +0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c10()), +0.0, eps);
            }

            /* Test for equality between SM Wilson coefficients and default parameter values */
            {
                // Do NOT use the reference parameters here!
                static const double eps = 1e-8;

                Parameters    parameters = Parameters::Defaults();
                StandardModel model(parameters);

                for (const auto & [lepton_flavor, prefix] : {
                         std::pair{ LeptonFlavor::electron,   "ucee" },
                         std::pair{     LeptonFlavor::muon, "ucmumu" }
                })
                {
                    WilsonCoefficients<wc::UC> wc = model.wilson_coefficients_uc(lepton_flavor, false);
                    TEST_CHECK_RELATIVE_ERROR(parameters["uc::Re{c1}"], real(wc.c1()), eps);
                    TEST_CHECK_RELATIVE_ERROR(parameters["uc::Re{c2}"], real(wc.c2()), eps);
                    TEST_CHECK_RELATIVE_ERROR(parameters["uc::Re{c3}"], real(wc.c3()), eps);
                    TEST_CHECK_RELATIVE_ERROR(parameters["uc::Re{c4}"], real(wc.c4()), eps);
                    TEST_CHECK_RELATIVE_ERROR(parameters["uc::Re{c5}"], real(wc.c5()), eps);
                    TEST_CHECK_RELATIVE_ERROR(parameters["uc::Re{c6}"], real(wc.c6()), eps);
                    TEST_CHECK_RELATIVE_ERROR(parameters["uc::Re{c7}"], real(wc.c7()), eps);
                    TEST_CHECK_RELATIVE_ERROR(parameters["uc::Re{c8}"], real(wc.c8()), eps);
                    TEST_CHECK_RELATIVE_ERROR(parameters[std::string(prefix) + "::Re{c9}"], real(wc.c9()), eps);
                    TEST_CHECK_NEARLY_EQUAL(parameters[std::string(prefix) + "::Re{c10}"], real(wc.c10()), eps);
                }
            }
        }
} wilson_coefficients_c_to_u_test;

class WilsonCoefficientsUSLNUTest : public TestCase
{
    public:
        WilsonCoefficientsUSLNUTest() :
            TestCase("wilson_coefficients_uslnu_test")
        {
        }

        virtual void
        run() const
        {
            {
                static const double eps = 1e-8;

                Parameters    parameters = reference_parameters(); // set scale usmunumu::mu
                StandardModel model(parameters);

                WilsonCoefficients<ChargedCurrent> wc = model.wet_uslnu(LeptonFlavor::muon, false);
                TEST_CHECK_NEARLY_EQUAL(real(wc.cvl()), +1.009653, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.cvl()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.cvr()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.cvr()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.csl()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.csl()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.csr()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.csr()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.ct()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.ct()), 0.0, eps);
            }
        }
} wilson_coefficients_uslnu_test;

class WilsonCoefficientsSBSBTest : public TestCase
{
    public:
        WilsonCoefficientsSBSBTest() :
            TestCase("wilson_coefficients_sbsb_test")
        {
        }

        virtual void
        run() const
        {
            /* Test for 5 active flavors, evolving from mu_0 = 120 GeV to mu = 4.2 GeV */
            {
                static const double eps = 1e-8;

                Parameters    parameters = reference_parameters(); // set scale sbsb::mu
                StandardModel model(parameters);

                WilsonCoefficients<wc::SBSB> wc = model.wet_sbsb();
                TEST_CHECK_NEARLY_EQUAL(real(wc.c1()), +0.0013142456, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c1()), 0.000000000, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c2()), 0.000000000, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c2()), 0.000000000, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c3()), 0.000000000, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c3()), 0.000000000, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c4()), 0.000000000, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c4()), 0.000000000, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c5()), 0.000000000, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c5()), 0.000000000, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c1p()), 0.000000000, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c1p()), 0.000000000, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c2p()), 0.000000000, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c2p()), 0.000000000, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c3p()), 0.000000000, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c3p()), 0.000000000, eps);
            }
        }
} wilson_coefficients_sbsb_test;

class WilsonCoefficientsSBNuNuTest : public TestCase
{
    public:
        WilsonCoefficientsSBNuNuTest() :
            TestCase("wilson_coefficients_sbnunu_test")
        {
        }

        virtual void
        run() const
        {
            /* Test for 5 active flavors, evolving from mu_0 = 120 GeV to mu = 4.2 GeV */
            {
                static const double eps = 1e-8;

                Parameters    parameters = reference_parameters(); // set scale sbnunu::mu
                StandardModel model(parameters);

                WilsonCoefficients<wc::SBNuNu> wc = model.wet_sbnunu(false);
                TEST_CHECK_NEARLY_EQUAL(real(wc.cVL()), 6.6069263901, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.cVL()), 0.000000000, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.cVR()), 0.000000000, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.cVR()), 0.000000000, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.cSL()), 0.000000000, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.cSL()), 0.000000000, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.cSR()), 0.000000000, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.cSR()), 0.000000000, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.cTL()), 0.000000000, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.cTL()), 0.000000000, eps);
            }
        }
} wilson_coefficients_sbnunu_test;

class WilsonCoefficientsSBCUTest : public TestCase
{
    public:
        WilsonCoefficientsSBCUTest() :
            TestCase("wilson_coefficients_sbcu_test")
        {
        }

        virtual void
        run() const
        {
            /* Test for 5 active flavors, evolving from mu_0 = 80 GeV to mu = 4.2 GeV */
            {
                static const double eps = 1e-8;

                Parameters    parameters = reference_parameters(); // set scale sbcu::mu
                StandardModel model(parameters);

                TEST_CHECK_NEARLY_EQUAL(model.alpha_s(80.0), 0.11998744, 1e-6);
                TEST_CHECK_NEARLY_EQUAL(model.alpha_s(4.2), 0.22285807, 1e-6);

                WilsonCoefficients<wc::SBCU> wc = model.wet_sbcu(false);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c1()), -0.042000981, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c1()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c2()), -0.89614717, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c2()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c3()), 0.011325034, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c3()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c4()), 0.194427251, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c4()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c5()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c5()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c6()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c6()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c7()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c7()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c8()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c8()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c9()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c9()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c10()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c10()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c1p()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c1p()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c2p()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c2p()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c3p()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c3p()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c4p()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c4p()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c5p()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c5p()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c6p()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c6p()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c7p()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c7p()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c8p()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c8p()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c9p()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c9p()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c10p()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c10p()), 0.0, eps);
            }
        }
} wilson_coefficients_sbcu_test;

class WilsonCoefficientsDBCUTest : public TestCase
{
    public:
        WilsonCoefficientsDBCUTest() :
            TestCase("wilson_coefficients_dbcu_test")
        {
        }

        virtual void
        run() const
        {
            /* Test for 5 active flavors, evolving from mu_0 = 80 GeV to mu = 4.2 GeV */
            {
                static const double eps = 1e-8;

                Parameters    parameters = reference_parameters(); // set scale sbcu::mu
                StandardModel model(parameters);

                TEST_CHECK_NEARLY_EQUAL(model.alpha_s(80.0), 0.11998744, 1e-6);
                TEST_CHECK_NEARLY_EQUAL(model.alpha_s(4.2), 0.22285807, 1e-6);

                WilsonCoefficients<wc::DBCU> wc = model.wet_dbcu(false);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c1()), -0.042000981, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c1()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c2()), -0.89614717, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c2()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c3()), 0.0113250342, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c3()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c4()), 0.1944272505, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c4()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c5()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c5()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c6()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c6()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c7()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c7()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c8()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c8()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c9()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c9()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c10()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c10()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c1p()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c1p()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c2p()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c2p()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c3p()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c3p()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c4p()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c4p()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c5p()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c5p()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c6p()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c6p()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c7p()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c7p()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c8p()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c8p()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c9p()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c9p()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(real(wc.c10p()), 0.0, eps);
                TEST_CHECK_NEARLY_EQUAL(imag(wc.c10p()), 0.0, eps);
            }
        }
} wilson_coefficients_dbcu_test;
