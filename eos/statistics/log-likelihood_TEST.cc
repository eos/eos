/* vim: set sw=4 sts=4 et foldmethod=syntax : */

/*
 * Copyright (c) 2011-2026 Danny van Dyk
 * Copyright (c) 2011      Frederik Beaujean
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

#include <eos/maths/power-of.hh>
#include <eos/statistics/log-likelihood.hh>
#include <eos/statistics/log-posterior_TEST.hh>
#include <eos/statistics/test-statistic-impl.hh>
#include <eos/utils/detector-level-pdf.hh>

#include <test/test-pdfs.hh>
#include <test/test.hh>

#include <gsl/gsl_cdf.h>

#include <algorithm>
#include <cmath>
#include <memory>

using namespace test;
using namespace eos;

namespace eos
{
    class LogLikelihoodTest : public TestCase
    {
        public:
            LogLikelihoodTest() :
                TestCase("log_likelihood_test")
            {
            }

            virtual void
            run() const
            {
                Parameters p = Parameters::Defaults();

                Kinematics k;
                k.declare("s", 15.0);

                static double eps = 1e-14;

                // symmetric gaussian test
                {
                    LogLikelihood llh(p);
                    llh.add(ObservablePtr(new ObservableStub(p, "mass::b(MSbar)", k)), +4.2, +4.3, +4.4);

                    p["mass::b(MSbar)"] = 4.2;
                    TEST_CHECK_NEARLY_EQUAL(llh(), +0.88364655978937656, eps);

                    p["mass::b(MSbar)"] = 4.4;
                    TEST_CHECK_NEARLY_EQUAL(llh(), +0.88364655978937656, eps);
                }

                // asymmetric gaussian
                // values differ at one sigma from mode
                {
                    LogLikelihood llh(p);
                    llh.add(ObservablePtr(new ObservableStub(p, "mass::b(MSbar)", k)), +4.24, +4.25, +4.3);

                    p["mass::b(MSbar)"] = 4.2;
                    TEST_CHECK_NEARLY_EQUAL(llh(), -9.912380635885128, eps);

                    p["mass::b(MSbar)"] = 4.24;
                    TEST_CHECK_NEARLY_EQUAL(llh(), +2.087619364115315, eps);

                    p["mass::b(MSbar)"] = 4.3;
                    TEST_CHECK_NEARLY_EQUAL(llh(), +2.0876193641153127, eps);
                }

                // Multiple test
                // Just the sum of individual log(likelihood) terms
                {
                    LogLikelihood llh(p);
                    llh.add(ObservablePtr(new ObservableStub(p, "mass::b(MSbar)", k)), +4.24, +4.25, +4.30);
                    llh.add(ObservablePtr(new ObservableStub(p, "mass::c", k)), +1.33, +1.82, +1.90);
                    llh.add(ObservablePtr(new ObservableStub(p, "mass::tau", k)), +1.85, +2.00, +2.18);

                    p["mass::b(MSbar)"] = 4.2;
                    p["mass::c"]        = 1.5;
                    p["mass::tau"]      = 2.28;

                    TEST_CHECK_NEARLY_EQUAL(llh(), -10.11630282317536, eps);
                }

                // clone test
                {
                    LogLikelihood llh1(p);
                    llh1.add(ObservablePtr(new ObservableStub(p, "mass::b(MSbar)", k)), +4.2, +4.3, +4.4);

                    p["mass::b(MSbar)"] = 4.2;
                    TEST_CHECK_NEARLY_EQUAL(llh1(), 0.88364655978937656, eps);

                    LogLikelihood llh2 = llh1.clone();
                    TEST_CHECK_EQUAL(llh1(), llh2());

                    // change parameters of ll1, but not of llh2
                    p["mass::b(MSbar)"] = 4.30;
                    TEST_CHECK_NEARLY_EQUAL(llh1(), 1.383646559789377, eps);
                    TEST_CHECK_NEARLY_EQUAL(llh2(), 0.88364655978937656, eps);

                    llh2.parameters()["mass::b(MSbar)"] = 4.60;
                    TEST_CHECK_NEARLY_EQUAL(llh1(), 1.383646559789377, eps);
                    TEST_CHECK_NEARLY_EQUAL(llh2(), -3.116353440210579, eps);
                }

                // iteration
                {
                    std::cout << "FOO" << std::endl;
                    LogLikelihood llh(p);

                    // add blocks manually
                    llh.add(ObservablePtr(new ObservableStub(p, "mass::b(MSbar)", k)), +4.1, +4.2, +4.3);
                    llh.add(ObservablePtr(new ObservableStub(p, "mass::c", k)), +1.15, +1.2, +1.25);

                    // now add a  constraint
                    auto obs = ObservablePtr(new ObservableStub(p, "mass::e", k));
                    llh.add(Constraint("test::electron-mass",
                                       std::vector<ObservablePtr>{ obs },
                                       std::vector<LogLikelihoodBlockPtr>{ LogLikelihoodBlock::LogGamma(llh.observable_cache(), obs, 0.1, 0.11, 0.13, 0.338082, -0.00649023) }));

                    // remember to evaluate likelihood to fill the cache
                    p["mass::b(MSbar)"] = 4.25;
                    p["mass::c"]        = 1.3;
                    p["mass::e"]        = 0.115;
                    llh();

                    // use cached values
                    TEST_CHECK_EQUAL(4.250, llh.observable_cache()[ObservableCache::ObservableId(0)]);
                    TEST_CHECK_EQUAL(1.300, llh.observable_cache()[ObservableCache::ObservableId(1)]);
                    TEST_CHECK_EQUAL(0.115, llh.observable_cache()[ObservableCache::ObservableId(2)]);

                    // check significances
                    auto c = llh.begin();
                    TEST_CHECK_RELATIVE_ERROR((**c->begin_blocks()).significance(), -0.5, eps);
                    ++c;
                    TEST_CHECK_RELATIVE_ERROR((**c->begin_blocks()).significance(), -2, eps);

                    std::string observable_values;
                    auto        cache = llh.observable_cache();
                    for (unsigned i = 0; i < cache.size(); ++i)
                    {
                        auto id            = ObservableCache::ObservableId(i);
                        observable_values += cache.observable(id)->name().str() + " = " + stringify(double(cache[id])) + "; ";
                    }
                    TEST_CHECK_EQUAL_STR("mass::b(MSbar) = 4.25; mass::c = 1.3; mass::e = 0.115; ", observable_values);

                    // check that looping gives proper results as well
                    std::string constraints_significances;
                    for (auto c = llh.begin(), c_end = llh.end(); c != c_end; ++c)
                    {
                        for (auto b = c->begin_blocks(), b_end = c->end_blocks(); b != b_end; ++b)
                        {
                            constraints_significances += c->name().str() + ": " + stringify((**b).significance()) + "; ";
                        }
                    }

                    // check observations
                    TEST_CHECK_EQUAL(3, llh.number_of_observations());
                }
                // multiple instances of same observable, to mimic results from different experiments
                {
                    LogLikelihood llh(p);
                    llh.add(ObservablePtr(new ObservableStub(p, "mass::b(MSbar)", k)), +4.1, +4.2, +4.3);
                    llh.add(ObservablePtr(new ObservableStub(p, "mass::b(MSbar)", k)), +4.3, +4.4, +4.5);

                    p["mass::b(MSbar)"] = 4.30;
                    TEST_CHECK_NEARLY_EQUAL(llh(), 2 * 0.88364655978937656, eps);

                    // only one prediction
                    TEST_CHECK_EQUAL(llh.observable_cache().size(), 1);
                }

                // observables vary only by kinematic, but identical in name => they should be different _predictions
                {
                    Kinematics kin;
                    kin.declare("s", 1.0);

                    LogLikelihood llh(p);
                    llh.add(ObservablePtr(new ObservableStub(p, "mass::b(MSbar)", k)), +4.1, +4.2, +4.3);
                    llh.add(ObservablePtr(new ObservableStub(p, "mass::b(MSbar)", kin)), +4.3, +4.4, +4.5);

                    p["mass::b(MSbar)"] = 4.30;
                    TEST_CHECK_NEARLY_EQUAL(llh(), 2 * 0.88364655978937656, eps);

                    // two different _predictions
                    TEST_CHECK_EQUAL(llh.observable_cache().size(), 2);
                }

                // observables vary only by option, but identical in name => they should be different predictions
                {
                    LogLikelihood llh(p);
                    llh.add(ObservablePtr(new ObservableStub(p, "mass::b(MSbar)", k)), +4.1, +4.2, +4.3);

                    ObservableStub * obs = new ObservableStub(p, "mass::b(MSbar);opt=har", k);
#if 0
                    obs->set_option("opt", "har");
#endif
                    llh.add(ObservablePtr(obs), +4.3, +4.4, +4.5);

                    p["mass::b(MSbar)"] = 4.30;
                    TEST_CHECK_NEARLY_EQUAL(llh(), 2 * 0.88364655978937656, eps);

                    // two different _predictions
                    TEST_CHECK_EQUAL(llh.observable_cache().size(), 2);
                }

                // check single Gaussian block likelihood
                {
                    ObservablePtr   obs(new ObservableStub(p, "mass::b(MSbar)", k));
                    ObservableCache cache(p);

                    auto block = LogLikelihoodBlock::Gaussian(cache, obs, +4.2, +4.3, +4.4);

                    // the model prediction
                    p["mass::b(MSbar)"] = 4.35;
                    cache.update();

                    gsl_rng * rng = gsl_rng_alloc(gsl_rng_mt19937);
                    gsl_rng_set(rng, 1243);

                    double sample = block->sample(rng);
                    // likelihood from chi2 = (4.35 - 4.2975)^2 / 0.1^2
                    double target = 1.383332873466108;
                    TEST_CHECK_NEARLY_EQUAL(sample, target, eps);

                    // theory is completely irrelevant, it is added and subtracted internally
                    p["mass::b(MSbar)"] = 11234.35;
                    cache.update();
                    gsl_rng_set(rng, 1243);
                    TEST_CHECK_NEARLY_EQUAL(block->sample(rng), target, eps);

                    // likelihood from chi2 = (4.35 - 4.27296)^2 / 0.1^2
                    p["mass::b(MSbar)"] = 4.35;
                    cache.update();
                    TEST_CHECK_NEARLY_EQUAL(block->sample(rng), 1.086906027470852, eps);

                    gsl_rng_set(rng, 15458);

                    unsigned n = 1e5;

                    double   mean = 0;
                    unsigned n_in = 0;

                    for (unsigned i = 0; i < n; ++i)
                    {
                        sample = block->sample(rng);

                        // transform from llh to chi^2
                        sample = (sample - 1.383646559789373) * (-2);

                        mean += (sample - mean) / double(i + 1);

                        // check how many within one sigma
                        if (sample <= 1)
                        {
                            ++n_in;
                        }
                    }
                    // 1 sigma interval
                    TEST_CHECK_NEARLY_EQUAL(n_in / double(n), 0.68268949213708585, 1.0 / std::sqrt(n));

                    // chi^2 distribution with 1 dof has mean 1
                    TEST_CHECK_NEARLY_EQUAL(mean, 1, 1.0 / std::sqrt(n));

                    // do not allow wrong input
                    TEST_CHECK_THROWS(InternalError, LogLikelihoodBlock::Gaussian(cache, obs, +4.2, +4.3, +1.2));
                    TEST_CHECK_THROWS(InternalError, LogLikelihoodBlock::Gaussian(cache, obs, +10., +4.3, +4.4));
                    gsl_rng_free(rng);

                    /* significance */
                    block = LogLikelihoodBlock::Gaussian(cache, obs, +4.1, +4.3, +4.4);

                    p["mass::b(MSbar)"] = 4.35;
                    cache.update();
                    TEST_CHECK_RELATIVE_ERROR(block->significance(), -0.5, eps);

                    p["mass::b(MSbar)"] = 4.25;
                    cache.update();
                    TEST_CHECK_RELATIVE_ERROR(block->significance(), +0.25, eps);
                }

                // LogGamma
                {
                    static const double low_eps = 5e-4;

                    ObservablePtr   obs(new ObservableStub(p, "mass::b(MSbar)", k));
                    ObservableCache cache(p);

                    double min       = 0.34;
                    double central   = 0.53;
                    double max       = 0.63;
                    auto   log_gamma = LogLikelihoodBlock::LogGamma(cache, obs, min, central, max, 0.383056, 0.0687907);

                    // the model prediction
                    p["mass::b(MSbar)"] = 0.57;
                    cache.update();

                    TEST_CHECK_RELATIVE_ERROR(log_gamma->evaluate(), +1.005543554, low_eps);

                    // pdf value at one sigma border
                    p["mass::b(MSbar)"] = central + 0.2;
                    cache.update();
                    double pdf_max = log_gamma->evaluate();

                    p["mass::b(MSbar)"] = central - 0.2;
                    cache.update();
                    double pdf_min = log_gamma->evaluate();

                    // away from the mode, pdf falls more rapidly where uncertainty is smaller
                    TEST_CHECK(pdf_max < pdf_min);

                    // construct with known parameters (expect no exception)
                    auto log_gamma_manual = LogLikelihoodBlock::LogGamma(cache, obs, min, central, max, 3.8305604649e-01, 6.8790736808e-02);
                    TEST_CHECK_RELATIVE_ERROR(log_gamma->evaluate(), log_gamma_manual->evaluate(), low_eps);

                    // cloning
                    ObservableCache cache_clone(Parameters::Defaults());
                    auto            log_gamma_clone = log_gamma->clone(cache_clone);

                    // is clone independent?
                    cache_clone.parameters()["mass::b(MSbar)"] = 15;
                    cache_clone.update();
                    TEST_CHECK(log_gamma->evaluate() != log_gamma_clone->evaluate());

                    // does clone have same state?
                    cache_clone.parameters()["mass::b(MSbar)"] = double(p["mass::b(MSbar)"]);
                    cache_clone.update();
                    TEST_CHECK_RELATIVE_ERROR(log_gamma_clone->evaluate(), log_gamma->evaluate(), 1e-14);

                    /* significance */
                    // last two examples show that when the point is at the one sigma interval boundary
                    // we get one sigma deviation as desired
                    cache_clone.parameters()["mass::b(MSbar)"] = min;
                    cache_clone.update();
                    TEST_CHECK_RELATIVE_ERROR(log_gamma_clone->significance(), +1.0, 1e-5);
                    cache_clone.parameters()["mass::b(MSbar)"] = max;
                    cache_clone.update();
                    TEST_CHECK_RELATIVE_ERROR(log_gamma_clone->significance(), -1.0, 1e-5);
                }

                // compare gaussian and loggamma
                {
                    ObservablePtr   obs(new ObservableStub(p, "mass::b(MSbar)", k));
                    ObservableCache cache(p);

                    double min       = 0.42;
                    double central   = 0.53;
                    double max       = 0.63;
                    auto   log_gamma = LogLikelihoodBlock::LogGamma(cache, obs, min, central, max, 11.867, 0.358334);
                    auto   gauss     = LogLikelihoodBlock::Gaussian(cache, obs, min, central, max);

                    /* agreement not very precise due to slight asymmetry of uncertainties */

                    // the model prediction
                    p["mass::b(MSbar)"] = 0.53;
                    cache.update();
                    TEST_CHECK_RELATIVE_ERROR(log_gamma->evaluate(), gauss->evaluate(), 3.8e-2);

                    p["mass::b(MSbar)"] = 0.63;
                    cache.update();
                    TEST_CHECK_RELATIVE_ERROR(log_gamma->evaluate(), gauss->evaluate(), 7e-2);

                    p["mass::b(MSbar)"] = 0.34;
                    cache.update();
                    TEST_CHECK_NEARLY_EQUAL(log_gamma->evaluate(), gauss->evaluate(), 0.132);

                    min       = 0.425;
                    central   = 0.53;
                    max       = 0.63;
                    log_gamma = LogLikelihoodBlock::LogGamma(cache, obs, min, central, max, 80.2465, 0.916982);
                    gauss     = LogLikelihoodBlock::Gaussian(cache, obs, min, central, max);

                    /* agreement not very precise due to slight asymmetry of uncertainties */

                    // the model prediction
                    p["mass::b(MSbar)"] = 0.53;
                    cache.update();
                    TEST_CHECK_RELATIVE_ERROR(log_gamma->evaluate(), gauss->evaluate(), 3.7e-2);

                    p["mass::b(MSbar)"] = 0.63;
                    cache.update();
                    TEST_CHECK_RELATIVE_ERROR(log_gamma->evaluate(), gauss->evaluate(), 3.5e-2);

                    p["mass::b(MSbar)"] = 0.34;
                    cache.update();
                    TEST_CHECK_NEARLY_EQUAL(log_gamma->evaluate(), gauss->evaluate(), 1e-1);
                }

                // loggamma sampling
                {
                    // sampling almost same as for gaussian, but with slight asymmetry
                    ObservablePtr   obs(new ObservableStub(p, "mass::b(MSbar)", k));
                    ObservableCache cache(p);

                    double min       = 4.195;
                    double central   = 4.3;
                    double max       = 4.4;
                    auto   log_gamma = LogLikelihoodBlock::LogGamma(cache, obs, min, central, max, 46.8496, 0.699917);

                    gsl_rng * rng = gsl_rng_alloc(gsl_rng_mt19937);
                    gsl_rng_set(rng, 2022);

                    unsigned n    = 1e4;
                    unsigned n_in = 0;

                    // pdf value at one sigma border
                    p["mass::b(MSbar)"] = max;
                    cache.update();
                    double pdf_max = log_gamma->evaluate();

                    p["mass::b(MSbar)"] = min;
                    cache.update();
                    double pdf_min = log_gamma->evaluate();

                    // both value should be close, so average seems justified for a rough approximation
                    double pdf_avg = 0.5 * (pdf_min + pdf_max);

                    for (unsigned i = 0; i < n; ++i)
                    {
                        double sample = log_gamma->sample(rng);

                        // check how many within one sigma
                        if (sample > pdf_avg)
                        {
                            ++n_in;
                        }
                    }

                    // should have 1 sigma probability in interval
                    TEST_CHECK_RELATIVE_ERROR(n_in / double(n), 0.684, 4e-3);

                    gsl_rng_free(rng);
                }

                // Amoroso
                {
                    ObservablePtr   obs(new ObservableStub(p, "mass::b(MSbar)", k));
                    ObservableCache cache(p);

                    // use 2011 LHCb/CMS limit on B_s -> mu mu
                    {
                        static const double physical_limit = 0.0;
                        static const double x_10           = 0.132749474699 * 10;
                        static const double x_50           = 0.446663009589 * 10;
                        static const double x_90           = 0.932149816388 * 10;
                        static const double theta          = 6.4184393253;
                        static const double alpha          = 8.1583565997e-01;
                        static const double beta           = 1.8230347158;

                        // construction checks
                        TEST_CHECK_THROWS(InternalError, LogLikelihoodBlock::Amoroso(cache, obs, physical_limit, x_10, x_50, x_90, 0.2, 2, 3));

                        // construction with correct parameters
                        auto amoroso = LogLikelihoodBlock::Amoroso(cache, obs, physical_limit, x_10, x_50, x_90, theta, alpha, beta);

                        // evaluation at mode
                        p["mass::b(MSbar)"] = 3.112559;
                        cache.update();
                        TEST_CHECK_RELATIVE_ERROR(amoroso->evaluate(), std::log(1.332261877086652e-01), 1e-8);
                    }

                    // use 2012 LHCblimit on B_s -> mu mu
                    {
                        static const double physical_limit = 0.0;
                        static const double x_10           = 0.558367940293;
                        static const double x_50           = 2.03115589965;
                        static const double x_90           = 4.4528950788;
                        static const double theta          = 2.9708273062;
                        static const double alpha          = 8.2392613044e-01;
                        static const double beta           = 1.6993290032;

                        // construction checks
                        TEST_CHECK_THROWS(InternalError, LogLikelihoodBlock::Amoroso(cache, obs, physical_limit, x_10, x_50, x_90, 0.2, 2, 3));

                        // construction with correct parameters
                        auto amoroso = LogLikelihoodBlock::Amoroso(cache, obs, physical_limit, x_10, x_50, x_90, theta, alpha, beta);
                        std::cout << amoroso->as_string() << std::endl;
                        // evaluation at mode
                        p["mass::b(MSbar)"] = 1.268439;
                        cache.update();
                        TEST_CHECK_RELATIVE_ERROR(amoroso->evaluate(), std::log(2.824624787700217e-01), 1e-8);

                        // significance
                        p["mass::b(MSbar)"] = 0.516344136;
                        cache.update();
                        TEST_CHECK_RELATIVE_ERROR(amoroso->significance(), +0.639662, 1e-5);
                        std::cout << "significance: " << amoroso->significance() << std::endl;

                        p["mass::b(MSbar)"] = 4.016344136;
                        cache.update();
                        TEST_CHECK_RELATIVE_ERROR(amoroso->significance(), -1.45552, 1e-5);
                    }
                }

                // multivariate gaussian
                {
                    std::array<ObservablePtr, 2> obs{
                        { ObservablePtr(new ObservableStub(p, "mass::b(MSbar)", k)), ObservablePtr(new ObservableStub(p, "mass::c", k)) }
                    };

                    ObservableCache cache(p);

                    // start with two uncorrelated Gaussians
                    std::array<double, 2> mean{
                        { 4.3, 1.1 }
                    };
                    std::array<std::array<double, 2>, 2> covariance;
                    covariance[0][0] = 0.1 * 0.1;
                    covariance[1][1] = 0.05 * 0.05;
                    covariance[0][1] = covariance[1][0] = 0;

                    auto block = LogLikelihoodBlock::MultivariateGaussian<2>(cache, obs, mean, covariance);

                    // create two one dim. gaussians to compare with
                    auto block1 = LogLikelihoodBlock::Gaussian(cache, obs[0], +4.20, +4.30, +4.40);
                    auto block2 = LogLikelihoodBlock::Gaussian(cache, obs[1], +1.05, +1.10, +1.15);

                    // update the common cache so observable now have values different from nan
                    p["mass::b(MSbar)"] = 4.35;
                    p["mass::c"]        = 1.2;
                    cache.update();

                    // log of product of single pdfs is just the combined log
                    TEST_CHECK_NEARLY_EQUAL(block1->evaluate() + block2->evaluate(), block->evaluate(), 1e-13);

                    /* significance */
                    TEST_CHECK_RELATIVE_ERROR(block->significance(), 1.557158038223962, eps);
                    TEST_CHECK_EQUAL(2, block->number_of_observations());

                    // with correlation, results are slightly inaccurate due to matrix inversion and determinant
                    covariance[0][1] = covariance[1][0] = 0.003;
                    block                               = LogLikelihoodBlock::MultivariateGaussian<2>(cache, obs, mean, covariance);

                    TEST_CHECK_NEARLY_EQUAL(block->evaluate(), 1.30077135, 1e-8);

                    // chi^2 now bigger with correlation!!
                    TEST_CHECK_RELATIVE_ERROR(block->significance(), 1.6834363845158217821, eps);

                    p["mass::b(MSbar)"] = 4.6;
                    p["mass::c"]        = 1.3;
                    cache.update();
                    TEST_CHECK_NEARLY_EQUAL(block->evaluate(), -4.597666149, 1e-8);

                    /* test sampling */
                    gsl_rng * rng = gsl_rng_alloc(gsl_rng_mt19937);
                    gsl_rng_set(rng, 1243);

                    double sample = block->sample(rng);

                    unsigned n2_in = 0;
                    unsigned n3_in = 0;
                    unsigned n     = 1e5;

                    // prefactor of multivariate pdf
                    double normalization = -log(2 * M_PI) - 0.5 * log(1.6e-5);

                    for (unsigned i = 0; i < n; ++i)
                    {
                        sample = block->sample(rng);

                        // transform from llh to chi^2
                        sample = (sample - normalization) * (-2);

                        // check how many within a given quantile
                        if (sample <= 2)
                        {
                            ++n2_in;
                        }
                        // check how many within a given quantile
                        if (sample <= 3)
                        {
                            ++n3_in;
                        }
                    }

                    // compare with \chi^2 distribution with 2 DoF
                    TEST_CHECK_NEARLY_EQUAL(n2_in / double(n), 0.63212055882855767, 3e-3);
                    TEST_CHECK_NEARLY_EQUAL(n3_in / double(n), 0.77686983985157021, 3e-3);

                    /* cloning */
                    Parameters      new_pars = p.clone();
                    ObservableCache new_cache(new_pars);
                    auto            block_clone = block->clone(new_cache);
                    new_cache.update();

                    double old_value = block->evaluate();
                    TEST_CHECK_RELATIVE_ERROR(old_value, block_clone->evaluate(), eps);

                    // with updated parameters, results should differ
                    new_pars["mass::c"] = 1.232;
                    new_cache.update();
                    TEST_CHECK(block_clone->evaluate() != block->evaluate());

                    /* interface with correlation */
                    mean = std::array<double, 2>{
                        { -0.32, 0.2 }
                    };
                    std::array<double, 2> variances{
                        { 0.1321, 0.0601 }
                    };
                    std::array<std::array<double, 2>, 2> correlation;
                    correlation[0][0] = correlation[1][1] = 1.0;
                    correlation[0][1] = correlation[1][0] = 0.08;

                    // calculate covariance by hand
                    // covariance matrix = (( 0.1321 0.007128179571 )( 0.007128179571 0.0601 ))
                    covariance[0][0] = 0.1321;
                    covariance[1][1] = 0.0601;
                    covariance[0][1] = covariance[1][0] = correlation[0][1] * std::sqrt(variances[0] * variances[1]);

                    auto mvg_correlation = LogLikelihoodBlock::MultivariateGaussian(cache, obs, mean, variances, correlation);
                    auto mvg_covariance  = LogLikelihoodBlock::MultivariateGaussian(cache, obs, mean, covariance);
                    TEST_CHECK_RELATIVE_ERROR(mvg_covariance->evaluate(), mvg_correlation->evaluate(), eps);
                }

                // bootstrap p-value calculation
                {
                    Parameters    parameters = Parameters::Defaults();
                    LogLikelihood llh(parameters);
                    llh.add(ObservablePtr(new ObservableStub(parameters, "mass::c")), 1.182, 1.192, 1.202);
                    llh.add(ObservablePtr(new ObservableStub(parameters, "mass::c")), 1.19, 1.2, 1.21);

                    parameters["mass::c"] = 1.196;
                    llh();

                    double p_value = llh.bootstrap_p_value(5e4).first;
                    // p-value from chi^2=0.32 and two degrees-of-freedom
                    // since data restricted to three sigma around central value,
                    // p-value should be slightly biased upwards
                    TEST_CHECK_NEARLY_EQUAL(p_value, 0.852143788, 5e-3);
                }

                // mixture density
                {
                    ObservableCache cache(p);

                    std::vector<LogLikelihoodBlockPtr> components{ LogLikelihoodBlock::Gaussian(cache, ObservablePtr(new ObservableStub(p, "mass::c")), -5, -4, -3),
                                                                   LogLikelihoodBlock::Gaussian(cache, ObservablePtr(new ObservableStub(p, "mass::c")), 3, 4, 5) };
                    std::vector<double>                weights{ 0.9, 0.1 };
                    std::vector<std::array<double, 2>> test_stat{};

                    auto m = LogLikelihoodBlock::Mixture(components, weights, test_stat);

                    p["mass::c"] = 4;
                    cache.update();
                    const double pdf_suppressed = m->evaluate();

                    // modes far from each other, so only single pdf matters. Lower precision.
                    TEST_CHECK_RELATIVE_ERROR(pdf_suppressed, std::log(weights[1]) + components[1]->evaluate(), 5e-14);

                    p["mass::c"] = -4;
                    cache.update();
                    const double pdf_favored = m->evaluate();

                    // modes far from each other, so only single pdf matters. High precision.
                    TEST_CHECK_RELATIVE_ERROR(pdf_favored, std::log(weights[0]) + components[0]->evaluate(), 2e-15);

                    // ratio of pdfs at mode given by weight ratio
                    TEST_CHECK_RELATIVE_ERROR(pdf_favored, pdf_suppressed + std::log(weights[0] / weights[1]), 1e-12);
                }

                // A: UniformBound block (the factory is not exercised elsewhere)
                {
                    ObservablePtr   obs(new ObservableStub(p, "mass::c", k));
                    ObservableCache cache(p);
                    auto            block = LogLikelihoodBlock::UniformBound(cache, std::vector<ObservablePtr>{ obs }, 1.0, 0.1);

                    TEST_CHECK(block->as_string().find("UniformBound") != std::string::npos);
                    TEST_CHECK_EQUAL(block->number_of_observations(), 0u);

                    gsl_rng * rng = gsl_rng_alloc(gsl_rng_mt19937);
                    TEST_CHECK_EQUAL(block->sample(rng), 0.0);
                    gsl_rng_free(rng);

                    // saturation below the bound -> no penalty
                    p["mass::c"] = 0.5;
                    cache.update();
                    TEST_CHECK_EQUAL(block->evaluate(), 0.0);
                    TEST_CHECK_EQUAL(block->significance(), 0.0);
                    TEST_CHECK_EQUAL(std::get<test_statistics::ChiSquare>(block->primary_test_statistic()).dof, 0);

                    // saturation above the bound -> Gaussian penalty and non-zero significance
                    p["mass::c"] = 1.2;
                    cache.update();
                    TEST_CHECK_NEARLY_EQUAL(block->evaluate(), -0.5 * power_of<2>((1.2 - 1.0) / 0.1), eps);
                    TEST_CHECK_NEARLY_EQUAL(block->significance(), (1.2 - 1.0) / 0.1, eps);
                    const auto chi_square = std::get<test_statistics::ChiSquare>(block->primary_test_statistic());
                    TEST_CHECK_NEARLY_EQUAL(chi_square.chi2, power_of<2>((1.2 - 1.0) / 0.1), eps);
                    TEST_CHECK_NEARLY_EQUAL(chi_square.signed_chi, (1.2 - 1.0) / 0.1, eps);
                    TEST_CHECK_EQUAL(chi_square.dof, 0);

                    // clone reproduces the parent (both saturated at 1.2)
                    Parameters      np = p.clone();
                    ObservableCache ncache(np);
                    auto            clone = block->clone(ncache);
                    np["mass::c"]         = 1.2;
                    ncache.update();
                    TEST_CHECK_NEARLY_EQUAL(clone->evaluate(), block->evaluate(), eps);

                    // negative saturation is an error
                    p["mass::c"] = -0.5;
                    cache.update();
                    TEST_CHECK_THROWS(InternalError, block->evaluate());
                    TEST_CHECK_THROWS(InternalError, block->significance());

                    // with a zero uncertainty, saturation above the bound yields -infinity
                    auto block0  = LogLikelihoodBlock::UniformBound(cache, std::vector<ObservablePtr>{ ObservablePtr(new ObservableStub(p, "mass::c", k)) }, 1.0, 0.0);
                    p["mass::c"] = 1.2;
                    cache.update();
                    TEST_CHECK(! std::isfinite(block0->evaluate()));
                    TEST_CHECK(! std::isfinite(block0->significance()));
                }

                // B: as_string(), primary_test_statistic(), and clone() for the remaining block types
                {
                    // LogGamma
                    ObservablePtr   obs(new ObservableStub(p, "mass::b(MSbar)", k));
                    ObservableCache cache(p);
                    auto            lg  = LogLikelihoodBlock::LogGamma(cache, obs, 0.34, 0.53, 0.63, 0.383056, 0.0687907);
                    p["mass::b(MSbar)"] = 0.53;
                    cache.update();
                    TEST_CHECK(! lg->as_string().empty());
                    TEST_CHECK_NO_THROW(lg->primary_test_statistic());
                    TEST_CHECK_NO_THROW(lg->clone(cache));
                }
                {
                    // Mixture
                    ObservableCache                    cache(p);
                    std::vector<LogLikelihoodBlockPtr> comps{ LogLikelihoodBlock::Gaussian(cache, ObservablePtr(new ObservableStub(p, "mass::c")), -5, -4, -3),
                                                              LogLikelihoodBlock::Gaussian(cache, ObservablePtr(new ObservableStub(p, "mass::c")), 3, 4, 5) };
                    std::vector<double>                weights{ 0.9, 0.1 };
                    std::vector<std::array<double, 2>> test_stat{};
                    auto                               mix = LogLikelihoodBlock::Mixture(comps, weights, test_stat);
                    p["mass::c"]                           = -4;
                    cache.update();
                    TEST_CHECK(! mix->as_string().empty());
                    TEST_CHECK_NO_THROW(mix->primary_test_statistic());
                    TEST_CHECK_NO_THROW(mix->clone(cache));
                }
                {
                    // MultivariateGaussian
                    std::array<ObservablePtr, 2> obs{
                        { ObservablePtr(new ObservableStub(p, "mass::b(MSbar)", k)), ObservablePtr(new ObservableStub(p, "mass::c", k)) }
                    };
                    ObservableCache       cache(p);
                    std::array<double, 2> mean{
                        { 4.3, 1.1 }
                    };
                    std::array<std::array<double, 2>, 2> covariance;
                    covariance[0][0] = 0.01;
                    covariance[1][1] = 0.0025;
                    covariance[0][1] = covariance[1][0] = 0.0;
                    auto mvg                            = LogLikelihoodBlock::MultivariateGaussian<2>(cache, obs, mean, covariance);
                    p["mass::b(MSbar)"]                 = 4.35;
                    p["mass::c"]                        = 1.1;
                    cache.update();
                    TEST_CHECK(! mvg->as_string().empty());
                    TEST_CHECK_NO_THROW(mvg->primary_test_statistic());
                }

                // C: MixtureBlock::sample() is not implemented and must throw
                {
                    ObservableCache                    cache(p);
                    std::vector<LogLikelihoodBlockPtr> comps{ LogLikelihoodBlock::Gaussian(cache, ObservablePtr(new ObservableStub(p, "mass::c")), -1, 0, 1) };
                    std::vector<double>                weights{ 1.0 };
                    std::vector<std::array<double, 2>> test_stat{};
                    auto                               mix = LogLikelihoodBlock::Mixture(comps, weights, test_stat);

                    gsl_rng * rng = gsl_rng_alloc(gsl_rng_mt19937);
                    TEST_CHECK_THROWS(InternalError, mix->sample(rng));
                    gsl_rng_free(rng);
                }

                // D: factory error paths
                {
                    ObservablePtr   obs(new ObservableStub(p, "mass::c", k));
                    ObservableCache cache(p);

                    // LogGamma
                    TEST_CHECK_THROWS(InternalError, LogLikelihoodBlock::LogGamma(cache, obs, 0.6, 0.5, 0.7, 0.3, 0.06));  // min >= central
                    TEST_CHECK_THROWS(InternalError, LogLikelihoodBlock::LogGamma(cache, obs, 0.3, 0.5, 0.4, 0.3, 0.06));  // max <= central
                    TEST_CHECK_THROWS(InternalError, LogLikelihoodBlock::LogGamma(cache, obs, 0.3, 0.5, 0.7, -1.0, 0.06)); // alpha <= 0

                    // Amoroso: mis-ordered limits (checked before the cdf-consistency checks)
                    TEST_CHECK_THROWS(InternalError, LogLikelihoodBlock::Amoroso(cache, obs, 1.0, 0.5, 2.0, 3.0, 1.0, 1.0, 1.0)); // x_10 <= physical_limit
                    TEST_CHECK_THROWS(InternalError, LogLikelihoodBlock::Amoroso(cache, obs, 1.0, 2.0, 0.5, 3.0, 1.0, 1.0, 1.0)); // x_50 <= physical_limit
                    TEST_CHECK_THROWS(InternalError, LogLikelihoodBlock::Amoroso(cache, obs, 0.0, 1.0, 2.0, 1.5, 1.0, 1.0, 1.0)); // x_90 <= x_50

                    // Mixture: components and weights sizes disagree
                    {
                        std::vector<LogLikelihoodBlockPtr> comps{ LogLikelihoodBlock::Gaussian(cache, obs, -1, 0, 1) };
                        std::vector<double>                weights{ 0.5, 0.5 };
                        std::vector<std::array<double, 2>> test_stat{};
                        TEST_CHECK_THROWS(InternalError, LogLikelihoodBlock::Mixture(comps, weights, test_stat));
                    }

                    // Unbinned1D..4D
                    {
                        static const std::size_t M     = 16;
                        static const double      x_min = -8.0;
                        static const double      x_max = +8.0;

                        auto pdf_1d = std::make_shared<DetectorLevelPDF>(cache,
                                                                         "TestGaussian1D::P(x)",
                                                                         Options{
                        },
                                                                         std::vector<DetectorLevelPDF::Axis>{ DetectorLevelPDF::Axis{ "x", x_min, x_max, M } },
                                                                         "<<TestGaussianResolution1D::UnnormalizedPDF(x)>>");

                        std::vector<double> observations{ 0.0 };

                        // null pdf
                        TEST_CHECK_THROWS(InternalError, LogLikelihoodBlock::Unbinned1D(cache, std::shared_ptr<DetectorLevelPDF>{}, observations));

                        // empty observations
                        TEST_CHECK_THROWS(InternalError, LogLikelihoodBlock::Unbinned1D(cache, pdf_1d, std::vector<double>{}));

                        // cache mismatch: a second, distinct cache built from the same Parameters
                        {
                            ObservableCache other_cache(p);
                            TEST_CHECK_THROWS(InternalError, LogLikelihoodBlock::Unbinned1D(other_cache, pdf_1d, observations));
                        }

                        // wrong rank: a rank-2 PDF handed to the rank-1 factory
                        {
                            auto pdf_2d = std::make_shared<DetectorLevelPDF>(
                                    cache,
                                    "TestGaussian2D::P(x,y)",
                                    Options{
                            },
                                    std::vector<DetectorLevelPDF::Axis>{ DetectorLevelPDF::Axis{ "x", x_min, x_max, M }, DetectorLevelPDF::Axis{ "y", x_min, x_max, M } },
                                    "<<TestGaussianResolution2D::UnnormalizedPDF(x,y)>>");
                            TEST_CHECK_THROWS(InternalError, LogLikelihoodBlock::Unbinned1D(cache, pdf_2d, observations));

                            // three coordinates do not make whole rank-2 events
                            TEST_CHECK_THROWS(InternalError, LogLikelihoodBlock::Unbinned2D(cache, pdf_2d, std::vector<double>{ 0.0, 0.0, 0.0 }));
                        }
                    }
                }

                // E: externally-added likelihood blocks (LogLikelihood::add(block) and the external-block loops)
                {
                    Parameters    pe = Parameters::Defaults();
                    LogLikelihood llh(pe);

                    // add a standalone block directly (not via a constraint)
                    llh.add(LogLikelihoodBlock::Gaussian(llh.observable_cache(), ObservablePtr(new ObservableStub(pe, "mass::c")), 1.1, 1.2, 1.3));

                    pe["mass::c"] = 1.2;
                    TEST_CHECK(std::isfinite(llh()));

                    // cloning must carry the external block along
                    LogLikelihood llh_clone = llh.clone();
                    TEST_CHECK_NEARLY_EQUAL(llh_clone(), llh(), eps);

                    // an external block evaluating to -infinity short-circuits the total likelihood
                    llh.add(LogLikelihoodBlock::UniformBound(llh.observable_cache(), std::vector<ObservablePtr>{ ObservablePtr(new ObservableStub(pe, "mass::c")) }, 0.5, 0.0));
                    pe["mass::c"] = 1.2;
                    TEST_CHECK(! std::isfinite(llh()));
                }
            }
    } log_likelihood_test;

    // Two Gaussians (truth and resolution) recover the analytic mode and the 68% interval from
    // Delta log L = 1/2.
    class UnbinnedLikelihoodGaussianTest : public TestCase
    {
        public:
            UnbinnedLikelihoodGaussianTest() :
                TestCase("unbinned_likelihood_gaussian_test")
            {
            }

            virtual void
            run() const
            {
                Parameters      p = Parameters::Defaults();
                ObservableCache cache(p);

                static const double mu_true = 2.0;
                static const double sigma_t = 1.2;
                static const double sigma_r = 0.9;
                static const double sigma_c = std::sqrt(sigma_t * sigma_t + sigma_r * sigma_r); // = 1.5

                p["TestGaussian1D::sigma"]           = sigma_t;
                p["TestGaussianResolution1D::sigma"] = sigma_r;

                // Grid interpolation error in the smeared density varies with mu (the curve slides
                // across fixed grid nodes), which biases the log-likelihood's curvature at O(h^2); a
                // fine grid keeps that bias well below the tolerance used below.
                static const std::size_t M     = 2048;
                static const double      x_min = -12.0;
                static const double      x_max = +12.0;

                auto pdf = std::make_shared<DetectorLevelPDF>(cache,
                                                              "TestGaussian1D::P(x)",
                                                              Options{
                },
                                                              std::vector<DetectorLevelPDF::Axis>{ DetectorLevelPDF::Axis{ "x", x_min, x_max, M } },
                                                              "<<TestGaussianResolution1D::UnnormalizedPDF(x)>>");

                // Events placed at the analytic quantiles of N(mu_true, sigma_c), symmetric about
                // mu_true so their sample mean equals mu_true exactly, removing sampling noise.
                static const std::size_t n = 8;
                std::vector<double>      observations;
                for (std::size_t k = 0; k < n; ++k)
                {
                    const double q = (static_cast<double>(k) + 0.5) / static_cast<double>(n);
                    const double z = gsl_cdf_ugaussian_Pinv(q);

                    observations.push_back(mu_true + sigma_c * z);
                }

                auto block = LogLikelihoodBlock::Unbinned1D(cache, pdf, observations);

                // The likelihood is exactly quadratic in mu (for fixed sigma_c), so three evaluations
                // suffice to recover both the mode and the curvature.
                static const double delta = sigma_c / std::sqrt(static_cast<double>(n));

                p["TestGaussian1D::mu"] = mu_true;
                cache.update();
                const double log_l_0 = block->evaluate();

                p["TestGaussian1D::mu"] = mu_true - delta;
                cache.update();
                const double log_l_minus = block->evaluate();

                p["TestGaussian1D::mu"] = mu_true + delta;
                cache.update();
                const double log_l_plus = block->evaluate();

                // Vertex of the parabola through three equally spaced points.
                const double mu_hat = mu_true - delta * (log_l_plus - log_l_minus) / (2.0 * (log_l_plus - 2.0 * log_l_0 + log_l_minus));

                static const double tolerance = 1.0e-4;

                TEST_CHECK_NEARLY_EQUAL(mu_hat, mu_true, tolerance);
                TEST_CHECK_NEARLY_EQUAL(log_l_0 - log_l_minus, 0.5, tolerance);
                TEST_CHECK_NEARLY_EQUAL(log_l_0 - log_l_plus, 0.5, tolerance);
            }
    } unbinned_likelihood_gaussian_test;

    // A window normalizes the density by its integral over the window, which is known for two Gaussians.
    class UnbinnedLikelihoodWindowTest : public TestCase
    {
        public:
            UnbinnedLikelihoodWindowTest() :
                TestCase("unbinned_likelihood_window_test")
            {
            }

            virtual void
            run() const
            {
                Parameters      p = Parameters::Defaults();
                ObservableCache cache(p);

                static const double mu      = 0.5;
                static const double sigma_t = 1.2;
                static const double sigma_r = 0.9;
                static const double sigma_c = std::sqrt(sigma_t * sigma_t + sigma_r * sigma_r);

                p["TestGaussian1D::mu"]              = mu;
                p["TestGaussian1D::sigma"]           = sigma_t;
                p["TestGaussianResolution1D::sigma"] = sigma_r;

                auto pdf = std::make_shared<DetectorLevelPDF>(cache,
                                                              "TestGaussian1D::P(x)",
                                                              Options{
                },
                                                              std::vector<DetectorLevelPDF::Axis>{ DetectorLevelPDF::Axis{ "x", -12.0, +12.0, 2048 } },
                                                              "<<TestGaussianResolution1D::UnnormalizedPDF(x)>>");
                cache.update();

                const auto probability = [](const double & a, const double & b) { return gsl_cdf_gaussian_P(b - mu, sigma_c) - gsl_cdf_gaussian_P(a - mu, sigma_c); };

                // the integral over the windows, relative to the truth normalization
                {
                    const std::vector<DetectorLevelPDF::Window> one{ { { -1.0, 2.5 } } };
                    TEST_CHECK_NEARLY_EQUAL(pdf->integral(one) - pdf->normalization(), std::log(probability(-1.0, 2.5)), 1.0e-5);

                    const std::vector<DetectorLevelPDF::Window> two{ { { -1.0, 0.3 } }, { { 1.1, 2.5 } } };
                    TEST_CHECK_NEARLY_EQUAL(pdf->integral(two) - pdf->normalization(), std::log(probability(-1.0, 0.3) + probability(1.1, 2.5)), 1.0e-5);

                    const std::vector<DetectorLevelPDF::Window> full{ { { -12.0, +12.0 } } };
                    TEST_CHECK_NEARLY_EQUAL(pdf->integral(full), pdf->normalization(), 1.0e-5);
                }

                // the log-likelihood differs from the one normalized by the truth PDF by the log-ratio of the normalizations
                {
                    const std::vector<double>                   observations{ -0.5, 0.2, 1.2, 2.0 };
                    const std::vector<DetectorLevelPDF::Window> windows{ { { -1.0, 0.3 } }, { { 1.1, 2.5 } } };

                    auto block    = LogLikelihoodBlock::Unbinned1D(cache, pdf, observations, windows);
                    auto baseline = LogLikelihoodBlock::Unbinned1D(cache, pdf, observations);
                    TEST_CHECK_RELATIVE_ERROR(block->evaluate(), baseline->evaluate() + 4.0 * (pdf->normalization() - pdf->integral(windows)), 1.0e-12);

                    // the clone registers its own batch, which only the next update fills
                    auto clone = block->clone(cache);
                    cache.update();
                    TEST_CHECK_RELATIVE_ERROR(clone->evaluate(), block->evaluate(), 1.0e-12);
                }

                // invalid windows, and events outside of all windows
                {
                    const std::vector<double> observations{ 0.0 };
                    TEST_CHECK_THROWS(InternalError, pdf->integral({}));
                    TEST_CHECK_THROWS(InternalError,
                                      LogLikelihoodBlock::Unbinned1D(cache,
                                                                     pdf,
                                                                     observations,
                                                                     {
                                                                         { { -1.0, 1.0 }, { -1.0, 1.0 } }
                    }));
                    TEST_CHECK_THROWS(InternalError, LogLikelihoodBlock::Unbinned1D(cache, pdf, observations, { { { -13.0, 1.0 } } }));
                    TEST_CHECK_THROWS(InternalError, LogLikelihoodBlock::Unbinned1D(cache, pdf, observations, { { { 1.0, -1.0 } } }));
                    TEST_CHECK_THROWS(InternalError, LogLikelihoodBlock::Unbinned1D(cache, pdf, observations, { { { -1.0, 0.5 } }, { { 0.4, 1.0 } } }));
                    TEST_CHECK_THROWS(InternalError, LogLikelihoodBlock::Unbinned1D(cache, pdf, observations, { { { 0.5, 1.0 } } }));

                    UnbinnedObservations shared(observations, 1);
                    auto                 block = LogLikelihoodBlock::Unbinned1D(cache, pdf, shared, { { { -1.0, 1.0 } } });
                    shared.set(std::vector<double>{ 2.0 });
                    TEST_CHECK_THROWS(InternalError, block->evaluate());
                }
            }
    } unbinned_likelihood_window_test;

    // In 2D, the window integral factorizes for a separable Gaussian signal and resolution.
    class UnbinnedLikelihoodWindow2DTest : public TestCase
    {
        public:
            UnbinnedLikelihoodWindow2DTest() :
                TestCase("unbinned_likelihood_window_2d_test")
            {
            }

            virtual void
            run() const
            {
                Parameters      p = Parameters::Defaults();
                ObservableCache cache(p);

                static const double mu_x    = 0.5;
                static const double mu_y    = -0.3;
                static const double sigma_t = 1.2;
                static const double sigma_r = 0.9;
                static const double sigma_c = std::sqrt(sigma_t * sigma_t + sigma_r * sigma_r);

                p["TestGaussian2D::mu_x"]              = mu_x;
                p["TestGaussian2D::mu_y"]              = mu_y;
                p["TestGaussian2D::sigma_x"]           = sigma_t;
                p["TestGaussian2D::sigma_y"]           = sigma_t;
                p["TestGaussianResolution2D::sigma_x"] = sigma_r;
                p["TestGaussianResolution2D::sigma_y"] = sigma_r;

                auto pdf = std::make_shared<DetectorLevelPDF>(
                        cache,
                        "TestGaussian2D::P(x,y)",
                        Options{
                },
                        std::vector<DetectorLevelPDF::Axis>{ DetectorLevelPDF::Axis{ "x", -8.0, +8.0, 256 }, DetectorLevelPDF::Axis{ "y", -8.0, +8.0, 256 } },
                        "<<TestGaussianResolution2D::UnnormalizedPDF(x,y)>>");
                cache.update();

                const auto probability = [](const double & mu, const double & a, const double & b)
                { return gsl_cdf_gaussian_P(b - mu, sigma_c) - gsl_cdf_gaussian_P(a - mu, sigma_c); };

                // window edges lie between grid nodes; the tolerance reflects the multilinear interpolation on this grid
                const std::vector<DetectorLevelPDF::Window> windows{
                    { { -1.0, 2.3 }, { -2.1, 0.7 } },
                    {  { 2.3, 4.1 }, { -1.4, 0.2 } }
                };
                const double expected = probability(mu_x, -1.0, 2.3) * probability(mu_y, -2.1, 0.7) + probability(mu_x, 2.3, 4.1) * probability(mu_y, -1.4, 0.2);
                TEST_CHECK_NEARLY_EQUAL(pdf->integral(windows) - pdf->normalization(), std::log(expected), 5.0e-4);

                const std::vector<DetectorLevelPDF::Window> full{
                    { { -8.0, +8.0 }, { -8.0, +8.0 } }
                };
                TEST_CHECK_NEARLY_EQUAL(pdf->integral(full), pdf->normalization(), 1.0e-5);

                // two events, one in each window
                const std::vector<double> observations{ 0.4, -0.5, 3.0, -1.0 };
                auto                      block    = LogLikelihoodBlock::Unbinned2D(cache, pdf, observations, windows);
                auto                      baseline = LogLikelihoodBlock::Unbinned2D(cache, pdf, observations);
                TEST_CHECK_RELATIVE_ERROR(block->evaluate(), baseline->evaluate() + 2.0 * (pdf->normalization() - pdf->integral(windows)), 1.0e-12);

                // inside both windows' x range, but outside of both in y
                TEST_CHECK_THROWS(InternalError, LogLikelihoodBlock::Unbinned2D(cache, pdf, std::vector<double>{ 2.3, 1.0 }, windows));
            }
    } unbinned_likelihood_window_2d_test;

    // Enough events to split the event loop into several slices; the result must match a serial sum.
    class UnbinnedLikelihoodManyEventsTest : public TestCase
    {
        public:
            UnbinnedLikelihoodManyEventsTest() :
                TestCase("unbinned_likelihood_many_events_test")
            {
            }

            virtual void
            run() const
            {
                Parameters      p = Parameters::Defaults();
                ObservableCache cache(p);

                p["TestGaussian1D::mu"]              = 0.5;
                p["TestGaussian1D::sigma"]           = 1.2;
                p["TestGaussianResolution1D::sigma"] = 0.9;

                auto pdf = std::make_shared<DetectorLevelPDF>(cache,
                                                              "TestGaussian1D::P(x)",
                                                              Options{
                },
                                                              std::vector<DetectorLevelPDF::Axis>{ DetectorLevelPDF::Axis{ "x", -12.0, +12.0, 2048 } },
                                                              "<<TestGaussianResolution1D::UnnormalizedPDF(x)>>");
                cache.update();

                static const std::size_t n = 8192;
                std::vector<double>      observations(n);
                for (std::size_t k = 0; k < n; ++k)
                {
                    observations[k] = 0.5 + 1.5 * gsl_cdf_ugaussian_Pinv((static_cast<double>(k) + 0.5) / static_cast<double>(n));
                }

                // the grid is only filled on demand, e.g. by the block's evaluate()
                pdf->update_grid();
                auto   interpolator = pdf->make_interpolator(observations);
                double expected     = -static_cast<double>(n) * pdf->normalization();
                for (std::size_t k = 0; k < n; ++k)
                {
                    expected += std::log((*interpolator)(k));
                }

                auto block = LogLikelihoodBlock::Unbinned1D(cache, pdf, observations);
                TEST_CHECK_RELATIVE_ERROR(block->evaluate(), expected, 1.0e-12);
            }
    } unbinned_likelihood_many_events_test;

    // The events of an unbinned block can be replaced through shared observations, which reach its clones.
    class UnbinnedLikelihoodObservationsTest : public TestCase
    {
        public:
            UnbinnedLikelihoodObservationsTest() :
                TestCase("unbinned_likelihood_observations_test")
            {
            }

            virtual void
            run() const
            {
                Parameters      p = Parameters::Defaults();
                ObservableCache cache(p);

                auto pdf = std::make_shared<DetectorLevelPDF>(cache,
                                                              "TestGaussian1D::P(x)",
                                                              Options{
                },
                                                              std::vector<DetectorLevelPDF::Axis>{ DetectorLevelPDF::Axis{ "x", -12.0, +12.0, 256 } },
                                                              "<<TestGaussianResolution1D::UnnormalizedPDF(x)>>");

                UnbinnedObservations observations(std::vector<double>{ 0.5, 1.0 }, 1);
                auto                 block = LogLikelihoodBlock::Unbinned1D(cache, pdf, observations);
                // a clone, as LogLikelihood::add() keeps it, shares the observations
                ObservableCache      other_cache(p);
                auto                 clone = block->clone(other_cache);

                cache.update();
                other_cache.update();
                const double before = clone->evaluate();
                TEST_CHECK_RELATIVE_ERROR(before, block->evaluate(), 1.0e-14);

                const std::vector<double> replacement{ 2.0, 3.0, -1.0 };
                observations.set(replacement);
                TEST_CHECK_EQUAL(block->number_of_observations(), 3u);
                TEST_CHECK_EQUAL(clone->number_of_observations(), 3u);

                const double expected = LogLikelihoodBlock::Unbinned1D(cache, pdf, replacement)->evaluate();
                TEST_CHECK_RELATIVE_ERROR(block->evaluate(), expected, 1.0e-14);
                TEST_CHECK_RELATIVE_ERROR(clone->evaluate(), expected, 1.0e-14);
                TEST_CHECK(std::abs(expected - before) > 1.0e-3);

                // observations of the wrong rank are rejected
                TEST_CHECK_THROWS(InternalError, LogLikelihoodBlock::Unbinned2D(cache, pdf, observations));
            }
    } unbinned_likelihood_observations_test;

    // 2D Gaussian, fitting one mean component: the marginal likelihood along mu_x recovers the same
    // mode/interval check as the 1D case, with events placed exactly at mu_y so the y-density factors
    // out as a mu_x-independent constant.
    class UnbinnedLikelihood2DTest : public TestCase
    {
        public:
            UnbinnedLikelihood2DTest() :
                TestCase("unbinned_likelihood_2d_test")
            {
            }

            virtual void
            run() const
            {
                Parameters      p = Parameters::Defaults();
                ObservableCache cache(p);

                static const double mu_x_true = 2.0;
                static const double sigma_x   = 1.2;
                static const double sigma_rx  = 0.9;
                static const double sigma_cx  = std::sqrt(sigma_x * sigma_x + sigma_rx * sigma_rx); // = 1.5

                p["TestGaussian2D::sigma_x"]           = sigma_x;
                p["TestGaussianResolution2D::sigma_x"] = sigma_rx;

                const double mu_y = p["TestGaussian2D::mu_y"].evaluate();

                // See the 1D test above for why the x-axis grid needs to be this fine.
                static const std::size_t Mx    = 2048;
                static const double      x_min = -12.0;
                static const double      x_max = +12.0;

                // The kernel and the signal are both separable, so the discrete 2D convolution
                // factorizes; with every event at mu_y the y factor is a mu_x-independent constant
                // that cancels from the differences below, and the y axis may stay coarse.
                static const std::size_t My    = 32;
                static const double      y_min = -8.0;
                static const double      y_max = +8.0;

                auto pdf = std::make_shared<DetectorLevelPDF>(
                        cache,
                        "TestGaussian2D::P(x,y)",
                        Options{
                },
                        std::vector<DetectorLevelPDF::Axis>{ DetectorLevelPDF::Axis{ "x", x_min, x_max, Mx }, DetectorLevelPDF::Axis{ "y", y_min, y_max, My } },
                        "<<TestGaussianResolution2D::UnnormalizedPDF(x,y)>>");

                // Events at the analytic quantiles of N(mu_x_true, sigma_cx) along x, held exactly at
                // mu_y along y so that axis's (fixed) density contributes the same additive constant to
                // every event's log-density and cancels out of the mu_x likelihood differences below.
                static const std::size_t n = 8;
                std::vector<double>      observations;
                for (std::size_t k = 0; k < n; ++k)
                {
                    const double q = (static_cast<double>(k) + 0.5) / static_cast<double>(n);
                    const double z = gsl_cdf_ugaussian_Pinv(q);

                    observations.push_back(mu_x_true + sigma_cx * z);
                    observations.push_back(mu_y);
                }

                auto block = LogLikelihoodBlock::Unbinned2D(cache, pdf, observations);

                static const double delta = sigma_cx / std::sqrt(static_cast<double>(n));

                p["TestGaussian2D::mu_x"] = mu_x_true;
                cache.update();
                const double log_l_0 = block->evaluate();

                p["TestGaussian2D::mu_x"] = mu_x_true - delta;
                cache.update();
                const double log_l_minus = block->evaluate();

                p["TestGaussian2D::mu_x"] = mu_x_true + delta;
                cache.update();
                const double log_l_plus = block->evaluate();

                const double mu_hat = mu_x_true - delta * (log_l_plus - log_l_minus) / (2.0 * (log_l_plus - 2.0 * log_l_0 + log_l_minus));

                static const double tolerance = 1.0e-4;

                TEST_CHECK_NEARLY_EQUAL(mu_hat, mu_x_true, tolerance);
                TEST_CHECK_NEARLY_EQUAL(log_l_0 - log_l_minus, 0.5, tolerance);
                TEST_CHECK_NEARLY_EQUAL(log_l_0 - log_l_plus, 0.5, tolerance);
            }
    } unbinned_likelihood_2d_test;

    // A clone must not hold a span into the parent's grid, nor depend on the parent's PDF or
    // cache in any way. Clone into a fresh cache, destroy the parent block and PDF, then update the
    // clone's own cache and evaluate it.
    class UnbinnedLikelihoodCloneTest : public TestCase
    {
        public:
            UnbinnedLikelihoodCloneTest() :
                TestCase("unbinned_likelihood_clone_test")
            {
            }

            virtual void
            run() const
            {
                Parameters      p = Parameters::Defaults();
                ObservableCache cache(p);

                static const std::size_t M     = 128;
                static const double      x_min = -15.0;
                static const double      x_max = +15.0;

                auto pdf = std::make_shared<DetectorLevelPDF>(cache,
                                                              "TestGaussian1D::P(x)",
                                                              Options{
                },
                                                              std::vector<DetectorLevelPDF::Axis>{ DetectorLevelPDF::Axis{ "x", x_min, x_max, M } },
                                                              "<<TestGaussianResolution1D::UnnormalizedPDF(x)>>");

                const std::vector<double> observations{ -1.0, 0.0, 1.5 };

                auto block = LogLikelihoodBlock::Unbinned1D(cache, pdf, observations);

                cache.update();
                const double expected = block->evaluate();

                Parameters      p_clone = p.clone();
                ObservableCache cache_clone(p_clone);
                auto            block_clone = block->clone(cache_clone);

                // Destroy the parent block and PDF; the clone must not depend on either.
                pdf.reset();
                block.reset();

                cache_clone.update();

                TEST_CHECK_NEARLY_EQUAL(block_clone->evaluate(), expected, 1.0e-10);
            }
    } unbinned_likelihood_clone_test;
} // namespace eos
