/*
 * Copyright (c) 2019 Stephan Kürten
 * Copyright (c) 2019 Danny van Dyk
 * Copyright (c) 2021 Méril Reboud
 * Copyright (c) 2026 Simon Mutke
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

#ifndef EOS_GUARD_EOS_UTILS_KMATRIX_IMPL_HH
#define EOS_GUARD_EOS_UTILS_KMATRIX_IMPL_HH 1

#include <eos/maths/complex.hh>
#include <eos/maths/power-of.hh>
#include <eos/utils/kinematic.hh>
#include <eos/utils/kmatrix.hh>
#include <eos/utils/quantum-numbers.hh>

#include <gsl/gsl_blas.h>
#include <gsl/gsl_complex.h>
#include <gsl/gsl_complex_math.h>
#include <gsl/gsl_linalg.h>
#include <gsl/gsl_matrix.h>
#include <gsl/gsl_vector.h>

#include <limits>

namespace eos
{
    template <unsigned nchannels_, unsigned nresonances_, unsigned npvectors_>
    KMatrix<nchannels_, nresonances_, npvectors_>::KMatrix(std::array<std::shared_ptr<KMatrix::Channel>, nchannels_>     channels,
                                                           std::array<std::shared_ptr<KMatrix::Resonance>, nresonances_> resonances,
                                                           std::array<std::shared_ptr<KMatrix::PVector>, npvectors_>     pvectors,
                                                           std::array<std::array<Parameter, nchannels_>, nchannels_>     bkgcst,
                                                           std::array<std::array<Parameter, nchannels_>, npvectors_> bkgcstpvec, const std::string & prefix) :
        _channels(channels),
        _resonances(resonances),
        _pvectors(pvectors),
        _bkgcst(bkgcst),
        _bkgcstpvec(bkgcstpvec),
        _prefix(prefix),
        _Khat(gsl_matrix_complex_calloc(nchannels_, nchannels_)),
        _That(gsl_matrix_complex_calloc(nchannels_, nchannels_)),
        _Phat(gsl_vector_complex_calloc(nchannels_)),
        _Ahat(gsl_vector_complex_calloc(nchannels_)),
        _tmp_1(gsl_matrix_complex_calloc(nchannels_, nchannels_)),
        _tmp_2(gsl_matrix_complex_calloc(nchannels_, nchannels_)),
        _perm(gsl_permutation_calloc(nchannels_))
    {
        // Perform size checks
        if (channels.size() != nchannels_)
        {
            throw InternalError("The size of the channels array does not match nchannels_.");
        }
        if (bkgcst.size() != nchannels_)
        {
            throw InternalError("The array of background constants is not valid");
        }
        if (bkgcst.size() != 0 and bkgcst[0].size() != nchannels_)
        {
            throw InternalError("The array of background constants is not valid");
        }
        if (resonances.size() != nresonances_)
        {
            throw InternalError("The size of the resonances array does not match nresonances_.");
        }
        if (pvectors.size() != npvectors_)
        {
            throw InternalError("The size of the pvectors array does not match npvectors_.");
        }
        if (bkgcstpvec.size() != npvectors_)
        {
            throw InternalError("The array of P-vector background constants is not valid");
        }
        if (bkgcstpvec.size() != 0 and bkgcstpvec[0].size() != nchannels_)
        {
            throw InternalError("The array of P-vector background constants is not valid");
        }

        // Perform pointer checks
        if (_Khat == nullptr)
        {
            throw std::bad_alloc();
        }
        if (_That == nullptr)
        {
            throw std::bad_alloc();
        }
        if (_Phat == nullptr)
        {
            throw std::bad_alloc();
        }
        if (_Ahat == nullptr)
        {
            throw std::bad_alloc();
        }
        if (_tmp_1 == nullptr)
        {
            throw std::bad_alloc();
        }
        if (_tmp_2 == nullptr)
        {
            throw std::bad_alloc();
        }
        if (_perm == nullptr)
        {
            throw std::bad_alloc();
        }
    }

    template <unsigned nchannels_, unsigned nresonances_, unsigned npvectors_> KMatrix<nchannels_, nresonances_, npvectors_>::~KMatrix()
    {
        if (_perm)
        {
            gsl_permutation_free(_perm);
        }
        _perm = nullptr;

        if (_tmp_1)
        {
            gsl_matrix_complex_free(_tmp_1);
        }
        _tmp_1 = nullptr;

        if (_tmp_2)
        {
            gsl_matrix_complex_free(_tmp_2);
        }
        _tmp_2 = nullptr;

        if (_Ahat)
        {
            gsl_vector_complex_free(_Ahat);
        }
        _Ahat = nullptr;

        if (_Phat)
        {
            gsl_vector_complex_free(_Phat);
        }
        _Phat = nullptr;

        if (_That)
        {
            gsl_matrix_complex_free(_That);
        }
        _That = nullptr;

        if (_Khat)
        {
            gsl_matrix_complex_free(_Khat);
        }
        _Khat = nullptr;
    }

    // Adapt s to avoid resonances masses
    template <unsigned nchannels_, unsigned nresonances_, unsigned npvectors_>
    complex<double>
    KMatrix<nchannels_, nresonances_, npvectors_>::adapt_s(const complex<double> s) const
    {
        // Disallowed range around resonance masses
        const double minimal_distance = 1.0e-7;
        const auto & resonances       = this->_resonances;

        complex<double> adapted_s = s;

        for (size_t a = 0; a < nresonances_; ++a)
        {
            const double mres_a = resonances[a]->_m;

            for (size_t b = 0; b < a; ++b)
            {
                const double mres_b = resonances[b]->_m;

                if (abs(mres_a * mres_a - mres_b * mres_b) < minimal_distance)
                {
                    throw InternalError("The resonances masses are degenerate.");
                }
            }

            if (abs(mres_a * mres_a - s) < minimal_distance) [[unlikely]]
            {
                if (real(s) > mres_a * mres_a)
                {
                    adapted_s = mres_a * mres_a + minimal_distance;
                }
                else
                {
                    adapted_s = mres_a * mres_a - minimal_distance;
                }
            }
        }

        return adapted_s;
    }

    // Return the row corresponding to the index rowindex of the T matrix defined as T = n * (1 - i * K * rho * n * n)^(-1) * K * n
    // If second_sheet is set to true, the calculation is performed on the second Riemann sheet
    template <unsigned nchannels_, unsigned nresonances_, unsigned npvectors_>
    std::array<complex<double>, nchannels_>
    KMatrix<nchannels_, nresonances_, npvectors_>::tmatrix_row(unsigned rowindex, complex<double> _s, RiemannSheet<nchannels_> second_sheet) const
    {
        std::array<complex<double>, nchannels_> tmatrixrow;
        std::array<complex<double>, nchannels_> nfactors;
        const auto &                            channels   = this->_channels;
        const auto &                            resonances = this->_resonances;
        const auto &                            bkgcst     = this->_bkgcst;
        // Adapt s to avoid pole in the K matrix
        const complex<double>                   s          = adapt_s(_s);

        gsl_matrix_complex_set_zero(_tmp_1);
        gsl_matrix_complex_set_zero(_tmp_2);

        for (size_t i = 0; i < nchannels_; ++i)
        {
            const unsigned        li    = channels[i]->_l_orbital;
            const double          q0    = channels[i]->_q0.evaluate();
            const complex<double> mi1_2 = power_of<2>(channels[i]->_m1());
            const complex<double> mi2_2 = power_of<2>(channels[i]->_m2());

            // Momentum of particles in their center-of-momentum frame
            const complex<double> q = 0.5 * sqrt(eos::lambda(s, mi1_2, mi2_2)) / sqrt(s);

            // Blatt-Weisskopf factors, cf eq. (50.26)
            const complex<double> Fi = kmatrix_utils::blatt_weisskopf_factor(li, q / q0);

            nfactors[i] = pow(q / q0, li) * Fi;
        }

        /////////////////////////////////////////////////////////////
        // 1. Fill tmp_1 = analytic continuation of (i * rho * n * n)
        /////////////////////////////////////////////////////////////
        for (size_t i = 0; i < nchannels_; ++i)
        {
            complex<double> entry = channels[i]->chew_mandelstam(s);

            if (second_sheet[i])
            {
                entry -= channels[i]->chew_mandelstam_disc(s);
            }

            gsl_matrix_complex_set(_tmp_1, i, i, gsl_complex_rect(entry.real(), entry.imag()));
        }

        ///////////////
        // 2. Fill Khat
        ///////////////
        for (size_t i = 0; i < nchannels_; ++i)
        {
            for (size_t j = 0; j < nchannels_; ++j)
            {
                complex<double> entry = complex<double>(bkgcst[i][j].evaluate(), 0.0);

                for (size_t a = 0; a < nresonances_; ++a)
                {
                    const complex<double> mres_2 = power_of<2>(resonances[a]->_m());

                    Parameter g0rci = channels[i]->_g0s[a];
                    Parameter g0rcj = channels[j]->_g0s[a];

                    entry += g0rci * g0rcj / (mres_2 - s);
                }

                gsl_matrix_complex_set(_Khat, i, j, gsl_complex_rect(entry.real(), entry.imag()));
            }
        }

        //////////////////
        // 3. Compute That
        //////////////////
        static const gsl_complex one      = gsl_complex_rect(1.0, 0.0);
        static const gsl_complex minusone = gsl_complex_rect(-1.0, 0.0);
        static const gsl_complex zero     = gsl_complex_rect(0.0, 0.0);

        // 3a. Set 1.0 to the diagonal elements of tmp_2
        for (unsigned i = 0; i < nchannels_; ++i)
        {
            gsl_matrix_complex_set(_tmp_2, i, i, one);
        }

        // 3b. multiply Khat with - (i * rho * n * n) from the right, add one and assign to tmp_2
        // -> tmp_2 = tmp_2 - Khat * tmp_1; tmp_1 = i * rho * n * n
        gsl_blas_zgemm(CblasNoTrans, CblasNoTrans, minusone, _Khat, _tmp_1, one, _tmp_2);

        // 3c. invert tmp_2 and assign the result to tmp_1
        int signum = 0;
        gsl_permutation_init(_perm);
        gsl_linalg_complex_LU_decomp(_tmp_2, _perm, &signum);
        gsl_linalg_complex_LU_invert(_tmp_2, _perm, _tmp_1);

        // 3d. calculate That = 1 / (1 - i * Khat * rho * n * n) * Khat + zero * That
        //                    = tmp_1 * Khat + zero * That
        gsl_blas_zgemm(CblasNoTrans, CblasNoTrans, one, _tmp_1, _Khat, zero, _That);

        // 3e. Multiply That by n from the left and from the right
        for (unsigned i = 0; i < nchannels_; ++i)
        {
            for (unsigned j = 0; j < nchannels_; ++j)
            {
                auto thatentry = gsl_matrix_complex_get(_That, i, j);
                auto ninj      = gsl_complex_rect(real(nfactors[i] * nfactors[j]), imag(nfactors[i] * nfactors[j]));
                thatentry      = gsl_complex_mul(thatentry, ninj);
                gsl_matrix_complex_set(_That, i, j, thatentry);
            }
        }

        ///////////////////
        // 4. Extract T matrix row
        ///////////////////
        for (size_t i = 0; i < nchannels_; ++i)
        {
            gsl_complex     value = gsl_matrix_complex_get(_That, rowindex, i);
            complex<double> cvalue(GSL_REAL(value), GSL_IMAG(value));
            tmatrixrow[i] = cvalue;
        }

        return tmatrixrow;
    }

    // Return the production amplitude corresponding to the P-vector of index pvecindex defined as A = n * (1 - i * K * rho * n * n)^(-1) * P
    // If second_sheet is set to true, the calculation is performed on the second Riemann sheet
    template <unsigned nchannels_, unsigned nresonances_, unsigned npvectors_>
    std::array<complex<double>, nchannels_>
    KMatrix<nchannels_, nresonances_, npvectors_>::prod_ampl(unsigned pvecindex, complex<double> _s, RiemannSheet<nchannels_> second_sheet) const
    {
        std::array<complex<double>, nchannels_> prodampl;
        std::array<complex<double>, nchannels_> nfactors;
        const auto &                            channels   = this->_channels;
        const auto &                            resonances = this->_resonances;
        const auto &                            pvectors   = this->_pvectors;
        const auto &                            bkgcst     = this->_bkgcst;
        const auto &                            bkgcstpvec = this->_bkgcstpvec;
        // Adapt s to avoid pole in the K matrix
        const complex<double>                   s          = adapt_s(_s);

        gsl_matrix_complex_set_zero(_tmp_1);
        gsl_matrix_complex_set_zero(_tmp_2);

        for (size_t i = 0; i < nchannels_; ++i)
        {
            const unsigned        li    = channels[i]->_l_orbital;
            const double          q0    = channels[i]->_q0.evaluate();
            const complex<double> mi1_2 = power_of<2>(channels[i]->_m1());
            const complex<double> mi2_2 = power_of<2>(channels[i]->_m2());

            // Momentum of particles in their center-of-momentum frame
            const complex<double> q = 0.5 * sqrt(eos::lambda(s, mi1_2, mi2_2)) / sqrt(s);

            // Blatt-Weisskopf factors, cf eq. (50.26)
            const complex<double> Fi = kmatrix_utils::blatt_weisskopf_factor(li, q / q0);

            nfactors[i] = pow(q / q0, li) * Fi;
        }

        /////////////////////////////////////////////////////////////
        // 1. Fill tmp_1 = analytic continuation of (i * rho * n * n)
        /////////////////////////////////////////////////////////////
        for (size_t i = 0; i < nchannels_; ++i)
        {
            complex<double> entry = channels[i]->chew_mandelstam(s);

            if (second_sheet[i])
            {
                entry -= channels[i]->chew_mandelstam_disc(s);
            }

            gsl_matrix_complex_set(_tmp_1, i, i, gsl_complex_rect(entry.real(), entry.imag()));
        }

        ///////////////
        // 2a. Fill Khat
        ///////////////
        for (size_t i = 0; i < nchannels_; ++i)
        {
            for (size_t j = 0; j < nchannels_; ++j)
            {
                complex<double> entry = complex<double>(bkgcst[i][j].evaluate(), 0.0);

                for (size_t a = 0; a < nresonances_; ++a)
                {
                    const complex<double> mres_2 = power_of<2>(resonances[a]->_m());

                    Parameter g0rci = channels[i]->_g0s[a];
                    Parameter g0rcj = channels[j]->_g0s[a];

                    entry += g0rci * g0rcj / (mres_2 - s);
                }

                gsl_matrix_complex_set(_Khat, i, j, gsl_complex_rect(entry.real(), entry.imag()));
            }
        }

        ///////////////
        // 2b. Fill Phat
        ///////////////
        for (size_t i = 0; i < nchannels_; ++i)
        {
            complex<double> entry = complex<double>(bkgcstpvec[pvecindex][i].evaluate(), 0.0);

            for (size_t a = 0; a < nresonances_; ++a)
            {
                const complex<double> mres_2 = power_of<2>(resonances[a]->_m());

                Parameter g0rci   = channels[i]->_g0s[a];
                Parameter alpha0r = pvectors[pvecindex]->_alpha0s[a];

                entry += alpha0r * g0rci / (mres_2 - s);
            }

            gsl_vector_complex_set(_Phat, i, gsl_complex_rect(entry.real(), entry.imag()));
        }

        //////////////////
        // 3. Compute Ahat
        //////////////////
        static const gsl_complex one      = gsl_complex_rect(1.0, 0.0);
        static const gsl_complex minusone = gsl_complex_rect(-1.0, 0.0);
        static const gsl_complex zero     = gsl_complex_rect(0.0, 0.0);

        // 3a. Set 1.0 to the diagonal elements of tmp_2
        for (unsigned i = 0; i < nchannels_; ++i)
        {
            gsl_matrix_complex_set(_tmp_2, i, i, one);
        }

        // 3b. multiply Khat with - (i * rho * n * n) from the right, add one and assign to tmp_2
        // -> tmp_2 = tmp_2 - Khat * tmp_1; tmp_1 = i * rho * n * n
        gsl_blas_zgemm(CblasNoTrans, CblasNoTrans, minusone, _Khat, _tmp_1, one, _tmp_2);

        // 3c. invert tmp_2 and assign the result to tmp_1
        int signum = 0;
        gsl_permutation_init(_perm);
        gsl_linalg_complex_LU_decomp(_tmp_2, _perm, &signum);
        gsl_linalg_complex_LU_invert(_tmp_2, _perm, _tmp_1);

        // 3d. calculate Ahat = 1 / (1 - i * Khat * rho * n * n) * Phat + zero * Ahat
        //                    = tmp_1 * Phat + zero * Ahat
        gsl_blas_zgemv(CblasNoTrans, one, _tmp_1, _Phat, zero, _Ahat);

        // 3e. Multiply Ahat by n from the left
        for (unsigned i = 0; i < nchannels_; ++i)
        {
            auto ahatentry = gsl_vector_complex_get(_Ahat, i);
            auto ni        = gsl_complex_rect(real(nfactors[i]), imag(nfactors[i]));
            ahatentry      = gsl_complex_mul(ahatentry, ni);
            gsl_vector_complex_set(_Ahat, i, ahatentry);
        }

        ///////////////////
        // 4. Extract A vector
        ///////////////////
        for (size_t i = 0; i < nchannels_; ++i)
        {
            gsl_complex     value = gsl_vector_complex_get(_Ahat, i);
            complex<double> cvalue(GSL_REAL(value), GSL_IMAG(value));
            prodampl[i] = cvalue;
        }

        return prodampl;
    }

    template <unsigned nchannels_, unsigned nresonances_, unsigned npvectors_>
    double
    KMatrix<nchannels_, nresonances_, npvectors_>::partial_width(unsigned resonance, unsigned channel) const
    {
        double mres = this->_resonances[resonance]->_m;
        double rho  = std::real(this->_channels[channel]->rho(mres * mres));

        return power_of<2>((double) this->_channels[channel]->_g0s[resonance]) / mres * rho;
    }

    template <unsigned nchannels_, unsigned nresonances_, unsigned npvectors_>
    double
    KMatrix<nchannels_, nresonances_, npvectors_>::partial_width_pvec(unsigned resonance, unsigned pvector) const
    {
        double mres = this->_resonances[resonance]->_m;

        return power_of<2>((double) this->_pvectors[pvector]->_alpha0s[resonance]) / mres / 16.0 / M_PI;
    }

    template <unsigned nchannels_, unsigned nresonances_, unsigned npvectors_>
    double
    KMatrix<nchannels_, nresonances_, npvectors_>::width(unsigned resonance) const
    {
        double result = 0.0;

        for (size_t i = 0; i < nchannels_; i++)
        {
            result += KMatrix<nchannels_, nresonances_, npvectors_>::partial_width(resonance, i);
        }

        return result;
    }

    template <unsigned nchannels_, unsigned nresonances_, unsigned npvectors_>
    double
    KMatrix<nchannels_, nresonances_, npvectors_>::spectral_function(unsigned resonance, const double & s) const
    {
        double mres = this->_resonances[resonance]->_m;

        complex<double> denom = s - power_of<2>(mres);

        for (unsigned channel = 0; channel < nchannels_; channel++)
        {
            complex<double> chew_mandelstam = this->_channels[channel]->chew_mandelstam(s);

            denom += power_of<2>((double) this->_channels[channel]->_g0s[resonance]) * chew_mandelstam;
        }

        return -1.0 / M_PI * imag(1.0 / denom);
    }
} // namespace eos

#endif
