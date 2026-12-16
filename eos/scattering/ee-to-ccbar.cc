/*
 * Copyright (c) 2023 Méril Reboud
 * Copyright (c) 2025-2026 Danny van Dyk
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

#include <eos/maths/complex.hh>
#include <eos/scattering/ee-to-ccbar.hh>
#include <eos/utils/destringify.hh>
#include <eos/utils/kinematic.hh>
#include <eos/utils/kmatrix-impl.hh>
#include <eos/utils/log.hh>
#include <eos/utils/options.hh>
#include <eos/utils/parameters.hh>
#include <eos/utils/private_implementation_pattern-impl.hh>
#include <eos/utils/quantum-numbers.hh>

#include <array>
#include <map>
#include <memory>
#include <vector>

namespace eos
{

    template <> struct Implementation<EEToCCBar>
    {
            UsedParameter hbar;
            UsedParameter alpha_em;
            UsedParameter m_e;
            UsedParameter m_eff;
            UsedParameter m_D0;
            UsedParameter m_Dp;
            UsedParameter m_Dst0;
            UsedParameter m_Dstp;
            UsedParameter m_Ds;
            UsedParameter m_Dsts;

            enum class Symmetry
            {
                none,
                isospin,
                su3f
            };

            RestrictedOption opt_assume_symmetry;
            Symmetry         assume_symmetry;

            inline static const std::array<std::string, 5> resonance_names = { "J/psi", "psi(2S)", "psi(3770)", "psi(4040)", "psi(4160)" };

            enum Resonances
            {
                Jpsi = 0,
                psi2S,
                psi3770,
                psi4040,
                psi4160
            };

            inline static const std::array<std::string, 17> channel_names = { "eff(Jpsi)",        "eff(2S)",       "D^0Dbar^0",     "D^+D^-",           "eff(3770)",
                                                                              "D^*0Dbar^0",       "D^*+D^-",       "D_s^+D_s^-",    "D^*0Dbar^*0(1P1)", "D^*0Dbar^*0(5P1)",
                                                                              "D^*0Dbar^*0(5F1)", "D^*+D^*-(1P1)", "D^*+D^*-(5P1)", "D^*+D^*-(5F1)",    "eff(4040)",
                                                                              "D_s^*+D_s^-",      "eff(4160)" };

            enum Channels
            {
                effJpsi = 0,
                eff2S,
                D0Dbar0,
                DpDm,
                eff3770,
                Dst0D0bar,
                DstpDm,
                DsDs,
                Dst0Dst0bar1P1,
                Dst0Dst0bar5P1,
                Dst0Dst0bar5F1,
                DstpDstm1P1,
                DstpDstm5P1,
                DstpDstm5F1,
                eff4040,
                DstsDs,
                eff4160
            };

            inline static const std::array<std::string, 1> pvector_names = { "e^+e^-" };

            enum PVectors
            {
                ee = 0
            };

            // Resonance masses
            std::array<UsedParameter, EEToCCBar::nresonances> m;

            // Channel-Resonance couplings
            std::array<std::array<UsedParameter, EEToCCBar::nchannels>, EEToCCBar::nresonances> g0;

            // Channels barrier factors scales
            std::array<UsedParameter, EEToCCBar::nchannels> q;

            // Production Channel-Resonance couplings
            std::array<std::array<UsedParameter, EEToCCBar::npvectors>, EEToCCBar::nresonances> alpha0;

            // Non resonant contributions to the K matrix
            std::array<std::array<UsedParameter, EEToCCBar::nchannels>, EEToCCBar::nchannels> bkgcst;

            // Non resonant contributions to the P vectors
            std::array<std::array<UsedParameter, EEToCCBar::nchannels>, EEToCCBar::npvectors> bkgcstpvec;

            // R_uds
            UsedParameter Rconstant;

            // Normalization of the exclusive channels
            UsedParameter exclusive_norm;

            std::shared_ptr<KMatrix<EEToCCBar::nchannels, EEToCCBar::nresonances, EEToCCBar::npvectors>> K;

            using IntermediateResult = EEToCCBar::IntermediateResult;
            IntermediateResult _intermediate_result;

            template <typename T, T... indices>
            auto
            _resonance_masses(const Parameters & p, ParameterUser & u, std::integer_sequence<T, indices...>) -> std::array<UsedParameter, sizeof...(indices)>
            {
                static_assert(sizeof...(indices) <= resonance_names.size(), "The number of requested resonances is larger than the number of resonance names.");

                return std::array<UsedParameter, sizeof...(indices)>{ { UsedParameter(p["mass::" + resonance_names[indices]], u)... } };
            }

            template <typename T, T... indices>
            auto
            _channel_effective_momentum(const Parameters & p, ParameterUser & u, std::integer_sequence<T, indices...>) -> std::array<UsedParameter, sizeof...(indices)>
            {
                static_assert(sizeof...(indices) <= channel_names.size(), "The number of requested channels is larger than the number of channel names.");

                // clang-format off
                return std::array<UsedParameter, sizeof...(indices)>
                {{
                    // TODO: The q0 widths can be made channel dependent.
                    // But in order to fit them all with one single parameter, we use a common parameter "ee->ccbar::q_0".
                    // Once EOS provides a way of aliasing parameters, we can use the following line
                    // UsedParameter(p["ee->ccbar::q_0(" + channel_names[indices] + ")"], u)...
                    // Here we use a trick to allow C++ to expand the indices: the void followed by a coma is ignored,
                    // and this line only instentiate an array of `UsedParameter(p["ee->ccbar::q_0"], u)`
                    (static_cast<void>(indices), UsedParameter(p["ee->ccbar::q_0"], u))...
                }};
                // clang-format on
            }

            static Symmetry
            _symmetry(const std::string & value)
            {
                static const std::map<std::string, Symmetry> symmetries = {
                    {    "none",    Symmetry::none },
                    { "isospin", Symmetry::isospin },
                    {    "su3f",    Symmetry::su3f }
                };

                return symmetries.at(value);
            }

            long unsigned
            _filter_channel_index(Channels channel)
            {
                if (Symmetry::isospin == assume_symmetry)
                {
                    switch (channel)
                    {
                        case DpDm:        return D0Dbar0;
                        case DstpDm:      return Dst0D0bar;
                        case DstpDstm1P1: return Dst0Dst0bar1P1;
                        case DstpDstm5P1: return Dst0Dst0bar5P1;
                        case DstpDstm5F1: return Dst0Dst0bar5F1;

                        default: return channel;
                    }
                }
                else if (Symmetry::su3f == assume_symmetry)
                {
                    switch (channel)
                    {
                        case DpDm:
                        case DsDs:        return D0Dbar0;
                        case DstpDm:      return Dst0D0bar;
                        case DstsDs:      return Dst0D0bar;
                        case DstpDstm1P1: return Dst0Dst0bar1P1;
                        case DstpDstm5P1: return Dst0Dst0bar5P1;
                        case DstpDstm5F1: return Dst0Dst0bar5F1;

                        default: return channel;
                    }
                }
                else
                {
                    switch (channel)
                    {
                        default: return channel;
                    }
                }
            }

            long unsigned
            _filter_pvector_index(PVectors pvector)
            {
                switch (pvector)
                {
                    default: return pvector;
                }
            }

            template <typename T, T... column_indices>
            auto
            _g0_row(const Parameters & p, ParameterUser & u, T row_index, std::integer_sequence<T, column_indices...>) -> std::array<UsedParameter, sizeof...(column_indices)>
            {
                static_assert(sizeof...(column_indices) <= channel_names.size(), "The number of requested channels is larger than the number of channel names.");

                return std::array<UsedParameter, sizeof...(column_indices)>{
                    { UsedParameter(p["ee->ccbar::g0(" + resonance_names[row_index] + "," + channel_names[_filter_channel_index(Channels(column_indices))] + ")"], u)... }
                };
            }

            template <typename T, T... row_indices, T... column_indices>
            auto
            _g0_matrix(const Parameters & p, ParameterUser & u, std::integer_sequence<T, row_indices...>, std::integer_sequence<T, column_indices...> column_seq)
                    -> std::array<std::array<UsedParameter, sizeof...(column_indices)>, sizeof...(row_indices)>
            {
                static_assert(sizeof...(row_indices) <= resonance_names.size(), "The number of requested resonances is larger than the number of resonance names.");

                return std::array<std::array<UsedParameter, sizeof...(column_indices)>, sizeof...(row_indices)>{ { _g0_row(p, u, row_indices, column_seq)... } };
            }

            template <typename T, T... column_indices>
            auto
            _alpha0_row(const Parameters & p, ParameterUser & u, T row_index, std::integer_sequence<T, column_indices...>) -> std::array<UsedParameter, sizeof...(column_indices)>
            {
                static_assert(sizeof...(column_indices) <= pvector_names.size(), "The number of requested pvectors is larger than the number of pvector names.");

                return std::array<UsedParameter, sizeof...(column_indices)>{
                    { UsedParameter(p["ee->ccbar::g0(" + resonance_names[row_index] + "," + pvector_names[_filter_pvector_index(PVectors(column_indices))] + ")"], u)... }
                };
            }

            template <typename T, T... row_indices, T... column_indices>
            auto
            _alpha0_matrix(const Parameters & p, ParameterUser & u, std::integer_sequence<T, row_indices...>, std::integer_sequence<T, column_indices...> column_seq)
                    -> std::array<std::array<UsedParameter, sizeof...(column_indices)>, sizeof...(row_indices)>
            {
                static_assert(sizeof...(row_indices) <= resonance_names.size(), "The number of requested resonances is larger than the number of resonance names.");

                return std::array<std::array<UsedParameter, sizeof...(column_indices)>, sizeof...(row_indices)>{ { _alpha0_row(p, u, row_indices, column_seq)... } };
            }

            template <typename T>
            std::string
            _channel_name_tuple(const T & a, const T & b)
            {
                // Map before ordering, since the symmetry mappings can reverse the order of two channels
                const auto fa = _filter_channel_index(Channels(a));
                const auto fb = _filter_channel_index(Channels(b));

                if (fb > fa)
                {
                    return "(" + channel_names[fa] + "," + channel_names[fb] + ")";
                }

                return "(" + channel_names[fb] + "," + channel_names[fa] + ")";
            }

            template <typename T, T... column_indices>
            auto
            _c_row(const Parameters & p, ParameterUser & u, T row_index, std::integer_sequence<T, column_indices...>) -> std::array<UsedParameter, sizeof...(column_indices)>
            {
                static_assert(sizeof...(column_indices) <= channel_names.size(), "The number of requested channels (column) is larger than the number of channel names.");

                return std::array<UsedParameter, sizeof...(column_indices)>{ { UsedParameter(p["ee->ccbar::c" + _channel_name_tuple(row_index, column_indices)], u)... } };
            }

            template <typename T, T... row_indices, T... column_indices>
            auto
            _c_matrix(const Parameters & p, ParameterUser & u, std::integer_sequence<T, row_indices...>, std::integer_sequence<T, column_indices...> column_seq)
                    -> std::array<std::array<UsedParameter, sizeof...(column_indices)>, sizeof...(row_indices)>
            {
                static_assert(sizeof...(row_indices) <= channel_names.size(), "The number of requested channels (row) is larger than the number of channel names.");

                return std::array<std::array<UsedParameter, sizeof...(column_indices)>, sizeof...(row_indices)>{ { _c_row(p, u, row_indices, column_seq)... } };
            }

            template <typename T, T... column_indices>
            auto
            _b_row(const Parameters & p, ParameterUser & u, T row_index, std::integer_sequence<T, column_indices...>) -> std::array<UsedParameter, sizeof...(column_indices)>
            {
                static_assert(sizeof...(column_indices) <= channel_names.size(), "The number of requested channels is larger than the number of channel names.");

                return std::array<UsedParameter, sizeof...(column_indices)>{ { UsedParameter(
                        p["ee->ccbar::c(" + pvector_names[_filter_pvector_index(PVectors(row_index))] + "," + channel_names[_filter_channel_index(Channels(column_indices))] + ")"],
                        u)... } };
            }

            template <typename T, T... row_indices, T... column_indices>
            auto
            _b_matrix(const Parameters & p, ParameterUser & u, std::integer_sequence<T, row_indices...>, std::integer_sequence<T, column_indices...> column_seq)
                    -> std::array<std::array<UsedParameter, sizeof...(column_indices)>, sizeof...(row_indices)>
            {
                static_assert(sizeof...(row_indices) <= pvector_names.size(), "The number of requested pvectors is larger than the number of pvector names.");

                return std::array<std::array<UsedParameter, sizeof...(column_indices)>, sizeof...(row_indices)>{ { _b_row(p, u, row_indices, column_seq)... } };
            }

            template <typename T, T... row_indices>
            auto
            _get_g0_column(T column_index, std::integer_sequence<T, row_indices...>) -> std::array<Parameter, sizeof...(row_indices)>
            {
                return std::array<Parameter, sizeof...(row_indices)>{ { g0[row_indices][column_index]... } };
            }

            template <typename T, T... row_indices>
            auto
            _get_alpha0_column(T column_index, std::integer_sequence<T, row_indices...>) -> std::array<Parameter, sizeof...(row_indices)>
            {
                return std::array<Parameter, sizeof...(row_indices)>{ { alpha0[row_indices][column_index]... } };
            }

            template <typename T, T... column_indices>
            auto
            _get_bkgcst_row(T row_index, std::integer_sequence<T, column_indices...>) -> std::array<Parameter, sizeof...(column_indices)>
            {
                return std::array<Parameter, sizeof...(column_indices)>{ { bkgcst[row_index][column_indices]... } };
            }

            template <typename T, T... row_indices, T... column_indices>
            auto
            _get_bkgcst_matrix(std::integer_sequence<T, row_indices...>, std::integer_sequence<T, column_indices...> column_seq)
                    -> std::array<std::array<Parameter, sizeof...(column_indices)>, sizeof...(row_indices)>
            {
                return std::array<std::array<Parameter, sizeof...(column_indices)>, sizeof...(row_indices)>{ { _get_bkgcst_row(row_indices, column_seq)... } };
            }

            template <typename T, T... column_indices>
            auto
            _get_bkgcst_pvec_row(T row_index, std::integer_sequence<T, column_indices...>) -> std::array<Parameter, sizeof...(column_indices)>
            {
                return std::array<Parameter, sizeof...(column_indices)>{ { bkgcstpvec[row_index][column_indices]... } };
            }

            template <typename T, T... row_indices, T... column_indices>
            auto
            _get_bkgcst_pvec_matrix(std::integer_sequence<T, row_indices...>, std::integer_sequence<T, column_indices...> column_seq)
                    -> std::array<std::array<Parameter, sizeof...(column_indices)>, sizeof...(row_indices)>
            {
                return std::array<std::array<Parameter, sizeof...(column_indices)>, sizeof...(row_indices)>{ { _get_bkgcst_pvec_row(row_indices, column_seq)... } };
            }

            static const std::vector<OptionSpecification> options;

            Implementation(const Parameters & p, const Options & o, ParameterUser & u) :
                hbar(p["QM::hbar"], u),
                alpha_em(p["QED::alpha_e(0)"], u),
                m_e(p["mass::e"], u),
                m_eff(p["ee->ccbar::effective_mass"], u),
                m_D0(p["mass::D^0"], u),
                m_Dp(p["mass::D^+"], u),
                m_Dst0(p["mass::D_u^*"], u),
                m_Dstp(p["mass::D_d^*"], u),
                m_Ds(p["mass::D_s"], u),
                m_Dsts(p["mass::D_s^*"], u),
                opt_assume_symmetry(o, options, "assume-symmetry"_ok),
                assume_symmetry(_symmetry(opt_assume_symmetry.value())),
                m(_resonance_masses(p, u, std::make_index_sequence<EEToCCBar::nresonances>())),
                g0(_g0_matrix(p, u, std::make_index_sequence<EEToCCBar::nresonances>(), std::make_index_sequence<EEToCCBar::nchannels>())),
                q(_channel_effective_momentum(p, u, std::make_index_sequence<EEToCCBar::nchannels>())),
                alpha0(_alpha0_matrix(p, u, std::make_index_sequence<EEToCCBar::nresonances>(), std::make_index_sequence<EEToCCBar::npvectors>())),
                bkgcst(_c_matrix(p, u, std::make_index_sequence<EEToCCBar::nchannels>(), std::make_index_sequence<EEToCCBar::nchannels>())),
                bkgcstpvec(_b_matrix(p, u, std::make_index_sequence<EEToCCBar::npvectors>(), std::make_index_sequence<EEToCCBar::nchannels>())),
                Rconstant(p["ee->ccbar::Rconstant"], u),
                exclusive_norm(p["ee->ccbar::exclusive_norm"], u)
            {
                if (o.has("assume-isospin"_ok))
                {
                    static const Log::OneTimeMessage message("[EEToCCBar]",
                                                             ll_warning,
                                                             "The option 'assume-isospin' is ignored; use 'assume-symmetry=isospin' or 'assume-symmetry=su3f' instead");
                }

                std::array<std::shared_ptr<KMatrix<EEToCCBar::nchannels, EEToCCBar::nresonances, EEToCCBar::npvectors>::Resonance>, EEToCCBar::nresonances> resonance_array;
                for (unsigned i = 0; i < EEToCCBar::nresonances; i++)
                {
                    resonance_array[i] = std::make_shared<CharmoniumResonance<EEToCCBar::nchannels, EEToCCBar::nresonances, EEToCCBar::npvectors>>(resonance_names[i], m[i]);
                }

                std::array<std::shared_ptr<KMatrix<EEToCCBar::nchannels, EEToCCBar::nresonances, EEToCCBar::npvectors>::Channel>, EEToCCBar::nchannels> channel_array;
                for (unsigned i = 0; i < EEToCCBar::nchannels; i++)
                {
                    switch (Channels(i))
                    {
                        case effJpsi:
                        case eff2S:
                        case eff3770:
                        case eff4040:
                        case eff4160:
                            channel_array[i] = std::make_shared<EffChannel<EEToCCBar::nchannels, EEToCCBar::nresonances, EEToCCBar::npvectors>>(
                                    channel_names[i],
                                    m_eff,
                                    m_eff,
                                    q[i],
                                    _get_g0_column(_filter_channel_index(Channels(i)), std::make_index_sequence<EEToCCBar::nresonances>()));
                            break;
                        case D0Dbar0:
                            channel_array[i] = std::make_shared<PWavePPChannel<EEToCCBar::nchannels, EEToCCBar::nresonances, EEToCCBar::npvectors>>(
                                    channel_names[i],
                                    m_D0,
                                    m_D0,
                                    q[i],
                                    _get_g0_column(_filter_channel_index(Channels(i)), std::make_index_sequence<EEToCCBar::nresonances>()));
                            break;
                        case DpDm:
                            channel_array[i] = std::make_shared<PWavePPChannel<EEToCCBar::nchannels, EEToCCBar::nresonances, EEToCCBar::npvectors>>(
                                    channel_names[i],
                                    m_Dp,
                                    m_Dp,
                                    q[i],
                                    _get_g0_column(_filter_channel_index(Channels(i)), std::make_index_sequence<EEToCCBar::nresonances>()));
                            break;
                        case Dst0D0bar:
                            channel_array[i] = std::make_shared<PWaveVPChannel<EEToCCBar::nchannels, EEToCCBar::nresonances, EEToCCBar::npvectors>>(
                                    channel_names[i],
                                    m_Dst0,
                                    m_D0,
                                    q[i],
                                    _get_g0_column(_filter_channel_index(Channels(i)), std::make_index_sequence<EEToCCBar::nresonances>()));
                            break;
                        case DstpDm:
                            channel_array[i] = std::make_shared<PWaveVPChannel<EEToCCBar::nchannels, EEToCCBar::nresonances, EEToCCBar::npvectors>>(
                                    channel_names[i],
                                    m_Dstp,
                                    m_Dp,
                                    q[i],
                                    _get_g0_column(_filter_channel_index(Channels(i)), std::make_index_sequence<EEToCCBar::nresonances>()));
                            break;
                        case DsDs:
                            channel_array[i] = std::make_shared<PWavePPChannel<EEToCCBar::nchannels, EEToCCBar::nresonances, EEToCCBar::npvectors>>(
                                    channel_names[i],
                                    m_Ds,
                                    m_Ds,
                                    q[i],
                                    _get_g0_column(_filter_channel_index(Channels(i)), std::make_index_sequence<EEToCCBar::nresonances>()));
                            break;
                        case Dst0Dst0bar1P1:
                        case Dst0Dst0bar5P1:
                            channel_array[i] = std::make_shared<PWaveVVChannel<EEToCCBar::nchannels, EEToCCBar::nresonances, EEToCCBar::npvectors>>(
                                    channel_names[i],
                                    m_Dst0,
                                    m_Dst0,
                                    q[i],
                                    _get_g0_column(_filter_channel_index(Channels(i)), std::make_index_sequence<EEToCCBar::nresonances>()));
                            break;
                        case Dst0Dst0bar5F1:
                            channel_array[i] = std::make_shared<FWaveVVChannel<EEToCCBar::nchannels, EEToCCBar::nresonances, EEToCCBar::npvectors>>(
                                    channel_names[i],
                                    m_Dst0,
                                    m_Dst0,
                                    q[i],
                                    _get_g0_column(_filter_channel_index(Channels(i)), std::make_index_sequence<EEToCCBar::nresonances>()));
                            break;
                        case DstpDstm1P1:
                        case DstpDstm5P1:
                            channel_array[i] = std::make_shared<PWaveVVChannel<EEToCCBar::nchannels, EEToCCBar::nresonances, EEToCCBar::npvectors>>(
                                    channel_names[i],
                                    m_Dstp,
                                    m_Dstp,
                                    q[i],
                                    _get_g0_column(_filter_channel_index(Channels(i)), std::make_index_sequence<EEToCCBar::nresonances>()));
                            break;
                        case DstpDstm5F1:
                            channel_array[i] = std::make_shared<FWaveVVChannel<EEToCCBar::nchannels, EEToCCBar::nresonances, EEToCCBar::npvectors>>(
                                    channel_names[i],
                                    m_Dstp,
                                    m_Dstp,
                                    q[i],
                                    _get_g0_column(_filter_channel_index(Channels(i)), std::make_index_sequence<EEToCCBar::nresonances>()));
                            break;
                        case DstsDs:
                            channel_array[i] = std::make_shared<PWaveVPChannel<EEToCCBar::nchannels, EEToCCBar::nresonances, EEToCCBar::npvectors>>(
                                    channel_names[i],
                                    m_Dsts,
                                    m_Ds,
                                    q[i],
                                    _get_g0_column(_filter_channel_index(Channels(i)), std::make_index_sequence<EEToCCBar::nresonances>()));
                            break;

                        default: throw InternalError("The number of requested channels (array) is larger than the number of known channel names.");
                    }
                }

                std::array<std::shared_ptr<KMatrix<EEToCCBar::nchannels, EEToCCBar::nresonances, EEToCCBar::npvectors>::PVector>, EEToCCBar::npvectors> pvector_array;
                for (unsigned i = 0; i < EEToCCBar::npvectors; i++)
                {
                    pvector_array[i] = std::make_shared<EEPVector<EEToCCBar::nchannels, EEToCCBar::nresonances, EEToCCBar::npvectors>>(
                            pvector_names[i],
                            _get_alpha0_column(_filter_pvector_index(PVectors(i)), std::make_index_sequence<EEToCCBar::nresonances>()));
                }

                K = std::shared_ptr<KMatrix<EEToCCBar::nchannels, EEToCCBar::nresonances, EEToCCBar::npvectors>>(
                        new KMatrix<EEToCCBar::nchannels, EEToCCBar::nresonances, EEToCCBar::npvectors>(
                                channel_array,
                                resonance_array,
                                pvector_array,
                                _get_bkgcst_matrix(std::make_index_sequence<EEToCCBar::nchannels>(), std::make_index_sequence<EEToCCBar::nchannels>()),
                                _get_bkgcst_pvec_matrix(std::make_index_sequence<EEToCCBar::npvectors>(), std::make_index_sequence<EEToCCBar::nchannels>()),
                                "e^+e^-->ccbar"));
            }

            const IntermediateResult *
            prepare(const complex<double> & E)
            {
                static const RiemannSheet<EEToCCBar::nchannels> all_second = []
                {
                    RiemannSheet<EEToCCBar::nchannels> result;
                    result.second_sheet.fill(true);
                    return result;
                }();

                // Amplitude on the first RS
                _intermediate_result.ee_prod_ampl  = K->prod_ampl(0, E * E);
                // Amplitude on the second RS
                _intermediate_result.ee_prod_ampl2 = K->prod_ampl(0, E * E, all_second);

                _intermediate_result.E = E;
                _intermediate_result.s = E * E;

                return &_intermediate_result;
            }

            double
            rho(const IntermediateResult * intermediate_result, const Channels & channel)
            {
                return std::real(K->_channels[channel]->rho(intermediate_result->s));
            }

            complex<double>
            chew_mandelstam(const IntermediateResult * intermediate_result, const Channels & channel)
            {
                return K->_channels[channel]->chew_mandelstam(intermediate_result->s);
            }

            complex<double>
            chew_mandelstam_II(const IntermediateResult * intermediate_result, const Channels & channel)
            {
                const complex<double> s = intermediate_result->s;

                return K->_channels[channel]->chew_mandelstam(s) - K->_channels[channel]->chew_mandelstam_disc(s);
            }

            inline double
            sigma_eetomumu_leading_order(const double & E)
            {
                // Conversion factor between GeV^2 and nb
                static const double speedoflight = 299792458.; // Exact value
                const double        GeVtonb      = 10.0 * power_of<2>(1.0e18 * hbar * speedoflight);

                return GeVtonb * 4.0 * M_PI * alpha_em * alpha_em / (3.0 * E * E);
            }

            // amplitude of ee -> channel
            complex<double>
            A_eetochannel(const IntermediateResult * intermediate_result, const Channels & channel)
            {
                // Get A[ee, channel]
                const complex<double> T1f = intermediate_result->ee_prod_ampl[channel];

                return T1f;
            }

            complex<double>
            A_II_eetochannel(const IntermediateResult * intermediate_result, const Channels & channel)
            {
                // Get A[ee, channel] on the second RS
                const complex<double> T1f = intermediate_result->ee_prod_ampl2[channel];

                return T1f;
            }

            // (2J + 1) / ((2s_1 + 1) (2s_2 + 1)) for a J = 1 state produced in unpolarised e^+e^- collisions
            static constexpr double spin_factor = 3.0 / 4.0;

            // Cross section for channels with a single helicity amplitude
            double
            sigma_eetochannel(const IntermediateResult * intermediate_result, const Channels & channel)
            {
                // Conversion factor between GeV^2 and nb
                static const double speedoflight = 299792458.; // Exact value
                const double        GeVtonb      = 10.0 * power_of<2>(1.0e18 * hbar * speedoflight);

                // Channel properties
                const double rhof = std::abs(K->_channels[channel]->rho(intermediate_result->s));

                return GeVtonb / std::abs(intermediate_result->s) * spin_factor * rhof * norm(A_eetochannel(intermediate_result, channel));
            }

            // Cross sections for VV, where three helicity states "TT", "TL", and "LL" play a role
            struct VVHelicities
            {
                    double tt, tl, ll;
            };

            VVHelicities
            sigma_eetoVVhelicity(const IntermediateResult * intermediate_result, const Channels & channel1P1, const Channels & channel5P1, const Channels & channel5F1)
            {
                // Conversion factor between GeV^2 and nb
                static const double speedoflight = 299792458.; // Exact value
                const double        GeVtonb      = 10.0 * power_of<2>(1.0e18 * hbar * speedoflight);

                // Channel properties
                const double rhof = std::abs(K->_channels[channel1P1]->rho(intermediate_result->s)); // Same phase space for all three channels

                const complex<double> a01 = A_eetochannel(intermediate_result, channel1P1);
                const complex<double> a21 = A_eetochannel(intermediate_result, channel5P1);
                const complex<double> a23 = A_eetochannel(intermediate_result, channel5F1);

                const double s3  = std::sqrt(3.0);
                const double s15 = std::sqrt(15.0);
                const double s10 = std::sqrt(10.0);

                const complex<double> Fpp = a01 / s3 - a21 / s15 + a23 / s10;
                const complex<double> Fp0 = -(s15 / 10.0) * a21 - (s10 / 10.0) * a23;
                const complex<double> F00 = -a01 / s3 - (2.0 / s15) * a21 + (2.0 / s10) * a23;

                const double sigmaTT = 2.0 * GeVtonb / std::abs(intermediate_result->s) * spin_factor * rhof * norm(Fpp);
                const double sigmaTL = 4.0 * GeVtonb / std::abs(intermediate_result->s) * spin_factor * rhof * norm(Fp0);
                const double sigmaLL = GeVtonb / std::abs(intermediate_result->s) * spin_factor * rhof * norm(F00);

                return VVHelicities{ sigmaTT, sigmaTL, sigmaLL };
            }

            // K matrix widths, they are not expected to match the experimental ones
            double
            res_partial_width(const Resonances & resonance, const Channels & channel)
            {
                return K->partial_width(resonance, channel);
            }

            double
            res_partial_width_pvec(const Resonances & resonance, const PVectors & pvector)
            {
                return K->partial_width_pvec(resonance, pvector);
            }

            double
            res_total_width(const Resonances & resonance)
            {
                return K->width(resonance);
            }

            // Ratios
            double
            R(const IntermediateResult * intermediate_result)
            {
                double total_sigma = 0.0;

                for (unsigned i = 1; i < EEToCCBar::nchannels; i++)
                {
                    total_sigma += sigma_eetochannel(intermediate_result, Channels(i));
                }

                return total_sigma / sigma_eetomumu_leading_order(abs(intermediate_result->E)) + Rconstant; // Add constant term
            }

            // Spectral function
            double
            spectral_function(const double E, const Resonances & resonance)
            {
                return K->spectral_function(resonance, E * E);
            }
    };

    EEToCCBar::EEToCCBar(const Parameters & parameters, const Options & options) :
        PrivateImplementationPattern<EEToCCBar>(new Implementation<EEToCCBar>(parameters, options, *this))
    {
    }

    EEToCCBar::~EEToCCBar() {}

    const std::vector<OptionSpecification> Implementation<EEToCCBar>::options{
        { "assume-symmetry"_ok, { "isospin"_ov, "su3f"_ov, "none"_ov }, "none"_ov },
    };

    const EEToCCBar::IntermediateResult *
    EEToCCBar::prepare(const double & E) const
    {
        return _imp->prepare(E);
    }

    const EEToCCBar::IntermediateResult *
    EEToCCBar::prepare_complex(const double & re_E, const double & im_E) const
    {
        return _imp->prepare(complex<double>(re_E, im_E));
    }

    using Resonances = Implementation<eos::EEToCCBar>::Resonances;
    using Channels   = Implementation<eos::EEToCCBar>::Channels;
    using PVectors   = Implementation<eos::EEToCCBar>::PVectors;

    double
    EEToCCBar::Jpsi_ee_width() const
    {
        return _imp->res_partial_width_pvec(Resonances::Jpsi, PVectors::ee);
    }

    double
    EEToCCBar::Jpsi_eff_width() const
    {
        return _imp->res_partial_width(Resonances::Jpsi, Channels::effJpsi);
    }

    double
    EEToCCBar::Jpsi_total_width() const
    {
        return _imp->res_total_width(Resonances::Jpsi);
    }

    double
    EEToCCBar::psi2S_ee_width() const
    {
        return _imp->res_partial_width_pvec(Resonances::psi2S, PVectors::ee);
    }

    double
    EEToCCBar::psi2S_eff_width() const
    {
        return _imp->res_partial_width(Resonances::psi2S, Channels::eff2S);
    }

    double
    EEToCCBar::psi2S_total_width() const
    {
        return _imp->res_total_width(Resonances::psi2S);
    }

    double
    EEToCCBar::psi3770_total_width() const
    {
        return _imp->res_total_width(Resonances::psi3770);
    }

    double
    EEToCCBar::psi3770_D0Dbar0_width() const
    {
        return _imp->res_partial_width(Resonances::psi3770, Channels::D0Dbar0);
    }

    double
    EEToCCBar::psi3770_DpDm_width() const
    {
        return _imp->res_partial_width(Resonances::psi3770, Channels::DpDm);
    }

    double
    EEToCCBar::psi3770_eff_width() const
    {
        return _imp->res_partial_width(Resonances::psi3770, Channels::eff3770);
    }

    double
    EEToCCBar::psi4040_total_width() const
    {
        return _imp->res_total_width(Resonances::psi4040);
    }

    double
    EEToCCBar::psi4040_eff_width() const
    {
        return _imp->res_partial_width(Resonances::psi4040, Channels::eff4040);
    }

    double
    EEToCCBar::psi4160_total_width() const
    {
        return _imp->res_total_width(Resonances::psi4160);
    }

    double
    EEToCCBar::psi4160_eff_width() const
    {
        return _imp->res_partial_width(Resonances::psi4160, Channels::eff4160);
    }

    double
    EEToCCBar::sigma_eetoeff(const EEToCCBar::IntermediateResult * ir) const
    {
        return _imp->exclusive_norm
               * (_imp->sigma_eetochannel(ir, Channels::effJpsi) + _imp->sigma_eetochannel(ir, Channels::eff2S) + _imp->sigma_eetochannel(ir, Channels::eff3770)
                  + _imp->sigma_eetochannel(ir, Channels::eff4040) + _imp->sigma_eetochannel(ir, Channels::eff4160));
    }

    double
    EEToCCBar::sigma_eetoD0Dbar0(const EEToCCBar::IntermediateResult * ir) const
    {
        return _imp->exclusive_norm * _imp->sigma_eetochannel(ir, Channels::D0Dbar0);
    }

    double
    EEToCCBar::sigma_eetoDpDm(const EEToCCBar::IntermediateResult * ir) const
    {
        return _imp->exclusive_norm * _imp->sigma_eetochannel(ir, Channels::DpDm);
    }

    double
    EEToCCBar::rho_eff(const EEToCCBar::IntermediateResult * ir) const
    {
        return _imp->rho(ir, Channels::eff3770);
    }

    double
    EEToCCBar::rho_D0Dbar0(const EEToCCBar::IntermediateResult * ir) const
    {
        return _imp->rho(ir, Channels::D0Dbar0);
    }

    double
    EEToCCBar::rho_DpDm(const EEToCCBar::IntermediateResult * ir) const
    {
        return _imp->rho(ir, Channels::DpDm);
    }

    double
    EEToCCBar::re_chew_mandelstam_eff(const EEToCCBar::IntermediateResult * ir) const
    {
        return real(_imp->chew_mandelstam(ir, Channels::eff3770));
    }

    double
    EEToCCBar::im_chew_mandelstam_eff(const EEToCCBar::IntermediateResult * ir) const
    {
        return imag(_imp->chew_mandelstam(ir, Channels::eff3770));
    }

    double
    EEToCCBar::re_chew_mandelstam_D0Dbar0(const EEToCCBar::IntermediateResult * ir) const
    {
        return real(_imp->chew_mandelstam(ir, Channels::D0Dbar0));
    }

    double
    EEToCCBar::im_chew_mandelstam_D0Dbar0(const EEToCCBar::IntermediateResult * ir) const
    {
        return imag(_imp->chew_mandelstam(ir, Channels::D0Dbar0));
    }

    double
    EEToCCBar::re_chew_mandelstam_DpDm(const EEToCCBar::IntermediateResult * ir) const
    {
        return real(_imp->chew_mandelstam(ir, Channels::DpDm));
    }

    double
    EEToCCBar::im_chew_mandelstam_DpDm(const EEToCCBar::IntermediateResult * ir) const
    {
        return imag(_imp->chew_mandelstam(ir, Channels::DpDm));
    }

    double
    EEToCCBar::re_chew_mandelstam_II_eff(const EEToCCBar::IntermediateResult * ir) const
    {
        return real(_imp->chew_mandelstam_II(ir, Channels::eff3770));
    }

    double
    EEToCCBar::im_chew_mandelstam_II_eff(const EEToCCBar::IntermediateResult * ir) const
    {
        return imag(_imp->chew_mandelstam_II(ir, Channels::eff3770));
    }

    double
    EEToCCBar::re_chew_mandelstam_II_D0Dbar0(const EEToCCBar::IntermediateResult * ir) const
    {
        return real(_imp->chew_mandelstam_II(ir, Channels::D0Dbar0));
    }

    double
    EEToCCBar::im_chew_mandelstam_II_D0Dbar0(const EEToCCBar::IntermediateResult * ir) const
    {
        return imag(_imp->chew_mandelstam_II(ir, Channels::D0Dbar0));
    }

    double
    EEToCCBar::re_chew_mandelstam_II_DpDm(const EEToCCBar::IntermediateResult * ir) const
    {
        return real(_imp->chew_mandelstam_II(ir, Channels::DpDm));
    }

    double
    EEToCCBar::im_chew_mandelstam_II_DpDm(const EEToCCBar::IntermediateResult * ir) const
    {
        return imag(_imp->chew_mandelstam_II(ir, Channels::DpDm));
    }

    double
    EEToCCBar::re_A_eetoeff(const EEToCCBar::IntermediateResult * ir) const
    {
        return real(_imp->A_eetochannel(ir, Channels::eff3770));
    }

    double
    EEToCCBar::im_A_eetoeff(const EEToCCBar::IntermediateResult * ir) const
    {
        return imag(_imp->A_eetochannel(ir, Channels::eff3770));
    }

    double
    EEToCCBar::re_A_eetoDpDm(const EEToCCBar::IntermediateResult * ir) const
    {
        return real(_imp->A_eetochannel(ir, Channels::DpDm));
    }

    double
    EEToCCBar::im_A_eetoDpDm(const EEToCCBar::IntermediateResult * ir) const
    {
        return imag(_imp->A_eetochannel(ir, Channels::DpDm));
    }

    double
    EEToCCBar::re_A_eetoD0Dbar0(const EEToCCBar::IntermediateResult * ir) const
    {
        return real(_imp->A_eetochannel(ir, Channels::D0Dbar0));
    }

    double
    EEToCCBar::im_A_eetoD0Dbar0(const EEToCCBar::IntermediateResult * ir) const
    {
        return imag(_imp->A_eetochannel(ir, Channels::D0Dbar0));
    }

    double
    EEToCCBar::re_A_II_eetoeff(const EEToCCBar::IntermediateResult * ir) const
    {
        return real(_imp->A_II_eetochannel(ir, Channels::eff3770));
    }

    double
    EEToCCBar::im_A_II_eetoeff(const EEToCCBar::IntermediateResult * ir) const
    {
        return imag(_imp->A_II_eetochannel(ir, Channels::eff3770));
    }

    double
    EEToCCBar::re_A_II_eetoDpDm(const EEToCCBar::IntermediateResult * ir) const
    {
        return real(_imp->A_II_eetochannel(ir, Channels::DpDm));
    }

    double
    EEToCCBar::im_A_II_eetoDpDm(const EEToCCBar::IntermediateResult * ir) const
    {
        return imag(_imp->A_II_eetochannel(ir, Channels::DpDm));
    }

    double
    EEToCCBar::re_A_II_eetoD0Dbar0(const EEToCCBar::IntermediateResult * ir) const
    {
        return real(_imp->A_II_eetochannel(ir, Channels::D0Dbar0));
    }

    double
    EEToCCBar::im_A_II_eetoD0Dbar0(const EEToCCBar::IntermediateResult * ir) const
    {
        return imag(_imp->A_II_eetochannel(ir, Channels::D0Dbar0));
    }

    double
    EEToCCBar::psi3770_spectral_function(const double & E) const
    {
        return _imp->spectral_function(E, Resonances::psi3770);
    }

    double
    EEToCCBar::psi4040_spectral_function(const double & E) const
    {
        return _imp->spectral_function(E, Resonances::psi4040);
    }

    double
    EEToCCBar::psi4160_spectral_function(const double & E) const
    {
        return _imp->spectral_function(E, Resonances::psi4160);
    }

    double
    EEToCCBar::R(const EEToCCBar::IntermediateResult * ir) const
    {
        return _imp->R(ir);
    }

    double
    EEToCCBar::rho_Dst0D0bar(const EEToCCBar::IntermediateResult * ir) const
    {
        return _imp->rho(ir, Channels::Dst0D0bar);
    }

    double
    EEToCCBar::re_chew_mandelstam_Dst0D0bar(const EEToCCBar::IntermediateResult * ir) const
    {
        return real(_imp->chew_mandelstam(ir, Channels::Dst0D0bar));
    }

    double
    EEToCCBar::im_chew_mandelstam_Dst0D0bar(const EEToCCBar::IntermediateResult * ir) const
    {
        return imag(_imp->chew_mandelstam(ir, Channels::Dst0D0bar));
    }

    double
    EEToCCBar::re_chew_mandelstam_II_Dst0D0bar(const EEToCCBar::IntermediateResult * ir) const
    {
        return real(_imp->chew_mandelstam_II(ir, Channels::Dst0D0bar));
    }

    double
    EEToCCBar::im_chew_mandelstam_II_Dst0D0bar(const EEToCCBar::IntermediateResult * ir) const
    {
        return imag(_imp->chew_mandelstam_II(ir, Channels::Dst0D0bar));
    }

    double
    EEToCCBar::re_A_eetoDst0D0bar(const EEToCCBar::IntermediateResult * ir) const
    {
        return real(_imp->A_eetochannel(ir, Channels::Dst0D0bar));
    }

    double
    EEToCCBar::im_A_eetoDst0D0bar(const EEToCCBar::IntermediateResult * ir) const
    {
        return imag(_imp->A_eetochannel(ir, Channels::Dst0D0bar));
    }

    double
    EEToCCBar::re_A_II_eetoDst0D0bar(const EEToCCBar::IntermediateResult * ir) const
    {
        return real(_imp->A_II_eetochannel(ir, Channels::Dst0D0bar));
    }

    double
    EEToCCBar::im_A_II_eetoDst0D0bar(const EEToCCBar::IntermediateResult * ir) const
    {
        return imag(_imp->A_II_eetochannel(ir, Channels::Dst0D0bar));
    }

    double
    EEToCCBar::sigma_eetoDst0D0bar(const EEToCCBar::IntermediateResult * ir) const
    {
        return _imp->exclusive_norm * _imp->sigma_eetochannel(ir, Channels::Dst0D0bar);
    }

    double
    EEToCCBar::rho_DstpDm(const EEToCCBar::IntermediateResult * ir) const
    {
        return _imp->rho(ir, Channels::DstpDm);
    }

    double
    EEToCCBar::re_chew_mandelstam_DstpDm(const EEToCCBar::IntermediateResult * ir) const
    {
        return real(_imp->chew_mandelstam(ir, Channels::DstpDm));
    }

    double
    EEToCCBar::im_chew_mandelstam_DstpDm(const EEToCCBar::IntermediateResult * ir) const
    {
        return imag(_imp->chew_mandelstam(ir, Channels::DstpDm));
    }

    double
    EEToCCBar::re_chew_mandelstam_II_DstpDm(const EEToCCBar::IntermediateResult * ir) const
    {
        return real(_imp->chew_mandelstam_II(ir, Channels::DstpDm));
    }

    double
    EEToCCBar::im_chew_mandelstam_II_DstpDm(const EEToCCBar::IntermediateResult * ir) const
    {
        return imag(_imp->chew_mandelstam_II(ir, Channels::DstpDm));
    }

    double
    EEToCCBar::re_A_eetoDstpDm(const EEToCCBar::IntermediateResult * ir) const
    {
        return real(_imp->A_eetochannel(ir, Channels::DstpDm));
    }

    double
    EEToCCBar::im_A_eetoDstpDm(const EEToCCBar::IntermediateResult * ir) const
    {
        return imag(_imp->A_eetochannel(ir, Channels::DstpDm));
    }

    double
    EEToCCBar::re_A_II_eetoDstpDm(const EEToCCBar::IntermediateResult * ir) const
    {
        return real(_imp->A_II_eetochannel(ir, Channels::DstpDm));
    }

    double
    EEToCCBar::im_A_II_eetoDstpDm(const EEToCCBar::IntermediateResult * ir) const
    {
        return imag(_imp->A_II_eetochannel(ir, Channels::DstpDm));
    }

    double
    EEToCCBar::sigma_eetoDstpDm(const EEToCCBar::IntermediateResult * ir) const
    {
        return _imp->exclusive_norm * _imp->sigma_eetochannel(ir, Channels::DstpDm);
    }

    double
    EEToCCBar::rho_DsDs(const EEToCCBar::IntermediateResult * ir) const
    {
        return _imp->rho(ir, Channels::DsDs);
    }

    double
    EEToCCBar::re_chew_mandelstam_DsDs(const EEToCCBar::IntermediateResult * ir) const
    {
        return real(_imp->chew_mandelstam(ir, Channels::DsDs));
    }

    double
    EEToCCBar::im_chew_mandelstam_DsDs(const EEToCCBar::IntermediateResult * ir) const
    {
        return imag(_imp->chew_mandelstam(ir, Channels::DsDs));
    }

    double
    EEToCCBar::re_chew_mandelstam_II_DsDs(const EEToCCBar::IntermediateResult * ir) const
    {
        return real(_imp->chew_mandelstam_II(ir, Channels::DsDs));
    }

    double
    EEToCCBar::im_chew_mandelstam_II_DsDs(const EEToCCBar::IntermediateResult * ir) const
    {
        return imag(_imp->chew_mandelstam_II(ir, Channels::DsDs));
    }

    double
    EEToCCBar::re_A_eetoDsDs(const EEToCCBar::IntermediateResult * ir) const
    {
        return real(_imp->A_eetochannel(ir, Channels::DsDs));
    }

    double
    EEToCCBar::im_A_eetoDsDs(const EEToCCBar::IntermediateResult * ir) const
    {
        return imag(_imp->A_eetochannel(ir, Channels::DsDs));
    }

    double
    EEToCCBar::re_A_II_eetoDsDs(const EEToCCBar::IntermediateResult * ir) const
    {
        return real(_imp->A_II_eetochannel(ir, Channels::DsDs));
    }

    double
    EEToCCBar::im_A_II_eetoDsDs(const EEToCCBar::IntermediateResult * ir) const
    {
        return imag(_imp->A_II_eetochannel(ir, Channels::DsDs));
    }

    double
    EEToCCBar::sigma_eetoDsDs(const EEToCCBar::IntermediateResult * ir) const
    {
        return _imp->exclusive_norm * _imp->sigma_eetochannel(ir, Channels::DsDs);
    }

    double
    EEToCCBar::rho_Dst0Dst0bar(const EEToCCBar::IntermediateResult * ir) const
    {
        return _imp->rho(ir, Channels::Dst0Dst0bar1P1);
    }

    double
    EEToCCBar::re_chew_mandelstam_Dst0Dst0bar_P(const EEToCCBar::IntermediateResult * ir) const
    {
        return real(_imp->chew_mandelstam(ir, Channels::Dst0Dst0bar1P1));
    }

    double
    EEToCCBar::im_chew_mandelstam_Dst0Dst0bar_P(const EEToCCBar::IntermediateResult * ir) const
    {
        return imag(_imp->chew_mandelstam(ir, Channels::Dst0Dst0bar1P1));
    }

    double
    EEToCCBar::re_chew_mandelstam_Dst0Dst0bar_F(const EEToCCBar::IntermediateResult * ir) const
    {
        return real(_imp->chew_mandelstam(ir, Channels::Dst0Dst0bar5F1));
    }

    double
    EEToCCBar::im_chew_mandelstam_Dst0Dst0bar_F(const EEToCCBar::IntermediateResult * ir) const
    {
        return imag(_imp->chew_mandelstam(ir, Channels::Dst0Dst0bar5F1));
    }

    double
    EEToCCBar::re_chew_mandelstam_II_Dst0Dst0bar_P(const EEToCCBar::IntermediateResult * ir) const
    {
        return real(_imp->chew_mandelstam_II(ir, Channels::Dst0Dst0bar1P1));
    }

    double
    EEToCCBar::im_chew_mandelstam_II_Dst0Dst0bar_P(const EEToCCBar::IntermediateResult * ir) const
    {
        return imag(_imp->chew_mandelstam_II(ir, Channels::Dst0Dst0bar1P1));
    }

    double
    EEToCCBar::re_chew_mandelstam_II_Dst0Dst0bar_F(const EEToCCBar::IntermediateResult * ir) const
    {
        return real(_imp->chew_mandelstam_II(ir, Channels::Dst0Dst0bar5F1));
    }

    double
    EEToCCBar::im_chew_mandelstam_II_Dst0Dst0bar_F(const EEToCCBar::IntermediateResult * ir) const
    {
        return imag(_imp->chew_mandelstam_II(ir, Channels::Dst0Dst0bar5F1));
    }

    double
    EEToCCBar::re_A_eetoDst0Dst0bar_1P1(const EEToCCBar::IntermediateResult * ir) const
    {
        return real(_imp->A_eetochannel(ir, Channels::Dst0Dst0bar1P1));
    }

    double
    EEToCCBar::im_A_eetoDst0Dst0bar_1P1(const EEToCCBar::IntermediateResult * ir) const
    {
        return imag(_imp->A_eetochannel(ir, Channels::Dst0Dst0bar1P1));
    }

    double
    EEToCCBar::re_A_eetoDst0Dst0bar_5P1(const EEToCCBar::IntermediateResult * ir) const
    {
        return real(_imp->A_eetochannel(ir, Channels::Dst0Dst0bar5P1));
    }

    double
    EEToCCBar::im_A_eetoDst0Dst0bar_5P1(const EEToCCBar::IntermediateResult * ir) const
    {
        return imag(_imp->A_eetochannel(ir, Channels::Dst0Dst0bar5P1));
    }

    double
    EEToCCBar::re_A_eetoDst0Dst0bar_5F1(const EEToCCBar::IntermediateResult * ir) const
    {
        return real(_imp->A_eetochannel(ir, Channels::Dst0Dst0bar5F1));
    }

    double
    EEToCCBar::im_A_eetoDst0Dst0bar_5F1(const EEToCCBar::IntermediateResult * ir) const
    {
        return imag(_imp->A_eetochannel(ir, Channels::Dst0Dst0bar5F1));
    }

    double
    EEToCCBar::re_A_II_eetoDst0Dst0bar_1P1(const EEToCCBar::IntermediateResult * ir) const
    {
        return real(_imp->A_II_eetochannel(ir, Channels::Dst0Dst0bar1P1));
    }

    double
    EEToCCBar::im_A_II_eetoDst0Dst0bar_1P1(const EEToCCBar::IntermediateResult * ir) const
    {
        return imag(_imp->A_II_eetochannel(ir, Channels::Dst0Dst0bar1P1));
    }

    double
    EEToCCBar::re_A_II_eetoDst0Dst0bar_5P1(const EEToCCBar::IntermediateResult * ir) const
    {
        return real(_imp->A_II_eetochannel(ir, Channels::Dst0Dst0bar5P1));
    }

    double
    EEToCCBar::im_A_II_eetoDst0Dst0bar_5P1(const EEToCCBar::IntermediateResult * ir) const
    {
        return imag(_imp->A_II_eetochannel(ir, Channels::Dst0Dst0bar5P1));
    }

    double
    EEToCCBar::re_A_II_eetoDst0Dst0bar_5F1(const EEToCCBar::IntermediateResult * ir) const
    {
        return real(_imp->A_II_eetochannel(ir, Channels::Dst0Dst0bar5F1));
    }

    double
    EEToCCBar::im_A_II_eetoDst0Dst0bar_5F1(const EEToCCBar::IntermediateResult * ir) const
    {
        return imag(_imp->A_II_eetochannel(ir, Channels::Dst0Dst0bar5F1));
    }

    double
    EEToCCBar::sigma_eetoDst0Dst0bar_TT(const EEToCCBar::IntermediateResult * ir) const
    {
        return _imp->exclusive_norm * _imp->sigma_eetoVVhelicity(ir, Channels::Dst0Dst0bar1P1, Channels::Dst0Dst0bar5P1, Channels::Dst0Dst0bar5F1).tt;
    }

    double
    EEToCCBar::sigma_eetoDst0Dst0bar_TL(const EEToCCBar::IntermediateResult * ir) const
    {
        return _imp->exclusive_norm * _imp->sigma_eetoVVhelicity(ir, Channels::Dst0Dst0bar1P1, Channels::Dst0Dst0bar5P1, Channels::Dst0Dst0bar5F1).tl;
    }

    double
    EEToCCBar::sigma_eetoDst0Dst0bar_LL(const EEToCCBar::IntermediateResult * ir) const
    {
        return _imp->exclusive_norm * _imp->sigma_eetoVVhelicity(ir, Channels::Dst0Dst0bar1P1, Channels::Dst0Dst0bar5P1, Channels::Dst0Dst0bar5F1).ll;
    }

    double
    EEToCCBar::sigma_eetoDst0Dst0bar_1P1(const EEToCCBar::IntermediateResult * ir) const
    {
        return _imp->exclusive_norm * _imp->sigma_eetochannel(ir, Channels::Dst0Dst0bar1P1);
    }

    double
    EEToCCBar::sigma_eetoDst0Dst0bar_5P1(const EEToCCBar::IntermediateResult * ir) const
    {
        return _imp->exclusive_norm * _imp->sigma_eetochannel(ir, Channels::Dst0Dst0bar5P1);
    }

    double
    EEToCCBar::sigma_eetoDst0Dst0bar_5F1(const EEToCCBar::IntermediateResult * ir) const
    {
        return _imp->exclusive_norm * _imp->sigma_eetochannel(ir, Channels::Dst0Dst0bar5F1);
    }

    double
    EEToCCBar::sigma_eetoDst0Dst0bar(const EEToCCBar::IntermediateResult * ir) const
    {
        return _imp->exclusive_norm
               * (_imp->sigma_eetochannel(ir, Channels::Dst0Dst0bar1P1) + _imp->sigma_eetochannel(ir, Channels::Dst0Dst0bar5P1)
                  + _imp->sigma_eetochannel(ir, Channels::Dst0Dst0bar5F1));
    }

    double
    EEToCCBar::rho_DstpDstm(const EEToCCBar::IntermediateResult * ir) const
    {
        return _imp->rho(ir, Channels::DstpDstm1P1);
    }

    double
    EEToCCBar::re_chew_mandelstam_DstpDstm_P(const EEToCCBar::IntermediateResult * ir) const
    {
        return real(_imp->chew_mandelstam(ir, Channels::DstpDstm1P1));
    }

    double
    EEToCCBar::im_chew_mandelstam_DstpDstm_P(const EEToCCBar::IntermediateResult * ir) const
    {
        return imag(_imp->chew_mandelstam(ir, Channels::DstpDstm1P1));
    }

    double
    EEToCCBar::re_chew_mandelstam_DstpDstm_F(const EEToCCBar::IntermediateResult * ir) const
    {
        return real(_imp->chew_mandelstam(ir, Channels::DstpDstm5F1));
    }

    double
    EEToCCBar::im_chew_mandelstam_DstpDstm_F(const EEToCCBar::IntermediateResult * ir) const
    {
        return imag(_imp->chew_mandelstam(ir, Channels::DstpDstm5F1));
    }

    double
    EEToCCBar::re_chew_mandelstam_II_DstpDstm_P(const EEToCCBar::IntermediateResult * ir) const
    {
        return real(_imp->chew_mandelstam_II(ir, Channels::DstpDstm1P1));
    }

    double
    EEToCCBar::im_chew_mandelstam_II_DstpDstm_P(const EEToCCBar::IntermediateResult * ir) const
    {
        return imag(_imp->chew_mandelstam_II(ir, Channels::DstpDstm1P1));
    }

    double
    EEToCCBar::re_chew_mandelstam_II_DstpDstm_F(const EEToCCBar::IntermediateResult * ir) const
    {
        return real(_imp->chew_mandelstam_II(ir, Channels::DstpDstm5F1));
    }

    double
    EEToCCBar::im_chew_mandelstam_II_DstpDstm_F(const EEToCCBar::IntermediateResult * ir) const
    {
        return imag(_imp->chew_mandelstam_II(ir, Channels::DstpDstm5F1));
    }

    double
    EEToCCBar::re_A_eetoDstpDstm_1P1(const EEToCCBar::IntermediateResult * ir) const
    {
        return real(_imp->A_eetochannel(ir, Channels::DstpDstm1P1));
    }

    double
    EEToCCBar::im_A_eetoDstpDstm_1P1(const EEToCCBar::IntermediateResult * ir) const
    {
        return imag(_imp->A_eetochannel(ir, Channels::DstpDstm1P1));
    }

    double
    EEToCCBar::re_A_eetoDstpDstm_5P1(const EEToCCBar::IntermediateResult * ir) const
    {
        return real(_imp->A_eetochannel(ir, Channels::DstpDstm5P1));
    }

    double
    EEToCCBar::im_A_eetoDstpDstm_5P1(const EEToCCBar::IntermediateResult * ir) const
    {
        return imag(_imp->A_eetochannel(ir, Channels::DstpDstm5P1));
    }

    double
    EEToCCBar::re_A_eetoDstpDstm_5F1(const EEToCCBar::IntermediateResult * ir) const
    {
        return real(_imp->A_eetochannel(ir, Channels::DstpDstm5F1));
    }

    double
    EEToCCBar::im_A_eetoDstpDstm_5F1(const EEToCCBar::IntermediateResult * ir) const
    {
        return imag(_imp->A_eetochannel(ir, Channels::DstpDstm5F1));
    }

    double
    EEToCCBar::re_A_II_eetoDstpDstm_1P1(const EEToCCBar::IntermediateResult * ir) const
    {
        return real(_imp->A_II_eetochannel(ir, Channels::DstpDstm1P1));
    }

    double
    EEToCCBar::im_A_II_eetoDstpDstm_1P1(const EEToCCBar::IntermediateResult * ir) const
    {
        return imag(_imp->A_II_eetochannel(ir, Channels::DstpDstm1P1));
    }

    double
    EEToCCBar::re_A_II_eetoDstpDstm_5P1(const EEToCCBar::IntermediateResult * ir) const
    {
        return real(_imp->A_II_eetochannel(ir, Channels::DstpDstm5P1));
    }

    double
    EEToCCBar::im_A_II_eetoDstpDstm_5P1(const EEToCCBar::IntermediateResult * ir) const
    {
        return imag(_imp->A_II_eetochannel(ir, Channels::DstpDstm5P1));
    }

    double
    EEToCCBar::re_A_II_eetoDstpDstm_5F1(const EEToCCBar::IntermediateResult * ir) const
    {
        return real(_imp->A_II_eetochannel(ir, Channels::DstpDstm5F1));
    }

    double
    EEToCCBar::im_A_II_eetoDstpDstm_5F1(const EEToCCBar::IntermediateResult * ir) const
    {
        return imag(_imp->A_II_eetochannel(ir, Channels::DstpDstm5F1));
    }

    double
    EEToCCBar::sigma_eetoDstpDstm_TT(const EEToCCBar::IntermediateResult * ir) const
    {
        return _imp->exclusive_norm * _imp->sigma_eetoVVhelicity(ir, Channels::DstpDstm1P1, Channels::DstpDstm5P1, Channels::DstpDstm5F1).tt;
    }

    double
    EEToCCBar::sigma_eetoDstpDstm_TL(const EEToCCBar::IntermediateResult * ir) const
    {
        return _imp->exclusive_norm * _imp->sigma_eetoVVhelicity(ir, Channels::DstpDstm1P1, Channels::DstpDstm5P1, Channels::DstpDstm5F1).tl;
    }

    double
    EEToCCBar::sigma_eetoDstpDstm_LL(const EEToCCBar::IntermediateResult * ir) const
    {
        return _imp->exclusive_norm * _imp->sigma_eetoVVhelicity(ir, Channels::DstpDstm1P1, Channels::DstpDstm5P1, Channels::DstpDstm5F1).ll;
    }

    double
    EEToCCBar::sigma_eetoDstpDstm_1P1(const EEToCCBar::IntermediateResult * ir) const
    {
        return _imp->exclusive_norm * _imp->sigma_eetochannel(ir, Channels::DstpDstm1P1);
    }

    double
    EEToCCBar::sigma_eetoDstpDstm_5P1(const EEToCCBar::IntermediateResult * ir) const
    {
        return _imp->exclusive_norm * _imp->sigma_eetochannel(ir, Channels::DstpDstm5P1);
    }

    double
    EEToCCBar::sigma_eetoDstpDstm_5F1(const EEToCCBar::IntermediateResult * ir) const
    {
        return _imp->exclusive_norm * _imp->sigma_eetochannel(ir, Channels::DstpDstm5F1);
    }

    double
    EEToCCBar::sigma_eetoDstpDstm(const EEToCCBar::IntermediateResult * ir) const
    {
        return _imp->exclusive_norm
               * (_imp->sigma_eetochannel(ir, Channels::DstpDstm1P1) + _imp->sigma_eetochannel(ir, Channels::DstpDstm5P1) + _imp->sigma_eetochannel(ir, Channels::DstpDstm5F1));
    }

    double
    EEToCCBar::rho_DstsDs(const EEToCCBar::IntermediateResult * ir) const
    {
        return _imp->rho(ir, Channels::DstsDs);
    }

    double
    EEToCCBar::re_chew_mandelstam_DstsDs(const EEToCCBar::IntermediateResult * ir) const
    {
        return real(_imp->chew_mandelstam(ir, Channels::DstsDs));
    }

    double
    EEToCCBar::im_chew_mandelstam_DstsDs(const EEToCCBar::IntermediateResult * ir) const
    {
        return imag(_imp->chew_mandelstam(ir, Channels::DstsDs));
    }

    double
    EEToCCBar::re_chew_mandelstam_II_DstsDs(const EEToCCBar::IntermediateResult * ir) const
    {
        return real(_imp->chew_mandelstam_II(ir, Channels::DstsDs));
    }

    double
    EEToCCBar::im_chew_mandelstam_II_DstsDs(const EEToCCBar::IntermediateResult * ir) const
    {
        return imag(_imp->chew_mandelstam_II(ir, Channels::DstsDs));
    }

    double
    EEToCCBar::re_A_eetoDstsDs(const EEToCCBar::IntermediateResult * ir) const
    {
        return real(_imp->A_eetochannel(ir, Channels::DstsDs));
    }

    double
    EEToCCBar::im_A_eetoDstsDs(const EEToCCBar::IntermediateResult * ir) const
    {
        return imag(_imp->A_eetochannel(ir, Channels::DstsDs));
    }

    double
    EEToCCBar::re_A_II_eetoDstsDs(const EEToCCBar::IntermediateResult * ir) const
    {
        return real(_imp->A_II_eetochannel(ir, Channels::DstsDs));
    }

    double
    EEToCCBar::im_A_II_eetoDstsDs(const EEToCCBar::IntermediateResult * ir) const
    {
        return imag(_imp->A_II_eetochannel(ir, Channels::DstsDs));
    }

    double
    EEToCCBar::sigma_eetoDstsDs(const EEToCCBar::IntermediateResult * ir) const
    {
        return _imp->exclusive_norm * _imp->sigma_eetochannel(ir, Channels::DstsDs);
    }

    const std::set<ReferenceName> EEToCCBar::references{};

    std::vector<OptionSpecification>::const_iterator
    EEToCCBar::begin_options()
    {
        return Implementation<EEToCCBar>::options.cbegin();
    }

    std::vector<OptionSpecification>::const_iterator
    EEToCCBar::end_options()
    {
        return Implementation<EEToCCBar>::options.cend();
    }
} // namespace eos
