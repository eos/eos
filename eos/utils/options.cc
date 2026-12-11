/* vim: set sw=4 sts=4 et foldmethod=syntax : */

/*
 * Copyright (c) 2010-2026 Danny van Dyk
 * Copyright (c) 2025      Florian Herren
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

#include <eos/utils/destringify.hh>
#include <eos/utils/join.hh>
#include <eos/utils/options.hh>
#include <eos/utils/private_implementation_pattern-impl.hh>
#include <eos/utils/wrapped_forward_iterator-impl.hh>

#include <algorithm>
#include <atomic>
#include <map>
#include <memory>
#include <ranges>

namespace eos
{
    template <> struct WrappedForwardIteratorTraits<Options::OptionIteratorTag>
    {
            using UnderlyingIterator = std::map<qnp::OptionKey, qnp::OptionValue>::const_iterator;
    };
    template class WrappedForwardIterator<Options::OptionIteratorTag, const std::pair<const qnp::OptionKey, qnp::OptionValue>>;

    template <> struct Implementation<Options>
    {
            using UsageState = std::shared_ptr<std::atomic<OptionUsage>>;

            std::map<qnp::OptionKey, qnp::OptionValue> options;

            // shared among all merged copies, so that a read anywhere marks the original entries
            std::map<qnp::OptionKey, std::vector<UsageState>> usage;

            Implementation() {}

            Implementation(const std::initializer_list<std::pair<qnp::OptionKey, qnp::OptionValue>> & _options)
            {
                for (const auto & _option : _options)
                {
                    options.insert(_option);
                    usage.insert({ _option.first, { std::make_shared<std::atomic<OptionUsage>>(OptionUsage::none) } });
                }
            }

            void
            mark(const qnp::OptionKey & key, OptionUsage level) const
            {
                for (const auto & state : usage.at(key))
                {
                    auto current = state->load(std::memory_order_relaxed);
                    while ((current < level) && ! state->compare_exchange_weak(current, level, std::memory_order_relaxed))
                    {
                    }
                }
            }

            OptionUsage
            usage_of(const qnp::OptionKey & key) const
            {
                OptionUsage result = OptionUsage::none;
                for (const auto & state : usage.at(key))
                {
                    result = std::max(result, state->load(std::memory_order_relaxed));
                }

                return result;
            }
    };

    Options::Options() :
        PrivateImplementationPattern<Options>(new Implementation<Options>)
    {
    }

    Options::Options(const std::initializer_list<std::pair<qnp::OptionKey, qnp::OptionValue>> & options) :
        PrivateImplementationPattern<Options>(new Implementation<Options>(options))
    {
    }

    Options::~Options() {}

    bool
    Options::operator== (const Options & rhs) const
    {
        if (_imp->options.size() != rhs._imp->options.size())
        {
            return false;
        }

        for (auto l = _imp->options.cbegin(), l_end = _imp->options.cend(), r = rhs._imp->options.cbegin(); l != l_end; ++l, ++r)
        {
            if (*l != *r)
            {
                return false;
            }
        }

        return true;
    }

    bool
    Options::operator!= (const Options & rhs) const
    {
        return ! (*this == rhs);
    }

    const qnp::OptionValue &
    Options::operator[] (const qnp::OptionKey & key) const
    {
        auto i(_imp->options.find(key));
        if (_imp->options.end() == i)
        {
            throw UnknownOptionError(key);
        }

        _imp->mark(key, OptionUsage::read);

        return i->second;
    }

    bool
    Options::has(const qnp::OptionKey & key) const
    {
        if (_imp->options.end() == _imp->options.find(key))
        {
            return false;
        }

        _imp->mark(key, OptionUsage::queried);

        return true;
    }

    void
    Options::declare(const qnp::OptionKey & key, const qnp::OptionValue & value)
    {
        auto i(_imp->options.find(key));
        if (_imp->options.end() != i)
        {
            i->second = value;
        }
        else
        {
            _imp->options.insert(std::make_pair(key, value));
            _imp->usage.insert({ key, { std::make_shared<std::atomic<OptionUsage>>(OptionUsage::none) } });
        }
    }

    qnp::OptionValue
    Options::get(const qnp::OptionKey & key, const qnp::OptionValue & default_value) const
    {
        auto i(_imp->options.find(key));

        if (_imp->options.end() == i)
        {
            return default_value;
        }

        _imp->mark(key, OptionUsage::read);

        return i->second;
    }

    std::string
    Options::as_string() const
    {
        std::string result;

        auto i(_imp->options.cbegin()), i_end(_imp->options.cend());

        if (i != i_end)
        {
            result += i->first.str() + '=' + i->second.str();
            ++i;
        }

        for (; i != i_end; ++i)
        {
            result += ',' + i->first.str() + '=' + i->second.str();
        }

        return result;
    }

    Options::OptionIterator
    Options::begin() const
    {
        return _imp->options.cbegin();
    }

    Options::OptionIterator
    Options::end() const
    {
        return _imp->options.cend();
    }

    bool
    Options::empty() const
    {
        return _imp->options.empty();
    }

    std::optional<qnp::OptionValue>
    Options::peek(const qnp::OptionKey & key) const
    {
        auto i(_imp->options.find(key));
        if (_imp->options.end() == i)
        {
            return std::nullopt;
        }

        return i->second;
    }

    OptionUsage
    Options::usage(const qnp::OptionKey & key) const
    {
        if (_imp->usage.end() == _imp->usage.find(key))
        {
            throw UnknownOptionError(key);
        }

        return _imp->usage_of(key);
    }

    std::vector<qnp::OptionKey>
    Options::unused_keys() const
    {
        std::vector<qnp::OptionKey> result;
        for (const auto & key : _imp->usage | std::views::keys)
        {
            if (OptionUsage::read != _imp->usage_of(key))
            {
                result.push_back(key);
            }
        }

        return result;
    }

    UnknownOptionError::UnknownOptionError(const qnp::OptionKey & key) throw() :
        Exception("Unknown option: '" + key.str() + "'")
    {
    }

    InvalidOptionValueError::InvalidOptionValueError(const qnp::OptionKey & key, const std::string & value, const std::string & allowed) throw() :
        Exception("Invalid value '" + value + "' for option: '" + key.str() + "'" + (allowed.empty() ? "" : ". Allowed values: '" + allowed + "'"))
    {
    }

    UnspecifiedOptionError::UnspecifiedOptionError(const qnp::OptionKey & key, const std::string & allowed) throw() :
        Exception("Mandatory option '" + key.str() + "' not specified'" + (allowed.empty() ? "" : ". Allowed values: '" + allowed + "'"))
    {
    }

    Options
    operator+ (const Options & lhs, const Options & rhs)
    {
        Options result;

        result._imp->options.insert(lhs._imp->options.cbegin(), lhs._imp->options.cend());
        result._imp->usage.insert(lhs._imp->usage.cbegin(), lhs._imp->usage.cend());

        for (const auto & [key, value] : rhs._imp->options)
        {
            const auto & rhs_states = rhs._imp->usage.at(key);
            auto [i, inserted]      = result._imp->options.insert({ key, value });

            if (inserted || (i->second != value))
            {
                // an overridden lhs entry keeps its own state, so that it is reported as unused
                i->second = value;
                result._imp->usage.insert_or_assign(key, rhs_states);
            }
            else
            {
                // the same value: a read marks both entries
                auto & states = result._imp->usage.at(key);
                states.insert(states.end(), rhs_states.cbegin(), rhs_states.cend());
            }
        }

        return result;
    }

    std::vector<UnusedOption>
    unused_options(const Options & name_options, const Options & superseding_options)
    {
        std::vector<UnusedOption> result;
        for (const auto & key : name_options.unused_keys())
        {
            const auto value = *name_options.peek(key);

            if (const auto superseding_value = superseding_options.peek(key))
            {
                if (*superseding_value != value)
                {
                    result.push_back({ key, value, UnusedOption::Reason::overridden });
                }
            }
            else if (OptionUsage::queried == name_options.usage(key))
            {
                result.push_back({ key, value, UnusedOption::Reason::ignored });
            }
            else
            {
                result.push_back({ key, value, UnusedOption::Reason::unused });
            }
        }

        return result;
    }

    OptionSpecification::OptionSpecification(const OptionSpecification &) = default;

    OptionSpecification::OptionSpecification(const qnp::OptionKey & key_in, const std::vector<qnp::OptionValue> & allowed_values_in) :
        key(key_in),
        allowed_values(allowed_values_in)
    {
    }

    OptionSpecification::OptionSpecification(const qnp::OptionKey & key_in, const std::vector<qnp::OptionValue> & allowed_values_in, const qnp::OptionValue & default_value_in) :
        key(key_in),
        allowed_values(allowed_values_in),
        default_value(default_value_in)
    {
    }

    OptionSpecification::OptionSpecification(const qnp::OptionKey & key_in, const qnp::OptionValue & allowed_value_in) :
        key(key_in),
        allowed_values(allowed_value_in)
    {
    }

    OptionSpecification::OptionSpecification(const qnp::OptionKey & key_in, const qnp::OptionValue & allowed_value_in, const qnp::OptionValue & default_value_in) :
        key(key_in),
        allowed_values(allowed_value_in),
        default_value(default_value_in)
    {
    }

    OptionSpecification::~OptionSpecification() = default;

    OptionSpecification & OptionSpecification::operator= (const OptionSpecification & other) = default;

    SpecifiedOption::SpecifiedOption(const SpecifiedOption &) = default;

    SpecifiedOption::SpecifiedOption(const Options & options, const OptionSpecification & specification) :
        _specification(specification)
    {
        if (! options.has(specification.key))
        {
            if (! specification.default_value.has_value())
            {
                auto allowed_values = std::holds_alternative<qnp::OptionValue>(specification.allowed_values)
                                              ? std::vector<qnp::OptionValue>{ std::get<qnp::OptionValue>(specification.allowed_values) }
                                              : std::get<std::vector<qnp::OptionValue>>(specification.allowed_values);

                throw UnspecifiedOptionError(specification.key, join(allowed_values.cbegin(), allowed_values.cend()));
            }

            _value = specification.default_value->str();
        }
        else
        {
            _value = options[specification.key].str();
        }
    }

    SpecifiedOption::SpecifiedOption(const Options & options, const std::vector<OptionSpecification> & specifications, const qnp::OptionKey & key) :
        _specification("dummy"_ok, "dummy"_ov, "dummy"_ov)
    {
        const auto s = std::find_if(specifications.cbegin(), specifications.cend(), [&](const auto & e) -> bool { return e.key == key; });

        if (specifications.cend() == s)
        {
            throw UnspecifiedOptionError("Options key '" + key.str() + "' is not specified in the options specifications");
        }

        *this = SpecifiedOption(options, *s);
    }

    SpecifiedOption::~SpecifiedOption() = default;

    SpecifiedOption & SpecifiedOption::operator= (const SpecifiedOption & other) = default;

    const std::string &
    SpecifiedOption::value() const
    {
        return _value;
    }

    RestrictedOption::RestrictedOption(const Options & options, const std::vector<OptionSpecification> & specifications, const qnp::OptionKey & key) :
        SpecifiedOption(options, specifications, key)
    {
        const auto allowed_values = std::holds_alternative<qnp::OptionValue>(this->_specification.allowed_values)
                                            ? std::vector<qnp::OptionValue>{ std::get<qnp::OptionValue>(this->_specification.allowed_values) }
                                            : std::get<std::vector<qnp::OptionValue>>(this->_specification.allowed_values);

        if (std::find_if(allowed_values.cbegin(), allowed_values.cend(), [this](const auto & v) { return v.str() == _value; }) == allowed_values.cend())
        {
            throw InvalidOptionValueError(_specification.key, _value, join(allowed_values.cbegin(), allowed_values.cend()));
        }
    }

    RestrictedOption::~RestrictedOption() = default;

    BooleanOption::BooleanOption(const Options & options, const std::vector<OptionSpecification> & specifications, const qnp::OptionKey & key) :
        SpecifiedOption(options, specifications, key),
        boolean_value(destringify<bool>(_value))
    {
    }

    BooleanOption::~BooleanOption() = default;

    bool
    BooleanOption::value() const
    {
        return boolean_value;
    }

    const std::string &
    BooleanOption::str() const
    {
        return _value;
    }

    IntegerOption::IntegerOption(const Options & options, const std::vector<OptionSpecification> & specifications, const qnp::OptionKey & key) :
        SpecifiedOption(options, specifications, key),
        _int_value(destringify<int>(_value))
    {
    }

    IntegerOption::~IntegerOption() = default;

    double
    IntegerOption::value() const
    {
        return _int_value;
    }

    const std::string &
    IntegerOption::str() const
    {
        return _value;
    }

    FloatOption::FloatOption(const Options & options, const std::vector<OptionSpecification> & specifications, const qnp::OptionKey & key) :
        SpecifiedOption(options, specifications, key),
        _float_value(destringify<double>(_value))
    {
    }

    FloatOption::~FloatOption() = default;

    double
    FloatOption::value() const
    {
        return _float_value;
    }

    const std::string &
    FloatOption::str() const
    {
        return _value;
    }

    LeptonFlavorOption::LeptonFlavorOption(const Options & options, const std::vector<OptionSpecification> & specifications, const qnp::OptionKey & key) :
        RestrictedOption(options, specifications, key)
    {
    }

    LeptonFlavorOption::~LeptonFlavorOption() = default;

    LeptonFlavor
    LeptonFlavorOption::value() const
    {
        static const std::map<std::string, LeptonFlavor> map{
            {   "e", LeptonFlavor::electron },
            {  "mu",     LeptonFlavor::muon },
            { "tau",    LeptonFlavor::tauon }
        };

        const auto i = map.find(_value);
        if (map.cend() == i)
        {
            throw InternalError("Invalid lepton flavor '" + _value + "' encountered in LeptonFlavorOption::value()");
        }

        return i->second;
    }

    const std::string &
    LeptonFlavorOption::str() const
    {
        return _value;
    }

    QuarkFlavorOption::QuarkFlavorOption(const Options & options, const std::vector<OptionSpecification> & specifications, const qnp::OptionKey & key) :
        RestrictedOption(options, specifications, key)
    {
    }

    QuarkFlavorOption::~QuarkFlavorOption() = default;

    QuarkFlavor
    QuarkFlavorOption::value() const
    {
        static const std::map<std::string, QuarkFlavor> map{
            { "u",      QuarkFlavor::up },
            { "d",    QuarkFlavor::down },
            { "s", QuarkFlavor::strange },
            { "c",   QuarkFlavor::charm },
            { "b",  QuarkFlavor::bottom },
            { "t",     QuarkFlavor::top }
        };

        const auto i = map.find(_value);
        if (map.cend() == i)
        {
            throw InternalError("Invalid quark flavor '" + _value + "' encountered in QuarkFlavorOption::value()");
        }

        return i->second;
    }

    const std::string &
    QuarkFlavorOption::str() const
    {
        return _value;
    }

    LightMesonOption::LightMesonOption(const Options & options, const std::vector<OptionSpecification> & specifications, const qnp::OptionKey & key) :
        RestrictedOption(options, specifications, key)
    {
    }

    LightMesonOption::~LightMesonOption() = default;

    LightMeson
    LightMesonOption::value() const
    {
        static const std::map<std::string, LightMeson> map{
            {      "pi^0",     LightMeson::pi0 },
            {      "pi^+",  LightMeson::piplus },
            {      "pi^-", LightMeson::piminus },
            {       "K_d",      LightMeson::K0 },
            {    "Kbar_d",   LightMeson::K0bar },
            {       "K_S",      LightMeson::KS },
            {       "K_u",   LightMeson::Kplus },
            {    "Kbar_u",  LightMeson::Kminus },
            {       "eta",     LightMeson::eta },
            { "eta_prime",    LightMeson::etap }
        };

        const auto i = map.find(_value);
        if (map.cend() == i)
        {
            throw InternalError("Invalid light meson '" + _value + "' encountered in LightMesonOption::value()");
        }

        return i->second;
    }

    const std::string &
    LightMesonOption::str() const
    {
        return _value;
    }

    IsospinOption::IsospinOption(const Options & options, const std::vector<OptionSpecification> & specifications, const qnp::OptionKey & key) :
        SpecifiedOption(options, specifications, key),
        _isospin_value(destringify<Isospin>(_value))
    {
        if (! std::holds_alternative<qnp::OptionValue>(this->_specification.allowed_values))
        {
            throw InternalError("IsospinOption with key " + _specification.key.str() + " expects only one allowed value");
        }

        std::string allowed_value = std::get<qnp::OptionValue>(this->_specification.allowed_values).str();

        if (((_isospin_value ^ destringify<Isospin>(allowed_value)) & _isospin_value) != Isospin::none)
        {
            throw InvalidOptionValueError(_specification.key, _value, allowed_value);
        }
    }

    IsospinOption::~IsospinOption() = default;

    Isospin
    IsospinOption::value() const
    {
        return _isospin_value;
    }

    const std::string &
    IsospinOption::str() const
    {
        return _value;
    }

    PartialWaveOption::PartialWaveOption(const Options & options, const std::vector<OptionSpecification> & specifications, const qnp::OptionKey & key) :
        SpecifiedOption(options, specifications, key),
        _partial_wave_value(destringify<PartialWave>(_value))
    {
        if (! std::holds_alternative<qnp::OptionValue>(this->_specification.allowed_values))
        {
            throw InternalError("PartialWaveOption with key " + _specification.key.str() + " expects only one allowed value");
        }

        std::string allowed_value = std::get<qnp::OptionValue>(this->_specification.allowed_values).str();

        if (((_partial_wave_value ^ destringify<PartialWave>(allowed_value)) & _partial_wave_value) != PartialWave::none)
        {
            throw InvalidOptionValueError(_specification.key, _value, allowed_value);
        }
    }

    PartialWaveOption::~PartialWaveOption() = default;

    PartialWave
    PartialWaveOption::value() const
    {
        return _partial_wave_value;
    }

    const std::string &
    PartialWaveOption::str() const
    {
        return _value;
    }
} // namespace eos
