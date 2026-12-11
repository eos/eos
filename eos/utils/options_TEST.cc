/* vim: set sw=4 sts=4 et foldmethod=syntax : */

/*
 * Copyright (c) 2011-2026 Danny van Dyk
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

#include <eos/utils/options-impl.hh>
#include <eos/utils/options.hh>

#include <test/test.hh>

#include <cmath>

using namespace test;
using namespace eos;
using namespace std::literals::string_literals;

class OptionsTest : public TestCase
{
    public:
        OptionsTest() :
            TestCase("options_test")
        {
        }

        virtual void
        run() const
        {
            // Creation from initializer list
            {
                Options options{
                    { "q"_ok,  "d"_ov },
                    { "l"_ok, "mu"_ov },
                };

                TEST_CHECK_EQUAL("d"_ov, options.get("q"_ok, "s"_ov));
                TEST_CHECK_EQUAL("mu"_ov, options.get("l"_ok, "tau"_ov));
            }

            // Access
            {
                Options options;
                options.declare("foo"_ok, "bar"_ov);

                TEST_CHECK(options.has("foo"_ok));
                TEST_CHECK(! options.has("baz"_ok));
                TEST_CHECK_EQUAL("bar"_ov, options.get("foo"_ok, "baz"_ov));
            }

            // Merging w/o duplicates
            {
                Options o1{
                    { "q"_ok, "d"_ov }
                };

                Options o2{
                    { "l"_ok, "mu"_ov }
                };

                Options o3 = o1 + o2;

                TEST_CHECK_EQUAL("d"_ov, o3.get("q"_ok, "s"_ov));
                TEST_CHECK_EQUAL("mu"_ov, o3.get("l"_ok, "tau"_ov));
            }

            // Merging w/ duplicates
            {
                Options o1{
                    { "q"_ok, "d"_ov }
                };

                Options o2{
                    { "q"_ok,  "s"_ov },
                    { "l"_ok, "mu"_ov }
                };

                Options o3 = o1 + o2;

                TEST_CHECK_EQUAL("s"_ov, o3.get("q"_ok, "foo"_ov));
                TEST_CHECK_EQUAL("mu"_ov, o3.get("l"_ok, "tau"_ov));
            }

            // Equality/Inequality
            {
                Options a, b;

                // check self equality
                TEST_CHECK(a == a);
                TEST_CHECK(b == b);

                // check empty options
                TEST_CHECK(a == b);

                // populate a
                a.declare("foo"_ok, "bar"_ov);
                TEST_CHECK(! (a == b));
                TEST_CHECK(a != b);

                // populate b false
                b.declare("foo"_ok, "baz"_ov);
                TEST_CHECK(! (a == b));

                // populate b correctly
                b.declare("foo"_ok, "bar"_ov);
                TEST_CHECK(a == b);

                // copy
                Options c = a;
                TEST_CHECK(a == c);
                TEST_CHECK(b == c);
            }

            // Iteration (check for names, values, and lexicographical order)
            {
                Options o{
                    {     "l"_ok, "tau"_ov },
                    {     "q"_ok,   "u"_ov },
                    { "model"_ok, "CKM"_ov },
                };

                auto i = o.begin();
                TEST_CHECK("l"_ok == i->first);
                TEST_CHECK("tau"_ov == i->second);

                ++i;
                TEST_CHECK("model"_ok == i->first);
                TEST_CHECK("CKM"_ov == i->second);

                ++i;
                TEST_CHECK("q"_ok == i->first);
                TEST_CHECK("u"_ov == i->second);

                ++i;
                TEST_CHECK(o.end() == i);
            }
        }
} options_test;

class OptionsUsageTest : public TestCase
{
    public:
        OptionsUsageTest() :
            TestCase("options_usage_test")
        {
        }

        virtual void
        run() const
        {
            // Raising the usage state
            {
                Options o{
                    { "a"_ok, "1"_ov },
                    { "b"_ok, "2"_ov },
                    { "c"_ok, "3"_ov },
                    { "d"_ok, "4"_ov },
                };

                TEST_CHECK(OptionUsage::none == o.usage("a"_ok));
                TEST_CHECK((std::vector<qnp::OptionKey>{ "a"_ok, "b"_ok, "c"_ok, "d"_ok }) == o.unused_keys());

                TEST_CHECK(o.has("a"_ok));
                TEST_CHECK(OptionUsage::queried == o.usage("a"_ok));

                TEST_CHECK_EQUAL("2"_ov, o.get("b"_ok, "0"_ov));
                TEST_CHECK(OptionUsage::read == o.usage("b"_ok));

                TEST_CHECK_EQUAL("3"_ov, o["c"_ok]);
                TEST_CHECK(OptionUsage::read == o.usage("c"_ok));

                // never lowered
                TEST_CHECK(o.has("c"_ok));
                TEST_CHECK(OptionUsage::read == o.usage("c"_ok));

                TEST_CHECK((std::vector<qnp::OptionKey>{ "a"_ok, "d"_ok }) == o.unused_keys());

                // absent keys
                TEST_CHECK(! o.has("e"_ok));
                TEST_CHECK_EQUAL("5"_ov, o.get("e"_ok, "5"_ov));
                TEST_CHECK_THROWS(UnknownOptionError, o.usage("e"_ok));
            }

            // Accessors that leave the usage state alone
            {
                Options o{
                    { "a"_ok, "1"_ov },
                };
                Options p{
                    { "a"_ok, "1"_ov },
                };

                TEST_CHECK("1"_ov == o.peek("a"_ok).value());
                TEST_CHECK(! o.peek("b"_ok).has_value());
                TEST_CHECK(o == p);
                TEST_CHECK_EQUAL("a=1", o.as_string());
                for (const auto & [key, value] : o)
                {
                    TEST_CHECK("a"_ok == key);
                    TEST_CHECK("1"_ov == value);
                }

                TEST_CHECK(OptionUsage::none == o.usage("a"_ok));
            }

            // Copies share the usage state
            {
                Options o{
                    { "a"_ok, "1"_ov },
                };
                Options c = o;

                TEST_CHECK_EQUAL("1"_ov, c["a"_ok]);
                TEST_CHECK(OptionUsage::read == o.usage("a"_ok));
            }

            // Merging
            {
                Options lhs{
                    { "a"_ok, "1"_ov },
                    { "b"_ok, "2"_ov },
                };
                Options rhs{
                    { "b"_ok, "3"_ov },
                    { "c"_ok, "4"_ov },
                };

                Options result = lhs + rhs;
                TEST_CHECK_EQUAL("1"_ov, result["a"_ok]);
                TEST_CHECK_EQUAL("3"_ov, result["b"_ok]);
                TEST_CHECK_EQUAL("4"_ov, result["c"_ok]);

                TEST_CHECK(OptionUsage::read == lhs.usage("a"_ok));
                TEST_CHECK(OptionUsage::none == lhs.usage("b"_ok));
                TEST_CHECK(OptionUsage::read == rhs.usage("b"_ok));
                TEST_CHECK(OptionUsage::read == rhs.usage("c"_ok));
                TEST_CHECK((std::vector<qnp::OptionKey>{ "b"_ok }) == lhs.unused_keys());
                TEST_CHECK(rhs.unused_keys().empty());
            }

            // Merging the same value marks both entries
            {
                Options lhs{
                    { "a"_ok, "1"_ov },
                };
                Options rhs{
                    { "a"_ok, "1"_ov },
                };

                Options result = lhs + rhs;
                TEST_CHECK(OptionUsage::none == result.usage("a"_ok));

                TEST_CHECK_EQUAL("1"_ov, result["a"_ok]);
                TEST_CHECK(OptionUsage::read == lhs.usage("a"_ok));
                TEST_CHECK(OptionUsage::read == rhs.usage("a"_ok));
                TEST_CHECK(OptionUsage::read == result.usage("a"_ok));
            }

            // Redeclaration keeps the usage state
            {
                Options o{
                    { "a"_ok, "1"_ov },
                };

                TEST_CHECK_EQUAL("1"_ov, o["a"_ok]);
                o.declare("a"_ok, "2"_ov);
                TEST_CHECK(OptionUsage::read == o.usage("a"_ok));

                o.declare("b"_ok, "3"_ov);
                TEST_CHECK(OptionUsage::none == o.usage("b"_ok));
            }

            // Option classes read their value
            {
                Options o{
                    { "a"_ok, "x"_ov },
                    { "b"_ok, "y"_ov },
                };

                SwitchOption    a(o, "a"_ok, { "x"_ov, "y"_ov });
                SpecifiedOption b(o,
                                  OptionSpecification{
                                      "b"_ok,
                                      { "x"_ov, "y"_ov }
                });

                TEST_CHECK(o.unused_keys().empty());
            }

            // Classification of unused options of a name
            {
                Options name_options{
                    { "a"_ok, "1"_ov },
                    { "b"_ok, "2"_ov },
                    { "c"_ok, "3"_ov },
                    { "d"_ok, "4"_ov },
                    { "e"_ok, "5"_ov },
                };
                Options superseding_options{
                    { "c"_ok, "6"_ov },
                    { "d"_ok, "4"_ov },
                };

                TEST_CHECK_EQUAL("1"_ov, name_options["a"_ok]);
                TEST_CHECK(name_options.has("b"_ok));

                const auto result = unused_options(name_options, superseding_options);
                TEST_CHECK_EQUAL(3u, result.size());

                TEST_CHECK("b"_ok == result[0].key);
                TEST_CHECK("2"_ov == result[0].value);
                TEST_CHECK(UnusedOption::Reason::ignored == result[0].reason);

                TEST_CHECK("c"_ok == result[1].key);
                TEST_CHECK("3"_ov == result[1].value);
                TEST_CHECK(UnusedOption::Reason::overridden == result[1].reason);

                TEST_CHECK("e"_ok == result[2].key);
                TEST_CHECK("5"_ov == result[2].value);
                TEST_CHECK(UnusedOption::Reason::unused == result[2].reason);

                // classification leaves the usage state alone
                TEST_CHECK(OptionUsage::none == superseding_options.usage("c"_ok));
            }
        }
} options_usage_test;

class NameOptionTest : public TestCase
{
    public:
        NameOptionTest() :
            TestCase("name_option_test")
        {
        }

        virtual void
        run() const
        {
            // Creation with valid default value, value = default value
            {
                NameOption no{
                    Options{ { "key"_ok, "value1"_ov }, { "unused"_ok, "foo"_ov } },
                    "key"_ok,
                    qnp::Name("value1")
                };
                TEST_CHECK_EQUAL(no.value(), qnp::Name("value1"));
            }

            // Creation with unspecified value
            {
                NameOption no{ Options{ { "unused"_ok, "foo"_ov } }, "key"_ok, qnp::Name("value1") };
                TEST_CHECK_EQUAL(no.value(), qnp::Name("value1"));
            }

            // Creation without default value
            {
                NameOption no{
                    Options{ { "key"_ok, "value4"_ov }, { "unused"_ok, "foo"_ov } },
                    "key"_ok,
                };
                TEST_CHECK_EQUAL(no.value(), qnp::Name("value4"));
            }

            // Creation with unspecified value, non-empty list, no default value
            {
                auto test = []() { NameOption no{ Options{ { "unused"_ok, "foo"_ov } }, "key"_ok }; };
                TEST_CHECK_THROWS(UnspecifiedOptionError, test());
            }
        }
} name_option_test;

class SwitchOptionTest : public TestCase
{
    public:
        SwitchOptionTest() :
            TestCase("switch_option_test")
        {
        }

        virtual void
        run() const
        {
            // Creation with valid default value, value = default value, non-empty list
            {
                SwitchOption so{
                    Options{ { "key"_ok, "value1"_ov }, { "unused"_ok, "foo"_ov } },
                    "key"_ok,
                    { "value1"_ov, "value2"_ov, "value4"_ov },
                    "value1"_ov
                };
                TEST_CHECK_EQUAL(so.value(), "value1");
            }

            // Creation with unspecified value, non-empty list
            {
                SwitchOption so{
                    Options{ { "unused"_ok, "foo"_ov } },
                    "key"_ok,
                    { "value1"_ov, "value2"_ov, "value4"_ov },
                    "value1"_ov
                };
                TEST_CHECK_EQUAL(so.value(), "value1");
            }

            // Creation with non-empty list, no default value
            {
                SwitchOption so{
                    Options{ { "key"_ok, "value4"_ov }, { "unused"_ok, "foo"_ov } },
                    "key"_ok,
                    { "value1"_ov, "value2"_ov, "value4"_ov }
                };
                TEST_CHECK_EQUAL(so.value(), "value4");
            }

            // Creation with unspecified value, non-empty list, no default value
            {
                auto test = []()
                {
                    SwitchOption so{
                        Options{ { "unused"_ok, "foo"_ov } },
                        "key"_ok,
                        { "value1"_ov, "value2"_ov, "value4"_ov }
                    };
                };
                TEST_CHECK_THROWS(UnspecifiedOptionError, test());
            }

            // Creation with value not in list of allowed values
            {
                auto test = []()
                {
                    SwitchOption so{
                        Options{ { "key"_ok, "value3"_ov }, { "unused"_ok, "foo"_ov } },
                        "key"_ok,
                        { "value1"_ov, "value2"_ov, "value4"_ov },
                        "value1"_ov
                    };
                };
                TEST_CHECK_THROWS(InvalidOptionValueError, test());
            }

            // Creating with empty list
            {
                auto test = []()
                {
                    SwitchOption so{
                        Options{ { "key"_ok, "value1"_ov }, { "unused"_ok, "foo"_ov } },
                        "key"_ok,
                        {},
                        "value1"_ov
                    };
                };
                TEST_CHECK_THROWS(InternalError, test());
            }
        }
} switch_option_test;

class SpecifiedOptionTest : public TestCase
{
    public:
        SpecifiedOptionTest() :
            TestCase("specified_option_test")
        {
        }

        virtual void
        run() const
        {
            // specify permitted options
            std::vector<OptionSpecification> specifications{
                { "key-with-full-specification"_ok, { "value1"_ov, "value2"_ov, "value4"_ov }, "value1"_ov },
                { "key-without-default"_ok, { "value1"_ov, "value2"_ov, "value4"_ov } }
            };

            // Creation of fully specified option, with value
            {
                SpecifiedOption so{
                    Options{ { "key-with-full-specification"_ok, "value1"_ov }, { "unused"_ok, "foo"_ov } },
                    specifications,
                    "key-with-full-specification"_ok
                };
                TEST_CHECK_EQUAL(so.value(), "value1");
            }

            // Creation of fully specified option, without value
            {
                SpecifiedOption so{ Options{ { "unused"_ok, "foo"_ov } }, specifications, "key-with-full-specification"_ok };
                TEST_CHECK_EQUAL(so.value(), "value1");
            }

            // Creation of specified option without default value, with value
            {
                SpecifiedOption so{
                    Options{ { "key-without-default"_ok, "value4"_ov }, { "unused"_ok, "foo"_ov } },
                    specifications,
                    "key-without-default"_ok
                };
                TEST_CHECK_EQUAL(so.value(), "value4");
            }
            // Creation of specified option without default value, without value
            {
                auto test = [specifications]() { SpecifiedOption so{ Options{ { "unused"_ok, "foo"_ov } }, specifications, "key-without-default"_ok }; };
                TEST_CHECK_THROWS(UnspecifiedOptionError, test());
            }
        }
} specified_option_test;

class RestrictedOptionTest : public TestCase
{
    public:
        RestrictedOptionTest() :
            TestCase("restricted_option_test")
        {
        }

        virtual void
        run() const
        {
            // specify permitted options
            std::vector<OptionSpecification> specifications{
                { "key-with-default"_ok, { "value1"_ov, "value2"_ov, "value4"_ov }, "value1"_ov },
                { "key-without-value"_ok, { "foo"_ov, "bar"_ov }, "foo"_ov },
                { "key-without-default"_ok, { "value1"_ov, "value2"_ov, "value4"_ov } },
                { "key-without-value-and-default"_ok, { "foo"_ov, "bar"_ov } },
                { "key-with-invalid-default"_ok, { "value1"_ov, "value2"_ov, "value4"_ov }, "value3"_ov },
                { "key-with-invalid-value"_ok, { "value1"_ov, "value2"_ov, "value4"_ov }, "value1"_ov },
            };

            // Creation of option with valid default value, with value = default value
            {
                RestrictedOption so{
                    Options{ { "key-with-default"_ok, "value1"_ov }, { "unused"_ok, "foo"_ov } },
                    specifications,
                    "key-with-default"_ok
                };
                TEST_CHECK_EQUAL(so.value(), "value1");
            }

            // Creation of option with valid default value, with unspecified value
            {
                RestrictedOption so{ Options{ { "unused"_ok, "foo"_ov } }, specifications, "key-without-value"_ok };
                TEST_CHECK_EQUAL(so.value(), "foo");
            }

            // Creation of option without default valuee, with valid value
            {
                RestrictedOption so{
                    Options{ { "key-without-default"_ok, "value4"_ov }, { "unused"_ok, "foo"_ov } },
                    specifications,
                    "key-without-default"_ok
                };
                TEST_CHECK_EQUAL(so.value(), "value4");
            }

            // Creation of option without default value, with unspecified valu
            {
                auto test = [specifications]() { RestrictedOption so{ Options{ { "unused"_ok, "foo"_ov } }, specifications, "key-without-value-and-default"_ok }; };
                TEST_CHECK_THROWS(UnspecifiedOptionError, test());
            }

            // Creation with invalid value
            {
                auto test = [specifications]() { RestrictedOption so{ Options{ { "unused"_ok, "foo"_ov } }, specifications, "key-with-invalid-default"_ok }; };
                TEST_CHECK_THROWS(InvalidOptionValueError, test());
            }

            // Creation with invalid value
            {
                auto test = [specifications]()
                {
                    RestrictedOption so{
                        Options{ { "key-with-invalid-value"_ok, "value3"_ov }, { "unused"_ok, "foo"_ov } },
                        specifications,
                        "key-with-invalid-value"_ok
                    };
                };
                TEST_CHECK_THROWS(InvalidOptionValueError, test());
            }
        }
} restricted_option_test;

class IsospinOptionTest : public TestCase
{
    public:
        IsospinOptionTest() :
            TestCase("isospin_option_test")
        {
        }

        virtual void
        run() const
        {
            // correctly specify permitted options
            std::vector<OptionSpecification> specifications{
                { "I"_ok, { "0|2"_ov }, "0"_ov },
            };

            // incorrectly specify permitted options
            std::vector<OptionSpecification> invalid_specifications{
                { "I"_ok, std::vector<qnp::OptionValue>{ "0|2"_ov }, "0"_ov },
            };

            // Creation of option with invalid specification
            {
                auto test = [invalid_specifications]() { IsospinOption so{ Options{ { "I"_ok, "0"_ov } }, invalid_specifications, "I"_ok }; };
                TEST_CHECK_THROWS(InternalError, test());
            }

            // Creation of option with valid default value, with value = default value
            {
                IsospinOption so{ Options{ { "I"_ok, "0"_ov } }, specifications, "I"_ok };
                TEST_CHECK_EQUAL(so.value(), Isospin::zero);
            }

            // Creation of option with valid default value, with value != default value
            {
                IsospinOption so{ Options{ { "I"_ok, "2"_ov } }, specifications, "I"_ok };
                TEST_CHECK_EQUAL(so.value(), Isospin::two);
            }

            // Creation of option with valid default value, with value != default value but containing default value
            {
                IsospinOption so{ Options{ { "I"_ok, "0|2"_ov } }, specifications, "I"_ok };
                TEST_CHECK_EQUAL(so.value(), Isospin::zero | Isospin::two);
            }

            // Creation with invalid value
            {
                auto test = [specifications]() { IsospinOption so{ Options{ { "I"_ok, "1"_ov } }, specifications, "I"_ok }; };
                TEST_CHECK_THROWS(InvalidOptionValueError, test());
            }

            // Creation with invalid value but containing a valid value
            {
                auto test = [specifications]() { IsospinOption so{ Options{ { "I"_ok, "0|1"_ov } }, specifications, "I"_ok }; };
                TEST_CHECK_THROWS(InvalidOptionValueError, test());
            }
        }
} isospin_option_test;

class PartialWaveOptionTest : public TestCase
{
    public:
        PartialWaveOptionTest() :
            TestCase("partial_wave_option_test")
        {
        }

        virtual void
        run() const
        {
            // correctly specify permitted options
            std::vector<OptionSpecification> specifications{
                { "L"_ok, "S|P|D"_ov, "S|P"_ov },
            };

            // incorrectly specify permitted options
            std::vector<OptionSpecification> invalid_specifications{
                { "L"_ok, std::vector<qnp::OptionValue>{ "S|P|D"_ov }, "S|P"_ov },
            };

            // Creation of option with invalid specification
            {
                auto test = [invalid_specifications]() { PartialWaveOption so{ Options{ { "L"_ok, "S|P"_ov } }, invalid_specifications, "L"_ok }; };
                TEST_CHECK_THROWS(InternalError, test());
            }

            // Creation of option with valid default value, with value = default value
            {
                PartialWaveOption so{ Options{ { "L"_ok, "S|P"_ov } }, specifications, "L"_ok };
                TEST_CHECK_EQUAL(so.value(), PartialWave::S | PartialWave::P);
            }

            // Creation of option with valid default value, with value != default value but part of default value
            {
                PartialWaveOption so{ Options{ { "L"_ok, "P"_ov } }, specifications, "L"_ok };
                TEST_CHECK_EQUAL(so.value(), PartialWave::P);
            }

            // Creation of option with valid default value, with value != default value but containing default value
            {
                PartialWaveOption so{ Options{ { "L"_ok, "S|P|D"_ov } }, specifications, "L"_ok };
                TEST_CHECK_EQUAL(so.value(), PartialWave::S | PartialWave::P | PartialWave::D);
            }

            // Creation with invalid value
            {
                auto test = [specifications]() { PartialWaveOption so{ Options{ { "L"_ok, "F"_ov } }, specifications, "L"_ok }; };
                TEST_CHECK_THROWS(InvalidOptionValueError, test());
            }

            // Creation with invalid value but containing a valid value
            {
                auto test = [specifications]() { PartialWaveOption so{ Options{ { "L"_ok, "P|F"_ov } }, specifications, "L"_ok }; };
                TEST_CHECK_THROWS(InvalidOptionValueError, test());
            }
        }
} partial_wave_option_test;

class RiemannSheetOptionTest : public TestCase
{
    public:
        RiemannSheetOptionTest() :
            TestCase("riemann_sheet_option_test")
        {
        }

        virtual void
        run() const
        {
            // correctly specify permitted options
            std::vector<OptionSpecification> specifications{
                { "RS"_ok, { "1"_ov, "2"_ov, "22"_ov }, "1"_ov },
            };

            // Creation of option with valid default value, with value = default value
            {
                RiemannSheetOption<2> so{ Options{ { "RS"_ok, "1"_ov } }, specifications, "RS"_ok };
                RiemannSheet<2>       rs = so.value();
                TEST_CHECK_EQUAL_STR("0", stringify(rs[1]));
            }

            // Creation of option with valid default value, with value != default value
            {
                RiemannSheetOption<2> so{ Options{ { "RS"_ok, "2"_ov } }, specifications, "RS"_ok };
                RiemannSheet<2>       rs = so.value();
                TEST_CHECK_EQUAL_STR("1", stringify(rs[0]));
            }

            // Creation with value not in list of allowed values
            {
                auto test = [specifications]() { RiemannSheetOption<2> so{ Options{ { "RS"_ok, "12"_ov } }, specifications, "RS"_ok }; };
                TEST_CHECK_THROWS(InvalidOptionValueError, test());
            }

            // Creation with a value that selects the same sheet as an allowed value
            {
                RiemannSheetOption<2> so{ Options{ { "RS"_ok, "21"_ov } }, specifications, "RS"_ok };
                TEST_CHECK(so.value() == destringify<RiemannSheet<2>>("2"));
            }

            // Creation with values that do not parse
            {
                auto test_char = [specifications]() { RiemannSheetOption<2> so{ Options{ { "RS"_ok, "13"_ov } }, specifications, "RS"_ok }; };
                TEST_CHECK_THROWS(InvalidOptionValueError, test_char());

                auto test_length = [specifications]() { RiemannSheetOption<2> so{ Options{ { "RS"_ok, "222"_ov } }, specifications, "RS"_ok }; };
                TEST_CHECK_THROWS(InvalidOptionValueError, test_length());
            }

            // An empty list of allowed values permits any Riemann sheet; default key
            {
                const std::vector<OptionSpecification> any_specifications{
                    { "riemann-sheet"_ok, std::vector<qnp::OptionValue>{}, "1"_ov },
                };

                RiemannSheetOption<2> so{ Options{ { "riemann-sheet"_ok, "12"_ov } }, any_specifications };
                TEST_CHECK(so.value() == destringify<RiemannSheet<2>>("12"));

                RiemannSheetOption<2> so_default{ Options{}, any_specifications };
                TEST_CHECK(so_default.value() == RiemannSheet<2>{});
            }
        }
} riemann_sheet_option_test;
