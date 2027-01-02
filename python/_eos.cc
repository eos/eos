/* vim: set sw=4 sts=4 et foldmethod=marker : */

/*
 * Copyright (c) 2016-2026 Danny van Dyk
 * Copyright (c) 2021-2023 Philip Lüghausen
 * Copyright (c) 2024-2026 Lorenz Gärtner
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

#include "eos/benchmarks.hh"
#include "eos/config.hh"
#include "eos/constraint.hh"
#include "eos/models/model.hh"
#include "eos/nonlocal-form-factors/charm-loops-impl.hh"
#include "eos/observable.hh"
#include "eos/reference.hh"
#include "eos/signal-pdf.hh"
#include "eos/statistics/goodness-of-fit.hh"
#include "eos/statistics/log-likelihood.hh"
#include "eos/statistics/log-posterior.hh"
#include "eos/statistics/log-prior.hh"
#include "eos/statistics/test-statistic-impl.hh"
#include "eos/statistics/unbinned-observations.hh"
#include "eos/utils/detector-level-pdf.hh"
#include "eos/utils/kinematic.hh"
#include "eos/utils/log.hh"
#include "eos/utils/memoise.hh"
#include "eos/utils/options.hh"
#include "eos/utils/parameters.hh"
#include "eos/utils/qualified-name.hh"
#include "eos/utils/reference-name.hh"
#include "eos/utils/thread_pool.hh"
#include "eos/utils/units.hh"
#include "eos/utils/wilson-polynomial.hh"

#include "python/_eos/converters.hh"
#include "python/_eos/external-log-likelihood-block.hh"
#include "python/_eos/external-log-prior.hh"
#include "python/_eos/external-observable.hh"
#include "python/_eos/gil.hh"
#include "python/_eos/log.hh"
#include "python/_eos/version.hh"
#include "python/_eos/wrappers.hh"

#include <boost/python.hpp>
#include <boost/python/raw_function.hpp>

#include <cstring>
#include <memory>
#include <tuple>
#include <type_traits>

using namespace boost::python;
using namespace eos;

namespace impl
{
    // converter for std::pair
    // converts a std::pair instance to a Python tuple, from Boost Python example
    template <typename T1, typename T2> struct std_pair_to_tuple
    {
            static PyObject *
            convert(const std::pair<T1, T2> & p)
            {
                return boost::python::incref(boost::python::make_tuple(p.first, p.second).ptr());
            }

            static const PyTypeObject *
            get_pytype()
            {
                return &PyTuple_Type;
            }
    };

    // Helper for convenience.
    template <typename T1, typename T2> struct std_pair_to_python_converter
    {
            std_pair_to_python_converter()
            {
                boost::python::to_python_converter<std::pair<T1, T2>,
                                                   std_pair_to_tuple<T1, T2>,
                                                   true // std_pair_to_tuple has get_pytype
                                                   >();
            }
    };

    // converts a std::tuple instance to a Python tuple, from Boost Python example
    template <typename... Args_> struct std_tuple_to_python_tuple_converter
    {
            template <size_t... Indices_>
            static boost::python::tuple
            _make_tuple(const std::index_sequence<Indices_...> &, const std::tuple<Args_...> & t)
            {
                return boost::python::make_tuple(std::get<Indices_>(t)...);
            }

            static PyObject *
            convert(const std::tuple<Args_...> & t)
            {
                return boost::python::incref(boost::python::tuple(_make_tuple(std::make_index_sequence<sizeof...(Args_)>{}, t)).ptr());
            }
    };

    template <typename... Args>
    void
    expose_std_tuple_to_python()
    {
        boost::python::to_python_converter<std::tuple<Args...>, std_tuple_to_python_tuple_converter<Args...>>();
    }

    // converter for std::vector
    // converts a std::vector instance to a Python list
    template <typename T> struct std_vector_to_list
    {
            static PyObject *
            convert(const std::vector<T> & v)
            {
                boost::python::list ret;
                for (const T & e : v)
                {
                    ret.append(e);
                }

                return incref(ret.ptr());
            }

            static const PyTypeObject *
            get_pytype()
            {
                return &PyList_Type;
            }
    };

    // Helper for convenience.
    template <typename T> struct std_vector_to_python_converter
    {
            std_vector_to_python_converter()
            {
                boost::python::to_python_converter<std::vector<T>,
                                                   std_vector_to_list<T>,
                                                   true // std_vector_to_list has get_pytype
                                                   >();
            }
    };

    template <typename T> struct iterable_to_std_vector_converter
    {
            iterable_to_std_vector_converter() { converter::registry::push_back(&convertible, &construct, type_id<std::vector<T>>()); }

            static void *
            convertible(PyObject * obj_ptr)
            {
                // the second condition is important, for some reason otherwise there were attempted conversions of Body to list which failed afterwards.
                if ((! PySequence_Check(obj_ptr)) || (! PyObject_HasAttrString(obj_ptr, "__len__")))
                {
                    return nullptr;
                }

                return obj_ptr;
            }

            static void
            construct(PyObject * obj_ptr, converter::rvalue_from_python_stage1_data * data)
            {
                void * storage = ((converter::rvalue_from_python_storage<std::vector<T>> *) (data))->storage.bytes;
                new (storage) std::vector<T>();
                std::vector<T> * v = (std::vector<T> *) (storage);

                // copy a contiguous one-dimensional buffer of doubles (e.g. a numpy array) in one go
                if constexpr (std::is_same_v<T, double>)
                {
                    Py_buffer view;
                    if (PyObject_CheckBuffer(obj_ptr) && (0 == PyObject_GetBuffer(obj_ptr, &view, PyBUF_C_CONTIGUOUS | PyBUF_FORMAT)))
                    {
                        const bool is_double = (1 == view.ndim) && (sizeof(double) == view.itemsize) && (nullptr != view.format) && (0 == std::strcmp(view.format, "d"));
                        // memcpy, since the buffer protocol does not guarantee alignment for double
                        if (is_double)
                        {
                            v->resize(view.len / view.itemsize);
                            std::memcpy(v->data(), view.buf, view.len);
                        }
                        PyBuffer_Release(&view);

                        if (is_double)
                        {
                            data->convertible = storage;
                            return;
                        }
                    }
                    PyErr_Clear();
                }

                int l = PySequence_Size(obj_ptr);
                if (l < 0)
                {
                    abort();
                }
                /*std::cerr<<"l="<<l<<"; "<<typeid(T).name()<<std::endl;*/
                v->reserve(l);
                for (int i = 0; i < l; i++)
                {
                    // PySequence_GetItem() returns a new reference, released by the handle
                    object item(handle<>(PySequence_GetItem(obj_ptr, i)));

                    // the explicit check avoids a spurious -Wmaybe-uninitialized
                    extract<T> element(item);
                    if (! element.check())
                    {
                        PyErr_Format(PyExc_TypeError, "cannot convert sequence element %d of type '%s'", i, Py_TYPE(item.ptr())->tp_name);
                        throw_error_already_set();
                    }
                    v->push_back(element());
                }
                data->convertible = storage;
            }
    };

    // Windows as a sequence of boxes, each a sequence of one (min, max) pair per axis; None yields no windows.
    std::vector<DetectorLevelPDF::Window>
    windows_from_python(const boost::python::object & windows)
    {
        std::vector<DetectorLevelPDF::Window> result;
        if (windows.is_none())
        {
            return result;
        }

        for (boost::python::ssize_t w = 0; w < boost::python::len(windows); ++w)
        {
            const boost::python::object box = windows[w];
            DetectorLevelPDF::Window    window;
            for (boost::python::ssize_t i = 0; i < boost::python::len(box); ++i)
            {
                const boost::python::object interval = box[i];
                if (boost::python::len(interval) != 2)
                {
                    throw InternalError("each interval of a window must be a pair (min, max)");
                }
                window.emplace_back(boost::python::extract<double>(interval[0])(), boost::python::extract<double>(interval[1])());
            }
            result.push_back(std::move(window));
        }

        return result;
    }

    double
    DetectorLevelPDF_integral(const DetectorLevelPDF & pdf, const boost::python::object & windows)
    {
        return pdf.integral(windows_from_python(windows));
    }

    // An unbinned log-likelihood block from either shared observations or an array of events.
    template <LogLikelihoodBlockPtr (*from_handle_)(ObservableCache, const std::shared_ptr<DetectorLevelPDF> &, const UnbinnedObservations &,
                                                    const std::vector<DetectorLevelPDF::Window> &),
              LogLikelihoodBlockPtr (*from_values_)(ObservableCache, const std::shared_ptr<DetectorLevelPDF> &, const std::vector<double> &,
                                                    const std::vector<DetectorLevelPDF::Window> &)>
    LogLikelihoodBlockPtr
    unbinned_block(ObservableCache cache, const std::shared_ptr<DetectorLevelPDF> & pdf, const boost::python::object & observations, const boost::python::object & windows)
    {
        boost::python::extract<UnbinnedObservations> handle(observations);
        if (handle.check())
        {
            return from_handle_(cache, pdf, handle(), windows_from_python(windows));
        }

        return from_values_(cache, pdf, boost::python::extract<std::vector<double>>(observations)(), windows_from_python(windows));
    }
} // namespace impl

BOOST_PYTHON_MODULE(_eos)
{
    using namespace boost::python;
    using namespace eos;

    // enable manually defined docstrings and python signatures, but disable
    // automatically generated C++ signatures.
    docstring_options local_docstring_options(true, true, false);

    // eos::Exception
    register_exception_translator<Exception>(&::impl::translate_exception);

    // native eos logging: provide functions and enum type
    def("_register_log_callback", &::impl::register_log_callback);
    def("_emit_native_log", &::impl::emit_native_log);
    def("_set_native_log_level", &::impl::set_native_log_level);
    enum_<LogLevel>("_NativeLogLevel")
            .value("SILENT", ll_silent)
            .value("ERROR", ll_error)
            .value("WARNING", ll_warning)
            .value("SUCCESS", ll_success)
            .value("COMPLETED", ll_completed)
            .value("INPROGRESS", ll_inprogress)
            .value("INFO", ll_informational)
            .value("DEBUG", ll_debug);

    // {{{ eos/utils
    // MemoisationControl
    class_<MemoisationControl, boost::noncopyable>("MemoisationControl", R"(
            Controls the process-wide memoisation caches.
        )",
                                                   no_init)
            .def("instance", &MemoisationControl::instance, return_value_policy<reference_existing_object>(), R"(
            Returns the process-wide MemoisationControl instance.

            :rtype: eos.MemoisationControl
        )")
            .staticmethod("instance")
            .def("clear", &MemoisationControl::clear, R"(
            Clears every memoisation cache registered with this instance.
        )");

    // qnp::Prefix
    class_<qnp::Prefix>("qnpPrefix", R"(
            Represents the prefix part of a :class:`QualifiedName <eos.QualifiedName>`, i.e. the part
            preceding the '::'.

            Objects of this class are returned by :meth:`QualifiedName.prefix_part <eos.QualifiedName.prefix_part>`
            and can be created from a ``str``.
        )",
                        init<std::string>())
            .def("__repr__", &qnp::Prefix::str, return_value_policy<copy_const_reference>())
            .def("__str__", &qnp::Prefix::str, return_value_policy<copy_const_reference>())
            .def("__lt__", &qnp::Prefix::operator<);

    // qnp::Name
    class_<qnp::Name>("qnpName", R"(
            Represents the name part of a :class:`QualifiedName <eos.QualifiedName>`, i.e. the part
            following the '::' and preceding any optional '@'.

            Objects of this class are returned by :meth:`QualifiedName.name_part <eos.QualifiedName.name_part>`
            and can be created from a ``str``.
        )",
                      init<std::string>())
            .def("__repr__", &qnp::Name::str, return_value_policy<copy_const_reference>())
            .def("__str__", &qnp::Name::str, return_value_policy<copy_const_reference>())
            .def("__lt__", &qnp::Name::operator<);

    // qnp::Suffix
    class_<qnp::Suffix>("qnpSuffix", R"(
            Represents the suffix part of a :class:`QualifiedName <eos.QualifiedName>`, i.e. the part
            following the optional '@'.

            Objects of this class are returned by :meth:`QualifiedName.suffix_part <eos.QualifiedName.suffix_part>`
            and can be created from a ``str``.
        )",
                        init<std::string>())
            .def("__repr__", &qnp::Suffix::str, return_value_policy<copy_const_reference>())
            .def("__str__", &qnp::Suffix::str, return_value_policy<copy_const_reference>())
            .def("__lt__", &qnp::Suffix::operator<);

    // qnp::OptionKey
    class_<qnp::OptionKey>("qnpOptionKey", R"(
            Represents the key of a single option within the options part of a
            :class:`QualifiedName <eos.QualifiedName>`, i.e. the part of an option preceding the '='.

            Objects of this class occur when iterating :meth:`QualifiedName.options_part <eos.QualifiedName.options_part>`
            and can be created from a ``str``.
        )",
                           init<std::string>())
            .def("__repr__", &qnp::OptionKey::str, return_value_policy<copy_const_reference>())
            .def("__str__", &qnp::OptionKey::str, return_value_policy<copy_const_reference>());
    implicitly_convertible<std::string, qnp::OptionKey>();

    // qnp::OptionValue
    class_<qnp::OptionValue>("qnpOptionValue", R"(
            Represents the value of a single option within the options part of a
            :class:`QualifiedName <eos.QualifiedName>`, i.e. the part of an option following the '='.

            Objects of this class occur when iterating :meth:`QualifiedName.options_part <eos.QualifiedName.options_part>`
            and can be created from a ``str``.
        )",
                             init<std::string>())
            .def("__repr__", &qnp::OptionValue::str, return_value_policy<copy_const_reference>())
            .def("__str__", &qnp::OptionValue::str, return_value_policy<copy_const_reference>())
            .def("__eq__", &qnp::OptionValue::operator==)
            .def("__lt__", &qnp::OptionValue::operator<);
    implicitly_convertible<std::string, qnp::OptionValue>();

    // QualifiedName
    class_<QualifiedName>("QualifiedName", R"(
            Represent a qualified (i.e. complete and syntactically correct) name.

            EOS uses qualified names when naming any observable or constraint. The
            composition is approximately::

                PREFIX::NAME@SUFFIX;OPTIONS

        )",
                          init<std::string>())
            .def("__repr__", &QualifiedName::full, return_value_policy<copy_const_reference>())
            .def("__str__", &QualifiedName::str, return_value_policy<copy_const_reference>())
            .def("__eq__", &QualifiedName::operator==)
            .def("__ne__", &QualifiedName::operator!=)
            .def("__lt__", &QualifiedName::operator<)
            .def("prefix_part", &QualifiedName::prefix_part, return_value_policy<copy_const_reference>(), R"(
            Returns the prefix part of the name, i.e., the part preceding the '::'.
        )",
                 args("self"))
            .def("name_part", &QualifiedName::name_part, return_value_policy<copy_const_reference>(), R"(
            Returns the name part of the name, i.e., the part following the '::' and preceding any
            optional '@'.
        )",
                 args("self"))
            .def("suffix_part", &QualifiedName::suffix_part, return_value_policy<copy_const_reference>(), R"(
            Returns the optional suffix part of the name, i.e., the part following the optional '@'.
        )",
                 args("self"))
            .def("options_part", &QualifiedName::options, return_value_policy<copy_const_reference>(), R"(
            Returns the optional options part of the name, i.e., the part following the optional ';'.
        )",
                 args("self"))
            .def("full", &QualifiedName::full, return_value_policy<copy_const_reference>(), R"(
            Returns the full name, i.e., the concatenation of all parts.
        )",
                 args("self"));
    implicitly_convertible<std::string, QualifiedName>();
    ::impl::std_vector_to_python_converter<QualifiedName> converter_vector_qualified_name;

    class_<ExpressionReferences>("ExpressionReferences", R"(
            Represents the observables and parameters that an observable expression refers to.

            Objects of this class cannot be created directly; they are returned by
            :func:`analyze_expression <eos.analyze_expression>`.
        )",
                                 no_init)
            .add_property("observables", make_getter(&ExpressionReferences::observables, return_value_policy<return_by_value>()),
                          R"(
            The names of the observables that the expression refers to.

            :rtype: list of eos.QualifiedName
        )")
            .add_property("parameters", make_getter(&ExpressionReferences::parameters, return_value_policy<return_by_value>()), R"(
            The names of the parameters that the expression refers to.

            :rtype: list of eos.QualifiedName
        )");

    def("analyze_expression", &analyze_expression, args("input"), R"(
        Returns the names that an observable expression refers to.

        Names enclosed in ``<<`` and ``>>`` are read as observables, names enclosed in ``[[`` and
        ``]]`` as parameters. The names are only checked for being syntactically valid; they need
        not be known to EOS.

        :param input: The expression to analyze.
        :type input: str

        :return: The names that the expression refers to.
        :rtype: eos.ExpressionReferences

        :raises RuntimeError: if the expression does not parse, or if it contains a name that is
            not a valid qualified name.
        )");


    // ParameterSection
    class_<ParameterSection>("ParameterSection", R"(
            Represents one section of the parameters known to EOS.

            Sections are the coarsest level at which the parameters are organised; each contains one or
            more :class:`ParameterGroup <eos.ParameterGroup>` objects. Objects of this class are obtained
            by iterating :meth:`Parameters.sections <eos._Parameters.sections>`.
        )",
                             no_init)
            .def("__iter__", range(&ParameterSection::begin, &ParameterSection::end), R"(
            Returns an iterator over the :class:`ParameterGroup <eos.ParameterGroup>` objects in this section.
        )")
            .def("name", &ParameterSection::name, return_value_policy<copy_const_reference>(), R"(
            Returns the name of this section.

            :rtype: str
        )",
                 args("self"))
            .def("description", &ParameterSection::description, return_value_policy<copy_const_reference>(), R"(
            Returns the description of this section.

            :rtype: str
        )",
                 args("self"));

    // ParameterGroup
    class_<ParameterGroup>("ParameterGroup", R"(
            Represents one group of parameters within a :class:`ParameterSection <eos.ParameterSection>`.

            Groups are the finest level at which the parameters are organised; each contains one or more
            :class:`Parameter <eos.Parameter>` objects.
        )",
                           no_init)
            .def("__iter__", range(&ParameterGroup::begin, &ParameterGroup::end), R"(
            Returns an iterator over the :class:`Parameter <eos.Parameter>` objects in this group.
        )")
            .def("name", &ParameterGroup::name, return_value_policy<copy_const_reference>(), R"(
            Returns the name of this group.

            :rtype: str
        )",
                 args("self"))
            .def("description", &ParameterGroup::description, return_value_policy<copy_const_reference>(), R"(
            Returns the description of this group.

            :rtype: str
        )",
                 args("self"));

    // Parameters::Generation
    class_<Parameters::Generation>("_ParametersGeneration", R"(
            Identifies the state of a set of parameters.

            Two instances compare equal if and only if they have been obtained from the same
            set of parameters without an intervening write to any of its parameters.
        )",
                                   no_init)
            .def(self == self)
            .def(self != self);

    // Parameters
    class_<Parameters>("_Parameters", R"(
            Represents the set of parameters known to EOS.

            This is the native base class of :class:`eos.Parameters <eos.Parameters>`, which should be
            used instead. Objects of this class cannot be created directly; use the
            :meth:`Defaults <eos._Parameters.Defaults>` static method to obtain an independent instance
            of the default set of parameters.
        )",
                       no_init)
            .def("Defaults", &Parameters::Defaults, R"(
            Returns an independent instance of the default set of parameters known to EOS.

            :rtype: eos.Parameters
        )")
            .staticmethod("Defaults")
            .def("__getitem__", (Parameter(Parameters::*)(const QualifiedName &) const) &Parameters::operator[])
            .def("by_id", (Parameter(Parameters::*)(const Parameter::Id &) const) &Parameters::operator[], R"(
            Returns the parameter with the given internal id.

            :param id: The internal id of the parameter.
            :type id: int
            :rtype: eos.Parameter
        )",
                 args("self", "id"))
            .def("__iter__", range(&Parameters::begin, &Parameters::end))
            .def("__contains__", &Parameters::has, R"(
            Returns whether a parameter with the given name is part of this set of parameters.

            :param name: The name of the parameter.
            :type name: eos.QualifiedName
            :rtype: bool
        )",
                 args("self", "name"))
            .def("declare", &Parameters::declare,
                 R"(
            Declare a new parameter as part of the default parameter set.

            :param name: The name of the parameter to declare.
            :type name: eos.QualifiedName
            :param latex: The LaTeX representation for the parameter.
            :type latex: str
            :param unit: The unit in which the parameter is expressed.
            :type unit: eos.Unit
            :param value: The initial value for the parameter.
            :type value: float
            :param min: The minimum value that the parameter can attain.
            :type min: float
            :param max: The maximum value that the parameter can attain.
            :type max: float
            )",
                 args("name", "latex", "unit", "value", "min", "max"))
            .staticmethod("declare")
            .def("declare_and_insert", &Parameters::declare_and_insert,
                 R"(
            Declare a new parameter as part of the default parameter set and
            insert it into this parameter set.

            :param name: The name of the parameter to declare.
            :type name: eos.QualifiedName
            :param latex: The LaTeX representation for the parameter.
            :type latex: str
            :param unit: The unit in which the parameter is expressed.
            :type unit: eos.Unit
            :param value: The initial value for the parameter.
            :type value: float
            :param min: The minimum value that the parameter can attain.
            :type min: float
            :param max: The maximum value that the parameter can attain.
            :type max: float
            :return: The newly inserted parameter.
            :rtype: eos.Parameter
            )",
                 args("self", "name", "latex", "unit", "value", "min", "max"))
            .def("redirect", &Parameters::redirect,
                 R"(
            Redirect a parameter name to a different parameter id in the default set of parameters.

            The internal mapping of the parameter name will be redirected to the new id.
            If the the parameter's previous id is not already aliased, it will become inaccessible.
            This is useful for example to alias a parameter name to a different parameter object.

            :param name: The name of the parameter to be redirected.
            :type name: eos.QualifiedName
            :param id: The id of the parameter to which the name shall be redirected.
            :type id: int
            )",
                 args("name", "id"))
            .staticmethod("redirect")
            .def("sections", range(&Parameters::begin_sections, &Parameters::end_sections), R"(
            Returns an iterator over the sections into which the known parameters are grouped.
        )")
            .def("set", &Parameters::set,
                 R"(
            Set the value of a parameter.

            :param name: The name of the parameter to set.
            :type name: str
            :param value: The value to set the parameter to.
            :type value: float
            )",
                 args("self", "name", "value"))
            .def("has", &Parameters::has,
                 R"(
            Returns whether a parameter of the given name is part of this set.

            :param name: The name of the parameter to look up.
            :type name: eos.QualifiedName
            :rtype: bool
            )",
                 args("self", "name"))
            .def("override_from_file", &Parameters::override_from_file,
                 R"(
            Overrides parameter values from a YAML file.

            :param file: The path to the YAML file with the parameter values.
            :type file: str
            )",
                 args("self", "file"))
            .add_property("generation", &Parameters::generation, R"(
            The current generation of this set of parameters.

            The generation changes whenever any of the parameters is written to. It is
            invariant under reading any of the parameters.

            The value is an opaque ``_ParametersGeneration`` object. Two values compare
            equal if and only if no parameter has been written to in between.
        )");

    // Parameter
    class_<Parameter>("Parameter", R"(
            Represents a single real-valued scalar parameter in EOS.

            Users cannot directly create new objects of this class. However, new named sets of parameters can be created,
            via the :class:`eos.Parameters <eos.Parameters>` class, from which the parameter of interest can be extracted, inspected, and altered.
        )",
                      no_init)
            .def(float_(self))
            .def("central", &Parameter::central, return_value_policy<copy_const_reference>(),
                 R"(
            Returns the default central value of the parameter.

            :rtype: float
            )",
                 args("self"))
            .def("max", &Parameter::max, return_value_policy<copy_const_reference>(),
                 R"(
            Returns the maximum value that the parameter is allowed to take.

            :rtype: float
            )",
                 args("self"))
            .def("min", &Parameter::min, return_value_policy<copy_const_reference>(),
                 R"(
            Returns the minimum value that the parameter is allowed to take.

            :rtype: float
            )",
                 args("self"))
            .def("name", &Parameter::name, return_value_policy<copy_const_reference>(),
                 R"(
            Returns the name of the parameter.

            :rtype: str
            )",
                 args("self"))
            .def("latex", &Parameter::latex, return_value_policy<copy_const_reference>(),
                 R"(
            Returns the LaTeX representation of the parameter.

            :rtype: str
            )",
                 args("self"))
            .def("unit", &Parameter::unit,
                 R"(
            Returns the unit of the parameter.

            :rtype: eos.Unit
            )",
                 args("self"))
            .def("set", &Parameter::set,
                 R"(
            Set the value of a parameter.

            :param value: The value to set the parameter to.
            :type value: float
            )",
                 args("self", "value"))
            .def("set_generator", &Parameter::set_generator,
                 R"(
            Set the generator value of a parameter.

            :param value: The value to set the parameter's generator to.
            :type value: float
            )",
                 args("self", "value"))
            .def("set_max", &Parameter::set_max,
                 R"(
            Set the maximum value that the parameter is allowed to take.

            :param value: The maximum value to set.
            :type value: float
            )",
                 args("self", "value"))
            .def("set_min", &Parameter::set_min,
                 R"(
            Set the minimum value that the parameter is allowed to take.

            :param value: The minimum value to set.
            :type value: float
            )",
                 args("self", "value"))
            .def("evaluate", &Parameter::evaluate,
                 R"(
            Return the current value of a parameter.

            :rtype: float
            )",
                 args("self"))
            .def("evaluate_generator", &Parameter::evaluate_generator,
                 R"(
            Return the current generator value of a parameter.

            :rtype: float
            )",
                 args("self"));

    // ParameterUser
    class_<ParameterUser>("ParameterUser", R"(
            Represents an entity that uses a set of parameters.

            This is a base class; it records which parameters an entity depends on, so that the
            entity can be notified when one of them changes. :class:`Observable <eos.Observable>`
            derives from it.
        )",
                          no_init)
            .def("used_parameter_ids", range(&ParameterUser::begin, &ParameterUser::end), R"(
            Returns an iterator over the ids of the parameters used by this entity.

            Each id can be passed to :meth:`Parameters.by_id <eos._Parameters.by_id>` to obtain the
            corresponding :class:`Parameter <eos.Parameter>`.
        )");

    // Kinematics
    class_<Kinematics>("Kinematics", R"(
            Represents the set of kinematic variables relevant to an :class:`observable <eos.Observable>`.

            Initialize a new set of kinematic variables. The inital set of variables and their initial
            set of values can be provided through keyword arguments, e.g. using

            .. code-block::

               k = eos.Kinematics(q2=0.4, k2=0.0)                      # default keyword arguments
               k = eos.Kinematics({'q2': 0.4, 'cos(theta_l)': -1.0})   # use a dictionary if variable names are not
                                                                       # valid python identifiers
        )",
                       no_init)
            .def("__init__", raw_function(&::impl::Kinematics_ctor))
            .def(init<>())
            .def("__add__", &Kinematics::operator+)
            .def("__iter__", range(&Kinematics::begin, &Kinematics::end))
            .def("__getitem__", (KinematicVariable(Kinematics::*)(const std::string &) const) &Kinematics::operator[])
            .def("__contains__", &Kinematics::has, R"(
            Returns whether a kinematic variable, or an alias thereof, with the given name is part of this set of kinematic variables.

            :param name: The name of the kinematic variable.
            :type name: str
            :rtype: bool
        )",
                 args("self", "name"))
            .def("declare", &Kinematics::declare, return_value_policy<return_by_value>(), R"(
            Declares a new kinematic variable.

            :param name: The name of the new kinematic variable.
            :type name: str
            :param value: The initial value for the new kinematic variable.
            :type value: float
        )",
                 args("self", "name", "value"))
            .def("__str__", &Kinematics::as_string);

    // KinematicVariable
    class_<KinematicVariable>("KinematicVariable", R"(
            Represents a single kinematic variable within a :class:`Kinematics <eos.Kinematics>` object.

            Users cannot directly create new objects of this class. They are obtained from a
            :class:`Kinematics <eos.Kinematics>` object by name, by iteration, or as the result of
            :meth:`Kinematics.declare <eos.Kinematics.declare>`.

            An object of this class is a handle to the variable rather than a copy of its value:
            :meth:`set <eos.KinematicVariable.set>` changes the value seen by the owning
            :class:`Kinematics <eos.Kinematics>` object and by everything bound to it.
        )",
                              no_init)
            .def(float_(self))
            .def("name", &KinematicVariable::name, return_value_policy<copy_const_reference>(), R"(
            Returns the name of this kinematic variable.

            :rtype: str
        )",
                 args("self"))
            .def("set", &KinematicVariable::set, R"(
            Sets the value of this kinematic variable.

            :param value: The new value of the kinematic variable.
            :type value: float
        )",
                 args("self", "value"))
            .def("evaluate", &KinematicVariable::evaluate, R"(
            Returns the current value of this kinematic variable.

            :rtype: float
        )",
                 args("self"));

    // Options
    enum_<OptionUsage>("OptionUsage", R"(
            How far an option has been consumed: never looked up, looked up without reading its value, or read.
        )")
            .value("none", OptionUsage::none)
            .value("queried", OptionUsage::queried)
            .value("read", OptionUsage::read);

    ::impl::std_pair_to_python_converter<const qnp::OptionKey, qnp::OptionValue> converter_options_iter;
    ::impl::std_vector_to_python_converter<qnp::OptionKey>                       converter_vector_option_key;
    class_<Options>("Options", R"(
            Represents the set of options provided to an observable.

            Options are pairs of (key, value) pairs. The list of valid keys and their
            respective valid options are specific to each observable. The initialization
            accepts keyword arguments, e.g.:

            .. code-block::

               o = eos.Options(model='WET')                   # default keyword arguments
               o = eos.Options({'form-factors': 'BSZ2015'})   # use a dictionary if option keys are not
                                                              # valid python identifiers
        )",
                    no_init)
            .def("__init__", raw_function(&::impl::Options_ctor))
            .def("__iter__", range(&Options::begin, &Options::end))
            .def(init<>())
            .def("declare", &Options::declare, R"(
            Declares an option as a (key, value) pair.

            :param key: The name of the option.
            :type key: str
            :param value: The value assigned to the option.
            :type value: str
        )",
                 args("self", "key", "value"))
            .def("__str__", &Options::as_string)
            .def("__eq__", &Options::operator==)
            .def("__add__", static_cast<Options (*)(const Options &, const Options &)>(&eos::operator+), R"(
            Merges two sets of options; the options of the right-hand side supersede those of the left-hand side.

            Reading a merged option records its usage in the set that supplied the value, or in both sets if their values agree.

            :param other: The options that supersede these options.
            :type other: eos.Options
            :rtype: eos.Options
        )",
                 args("self", "other"))
            .def("__getitem__", &Options::operator[], return_value_policy<copy_const_reference>())
            .def("__contains__", &Options::has, R"(
            Returns whether an option with the given key is part of this set of options.

            :param key: The key of the option.
            :type key: str
            :rtype: bool
        )",
                 args("self", "key"))
            .def("usage", &Options::usage, R"(
            Returns how far the option with the given key has been consumed.

            :param key: The key of the option.
            :type key: str
            :rtype: eos.OptionUsage
        )",
                 args("self", "key"))
            .def("unused_keys", &Options::unused_keys, R"(
            Returns the keys of all options whose values have not been read.

            :rtype: list of eos.qnpOptionKey
        )",
                 args("self"));

    // UnusedOption
    enum_<UnusedOption::Reason>("UnusedOptionReason", R"(
            Why the value of an option has not been read: it is superseded by a different value, it is looked up but its value is not read, or it is never looked up.
        )")
            .value("overridden", UnusedOption::Reason::overridden)
            .value("ignored", UnusedOption::Reason::ignored)
            .value("unused", UnusedOption::Reason::unused);

    ::impl::std_vector_to_python_converter<UnusedOption> converter_vector_unused_option;
    class_<UnusedOption>("UnusedOption", R"(
            Represents an option of a name whose value has not been read.

            Objects of this class cannot be created directly; they are obtained from :func:`unused_options <eos.unused_options>`.
        )",
                         no_init)
            .def_readonly("key", &UnusedOption::key, "The key of the option.")
            .def_readonly("value", &UnusedOption::value, "The value of the option.")
            .def_readonly("reason", &UnusedOption::reason, "Why the value of the option has not been read.");

    def("unused_options", &unused_options, args("name_options", "superseding_options"), R"(
        Returns the options of a name whose values have not been read.

        Options superseded by the same value are not reported.

        :param name_options: The options of the name, e.g. as obtained from :meth:`QualifiedName.options_part <eos.QualifiedName.options_part>`.
        :type name_options: eos.Options
        :param superseding_options: The options that supersede the options of the name.
        :type superseding_options: eos.Options
        :rtype: list of eos.UnusedOption
    )");

    // OptionSpecification
    ::impl::std_vector_to_python_converter<std::string> converter_option_specifications;
    class_<OptionSpecification>("OptionSpecification", R"(
            Represents a single option that an observable or signal PDF accepts.

            Objects of this class cannot be created directly; they are obtained by iterating
            :meth:`ObservableEntry.options <eos.ObservableEntry.options>`.
        )",
                                no_init)
            .def_readonly("key", &OptionSpecification::key, R"(
            The key under which this option is provided.

            :rtype: eos.qnpOptionKey
        )")
            .add_property("allowed_values", make_getter(&OptionSpecification::allowed_values, return_value_policy<return_by_value>()), R"(
            The values that this option is allowed to take.

            :rtype: list of str
        )")
            .add_property("default_value", &::impl::OptionSpecification_default_value, R"(
            The value that this option takes if it is not provided, or ``None`` if it has no default.

            :rtype: str or None
        )");
    // register converter for OptionSpecification::allowed_values
    to_python_converter<std::variant<qnp::OptionValue, std::vector<qnp::OptionValue>>, ::impl::VariantOptionAllowedValuesConverter, true>();

    // Units
    class_<Unit>("Unit", R"(
            Represents the unit of the observables.

            Fourteen possible entries are currently implemented in EOS:
              - Undefined
              - Unity
              - GeV
              - GeV2
              - GeV3
              - InverseGeV
              - InverseGeV2
              - InverseGeV4
              - Second
              - InverseSecond
              - InversePicoSecond
              - GeVSecond
              - Femtometer2
              - Nanobarn
        )",
                 init<std::string>())
            .def("Undefined", &Unit::Undefined, R"(
            Returns the undefined unit, which is used wherever no unit has been assigned. It is printed as ``undefined``.

            :rtype: eos.Unit
        )")
            .staticmethod("Undefined")
            .def("Unity", &Unit::None, R"(
            Returns the unit of a dimensionless quantity, which is printed as ``1``.

            :rtype: eos.Unit
        )")
            .staticmethod("Unity")
            .def("GeV", &Unit::GeV, R"(
            Returns the unit :math:`\textrm{GeV}`.

            :rtype: eos.Unit
        )")
            .staticmethod("GeV")
            .def("GeV2", &Unit::GeV2, R"(
            Returns the unit :math:`\textrm{GeV}^2`.

            :rtype: eos.Unit
        )")
            .staticmethod("GeV2")
            .def("GeV3", &Unit::GeV3, R"(
            Returns the unit :math:`\textrm{GeV}^3`.

            :rtype: eos.Unit
        )")
            .staticmethod("GeV3")
            .def("InverseGeV", &Unit::InverseGeV, R"(
            Returns the unit :math:`\textrm{GeV}^{-1}`.

            :rtype: eos.Unit
        )")
            .staticmethod("InverseGeV")
            .def("InverseGeV2", &Unit::InverseGeV2, R"(
            Returns the unit :math:`\textrm{GeV}^{-2}`.

            :rtype: eos.Unit
        )")
            .staticmethod("InverseGeV2")
            .def("InverseGeV4", &Unit::InverseGeV4, R"(
            Returns the unit :math:`\textrm{GeV}^{-4}`.

            :rtype: eos.Unit
        )")
            .staticmethod("InverseGeV4")
            .def("Second", &Unit::Second, R"(
            Returns the unit :math:`\textrm{s}`.

            :rtype: eos.Unit
        )")
            .staticmethod("Second")
            .def("InverseSecond", &Unit::InverseSecond, R"(
            Returns the unit :math:`\textrm{s}^{-1}`.

            :rtype: eos.Unit
        )")
            .staticmethod("InverseSecond")
            .def("InversePicoSecond", &Unit::InversePicoSecond, R"(
            Returns the unit :math:`\textrm{ps}^{-1}`.

            :rtype: eos.Unit
        )")
            .staticmethod("InversePicoSecond")
            .def("GeVSecond", &Unit::GeVSecond, R"(
            Returns the unit :math:`\textrm{GeV}\,\textrm{s}`.

            :rtype: eos.Unit
        )")
            .staticmethod("GeVSecond")
            .def("Femtometer2", &Unit::Femtometer2, R"(
            Returns the unit :math:`\textrm{fm}^2`.

            :rtype: eos.Unit
        )")
            .staticmethod("Femtometer2")
            .def("Nanobarn", &Unit::Nanobarn, R"(
            Returns the unit :math:`\textrm{nb}`.

            :rtype: eos.Unit
        )")
            .staticmethod("Nanobarn")
            .def("latex", &Unit::latex, return_value_policy<copy_const_reference>(), R"(
            Returns the LaTeX representation of the unit.
        )",
                 args("self"))
            .def("__str__", &Unit::string, return_value_policy<copy_const_reference>())
            .def("__eq__", &Unit::operator==);

    // WilsonCoefficients
    class_<WilsonCoefficients<eos::BToS>>("BToSWilsonCoefficients", no_init).def("c1", &WilsonCoefficients<eos::BToS>::c1).def("c2", &WilsonCoefficients<eos::BToS>::c2);

    // Model
    register_ptr_to_python<std::shared_ptr<Model>>();
    ::impl::LeptonFlavorFromPythonStringConverter converter_lepton_flavor;
    class_<Model, boost::noncopyable>("Model", R"(
            Represents a physics model, providing access to the CKM matrix elements, quark masses in
            various renormalization schemes, the strong coupling, and Wilson coefficients.

            New objects are created using the :meth:`make <eos.Model.make>` static method.
        )",
                                      no_init)
            .def("make", &::impl::Model_make, return_value_policy<return_by_value>(), R"(
            Makes a new :class:`Model` object.

            :param name: The name of the model, e.g. ``SM`` or ``WET``.
            :type name: str
            :param parameters: The set of parameters to which the model is bound.
            :type parameters: eos.Parameters
            :param options: The set of options relevant to the model.
            :type options: eos.Options

            :return: The new model object.
            :rtype: eos.Model
        )",
                 args("name", "parameters", "options"))
            .staticmethod("make")
            // CKM component
            .def("ckm_cd", &Model::ckm_cd, R"(
            Returns the CKM matrix element :math:`V_{cd}`.

            :rtype: complex
        )",
                 args("self"))
            .def("ckm_cs", &Model::ckm_cs, R"(
            Returns the CKM matrix element :math:`V_{cs}`.

            :rtype: complex
        )",
                 args("self"))
            .def("ckm_cb", &Model::ckm_cb, R"(
            Returns the CKM matrix element :math:`V_{cb}`.

            :rtype: complex
        )",
                 args("self"))
            .def("ckm_ud", &Model::ckm_ud, R"(
            Returns the CKM matrix element :math:`V_{ud}`.

            :rtype: complex
        )",
                 args("self"))
            .def("ckm_us", &Model::ckm_us, R"(
            Returns the CKM matrix element :math:`V_{us}`.

            :rtype: complex
        )",
                 args("self"))
            .def("ckm_ub", &Model::ckm_ub, R"(
            Returns the CKM matrix element :math:`V_{ub}`.

            :rtype: complex
        )",
                 args("self"))
            .def("ckm_td", &Model::ckm_td, R"(
            Returns the CKM matrix element :math:`V_{td}`.

            :rtype: complex
        )",
                 args("self"))
            .def("ckm_ts", &Model::ckm_ts, R"(
            Returns the CKM matrix element :math:`V_{ts}`.

            :rtype: complex
        )",
                 args("self"))
            .def("ckm_tb", &Model::ckm_tb, R"(
            Returns the CKM matrix element :math:`V_{tb}`.

            :rtype: complex
        )",
                 args("self"))
            // QCD component
            .def("m_t_msbar", &Model::m_t_msbar, R"(
            Returns the top-quark :math:`\overline{\text{MS}}` mass :math:`\overline{m}_t(\mu)` in GeV.

            :param mu: The renormalization scale in GeV.
            :type mu: float
            :rtype: float
        )",
                 args("self", "mu"))
            .def("m_t_pole", &Model::m_t_pole, R"(
            Returns the top-quark pole mass in GeV.

            :rtype: float
        )",
                 args("self"))
            .def("m_b_kin", &Model::m_b_kin, R"(
            Returns the bottom-quark kinetic mass :math:`m_b^{\text{kin}}(\mu_{\text{kin}})` in GeV.

            :param mu_kin: The kinetic cutoff scale in GeV.
            :type mu_kin: float
            :rtype: float
        )",
                 args("self", "mu_kin"))
            .def("m_b_kin_with_charm", &Model::m_b_kin_with_charm, R"(
            Returns the bottom-quark kinetic mass :math:`m_b^{\text{kin}}(\mu_{\text{kin}})` in GeV, including the effects
            of the charm-quark mass at :math:`\mathcal{O}(\alpha_s^3)`.

            :param mu_kin: The kinetic cutoff scale in GeV.
            :type mu_kin: float
            :rtype: float
        )",
                 args("self", "mu_kin"))
            .def("m_b_msbar", &Model::m_b_msbar, R"(
            Returns the bottom-quark :math:`\overline{\text{MS}}` mass :math:`\overline{m}_b(\mu)` in GeV.

            :param mu: The renormalization scale in GeV.
            :type mu: float
            :rtype: float
        )",
                 args("self", "mu"))
            .def("m_b_pole", &Model::m_b_pole, R"(
            Returns the bottom-quark pole mass in GeV.

            :param loop_order: The loop order of the conversion from the :math:`\overline{\text{MS}}` mass. Defaults to 3.
            :type loop_order: int
            :rtype: float
        )",
                 args("self", "loop_order"))
            .def("m_b_pole", &::impl::m_b_pole_wrapper_noargs, R"(
            Returns the bottom-quark pole mass in GeV at the default loop order.

            :rtype: float
        )",
                 args("self"))
            .def("m_c_kin", &Model::m_c_kin, R"(
            Returns the charm-quark kinetic mass :math:`m_c^{\text{kin}}(\mu_{\text{kin}})` in GeV.

            :param mu_kin: The kinetic cutoff scale in GeV.
            :type mu_kin: float
            :rtype: float
        )",
                 args("self", "mu_kin"))
            .def("m_c_msbar", &Model::m_c_msbar, R"(
            Returns the charm-quark :math:`\overline{\text{MS}}` mass :math:`\overline{m}_c(\mu)` in GeV.

            :param mu: The renormalization scale in GeV.
            :type mu: float
            :rtype: float
        )",
                 args("self", "mu"))
            .def("m_c_pole", &Model::m_c_pole, R"(
            Returns the charm-quark pole mass in GeV.

            :rtype: float
        )",
                 args("self"))
            .def("m_s_msbar", &Model::m_s_msbar, R"(
            Returns the strange-quark :math:`\overline{\text{MS}}` mass :math:`\overline{m}_s(\mu)` in GeV.

            :param mu: The renormalization scale in GeV.
            :type mu: float
            :rtype: float
        )",
                 args("self", "mu"))
            .def("m_ud_msbar", &Model::m_ud_msbar, R"(
            Returns the averaged up-/down-quark :math:`\overline{\text{MS}}` mass :math:`\overline{m}_{ud}(\mu)` in GeV.

            :param mu: The renormalization scale in GeV.
            :type mu: float
            :rtype: float
        )",
                 args("self", "mu"))
            // WilsonCoefficients
            .def("wilson_coefficients_b_to_s", &Model::wilson_coefficients_b_to_s, R"(
            Returns the Wilson coefficients of the :math:`b \to s` effective Hamiltonian.

            :param mu: The renormalization scale in GeV.
            :type mu: float
            :param lepton_flavor: The lepton flavor, one of ``e``, ``mu``, or ``tau``.
            :type lepton_flavor: str
            :param cp_conjugate: Whether to return the CP-conjugated Wilson coefficients. Defaults to False.
            :type cp_conjugate: bool
        )",
                 args("self", "mu", "lepton_flavor", "cp_conjugate"))
            // alpha_s
            .def("alpha_s", static_cast<double (ModelComponent<components::QCD>::*)(const double &) const>(&Model::alpha_s), R"(
            Returns the strong coupling :math:`\alpha_s(\mu)` at the renormalization scale ``mu``.

            :param mu: The renormalization scale in GeV.
            :type mu: float
            :rtype: float
        )",
                 args("self", "mu"))
            .def("alpha_s", static_cast<double (ModelComponent<components::QCD>::*)(const double &, const unsigned &) const>(&Model::alpha_s), R"(
            Returns the strong coupling :math:`\alpha_s^{(n_f)}(\mu)` with ``n_f`` active flavors at the renormalization scale ``mu``.

            :param mu: The renormalization scale in GeV.
            :type mu: float
            :param n_f: The number of active flavors, from 3 to 6.
            :type n_f: int
            :rtype: float
        )",
                 args("self", "mu", "n_f"));

    class_<ObservableCache::ObservableId>("ObservableId", R"(
            Represents an opaque handle to an observable within an :class:`ObservableCache <eos.ObservableCache>`.

            Users cannot directly create new objects of this class. New handles are obtained from
            :meth:`ObservableCache.add <eos.ObservableCache.add>`.
        )",
                                          no_init)
            .def("value", &ObservableCache::ObservableId::value, return_value_policy<return_by_value>(), R"(
            Returns the underlying numeric value of the handle.

            :rtype: int
        )",
                 args("self"))
            .def("__repr__", &::impl::ObservableId_repr)
            .def("__hash__", &ObservableCache::ObservableId::value, return_value_policy<return_by_value>())
            .def(self == self);

    // ObservableCache
    class_<ObservableCache>("ObservableCache", R"(
        Provides a cache for the efficient evaluation of observables.
    )",
                            init<const Parameters &>())
            .def("__iter__", range(&ObservableCache::begin, &ObservableCache::end))
            .def("__getitem__", (double(ObservableCache::*)(const ObservableCache::ObservableId &) const) & ObservableCache::operator[], R"(
            Access the cached value of an observable.

            :param handle: The handle of the observable.
            :type handle: eos.ObservableId
        )",
                 args("self", "handle"))
            .def("add", &ObservableCache::add, R"(
            Add an existing observable to the cache.

            :param observable: The observable to add to the cache.
            :type observable: eos.Observable

            :returns: An internal handle to the cached observable. The observable's value can be retrieved using ``cache[handle]``.
            :rtype: eos.ObservableId
        )",
                 args("self", "observable"))
            .def("update", &ObservableCache::update, R"(
            Update the cache for the current parameter point.
        )",
                 args("self"))
            .def("parameters", &ObservableCache::parameters, R"(
            Retrieve the set of parameters bound to this cache.

            :rtype: eos.Parameters
        )",
                 args("self"))
            .def("used_parameter_ids", range(&ObservableCache::begin_used_parameter_ids, &ObservableCache::end_used_parameter_ids), R"(
            Returns an iterator over the ids of the parameters used by any observable in this cache,
            including those evaluated in batches.
        )");

    // rnp::Name
    class_<rnp::Name>("rnpName", R"(
            Represents the name part of a :class:`ReferenceName <eos.ReferenceName>`, i.e. the part
            preceding the ':'.

            Objects of this class are returned by :meth:`ReferenceName.name_part <eos.ReferenceName.name_part>`
            and can be created from a ``str``.
        )",
                      init<std::string>())
            .def("__repr__", &rnp::Name::str, return_value_policy<copy_const_reference>())
            .def("__str__", &rnp::Name::str, return_value_policy<copy_const_reference>())
            .def("__lt__", &rnp::Name::operator<);

    // rnp::Year
    class_<rnp::Year>("rnpYear", R"(
            Represents the year part of a :class:`ReferenceName <eos.ReferenceName>`, i.e. the four
            digits following the ':'.

            Objects of this class are returned by :meth:`ReferenceName.year_part <eos.ReferenceName.year_part>`
            and can be created from a ``str``.
        )",
                      init<std::string>())
            .def("__repr__", &rnp::Year::str, return_value_policy<copy_const_reference>())
            .def("__str__", &rnp::Year::str, return_value_policy<copy_const_reference>())
            .def("__lt__", &rnp::Year::operator<);

    // rnp::Index
    class_<rnp::Index>("rnpIndex", R"(
            Represents the index part of a :class:`ReferenceName <eos.ReferenceName>`, i.e. the
            letters following the year part.

            Objects of this class are returned by :meth:`ReferenceName.index_part <eos.ReferenceName.index_part>`
            and can be created from a ``str``.
        )",
                       init<std::string>())
            .def("__repr__", &rnp::Index::str, return_value_policy<copy_const_reference>())
            .def("__str__", &rnp::Index::str, return_value_policy<copy_const_reference>())
            .def("__lt__", &rnp::Index::operator<);

    // ReferenceName
    class_<ReferenceName>("ReferenceName", R"(
            Represents the name of a reference in the EOS bibliography.

            A reference name is composed of a name part, a year part, and an index part, as in
            ``BSZ:2015A``. Objects of this class can be created from a ``str`` and are used to look
            up a :class:`Reference <eos.Reference>` in :class:`References <eos.References>`.
        )",
                          init<std::string>())
            .def("__str__", &ReferenceName::str, return_value_policy<copy_const_reference>())
            .def("__eq__", &ReferenceName::operator==)
            .def("__ne__", &ReferenceName::operator!=)
            .def("__lt__", &ReferenceName::operator<)
            .def("name_part", &ReferenceName::name_part, return_value_policy<copy_const_reference>(), R"(
            Returns the name part of the reference name, i.e., the part preceding the ':'.
        )",
                 args("self"))
            .def("year_part", &ReferenceName::year_part, return_value_policy<copy_const_reference>(), R"(
            Returns the year part of the reference name, i.e., the four digits following the ':'.
        )",
                 args("self"))
            .def("index_part", &ReferenceName::index_part, return_value_policy<copy_const_reference>(), R"(
            Returns the index part of the reference name, i.e., the letters following the year part.
        )",
                 args("self"));
    implicitly_convertible<std::string, ReferenceName>();

    // }}}

    // {{{ eos/statistics
    // LogLikelihoodBlock
    register_ptr_to_python<std::shared_ptr<LogLikelihoodBlock>>();
    class_<LogLikelihoodBlock, boost::noncopyable>("LogLikelihoodBlock", R"(
            Represents a single block (term) of a :class:`LogLikelihood <eos.LogLikelihood>`.

            A block encapsulates the likelihood contribution of one or more observables, such as a
            (multivariate) Gaussian constraint or a user-provided external likelihood. New blocks are
            created using the static factory methods, e.g. :meth:`External <eos.LogLikelihoodBlock.External>`
            and :meth:`Unbinned1D <eos.LogLikelihoodBlock.Unbinned1D>`, and added to a likelihood via
            :meth:`LogLikelihood.add <eos.LogLikelihood.add>`.
        )",
                                                   no_init)
            .def("__str__", &LogLikelihoodBlock::as_string)
            .def("evaluate", &LogLikelihoodBlock::evaluate, R"(
            Evaluate the log-likelihood block at the current parameter point.

            :rtype: float
        )",
                 args("self"))
            .def("number_of_observations", &LogLikelihoodBlock::number_of_observations, R"(
            Retrieve the number of observations in this block.

            :rtype: int
        )",
                 args("self"))
            .def("External", &ExternalLogLikelihoodBlock::make, R"(
            Create a new external log-likelihood block.

            :param cache: The observable cache used by the total log-likelihood.
            :type cache: eos.ObservableCache
            :param factory: The factory method used to initialize the external log-likelihood block.
            :type factory: collections.abc.Callable

            :returns: The new block.
            :rtype: eos.LogLikelihoodBlock
        )",
                 args("cache", "factory"))
            .staticmethod("External")
            .def("Unbinned1D", &::impl::unbinned_block<&LogLikelihoodBlock::Unbinned1D, &LogLikelihoodBlock::Unbinned1D>, R"(
            Create a new unbinned log-likelihood block for a rank-1 detector-level PDF.

            The block recomputes the resolution-smeared grid of ``pdf`` once per evaluation and evaluates
            the log-likelihood as the sum over ``observations`` of the logarithm of the smeared, normalized
            density, obtained by multilinear interpolation from the grid.

            :param cache: The observable cache used by the total log-likelihood. Must be the same cache
                that ``pdf`` is tied to.
            :type cache: eos.ObservableCache
            :param pdf: The detector-level PDF whose grid is evaluated and interpolated; its rank (the
                number of sampling axes) must be 1.
            :type pdf: eos.DetectorLevelPDF
            :param observations: The observed events, flat and row-major: one coordinate per axis of
                ``pdf``, in axis order. Each event must lie within the PDF's grid. If given as
                :class:`UnbinnedObservations <eos.UnbinnedObservations>`, the block and its clones share them, and
                use their current events at every evaluation.
            :type observations: numpy.ndarray or list of float or eos.UnbinnedObservations
            :param windows: Non-overlapping boxes within the grid, each given as one ``(min, max)`` pair per axis
                of ``pdf``, in axis order. If given, each event must lie within one of them, and the density is
                normalized over their union instead of over the range of the truth-level PDF. Optional.
            :type windows: list of list of tuple of float or None

            :returns: The new block.
            :rtype: eos.LogLikelihoodBlock
        )",
                 (arg("cache"), arg("pdf"), arg("observations"), arg("windows") = object()))
            .staticmethod("Unbinned1D")
            .def("Unbinned2D", &::impl::unbinned_block<&LogLikelihoodBlock::Unbinned2D, &LogLikelihoodBlock::Unbinned2D>, R"(
            Create a new unbinned log-likelihood block for a rank-2 detector-level PDF.

            See :py:meth:`eos.LogLikelihoodBlock.Unbinned1D`; ``pdf`` must have rank 2.

            :param cache: The observable cache used by the total log-likelihood. Must be the same cache
                that ``pdf`` is tied to.
            :type cache: eos.ObservableCache
            :param pdf: The detector-level PDF whose grid is evaluated and interpolated.
            :type pdf: eos.DetectorLevelPDF
            :param observations: The observed events, flat and row-major in axis order.
            :type observations: numpy.ndarray or list of float or eos.UnbinnedObservations
            :param windows: See :py:meth:`eos.LogLikelihoodBlock.Unbinned1D`. Optional.
            :type windows: list of list of tuple of float or None

            :returns: The new block.
            :rtype: eos.LogLikelihoodBlock
        )",
                 (arg("cache"), arg("pdf"), arg("observations"), arg("windows") = object()))
            .staticmethod("Unbinned2D")
            .def("Unbinned3D", &::impl::unbinned_block<&LogLikelihoodBlock::Unbinned3D, &LogLikelihoodBlock::Unbinned3D>, R"(
            Create a new unbinned log-likelihood block for a rank-3 detector-level PDF.

            See :py:meth:`eos.LogLikelihoodBlock.Unbinned1D`; ``pdf`` must have rank 3.

            :param cache: The observable cache used by the total log-likelihood. Must be the same cache
                that ``pdf`` is tied to.
            :type cache: eos.ObservableCache
            :param pdf: The detector-level PDF whose grid is evaluated and interpolated.
            :type pdf: eos.DetectorLevelPDF
            :param observations: The observed events, flat and row-major in axis order.
            :type observations: numpy.ndarray or list of float or eos.UnbinnedObservations
            :param windows: See :py:meth:`eos.LogLikelihoodBlock.Unbinned1D`. Optional.
            :type windows: list of list of tuple of float or None

            :returns: The new block.
            :rtype: eos.LogLikelihoodBlock
        )",
                 (arg("cache"), arg("pdf"), arg("observations"), arg("windows") = object()))
            .staticmethod("Unbinned3D")
            .def("Unbinned4D", &::impl::unbinned_block<&LogLikelihoodBlock::Unbinned4D, &LogLikelihoodBlock::Unbinned4D>, R"(
            Create a new unbinned log-likelihood block for a rank-4 detector-level PDF.

            See :py:meth:`eos.LogLikelihoodBlock.Unbinned1D`; ``pdf`` must have rank 4.

            :param cache: The observable cache used by the total log-likelihood. Must be the same cache
                that ``pdf`` is tied to.
            :type cache: eos.ObservableCache
            :param pdf: The detector-level PDF whose grid is evaluated and interpolated.
            :type pdf: eos.DetectorLevelPDF
            :param observations: The observed events, flat and row-major in axis order.
            :type observations: numpy.ndarray or list of float or eos.UnbinnedObservations
            :param windows: See :py:meth:`eos.LogLikelihoodBlock.Unbinned1D`. Optional.
            :type windows: list of list of tuple of float or None

            :returns: The new block.
            :rtype: eos.LogLikelihoodBlock
        )",
                 (arg("cache"), arg("pdf"), arg("observations"), arg("windows") = object()))
            .staticmethod("Unbinned4D");

    // UnbinnedObservations
    class_<UnbinnedObservations>("UnbinnedObservations", R"(
            Represents the observed events of an unbinned likelihood, flat and row-major with one coordinate per axis.

            Copies share the events: replacing them through :meth:`set <eos.UnbinnedObservations.set>` replaces them
            for every unbinned log-likelihood block built from these observations, including the copies that
            :meth:`LogLikelihood.add <eos.LogLikelihood.add>` holds. This allows to fit many pseudo-data sets
            without constructing the detector-level PDF anew for each of them.

            :param values: The observed events, flat and row-major; their number must be a multiple of ``rank``.
            :type values: numpy.ndarray or list of float
            :param rank: The number of coordinates per event.
            :type rank: int
        )",
                                 init<const std::vector<double> &, std::size_t>(args("self", "values", "rank")))
            .def("set", &UnbinnedObservations::set, R"(
            Replace the events, which must be a non-empty multiple of the rank, for all blocks that share these observations.

            :param values: The observed events, flat and row-major.
            :type values: numpy.ndarray or list of float
        )",
                 args("self", "values"))
            .def("rank", &UnbinnedObservations::rank, R"(
            Return the number of coordinates per event.

            :rtype: int
        )",
                 args("self"))
            .def("size", &UnbinnedObservations::size, R"(
            Return the number of events.

            :rtype: int
        )",
                 args("self"))
            .def("values", &UnbinnedObservations::values, R"(
            Return a copy of the events, flat and row-major.

            :rtype: list of float
        )",
                 args("self"));

    // LogLikelihood
    class_<LogLikelihood>("LogLikelihood", R"(
            Represents the log(likelihood) of a Bayesian analysis undertaken with the :class:`Analysis <eos.Analysis>` class.
        )",
                          init<Parameters>())
            .def("add", (void(LogLikelihood::*)(const Constraint &)) & LogLikelihood::add, R"(
            Adds a constraint from the internal database to the likelihood.

            :param constraint: The constraint to add.
            :type constraint: eos.Constraint
        )",
                 args("self", "constraint"))
            .def("add", (void(LogLikelihood::*)(const LogLikelihoodBlockPtr &)) & LogLikelihood::add, R"(
            Adds a single log-likelihood block to the likelihood.

            :param block: The log-likelihood block to add.
            :type block: eos.LogLikelihoodBlock
        )",
                 args("self", "block"))
            .def("__iter__", range(&LogLikelihood::begin, &LogLikelihood::end))
            .def("observable_cache", &LogLikelihood::observable_cache, R"(
            Returns the observable cache shared by the likelihood's blocks.

            :rtype: eos.ObservableCache
        )",
                 args("self"))
            .def("evaluate", &LogLikelihood::operator(), R"(
            Evaluates the log(likelihood) for the current parameter point.

            :rtype: float
        )",
                 args("self"));

    // Constraint
    class_<Constraint>("Constraint", R"(
            Represents a named experimental or theoretical constraint known to EOS.

            A constraint bundles one or more observables with the log-likelihood blocks that
            constrain them. New objects are created using the :meth:`make <eos.Constraint.make>`
            static method. See also `the complete list of constraints <../reference/constraints.html>`_.
        )",
                       no_init)
            .def("make", &Constraint::make, return_value_policy<return_by_value>(), R"(
            Makes a new :class:`Constraint` object from the internal database of constraints.

            :param name: The name of the constraint. See `the complete list of constraints <../reference/constraints.html>`_.
            :type name: eos.QualifiedName
            :param options: The set of options passed to the observables entering the constraint.
            :type options: eos.Options

            :return: The new constraint object.
            :rtype: eos.Constraint
        )",
                 args("name", "options"))
            .staticmethod("make")
            .def("name", &Constraint::name, return_value_policy<copy_const_reference>(), R"(
            Returns the name of the constraint.

            :rtype: eos.QualifiedName
        )",
                 args("self"))
            .def("blocks", range(&Constraint::begin_blocks, &Constraint::end_blocks), R"(
            Returns an iterator over the log-likelihood blocks that make up the constraint.
        )")
            .def("observables", range(&Constraint::begin_observables, &Constraint::end_observables), R"(
            Returns an iterator over the observables entering the constraint.
        )");

    // ConstraintEntry
    register_ptr_to_python<std::shared_ptr<const ConstraintEntry>>();
    class_<eos::ConstraintEntry, boost::noncopyable>("ConstraintEntry", R"(
            Describes a single constraint known to EOS and acts as its factory.

            A constraint entry records a constraint's name, type, the observables it constrains, and
            the references it originates from. Entries are obtained by iterating or indexing
            :class:`eos.Constraints`, and can create the corresponding :class:`eos.Constraint` (via
            :meth:`make <eos.ConstraintEntry.make>`) or an equivalent :class:`eos.LogPrior` (via
            :meth:`make_prior <eos.ConstraintEntry.make_prior>`).
        )",
                                                     no_init)
            .def("make", &ConstraintEntry::make, return_value_policy<return_by_value>(), R"(
            Makes a new :class:`Constraint` object from this entry.

            :param name: The name of the constraint.
            :type name: eos.QualifiedName
            :param options: The set of options passed to the observables entering the constraint.
            :type options: eos.Options

            :return: The new constraint object.
            :rtype: eos.Constraint
        )",
                 args("self", "name", "options"))
            .def("make_prior", &ConstraintEntry::make_prior, return_value_policy<return_by_value>(), R"(
            Makes a new :class:`LogPrior` object from this entry.

            :param parameters: The set of parameters to which the prior is bound.
            :type parameters: eos.Parameters
            :param options: The set of options passed to the observables entering the constraint.
            :type options: eos.Options

            :return: The new log(prior) object.
            :rtype: eos.LogPrior
        )",
                 args("self", "parameters", "options"))
            .def("name", &ConstraintEntry::name, return_value_policy<copy_const_reference>(), R"(
            Returns the name of the constraint.

            :rtype: eos.QualifiedName
        )",
                 args("self"))
            .def("type", &ConstraintEntry::type, return_value_policy<copy_const_reference>(), R"(
            Returns the type description of the constraint, e.g. ``Gaussian`` or ``MultivariateGaussian``.

            :rtype: str
        )",
                 args("self"))
            .def("observables", range(&ConstraintEntry::begin_observable_names, &ConstraintEntry::end_observable_names), R"(
            Returns an iterator over the names of the observables entering the constraint.
        )")
            .def("references", range(&ConstraintEntry::begin_references, &ConstraintEntry::end_references), R"(
            Returns an iterator over the names of the references from which the constraint originates.
        )")
            .def("serialize", (std::string(ConstraintEntry::*)(void) const) &ConstraintEntry::serialize, return_value_policy<return_by_value>(), R"(
            Returns the YAML representation of the constraint entry as a string.

            :rtype: str
        )",
                 args("self"))
            .def("deserialize", (ConstraintEntry * (*) (const QualifiedName &, const std::string &) ) & ConstraintEntry::FromYAML, return_value_policy<manage_new_object>(), R"(
            Creates a new :class:`ConstraintEntry` by deserializing its YAML representation.

            :param name: The name of the constraint.
            :type name: eos.QualifiedName
            :param yaml: The YAML representation of the constraint entry.
            :type yaml: str

            :return: The new constraint entry object.
            :rtype: eos.ConstraintEntry
        )",
                 args("name", "yaml"))
            .staticmethod("deserialize");

    // Constraints
    ::impl::std_pair_to_python_converter<const QualifiedName, std::shared_ptr<const ConstraintEntry>> converter_constraints_iter;
    class_<Constraints>("_Constraints", R"(
            Represents the complete list of constraints known to EOS.

            This is the native base class of :class:`eos.Constraints <eos.Constraints>`, which should be
            used instead. Each entry maps a :class:`QualifiedName <eos.QualifiedName>` to a
            :class:`ConstraintEntry <eos.ConstraintEntry>`.
        )")
            .def("__getitem__", (std::shared_ptr<const ConstraintEntry>(Constraints::*)(const QualifiedName &) const) & Constraints::operator[])
            .def("__iter__", range(&Constraints::begin, &Constraints::end))
            .def("__contains__", &Constraints::has, R"(
            Returns whether a constraint with the given name is known to EOS.

            Constraints inserted at run time only become visible to instances of this class that
            are created after the insertion.

            :param name: The name of the constraint.
            :type name: eos.QualifiedName
            :rtype: bool
        )",
                 args("self", "name"))
            .def("insert", &Constraints::insert, R"(
            Inserts a new constraint into EOS at run time by parsing its YAML representation.

            :param name: The name of the new constraint.
            :type name: eos.QualifiedName
            :param entry: The YAML representation of the constraint entry.
            :type entry: str

            :return: The newly inserted constraint entry.
            :rtype: eos.ConstraintEntry
        )",
                 args("self", "name", "entry"));

    // LogPrior
    register_ptr_to_python<std::shared_ptr<LogPrior>>();
    ::impl::iterable_to_std_vector_converter<QualifiedName>       iterable_to_std_vector_converter_QualifiedName;
    ::impl::iterable_to_std_vector_converter<double>              iterable_to_std_vector_converter_double;
    ::impl::iterable_to_std_vector_converter<Kinematics>          iterable_to_std_vector_converter_Kinematics;
    ::impl::iterable_to_std_vector_converter<std::vector<double>> iterable_to_std_vector_converter_vector_double;
    class_<LogPrior, boost::noncopyable>("LogPrior", R"(
            Represents a Bayesian prior on the log scale.

            New LogPrior objects can only be created using the capitalized static methods:
            :meth:`LogPrior.Uniform`, :meth:`LogPrior.Flat`, :meth:`LogPrior.Gaussian`,
            :meth:`LogPrior.CurtailedGauss`, :meth:`LogPrior.Poisson`, :meth:`LogPrior.Scale`,
            and :meth:`LogPrior.Transform`.
        )",
                                         no_init)
            .def("Uniform", &LogPrior::Flat, return_value_policy<return_by_value>(), R"(
            Returns a new uniform prior as a LogPrior.

            The prior's support is provided by the `range` parameter.

            :param parameters: The parameters to which this LogPrior is bound.
            :type parameters: eos.Parameters
            :param name: The name of the parameter for which the LogPrior is defined.
            :type name: str
            :param min: The minimum value that the parameter is allowed to take.
            :type min: float
            :param max: The maximum value that the parameter is allowed to take.
            :type max: float
        )",
                 args("parameters", "name", "min", "max"))
            .staticmethod("Uniform")
            .def("Flat", &LogPrior::Flat, return_value_policy<return_by_value>(), "Alias for :meth:`LogPrior.Uniform`.", args("parameters", "name", "min", "max"))
            .staticmethod("Flat")
            .def("CurtailedGauss", &LogPrior::CurtailedGauss, return_value_policy<return_by_value>(), R"(
            Returns a new (curtailed) Gaussian prior as a LogPrior.

            The prior's support is provided by the pair of ``min`` and ``max`` parameters, with the
            approximate 68% probability interval [``lower``, ``upper``] and the mode provided
            by the parameter ``central``.

            :param parameters: The parameters to which this LogPrior is bound.
            :type parameters: eos.Parameters
            :param name: The name of the parameter for which the LogPrior is defined.
            :type name: str
            :param min: The minimum value that the parameter is allowed to take.
            :type min: float
            :param max: The maximum value that the parameter is allowed to take.
            :type max: float
            :param lower: The lower boundary of the 68% probability interval.
            :type lower: float
            :param central: The mode and median of the prior.
            :type central: float
            :param upper: The upper boundary of the 68% probability interval.
            :type upper: float
        )",
                 args("parameters", "name", "min", "max", "lower", "central", "upper"))
            .staticmethod("CurtailedGauss")
            .def("Scale", &LogPrior::Scale, return_value_policy<return_by_value>(), R"(
            Returns a new Scale prior as a LogPrior.

            The prior's support is provided by the pair of ``min`` and ``max`` parameters,
            which should coincide with [``mu_0 / scale``, ``mu_0 * scale``]. The PDF is
            chosen such that a renormalization scale is varied in this range and with
            central value `mu_0` such that :math:`\ln x / \mu_0` is uniformly
            distributed in the interval :math:`[-\ln \lambda, +\ln \lambda]`.

            :param parameters: The parameters to which this LogPrior is bound.
            :type parameters: eos.Parameters
            :param name: The name of the parameter for which the LogPrior is defined.
            :type name: str
            :param min: The minimum value that the parameter is allowed to take.
            :type min: float
            :param max: The maximum value that the parameter is allowed to take.
            :type max: float
            :param mu_0: The central value of the parameter, which must be strictly positive.
            :type mu_0: float
            :param scale: The scale factor, which must be strictly positive.
            :type scale: float
        )",
                 args("parameters", "name", "min", "max", "mu_0", "scale"))
            .staticmethod("Scale")
            .def("Gaussian", &LogPrior::Gaussian, return_value_policy<return_by_value>(), R"(
            Returns a new Gaussian prior as a LogPrior.

            The priors support is infinite. The mode is provided by the parameter ``mu`` and
            the standard deviation by the parameter ``sigma``.

            :param parameters: The parameters to which this LogPrior is bound.
            :type parameters: eos.Parameters
            :param name: The name of the parameter for which the LogPrior is defined.
            :type name: str
            :param mu: The mode of the prior.
            :type mu: float
            :param sigma: The standard deviation of the prior, which must be strictly positive.
            :type sigma: float
        )",
                 args("parameters", "name", "mu", "sigma"))
            .staticmethod("Gaussian")
            .def("Poisson", &LogPrior::Poisson, return_value_policy<return_by_value>(), R"(
            Returns a new Poisson prior as a LogPrior.

            The priors support is infinite. The mode is provided by the parameter ``k``.

            :param parameters: The parameters to which this LogPrior is bound.
            :type parameters: eos.Parameters
            :param name: The name of the parameter for which the LogPrior is defined.
            :type name: str
            :param k: The mode of the prior, which must be strictly positive.
            :type k: float
        )",
                 args("parameters", "name", "k"))
            .staticmethod("Poisson")
            .def("Transform", &LogPrior::Transform, return_value_policy<return_by_value>(), R"(
            Returns a new transformed uniform prior from original uniform priors as a LogPrior.

            The prior's support is infinite.

            :param parameters: The parameters to which this LogPrior is bound.
            :type parameters: eos.Parameters
            :param name: The name of the parameters for which the LogPrior is defined.
            :type name: str
            :param shift: The shift vector to the original set of parameters
            :type shift: collections.abc.Sequence of float
            :param transform: The matrix that transforms the original set of parameters
            :type transform: numpy.ndarray
            :param min: The vector of minimum values that the parameters are allowed to take.
            :type min: collections.abc.Sequence of float
            :param max: The vector of maximum values that the parameters are allowed to take.
            :type max: collections.abc.Sequence of float
        )",
                 args("parameters", "name", "shift", "transform", "min", "max"))
            .staticmethod("Transform")
            .def("External", &ExternalLogPrior::make, return_value_policy<return_by_value>(), R"(
            Returns a new external prior as a LogPrior.

            The prior's behaviour is provided by a user-supplied Python object created by the
            ``factory`` callable. The factory is invoked with a single :class:`Parameters <eos.Parameters>`
            argument and must return an object that exposes:

             - a callable ``evaluate()`` returning the logarithm of the prior's probability density;
             - a callable ``sample()`` that sets the varied parameters from their generator values;
             - a callable ``compute_cdf()`` that sets the varied parameters' generator values from their current values;
             - an iterable ``varied_parameters`` of the names of the parameters varied by this prior; and
             - a boolean ``informative`` attribute.

            :param parameters: The parameters to which this LogPrior is bound.
            :type parameters: eos.Parameters
            :param factory: The factory callable used to initialize the external prior.
            :type factory: collections.abc.Callable
        )",
                 args("parameters", "factory"))
            .staticmethod("External")
            .def("evaluate", &LogPrior::operator(), R"(
            Returns the logarithm of the prior's probability density at the current parameter values.

            :rtype: float
        )",
                 args("self"))
            .def("sample", &LogPrior::sample, R"(
            Sets its parameters' values corresponding to the cumulative propability :math:`p` assigned to
            each parameter via its :meth:`Parameter.set_generator` method.
        )",
                 args("self"))
            .def("compute_cdf", &LogPrior::compute_cdf, R"(
            Returns the cumulative probabilities :math:`p` assigned to each parameter via its
            :meth:`Parameter.evaluate_generator` method.
        )",
                 args("self"))
            .def("varied_parameters", range(&LogPrior::begin, &LogPrior::end), R"(
            Returns an iterator over the :class:`Parameter <eos.Parameter>` objects varied by this prior.
        )");

    // LogPosterior
    class_<LogPosterior>("LogPosterior", R"(
            Represents a Bayesian posterior on the log scale.
        )",
                         init<LogLikelihood>())
            .def("add", &LogPosterior::add, R"(
            Adds a new prior object to the posterior.

            :param prior: The prior to add to the posterior.
            :type prior: eos.LogPrior
            :param nuisance: Whether the prior's parameters shall be treated as nuisance parameters.
            :type nuisance: bool

            :return: Whether the prior was added successfully.
            :rtype: bool
        )",
                 args("self", "prior", "nuisance"))
            .def("log_likelihood", &LogPosterior::log_likelihood, R"(
            Returns the likelihood object used as part of the posterior.

            :rtype: eos.LogLikelihood
        )",
                 args("self"))
            .def("log_priors", range(&LogPosterior::begin_priors, &LogPosterior::end_priors), R"(
            Returns a range of :class:`LogPrior` objects used as part of the posterior.
        )")
            .def("evaluate", &LogPosterior::evaluate, R"(
            Returns the posterior probability density.

            :rtype: float
        )",
                 args("self"));

    // test_statistics::ChiSquare
    class_<test_statistics::ChiSquare>("test_statisticsChiSquare", R"(
            Represents the :math:`\chi^2` test statistic for one log-likelihood block.

            Objects of this class cannot be created directly; they are obtained by iterating a
            :class:`GoodnessOfFit <eos.GoodnessOfFit>` object.
        )",
                                       no_init)
            .def_readonly("chi2", &test_statistics::ChiSquare::chi2, R"(
            The value of the :math:`\chi^2` test statistic.

            :rtype: float
        )")
            .def_readonly("dof", &test_statistics::ChiSquare::dof, R"(
            The number of degrees of freedom that contribute to the test statistic.

            :rtype: float
        )")
            .def_readonly("signed_chi", &test_statistics::ChiSquare::signed_chi, R"(
            The signed square root of the :math:`\chi^2` test statistic, which is only meaningful
            for a block with a single degree of freedom.

            :rtype: float
        )");

    // GoodnessOfFit
    ::impl::std_pair_to_python_converter<const QualifiedName, test_statistics::ChiSquare> converter_goodnessoffit_chi_square_iter;
    class_<GoodnessOfFit>("GoodnessOfFit", R"(
            Represents the goodness of fit characteristics of the log(posterior).
        )",
                          init<LogPosterior>())
            .def("__iter__", range(&GoodnessOfFit::begin_chi_square, &GoodnessOfFit::end_chi_square))
            .def("total_chi_square", &GoodnessOfFit::total_chi_square, R"(
            Returns the total :math:`\chi^2` value of the log(likelihood). Only (multivariate) gaussian
            likelihoods are considered for this result.

            :rtype: float
        )",
                 args("self"))
            .def("total_degrees_of_freedom", &GoodnessOfFit::total_degrees_of_freedom, R"(
            Returns the total number of degrees of freedom in the log(posterior).

            :rtype: int
        )",
                 args("self"));

    // }}}

    // {{{ eos/
    // Reference
    register_ptr_to_python<ReferencePtr>();
    class_<Reference>("Reference", R"(
            Represents a single bibliographic reference known to EOS.

            A reference records the bibliographic details (authors, title, e-print, INSPIRE
            identifier, and URL) of a publication underlying part of EOS, be it an experimental constraint or
            a theoretical work such as the implementation of an observable, a form factor
            parametrization, or a theory prediction. References are obtained by iterating or indexing
            :class:`eos.References`.
        )",
                      no_init)
            .def("name", &Reference::name, return_value_policy<copy_const_reference>(), R"(
            Returns the name (handle) of the reference.
        )",
                 args("self"))
            .def("authors", &Reference::authors, return_value_policy<copy_const_reference>(), R"(
            Returns the authors of the reference.

            :rtype: str
        )",
                 args("self"))
            .def("eprint_archive", &Reference::eprint_archive, return_value_policy<copy_const_reference>(), R"(
            Returns the e-print archive of the reference, e.g. ``arXiv``.

            :rtype: str
        )",
                 args("self"))
            .def("eprint_id", &Reference::eprint_id, return_value_policy<copy_const_reference>(), R"(
            Returns the e-print identifier of the reference, e.g. the arXiv number.

            :rtype: str
        )",
                 args("self"))
            .def("title", &Reference::title, return_value_policy<copy_const_reference>(), R"(
            Returns the title of the reference.

            :rtype: str
        )",
                 args("self"))
            .def("inspire_id", &Reference::inspire_id, return_value_policy<copy_const_reference>(), R"(
            Returns the INSPIRE identifier of the reference.
            :rtype: str
        )",
                 args("self"))
            .def("url", &Reference::url, return_value_policy<copy_const_reference>(), R"(
            Returns the URL of the reference.

            :rtype: str
        )",
                 args("self"));

    // References
    ::impl::std_pair_to_python_converter<const ReferenceName, ReferencePtr> converter_references_iter;
    class_<References>("_References", R"(
            Represents the complete list of references known to EOS.

            This is the native base class of :class:`eos.References <eos.References>`, which should be
            used instead. Each entry maps a :class:`ReferenceName <eos.ReferenceName>` to a
            :class:`Reference <eos.Reference>`.
        )")
            .def("__getitem__", &References::operator[])
            .def("__iter__", range(&References::begin, &References::end))
            .def("__contains__", &References::has, R"(
            Returns whether a reference with the given name is known to EOS.

            :param name: The name of the reference.
            :type name: eos.ReferenceName
            :rtype: bool
        )",
                 args("self", "name"));

    // ReferenceUser
    class_<ReferenceUser>("ReferenceUser", R"(
            Represents an entity that is based on a set of references.

            This is a base class; it records the literature that an entity's implementation is based
            on. :class:`Observable <eos.Observable>` derives from it.
        )",
                          no_init)
            .def("references", range(&ReferenceUser::begin_references, &ReferenceUser::end_references), R"(
            Returns an iterator over the :class:`ReferenceName <eos.ReferenceName>` objects that this
            entity is based on.

            Each name can be passed to :class:`References <eos.References>` to obtain the corresponding
            :class:`Reference <eos.Reference>`.
        )");


    // Observable
    register_ptr_to_python<std::shared_ptr<Observable>>();
    class_<Observable, bases<ParameterUser, ReferenceUser>, boost::noncopyable>("Observable", R"(
            Represents an observable or pseudo observable known to EOS.

            New observable objects are created using the :meth:`make <eos.Observable.make>` static method.
            See also `the complete list of observables <../reference/observables.html>`_.
        )",
                                                                                no_init)
            .def("make", &Observable::make, return_value_policy<return_by_value>(), R"(
            Makes a new :class:`Observable` object.

            :param name: The name of the observable. See `the complete list of observables <../reference/observables.html>`_.
            :type name: eos.QualifiedName
            :param parameters: The set of parameters to which this observable is bound.
            :type parameters: eos.Parameters
            :param kinematics: The set of kinematic variables to which this observable is bound.
            :type kinematics: eos.Kinematics
            :param options: The set of options relevant to this observable.
            :type options: eos.Options

            :return: The new observable object.
            :rtype: eos.Observable
        )",
                 args("name", "parameters", "kinematics", "options"))
            .staticmethod("make")
            .def("evaluate", &Observable::evaluate, R"(
            Evaluates the observable for the present values of its bound set of parameters and set of kinematic variables.

            :return: The value of the observable.
            :rtype: float
        )",
                 args("self"))
            .def("name", &Observable::name, return_value_policy<copy_const_reference>(), R"(
            Returns the name of the observable.

            :rtype: eos.QualifiedName
        )",
                 args("self"))
            .def("parameters", &Observable::parameters, R"(
            Returns the set of parameters bound to this observable.

            :rtype: eos.Parameters
        )",
                 args("self"))
            .def("kinematics", &Observable::kinematics, R"(
            Returns the set of kinematic variables bound to this observable.

            :rtype: eos.Kinematics
        )",
                 args("self"))
            .def("options", &Observable::options, R"(
            Returns the set of options used when creating the observable.

            :rtype: eos.Options
        )",
                 args("self"));

    // ObservableEntry
    register_ptr_to_python<std::shared_ptr<const ObservableEntry>>();
    class_<ObservableEntry, boost::noncopyable>("ObservableEntry", R"(
            Describes a single observable known to EOS.

            An observable entry records an observable's name, its LaTeX representation, its unit, and the
            kinematic variables and options it accepts. Entries are obtained by iterating or indexing
            :class:`eos.Observables`.
        )",
                                                no_init)
            .def("name", &ObservableEntry::name, return_value_policy<copy_const_reference>(), R"(
            Returns the name of the observable.

            :rtype: eos.QualifiedName
        )",
                 args("self"))
            .def("latex", &ObservableEntry::latex, return_value_policy<copy_const_reference>(), R"(
            Returns the LaTeX representation of the observable.

            :rtype: str
        )",
                 args("self"))
            .def("unit", &ObservableEntry::unit, return_internal_reference<>(), R"(
            Returns the unit of the observable.

            :rtype: eos.Unit
        )",
                 args("self"))
            .def("kinematic_variables", range(&ObservableEntry::begin_kinematic_variables, &ObservableEntry::end_kinematic_variables), R"(
            Returns an iterator over the names of the kinematic variables accepted by the observable.
        )")
            .def("options", range(&ObservableEntry::begin_options, &ObservableEntry::end_options), R"(
            Returns an iterator over the options accepted by the observable.
        )");

    def("make_wilson_polynomial_observable", &make_wilson_polynomial_observable, args("name", "reference_observable", "coefficients"),
        R"(
        Creates a new observable based on a polynomial expansion of the reference observable.

        :param name: The name of the new observable.
        :type name: eos.QualifiedName
        :param reference_observable: The reference observable that shall be expanded as a polynomial in Wilson coefficients.
        :type reference_observable: eos.Observable
        :param coefficients: The list of names of Wilson coefficients in which the reference observable shall be expanded.
        :type coefficients: iterable of eos.QualifiedName

        :return: The new observable.
        :rtype: eos.Observable
        )");
    def("make_wilson_polynomial_ratio_observable", &make_wilson_polynomial_ratio_observable, args("name", "reference_numerator", "reference_denominator", "coefficients"),
        R"(
        Creates a new observable as a ratio of two polynomial expansion of reference observables.

        :param name: The name of the new observable.
        :type name: eos.QualifiedName
        :param reference_numerator: The reference observable numerator that shall be expanded as a polynomial in Wilson coefficients.
        :type reference_numerator: eos.Observable
        :param reference_denominator: The reference observable denominator that shall be expanded as a polynomial in Wilson coefficients.
        :type reference_denominator: eos.Observable
        :param coefficients: The list of names of Wilson coefficients in which the reference observable shall be expanded.
        :type coefficients: iterable of eos.QualifiedName

        :return: The new observable.
        :rtype: eos.Observable
        )");
    ::impl::expose_std_tuple_to_python<double, std::vector<double>, std::vector<double>>();
    ::impl::std_vector_to_python_converter<double> converter_vector_double;
    def("compute_wilson_polynomial_coefficients", &::impl::compute_wilson_polynomial_coefficients, args("reference_observable", "coefficients"),
        R"(
        Export the coefficients of a polynomial expansion of the reference observable.

        :param reference_observable: The reference observable that shall be expanded as a polynomial in Wilson coefficients.
        :type reference_observable: eos.Observable
        :param coefficients: The list of names of Wilson coefficients in which the reference observable shall be expanded.
        :type coefficients: iterable of eos.QualifiedName

        :return: The coefficients of the polynomial expansion.
        :rtype: [double, iterable, iterable]
        )");


    def("register_python_observable", &register_python_observable);

    def("register_benchmarks", &register_benchmarks, R"(
            Register the benchmark problems, which are not registered by default: their parameters,
            observables, and signal PDFs. Calling it more than once has no further effect. Call it
            before creating any :class:`eos.Parameters`, which do not know of parameters declared after
            their creation.
        )");

    // ObservableGroup
    register_ptr_to_python<std::shared_ptr<ObservableGroup>>();
    class_<ObservableGroup>("ObservableGroup", R"(
            Represents one group of observables within an :class:`ObservableSection <eos.ObservableSection>`.

            Groups are the finest level at which the observables are organised. Iterating a group yields
            one ``(name, entry)`` pair per observable.
        )",
                            no_init)
            .def("__iter__", range(&ObservableGroup::begin, &ObservableGroup::end), R"(
            Returns an iterator over the observables in this group, as pairs of a
            :class:`QualifiedName <eos.QualifiedName>` and an :class:`ObservableEntry <eos.ObservableEntry>`.
        )")
            .def("name", &ObservableGroup::name, return_value_policy<copy_const_reference>(), R"(
            Returns the name of this group.

            :rtype: str
        )",
                 args("self"))
            .def("description", &ObservableGroup::description, return_value_policy<copy_const_reference>(), R"(
            Returns the description of this group.

            :rtype: str
        )",
                 args("self"));

    // ObservableSection
    register_ptr_to_python<std::shared_ptr<ObservableSection>>();
    class_<ObservableSection>("ObservableSection", R"(
            Represents one section of the observables known to EOS.

            Sections are the coarsest level at which the observables are organised; each contains one or
            more :class:`ObservableGroup <eos.ObservableGroup>` objects. Objects of this class are obtained
            by iterating :meth:`Observables.sections <eos._Observables.sections>`.
        )",
                              no_init)
            .def("__iter__", range(&ObservableSection::begin, &ObservableSection::end), R"(
            Returns an iterator over the :class:`ObservableGroup <eos.ObservableGroup>` objects in this section.
        )")
            .def("name", &ObservableSection::name, return_value_policy<copy_const_reference>(), R"(
            Returns the name of this section.

            :rtype: str
        )",
                 args("self"))
            .def("description", &ObservableSection::description, return_value_policy<copy_const_reference>(), R"(
            Returns the description of this section.

            :rtype: str
        )",
                 args("self"));

    // Observables
    ::impl::std_pair_to_python_converter<const QualifiedName, ObservableEntryPtr> converter_observables_iter;
    class_<Observables>("_Observables", R"(
            Represents the complete list of observables known to EOS.

            This is the native base class of :class:`eos.Observables <eos.Observables>`, which should be
            used instead. Each entry maps a :class:`QualifiedName <eos.QualifiedName>` to an
            :class:`ObservableEntry <eos.ObservableEntry>`.
        )")
            .def("__getitem__", &Observables::operator[])
            .def("__iter__", range(&Observables::begin, &Observables::end))
            .def("insert", &Observables::insert, R"(
            Insert a new observable to EOS by parsing the input string.

            :param name: The name of the new observable.
            :type name: eos.QualifiedName
            :param latex: The latex representation of the new observable.
            :type latex: str
            :param unit: The unit of the new observable.
            :type unit: eos.Unit
            :param options: The set of options relevant to this new observable. These options apply to **all** the observables in the expression.
            :type options: eos.Options
            :param expression: The expression to be parsed.
            :type expression: str
        )",
                 args("self", "name", "latex", "unit", "options", "expression"))
            .def("__contains__", &Observables::has, R"(
            Returns whether an observable with the given name is known to EOS.

            :param name: The name of the observable.
            :type name: eos.QualifiedName
            :rtype: bool
        )",
                 args("self", "name"))
            .def("sections", range(&Observables::begin_sections, &Observables::end_sections), R"(
            Returns an iterator over the sections into which the known observables are grouped.
        )");


    // SignalPDF
    register_ptr_to_python<std::shared_ptr<SignalPDF>>();
    class_<SignalPDF, boost::noncopyable>("_SignalPDF", R"(
            Represents a probability density function (PDF) for any of the physics signals known to EOS.

            New PDF objects are created using the :meth:`make <eos.SignalPDF.make>` static method.
            See also `the complete list of PDFs <../reference/signal-pdfs.html>`_.
    )",
                                          no_init)
            .def("make", &SignalPDF::make, return_value_policy<return_by_value>(), R"(
            Makes a new :class:`_SignalPDF` object.

            Use :meth:`SignalPDF.make <eos.SignalPDF.make>` instead, which returns the same object
            with the ``variables`` and ``bounds`` attributes set.

            :param name: The name of the probability density function (PDF).
            :type name: eos.QualifiedName
            :param parameters: The set of parameters to which this PDF is bound.
            :type parameters: eos.Parameters
            :param kinematics: The set of kinematic variables to which this PDF is bound.
            :type kinematics: eos.Kinematics
            :param options: The set of options relevant to this PDF.
            :type options: eos.Options

            :return: The new PDF object, or ``None`` if no PDF of that name is known.
            :rtype: eos._SignalPDF
        )")
            .staticmethod("make")
            .def("evaluate", &SignalPDF::evaluate, R"(
            Evaluates the logarithm of the (unnormalized) PDF for the present values of the sets of parameters and kinematic variables that it is bound to.

            :return: The value of the log of the PDF.
            :rtype: float
        )",
                 args("self"))
            .def("evaluate_linear", &SignalPDF::evaluate_linear, R"(
            Evaluates the (unnormalized) PDF on the linear scale for the present values of the sets of parameters and kinematic variables that it is bound to.

            Non-positive values are clamped to zero.

            :return: The value of the PDF on the linear scale.
            :rtype: float
        )",
                 args("self"))
            .def("normalization", &SignalPDF::normalization, R"(
            Evaluates the normalization of the PDF.

            To speed up sampling from the PDF, the :meth:`evaluate <eos.SignalPDF.evaluate>` returns values of an
            unnormalized function proportional to the actual PDF. To ensure that the integral over the PDF is
            normalized to 1, the values returned by evaluate need to be divided by the return value of this method.

            :rtype: float
        )",
                 args("self"))
            .def("name", &SignalPDF::name, return_value_policy<copy_const_reference>(), R"(
            Returns the name of the PDF.

            :rtype: eos.QualifiedName
        )",
                 args("self"))
            .def("parameters", &SignalPDF::parameters, R"(
            Returns the set of parameters bound to this PDF.

            :rtype: eos.Parameters
        )",
                 args("self"))
            .def("options", &SignalPDF::options, R"(
            Returns the set of options used when creating the PDF.

            :rtype: eos.Options
        )",
                 args("self"))
            .def("kinematics", &SignalPDF::kinematics, R"(
            Returns the set of kinematic variables bound to this PDF.

            :rtype: eos.Kinematics
        )",
                 args("self"));

    // DetectorLevelPDF::Axis
    class_<DetectorLevelPDF::Axis>(
            "_DetectorLevelPDFAxis", R"(
            Internal binding for one sampling axis of a :class:`eos.DetectorLevelPDF`'s convolution grid;
            use a plain dictionary with the :class:`eos.DetectorLevelPDF` factory methods instead.
    )",
            init<const std::string &, double, double, unsigned long, optional<const std::string &>>(args("self", "variable", "minimum", "maximum", "points", "offset_variable"), R"(
            :param variable: The kinematic variable sampled along this axis.
            :type variable: str
            :param minimum: The lower bound of the grid, inclusive.
            :type minimum: float
            :param maximum: The upper bound of the grid, inclusive.
            :type maximum: float
            :param points: The number of grid points (even, >= 2).
            :type points: int
            :param offset_variable: The kinematic variable the resolution is sampled over, along this
                axis. Defaults to ``variable`` when empty.
            :type offset_variable: str
        )"))
            .def_readwrite("variable", &DetectorLevelPDF::Axis::variable, "The kinematic variable sampled along this axis.")
            .def_readwrite("minimum", &DetectorLevelPDF::Axis::min, "The lower bound of the grid, inclusive.")
            .def_readwrite("maximum", &DetectorLevelPDF::Axis::max, "The upper bound of the grid, inclusive.")
            .def_readwrite("points", &DetectorLevelPDF::Axis::points, "The number of grid points (even, >= 2).")
            .def_readwrite("offset_variable", &DetectorLevelPDF::Axis::offset_variable, "The kinematic variable the resolution is sampled over, along this axis.");

    ::impl::iterable_to_std_vector_converter<DetectorLevelPDF::Axis> iterable_to_std_vector_converter_DetectorLevelPDFAxis;

    // DetectorLevelPDF::Pole
    class_<DetectorLevelPDF::Pole>("_DetectorLevelPDFPole", R"(
            Internal binding for one pole of the truth-level amplitude of a :class:`eos.DetectorLevelPDF`;
            use a plain dictionary with the :class:`eos.DetectorLevelPDF` factory methods instead.
    )",
                                   init<const std::string &, const QualifiedName &, const QualifiedName &>(args("self", "variable", "position_re", "position_im"), R"(
            :param variable: The sampling variable in which the pole lies.
            :type variable: str
            :param position_re: The name of the observable or parameter providing the real part of the pole position.
            :type position_re: eos.QualifiedName
            :param position_im: The name of the observable or parameter providing the imaginary part of the pole
                position, which must be negative.
            :type position_im: eos.QualifiedName
        )"))
            .def(init<const std::string &, const QualifiedName &, const QualifiedName &, const QualifiedName &, const QualifiedName &>(
                    args("self", "variable", "position_re", "position_im", "coefficient_re", "coefficient_im"), R"(
            :param variable: The sampling variable in which the pole lies.
            :type variable: str
            :param position_re: The name of the observable or parameter providing the real part of the pole position.
            :type position_re: eos.QualifiedName
            :param position_im: The name of the observable or parameter providing the imaginary part of the pole
                position, which must be negative.
            :type position_im: eos.QualifiedName
            :param coefficient_re: The name of the observable providing the real part of the subtraction coefficient,
                evaluated with the coordinates of the other sampling variables.
            :type coefficient_re: eos.QualifiedName
            :param coefficient_im: The name of the observable providing the imaginary part of the subtraction
                coefficient, evaluated with the coordinates of the other sampling variables.
            :type coefficient_im: eos.QualifiedName
        )"))
            .def_readonly("variable", &DetectorLevelPDF::Pole::variable, "The sampling variable in which the pole lies.")
            .def_readonly("position_re", &DetectorLevelPDF::Pole::position_re, "The name providing the real part of the pole position.")
            .def_readonly("position_im", &DetectorLevelPDF::Pole::position_im, "The name providing the imaginary part of the pole position.")
            .add_property("coefficient_re", &::impl::DetectorLevelPDFPole_coefficient_re,
                          "The name providing the real part of the subtraction coefficient, or ``None`` if it is extracted from the grid.")
            .add_property("coefficient_im", &::impl::DetectorLevelPDFPole_coefficient_im,
                          "The name providing the imaginary part of the subtraction coefficient, or ``None`` if it is extracted from the grid.");

    ::impl::iterable_to_std_vector_converter<DetectorLevelPDF::Pole> iterable_to_std_vector_converter_DetectorLevelPDFPole;

    // DetectorLevelPDF
    register_ptr_to_python<std::shared_ptr<DetectorLevelPDF>>();
    class_<DetectorLevelPDF, bases<SignalPDF>, boost::noncopyable>("_DetectorLevelPDF", R"(
            Internal binding for a detector-level (resolution-convolved) SignalPDF; use
            :class:`eos.DetectorLevelPDF` instead.
    )",
                                                                   no_init)
            .def("make_from_grid", &DetectorLevelPDF::make_from_grid, return_value_policy<return_by_value>(), R"(
            Internal binding; use :meth:`eos.DetectorLevelPDF.make_from_grid` instead, which accepts the
            axes as plain dictionaries and the resolution as a numpy array.

            :param cache: The observable cache the resulting PDF is tied to for its lifetime.
            :type cache: eos.ObservableCache
            :param signal_name: The qualified name of the truth-level SignalPDF.
            :type signal_name: eos.QualifiedName
            :param options: The options forwarded to the signal SignalPDF.
            :type options: eos.Options
            :param axes: One sampling axis descriptor per grid dimension.
            :type axes: list of eos._DetectorLevelPDFAxis
            :param resolution: The pre-computed resolution kernel, flat and row-major in centred order.
            :type resolution: numpy.ndarray or list of float

            :rtype: eos._DetectorLevelPDF
        )",
                 args("cache", "signal_name", "options", "axes", "resolution"))
            .staticmethod("make_from_grid")
            .def("make_from_expression", &DetectorLevelPDF::make_from_expression, return_value_policy<return_by_value>(), R"(
            Internal binding; use :meth:`eos.DetectorLevelPDF.make_from_expression` instead, which accepts the
            axes and the poles as plain dictionaries.

            :param cache: The observable cache the resulting PDF is tied to for its lifetime.
            :type cache: eos.ObservableCache
            :param signal_name: The qualified name of the truth-level SignalPDF.
            :type signal_name: eos.QualifiedName
            :param options: The options forwarded to the signal SignalPDF and to the resolution expression.
            :type options: eos.Options
            :param axes: One sampling axis descriptor per grid dimension.
            :type axes: list of eos._DetectorLevelPDFAxis
            :param resolution: The EOS expression for the resolution kernel in the per-axis offset variables.
            :type resolution: str
            :param poles: The poles of the truth-level amplitude.
            :type poles: list of eos._DetectorLevelPDFPole

            :rtype: eos._DetectorLevelPDF
        )",
                 args("cache", "signal_name", "options", "axes", "resolution", "poles"))
            .staticmethod("make_from_expression")
            .def("integral", &::impl::DetectorLevelPDF_integral, R"(
            The logarithm of the integral of the unnormalized smeared density over the union of non-overlapping
            windows, integrating exactly the multilinear interpolation of the grid.

            :param windows: The boxes within the grid, each given as one ``(min, max)`` pair per axis, in axis order.
            :type windows: list of list of tuple of float

            :rtype: float
        )",
                 args("self", "windows"));

    // SignalPDFEntry
    register_ptr_to_python<std::shared_ptr<const SignalPDFEntry>>();
    class_<SignalPDFEntry, boost::noncopyable>("SignalPDFEntry", R"(
            Describes a single signal PDF known to EOS.

            A signal-PDF entry records the PDF's name and a human-readable description. Entries are
            obtained by iterating or indexing :class:`eos.SignalPDFs`.
        )",
                                               no_init)
            .def("name", &SignalPDFEntry::name, return_value_policy<copy_const_reference>(), R"(
            Returns the name of the signal PDF.

            :rtype: eos.QualifiedName
        )",
                 args("self"))
            .def("description", &SignalPDFEntry::description, return_value_policy<copy_const_reference>(), R"(
            Returns the human-readable description of the signal PDF.

            :rtype: str
        )",
                 args("self"))
            .def("numerator_kinematic_variables", range(&SignalPDFEntry::begin_numerator_kinematic_variables, &SignalPDFEntry::end_numerator_kinematic_variables), R"(
            Returns an iterator over the names of the kinematic variables in the PDF's numerator.
        )")
            .def("denominator_kinematic_variables", range(&SignalPDFEntry::begin_denominator_kinematic_variables, &SignalPDFEntry::end_denominator_kinematic_variables), R"(
            Returns an iterator over the names of the kinematic variables in the PDF's denominator.
        )");

    // SignalPDFGroup
    register_ptr_to_python<std::shared_ptr<SignalPDFGroup>>();
    class_<SignalPDFGroup>("SignalPDFGroup", R"(
            Represents one group of signal PDFs within a :class:`SignalPDFSection <eos.SignalPDFSection>`.

            Groups are the finest level at which the signal PDFs are organised. Iterating a group yields
            one ``(name, entry)`` pair per signal PDF.
        )",
                           no_init)
            .def("__iter__", range(&SignalPDFGroup::begin, &SignalPDFGroup::end), R"(
            Returns an iterator over the signal PDFs in this group, as pairs of a
            :class:`QualifiedName <eos.QualifiedName>` and a :class:`SignalPDFEntry <eos.SignalPDFEntry>`.
        )")
            .def("name", &SignalPDFGroup::name, return_value_policy<copy_const_reference>(), R"(
            Returns the name of this group.

            :rtype: str
        )",
                 args("self"))
            .def("description", &SignalPDFGroup::description, return_value_policy<copy_const_reference>(), R"(
            Returns the description of this group.

            :rtype: str
        )",
                 args("self"));

    // SignalPDFSection
    register_ptr_to_python<std::shared_ptr<SignalPDFSection>>();
    class_<SignalPDFSection>("SignalPDFSection", R"(
            Represents one section of the signal PDFs known to EOS.

            Sections are the coarsest level at which the signal PDFs are organised; each contains one or
            more :class:`SignalPDFGroup <eos.SignalPDFGroup>` objects. Objects of this class are obtained
            by iterating :meth:`SignalPDFs.sections <eos._SignalPDFs.sections>`.
        )",
                             no_init)
            .def("__iter__", range(&SignalPDFSection::begin, &SignalPDFSection::end), R"(
            Returns an iterator over the :class:`SignalPDFGroup <eos.SignalPDFGroup>` objects in this section.
        )")
            .def("name", &SignalPDFSection::name, return_value_policy<copy_const_reference>(), R"(
            Returns the name of this section.

            :rtype: str
        )",
                 args("self"))
            .def("description", &SignalPDFSection::description, return_value_policy<copy_const_reference>(), R"(
            Returns the description of this section.

            :rtype: str
        )",
                 args("self"));

    // SignalPDFs
    ::impl::std_pair_to_python_converter<const QualifiedName, SignalPDFEntryPtr> converter_signalpdfs_iter;
    ::impl::iterable_to_std_vector_converter<std::string>                        iterable_to_std_vector_converter_string;
    class_<SignalPDFs>("_SignalPDFs", R"(
            Represents the complete list of signal PDFs known to EOS.

            This is the native base class of :class:`eos.SignalPDFs <eos.SignalPDFs>`, which should be
            used instead. Each entry maps a :class:`QualifiedName <eos.QualifiedName>` to a
            :class:`SignalPDFEntry <eos.SignalPDFEntry>`.
        )")
            .def("__getitem__", &SignalPDFs::operator[])
            .def("__iter__", range(&SignalPDFs::begin, &SignalPDFs::end))
            .def("__contains__", &SignalPDFs::has, R"(
            Returns whether a signal PDF with the given name is known to EOS.

            :param name: The name of the signal PDF.
            :type name: eos.QualifiedName
            :rtype: bool
        )",
                 args("self", "name"))
            .def("insert", &SignalPDFs::insert, R"(
            Insert a new signal PDF to EOS, built at run time from two existing observables.

            :param name: The name of the new signal PDF.
            :type name: eos.QualifiedName
            :param description: A human-readable description of the new signal PDF.
            :type description: str
            :param options: The set of options relevant to this new signal PDF. These options apply to **both** backing observables.
            :type options: eos.Options
            :param numerator: The name of the observable that provides the unnormalized PDF.
            :type numerator: eos.QualifiedName
            :param numerator_kinematic_variables: The kinematic variables of the unnormalized PDF; these are the PDF's sampling variables.
            :type numerator_kinematic_variables: list of str
            :param normalization: The name of the observable that provides the normalization.
            :type normalization: eos.QualifiedName
            :param normalization_kinematic_variables: The kinematic variables of the normalization; for each sampling variable ``v`` this should contain the bounds ``v_min`` and ``v_max``.
            :type normalization_kinematic_variables: list of str
        )",
                 args("self", "name", "description", "options", "numerator", "numerator_kinematic_variables", "normalization", "normalization_kinematic_variables"))
            .def("sections", range(&SignalPDFs::begin_sections, &SignalPDFs::end_sections), R"(
            Returns an iterator over the sections into which the known signal PDFs are grouped.
        )");

    // Analytic Charm Loops
    def("delta_c7", &agv_2019a::delta_c7);
    def("delta_c7_Qc", &agv_2019a::delta_c7_Qc);
    def("delta_c9", &agv_2019a::delta_c9);
    def("delta_c9_Qc", &agv_2019a::delta_c9_Qc);

    // }}}

    // EOS version
    scope().attr("__version__")      = PACKAGE_VERSION;
    scope().attr("__pkg_data_dir__") = eos::data_dir;

    // Release the Python references held by external observables while the interpreter is still alive.
    def("_release_python_observables", &release_python_observables);
    import("atexit").attr("register")(object(scope().attr("_release_python_observables")));

    // The same for the references held by the log callbacks.
    def("_release_python_log_callbacks", &::impl::release_python_log_callbacks);
    import("atexit").attr("register")(object(scope().attr("_release_python_log_callbacks")));

    // Let the pool's threads attach themselves to the interpreter while the dispatching thread waits.
    ThreadPool::instance()->set_wait_guard_factory([]() { return std::make_unique<::impl::ScopedGILRelease>(); });
} // BOOST_PYTHON_MODULE(_eos)
