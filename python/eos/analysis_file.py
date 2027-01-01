#!/usr/bin/python
# vim: set sw=4 sts=4 et tw=120 :

# Copyright (c) 2020-2027 Danny van Dyk
# Copyright (c) 2023 Lorenz Gärtner
# Copyright (c) 2026 Mark E Smith
# Copyright (c) 2023, 2026 Lorenz Gärtner
#
# This file is part of the EOS project. EOS is free software;
# you can redistribute it and/or modify it under the terms of the GNU General
# Public License version 2, as published by the Free Software Foundation.
#
# EOS is distributed in the hope that it will be useful, but WITHOUT ANY
# WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
# FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more
# details.
#
# You should have received a copy of the GNU General Public License along with
# this program; if not, write to the Free Software Foundation, Inc., 59 Temple
# Place, Suite 330, Boston, MA  02111-1307  USA

import eos
import numpy as _np
import os
import sys
import yaml
from dataclasses import asdict
from eos.analysis_file_description import AnalysisFileDescription, PriorDescription, \
                                       MaskExpressionComponent, MaskNamedComponent
from eos.analysis_file_context import AnalysisFileContext
from eos.data.unbinned_likelihood import UnbinnedSampledResolutionDescription
from eos.deserializable import InvalidComponent
from eos.diagnostic import Diagnostic, Severity, attach_line_numbers
from eos.validation_context import ValidationContext

# The highest analysis file format version understood by this version of EOS. Increment this
# whenever a change to the schema alters how existing files are interpreted. Files that omit the
# top-level 'format_version' key predate format versioning and are treated as version 1.
#
# Version log:
#   2: adds the top-level 'constraints' section (forward-declared, possibly not-yet-produced
#      constraints; see ConstraintDeclarationDescription).
SUPPORTED_FORMAT_VERSION = 2


def _unused_option_severity(option):
    # only an overridden option changes the result; an option that is not read may be a misspelled key
    return Severity.ERROR if option.reason == eos.UnusedOptionReason.overridden else Severity.WARNING


def _unused_option_message(name, option, superseding_options):
    key, value = str(option.key), str(option.value)
    if option.reason == eos.UnusedOptionReason.overridden:
        # iterating leaves the usage of eos.Options alone, unlike a lookup
        items = superseding_options.items() if isinstance(superseding_options, dict) else superseding_options
        superseding_value = { str(k): str(v) for k, v in items }[key]
        return f'Option \'{key}={value}\' of \'{name}\' is overridden by \'{key}={superseding_value}\''
    if option.reason == eos.UnusedOptionReason.ignored:
        return f'Option \'{key}={value}\' of \'{name}\' is recognized, but its value is ignored'
    return f'Option \'{key}={value}\' of \'{name}\' is not used'


class AnalysisFile:
    """Represents a collection of statistical analyses and their building blocks.

    :param analysis_file: The path to the file to be parsed.
    :type analysis_file: str
    """

    def __init__(self, analysis_file):
        """Constructor."""

        self.analysis_file = analysis_file

        if not os.path.exists(analysis_file):
            raise RuntimeError(f'Cannot load analysis file: \'{analysis_file}\' does not exist')

        if not os.path.isfile(analysis_file):
            raise RuntimeError(f'Cannot load analysis file: \'{analysis_file}\' is not a file')

        with open(analysis_file) as input_file:
            self.input_data = yaml.safe_load(input_file)

        # A well-formed analysis file is a top-level YAML mapping. safe_load returns None for an empty
        # file and other types (e.g. a bare scalar or list) for malformed input; reject these with a
        # clear message rather than letting the .get()/** below raise an opaque AttributeError.
        if not isinstance(self.input_data, dict):
            raise RuntimeError(f'Cannot load analysis file: \'{analysis_file}\' is not a YAML mapping')

        # The top-level 'format_version' records the schema version of the analysis file. Files that
        # omit it predate format versioning and are treated as version 1. Reject files that declare a
        # newer version than this EOS understands, rather than silently misinterpreting them.
        self.format_version = self.input_data.get('format_version', 1)
        # bool is a subclass of int; reject it (e.g. 'format_version: true') so that it is not
        # silently treated as version 1, and reject non-integers before the numeric comparison below.
        if not isinstance(self.format_version, int) or isinstance(self.format_version, bool):
            raise RuntimeError(f'Cannot load analysis file: \'format_version\' must be an integer, '
                               f'but is {self.format_version!r}')
        if self.format_version > SUPPORTED_FORMAT_VERSION:
            raise RuntimeError(f'Cannot load analysis file: it declares format version '
                               f'{self.format_version}, but this version of EOS supports at most '
                               f'{SUPPORTED_FORMAT_VERSION}; please update EOS')

        # Deserialize the file's structure. AnalysisFileDescription performs the pure YAML->object
        # mapping and rejects unknown top-level keys. Structural validation is performed by the
        # description before EOS-runtime side effects are applied.
        # from_dict returns an InvalidComponent when the top-level mapping has unknown or missing
        # keys; it exposes the same validate_structure(), so no special case is needed here.
        self._description = AnalysisFileDescription.from_dict(**self.input_data)
        structural_diagnostics = list(self._description.validate_structure())
        if any(diagnostic.severity is Severity.ERROR for diagnostic in structural_diagnostics):
            structural_diagnostics = attach_line_numbers(structural_diagnostics, analysis_file)
            rendered_diagnostics = '\n'.join(str(diagnostic) for diagnostic in structural_diagnostics)
            raise RuntimeError(f'Cannot load analysis file:\n{rendered_diagnostics}')

        self._metadata = self._description.metadata

        self._priors = { p.name: p for p in self._description.priors }

        self._likelihoods = { ll.name: ll for ll in self._description.likelihoods }

        self._posteriors = { p.name: p for p in self._description.posteriors }

        # Optional: figures
        self._figures = { f.name: f for f in self._description.figures }

        # Optional: observables for posterior prediction
        self._predictions = { p.name: p for p in self._description.predictions }

        # Optional: insert custom observables using the expression parser
        self._obs = self._description.observables
        if self._obs:
            eos.inprogress('Inserting custom observables ...')
            for o in self._obs:
                eos.Observables().insert(o.name, o.latex, eos.Unit(o.unit), eos.Options(**o.options), o.expression)
                eos.info(f'Inserted observable: { o.name }')
            eos.completed(f'... finished inserting {len(self._obs)} custom observables')

        # Optional: declare custom parameters
        self._params = self._description.parameters
        if self._params:
            eos.inprogress('Declaring custom parameters ...')
            for p in self._params:
                try:
                    qn = eos.QualifiedName(p.name)
                    id = eos.Parameters.declare(qn, p.latex, eos.Unit(p.unit), p.central, p.min, p.max)
                    eos.info(f'Declared parameter: {qn}')
                    if p.alias_of:
                        for aliased_qn in p.alias_of:
                            eos.Parameters.redirect(eos.QualifiedName(aliased_qn), id)
                            eos.info(f'Created parameter alias: {aliased_qn} -> {qn}')
                except RuntimeError as e:
                    raise ValueError(f'Unexpected value encountered in description of parameter \'{p.name}\': {e}')
            eos.completed(f'... finished declaring {len(self._params)} custom parameters')

        # Optional: insert custom signal PDFs, which may use the custom observables
        self._signal_pdfs = self._description.signal_pdfs
        if self._signal_pdfs:
            eos.inprogress('Inserting custom signal PDFs ...')
            for p in self._signal_pdfs:
                eos.SignalPDFs().insert(eos.QualifiedName(p.name), p.description, eos.Options(**p.options), eos.QualifiedName(p.numerator), p.variables,
                                        eos.QualifiedName(p.normalization), p.bounds())
                eos.info(f'Inserted signal PDF: {p.name}')
            eos.completed(f'... finished inserting {len(self._signal_pdfs)} custom signal PDFs')

        self._steps = { s.id: s for s in self._description.steps }

        self._masks = { m.name: m for m in self._description.masks }
        if self._masks:
            # Insert custom observables using the expression parser
            eos.inprogress('Inserting custom observables for sample masks ...')
            for mc in self._masks.values():
                for d in mc.description:
                    if isinstance(d, MaskExpressionComponent):
                        eos.Observables().insert(d.name, "", eos.Unit("1"), eos.Options(), d.expression)
                        eos.info(f'Inserted observable: {d.name}')


    def _load_declared_constraints(self, base_directory):
        """Registers every declared 'constraints:' entry (type: external) whose file already exists.

        Entries whose file does not exist yet are silently skipped here -- the pipeline may
        simply not have reached the producing task. A genuine attempt to use such a constraint
        (e.g. building a posterior whose prior references it) then fails with a clear
        UnknownConstraintError from eos.Constraints() itself, rather than from here.
        """
        context = AnalysisFileContext(base_directory=base_directory)
        for decl in self._description.constraints:
            if isinstance(decl, InvalidComponent) or decl.type != 'external':
                continue
            path = context.data_path(decl.filename)
            if not os.path.exists(path):
                continue
            with open(path) as f:
                body_by_name = yaml.safe_load(f)
            name = str(decl.name)
            if name not in body_by_name:
                raise ValueError(
                    f"Constraint '{decl.name}' declared with filename '{decl.filename}' "
                    f"was not found in that file"
                )
            eos.Constraints().insert(eos.QualifiedName(name), yaml.safe_dump(body_by_name[name]))


    def analysis(self, _posterior, base_directory='./'):
        """Create an eos.Analysis object for the named posterior.

        :param base_directory: The base directory against which relative data paths are resolved,
            i.e., declared constraints' filenames (see the 'constraints' top-level section) and
            unbinned likelihoods' data directories. Defaults to the current working directory.
        :type base_directory: str
        """
        analysis, _ = self._analysis(_posterior, base_directory)
        return analysis


    def _analysis(self, _posterior, base_directory):
        """Creates the analysis as analysis(), together with the qualified name and the options of each signal PDF."""
        self._load_declared_constraints(base_directory)
        context = AnalysisFileContext(base_directory=base_directory)

        if _posterior not in self._posteriors:
            raise RuntimeError(f'Cannot create analysis for unknown posterior: \'{_posterior}\'')

        posterior = self._posteriors[_posterior]
        # shared by all consumers, so that their reads of the global options are recorded in one place
        global_options = eos.Options(**posterior.global_options)

        prior = []
        for p in posterior.prior:
            prior.extend(self._priors[p].descriptions)

        parameters = eos.Parameters()

        # applied here already, so that the unbinned likelihoods below are constructed at the fixed values
        for name, value in posterior.fixed_parameters.items():
            parameters.set(name, value)

        likelihood = []
        manual_constraints = []
        external_likelihood = []
        signal_pdfs = []
        pyhf_priors = []
        for lh in posterior.likelihood:
            likelihood.extend(self._likelihoods[lh].constraints)
            manual_constraints.extend(self._likelihoods[lh].manual_constraints)

            # create a pyhf likelihood
            if self._likelihoods[lh].pyhf:
                workspace = self._likelihoods[lh].pyhf.file # TODO: Convert this path relative to analysis_file?
                parameter_map = self._likelihoods[lh].pyhf.parameter_map
                cache = eos.ObservableCache(parameters)

                # constructing the likelihood also declares the parameters of its workspace
                pyhf_priors.extend(eos.PyhfLogLikelihood.factory(cache, workspace, parameter_map).priors())

                # bind the loop variables now, since the factory is called again after this loop
                external_likelihood.append(eos.LogLikelihoodBlock.External(
                    cache,
                    lambda cache, workspace=workspace, parameter_map=parameter_map: eos.PyhfLogLikelihood.factory(cache, workspace, parameter_map)
                ))

            # create an unbinned likelihood
            if self._likelihoods[lh].type == 'unbinned':
                block, qualified_name, options = self._unbinned_likelihood_block(self._likelihoods[lh], posterior, global_options, parameters, context)
                external_likelihood.append(block)
                signal_pdfs.append((self._likelihoods[lh].pdf, qualified_name, options))

        # only add missing pyhf priors, once the parameters of all workspaces are declared
        if pyhf_priors:
            covered = set()
            for p in prior:
                if p.type == 'constraint':
                    constraint_name = eos.QualifiedName(p.constraint)
                    log_prior = eos.Constraints()[constraint_name].make_prior(parameters, constraint_name.options_part())
                    covered.update(vp.name() for vp in log_prior.varied_parameters())
                else:
                    names = p.parameters if p.type == 'transform' else [p.parameter]
                    # compare canonical names, since either side may use an alias
                    covered.update(parameters[name].name() for name in names)
            for pyhf_prior in pyhf_priors:
                name = parameters[pyhf_prior['parameter']].name()
                if name not in covered:
                    eos.info(f'pyhf workspace parameter {pyhf_prior["parameter"]} added to prior; manually specify this prior to overwrite settings')
                    prior.append(PriorDescription.from_dict(**pyhf_prior))
                    covered.add(name)

        fixed_parameters = posterior.fixed_parameters

        #  Convert back to dictionaries (for now) as that is what Analysis expects
        prior = [ asdict(pc) for pc in prior]
        likelihood = [ d["constraint"] for d in (asdict(lc) for lc in likelihood) ]
        manual_constraints = { d["name"]: d["info"] for d in (asdict(mc) for mc in manual_constraints) }

        analysis = eos.Analysis(prior, likelihood,
                                external_likelihood=external_likelihood,
                                global_options=global_options,
                                manual_constraints=manual_constraints,
                                fixed_parameters=fixed_parameters,
                                parameters=parameters)
        return analysis, signal_pdfs


    def _unbinned_likelihood_block(self, component, posterior, global_options, parameters, context):
        """Build the eos.LogLikelihoodBlock.Unbinned<N>D block described by an unbinned likelihood component,
        and return it together with the qualified name of its signal PDF and the options that supersede those of the name.

        The posterior's global options are given as an eos.Options object, which records their usage.
        The component's data directory is resolved against the base directory of the given eos.AnalysisFileContext.
        """
        data = eos.data.UnbinnedLikelihood(context.data_path(component.data))

        crop = { axis.variable: (axis.min, axis.max) for axis in component.axes }
        cropped_axes = data.cropped_axes(crop)

        # as for constraints: the posterior's global options supersede the component's own options
        for key, value in component.options.items():
            if key in posterior.global_options and posterior.global_options[key] != value:
                eos.error(f'Global option {key}={posterior.global_options[key]} overrides option {key}={value} for likelihood component {component.name} when using posterior {posterior.name}.')
        options = eos.Options(**component.options) + global_options
        qualified_name = eos.QualifiedName(component.pdf)

        # A throwaway cache: LogLikelihood.add() clones an external block into its own cache, so this
        # one only has to satisfy the identity check at construction time (see eos.DetectorLevelPDF).
        cache = eos.ObservableCache(parameters)
        if isinstance(data.resolution, UnbinnedSampledResolutionDescription):
            if component.poles:
                raise ValueError(f"Likelihood component '{component.name}' declares poles, which require a resolution given as an expression (kind: expression)")
            kernel = data.resolution_kernel(cropped_axes, tolerance=component.tolerance)
            pdf = eos.DetectorLevelPDF.make_from_grid(cache, qualified_name, options, cropped_axes, kernel)
        else:
            # resampled on every update, so that the resolution may depend on the parameters
            poles = [pole.to_dict() for pole in component.poles]
            pdf = eos.DetectorLevelPDF.make_from_expression(cache, qualified_name, options, cropped_axes, data.resolution.expression, poles=poles)

        rank = len(cropped_axes)
        try:
            factory = getattr(eos.LogLikelihoodBlock, f'Unbinned{rank}D')
        except AttributeError:
            raise ValueError(f"Likelihood component '{component.name}' has rank {rank}, which is not supported (must be 1 to 4)")

        # without windows, the crop acts as the fit window: events outside it do not enter the likelihood
        events = _np.asarray(data.observations, dtype=float)
        windows = self._unbinned_windows(component, cropped_axes)
        region = 'windows' if component.windows else 'cropped axes'
        inside = _np.zeros(len(events), dtype=bool)
        for window in windows:
            minima, maxima = _np.array(window, dtype=float).T
            inside |= _np.all((minima <= events) & (events <= maxima), axis=1)
        observations = events[inside]

        dropped = len(events) - len(observations)
        if dropped > 0:
            eos.warn(f"Likelihood component '{component.name}': {dropped} of {len(events)} events lie outside the {region} and are dropped")
        if len(observations) == 0:
            raise ValueError(f"Likelihood component '{component.name}' contains no events within the {region}")
        eos.info(f"Likelihood component '{component.name}' contains {len(observations)} events")

        block = factory(cache, pdf, observations.reshape(-1), windows=windows if component.windows else None)
        return block, qualified_name, options


    @staticmethod
    def _unbinned_windows(component, cropped_axes):
        """Return the windows of an unbinned likelihood component as lists of (min, max) pairs in axis order, or the cropped axes if it has none."""
        full = [(axis['min'], axis['max']) for axis in cropped_axes]
        if not component.windows:
            return [full]

        variables = [axis['variable'] for axis in cropped_axes]
        result = []
        for index, window in enumerate(component.windows):
            box = list(full)
            for interval in window:
                if interval.variable not in variables:
                    raise ValueError(f"Likelihood component '{component.name}': window {index} constrains '{interval.variable}', which matches no axis; the axes are {', '.join(variables)}")
                i = variables.index(interval.variable)
                lo, hi = full[i]
                # a bound on the crop's outermost node may differ from it by round-off; clip it onto the node
                tolerance = 1.0e-9 * (hi - lo)
                if not (lo - tolerance <= interval.min and interval.max <= hi + tolerance):
                    raise ValueError(f"Likelihood component '{component.name}': window {index} exceeds the cropped axis '{interval.variable}' [{lo}, {hi}]")
                box[i] = (max(lo, interval.min), min(hi, interval.max))
            result.append(box)

        return result


    def observables(self, _posterior, _prediction, parameters):
        """Creates a list of eos.Observable objects for the named set of posterior and predictions."""
        observables, _, _ = self._observables(_posterior, _prediction, parameters)
        return observables


    def _observables(self, _posterior, _prediction, parameters, posterior_options=None):
        """Creates the observables as observables(), together with the qualified name, the merged options, and the
        own options of each prediction entry, and the global options of the prediction.

        The posterior's global options may be given as an eos.Options object, which then records their usage.
        """
        if _posterior not in self._posteriors:
            raise RuntimeError(f'Cannot create observables for unknown posterior: \'{_posterior}\'')
        if _prediction not in self.predictions:
            raise RuntimeError(f'Cannot create observables for unknown set of predictions: \'{_prediction}\'')

        posterior = self._posteriors[_posterior]
        prediction = self.predictions[_prediction]

        global_options = posterior.global_options | prediction.global_options
        fixed_parameters = posterior.fixed_parameters | prediction.fixed_parameters

        if posterior_options is None:
            posterior_options = eos.Options(**posterior.global_options)
        prediction_options = eos.Options(**prediction.global_options)

        for (p, v) in fixed_parameters.items():
            parameters.set(p, v)

        for o in prediction.observables:
            options_part = eos.QualifiedName(o.name).options_part()
            for key, value in options_part:
                # options_part() yields qnpOptionKey/qnpOptionValue objects; convert to str so that
                # they compare against the str-keyed global and local option dictionaries
                key, value = str(key), str(value)
                if key in global_options and global_options[key] != value:
                    eos.error(f'Global option {key}={global_options[key]} overrides option part specification {key}={value} for observable {o.name} in prediction {_prediction} when using posterior {_posterior}.')
                if key in o.options and o.options[key] != value:
                    eos.error(f'Local option {key}={o.options[key]} overrides option part specification {key}={value} for observable {o.name} in prediction {_prediction}.')
            for key, global_value in global_options.items():
                if key in o.options and o.options[key] != global_value:
                    eos.warn(f'Local option {key}={o.options[key]} overrides global option {key}={global_value} for observable {o.name} in prediction {_prediction} when using posterior {_posterior}.')


        observables = []
        names_and_options = []
        # keep the order in which unknown observables appear in the analysis file (without
        # duplicates), so the error message points the user at the offending entries in order
        unknown_observables = []
        for o in prediction.observables:
            # Update global options with any options specified for this particular observable in the AnalysisFile
            entry_options = eos.Options(**o.options)
            local_options = posterior_options + prediction_options + entry_options
            qualified_name = eos.QualifiedName(o.name)
            names_and_options.append((o.name, qualified_name, local_options, entry_options))

            if type(o.kinematics) == dict:
                kinematics = [o.kinematics]
            else:
                kinematics = [*o.kinematics]

            for k in kinematics:
                # eos.Observable.make raises for an unknown observable; collect every offending name
                # so that all of them can be reported together rather than only the first
                try:
                    observables.append(eos.Observable.make(
                        qualified_name,
                        parameters,
                        eos.Kinematics(k),
                        local_options
                    ))
                except RuntimeError:
                    if o.name not in unknown_observables:
                        unknown_observables.append(o.name)

        if unknown_observables:
            names = ', '.join(str(name) for name in unknown_observables)
            raise RuntimeError(f'Prediction \'{_prediction}\' contains unknown observable names: {names}')

        return observables, names_and_options, prediction_options


    def observable(self, _posterior, observable_name, analysis_parameters):
        """Creates an eos.Observable for the named posterior with the given parameter set."""
        if _posterior not in self._posteriors:
            raise RuntimeError(f'Cannot create observables for unknown posterior: \'{_posterior}\'')

        posterior = self._posteriors[_posterior]

        global_options = posterior.global_options
        fixed_parameters = posterior.fixed_parameters

        for (p, v) in fixed_parameters.items():
            analysis_parameters.set(p, v)

        options_part = eos.QualifiedName(observable_name).options_part()
        for key, value in options_part:
            # options_part() yields qnpOptionKey/qnpOptionValue objects; convert to str so that
            # they compare against the str-keyed global option dictionary
            key, value = str(key), str(value)
            if key in global_options and global_options[key] != value:
                eos.error(f'Global option {key}={global_options[key]} overrides option part specification {key}={value} for observable {observable_name} when using posterior {_posterior}.')

        # eos.Observable.make raises for an unknown observable; re-raise with a clearer message
        try:
            observable = eos.Observable.make(
                observable_name,
                analysis_parameters,
                eos.Kinematics(),
                eos.Options(**global_options)
            )
        except RuntimeError as e:
            raise RuntimeError(f'Unknown observable name: {observable_name}') from e
        return observable


    def validate(self, deep:bool=True, base_directory:str='./'):
        """Validates the analysis file semantically and, by default, deeply.

        The deep phase instantiates every posterior and every prediction set, which catches errors
        that the semantic phase cannot see: invalid options, malformed manual-constraint bodies,
        inconsistent prior ranges, and unreadable pyhf workspaces. It is enabled by default.

        :param deep: If True, additionally instantiate all posteriors and prediction sets. Defaults to True.
        :type deep: bool
        :param base_directory: The base directory against which declared constraints' relative
            filenames are resolved during the deep phase. Defaults to the current working directory.
        :type base_directory: str
        :returns: The diagnostics found, most-structural first.
        :rtype: list[eos.diagnostic.Diagnostic]
        """
        context = ValidationContext(self._description, base_directory=base_directory)
        diagnostics = list(self._description.validate_semantics(context))

        # Check all the posteriors can be initialised, and used for the predictions specified in the analysis file
        # This will (hopefully) act as a catch all for any errors not spotted above
        if deep:
            file_context = AnalysisFileContext(base_directory=base_directory)
            # mirrors the existing tracked_sections idiom (analysis_file_description.py's
            # validate_semantics): _constraint_segments holds each entry's own 'name' where it's a
            # clean diagnostic-path segment, falling back to its positional index otherwise.
            constraint_segments = getattr(
                self._description, '_constraint_segments', list(range(len(self._description.constraints)))
            )
            for decl, segment in zip(self._description.constraints, constraint_segments):
                if isinstance(decl, InvalidComponent) or decl.type != 'external':
                    continue
                if not os.path.exists(file_context.data_path(decl.filename)):
                    diagnostics.append(Diagnostic(
                        ('constraints', segment), Severity.WARNING,
                        f"Constraint '{decl.name}' has not been produced yet "
                        f"(file '{decl.filename}' does not exist)"
                    ))

            for posterior in self._posteriors:
                try:
                    analysis, signal_pdfs = self._analysis(posterior, base_directory)
                    eos.info(f'Successfully created analysis for posterior \'{posterior}\'')
                    used_parameters = set(analysis.used_parameter_names)
                    global_options = dict(self._posteriors[posterior].global_options)

                    for name, unused in analysis.unused_name_options().items():
                        diagnostics.extend(
                            Diagnostic(('posteriors', posterior), _unused_option_severity(option), _unused_option_message(name, option, global_options))
                            for option in unused
                        )

                    for name, qualified_name, options in signal_pdfs:
                        for option in eos.unused_options(qualified_name.options_part(), options):
                            diagnostic = Diagnostic(('posteriors', posterior), _unused_option_severity(option), _unused_option_message(name, option, options))
                            if diagnostic not in diagnostics:
                                diagnostics.append(diagnostic)

                    for prediction in self._predictions:
                        try:
                            observables, names_and_options, prediction_options = self._observables(posterior, prediction, eos.Parameters(), analysis.global_options)
                            eos.info(f'Successfully created prediction \'{prediction}\' set for posterior \'{posterior}\'')
                            # predictions are created once per posterior; report each finding once
                            found = []
                            for name, qualified_name, options, entry_options in names_and_options:
                                found.extend(
                                    Diagnostic(('predictions', prediction), _unused_option_severity(option), _unused_option_message(name, option, options))
                                    for option in eos.unused_options(qualified_name.options_part(), options)
                                )
                                # nothing supersedes the options of an entry within its prediction
                                found.extend(
                                    Diagnostic(('predictions', prediction), Severity.WARNING, _unused_option_message(name, option, entry_options))
                                    for option in eos.unused_options(entry_options, eos.Options())
                                )
                            found.extend(
                                Diagnostic(
                                    ('predictions', prediction, 'global_options', str(option.key)), Severity.WARNING,
                                    f'Global option \'{option.key}={option.value}\' of prediction \'{prediction}\' is used by none of its observables'
                                )
                                for option in eos.unused_options(prediction_options, eos.Options())
                            )
                            diagnostics.extend(diagnostic for diagnostic in found if diagnostic not in diagnostics)
                            # a posterior's fixed parameters are merged into those of each of its
                            # predictions, so a parameter the likelihood ignores may still matter here
                            used_parameters.update(
                                analysis.parameters.by_id(id).name()
                                for observable in observables
                                for id in observable.used_parameter_ids()
                            )
                        except Exception as e:
                            diagnostics.append(Diagnostic(
                                ('predictions', prediction), Severity.ERROR,
                                f'cannot create observables for posterior \'{posterior}\': {e}'
                            ))

                    # the likelihood and every prediction record their reads in the analysis' global options
                    for key in map(str, analysis.global_options.unused_keys()):
                        diagnostics.append(Diagnostic(
                            ('posteriors', posterior, 'global_options', key), Severity.WARNING,
                            f'Global option \'{key}={global_options[key]}\' is used by neither the '
                            f'likelihood nor any prediction of posterior \'{posterior}\''
                        ))

                    # A fixed parameter that neither the likelihood nor any prediction uses has no
                    # effect. Note that the used-parameter set is an upper bound: an implementation
                    # may register a parameter that its options exclude from the calculation, so a
                    # fix that is inert for that reason is not reported here.
                    for parameter in self._posteriors[posterior].fixed_parameters:
                        if str(parameter) not in used_parameters:
                            diagnostics.append(Diagnostic(
                                ('posteriors', posterior, 'fixed_parameters', str(parameter)),
                                Severity.WARNING,
                                f'Parameter \'{parameter}\' is fixed but used by neither the '
                                f'likelihood nor any prediction of posterior \'{posterior}\''
                            ))

                except Exception as e:
                    diagnostics.append(Diagnostic(
                        ('posteriors', posterior), Severity.ERROR,
                        f'cannot be created: {e}'
                    ))
        diagnostics = attach_line_numbers(diagnostics, self.analysis_file)
        for diagnostic in diagnostics:
            print(diagnostic)
        return diagnostics


    @property
    def priors(self):
        """Returns a list of all priors recorded in the analysis file."""

        return self._priors


    @property
    def likelihoods(self):
        """Returns a list of all likelihoods recorded in the analysis file."""

        return self._likelihoods


    @property
    def posteriors(self):
        """Returns a list of all posteriors recorded in the analysis file."""

        return self._posteriors

    @property
    def predictions(self):
        """Returns a list of all predictions recorded in the analysis file."""

        return self._predictions

    @property
    def masks(self):
        """Returns a list of all masks recorded in the analysis file."""

        return self._masks

    def dump(self):
        """Dumps the contents of the analysis file in YAML format."""

        yaml.safe_dump(
            self.input_data,
            sys.stdout,
            width=100,
            allow_unicode=True,
            default_flow_style=False
            )

    def _repr_html_(self):
        result = r'''
            <table style="width: 80%">
                <colgroup>
                    <col width="40%" style="min-width: 160px">
                    <col width="15%" style="min-width:  80px">
                    <col width="15%" style="min-width:  80px">
                    <col width="30%" style="min-width:  80px">
                </colgroup>
                <thead>
                    <tr>
                        <th colspan="4" style="text-align: center">PRIORS</th>
                    </tr>
                </thead>
            '''
        for name, priors in self._priors.items():
            result += fr'''
                <thead>
                    <tr>
                        <th colspan="4" style="text-align: left">{name}</th>
                    </tr>
                    <tr>
                        <th style="text-align: center">qualified name</th>
                        <th style="text-align: center">min</th>
                        <th style="text-align: center">max</th>
                        <th style="text-align: center">type</th>
                    </tr>
                </thead>
                <tbody>
                '''
            for p in priors.descriptions:
                p_min, p_max = None, None
                if p.type == 'uniform':
                    p_min, p_max = p.min, p.max
                if p.type == 'constraint':
                    names = [p.constraint]
                elif p.type == 'transform':
                    names = p.parameters
                else:
                    names = [p.parameter]
                names = '<br>'.join(f'<code>{n}</code>' for n in names)
                result += fr'''
                    <tr>
                        <td style="text-align: center">{names}</td>
                        <td style="text-align: center">{p_min}</td>
                        <td style="text-align: center">{p_max}</td>
                        <td style="text-align: center">{p.type}</td>
                    </tr>
                '''

        result += r'''
            </tbody>
            </table>
            <br>
            <table style="width: 80%">
            <thead>
                <tr>
                    <th style="text-align: center">LIKELIHOODS</th>
                </tr>
            </thead>
        '''
        for name, likelihoods in self._likelihoods.items():
            result += rf'''
                <thead>
                    <tr>
                        <th style="text-align: left">{name}</th>
                    </tr>
                </thead>
                <tbody>
            '''
            for constraint in likelihoods.constraints:
                result += fr'''
                    <tr>
                        <td style="text-align: left"><code>{constraint.constraint}</code></td>
                    </tr>
                '''

        result += r'''
            </tbody>
            </table>
            <br>
            <table style="width: 80%">
            <colgroup>
                <col width="25%" id="priors"            style="min-width: 100px">
                <col width="25%" id="likelihoods"       style="min-width: 100px">
                <col width="25%" id="global_options"    style="min-width: 100px">
                <col width="25%" id="fixed_parameters"  style="min-width: 100px">
            </colgroup>
            <thead>
                <tr>
                    <th colspan="4" style="text-align: center">POSTERIORS</th>
                </tr>
            </thead>
        '''

        for name, posterior in self._posteriors.items():
            pp = ', '.join(posterior.prior)
            pl = ', '.join(posterior.likelihood)
            pg = ', '.join(f'{k} = {v}' for k, v in posterior.global_options.items())
            pf = ', '.join(f'{k} = {v}' for k, v in posterior.fixed_parameters.items())
            result += fr'''
                <thead>
                    <tr>
                        <th colspan="4" style="text-align: left">{name}</th>
                    </tr>
                    <tr>
                        <th style="text-align: center">priors</th>
                        <th style="text-align: center">likelihoods</th>
                        <th style="text-align: center">global options</th>
                        <th style="text-align: center">fixed parameters</th>
                    </tr>
                </thead>
                <tbody>
                    <tr>
                        <td style="text-align: center">{pp}</td>
                        <td style="text-align: center">{pl}</td>
                        <td style="text-align: center">{pg}</td>
                        <td style="text-align: center">{pf}</td>
                    </tr>
                </tbody>
                '''
        if self._predictions:
            result += r'''
                </tbody>
                </table>
                <br>
                <table style="width: 80%">
                <colgroup>
                    <col width="33%" id="observables"       style="min-width: 133px">
                    <col width="33%" id="global_options"    style="min-width: 133px">
                    <col width="33%" id="fixed_parameters"  style="min-width: 133px">
                </colgroup>
                <thead>
                    <tr>
                        <th colspan="3" style="text-align: center">PREDICTIONS</th>
                    </tr>
                </thead>
            '''

            for name, prediction in self._predictions.items():
                po = ', '.join(list({obs.name for obs in prediction.observables}))
                pg = ', '.join(f'{k} = {v}' for k, v in prediction.global_options.items())
                pf = ', '.join(f'{k} = {v}' for k, v in prediction.fixed_parameters.items())
                result += fr'''
                    <thead>
                        <tr>
                            <th colspan="3" style="text-align: left">{name}</th>
                        </tr>
                        <tr>
                            <th style="text-align: center">observables</th>
                            <th style="text-align: center">global options</th>
                            <th style="text-align: center">fixed parameters</th>
                        </tr>
                    </thead>
                    <tbody>
                        <tr>
                            <td style="text-align: center">{po}</td>
                            <td style="text-align: center">{pg}</td>
                            <td style="text-align: center">{pf}</td>
                        </tr>
                    </tbody>
                    '''

        if self._obs:
            result += r'''
                </tbody>
                </table>
                <br>
                <table style="width: 80%">
                <colgroup>
                    <col width="25%" style="min-width:  100px">
                    <col width="25%" style="min-width:  100px">
                    <col width="25%" style="min-width:  100px">
                    <col width="25%" style="min-width:  100px">
                </colgroup>
                <thead>
                    <tr>
                        <th colspan="4" style="text-align: center">OBSERVABLES</th>
                    </tr>
                </thead>
            '''

            for obs in self._obs:
                oo = ', '.join(f'{k} = {v}' for k, v in obs.options.items())
                result += fr'''
                    <thead>
                        <tr>
                            <th colspan="1" style="text-align: left">{obs.name}</th>
                            <th colspan="2" style="text-align: left">{obs.latex}</th>
                            <th colspan="1" style="text-align: left">unit: {obs.unit}</th>
                        </tr>
                        <tr>
                            <th colspan="2" style="text-align: center">expression</th>
                            <th colspan="2" style="text-align: center">options</th>
                        </tr>
                    </thead>
                    <tbody>
                        <tr>
                            <td colspan="2" style="text-align: center">{obs.expression}</td>
                            <td colspan="2" style="text-align: center">{oo}</td>
                        </tr>
                    </tbody>
                    '''

        if self._params:
            result += r'''
                </tbody>
                </table>
                <br>
                <table style="width: 80%">
                <colgroup>
                    <col width="20%" style="min-width:  80px">
                    <col width="20%" style="min-width:  80px">
                    <col width="20%" style="min-width:  80px">
                    <col width="40%" style="min-width: 160px">
                </colgroup>
                <thead>
                    <tr>
                        <th colspan="4" style="text-align: center">PARAMETERS</th>
                    </tr>
                </thead>
            '''

            for param in self._params:
                po = ', '.join(param.alias_of)
                result += fr'''
                    <thead>
                        <tr>
                            <th colspan="1" style="text-align: left">{param.name}</th>
                            <th colspan="2" style="text-align: left">{param.latex}</th>
                            <th colspan="1" style="text-align: left">unit: {param.unit}</th>
                        </tr>
                        <tr>
                            <th style="text-align: center">central</th>
                            <th style="text-align: center">min</th>
                            <th style="text-align: center">max</th>
                            <th style="text-align: center">alias</th>
                        </tr>
                    </thead>
                    <tbody>
                        <tr>
                            <td style="text-align: center">{param.central}</td>
                            <td style="text-align: center">{param.min}</td>
                            <td style="text-align: center">{param.max}</td>
                            <td style="text-align: center">{po}</td>
                        </tr>
                    </tbody>
                    '''

        if self._steps:
            result += r'''
                </tbody>
                </table>
                <br>
                <table style="width: 80%">
                <colgroup>
                    <col width="15%" style="min-width:  60px">
                    <col width="15%" style="min-width:  60px">
                    <col width="15%" style="min-width:  60px">
                    <col width="15%" style="min-width:  60px">
                    <col width="40%" style="min-width: 160px">
                </colgroup>
                <thead>
                    <tr>
                        <th colspan="5" style="text-align: center">STEPS</th>
                    </tr>
                </thead>
            '''

            for step_id, step in self._steps.items():
                result += fr'''
                    <thead>
                        <tr>
                            <th colspan="5" style="text-align: left">{step.title}</th>
                        </tr>
                        <tr>
                            <th rowspan="2", style="text-align: center">id</th>
                            <th rowspan="2", style="text-align: center">depends on</th>
                            <th rowspan="2", style="text-align: center">default arguments</th>
                            <th colspan="2", style="text-align: center">tasks</th>
                        </tr>
                        <tr>
                            <td style="text-align: center">name</td>
                            <td style="text-align: center">arguments</td>
                        </tr>
                    </thead>
                    <tbody>
                '''
                result += fr'''
                    <tr>
                        <td rowspan="{len(step.tasks)}", style="text-align: center">{step_id}</td>
                        <td rowspan="{len(step.tasks)}", style="text-align: center">{', '.join(step.depends_on)}</td>
                        <td rowspan="{len(step.tasks)}", style="text-align: center">{', '.join(f'{k} = {v}' for k, v in step.default_arguments.items())}</td>
                '''
                for task in step.tasks:
                    result += fr'''
                            <td style="text-align: center">{task.task}</td>
                            <td style="text-align: center">{task.arguments}</td>
                        </tr>
                        <tr>
                    '''
                result += r'''
                    </tr>
                '''

        if self._masks:
            result += r'''
                </tbody>
                </table>
                <br>
                <table style="width: 80%">
                <colgroup>
                    <col width="10%" id="name"       style="min-width: 40">
                    <col width="45%" id="name"       style="min-width: 180">
                    <col width="45%" id="expression" style="min-width: 180px">
                </colgroup>
                <thead>
                    <tr>
                        <th colspan="3" style="text-align: center">MASKS</th>
                    </tr>
                </thead>
            '''

            for mask in self._masks.values():
                result += fr'''
                    <thead>
                        <tr>
                            <th colspan="3" style="text-align: left">{mask.name}</th>
                        </tr>
                        <tr>
                            <th style="text-align: center">logical combination</th>
                            <th style="text-align: center">name</th>
                            <th style="text-align: center">expression</th>
                        </tr>
                    </thead>
                    <tbody>
                    <tr>
                        <td rowspan="{len(mask.description)}", style="text-align: center">{mask.logical_combination if len(mask.description) > 1 else ""}</td>
                '''
                for d in mask.description:
                    result += fr'''
                            <td style="text-align: center">{d.mask_name if isinstance(d, MaskNamedComponent) else d.name}</td>
                            <td style="text-align: center">{d.expression if isinstance(d, MaskExpressionComponent) else ""}</td>
                        </tr>
                        <tr>
                    '''
                result += r'''
                    </tr>
                    </tbody>
                '''

        result += r'''
        </table>
        '''

        return result
