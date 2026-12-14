CLEANFILES = *~

EXTRA_DIST = \
	setup.py.in \
	eos/__init__.py \
	eos/_api.py \
	eos/_pvalue.py \
	eos/_pvalue_TEST.py \
	eos/analysis.py \
	eos/analysis_TEST.d \
	eos/analysis_TEST.py \
	eos/analysis_file.py \
	eos/analysis_file_TEST.d \
	eos/analysis_file_TEST.d/invalid \
	eos/analysis_file_TEST.d/unbinned-data \
	eos/analysis_file_TEST.d/unbinned-data-expression \
	eos/analysis_file_TEST.d/unbinned-data-kernel \
	eos/analysis_file_TEST.d/unbinned-data-parameter \
	eos/analysis_file_TEST.d/unbinned-data-misaligned \
	eos/analysis_file_TEST.py \
	eos/analysis_file_context.py \
	eos/analysis_file_context_TEST.py \
	eos/analysis_file_description.py \
	eos/validation_context.py \
	eos/config.py \
	eos/constraint.py \
	eos/cli/__init__.py \
	eos/cli/analysis.py \
	eos/cli/analysis_TEST.d \
	eos/cli/analysis_TEST.py \
	eos/cli/analysis_pipeline_TEST.py \
	eos/cli/analysis_pypmc_TEST.py \
	eos/cli/analysis_run_TEST.py \
	eos/cli/data.py \
	eos/cli/data_checks.py \
	eos/cli/data_checks_dataset.py \
	eos/cli/data_checks_dataset_TEST.py \
	eos/cli/data_github.py \
	eos/cli/data_register.py \
	eos/cli/data_register_TEST.py \
	eos/cli/data_release.py \
	eos/cli/data_release_execution.py \
	eos/cli/data_release_execution_TEST.py \
	eos/cli/data_release_TEST.py \
	eos/cli/data_checks_TEST.d \
	eos/cli/data_checks_TEST.d/valid \
	eos/cli/figure.py \
	eos/cli/figure_TEST.d \
	eos/cli/figure_TEST.py \
	eos/cli/list_constraints.py \
	eos/cli/list_constraints_TEST.d \
	eos/cli/list_constraints_TEST.py \
	eos/cli/list_observables.py \
	eos/cli/list_observables_TEST.py \
	eos/cli/list_parameters.py \
	eos/cli/list_parameters_TEST.d \
	eos/cli/list_parameters_TEST.py \
	eos/cli/list_references.py \
	eos/cli/list_references_TEST.d \
	eos/cli/list_references_TEST.py \
	eos/cli/list_signal_pdfs.py \
	eos/cli/list_signal_pdfs_TEST.d \
	eos/cli/list_signal_pdfs_TEST.py \
	eos/cli/mcp.py \
	eos/datasets.py \
	eos/datasets_TEST.d \
	eos/datasets_file_description.py \
	eos/diagnostic.py \
	eos/deserializable.py \
	eos/serializable.py \
	eos/ipython.py \
	eos/observable.py \
	eos/parameter.py \
	eos/reference.py \
	eos/reporting.py \
	eos/reporting_TEST.d \
	eos/reporting_TEST.d/data/CKM/mode-default \
	eos/reporting_TEST.d/data/CKM/samples \
	eos/reporting_TEST.d/data/FF/samples \
	eos/signal_pdf.py \
	eos/tasks/__init__.py \
	eos/tasks/_framework.py \
	eos/tasks/_framework_TEST.py \
	eos/tasks/comparison.py \
	eos/tasks/comparison_TEST.py \
	eos/tasks/inference.py \
	eos/tasks/output.py \
	eos/tasks/output_TEST.py \
	eos/tasks/pmc.py \
	eos/tasks/predictions.py \
	eos/tasks/predictions_TEST.py \
	eos/tasks/workflow.py \
	eos/tasks/workflow_TEST.py \
	eos/pyhf_likelihood.py \
	eos/data/__init__.py \
	eos/data/_common.py \
	eos/data/dynesty_results.py \
	eos/data/dynesty_results_TEST.d \
	eos/data/importance_samples.py \
	eos/data/importance_samples_TEST.d \
	eos/data/importance_samples_TEST.d/samples \
	eos/data/markov_chain.py \
	eos/data/markov_chain_TEST.d \
	eos/data/mode_TEST.d \
	eos/data/mixture_density.py \
	eos/data/mixture_density_TEST.d \
	eos/data/sample_mask_TEST.d \
	eos/data/mode.py \
	eos/data/model_comparison.py \
	eos/data/nabu_likelihood.py \
	eos/data/pmc_sampler.py \
	eos/data/prediction.py \
	eos/data/prediction_TEST.d \
	eos/data/prediction_TEST.d/predictions \
	eos/data/prediction_TEST.d/predictions-binned \
	eos/data/sample_mask.py \
	eos/data/unbinned_likelihood.py \
	eos/data/unbinned_likelihood_TEST.d \
	eos/figure/__init__.py \
	eos/figure/common.py \
	eos/figure/config.py \
	eos/figure/data.py \
	eos/figure/figure.py \
	eos/figure/item.py \
	eos/figure/item_TEST.d \
	eos/figure/item_TEST.d/pred-uniq \
	eos/figure/item_TEST.d/pred-dup \
	eos/figure/plot.py \
	eos/mcp/__init__.py \
	eos/mcp/server.py

AM_TESTS_ENVIRONMENT = \
			 export EOS_TESTS_CONSTRAINTS="$(abs_top_srcdir)/eos/constraints"; \
			 export EOS_TESTS_PARAMETERS="$(abs_top_srcdir)/eos/parameters"; \
			 export EOS_TESTS_REFERENCES="$(abs_top_srcdir)/eos/"; \
			 export PYTHONPATH="$(top_builddir)/python/.libs/:$(abs_top_srcdir)/python"; \
			 export SOURCE_DIR="$(abs_srcdir)";

TEST_EXTENSIONS = .py
PY_LOG_COMPILER = $(PYTHON)
AM_PY_LOG_FLAGS =

if EOS_ENABLE_PYTHON

eosdir = $(pkgpythondir)
eos_PYTHON =
eos_SCRIPTS = \
	eos/__init__.py \
	eos/_api.py \
	eos/_pvalue.py \
	eos/analysis.py \
	eos/analysis_file.py \
	eos/analysis_file_context.py \
	eos/analysis_file_description.py \
	eos/validation_context.py \
	eos/config.py \
	eos/constraint.py \
	eos/datasets.py \
	eos/datasets_file_description.py \
	eos/deserializable.py \
	eos/diagnostic.py \
	eos/serializable.py \
	eos/ipython.py \
	eos/observable.py \
	eos/parameter.py \
	eos/reference.py \
	eos/reporting.py \
	eos/signal_pdf.py \
	eos/pyhf_likelihood.py

eosclidir = $(pkgpythondir)/cli
eoscli_SCRIPTS = \
	eos/cli/__init__.py \
	eos/cli/analysis.py \
	eos/cli/data.py \
	eos/cli/data_checks.py \
	eos/cli/data_checks_dataset.py \
	eos/cli/data_github.py \
	eos/cli/data_register.py \
	eos/cli/data_release.py \
	eos/cli/data_release_execution.py \
	eos/cli/figure.py \
	eos/cli/list_constraints.py \
	eos/cli/list_observables.py \
	eos/cli/list_parameters.py \
	eos/cli/list_references.py \
	eos/cli/list_signal_pdfs.py \
	eos/cli/mcp.py

eosdatadir = $(pkgpythondir)/data
eosdata_SCRIPTS = \
	eos/data/__init__.py \
	eos/data/_common.py \
	eos/data/dynesty_results.py \
	eos/data/importance_samples.py \
	eos/data/markov_chain.py \
	eos/data/mixture_density.py \
	eos/data/mode.py \
	eos/data/model_comparison.py \
	eos/data/nabu_likelihood.py \
	eos/data/pmc_sampler.py \
	eos/data/prediction.py \
	eos/data/sample_mask.py \
	eos/data/unbinned_likelihood.py

eosfiguredir = $(pkgpythondir)/figure
eosfigure_SCRIPTS = \
	eos/figure/__init__.py \
	eos/figure/common.py \
	eos/figure/config.py \
	eos/figure/data.py \
	eos/figure/figure.py \
	eos/figure/item.py \
	eos/figure/plot.py

eosmcpdir = $(pkgpythondir)/mcp
eosmcp_SCRIPTS = \
	eos/mcp/__init__.py \
	eos/mcp/server.py

eostasksdir = $(pkgpythondir)/tasks
eostasks_SCRIPTS = \
	eos/tasks/__init__.py \
	eos/tasks/_framework.py \
	eos/tasks/comparison.py \
	eos/tasks/inference.py \
	eos/tasks/output.py \
	eos/tasks/pmc.py \
	eos/tasks/predictions.py \
	eos/tasks/workflow.py

_eosdir = $(pythondir)
_eos_LTLIBRARIES = _eos.la
_eos_la_SOURCES = \
	_eos.cc \
	_eos/converters.hh \
	_eos/external-log-likelihood-block.cc _eos/external-log-likelihood-block.hh \
	_eos/external-log-prior.cc _eos/external-log-prior.hh \
	_eos/external-observable.cc _eos/external-observable.hh \
	_eos/gil.hh \
	_eos/log.cc _eos/log.hh \
	_eos/version.cc _eos/version.hh \
	_eos/wrappers.cc _eos/wrappers.hh
_eos_la_CXXFLAGS = @BOOST_PYTHON_CXXFLAGS@ @PYTHON_CXXFLAGS@ @AM_CXXFLAGS@ @GSL_CXXFLAGS@
_eos_la_LDFLAGS = -module -avoid-version -export-symbols-regex PyInit__eos @BOOST_PYTHON_LDFLAGS@
_eos_la_LIBADD = $(top_builddir)/eos/libeos.la $(top_builddir)/eos/utils/libeosutils.la -lboost_python$(BOOST_PYTHON_SUFFIX)

TESTS = \
	_eos_TEST.py \
	eos_TEST.py \
	eos/analysis_TEST.py \
	eos/analysis_file_TEST.py \
	eos/analysis_file_context_TEST.py \
	eos/analysis_file_description_TEST.py \
	eos/cli/analysis_TEST.py \
	eos/cli/analysis_pipeline_TEST.py \
	eos/cli/analysis_pypmc_TEST.py \
	eos/cli/analysis_run_TEST.py \
	eos/cli/data_checks_TEST.py \
	eos/cli/data_checks_dataset_TEST.py \
	eos/cli/data_register_TEST.py \
	eos/cli/data_release_TEST.py \
	eos/cli/data_release_execution_TEST.py \
	eos/cli/data_TEST.py \
	eos/cli/figure_TEST.py \
	eos/cli/list_constraints_TEST.py \
	eos/cli/list_observables_TEST.py \
	eos/cli/list_parameters_TEST.py \
	eos/cli/list_references_TEST.py \
	eos/cli/list_signal_pdfs_TEST.py \
	eos/validation_context_TEST.py \
	eos/datasets_TEST.py \
	eos/datasets_file_description_TEST.py \
	eos/deserializable_TEST.py \
	eos/diagnostic_TEST.py \
	eos/serializable_TEST.py \
	eos/tasks/_framework_TEST.py \
	eos/tasks/comparison_TEST.py \
	eos/tasks/output_TEST.py \
	eos/tasks/predictions_TEST.py \
	eos/tasks/workflow_TEST.py \
	eos/data/dynesty_results_TEST.py \
	eos/data/importance_samples_TEST.py \
	eos/data/markov_chain_TEST.py \
	eos/data/mixture_density_TEST.py \
	eos/data/mode_TEST.py \
	eos/data/model_comparison_TEST.py \
	eos/data/nabu_likelihood_TEST.py \
	eos/data/sample_mask_TEST.py \
	eos/data/pmc_sampler_TEST.py \
	eos/data/prediction_TEST.py \
	eos/data/unbinned_likelihood_TEST.py \
	eos/_api_TEST.py \
	eos/_pvalue_TEST.py \
	eos/constraint_TEST.py \
	eos/ipython_TEST.py \
	eos/observable_TEST.py \
	eos/parameter_TEST.py \
	eos/reference_TEST.py \
	eos/reporting_TEST.py \
	eos/signal_pdf_TEST.py \
	eos/figure/common_TEST.py \
	eos/figure/data_TEST.py \
	eos/figure/figure_TEST.py \
	eos/figure/item_TEST.py \
	eos/figure/plot_TEST.py \
	eos/mcp/server_TEST.py

EXTRA_DIST += $(TESTS)

endif
