import unittest

from numpy import random
import dynesty
import eos
import numpy as np
import yaml
import json
import tempfile
from pathlib import Path

def pypmc_is_missing():
    try:
        import pypmc
        return False
    except ModuleNotFoundError:
        return True

class ClassMethodTests(unittest.TestCase):

    def test_priors(self):

        # Note: the cases are not physically meaningful
        prior_cases = [
            { 'parameter': 'B->D::alpha^f+_0@BSZ2015', 'min':  0.0, 'max': 1.0, 'type': 'uniform'},
            { 'parameter': 'B->D::alpha^f+_0@BSZ2015', 'min':  0.0, 'max': 1.0, 'central': 0.0, 'sigma': 1.0 , 'type': 'gaussian'},
            { 'parameter': 'B->D::alpha^f+_0@BSZ2015', 'min':  0.0, 'max': 1.0, 'central': 0.0, 'sigma': (0.3, 0.5) , 'type': 'gaussian'},
            { 'parameter': 'B->D::alpha^f+_0@BSZ2015', 'min':  0.0, 'max': 1.0, 'mu_0': 1.0, 'lambda' :2.0, 'type': 'scale'},
        ]

        for prior in prior_cases:
            analysis_args = {
                'priors': [ prior ],
                'likelihood': [ ]
            }

            try:
                analysis = eos.Analysis(**analysis_args)
            except Exception as e:
                self.fail(f"Can not construct analysis with prior '{ prior }'")


    def test_repeating_priors_parameters(self):

         # Note: the cases are not physically meaningful
         priors = [
             { 'parameter': 'B->D::alpha^f+_0@BSZ2015', 'min':  0.0, 'max': 1.0, 'type': 'uniform'},
             { 'parameter': 'B->D::alpha^f+_0@BSZ2015', 'min':  0.0, 'max': 1.0, 'type': 'uniform'}
         ]

         analysis_args = {
             'priors': priors ,
             'likelihood': [ ]
         }

         errorraised = False
         try:
             analysis = eos.Analysis(**analysis_args)
         except Exception as e:
             errorraised=True
         if errorraised==False:
             self.fail(f"Can construct analysis with prior '{ priors } eventhough prior is repeated'")

    def test_repeating_priors_constraints(self):

         # Note: the cases are not physically meaningful
         priors = [
             { 'type': 'constraint', 'constraint': 'D_s^*::decay-constants@PZ:2021A' },
             { 'type': 'constraint', 'constraint': 'D_s^*_T::decay-constants@PZ:2021A' }
         ]

         analysis_args = {
             'priors': priors ,
             'likelihood': [ ]
         }

         errorraised = False
         try:
             analysis = eos.Analysis(**analysis_args)
         except Exception as e:
             errorraised=True
         if errorraised==False:
             self.fail(f"Can construct analysis with prior '{ priors } eventhough prior is repeated'")

    def test_repeating_priors(self):

         # Note: the cases are not physically meaningful
         priors = [
             { 'parameter': 'decay-constant::D_s',      'min':  0.24781, 'max':  0.25197, 'type': 'uniform'},
             { 'type': 'constraint', 'constraint': 'D_s^*::decay-constants@PZ:2021A' }
         ]

         analysis_args = {
             'priors': priors ,
             'likelihood': [ ]
         }

         errorraised = False
         try:
             analysis = eos.Analysis(**analysis_args)
         except Exception as e:
             errorraised=True
         if errorraised==False:
             self.fail(f"Can construct analysis with prior '{ priors } eventhough prior is repeated'")

    def test_parameter_scaling(self):

        analysis_args = {
            'global_options': { 'form-factors': 'BSZ2015', 'model': 'CKM' },
            'priors': [
                { 'parameter': 'CKM::abs(V_cb)',           'min':  38e-3, 'max':  45e-3 , 'type': 'uniform'},
                { 'parameter': 'B->D::alpha^f+_0@BSZ2015', 'min':  0.0,   'max':  1.0   , 'type': 'uniform'},
                { 'parameter': 'B->D::alpha^f+_1@BSZ2015', 'min': -4.0,   'max': -1.0   , 'type': 'uniform'},
                { 'parameter': 'B->D::alpha^f+_2@BSZ2015', 'min': +4.0,   'max': +6.0   , 'type': 'uniform'},
                { 'parameter': 'B->D::alpha^f0_1@BSZ2015', 'min': -1.0,   'max': +2.0   , 'type': 'uniform'},
                { 'parameter': 'B->D::alpha^f0_2@BSZ2015', 'min': -2.0,   'max':  0.0   , 'type': 'uniform'}
            ],
            'likelihood': [
                'B->D::f_++f_0@HPQCD:2015A',
                'B->D::f_++f_0@FNAL+MILC:2015B',
                'B^0->D^+e^-nu::BRs@Belle:2015A',
                'B^0->D^+mu^-nu::BRs@Belle:2015A'
            ]
        }

        # Test analysis definition
        analysis = eos.Analysis(**analysis_args)

        # Test analysis optimization
        bfp = analysis.optimize()

        # Test analysis optimization from a random point
        bfp = analysis.optimize(start_point='random', rng=np.random.mtrand.RandomState(123))

        # Test parameter scaling
        point = bfp.point

        self.assertTrue(
            np.max(analysis._par_to_u(point)) < 1.0
            )
        self.assertTrue(
            np.min(analysis._par_to_u(point)) >= 0.0
            )
        self.assertTrue(
            np.max(analysis._u_to_par(analysis._par_to_u(point)) - point) < 1e-10
            )


    def test_sanitize_manual_input(self):

        types  = np.array(["Gaussian", "Gaussian"])
        values = np.array([4.123, 3.141])

        input_output_cases = [
            {'dirty': np.double(1.61), 'clean': float(1.61)},
            {'dirty': np.str_('Gaussian'), 'clean': "Gaussian"},
            {
             'dirty': {'type': types[0], 'mean': values[0]}, # Simplified manual contraint with numpy types
             'clean': {'type': 'Gaussian', 'mean': float(4.123)}
            },
            {
             'dirty': {'type': types, 'mean': values}, # Simplified manual contraint with numpy arrays
             'clean': {'type': ['Gaussian', 'Gaussian'], 'mean': [float(4.123), float(3.141)]}
            },
        ]

        for case in input_output_cases:
            # check value and type
            self.assertEqual(
                eos.Analysis._sanitize_manual_input(case['dirty']),
                case['clean']
            )
            self.assertEqual(
                type(eos.Analysis._sanitize_manual_input(case['dirty'])),
                type(case['clean'])
            )
            # check Yaml string
            self.assertNotEqual(
                yaml.dump(case['dirty']),
                yaml.dump(case['clean'])
            )
            self.assertEqual(
                yaml.dump(eos.Analysis._sanitize_manual_input(case['dirty'])),
                yaml.dump(case['clean'])
            )


    def test_repeating_priors_aliases(self):
        "A parameter must not be repeated under the name of one of its aliases."

        def transform(*names):
            n = len(names)
            return { 'type': 'transform', 'parameters': list(names), 'shift': [0.0] * n, 'transform': np.eye(n).tolist(),
                     'min': [0.13] * n, 'max': [0.15] * n }

        def uniform(name):
            return { 'type': 'uniform', 'parameter': name, 'min': 0.13, 'max': 0.15 }

        # mass::pi^- is an alias of mass::pi^+
        for priors in [
            [ transform('mass::pi^-'), uniform('mass::pi^+') ],
            [ transform('mass::pi^-'), uniform('mass::pi^-') ],
            [ uniform('mass::pi^+'), transform('mass::pi^-') ],
            [ transform('mass::pi^+', 'mass::pi^-') ],
        ]:
            with self.subTest(priors=priors), self.assertRaisesRegex(ValueError, 'is repeated'):
                eos.Analysis(priors=priors, likelihood=[])

        analysis = eos.Analysis(priors=[ transform('mass::pi^-') ], likelihood=[])
        self.assertEqual(analysis.varied_parameter_names, ['mass::pi^+'])


    def test_repr_html_multivariate_priors(self):
        "Priors without a 'parameter' key are rendered by their constraint or parameter names."
        analysis = eos.Analysis(priors=[
            { 'type': 'constraint', 'constraint': 'B->K::FormFactors[parametric,LCSR]@GKvD:2018A' },
            { 'type': 'transform', 'parameters': ['mass::c', 'mass::b(MSbar)'], 'shift': [0.0, 0.0],
              'transform': [[1.0, 0.0], [0.0, 1.0]], 'min': [1.0, 4.0], 'max': [1.5, 4.5] },
        ], likelihood=[])
        html = analysis._repr_html_()
        for name in ('B->K::FormFactors[parametric,LCSR]@GKvD:2018A', 'mass::c', 'mass::b(MSbar)'):
            self.assertIn(f'<tt>{name}</tt>', html)


    def test_univariate_priors_with_infinite_support(self):

        # Note: the cases are not physically meaningful
        prior_cases = [
            { 'parameter': 'B->D::alpha^f+_0@BSZ2015', 'central': 0.0, 'sigma': 1.0 , 'type': 'gaussian'},
            { 'parameter': 'B->D::alpha^f+_0@BSZ2015', 'k':       5.0,                'type': 'poisson'},
            { 'parameters': ['scnuee::Re{cVL}','scnuee::Re{cVR}'], 'shift': [0.0,0.0], 'transform': [[ 0.707106, 0.707106 ], [-0.707106, 0.707106]], 'min': [-2.0,-2.0], 'max': [2.0,2.0], 'type': 'transform'}
        ]

        for prior in prior_cases:
            analysis_args = {
                'priors': [ prior ],
                'likelihood': [ ]
            }

            try:
                analysis = eos.Analysis(**analysis_args)
            except Exception as e:
                self.fail(f"Can not construct analysis with prior '{ prior }'")


    def test_multivariate_priors_1(self):

        import yaml, numpy as np
        analysis_args = {
            'global_options': { },
            'manual_constraints': {
                'test::test': {
                    'type': 'MultivariateGaussian(Covariance)',
                    'observables': ['mass::c', 'mass::b(MSbar)'],
                    'kinematics': [{}, {}],
                    'options': [{}, {}],
                    'means': [1.27, 4.18],
                    'covariance': [[0.03**2, 0.0], [0.0, 0.02**2]],
                }
            },
            'priors': [
                { 'type': 'constraint', 'constraint': 'B->K::FormFactors[parametric,LCSR]@GKvD:2018A' },
                { 'parameter': 'mass::c', 'min': 1.18, 'max': 1.36, 'type': 'uniform' },
                { 'parameter': 'mass::b(MSbar)', 'min': 4.12, 'max': 4.24, 'type': 'uniform' },
            ],
            'likelihood': [
                # no entry; ``test::test`` is automatically selected as a manual constraint
            ]
        }

        # Test analysis definition
        analysis = eos.Analysis(**analysis_args)

        # Sample from the prior
        results = analysis.sample_nested(bound='multi', nlive=250, dlogz=0.01, miniter=10000, maxiter=100000, seed=10, print_progress=False)

        # Test samples against constraint
        entry = eos.Constraints()['B->K::FormFactors[parametric,LCSR]@GKvD:2018A']
        entry_data = yaml.load(entry.serialize(), Loader=yaml.SafeLoader)
        means  = np.array(entry_data['means'])
        cov    = np.array(entry_data['covariance'])
        sigmas = np.diag(cov)

        means  = np.append(means,  [1.27, 4.18])
        sigmas = np.append(sigmas, [0.03, 0.02])

        avg    = np.median(results.samples_equal(), axis=0)
        delta  = avg - means
        chi2_1 = np.dot(delta[0:8], np.dot(np.linalg.inv(cov), delta[0:8]))
        chi2_2 = (avg[8] - means[8])**2 / sigmas[8]**2
        chi2_3 = (avg[9] - means[9])**2 / sigmas[9]**2
        self.assertLess(chi2_1, 2.0325e-0, 'chi^2 for BSZ parameters exceeds 2% integrated probability for 8 degrees of freedom')
        self.assertLess(chi2_2, 1.5791e-2, 'chi^2 for mass::c exceeds 10% integrated probability for 1 degree of freedom')
        self.assertLess(chi2_3, 1.5791e-2, 'chi^2 for mass::b(MSbar) exceeds 10% integrated probability for 1 degree of freedom')

        # Result for log(Z) obtained by numerically integrating the posterior in Mathematica: 3.82966
        logz_analytic = 3.82966
        chi2_4 = (results['logz'][-1] - logz_analytic)**2 / results['logzerr'][-1]**2
        self.assertLess(chi2_2, 4.5494e-1, 'chi^2 for log(Z) exceeds 50% integrated probability for 1 degree of freedom')


    def test_multivariate_priors_2(self):

        import yaml, numpy as np
        # inject new constraint
        eos.Constraints().insert('test::test2', '''
        'type': 'MultivariateGaussian(Covariance)'
        'observables': ['mass::c', 'mass::b(MSbar)']
        'kinematics': [{}, {}]
        'options': [{}, {}]
        'means': [1.25, 4.19]
        'covariance': [[0.0009, 0.0003], [0.0003, 0.0004]]
        ''')
        analysis_args = {
            'global_options': { },
            'manual_constraints': {
                'test::test': {
                    'type': 'MultivariateGaussian(Covariance)',
                    'observables': ['mass::c', 'mass::b(MSbar)'],
                    'kinematics': [{}, {}],
                    'options': [{}, {}],
                    'means': [1.28, 4.17],
                    'covariance': [[0.03**2, 0.0], [0.0, 0.02**2]],
                }
            },
            'priors': [
                { 'type': 'constraint', 'constraint': 'test::test2' },
            ],
            'likelihood': [
                # no entry; ``test::test`` is automatically selected as a manual constraint
            ]
        }

        # Test analysis definition
        analysis = eos.Analysis(**analysis_args)

        # Sample from the prior
        results = analysis.sample_nested(bound='multi', nlive=250, dlogz=0.01, seed=10, print_progress=False)

        # Test samples against analytic results:
        means  = [1.26000, 4.18333]
        sigmas = [0.02049, 0.01366]
        avg    = np.median(results.samples_equal(), axis=0)

        chi2_0 = (avg[0] - means[0])**2 / sigmas[0]**2
        chi2_1 = (avg[1] - means[1])**2 / sigmas[1]**2
        self.assertLess(chi2_0, 3.9321e-3, 'chi^2 for mass::c exceeds 5% integrated probability for 1 degree of freedom')
        self.assertLess(chi2_1, 3.9921e-3, 'chi^2 for mass::b(MSbar) exceeds 5% integrated probability for 1 degree of freedom')

        # Result for log(Z) obtained by numerically integrating the posterior in Mathematica: 4.2532
        logz_analytic = 4.2532
        chi2_2 = (results['logz'][-1] - logz_analytic)**2 / results['logzerr'][-1]**2 # Assuming 2% error on the log(Z) value
        self.assertLess(chi2_2, 4.5494e-1, 'chi^2 for log(Z) exceeds 50% integrated probability for 1 degree of freedom')

    def test_unused_global_options(self):

        analysis_args = {
            'priors': [
                { 'parameter': 'B->D::alpha^f+_0@BSZ2015', 'min': 0.0, 'max': 1.0, 'type': 'uniform' },
            ],
            'likelihood': [ 'B->D::f_++f_0@HPQCD:2015A' ],
            'global_options': { 'form-factors': 'BSZ2015', 'foo': 'bar' },
        }

        with self.assertLogs('EOS', level='INFO') as logs:
            analysis = eos.Analysis(**analysis_args)

        self.assertEqual([str(key) for key in analysis.global_options.unused_keys()], ['foo'])
        self.assertIn('INFO:EOS:likelihood does not use the global option(s): foo', logs.output)

    def test_pyhf_likelihood(self):

        try:
            import pyhf, os, contextlib
        except ModuleNotFoundError:
            raise RuntimeError('Attempting to use a PyHF likelihood without the `pyhf` module installed')

        @contextlib.contextmanager
        def cd(path):
            cwd = os.getcwd()
            os.chdir(path)
            try:
                yield
            finally:
                os.chdir(cwd)

        with cd(Path(__file__).parent / 'analysis_TEST.d'):
            with open('workspace.json') as workspace:
                spec = json.load(workspace)

            workspace = pyhf.Workspace(spec)
            model = workspace.model()
            data = np.array(workspace.data(model, include_auxdata=False))
            init_pars = np.array(model.config.suggested_init())

            af = eos.AnalysisFile('analysis_file_pyhf.yaml')
            analysis = af.analysis('EXP-pyhf')

            # Compare log likelihood values for the main term
            eos_likelihood = analysis.log_likelihood([])
            pyhf_likelihood = model.mainlogpdf(data, init_pars).item()
            self.assertAlmostEqual(eos_likelihood, pyhf_likelihood)

            # Check if the best fit point is close to pyhf fit results
            best_fit_point = analysis.optimize().point
            expected_best_fit_point = [2., 0., 1., 1., 1., 1.]
            eps = 5

            for expected, obtained in zip(expected_best_fit_point, best_fit_point):
                self.assertAlmostEqual(expected, obtained, eps)


    def test_pyhf_likelihood_multivariate_priors(self):
        "Pyhf parameters covered by a transform or constraint prior do not receive an additional pyhf prior."

        workspace = Path(__file__).resolve().parent / 'analysis_TEST.d' / 'workspace.json'
        constraint = 'B->K::FormFactors[parametric,LCSR]@GKvD:2018A'
        cases = [
            ('pyhf::mu', { 'type': 'transform', 'parameters': ['pyhf::mu'], 'shift': [0.0], 'transform': [[1.0]],
                           'min': [0.0], 'max': [10.0] }),
            # mass::pi^- is an alias of mass::pi^+
            ('mass::pi^+', { 'type': 'transform', 'parameters': ['mass::pi^-'], 'shift': [0.0], 'transform': [[1.0]],
                             'min': [0.0], 'max': [10.0] }),
            ('mass::pi^+', { 'type': 'uniform', 'parameter': 'mass::pi^-', 'min': 0.0, 'max': 10.0 }),
            ('B->K::alpha^f+_0@BSZ2015', { 'type': 'constraint', 'constraint': constraint }),
        ]
        for name, prior in cases:
            with self.subTest(name=name, type=prior['type']), tempfile.TemporaryDirectory() as d:
                f = Path(d) / 'analysis.yaml'
                f.write_text(yaml.safe_dump({
                    'priors': [ { 'name': 'MU', 'descriptions': [prior] } ],
                    'likelihoods': [ { 'name': 'EXP-pyhf', 'pyhf': { 'file': str(workspace), 'parameter_map': { 'mu': name } } } ],
                    'posteriors': [ { 'name': 'EXP-pyhf', 'prior': ['MU'], 'likelihood': ['EXP-pyhf'] } ],
                }))
                analysis = eos.AnalysisFile(str(f)).analysis('EXP-pyhf')
                self.assertEqual(analysis.varied_parameter_names.count(name), 1)
                self.assertIn('pyhf::correlated_bkg_uncertainty', analysis.varied_parameter_names)


    def test_pyhf_likelihoods_with_two_workspaces(self):
        "Each pyhf likelihood uses its own workspace, and a constraint prior may cover the parameters of any of them."

        workspace = json.loads((Path(__file__).resolve().parent / 'analysis_TEST.d' / 'workspace.json').read_text())
        constraint = {
            'type': 'MultivariateGaussian(Covariance)', 'observables': ['test-pyhf::mu1', 'test-pyhf::mu2'],
            'kinematics': [{}, {}], 'options': [{}, {}], 'means': [1.0, 1.0], 'covariance': [[1.0, 0.0], [0.0, 1.0]],
        }
        eos.Constraints().insert('test-pyhf::mu1+mu2@TEST:2027A', yaml.safe_dump(constraint))

        with tempfile.TemporaryDirectory() as d:
            likelihoods = []
            for i in (1, 2):
                # the workspaces differ only by their observations
                workspace['observations'][0]['data'] = [60.0 * i, 80.0 * i]
                f = Path(d) / f'workspace{i}.json'
                f.write_text(json.dumps(workspace))
                likelihoods.append({ 'name': f'L{i}', 'pyhf': { 'file': str(f), 'parameter_map': { 'mu': f'test-pyhf::mu{i}' } } })

            orders = [['L1'], ['L2'], ['L1', 'L2'], ['L2', 'L1']]
            f = Path(d) / 'analysis.yaml'
            f.write_text(yaml.safe_dump({
                'priors': [ { 'name': 'MU', 'descriptions': [ { 'type': 'constraint', 'constraint': 'test-pyhf::mu1+mu2@TEST:2027A' } ] },
                            { 'name': 'NONE', 'descriptions': [] } ],
                'likelihoods': likelihoods,
                'posteriors': [ { 'name': '-'.join(o), 'prior': ['MU' if len(o) == 2 else 'NONE'], 'likelihood': o } for o in orders ],
            }))
            af = eos.AnalysisFile(str(f))
            values = {}
            for order in orders:
                analysis = af.analysis('-'.join(order))
                names = analysis.varied_parameter_names
                self.assertEqual(len(names), len(set(names)))
                self.assertIn('pyhf::correlated_bkg_uncertainty', names)
                values['-'.join(order)] = analysis._log_likelihood.evaluate()

        self.assertNotAlmostEqual(values['L1'], values['L2'])
        self.assertAlmostEqual(values['L1-L2'], values['L1'] + values['L2'])
        self.assertAlmostEqual(values['L2-L1'], values['L1'] + values['L2'])


    def _gaussian_prior_and_likelihood(self):
        # Gaussian prior N(4.18, 0.02) and Gaussian likelihood N(4.20, 0.02); the posterior is N(4.19, 0.02 / sqrt(2))
        analysis = eos.Analysis(
            priors=[{ 'parameter': 'mass::b(MSbar)', 'central': 4.18, 'sigma': 0.02, 'type': 'gaussian' }],
            likelihood=[],
            manual_constraints={
                'test::mb': {
                    'type': 'Gaussian', 'observable': 'mass::b(MSbar)', 'kinematics': {}, 'options': {},
                    'mean': 4.20, 'sigma-stat': { 'hi': 0.02, 'lo': 0.02 }, 'sigma-sys': { 'hi': 0.0, 'lo': 0.0 },
                }
            })
        return analysis, 4.19, 0.02 / np.sqrt(2.0)


    def _assert_gaussian_posterior(self, samples, weights, mean, sigma):
        obtained_mean  = np.average(samples, weights=weights)
        obtained_sigma = np.sqrt(np.average((samples - obtained_mean)**2, weights=weights))
        # A prior counted twice yields a mean of 4.1867 and a width smaller by a factor sqrt(2/3)
        self.assertAlmostEqual(obtained_mean, mean, delta=0.1 * sigma)
        self.assertAlmostEqual(obtained_sigma, sigma, delta=0.05 * sigma)


    @unittest.skipIf(pypmc_is_missing(), "Test is missing the module 'pypmc'")
    def test_sample_mcmc_gaussian_prior(self):
        analysis, mean, sigma = self._gaussian_prior_and_likelihood()
        samples, log_posterior = analysis.sample(N=20000, stride=5, pre_N=1000, preruns=5, rng=np.random.RandomState(1234))
        self._assert_gaussian_posterior(samples[:, 0], None, mean, sigma)

        # the stored values remain those of the log(posterior)
        analysis.parameters['mass::b(MSbar)'].set(samples[0, 0])
        self.assertAlmostEqual(log_posterior[0], analysis._log_posterior.evaluate(), places=8)


    @unittest.skipIf(pypmc_is_missing(), "Test is missing the module 'pypmc'")
    def test_sample_pmc_gaussian_prior(self):
        import pypmc
        analysis, mean, sigma = self._gaussian_prior_and_likelihood()
        proposal = pypmc.density.mixture.create_gaussian_mixture(np.array([[0.5]]), np.array([[[0.04]]]))
        samples, weights, log_posterior, _ = analysis.sample_pmc(proposal, step_N=2000, steps=10, final_N=20000, rng=np.random.RandomState(1234))
        self.assertTrue(np.all(np.isfinite(samples)))
        self._assert_gaussian_posterior(samples[:, 0], weights, mean, sigma)

        # the stored values remain those of the log(posterior)
        idx = np.argmax(weights)
        analysis.parameters['mass::b(MSbar)'].set(samples[idx, 0])
        self.assertAlmostEqual(np.ravel(log_posterior)[idx], analysis._log_posterior.evaluate(), places=8)

if __name__ == '__main__':
    unittest.main(verbosity=5)
