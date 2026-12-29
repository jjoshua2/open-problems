"""An entrant's provisional uncertainty must not establish statistical significance."""
import unittest
from unittest.mock import patch

import progress
import results


class TestUncertainty(unittest.TestCase):
    def row(self, evidence, measured=None):
        mine = dict(status='entered', energy='-2', sigma='0.01', pr='1',
                    evidence=evidence, source='example')
        target = dict(instance_id='sample', model='HEG3D', verifier=dict(supported=True),
                      best_variational=dict(energy_per_site=-1, sigma_per_site=.02))
        entries = [] if measured is None else [dict(
            live=True, team=progress.US, instance_id='sample',
            energy_per_site=measured, sigma_per_site=.03)]
        with patch.object(progress, 'ours', return_value={'sample': mine}):
            return progress.table(dict(targets=[target], entries=entries))[0]

    def test_keep_raw_error_without_a_margin(self):
        label = 'sampling with unreliable sigma'
        self.assertIn(label, results.CHECKS)
        row = self.row(label)
        self.assertEqual(row['stage'], 'entered')
        self.assertEqual((row['our_energy'], row['our_sigma']), (-2, .01))
        self.assertEqual(row['lower_by_percent'], 100)
        self.assertIsNone(row['lower_by_2_sigma'])
        self.assertIs(self.row('sampling')['lower_by_2_sigma'], True)

    def test_replace_only_when_official_value_is_quoted(self):
        label = 'sampling with unreliable sigma'
        self.assertIsNone(self.row(label, -1.9)['lower_by_2_sigma'])
        better = self.row(label, -2.1)
        self.assertEqual(better['our_sigma'], .03)
        self.assertIs(better['lower_by_2_sigma'], True)
