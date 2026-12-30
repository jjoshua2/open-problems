# SPDX-License-Identifier: Apache-2.0
"""Regression tests for the published archive. Run with python3 -B window21/test_audit21.py.

Faults are in-memory only. Patch decoded values inside the reader so that
the tests exercise the semantic checks, even with matching file hashes.
"""
import contextlib
import io
from pathlib import Path
import subprocess
import sys
import unittest
from unittest.mock import patch

sys.path.insert(0,str(Path(__file__).resolve().parent))
import audit21 as archive

FAULTS=[
    ('first',('seed',),9122952),
    ('second',('variant',),'first'),
    ('second',('moves',),'all'),
    ('second',('n_burn',),2000),
    ('second',('n_steps',),128),
    ('first',('n_samples',),4096),
    ('summary',('energy_per_site',),-.032062),
    ('summary',('sigma_per_site',),1.e-8),
    ('summary',('unreliable_sigma_seeds',),[9122952]),
    ('entry',('verified',),False),
    ('first',('physics_gates',2,'pass'),False),
    ('plan',('provenance','checkpoint_sha256'),'wrong'),
    ('plan',('provenance','state_file_sha256'),'wrong'),
    ('first',('heg_workers',),1),
    ('first',('full_budget',),False),
    ('audit',('resourceEnd','code'),1),
]

class Tests(unittest.TestCase):
    def test_frozen_archive(self):
        with contextlib.redirect_stdout(io.StringIO()):
            archive.audit()

    def test_changed_fields(self):
        original=archive.read
        for file,keys,value in FAULTS:
            with self.subTest(file=file,keys=keys):
                seen=[]
                def changed(p):
                    data=original(p)
                    if p.name==file+'.json':
                        target=data
                        for k in keys[:-1]:
                            target=target[k]
                        seen.append(target[keys[-1]])
                        target[keys[-1]]=value
                    return data
                with patch.object(archive,'read',changed), self.assertRaises(AssertionError):
                    archive.check(archive.D,'pairstarFine')
                self.assertTrue(seen)
                self.assertNotIn(value,seen)

    def test_warning_propagation(self):
        # Removing an unreliable-error label must fail even when the two
        # nominal energies combine and agree with the archived estimate.
        original=archive.read
        def unflag(p):
            data=original(p)
            if p.name=='summary.json':
                data['unreliable_sigma_seeds']=[]
            return data
        with patch.object(archive,'read',unflag), self.assertRaises(AssertionError):
            archive.check(archive.D,'pairregular')

    def test_optimized_python_refused(self):
        path=Path(archive.__file__).resolve()
        p=subprocess.run([sys.executable,'-B','-O',str(path)],capture_output=True,text=True)
        self.assertNotEqual(p.returncode,0)
        self.assertIn('Enable assertions',p.stderr)

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    unittest.main()
