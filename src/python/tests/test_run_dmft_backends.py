"""Potential and band backend selection for a charge-self-consistent DMFT run."""
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import run_dmft as driver
import structure_relaxation as relaxation


class LapwBackends(unittest.TestCase):
    def test_per_step_and_global_selection(self):
        params = {'w2k_steps': [], 'dftKS': True}
        resolve = driver.native_lapw_steps
        self.assertEqual(resolve(params, all_native=False, machines=False), set())
        for names in (['lapw0'], ['lapw1'], ['lapw0', 'lapwso']):
            params['w2k_steps'] = names
            self.assertEqual(resolve(params, all_native=False, machines=False), set(names))
        self.assertEqual(resolve(params, all_native=True, machines=False), driver.LAPW_STEPS)
        params['dftKS'] = False
        self.assertEqual(resolve(params, all_native=False, machines=False), driver.LAPW_STEPS)
        params.update(dftKS=True, w2k_steps=[])
        self.assertEqual(resolve(params, all_native=False, machines=True), {'lapw1', 'lapwso'})
        for bad in ('lapw0', ['lapwO'], [1]):
            with self.subTest(bad=bad), self.assertRaisesRegex(ValueError, 'w2k_steps'):
                resolve(dict(params, w2k_steps=bad), all_native=False, machines=False)

    def test_native_soc_can_consume_the_scalar_vector(self):
        for names, soc, flag in ((['lapw0'], True, ' -p'), (['lapw1'], True, ''),
                                 (['lapwso'], True, ''), (['lapwso'], False, ' -p')):
            self.assertEqual(driver.band_parallel_flag(names, soc=soc, mpi='mpi -n 4',
                                                       machines=False), flag)
        self.assertEqual(driver.band_parallel_flag(driver.LAPW_STEPS, soc=True,
                                                   mpi='', machines=True), ' -p')

    def test_relaxation_passes_cli_choice_to_electronic_worker(self):
        with tempfile.TemporaryDirectory() as root, tempfile.TemporaryFile() as lock:
            directory = Path(root)
            script = directory/'run_dmft.py'
            with patch.object(relaxation.subprocess, 'run') as worker:
                relaxation.run_dmft_block(directory, directory/'0001', None, script, lock,
                                          script_args=('--w2k',))
            self.assertEqual(worker.call_args.args[0][1:], [str(script.resolve()), '--w2k'])
