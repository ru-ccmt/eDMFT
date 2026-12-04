"""Publication, retention, opt-out and scope tests using small local fixtures."""
import hashlib
import json
import os
from pathlib import Path
import shutil
import tempfile
import unittest
import response_cleanup as cleanup


def js(path,value):
    path.parent.mkdir(parents=True,exist_ok=True);path.write_text(json.dumps(value,sort_keys=True)+'\n')


def fixture(root,case='FeSe'):
    work=root/(case+'.response_runs')/'current-run';central=work/'central';central.mkdir(parents=True)
    report=dict(case=case,converged=True,force_mRy_Bohr=[[.1,.2,.3],[-.1,-.2,-.3]],adjoint=dict(converged=True,full_frequency_check=True,residual_norm=1e-10,threshold=1e-8))
    for folder in ['total_force','total_stress']:js(work/folder/'report.json',report)
    (root/(case+'.scf')).write_text(':FORRESP_BEGIN: ref-current complete response\n:FORRESP_END: response\n')
    (root/(case+'.vector')).write_bytes(b'PARENT VECTOR')
    (root/(case+'.clmsum')).write_bytes(b'OLD density')
    status=dict(status='complete',converged=True,backend='analytic',requested_mode='FORT',run_id=work.name,workspace=str(work),reference_id='ref-current',force_applied=True,stress_applied=False,published_scf=str(root/(case+'.scf')),keep_temporary_files=False,parent_fingerprints={case+'.clmsum':cleanup._sha(root/(case+'.clmsum'))})
    for field,folder in [('report','total_stress'),('force_report','total_force')]:
        path=work/folder/'report.json';status[field]=str(path);status[field+'_sha256']=cleanup._sha(path)
    js(root/(case+'.stress_response.status.json'),status)
    (root/(case+'.scfm')).write_text(':DIS  1.e-7\n:FGL001: 1.ATOM .1 .2 .3 total forces\n')
    generated=['native.k00000001.bin','native.ham.k00000001.bin','response.k00000001.bin','response_dn.k00000001.bin','response.operator.k00000001.bin','response.spin',case+'.vector',case+'.vectorso',case+'.vectorsodn_1.gz']
    for name in generated:(central/name).write_bytes(('regenerate '+name).encode())
    for name in ['response.meta','soc.geometry','potential_core.npz','unknown.bin',case+'.vector_notes.txt','dmft2.def','reference.json']:(central/name).write_bytes(('keep '+name).encode())
    return work,central,status


class CleanupTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.root=Path(self.tmp.name).resolve()/'case';self.root.mkdir();self.work,self.central,self.status=fixture(self.root)
    def tearDown(self):self.tmp.cleanup()
    def call(self,status=None):return cleanup.cleanup_response('FeSe',directory=self.root,status=status)
    def save_status(self):
        js(self.root/'FeSe.stress_response.status.json',self.status)
        # Fixtures using this helper represent a new successful publication
        # followed by mixer, unless a test explicitly makes scfm stale/missing.
        (self.root/'FeSe.scfm').write_text(':DIS 1.e-7\n:FGL001: 1.ATOM .1 .2 .3 total forces\n')
    def rewrite_reports(self,change):
        for field in ['report','force_report']:
            p=Path(self.status[field]);d=json.loads(p.read_text());change(d);js(p,d);self.status[field+'_sha256']=cleanup._sha(p)
        self.save_status()

    def test_success_generic_case_preserves_parent_inputs_and_metadata(self):
        kept=[self.root/'FeSe.vector',self.root/'FeSe.clmsum',self.central/'response.meta',self.central/'soc.geometry',self.central/'potential_core.npz',self.central/'unknown.bin',self.central/'FeSe.vector_notes.txt',self.central/'dmft2.def',self.central/'reference.json']
        before={p:p.read_bytes() for p in kept};result=self.call()
        self.assertEqual(result['status'],'cleaned');self.assertEqual(result['removed_files'],9)
        for p,data in before.items():self.assertEqual(p.read_bytes(),data)
        manifest=json.loads((self.work/cleanup.MANIFEST).read_text());self.assertEqual(len(manifest['files']),9)
        self.assertTrue(all(len(x['sha256'])==64 and x['bytes']>0 for x in manifest['files']))
        self.assertTrue(all(not (self.work/x['path']).exists() for x in manifest['files']))

    def test_matched_force_extract_uses_shared_adjoint(self):
        forces = {"case": "FeSe", "force_mRy_Bohr": [[1, 0, 0]]}
        primary = json.loads(Path(self.status["report"]).read_text())
        primary["atomic_forces"] = forces
        self.status.update(requested_mode="STRFT", stress_applied=True)
        with (self.root/"FeSe.scf").open("a") as scf:
            scf.write(":STRRESP_BEGIN: ref-current physical stress\n")
        def publish(force_data):
            for field, report in (("report", primary), ("force_report", force_data)):
                path = Path(self.status[field])
                js(path, report)
                self.status[field + "_sha256"] = cleanup._sha(path)
            self.save_status()
        publish(dict(forces, force_mRy_Bohr=[[2, 0, 0]]))
        with self.assertRaisesRegex(cleanup.CleanupError, "force extract"):
            self.call()
        primary["adjoint"]["full_frequency_check"] = False
        publish(forces)
        with self.assertRaisesRegex(cleanup.CleanupError, "full-frequency"):
            self.call()
        primary["adjoint"]["full_frequency_check"] = True
        publish(forces)
        self.assertEqual(self.call()["status"], "cleaned")
        self.assertEqual(cleanup.cleanup_parent_vectors("FeSe", self.root)["removed_files"], 1)

    def test_site_symmetry_proof_requires_all_zero_forces(self):
        force = dict(case="FeSe", components=[], source_method="site_symmetry",
                     force_mRy_Bohr=[[0, 0, 0.1]])
        sf, ff = Path(self.status["report"]), Path(self.status["force_report"])
        js(sf, dict(symmetry_fixed=True, converged=True))
        self.status["report_sha256"] = cleanup._sha(sf)
        def publish():
            js(ff, force)
            self.status["force_report_sha256"] = cleanup._sha(ff)
            self.save_status()
        publish()
        with self.assertRaisesRegex(cleanup.CleanupError, "symmetry-fixed force"):
            self.call()
        force["force_mRy_Bohr"][0][2] = 0.0
        publish()
        self.assertEqual(self.call()["status"], "cleaned")

    def test_cleanup_cannot_unlink_vectors_during_next_native_measurement(self):
        import fcntl
        with (self.root/".FeSe.dmft2-response.lock").open("a+") as active:
            fcntl.flock(active, fcntl.LOCK_EX)
            with self.assertRaisesRegex(cleanup.CleanupError, "using this calculation"):
                cleanup.cleanup_parent_vectors("FeSe", self.root)
            self.assertTrue((self.root/"FeSe.vector").is_file())

    def test_completed_cleanup_survives_native_driver_removing_empty_error_files(self):
        sentinel = self.root/"mixer.error"
        sentinel.touch()
        self.call()
        cleanup.cleanup_parent_vectors("FeSe", self.root)
        sentinel.unlink()
        self.assertEqual(self.call()["status"], "already_cleaned")
        self.assertEqual(cleanup.cleanup_parent_vectors("FeSe", self.root)["status"], "already_cleaned")
        sentinel.write_text("native failure")
        with self.assertRaisesRegex(cleanup.CleanupError, "error file"):
            self.call()

    def test_potential_exports_removed_only_inside_central(self):
        (self.central/"xc_points_0001.bin").write_bytes(b"quadrature")
        preserved = self.work/"reference/xc_points_0001.bin"
        preserved.parent.mkdir()
        preserved.write_bytes(b"retained reference")
        self.assertEqual(self.call()["removed_files"], 10)
        self.assertTrue(preserved.is_file())

    def test_workspace_reuse_is_owned_and_locked(self):
        base = self.work.parent
        work = cleanup.prepare_workspace("FeSe", self.root, {}, "first")
        self.assertEqual(work, base/"current")
        (work/"central").mkdir()
        other = self.root/"FeSe.clmsum"
        (work/"central"/"external").symlink_to(other)
        (work/"central"/"obsolete").write_text("old state")
        (work/"response.log").write_text("previous failure")
        sentinel = base/"older"/"note"
        sentinel.parent.mkdir()
        sentinel.write_text("history")
        with cleanup._lock(work), self.assertRaisesRegex(cleanup.CleanupError, "in use"):
            cleanup.prepare_workspace("FeSe", self.root, {}, "second")
        self.assertEqual(cleanup.prepare_workspace("FeSe", self.root, {}, "second"), work)
        self.assertFalse((work/"central").exists())
        self.assertFalse((work/"response.log").exists())
        self.assertEqual(json.loads((work/cleanup.OWNER).read_text())["run_id"], "second")
        self.assertTrue(other.is_file() and sentinel.is_file())
        self.status.update(workspace=str(work), run_id="first")
        self.save_status()
        with self.assertRaisesRegex(cleanup.CleanupError, "different run"):
            self.call()
        self.assertEqual(cleanup.prepare_workspace("FeSe", self.root,
                         {"keep_temporary_files": True}, "debug"), base/"debug")

    def test_workspace_rejects_unowned_data_and_isolates_shared_scratch(self):
        work = self.work.parent/"current"
        work.mkdir()
        (work/"central").write_text("user file")
        with self.assertRaisesRegex(cleanup.CleanupError, "unowned"):
            cleanup.prepare_workspace("FeSe", self.root, {}, "first")
        self.assertEqual((work/"central").read_text(), "user file")
        config = {"workspace_root": str(self.root.parent/"scratch")}
        other = self.root.parent/"second_case"
        other.mkdir()
        self.assertNotEqual(cleanup.prepare_workspace("FeSe", self.root, config, "first"),
                            cleanup.prepare_workspace("FeSe", other, config, "other"))

    def test_returned_case_with_changed_structure_starts_a_fresh_generation(self):
        for dft in (False, True):
            with self.subTest(dft=dft):
                old = self.root / ('dft' if dft else 'dmft')
                old.mkdir()
                work = cleanup.prepare_workspace('FeSe', old, {}, 'first', dft=dft)
                (work/'central').mkdir()
                (work/'central'/'bands').write_text('first solve')
                returned = old.with_name(old.name+'-returned')
                shutil.copytree(old, returned)
                (returned/'FeSe.struct').write_text('new relaxed geometry')
                copied = returned/work.relative_to(old)
                with cleanup._lock(copied), self.assertRaisesRegex(cleanup.CleanupError, 'in use'):
                    cleanup.prepare_workspace('FeSe', returned, {}, 'second', dft=dft)
                self.assertEqual(cleanup.prepare_workspace('FeSe', returned, {}, 'second', dft=dft), copied)
                self.assertTrue((work/'central'/'bands').is_file())
                self.assertFalse((copied/'central').exists())
                self.assertEqual(list(copied.parent.iterdir()), [copied])
                cleanup.verify_workspace_generation('FeSe', returned, dict(workspace=str(copied), run_id='second'))
                with self.assertRaises(cleanup.CleanupError):
                    cleanup.verify_workspace_generation('FeSe', returned, dict(workspace=str(copied), run_id='first'))

    def test_existing_sge_case_checked_against_local_snapshot(self):
        work = self.work.parent/'current'
        reference = work/'reference'
        reference.mkdir(parents=True)
        old = Path('/mnt/b34/123haule')
        old_work = old/self.work.parent.name/'current'
        owner = dict(schema=1, case='FeSe', directory=str(old), workspace=str(old_work), run_id='first')
        js(work/cleanup.OWNER, owner)
        js(work/'prepare.json', dict(case='FeSe', reference=str(old_work/'reference')))
        live, saved = self.root/'FeSe.struct', reference/'FeSe.struct'
        live.write_text('relocated structure')
        saved.write_text('different structure')
        with self.assertRaisesRegex(cleanup.CleanupError, 'another calculation'):
            cleanup.prepare_workspace('FeSe', self.root, {}, 'second')
        saved.unlink()
        saved.symlink_to(live)
        with self.assertRaises(cleanup.CleanupError):
            cleanup.prepare_workspace('FeSe', self.root, {}, 'second')
        saved.unlink()
        saved.write_bytes(live.read_bytes())
        for changes in (dict(case='MnO'), dict(workspace='/elsewhere/current'),
                        dict(workspace=str(old/'FeSe.dft_response_runs'/'current'))):
            js(work/cleanup.OWNER, dict(owner, **changes))
            with self.assertRaisesRegex(cleanup.CleanupError, 'another calculation'):
                cleanup.prepare_workspace('FeSe', self.root, {}, 'second')
            self.assertTrue(saved.is_file())
        js(work/cleanup.OWNER, owner)
        cleanup.prepare_workspace('FeSe', self.root, {}, 'second')
        self.assertFalse(reference.exists())
        self.assertEqual(json.loads((work/cleanup.OWNER).read_text()),
                         json.loads((self.root/'FeSe.response_owner.json').read_text()))

    def test_different_or_missing_case_receipt_cannot_claim_returned_workspace(self):
        other = self.root.parent/'elsewhere'
        other.mkdir()
        first = cleanup.prepare_workspace('FeSe', other, {}, 'original')
        copied = self.work.parent/'current'
        shutil.copytree(first, copied)
        (copied/'response.log').write_text('keep')
        for receipt in (None, dict(run_id='wrong')):
            if receipt is not None:
                js(self.root/'FeSe.response_owner.json', receipt)
            with self.assertRaisesRegex(cleanup.CleanupError, 'another calculation'):
                cleanup.prepare_workspace('FeSe', self.root, {}, 'second')
        self.assertTrue((copied/'response.log').is_file())

    def test_external_scratch_never_adopts_a_moved_owner(self):
        config = {'workspace_root': str(self.root.parent/'shared')}
        work = cleanup.prepare_workspace('FeSe', self.root, config, 'first')
        marker = work/cleanup.OWNER
        old = Path('/mnt/b34/123haule')
        js(marker, dict(schema=1, case='FeSe', directory=str(old),
                        workspace=str(old/'FeSe.response_runs/current'), run_id='first'))
        (work/'response.log').write_text('keep')
        with self.assertRaisesRegex(cleanup.CleanupError, 'another calculation'):
            cleanup.prepare_workspace('FeSe', self.root, config, 'second')
        self.assertTrue((work/'response.log').is_file())

    def test_no_status_or_unapplied_native_returns_skip(self):
        p=self.root/'FeSe.stress_response.status.json';p.unlink();self.assertEqual(self.call()['reason'],'no_response_status')
        self.status['force_applied']=False;self.save_status();self.assertEqual(self.call()['reason'],'response_not_applied')
        self.assertTrue((self.central/'FeSe.vector').exists())

    def test_failed_applied_status_is_refused_without_deletion(self):
        self.status['status']='failed';self.save_status()
        with self.assertRaises(cleanup.CleanupError):self.call()
        self.assertTrue((self.central/'FeSe.vector').exists())

    def test_keep_option_preserves_everything(self):
        self.status['keep_temporary_files']=True;self.save_status();self.assertEqual(self.call()['reason'],'keep_temporary_files')
        self.assertTrue((self.central/'response.spin').exists());self.assertFalse((self.work/cleanup.MANIFEST).exists())

    def test_keep_option_requires_real_boolean(self):
        self.status['keep_temporary_files']='false';self.save_status()
        with self.assertRaises(cleanup.CleanupError):self.call()

    def test_parent_density_may_change_after_publication(self):
        (self.root/'FeSe.clmsum').write_bytes(b'NEW density after successful mixer')
        self.assertEqual(self.call()['status'],'cleaned')
        self.assertEqual((self.root/'FeSe.clmsum').read_bytes(),b'NEW density after successful mixer')

    def test_report_hash_mismatch_refuses_before_deletion(self):
        Path(self.status['force_report']).write_text('{}')
        with self.assertRaises(cleanup.CleanupError):self.call()
        self.assertTrue((self.central/'native.k00000001.bin').exists())

    def test_missing_adjoint_is_refused_for_screened_FORT(self):
        self.rewrite_reports(lambda d:d.pop('adjoint'))
        with self.assertRaisesRegex(cleanup.CleanupError,'missing its adjoint'):self.call()
        self.assertTrue((self.central/'FeSe.vector').exists())

    def test_full_frequency_failure_refuses_with_valid_hashes(self):
        self.rewrite_reports(lambda d:d['adjoint'].update(full_frequency_check=False))
        with self.assertRaisesRegex(cleanup.CleanupError,'full-frequency'):self.call()
        self.assertTrue((self.central/'FeSe.vector').exists())

    def test_FOR_explicit_operator_can_legitimately_lack_adjoint(self):
        self.status['requested_mode']='FOR';self.save_status();self.rewrite_reports(lambda d:d.pop('adjoint'))
        self.assertEqual(self.call()['status'],'cleaned')

    def test_publication_marker_or_case_mismatch_refuses(self):
        (self.root/'FeSe.scf').write_text(':FORRESP_BEGIN: old-ref result\n')
        with self.assertRaises(cleanup.CleanupError):self.call()
        (self.root/'FeSe.scf').write_text(':FORRESP_BEGIN: ref-current result\n')
        self.rewrite_reports(lambda d:d.update(case='Ce'))
        with self.assertRaises(cleanup.CleanupError):self.call()

    def test_older_run_and_EOS_archives_remain_untouched(self):
        paths=[self.root/'FeSe.response_runs/previous-failed/central/FeSe.vector',self.root/'EOS_archive/current-run/FeSe.vector',self.work/'eos_archive/FeSe.vector']
        for p in paths:p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(b'archive evidence')
        self.call();self.assertTrue(all(p.read_bytes()==b'archive evidence' for p in paths))

    def test_external_symlink_and_hardlink_are_preserved(self):
        outside=self.root.parent/'outside';outside.mkdir();original=outside/'source';original.write_bytes(b'external data')
        (self.central/'native.k00000099.bin').symlink_to(original)
        (self.central/'external_directory').symlink_to(outside,target_is_directory=True)
        os.link(original,self.central/'native.k00000098.bin')
        self.call();self.assertEqual(original.read_bytes(),b'external data')
        self.assertTrue((self.central/'native.k00000099.bin').is_symlink());self.assertTrue((self.central/'external_directory').is_symlink())
        self.assertTrue((self.central/'native.k00000098.bin').exists())

    def test_another_run_id_or_external_report_is_refused(self):
        self.status['run_id']='previous-failed';self.save_status()
        with self.assertRaises(cleanup.CleanupError):self.call()
        self.status['run_id']=self.work.name
        outside=self.root.parent/'report.json';js(outside,dict(converged=True))
        self.status['force_report']=str(outside);self.status['force_report_sha256']=cleanup._sha(outside);self.save_status()
        with self.assertRaises(cleanup.CleanupError):self.call()

    def test_archived_case_status_cannot_cleanup_original_calculation(self):
        archive=self.root.parent/'EOS_archive';archive.mkdir()
        js(archive/'FeSe.stress_response.status.json',self.status);(archive/'FeSe.scf').write_text((self.root/'FeSe.scf').read_text())
        with self.assertRaises(cleanup.CleanupError):cleanup.cleanup_response('FeSe',directory=archive)
        self.assertTrue((self.central/'FeSe.vector').exists())

    def test_supplemental_status_must_match_persisted_publication(self):
        supplied=dict(self.status,reference_id='different')
        with self.assertRaises(cleanup.CleanupError):self.call(supplied)

    def test_idempotence_preserves_first_hash_inventory(self):
        self.call();p=self.work/cleanup.MANIFEST;old=p.read_bytes()
        self.assertEqual(self.call()['status'],'already_cleaned');self.assertEqual(p.read_bytes(),old)

    def test_stress_only_publication_is_supported(self):
        self.status.update(force_applied=False,stress_applied=True,requested_mode='STRT');self.save_status()
        (self.root/'FeSe.scf').write_text(':STRRESP_BEGIN: ref-current complete response\n')
        self.assertEqual(self.call()['status'],'cleaned')

    def test_nonempty_mixer_error_preserves_every_regenerable_file(self):
        (self.root/'mixer.error').write_text('mixer failed')
        with self.assertRaisesRegex(cleanup.CleanupError,'error file'):self.call()
        self.assertTrue((self.central/'FeSe.vector').exists())
        self.assertFalse((self.work/cleanup.MANIFEST).exists())

    def test_stale_or_missing_scfm_preserves_every_regenerable_file(self):
        p=self.root/'FeSe.scfm';publication=(self.root/'FeSe.stress_response.status.json').stat().st_mtime_ns
        os.utime(p,ns=(publication-1000000000,publication-1000000000))
        with self.assertRaisesRegex(cleanup.CleanupError,'predates'):self.call()
        self.assertTrue((self.central/'FeSe.vector').exists())
        p.unlink()
        with self.assertRaises(cleanup.CleanupError):self.call()
        self.assertTrue((self.central/'FeSe.vector').exists())

    def test_fresh_but_empty_mixer_output_is_not_success_evidence(self):
        (self.root/'FeSe.scfm').write_text('old header only\n')
        with self.assertRaisesRegex(cleanup.CleanupError,'no charge/force/stress'):self.call()
        self.assertTrue((self.central/'FeSe.vector').exists())

    def test_empty_native_error_files_do_not_prevent_cleanup(self):
        (self.root/'mixer.error').write_bytes(b'')
        self.assertEqual(self.call()['status'],'cleaned')

if __name__=='__main__':unittest.main(verbosity=2)
