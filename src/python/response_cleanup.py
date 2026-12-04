"""Prune regenerable response data only after successful SCF publication.

Call cleanup_response at the end of the successful final-response driver,
after mixer/scfm succeeds. cleanup_response prunes only the response
workspace; cleanup_parent_vectors removes regenerable scalar/SOC case vectors.
Neither changes density, Sigma, input/report files, other runs, or global scratch.
Set keep_temporary_files=true in case.stress_response.json to retain native
exports for diagnostics. Reports, logs, inputs and a deletion inventory survive
normal cleanup. Errors propagate so the caller can issue a nonfatal warning.
"""
from contextlib import contextmanager
import fcntl
import hashlib
import json
import math
import os
from pathlib import Path, PurePosixPath
import re
import shutil
import stat
import tempfile
import time

SCHEMA = 2
MANIFEST = 'response_cleanup.json'
RESULT = 'response_cleanup_result.json'

class CleanupError(RuntimeError):
    """Cleanup refused or could not complete; calculation output remains valid."""


def _require(value, message):
    if not value:
        raise CleanupError(message)


def _sha(path):
    fd = os.open(str(path), os.O_RDONLY | getattr(os, 'O_NOFOLLOW', 0))
    try:
        _require(stat.S_ISREG(os.fstat(fd).st_mode), 'not a regular file: '+str(path))
        h = hashlib.sha256()
        with os.fdopen(fd, 'rb', closefd=False) as stream:
            for block in iter(lambda: stream.read(8*1024*1024), b''):
                h.update(block)
        return h.hexdigest()
    finally:
        os.close(fd)


def _atomic(path, value):
    fd, name = tempfile.mkstemp(prefix='.'+path.name+'.', dir=str(path.parent))
    try:
        with os.fdopen(fd, 'w') as out:
            json.dump(value, out, sort_keys=True, separators=(',', ':'))
            out.write('\n'); out.flush(); os.fsync(out.fileno())
        os.chmod(name, 0o600)
        os.replace(name, path)
    finally:
        if os.path.exists(name): os.unlink(name)


def _regular(path):
    _require(not path.is_symlink() and path.is_file(), 'required regular file missing or symlinked: '+str(path))
    return path


def _inside(workspace, path):
    """Accept only canonical paths physically inside the one verified run."""
    p = Path(path)
    _require(p.is_absolute(), 'response path is not absolute')
    try: rel = p.relative_to(workspace)
    except ValueError: raise CleanupError('response path is outside its current workspace')
    _require(rel.parts and all(x not in ('..', '.') for x in rel.parts), 'unsafe response path')
    current = workspace
    for part in rel.parts:
        current = current/part
        _require(not current.is_symlink(), 'symlink in required response path: '+str(current))
    _require(current.resolve(strict=True).is_relative_to(workspace), 'response path escaped workspace')
    return _regular(current)


def _finite(x):
    return type(x) in (int, float) and math.isfinite(x)


def verify_physical_report(report, case, requires_adjoint=False):
    _require(report.get('converged') is True and not report.get('diagnostic_only', False), 'report is not a converged physical result')
    _require(report.get('case', case)==case, 'response report belongs to another case')
    if requires_adjoint:
        _require(isinstance(report.get('adjoint'),dict), 'screened analytic response is missing its adjoint')
    if 'adjoint' in report and report['adjoint'] is not None:
        adj = report['adjoint']
        _require(isinstance(adj, dict) and adj.get('converged') is True, 'adjoint did not converge')
        _require(adj.get('full_frequency_check') is True, 'adjoint full-frequency verification missing')
        residual, threshold = adj.get('residual_norm'), adj.get('threshold')
        _require(_finite(residual) and _finite(threshold) and threshold>0 and 0<=residual<=threshold, 'adjoint residual failed its threshold')


OWNER = '.response-workspace.json'

def _workspace_owner(workspace, case, directory, schema=1):
    return dict(schema=schema, case=case, directory=str(directory), workspace=str(workspace))


def _returned_workspace(stored, case, directory, work, receipt):
    """Check a staged copy using local evidence. Never open the recorded old path."""
    old_dir = stored.get('directory')
    if not isinstance(old_dir, str):
        return False
    old = Path(old_dir)
    if not old.is_absolute() or '..' in old.parts or str(old) != old_dir:
        return False
    expected = _workspace_owner(old / work.parent.name / 'current', case, old, stored['schema'])
    generation = stored.get('run_id')
    if (not isinstance(generation, str) or not re.fullmatch(r'[A-Za-z0-9_-][A-Za-z0-9_.-]*', generation)
            or stored != dict(expected, run_id=generation)):
        return False
    if receipt.exists() or receipt.is_symlink():
        return json.loads(_regular(receipt).read_text()) == stored
    if stored['schema'] != 1:
        return False
    # Older jobs have only the in-workspace marker. Verify their returned
    # structure against the case before recycling any of the generated files.
    reference = work / 'reference'
    live = directory / (case + '.struct')
    saved = reference / live.name
    preparation = work / 'prepare.json'
    if preparation.exists() or preparation.is_symlink():
        config = json.loads(_regular(preparation).read_text())
        if config.get('case') != case or config.get('reference') != str(Path(expected['workspace']) / 'reference'):
            return False
    return (not reference.is_symlink() and reference.is_dir()
            and all(not p.is_symlink() and p.is_file() and p.stat().st_size for p in (live, saved))
            and _sha(live) == _sha(saved))


def prepare_workspace(case, directory, config, run_id, *, dft=False):
    """Called with the case response lock held. Start a new scratch generation."""
    directory = Path(directory).resolve(strict=True)
    _require(isinstance(run_id, str) and re.fullmatch(r'[A-Za-z0-9_-][A-Za-z0-9_.-]*', run_id),
             'invalid response run id')
    default = directory / (case + ('.dft_response_runs' if dft else '.response_runs'))
    base = Path(config.get('workspace_root', default)).expanduser().resolve()
    base.mkdir(parents=True, exist_ok=True)
    if config.get('keep_temporary_files', False):
        work = base / run_id
        work.mkdir()
        return work
    if base != default:
        # A cluster scratch root can be shared by multiple copies of the same case.
        key = hashlib.sha256(os.fsencode(directory)).hexdigest()[:16]
        base = base / (case + '-' + key)
        base.mkdir(exist_ok=True)
    work = base / 'current'
    work.mkdir(exist_ok=True)
    _require(work.resolve(strict=True) == work and work.is_dir() and
             not directory.is_relative_to(work), 'unsafe response workspace')
    local = work == default / 'current' and work.parent.parent == directory
    receipt = directory / (case + ('.dft_response_owner.json' if dft else '.response_owner.json'))
    with _lock(work):
        marker = work / OWNER
        if marker.exists() or marker.is_symlink():
            stored = json.loads(_regular(marker).read_text())
            _require(isinstance(stored, dict) and stored.get('schema') in ((1, 2) if local else (1,)),
                     'invalid response workspace ownership record')
            owner = _workspace_owner(work, case, directory, stored['schema'])
            if not all(stored.get(k) == v for k, v in owner.items()):
                _require(local and _returned_workspace(stored, case, directory, work, receipt),
                         f'response workspace belongs to another calculation: recorded {stored.get("workspace")!r}, current {str(work)!r}')
            # Only these top-level entries are produced by the response drivers.
            # Never recurse through a symlink or into a sibling run/archive.
            for name in ('reference', 'central', 'total_stress', 'total_force',
                         'force_sources', 'screening', 'soc_forward', 'reference.json', 'prepare.json',
                         'config.json', 'preparation.json', 'prepare.log', 'response.log',
                         'outputdmf2_response.txt', *(['comparison.json'] if dft else []),
                         MANIFEST, RESULT, 'parent_vector_cleanup.json',
                         'parent_vector_cleanup_result.json'):
                path = work / name
                if path.is_symlink() or path.is_file():
                    path.unlink()
                elif path.is_dir():
                    shutil.rmtree(path)
        else:
            _require(not any(work.iterdir()), 'refusing to reuse an unowned response workspace')
        generation = dict(_workspace_owner(work, case, directory, 2 if local else 1), run_id=run_id)
        _atomic(marker, generation)
        if local:
            # A copy in the case lets a later staged job prove its identity
            # even after relaxation updates the charge and atomic positions.
            _atomic(receipt, generation)
    return work


def verify_workspace_generation(case, directory, status):
    """A reused path is valid only for the recorded case and measurement."""
    workspace = Path(status.get('workspace') or '')
    if workspace.name == 'current':
        _require(workspace.is_absolute() and workspace.resolve(strict=True) == workspace,
                 'unsafe response workspace')
        owner = json.loads(_regular(workspace / OWNER).read_text())
        directory = Path(directory).resolve(strict=True)
        schema = owner.get('schema')
        _require(schema in (1, 2) and owner == dict(_workspace_owner(workspace, case, directory, schema),
                                                   run_id=status.get('run_id')),
                 'workspace belongs to a different run or calculation')


def _guard(case, directory, status, status_path):
    _require(status.get('status')=='complete' and status.get('converged') is True, 'response is not complete/converged')
    run_id = status.get('run_id')
    _require(isinstance(run_id, str) and re.fullmatch(r'[A-Za-z0-9_.-]+', run_id), 'invalid response run id')
    raw = Path(status.get('workspace', ''))
    _require(raw.is_absolute() and raw.name in {run_id, 'current'} and not raw.is_symlink(), 'workspace does not identify this run')
    _require(raw.resolve(strict=True)==raw and raw.is_dir(), 'workspace is not canonical or does not exist')
    workspace = raw
    verify_workspace_generation(case, directory, status)
    _require(workspace!=directory and not directory.is_relative_to(workspace), 'response workspace contains parent calculation')
    reference = status.get('reference_id')
    _require(isinstance(reference, str) and bool(reference) and '\n' not in reference, 'missing publication reference id')
    published = Path(status.get('published_scf', ''))
    expected = directory/(case+'.scf')
    _regular(expected)
    _require(published.is_absolute() and published==expected and not published.is_symlink(), 'published SCF does not belong to this calculation')
    text = published.read_text()
    witnesses = {str(published):_sha(published)}
    _regular(status_path)
    _require(json.loads(status_path.read_text())==status, 'response status changed')
    witnesses[str(status_path)] = _sha(status_path)
    # Native AStep can report an error without raising. Independently require
    # clean native error files and newly written mixer output before pruning.
    for error in directory.glob('*.error*'):
        _require(not error.is_symlink() and error.is_file() and error.stat().st_size==0,
                 'nonempty or unsafe native error file: '+str(error))
        witnesses[str(error)] = _sha(error)
    scfm = _regular(directory/(case+'.scfm'))
    _require(scfm.stat().st_mtime_ns>=status_path.stat().st_mtime_ns,
             'mixer output predates response publication')
    mixed = scfm.read_text()
    charge = re.search(r'^:DIS(?:\s|:)',mixed,re.M) is not None
    force = status.get('force_applied') is True and re.search(r'^:FGL\d{3}:',mixed,re.M) is not None
    stress = status.get('stress_applied') is True and re.search(r'^:(?:STR(?:ESS)?\d{3}:|STR_(?:TOTAL|VAL|CORE|DENS)\d{3}:)',mixed,re.M) is not None
    _require(charge or force or stress, 'fresh mixer output has no charge/force/stress record')
    witnesses[str(scfm)] = _sha(scfm)
    applied = []
    requires_adjoint=status.get('backend')=='analytic' and status.get('requested_mode') in {'FORT','STRT','STRFT'}
    if status.get('stress_applied') is True: applied.append(('stress','report'))
    if status.get('force_applied') is True: applied.append(('force','force_report'))
    _require(applied, 'response has not been applied')
    for kind, field in applied:
        marker = (':STRRESP_BEGIN: ' if kind=='stress' else ':FORRESP_BEGIN: ')+reference+' '
        _require(marker in text, 'published SCF lacks this response marker: '+kind)
        _require(status.get(field), 'published SCF is missing its response report')
    reports = {}
    for field in ('report', 'force_report'):
        if status.get(field):
            path = _inside(workspace, status[field])
            checksum = status.get(field + '_sha256')
            _require(_sha(path) == checksum, 'response report checksum mismatch')
            reports[field] = json.loads(path.read_text())
            witnesses[str(path)] = checksum
    primary = reports.get('report', reports.get('force_report', {}))
    forces = reports.get('force_report')
    # A force extract from the same solve inherits its parent's verified
    # residual. Bind it to the exact force data before accepting that evidence.
    symmetry_only = primary.get('symmetry_fixed') is True and status.get('requested_mode') in {'FOR','FORT'}
    verify_physical_report(primary, case, requires_adjoint and not symmetry_only)
    if forces is not None:
        _require(forces.get('case', case) == case and forces.get('converged', True) is True
                 and not forces.get('diagnostic_only', False),
                 'invalid force report for this calculation')
        if 'atomic_forces' in primary:
            _require(forces == primary['atomic_forces'], 'force extract differs from verified shared solve')
        elif forces.get('source_method') == 'site_symmetry':
            vectors = forces.get('force_mRy_Bohr')
            _require(forces.get('case') == case and forces.get('components') == [] and
                     isinstance(vectors, list) and vectors and all(
                         isinstance(row, list) and len(row) == 3 and
                         all(_finite(v) and v == 0 for v in row) for row in vectors),
                     'invalid symmetry-fixed force report')
        elif primary.get('derived_force_sha256') and not symmetry_only:
            _require(primary['derived_force_sha256'] == status['force_report_sha256'],
                     'force output differs from the verified solve')
        else:
            verify_physical_report(forces, case, requires_adjoint)
    if symmetry_only:
        _require(forces and forces.get('source_method') == 'site_symmetry',
                 'symmetry-fixed solve is missing its symmetry force output')
    status_sha = hashlib.sha256(json.dumps(status,sort_keys=True,separators=(',',':')).encode()).hexdigest()
    return workspace, dict(run_id=run_id,reference_id=reference,status_sha256=status_sha,witnesses=witnesses)


def _same_completed_publication(previous, current, directory):
    if previous == current:
        return True
    if not isinstance(previous, dict):
        return False
    # run_dmft removes empty *.error* sentinels on exit. Only a completed
    # cleanup may tolerate those disappearing. Every active deletion still
    # checks its live witnesses and any nonempty native error refuses cleanup.
    old_files = dict(previous.get('witnesses', {}))
    for name in old_files.keys() - current['witnesses'].keys():
        path = Path(name)
        if (path.parent == directory and path.match('*.error*') and
                old_files[name] == hashlib.sha256(b'').hexdigest() and
                not path.exists() and not path.is_symlink()):
            old_files.pop(name)
    return dict(previous, witnesses=old_files) == current


def _relative(value):
    p = PurePosixPath(value)
    _require(not p.is_absolute() and p.parts and all(x not in ('..','.') for x in p.parts) and str(p)==value, 'unsafe inventory path')
    return p


def _group(case, relative):
    rel = _relative(relative)
    # Explicit archival subtrees are never data caches, even inside one run.
    if any(x.lower() in {'eos','eos_archive','eos_archives','archive','archives','fort_tmp'} or x.lower().startswith('eos_archive') for x in rel.parts[:-1]):
        return None
    name = rel.name
    if rel.parent == PurePosixPath('central') and re.fullmatch(
            r'(?:xc_native|core_native|xc_(?:geometry|points)_\d{4})\.bin', name):
        return 'native_potential_and_core'
    patterns = [
        (r'native\.k\d{8}\.bin(?:\.gz)?', 'native_basis_overlap'),
        (r'native\.ham\.k\d{8}\.bin(?:\.gz)?', 'native_hamiltonian'),
        (r'response(?:_dn)?\.k\d{8}\.bin(?:\.gz)?', 'response_states'),
        (r'response(?:_dn)?\.operator\.k\d{8}\.bin(?:\.gz)?', 'response_operator_states'),
        (r'response(?:_dn)?\.spin(?:\.gz)?', 'spin_export'),
        (re.escape(case)+r'\.vector(?:so(?:dn|up)?|dn|up)?(?:_\d+)?(?:\.gz)?', 'workspace_vectors'),
    ]
    for pattern,group in patterns:
        if re.fullmatch(pattern,name): return group
    return None


def _inventory(workspace, case, *, include_potential=True):
    files=[];preserved=dict(unknown_files=0,symlinks=0,hardlinks=0,nonregular=0)
    for directory,dirs,names in os.walk(workspace,followlinks=False):
        here=Path(directory)
        for name in list(dirs):
            p=here/name
            if p.is_symlink():preserved['symlinks']+=1;dirs.remove(name)
            elif name.lower() in {'eos','eos_archive','eos_archives','archive','archives','fort_tmp'} or name.lower().startswith('eos_archive'):
                dirs.remove(name)
        for name in names:
            p=here/name;rel=str(p.relative_to(workspace));s=p.lstat()
            if stat.S_ISLNK(s.st_mode):preserved['symlinks']+=1;continue
            if not stat.S_ISREG(s.st_mode):preserved['nonregular']+=1;continue
            if s.st_nlink!=1:preserved['hardlinks']+=1;continue
            group=_group(case,rel)
            if group is None or (group == 'native_potential_and_core' and not include_potential):
                preserved['unknown_files']+=1;continue
            files.append(dict(path=rel,bytes=s.st_size,sha256=_sha(p),group=group,device=s.st_dev,inode=s.st_ino,mtime_ns=s.st_mtime_ns))
    files.sort(key=lambda x:(-x['bytes'],x['path']))
    return files,preserved


@contextmanager
def _lock(workspace):
    if workspace.name == 'current':
        # Lock the stable directory inode. The OS releases this lock even if
        # a cleanup or a writer is interrupted between two generations.
        fd = os.open(workspace, os.O_RDONLY | os.O_DIRECTORY | os.O_NOFOLLOW)
        try:
            try:
                fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError as exc:
                raise CleanupError('response workspace is in use') from exc
            yield
        finally:
            os.close(fd)
        return
    path=workspace/'.response_cleanup.lock'
    try:fd=os.open(str(path),os.O_CREAT|os.O_EXCL|os.O_WRONLY|getattr(os,'O_NOFOLLOW',0),0o600)
    except FileExistsError:raise CleanupError('another cleanup lock exists; manual inspection required')
    try:os.close(fd);yield
    finally:path.unlink()


@contextmanager
def _published_workspace(case, directory, status, status_path):
    # dmft2 reads the parent vectors before it prepares the next workspace.
    # Take the same case lock first, so a delayed cleanup cannot unlink a
    # vector while another dmft2 measurement is opening it.
    lock = directory / ('.' + case + '.dmft2-response.lock')
    fd = os.open(lock, os.O_CREAT | os.O_RDWR | os.O_NOFOLLOW, 0o600)
    try:
        try:
            fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as exc:
            raise CleanupError('another response is using this calculation') from exc
        workspace, guard = _guard(case, directory, status, status_path)
        with _lock(workspace):
            yield workspace, guard
    finally:
        os.close(fd)


@contextmanager
def _parent_fd(workspace,relative):
    parts=_relative(relative).parts
    fd=os.open(str(workspace),os.O_RDONLY|os.O_DIRECTORY|getattr(os,'O_NOFOLLOW',0))
    try:
        for part in parts[:-1]:
            nxt=os.open(part,os.O_RDONLY|os.O_DIRECTORY|getattr(os,'O_NOFOLLOW',0),dir_fd=fd);os.close(fd);fd=nxt
        yield fd,parts[-1]
    finally:os.close(fd)


def _same_file(s,item):
    return stat.S_ISREG(s.st_mode) and s.st_nlink==1 and (s.st_dev,s.st_ino,s.st_size,s.st_mtime_ns)==(item['device'],item['inode'],item['bytes'],item['mtime_ns'])


def cleanup_response(case, directory='.', status=None):
    """Remove only regenerable files in one successfully published response run.

    Returns a small result/skip dictionary. On safety or storage failures raises
    CleanupError/OSError; callers should warn and retain the valid calculation.
    A missing/unapplied response is ordinary workflow and simply returns skip.
    """
    _require(isinstance(case,str) and bool(case) and case not in {'.','..'} and Path(case).name==case and '/' not in case and '\\' not in case, 'invalid case name')
    directory=Path(directory).expanduser().resolve(strict=True)
    status_path=directory/(case+'.stress_response.status.json')
    if status is None:
        if not status_path.exists(): return dict(status='skipped',reason='no_response_status')
        status=json.loads(_regular(status_path).read_text())
    _require(isinstance(status,dict), 'response status must be an object')
    keep=status.get('keep_temporary_files',False)
    _require(type(keep) is bool, 'keep_temporary_files must be a boolean')
    if keep:return dict(status='skipped',reason='keep_temporary_files')
    if not (status.get('force_applied') is True or status.get('stress_applied') is True):
        return dict(status='skipped',reason='response_not_applied')
    with _published_workspace(case, directory, status, status_path) as (workspace, guard):
        manifest_path=workspace/MANIFEST;result_path=workspace/RESULT
        if manifest_path.exists() or result_path.exists():
            _regular(manifest_path);_regular(result_path)
            old=json.loads(manifest_path.read_text());result=json.loads(result_path.read_text())
            _require(result.get('complete') is True and result.get('manifest_sha256')==_sha(manifest_path), 'prior incomplete cleanup must be reviewed')
            _require(old.get('case')==case and old.get('workspace')==str(workspace) and _same_completed_publication(old.get('guard'), guard, directory), 'prior cleanup belongs to different publication')
            # Older completed inventories deliberately retained the XC/core tables.
            remaining,_=_inventory(workspace,case,include_potential=old.get("schema", 1) >= 2)
            _require(not remaining, 'new regenerable files appeared after cleanup')
            return dict(status='already_cleaned',removed_files=0,removed_bytes=0,manifest=str(manifest_path))
        files,preserved=_inventory(workspace,case)
        _require(_guard(case,directory,status,status_path)[1]==guard, 'publication changed during inventory')
        # Verify every candidate before deleting any of them. Unknown paths,
        # symlinks, hard links and another run can never enter this inventory.
        for item in files:
            p=_inside(workspace,workspace/item['path'])
            _require(_group(case,item['path'])==item['group'] and _same_file(p.lstat(),item), 'regenerable file changed during inventory')
            _require(_sha(p)==item['sha256'], 'regenerable data changed during inventory')
        manifest=dict(schema=SCHEMA,case=case,workspace=str(workspace),created_epoch=time.time(),guard=guard,files=files,preserved=preserved)
        _atomic(manifest_path,manifest)
        _require(_guard(case,directory,status,status_path)[1]==guard, 'publication or mixer output changed before deletion')
        removed=[]
        try:
            for item in files:
                with _parent_fd(workspace,item['path']) as (fd,name):
                    _require(_same_file(os.stat(name,dir_fd=fd,follow_symlinks=False),item), 'regenerable data changed before unlink')
                    os.unlink(name,dir_fd=fd)
                removed.append(item['path'])
        finally:
            removed_set=set(removed)
            _atomic(result_path,dict(schema=SCHEMA,finished_epoch=time.time(),manifest_sha256=_sha(manifest_path),complete=len(removed)==len(files),removed_files=len(removed),removed_bytes=sum(x['bytes'] for x in files if x['path'] in removed_set)))
        _require(_guard(case,directory,status,status_path)[1]==guard, 'retained publication witnesses changed')
        return dict(status='cleaned',removed_files=len(removed),removed_bytes=sum(x['bytes'] for x in files),manifest=str(manifest_path))


def _parent_vector_inventory(directory, case):
    pattern = re.compile(re.escape(case)+r'\.vector(?:so(?:dn|up)?|dn|up)?(?:_\d+)?(?:\.gz)?\Z')
    files=[]
    protected=set()
    for link in directory.iterdir():
        if link.is_symlink():
            try:
                target=link.resolve(strict=True)
                if target.parent==directory:protected.add(target)
            except OSError:
                pass
    for path in directory.iterdir():
        s=path.lstat()
        if path in protected or not pattern.fullmatch(path.name) or not stat.S_ISREG(s.st_mode) or s.st_nlink!=1:
            continue
        files.append(dict(path=path.name,bytes=s.st_size,sha256=_sha(path),device=s.st_dev,inode=s.st_ino,mtime_ns=s.st_mtime_ns))
    return sorted(files,key=lambda x:(-x['bytes'],x['path']))


def cleanup_parent_vectors(case, directory='.', status=None):
    """Remove regenerable scalar/SOC vectors after a published final response.

    Only regular case.vector[so|sodn|soup|up|dn][_N][.gz] files directly in
    this calculation are candidates. Densities, energies, self-energies,
    inputs, archives, symlinks and vector files in other directories survive.
    keep_temporary_files also disables this cleanup. The run's response
    workspace retains a separate SHA/size inventory of removed parent vectors.
    """
    _require(isinstance(case,str) and bool(case) and case not in {'.','..'} and Path(case).name==case and '/' not in case and '\\' not in case, 'invalid case name')
    directory=Path(directory).expanduser().resolve(strict=True)
    status_path=directory/(case+'.stress_response.status.json')
    if status is None:
        if not status_path.exists():return dict(status='skipped',reason='no_response_status')
        status=json.loads(_regular(status_path).read_text())
    _require(isinstance(status,dict),'response status must be an object')
    keep=status.get('keep_temporary_files',False)
    _require(type(keep) is bool,'keep_temporary_files must be a boolean')
    if keep:return dict(status='skipped',reason='keep_temporary_files')
    if not (status.get('force_applied') is True or status.get('stress_applied') is True):
        return dict(status='skipped',reason='response_not_applied')
    with _published_workspace(case, directory, status, status_path) as (workspace, guard):
        manifest_path=workspace/'parent_vector_cleanup.json'
        result_path=workspace/'parent_vector_cleanup_result.json'
        if manifest_path.exists() or result_path.exists():
            _regular(manifest_path);_regular(result_path)
            old=json.loads(manifest_path.read_text());result=json.loads(result_path.read_text())
            _require(result.get('complete') is True and result.get('manifest_sha256')==_sha(manifest_path),'prior incomplete parent-vector cleanup must be reviewed')
            _require(old.get('case')==case and old.get('directory')==str(directory) and _same_completed_publication(old.get('guard'), guard, directory),'parent-vector cleanup belongs to a different publication')
            _require(not _parent_vector_inventory(directory,case),'new parent vectors appeared after cleanup')
            return dict(status='already_cleaned',removed_files=0,removed_bytes=0,manifest=str(manifest_path))
        files=_parent_vector_inventory(directory,case)
        _require(_guard(case,directory,status,status_path)[1]==guard,'publication changed during parent-vector inventory')
        for item in files:
            p=directory/item['path']
            _require(not p.is_symlink() and _same_file(p.lstat(),item),'parent vector changed during inventory')
            _require(_sha(p)==item['sha256'],'parent vector hash changed during inventory')
        _atomic(manifest_path,dict(schema=SCHEMA,case=case,directory=str(directory),created_epoch=time.time(),guard=guard,files=files))
        removed=[]
        try:
            for item in files:
                with _parent_fd(directory,item['path']) as (fd,name):
                    _require(_same_file(os.stat(name,dir_fd=fd,follow_symlinks=False),item),'parent vector changed before unlink')
                    os.unlink(name,dir_fd=fd)
                removed.append(item['path'])
        finally:
            removed_set=set(removed)
            _atomic(result_path,dict(schema=SCHEMA,finished_epoch=time.time(),manifest_sha256=_sha(manifest_path),complete=len(removed)==len(files),removed_files=len(removed),removed_bytes=sum(x['bytes'] for x in files if x['path'] in removed_set)))
        _require(_guard(case,directory,status,status_path)[1]==guard,'publication changed during parent-vector cleanup')
        return dict(status='cleaned',removed_files=len(removed),removed_bytes=sum(x['bytes'] for x in files),manifest=str(manifest_path))
