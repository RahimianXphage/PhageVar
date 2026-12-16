import json
import shutil
import sys
from pathlib import Path

import pytest
from phagevar.core import analyze
from phagevar.integrity import BASE_FILES, INVENTORY, verify_run

BASE = Path(__file__).resolve().parents[1] / 'examples'


def _symlink_or_skip(link: Path, target: Path):
    """Create a symlink, or skip on Windows without Developer Mode/admin privilege."""
    try:
        link.symlink_to(target)
    except OSError as exc:
        if getattr(exc, 'winerror', None) == 1314:
            pytest.skip('Windows symlink creation requires Developer Mode or Administrator privileges')
        raise


@pytest.fixture
def run(tmp_path):
    out = tmp_path / 'analysis'
    analyze(BASE / 'MSA.fasta', BASE / 'reference.gbk', out, 'TEST_PHAGE.1')
    return out


def test_complete_and_relocated(run, tmp_path):
    inventory = json.loads((run / INVENTORY).read_text())
    assert {r['path'] for r in inventory['files']} == BASE_FILES
    moved = tmp_path / 'relocated'
    shutil.move(run, moved)
    report = verify_run(moved)
    assert report['status'] == 'verified'
    assert report['verified_files'] == len(BASE_FILES)
    assert report['untracked_entries'] == []


@pytest.mark.parametrize('damage', ['modify', 'delete', 'directory', 'symlink'])
def test_damaged_output(run, damage, tmp_path):
    path = run / 'variants.tsv'
    original = path.read_bytes()
    path.unlink()
    if damage == 'modify':
        # Same size: checks the digest, not only length.
        path.write_bytes(bytes([original[0] ^ 1]) + original[1:])
    elif damage == 'directory':
        path.mkdir()
    elif damage == 'symlink':
        target = tmp_path / 'outside.tsv'
        target.write_bytes(original)
        _symlink_or_skip(path, target)
    report = verify_run(run)
    assert report['status'] == 'failed'
    assert any('variants.tsv' in p for p in report['problems'])


@pytest.mark.parametrize('damage', ['traversal', 'duplicate', 'missing_entry', 'bad_size', 'bad_hash', 'wrong_schema', 'not_json', 'not_object', 'bad_entry'])
def test_malformed_inventory(run, damage):
    path = run / INVENTORY
    inv = json.loads(path.read_text())
    if damage == 'traversal':
        inv['files'][0]['path'] = '../outside'
    elif damage == 'duplicate':
        inv['files'].append(inv['files'][0])
    elif damage == 'missing_entry':
        inv['files'].pop()
    elif damage == 'bad_size':
        inv['files'][0]['size_bytes'] = True
    elif damage == 'bad_hash':
        inv['files'][0]['sha256'] = 'wrong'
    elif damage == 'wrong_schema':
        inv['schema'] = 'other'
    elif damage == 'not_object':
        inv = []
    elif damage == 'bad_entry':
        inv['files'][0] = None
    path.write_text('{' if damage == 'not_json' else json.dumps(inv))
    assert verify_run(run)['status'] == 'failed'


def test_unsealed_and_extra_entries(run):
    (run / 'notes.txt').write_text('User notes are not generated analysis outputs')
    report = verify_run(run)
    assert report['status'] == 'verified'
    assert report['untracked_entries'] == ['notes.txt']
    (run / INVENTORY).unlink()
    assert verify_run(run)['status'] == 'unsealed'


def test_inventory_symlink_rejected(run, tmp_path):
    target = tmp_path / 'checksums.json'
    shutil.move(run / INVENTORY, target)
    _symlink_or_skip(run / INVENTORY, target)
    assert verify_run(run)['status'] == 'failed'


def test_cli_exit_codes(run, monkeypatch, capsys):
    from phagevar.cli import main
    monkeypatch.setattr(sys, 'argv', ['phagevar', 'run-verify', '--run', str(run)])
    assert main() == 0
    assert json.loads(capsys.readouterr().out)['status'] == 'verified'
    (run / 'variants.tsv').unlink()
    assert main() == 2
    assert json.loads(capsys.readouterr().out)['status'] == 'failed'


def test_tree_outputs_covered(tmp_path):
    tree = tmp_path / 'tree.nwk'
    tree.write_text('(TEST_PHAGE.1:1,sample_snv:1,sample_del:1);')
    out = tmp_path / 'analysis'
    analyze(BASE / 'MSA.fasta', BASE / 'reference.gbk', out, 'TEST_PHAGE.1', tree=tree)
    report = verify_run(out)
    assert report['status'] == 'verified'
    assert report['verified_files'] == len(BASE_FILES) + 4
    (out / 'tree_used.nexus').unlink()
    assert verify_run(out)['status'] == 'failed'


def test_preexisting_inventory_blocks_reuse(tmp_path):
    out = tmp_path / 'analysis'
    out.mkdir()
    (out / INVENTORY).write_text('existing')
    with pytest.raises(ValueError):
        analyze(BASE / 'MSA.fasta', BASE / 'reference.gbk', out, 'TEST_PHAGE.1')
    assert not (out / 'variants.tsv').exists()
