"""Publication plumbing for the canonical R notebook; no statistical analysis here."""
from datetime import datetime, timezone
from pathlib import Path
import hashlib
import json
import os
import xml.etree.ElementTree as ET
import zipfile

WORD_NS = 'http://schemas.openxmlformats.org/wordprocessingml/2006/main'


def notebook_source_hash(notebook):
    """Exclude outputs, execution counts and cosmetic cell IDs from the source hash."""
    if isinstance(notebook, (str, Path)):
        notebook = json.loads(Path(notebook).read_text(encoding='utf-8'))
    cells = [{'cell_type': c['cell_type'], 'source': ''.join(c['source'])}
             for c in notebook['cells']]
    return hashlib.sha256(json.dumps(cells, ensure_ascii=False, sort_keys=True).encode()).hexdigest()


def _normalize_cell(text):
    return str(text).replace('\u2212', '-').replace('\u00a0', ' ')


def read_docx_tables(docx_path):
    """Extract top-level Word tables as lists of rows of cell strings (stdlib only)."""
    with zipfile.ZipFile(docx_path) as zf:
        root_el = ET.fromstring(zf.read('word/document.xml'))
    body = root_el.find(f'{{{WORD_NS}}}body')
    if body is None:
        return []
    tables = []
    for tbl in body.findall(f'{{{WORD_NS}}}tbl'):
        rows = []
        for tr in tbl.findall(f'{{{WORD_NS}}}tr'):
            row_cells = []
            for tc in tr.findall(f'{{{WORD_NS}}}tc'):
                paras = [
                    ''.join(t.text or '' for t in p.findall(f'.//{{{WORD_NS}}}t'))
                    for p in tc.findall(f'{{{WORD_NS}}}p')
                ]
                row_cells.append('\n'.join(paras))
            rows.append(row_cells)
        tables.append(rows)
    return tables


def verify_word_tables(root, tables):
    """Verify all five manuscript/supplement Word tables cell-by-cell against notebook exports."""
    root = Path(root)
    records = []
    used_tables = set()
    doc_specs = [
        ('Manuscript.docx', ['Table1']),
        ('Supplement.docx', ['TableS1', 'TableS2', 'TableS3', 'TableS4']),
    ]
    for filename, expected_names in doc_specs:
        extracted = read_docx_tables(root / 'manuscript' / filename)
        assert len(extracted) == len(expected_names), (
            f'{filename}: expected {len(expected_names)} tables, found {len(extracted)}'
        )
        for raw_table, name in zip(extracted, expected_names):
            actual = [[_normalize_cell(c) for c in row] for row in raw_table]
            target = [[_normalize_cell(c) for c in row]
                      for row in [tables[name]['headers'], *tables[name]['rows']]]
            assert actual == target, f'{name}: manuscript table differs from notebook calculations'
            used_tables.add(name)
            records.append({
                'Document': filename,
                'Table': name,
                'Data rows': len(tables[name]['rows']),
                'Status': 'PASS — exact cell match',
            })
    assert used_tables == set(tables), f'Unverified tables: {set(tables) - used_tables}'
    return records


def _hash_files(root, rel_paths, required=True):
    root = Path(root)
    digests = {}
    for rel in rel_paths:
        path = root / rel
        if path.is_file():
            digests[rel] = hashlib.sha256(path.read_bytes()).hexdigest()
        elif required:
            raise FileNotFoundError(f'Required tracked file missing: {path}')
    return digests


def _tracked_input_hashes(root):
    required_rel = [
        'pipeline/atlases/roi_to_network_mapping.csv',
        'pipeline/results/group_analysis/hcp/rest/hcp_rest_workspace_mask.npy',
        'PROVENANCE/ds001927_preprocessing_20261126/qc_policy.json',
        'PROVENANCE/ds001927_preprocessing_20261126/analysis_plan_v1.json',
        'setup/manuscript_notebook_support.py',
        'setup/build_ds001927_manuscript_documents.py',
        'manuscript/source/manuscript_source.md',
        'manuscript/source/supplement_source.md',
        'manuscript/source/citation_library.json',
    ]
    optional_data_rel = [
        'PROVENANCE/ds001927_preprocessing_20261126/common_coverage_freeze_20261128.json',
        'data/ds001927/participants.tsv',
        'output/ds001927_pid_20261128/scan_metrics.csv',
        'output/ds001927_pid_20261128/empirical_matlab_parity/receipt.json',
        'output/ds001927_workspace_roles_20261129/scan_role_metrics.csv',
        'output/ds001927_workspace_roles_20261129/regional_roles.csv',
        'output/ds001927_focused_followup_20261130/outside_information_scan_metrics.csv',
        'output/ds001927_focused_followup_20261130/derived_workspace_regions.csv',
        'output/ds001927_focused_followup_20261130/verification/secondary_sensitivity_scan_roles.csv',
    ]
    digests = _hash_files(root, required_rel, required=True)
    digests.update(_hash_files(root, optional_data_rel, required=False))
    return digests


def _export_hashes(root, out_dir, exclude_names=()):
    root = Path(root)
    out_dir = Path(out_dir)
    return {
        p.relative_to(root).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest()
        for p in sorted(out_dir.rglob('*'))
        if p.is_file() and p.name not in exclude_names
    }


def write_analysis_ready_checkpoint(root, out_dir):
    """Write pre-rebuild fingerprint checkpoint consumed by verify_document_inputs."""
    root = Path(root)
    out_dir = Path(out_dir)
    fig_dir = out_dir / 'figures'
    export_paths = [out_dir / 'manuscript_tables.json', *sorted(fig_dir.glob('*'))]
    checkpoint = {
        'status': 'ANALYSIS_READY',
        'notebook_source_sha256': notebook_source_hash(root / 'notebooks/Manuscript_Analysis.ipynb'),
        'input_sha256': _tracked_input_hashes(root),
        'output_sha256': {
            p.relative_to(root).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest()
            for p in export_paths if p.is_file()
        },
    }
    (out_dir / 'analysis_ready.json').write_text(
        json.dumps(checkpoint, indent=2) + '\n', encoding='utf-8'
    )
    return checkpoint


def write_completion_receipt(root, out_dir, tables_verified, participant_n=21):
    """Write the verified completion receipt after notebook execution and table checks."""
    root = Path(root)
    out_dir = Path(out_dir)
    paper_rel = [
        'manuscript/Manuscript.docx',
        'manuscript/Supplement.docx',
        'manuscript/manuscript.md',
        'manuscript/supplement.md',
    ]
    receipt = {
        'status': 'PASS',
        'completed_utc': datetime.now(timezone.utc).isoformat(),
        'notebook_source_sha256': notebook_source_hash(root / 'notebooks/Manuscript_Analysis.ipynb'),
        'input_sha256': _tracked_input_hashes(root),
        'output_sha256': _export_hashes(root, out_dir, exclude_names=('completion.json',)),
        'manuscript_sha256': _hash_files(root, paper_rel, required=True),
        'tables_verified': int(tables_verified),
        'audit_rows': int(tables_verified),
        'participant_n': int(participant_n),
        'data_boundary': 'Frozen TMS scan metrics, regional roles & QC; no imaging/MATLAB/HCP/psychedelic rerun',
        'public_output_policy': 'Aggregate tables and anonymous manuscript figures; no participant tables',
    }
    (out_dir / 'completion.json').write_text(
        json.dumps(receipt, indent=2) + '\n', encoding='utf-8'
    )
    return receipt


def verify_notebook_release(root, check_inputs=True, check_manuscript=False):
    """Reject stale/unexecuted notebook exports before building or publishing."""
    root = Path(root)
    notebook_path = root / 'notebooks/Manuscript_Analysis.ipynb'
    nb = json.loads(notebook_path.read_text(encoding='utf-8'))
    receipt = json.loads((root / 'output/manuscript_notebook/completion.json').read_text(encoding='utf-8'))
    assert receipt['status'] == 'PASS'
    assert receipt['notebook_source_sha256'] == notebook_source_hash(nb), 'Notebook changed since execution'
    code = [c for c in nb['cells'] if c['cell_type'] == 'code']
    assert all(c.get('execution_count') is not None for c in code), 'Notebook is not fully executed'
    assert not any(o.get('output_type') == 'error' for c in code for o in c.get('outputs', []))
    assert code[-1].get('outputs'), 'Missing final notebook output'

    def verify(entries):
        for name, digest in entries.items():
            assert hashlib.sha256((root / name).read_bytes()).hexdigest() == digest, 'Changed input/output: ' + name

    if check_inputs:
        entries = receipt['input_sha256']
        if not check_manuscript:
            entries = {
                k: v for k, v in entries.items()
                if not k.startswith('manuscript/source/')
                and k != 'setup/build_ds001927_manuscript_documents.py'
            }
        verify(entries)
    verify(receipt['output_sha256'])
    if check_manuscript:
        verify(receipt['manuscript_sha256'])
    return receipt


def verify_document_inputs(root):
    """Allow a build between completed analysis cells and the final table verification."""
    if os.environ.get('TMS_NOTEBOOK_ANALYSIS_READY') != '1':
        return verify_notebook_release(root)
    root = Path(root)
    receipt = json.loads((root / 'output/manuscript_notebook/analysis_ready.json').read_text(encoding='utf-8'))
    assert receipt['status'] == 'ANALYSIS_READY'
    assert receipt['notebook_source_sha256'] == notebook_source_hash(root / 'notebooks/Manuscript_Analysis.ipynb')
    for entries in (receipt['input_sha256'], receipt['output_sha256']):
        for name, digest in entries.items():
            assert hashlib.sha256((root / name).read_bytes()).hexdigest() == digest, 'Changed build input: ' + name
    return receipt
