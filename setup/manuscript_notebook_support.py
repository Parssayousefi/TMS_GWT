"""Publication plumbing for the canonical notebook; no statistical analysis here."""
from pathlib import Path
import hashlib
import json
import re
import math
import os


def notebook_source_hash(notebook):
    """Exclude outputs, execution counts and cosmetic cell IDs from the source hash."""
    if isinstance(notebook, (str, Path)):
        notebook = json.loads(Path(notebook).read_text(encoding='utf-8'))
    cells = [{'cell_type': c['cell_type'], 'source': ''.join(c['source'])}
             for c in notebook['cells']]
    return hashlib.sha256(json.dumps(cells, ensure_ascii=False, sort_keys=True).encode()).hexdigest()


NUMBER = re.compile(r'(?<![\w.])(?:[+-]?\d+(?:\.\d+)?e[+-]?\d+|\d+(?:\.\d+){2,}|[+-]?(?:\d{1,3}(?:,\d{3})+|\d+)?\.\d+|[+-]?(?:\d{1,3}(?:,\d{3})+|\d+))(?!\w|\.\d)', re.I)


def numerical_tokens(text):
    text = text.replace('\u00a0', ' ').replace('−', '-').replace('–', ' to ')
    text = text.replace('7.55 × 10⁻¹⁵', '7.55e-15')
    text = re.sub(r'https?://\S+', '', text)
    # Frontiers numbered citations. AR(1), age SD (3.25), etc. are not citations.
    text = re.sub(r'(?<![\w.])\((?:\d{1,2})(?:, \d{1,2})*\)', '', text)
    return NUMBER.findall(text)


def matches_number(token, value):
    if isinstance(value, str):
        return token == value
    if not isinstance(value, (float, int)) or not math.isfinite(value):
        return False
    raw = token.replace(',', '')
    if raw.count('.') > 1:
        return False
    # A stated reduction can report its unsigned magnitude; explicit +/- is strict.
    candidate = value if raw.startswith(('-', '+')) else abs(value)
    if 'e' in raw.lower():
        places = len(raw.lower().split('e')[0].split('.')[-1])
        return float(format(candidate, '.'+str(places)+'e')) == float(raw)
    places = len(raw.split('.')[1]) if '.' in raw else 0
    return float(format(candidate, '.'+str(places)+'f')) == float(raw)


def audit_manuscript(root, evidence, groups, tables):
    """Map each numerical prose paragraph to bounded evidence IDs; fail unmatched.

    Groups are explicit paragraph-prefix -> evidence-prefix mappings in the
    notebook, not a global search for conveniently matching numbers. Table cells
    are checked exactly against notebook-calculated, formatted tables. Citations,
    bibliography, figure/table labels and document metadata are separately traced.
    """
    from docx import Document
    import pandas as pd
    root = Path(root)
    rows, bibliography, issues = [], [], []
    used_tables = set()
    normalize = lambda x: str(x).replace('−', '-').replace('\u00a0', ' ')
    for short, filename in [('main', 'Manuscript'), ('supplement', 'Supplement')]:
        doc = Document(root/'manuscript'/f'{filename}.docx')
        expected_names = ['Table1'] if short == 'main' else ['TableS1', 'TableS2', 'TableS3']
        assert len(doc.tables) == len(expected_names)
        for table, name in zip(doc.tables, expected_names):
            actual = [[normalize(c.text) for c in row.cells] for row in table.rows]
            target = [[normalize(c) for c in row] for row in [tables[name]['headers'], *tables[name]['rows']]]
            assert actual == target, f'{name}: manuscript table differs from notebook calculations'
            used_tables.add(name)
            rows.append(dict(document=short, location=name, numbers='all cells',
                             evidence='Notebook table '+name, status='PASS — exact table cells'))
        in_refs = False
        for i, p in enumerate(doc.paragraphs):
            text = normalize(p.text.strip())
            if not text:
                continue
            if text == 'References':
                in_refs = True
                continue
            if in_refs and text.startswith(('Table 1.', 'Figure 1.', 'Tables', 'Figure captions')):
                in_refs = False
            if in_refs:
                bibliography.append(dict(document=short, location=f'paragraph {i}', reference=text))
                continue
            tokens = numerical_tokens(text)
            if not tokens:
                continue
            matching = [(prefix, ids) for prefix, ids in groups[short].items() if text.startswith(prefix)]
            if len(matching) != 1:
                issues.append(f'Numerical paragraph needs exactly one evidence group: {short}:{i}: {text[:160]}')
                continue
            candidates = {k: v for k,v in evidence.items() if any(k.startswith(t) for t in matching[0][1])}
            associations = []
            for token in tokens:
                found = [k for k,v in candidates.items() if matches_number(token, v['value'])]
                if not found:
                    issues.append(f'Untraced number {token} in {short}:{i}: {text[:190]}')
                    continue
                associations.append(token+' → '+found[0])
            rows.append(dict(document=short, location=f'paragraph {i}: {text[:65]}',
                             numbers='; '.join(tokens), evidence='; '.join(associations), status='PASS'))
    assert used_tables == set(tables)
    assert not issues, '\n'.join(issues)
    return pd.DataFrame(rows), pd.DataFrame(bibliography)


def verify_notebook_release(root, check_inputs=True, check_manuscript=False):
    """Reject stale/unexecuted notebook exports before building or publishing."""
    root = Path(root)
    notebook_path = root/'notebooks/Manuscript_Analysis.ipynb'
    nb = json.loads(notebook_path.read_text(encoding='utf-8'))
    receipt = json.loads((root/'output/manuscript_notebook/completion.json').read_text())
    assert receipt['status'] == 'PASS'
    assert receipt['notebook_source_sha256'] == notebook_source_hash(nb), 'Notebook changed since execution'
    code = [c for c in nb['cells'] if c['cell_type'] == 'code']
    assert all(c.get('execution_count') is not None for c in code), 'Notebook is not fully executed'
    assert not any(o.get('output_type') == 'error' for c in code for o in c.get('outputs', []))
    assert code[-1].get('outputs'), 'Missing final audit output'
    def verify(entries):
        for name, digest in entries.items():
            assert hashlib.sha256((root/name).read_bytes()).hexdigest() == digest, 'Changed input/output: '+name
    if check_inputs:
        # Prose edits must be buildable before the new Word files can be audited.
        # Statistical inputs/code remain mandatory; publication requires the full
        # presentation-input check as well as the final document hashes below.
        entries = receipt['input_sha256']
        if not check_manuscript:
            entries = {k:v for k,v in entries.items() if not k.startswith('manuscript/source/')
                       and k != 'setup/build_ds001927_manuscript_documents.py'}
        verify(entries)
    verify(receipt['output_sha256'])
    if check_manuscript:
        verify(receipt['manuscript_sha256'])
    return receipt


def verify_document_inputs(root):
    """Allow a build between completed analysis cells and the final document audit.

    Ordinary builds require a completed notebook. A notebook-directed rebuild
    instead validates its just-written analysis checkpoint; publication still
    requires the final full notebook/manuscript audit to pass.
    """
    if os.environ.get('TMS_NOTEBOOK_ANALYSIS_READY') != '1':
        return verify_notebook_release(root)
    root = Path(root)
    receipt = json.loads((root/'output/manuscript_notebook/analysis_ready.json').read_text())
    assert receipt['status'] == 'ANALYSIS_READY'
    assert receipt['notebook_source_sha256'] == notebook_source_hash(root/'notebooks/Manuscript_Analysis.ipynb')
    for entries in (receipt['input_sha256'], receipt['output_sha256']):
        for name, digest in entries.items():
            assert hashlib.sha256((root/name).read_bytes()).hexdigest() == digest, 'Changed build input: '+name
    return receipt
