"""Check the Git index before publishing; never inspect ignored participant data.

Run with Python 3.9+ from the repository root. Reports only file names and issue
types, never credential values. The index is authoritative, so run after staging.
"""
from pathlib import Path
import json
import re
import subprocess
import sys
import zipfile
from io import BytesIO

ROOT = Path(__file__).resolve().parents[1]
MAX_BYTES = 10 * 1024 * 1024
PUBLIC_NOTEBOOK = 'notebooks/Manuscript_Analysis.ipynb'
SECRETS = {
    'private key': re.compile(rb'-----BEGIN (?:RSA |EC |OPENSSH |DSA )?PRIVATE KEY-----'),
    'GitHub token': re.compile(rb'\b(?:gh[pousr]_[A-Za-z0-9]{30,}|github_pat_[A-Za-z0-9_]{40,})\b'),
    'AWS access key': re.compile(rb'\b(?:AKIA|ASIA)[A-Z0-9]{16}\b'),
    'API secret': re.compile(rb'\bsk-(?:proj-|svcacct-)?[A-Za-z0-9_-]{32,}\b'),
}


def git(*args, data=None):
    return subprocess.run(['git', *args], cwd=ROOT, input=data,
                          stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=True).stdout


def main():
    raw = git('ls-files', '-z')
    names = raw.decode('utf-8').rstrip('\0').split('\0')
    ignored = subprocess.run(['git', 'check-ignore', '--no-index', '--stdin', '-z'],
                             cwd=ROOT, input=raw, stdout=subprocess.PIPE,
                             stderr=subprocess.PIPE)
    if ignored.returncode not in (0, 1):
        raise RuntimeError(ignored.stderr.decode('utf-8', errors='replace'))
    findings = [(p, 'tracked despite .gitignore') for p in
                ignored.stdout.decode('utf-8').split('\0') if p]
    total = 0
    for name in names:
        data = git('show', ':' + name)
        total += len(data)
        suffix = Path(name).suffix.lower()
        if len(data) > MAX_BYTES:
            findings.append((name, 'larger than 10 MiB'))
        if suffix == '.zip':
            findings.append((name, 'data archives must stay local'))
        if suffix == '.ipynb':
            nb = json.loads(data)
            if name != PUBLIC_NOTEBOOK:
                findings.append((name, 'only the canonical analysis notebook may be published'))
            else:
                code = [c for c in nb.get('cells', []) if c.get('cell_type') == 'code']
                if not code or any(c.get('execution_count') is None for c in code):
                    findings.append((name, 'canonical notebook must be fully executed'))
                if not nb.get('metadata', {}).get('manuscript_analysis', {}).get('canonical'):
                    findings.append((name, 'missing canonical publication metadata'))
                outputs = [o for c in code for o in c.get('outputs', [])]
                if any(o.get('output_type') == 'error' for o in outputs):
                    findings.append((name, 'notebook execution failed'))
                last = json.dumps(code[-1].get('outputs', []), ensure_ascii=False) if code else ''
                if 'Analysis complete: all manuscript and supplementary tables and figures generated.' not in last:
                    findings.append((name, 'missing final analysis completion summary'))
                public_text = '\n'.join(''.join(o.get('text', [])) + '\n' +
                    ''.join(o.get('data', {}).get('text/html', [])) + '\n' +
                    ''.join(o.get('data', {}).get('text/plain', [])) for o in outputs)
                if re.search(r'(?:<th[^>]*>\s*(?:subject|participant_id)|\bsub-s\d{3}\b)', public_text, re.I):
                    findings.append((name, 'notebook output appears to expose individual data rows or input paths'))
                if any(c.get('attachments') for c in nb.get('cells', [])):
                    findings.append((name, 'unexpected notebook attachments'))
                from manuscript_notebook_support import notebook_source_hash
                receipt_path = ROOT/'output/manuscript_notebook/completion.json'
                if receipt_path.exists():
                    receipt = json.loads(receipt_path.read_text())
                    if receipt.get('notebook_source_sha256') != notebook_source_hash(nb):
                        findings.append((name, 'staged notebook source differs from executed audit'))
                    from hashlib import sha256
                    for artifact, digest in receipt.get('manuscript_sha256', {}).items():
                        if artifact in names and sha256(git('show', ':'+artifact)).hexdigest() != digest:
                            findings.append((artifact, 'staged manuscript differs from the notebook audit'))
        if suffix == '.docx':
            with zipfile.ZipFile(BytesIO(data)) as z:
                texts = b'\n'.join(z.read(n) for n in z.namelist() if n.endswith('.xml'))
                if any(n.startswith('word/embeddings/') for n in z.namelist()):
                    findings.append((name, 'embedded workbook or other OLE data'))
        elif suffix in ('.png', '.tiff', '.jpg', '.jpeg', '.npy', '.pdf'):
            continue
        else:
            texts = data
        for kind, pattern in SECRETS.items():
            if pattern.search(texts):
                findings.append((name, kind))
    for name, issue in findings:
        print(issue + ': ' + name)
    print(json.dumps({'files': len(names), 'MiB': round(total / 1024**2, 2),
                      'findings': len(findings), 'status': 'FAIL' if findings else 'PASS'}))
    return int(bool(findings))


if __name__ == '__main__':
    sys.exit(main())
