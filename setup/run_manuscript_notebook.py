"""Execute the canonical R manuscript notebook in a fresh kernel and verify Word tables."""
from pathlib import Path
import argparse
import json
import os
import subprocess
import sys

import nbformat
from nbclient import NotebookClient
from jupyter_client import KernelManager

from manuscript_notebook_support import (
    verify_notebook_release,
    verify_word_tables,
    write_analysis_ready_checkpoint,
    write_completion_receipt,
)

ROOT = Path(__file__).resolve().parents[1]
PATH = ROOT / 'notebooks/Manuscript_Analysis.ipynb'
OUT = ROOT / 'output/manuscript_notebook'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        '--rebuild-documents',
        action='store_true',
        help='Build/export Word files from computed notebook tables before verifying them.',
    )
    parser.add_argument(
        '--document-python',
        type=Path,
        help='Python runtime with python-docx, required when --rebuild-documents is set.',
    )
    args = parser.parse_args()
    if args.rebuild_documents:
        if args.document_python is None or not args.document_python.is_file():
            parser.error('--rebuild-documents requires an existing --document-python runtime')

    notebook = nbformat.read(PATH, as_version=4)
    for cell in notebook.cells:
        if cell.cell_type == 'code':
            cell.outputs = []
            cell.execution_count = None

    kernel_name = notebook.metadata.get('kernelspec', {}).get('name', 'ir')
    km = KernelManager(kernel_name=kernel_name)
    if kernel_name != 'ir':
        km.kernel_spec.argv = [sys.executable, '-m', 'ipykernel_launcher', '-f', '{connection_file}']

    def report(cell, cell_index, **kwargs):
        if cell.cell_type == 'code':
            print(f'Executing cell {cell_index + 1}/{len(notebook.cells)}', flush=True)

    client = NotebookClient(
        notebook,
        km=km,
        timeout=1800,
        resources={'metadata': {'path': str(ROOT)}},
        allow_errors=False,
        on_cell_start=report,
    )
    try:
        client.execute()
    finally:
        nbformat.write(notebook, PATH)
        if km.has_kernel:
            km.shutdown_kernel(now=True)
            km.cleanup_resources()

    tables = json.loads((OUT / 'manuscript_tables.json').read_text(encoding='utf-8'))
    if args.rebuild_documents:
        write_analysis_ready_checkpoint(ROOT, OUT)
        doc_env = os.environ.copy()
        doc_env['TMS_NOTEBOOK_ANALYSIS_READY'] = '1'
        doc_python = str(args.document_python.resolve())
        for script in ('build_ds001927_manuscript_documents.py', 'export_public_manuscript.py'):
            subprocess.run([doc_python, '-X', 'utf8', str(ROOT / 'setup' / script)],
                           cwd=ROOT, env=doc_env, check=True)

    table_checks = verify_word_tables(ROOT, tables)
    write_completion_receipt(ROOT, OUT, tables_verified=len(table_checks))
    receipt = verify_notebook_release(ROOT, check_manuscript=True)
    print('PASS: canonical notebook executed and manuscript tables verified.', flush=True)
    print('Verified manuscript tables:', receipt.get('tables_verified', receipt['audit_rows']), flush=True)


if __name__ == '__main__':
    main()
