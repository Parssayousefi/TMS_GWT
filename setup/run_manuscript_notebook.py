"""Execute the one canonical notebook in a fresh kernel and retain its outputs."""
from pathlib import Path
import os
import sys
import argparse
import nbformat
from nbclient import NotebookClient
from jupyter_client import KernelManager

ROOT = Path(__file__).resolve().parents[1]
PATH = ROOT/'notebooks/Manuscript_Analysis.ipynb'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--rebuild-documents', action='store_true',
                        help='Build/export Word files from computed notebook tables before their final audit.')
    parser.add_argument('--document-python', type=Path,
                        help='Bundled document-runtime Python, required for rebuilding Word files.')
    args = parser.parse_args()
    if args.rebuild_documents:
        if args.document_python is None or not args.document_python.is_file():
            parser.error('--rebuild-documents requires an existing --document-python runtime')
        os.environ['TMS_REBUILD_MANUSCRIPT'] = '1'
        os.environ['TMS_DOCUMENT_PYTHON'] = str(args.document_python.resolve())
    else:
        os.environ.pop('TMS_REBUILD_MANUSCRIPT', None)
    notebook = nbformat.read(PATH, as_version=4)
    for cell in notebook.cells:
        if cell.cell_type == 'code':
            cell.outputs = []
            cell.execution_count = None
    # Use the caller's scientific environment, not whichever global kernel happens
    # to be named python3. A dedicated temporary kernelspec is not needed.
    km = KernelManager(kernel_name='python3')
    km.kernel_spec.argv = [sys.executable, '-m', 'ipykernel_launcher', '-f', '{connection_file}']
    def report(cell, cell_index, **kwargs):
        if cell.cell_type == 'code':
            print(f'Executing cell {cell_index+1}/{len(notebook.cells)}', flush=True)
    client = NotebookClient(notebook, km=km, timeout=1800, resources={'metadata': {'path': str(ROOT)}},
                            allow_errors=False, on_cell_start=report)
    try:
        client.execute()
    finally:
        # Preserve completed output and the real exception on failure; never invent
        # successful output or leave the old execution displayed as the new result.
        nbformat.write(notebook, PATH)
        if km.has_kernel:
            km.shutdown_kernel(now=True)
            km.cleanup_resources()
    from manuscript_notebook_support import verify_notebook_release
    receipt = verify_notebook_release(ROOT, check_manuscript=True)
    print('PASS: canonical notebook executed and manuscript audit verified.', flush=True)
    print('Numerical audit rows:', receipt['audit_rows'])


if __name__ == '__main__':
    main()
