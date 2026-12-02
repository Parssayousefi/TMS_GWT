"""Copy publication assets from the executed canonical analysis notebook.

All numerical/figure generation now lives in notebooks/Manuscript_Analysis.ipynb.
This is only a staging adapter for the Word builder, never an analysis entry point.
"""
from pathlib import Path
import json
import shutil
import os
from manuscript_notebook_support import verify_document_inputs
ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT/'output/manuscript_build'


def main():
    verify_document_inputs(ROOT)
    source = ROOT/'output/manuscript_notebook'
    (OUT/'figures').mkdir(parents=True,exist_ok=True)
    for old in (OUT/'figures').iterdir():
        if old.is_file():
            old.unlink()
    for p in (source/'figures').iterdir():
        if p.suffix in ('.png','.tiff','.pdf'):
            shutil.copy2(p,OUT/'figures'/p.name)
    receipt = 'analysis_ready.json' if os.environ.get('TMS_NOTEBOOK_ANALYSIS_READY') == '1' else 'completion.json'
    shutil.copy2(source/receipt,OUT/'asset_receipt.json')
    for name in ['manuscript_source.md','supplement_source.md']:
        shutil.copy2(ROOT/'manuscript/source'/name,OUT/name)
    print('Staged verified notebook figures and current manuscript sources.')


if __name__ == '__main__': main()
