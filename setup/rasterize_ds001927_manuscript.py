"""Rasterize Word exports with the bundled Poppler for complete visual QA."""
from pathlib import Path
import json
import os
from pdf2image import convert_from_path
from pypdf import PdfReader

ROOT=Path(__file__).resolve().parents[1]
OUT=Path(os.environ.get('TMS_MANUSCRIPT_OUT',str(ROOT/'manuscript/ds001927_brief_report/20261130')))
POPPLER=Path(r'C:\Program Files\WindowsApps\OpenAI.CodexPrimaryRuntime.v26-1123-915-0_26.1123.915.0_x64__3k8sg7r9htsxt\dependencies\native\poppler\Library\bin')
receipt={'renderer':'Native Word export plus bundled Poppler; packaged render_docx unavailable because LibreOffice is not bundled on Windows.', 'dpi':120}
for kind in ['apa','frontiers','supplement']:
    folder=OUT/'qa'/kind
    reader=PdfReader(folder/'document.pdf')
    pages=convert_from_path(str(folder/'document.pdf'),dpi=120,poppler_path=str(POPPLER))
    checks=[]
    for i,(page,pdfpage) in enumerate(zip(pages,reader.pages),1):
        page.save(folder/f'page-{i}.png')
        s=pdfpage.extract_text()
        assert '{{' not in s and '[@' not in s and '\ufffd' not in s
        checks.append({'page':i,'characters':len(s),'first':s[:85],'last':s[-85:]})
    receipt[kind]={'pages':len(pages),'page_checks':checks}
    print(kind,len(pages),'pages')
    for c in checks:print(c)
(OUT/'qa/render_receipt.json').write_text(json.dumps(receipt,indent=2,ensure_ascii=False),encoding='utf-8')
