"""Export only the reviewed paper, figures and editorial metadata to Git's public view.

Participant tables, data ZIPs, intermediate results and render QA are never copied.
DOCX bytes are preserved. Markdown is extracted for reading directly on GitHub.
"""
from pathlib import Path
import hashlib
import json
import shutil
from docx import Document
from docx.oxml.ns import qn
from docx.table import Table
from docx.text.paragraph import Paragraph

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / 'manuscript/ds001927_brief_report/20261130_revised'
OUT = ROOT / 'manuscript/current'


def markdown(docx, target, figures):
    doc = Document(docx)
    result = []
    figures = iter(figures)
    for child in doc.element.body:
        if child.tag == qn('w:p'):
            p = Paragraph(child, doc)
            text = p.text.replace('\xa0', ' ').strip()
            if text:
                prefix = {'Title': '# ', 'Heading 1': '## ', 'Heading 2': '### '}.get(p.style.name, '')
                result.append(prefix + text)
            if child.xpath('.//pic:pic'):
                name = next(figures)
                result.append('![' + name.replace('_', ' ') + '](figures/' + name + '.png)')
        elif child.tag == qn('w:tbl'):
            table = Table(child, doc)
            rows = [[c.text.replace('\n', ' ').replace('|', '\\|') for c in row.cells] for row in table.rows]
            result.append('\n'.join(['| ' + ' | '.join(rows[0]) + ' |',
                                      '| ' + ' | '.join(['---'] * len(rows[0])) + ' |'] +
                                     ['| ' + ' | '.join(row) + ' |' for row in rows[1:]]))
    target.write_text('\n\n'.join(result) + '\n', encoding='utf-8')


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / 'figures').mkdir(exist_ok=True)
    names = ['TMS_Workspace_Brief_Report_APA.docx', 'TMS_Workspace_Brief_Report_Frontiers.docx',
             'TMS_Workspace_Supplement.docx', 'manuscript_source.md', 'supplement_source.md',
             'Response_to_Reviewer.txt', 'reference_audit.json', 'build_receipt.json',
             'revision_log.json', 'revision_asset_receipt.json', 'focused_presentation_receipt.json']
    copied = {}
    for name in names:
        shutil.copy2(SOURCE / name, OUT / name)
        copied[name] = hashlib.sha256((OUT / name).read_bytes()).hexdigest()
    # The document builder uses this metadata library; no source paper full texts.
    library = ROOT / 'manuscript/aachen_brief_report/reference_audit.json'
    if library.exists():
        shutil.copy2(library, OUT / 'citation_library.json')
    elif not (OUT / 'citation_library.json').exists():
        raise FileNotFoundError('The reviewed reference metadata library is required.')
    for p in (SOURCE / 'figures').iterdir():
        if p.suffix in ('.png', '.tiff'):
            shutil.copy2(p, OUT / 'figures' / p.name)
            copied['figures/' + p.name] = hashlib.sha256(p.read_bytes()).hexdigest()
    markdown(OUT / names[0], OUT / 'manuscript.md',
             ['Figure_1_individual_FPN_roles', 'Figure_2_focused_role_contrasts'])
    markdown(OUT / names[2], OUT / 'supplement.md', ['Figure_S1_workspace_composition'])
    (OUT / 'public_export.json').write_text(json.dumps({
        'date': '2026-11-30', 'source': SOURCE.relative_to(ROOT).as_posix(),
        'scope': 'Reviewed manuscript, figures and editorial metadata; no participant data archives.',
        'sha256': copied, 'docx_bytes_unchanged': True,
        'author_declarations_pending': True,
    }, indent=2) + '\n', encoding='utf-8')
    print('Public manuscript exported:', len(copied), 'reviewed assets; data archives excluded.')


if __name__ == '__main__':
    main()
