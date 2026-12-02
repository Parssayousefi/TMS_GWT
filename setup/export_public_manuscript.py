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
SOURCE = ROOT / 'output/manuscript_build'
OUT = ROOT / 'manuscript'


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
    (OUT / 'source').mkdir(exist_ok=True)
    names = {
        'TMS_Workspace_Brief_Report_Frontiers.docx': 'Manuscript.docx',
        'TMS_Workspace_Supplement.docx': 'Supplement.docx',
        'Response_to_Reviewer.txt': 'Response_to_Reviewer.txt',
    }
    for name in ['manuscript_source.md', 'supplement_source.md', 'reference_audit.json',
                 'build_receipt.json', 'revision_log.json', 'revision_asset_receipt.json',
                 'focused_presentation_receipt.json']:
        names[name] = 'source/' + name
    copied = {}
    for name, destination in names.items():
        shutil.copy2(SOURCE / name, OUT / destination)
        copied[destination] = hashlib.sha256((OUT / destination).read_bytes()).hexdigest()
    # The document builder uses this metadata library; no source paper full texts.
    library = OUT / 'source/citation_library.json'
    if not library.exists():
        raise FileNotFoundError('The reviewed reference metadata library is required.')
    copied['source/citation_library.json'] = hashlib.sha256(library.read_bytes()).hexdigest()
    for old in (OUT / 'figures').iterdir():
        if old.is_file():
            old.unlink()
    for p in (SOURCE / 'figures').iterdir():
        if p.suffix in ('.png', '.tiff'):
            shutil.copy2(p, OUT / 'figures' / p.name)
            copied['figures/' + p.name] = hashlib.sha256(p.read_bytes()).hexdigest()
    markdown(OUT / 'Manuscript.docx', OUT / 'manuscript.md',
             ['Figure_1_workspace_role_trajectories', 'Figure_2_cortico_subcortical_contrasts'])
    markdown(OUT / 'Supplement.docx', OUT / 'supplement.md', [])
    (OUT / 'release.json').write_text(json.dumps({
        'date': '2026-12-02', 'source': SOURCE.relative_to(ROOT).as_posix(),
        'scope': 'One final Frontiers manuscript, its supplement and supporting files; no participant data archives.',
        'sha256': copied, 'docx_copied_without_modification': True,
        'author_declarations_pending': True,
        'analysis_notebook': 'notebooks/Manuscript_Analysis.ipynb',
    }, indent=2) + '\n', encoding='utf-8')
    print('Public manuscript exported:', len(copied), 'reviewed assets; data archives excluded.')


if __name__ == '__main__':
    main()
