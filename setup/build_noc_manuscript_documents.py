"""Build the Neuroscience of Consciousness Research Article package in manuscript_noc/."""
from pathlib import Path
import hashlib
import json
import re
import xml.etree.ElementTree as ET
from xml.sax.saxutils import escape as xml_escape
import zipfile
from docx import Document
from docx.shared import Inches, Pt, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_CELL_VERTICAL_ALIGNMENT
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.table import Table
from docx.text.paragraph import Paragraph

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'manuscript_noc'
REFERENCE_LIBRARY = ROOT / 'manuscript/source/citation_library.json'
REFS = json.loads(REFERENCE_LIBRARY.read_text(encoding='utf-8'))['references']


def ref(authors, title, journal, year, volume, pages, doi, issue=''):
    return dict(bibauthors=authors, title=title, journal=journal, year=year, volume=volume, pages=pages, doi=doi, issue=issue)


REFS.update({
    'mashour2020': ref(['Mashour, George A.', 'Roelfsema, Pieter', 'Changeux, Jean-Pierre', 'Dehaene, Stanislas'],
        'Conscious processing and the global neuronal workspace hypothesis', 'Neuron', 2020, '105', '776–798', '10.1016/j.neuron.2020.01.026', '5'),
    'castrillon2020': ref(['Castrillon, Gabriel', 'Sollmann, Nico', 'Kurcyus, Katarzyna', 'Razi, Adeel', 'Krieg, Sandro M.', 'Riedl, Valentin'],
        'The physiological effects of noninvasive brain stimulation fundamentally differ across the human cortex', 'Science Advances', 2020, '6', 'eaay2739', '10.1126/sciadv.aay2739', '5'),
    'dataset2019': ref(['Castrillon, Gabriel', 'Sollmann, Nico', 'Kurcyus, Katarzyna', 'Razi, Adeel', 'Krieg, Sandro M.', 'Riedl, Valentin'],
        'The physiological effects of non-invasive brain stimulation fundamentally differ across the human cortex', 'OpenNeuro', 'n.d.', '', 'Version 2.1.0', '10.18112/openneuro.ds001927.v2.1.0'),
    'preller2018': ref(['Preller, Katrin H.', 'Burt, Joshua B.', 'Ji, Jie Lisa', 'Schleifer, Charles H.', 'Adkinson, Brendan D.', 'Stämpfli, Philipp', 'Seifritz, Erich', 'Repovs, Grega', 'Krystal, John H.', 'Murray, John D.', 'Vollenweider, Franz X.', 'Anticevic, Alan'],
        'Changes in global and thalamic brain connectivity in LSD-induced altered states of consciousness are attributable to the 5-HT2A receptor', 'eLife', 2018, '7', 'e35082', '10.7554/eLife.35082'),
    'luppi2022': ref(['Luppi, Andrea I.', 'Mediano, Pedro A. M.', 'Rosas, Fernando E.', 'Holland, Negin', 'Fryer, Tim D.', 'O’Brien, John T.', 'Rowe, James B.', 'Menon, David K.', 'Bor, Daniel', 'Stamatakis, Emmanuel A.'],
        'A synergistic core for human brain evolution and cognition', 'Nature Neuroscience', 2022, '25', '771–782', '10.1038/s41593-022-01070-0', '6'),
})
TITLE_OVERRIDES = {
    'yousefi2026': 'Psychedelics restructure the global workspace of consciousness',
    'whitfield2012': 'CONN: A functional connectivity toolbox for correlated and anticorrelated brain networks',
    'schaefer2018': 'Local-global parcellation of the human cerebral cortex from intrinsic functional connectivity MRI',
}
for key, title in TITLE_OVERRIDES.items():
    REFS[key]['title'] = title

ABBREVS = {
    'Science Advances': 'Sci Adv', 'Nature Neuroscience': 'Nat Neurosci', 'Nature Methods': 'Nat Methods',
    'Proceedings of the National Academy of Sciences': 'Proc Natl Acad Sci U S A', 'NeuroImage': 'Neuroimage',
    'Medical Image Analysis': 'Med Image Anal', 'Brain Connectivity': 'Brain Connect', 'Cerebral Cortex': 'Cereb Cortex',
    'Frontiers in Human Neuroscience': 'Front Hum Neurosci', 'PLOS Computational Biology': 'PLoS Comput Biol',
    'Nature': 'Nature', 'Science': 'Science', 'Journal of Neuroscience': 'J Neurosci',
    'Neuropsychopharmacology': 'Neuropsychopharmacology', 'Clinical Neurophysiology': 'Clin Neurophysiol',
    'Frontiers in Psychology': 'Front Psychol', 'Physical Review E': 'Phys Rev E',
    'Neuron': 'Neuron', 'eLife': 'eLife', 'Journal of Neurophysiology': 'J Neurophysiol',
}

MAIN = (OUT / 'source/manuscript_noc_source.md').read_text(encoding='utf-8')
SUPP = (OUT / 'source/supplement_noc_source.md').read_text(encoding='utf-8')
KEYS = list(dict.fromkeys(re.findall(r'@([a-z]+\d+)', MAIN)))
assert set(KEYS) <= set(REFS), sorted(set(KEYS) - set(REFS))
NUMBERS = {k: i + 1 for i, k in enumerate(KEYS)}
ZOTERO_GROUP_ID = '6787608'
ZOTERO_ITEM_KEYS = {
    'siegel2024': '27ZXXSHU', 'beynel2020': 'BUZ2WS69', 'luppi2022': 'CCK9P7XR', 'mediano2025': 'R6EE9WE2',
    'dehaene1998': 'TJMWS5WS', 'mashour2020': '8TES9D45', 'williams2010': 'VP574WUC', 'barrett2015': '46JDNXCI',
    'guimera2005': '7JPI27RW', 'luppi2024': 'REU8S39W', 'yousefi2026': 'Y2PR4TAP', 'preller2018': 'FKCGI4M8',
    'preller2019': 'BMQUAZZM', 'rossi2021': 'QIFW63H4', 'alkhasli2019': 'G4FD42CZ', 'strafella2001': 'EPFJ2GFP',
    'castrillon2020': 'WGMDR94I', 'haber2010': 'M22ZHDIU', 'dataset2019': 'DPPRP476', 'esteban2019': 'IE83G8TQ',
    'power2012': 'SZE2MVS5', 'whitfield2012': 'QHCNZEN8', 'behzadi2007': 'R8JXUTW7', 'ciric2017': 'BMCTEN6D',
    'schaefer2018': 'Q5TVK98F', 'tian2020': '25Z8NV76', 'wu2013': 'EQQRBBJH', 'liardi2025': 'T6TBX7EW',
    'blackburne2026': 'BXEHFHMG', 'winkler2014': '77BPUKAG', 'wang2014': 'VZ72XB3J', 'hwang2017': 'W2TPIST2',
    'duecker2015': 'TXGBZF65',
}
assert set(KEYS) == set(ZOTERO_ITEM_KEYS), (set(KEYS) - set(ZOTERO_ITEM_KEYS), set(ZOTERO_ITEM_KEYS) - set(KEYS))


def author_parts(name):
    last, first = name.split(',', 1)
    tokens = re.findall(r"[A-Za-zÀ-ÿ]+", first)
    initials = []
    for token in tokens:
        initials.extend(list(token) if token.isupper() and len(token) <= 3 else [token[0]])
    return last.strip(), initials


def author_string(names, style):
    entries = []
    for name in names:
        last, initials = author_parts(name)
        entries.append(last + ', ' + ' '.join(c + '.' for c in initials) if style == 'apa' else last + ' ' + ''.join(initials))
    if style == 'apa':
        return ', '.join(entries[:-1]) + ', & ' + entries[-1] if len(entries) > 1 else entries[0]
    return ', '.join(entries[:6]) + (', et al.' if len(entries) > 6 else '.')


def apa_reference_key(key):
    r = REFS[key]
    authors = tuple((last.casefold(), ''.join(initials).casefold())
                    for last, initials in map(author_parts, r['bibauthors']))
    year = '' if r['year'] == 'n.d.' else str(r['year'])
    return authors, year, r['title'].casefold()


def format_number_ranges(nums):
    nums = sorted(nums)
    ranges = []
    start = prev = nums[0]
    for n in nums[1:]:
        if n == prev + 1:
            prev = n
        else:
            ranges.append(f'{start}–{prev}' if prev - start >= 2 else (f'{start}, {prev}' if prev == start + 1 else str(start)))
            start = prev = n
    ranges.append(f'{start}–{prev}' if prev - start >= 2 else (f'{start}, {prev}' if prev == start + 1 else str(start)))
    return '[' + ', '.join(ranges) + ']'


def format_citation_cluster(keys, style):
    if style == 'apa':
        ordered = sorted(keys, key=lambda k: REFS[k]['bibauthors'][0])
        chunks = []
        for k in ordered:
            names = REFS[k]['bibauthors']
            authors = names[0].split(',')[0] + (' et al.' if len(names) > 2 else ' & ' + names[1].split(',')[0] if len(names) == 2 else '')
            chunks.append(authors + ', ' + str(REFS[k]['year']))
        return ordered, '(' + '; '.join(chunks) + ')'
    ordered = sorted(keys, key=lambda k: NUMBERS[k])
    return ordered, format_number_ranges([NUMBERS[k] for k in ordered])


def csl_item_data(key):
    r = REFS[key]
    authors = [{'family': last.strip(), 'given': first.strip()} for last, first in (n.split(',', 1) for n in r['bibauthors'])]
    item_type = 'dataset' if key == 'dataset2019' else 'article' if key in {'yousefi2026', 'blackburne2026', 'williams2010'} else 'article-journal'
    data = {'id': NUMBERS[key], 'type': item_type, 'title': r['title'], 'author': authors}
    if r['year'] != 'n.d.':
        data['issued'] = {'date-parts': [[int(r['year'])]]}
    if key == 'dataset2019':
        data.update(publisher='OpenNeuro', version='Version 2.1.0', URL='https://doi.org/' + r['doi'])
    elif key == 'yousefi2026':
        data.update(publisher='bioRxiv', version='Version 1', URL='https://doi.org/' + r['doi'])
    elif key == 'blackburne2026':
        data.update(publisher='bioRxiv', version='Version 2', URL='https://doi.org/' + r['doi'])
    elif key == 'williams2010':
        data.update(publisher='arXiv', number='arXiv:1004.2515', URL='https://arxiv.org/abs/1004.2515')
    else:
        data['container-title'] = r['journal']
        data['container-title-short'] = ABBREVS.get(r['journal'], r['journal'])
        if r.get('volume'):
            data['volume'] = r['volume']
        if r.get('issue'):
            data['issue'] = r['issue']
        if r.get('pages'):
            data['page'] = r['pages']
    if r.get('doi'):
        data['DOI'] = r['doi']
    return data


def append_complex_field_start(paragraph, instr):
    begin_el = OxmlElement('w:fldChar')
    begin_el.set(qn('w:fldCharType'), 'begin')
    paragraph.add_run()._r.append(begin_el)
    instr_el = OxmlElement('w:instrText')
    instr_el.set(qn('xml:space'), 'preserve')
    instr_el.text = instr
    paragraph.add_run()._r.append(instr_el)
    sep_el = OxmlElement('w:fldChar')
    sep_el.set(qn('w:fldCharType'), 'separate')
    paragraph.add_run()._r.append(sep_el)


def append_complex_field_end(paragraph):
    end_el = OxmlElement('w:fldChar')
    end_el.set(qn('w:fldCharType'), 'end')
    paragraph.add_run()._r.append(end_el)


def add_zotero_citation(paragraph, keys, style, citation_idx):
    ordered, display = format_citation_cluster(keys, style)
    payload = {
        'citationID': f'zotcite{citation_idx:03d}',
        'properties': {'formattedCitation': display, 'plainCitation': display, 'noteIndex': 0},
        'citationItems': [
            {'id': NUMBERS[k], 'uris': [f'http://zotero.org/groups/{ZOTERO_GROUP_ID}/items/{ZOTERO_ITEM_KEYS[k]}'], 'itemData': csl_item_data(k)}
            for k in ordered
        ],
        'schema': 'https://github.com/citation-style-language/schema/raw/master/csl-citation.json',
    }
    append_complex_field_start(paragraph, ' ADDIN ZOTERO_ITEM CSL_CITATION ' + json.dumps(payload, ensure_ascii=False, separators=(',', ':')) + ' ')
    paragraph.add_run(display)
    append_complex_field_end(paragraph)


def inject_zotero_doc_prefs(docx_path, style):
    """Embed ZOTERO_PREF_* custom document properties into the saved .docx package."""
    style_id = 'http://www.zotero.org/styles/apa' if style == 'apa' else 'http://www.zotero.org/styles/vancouver-brackets'
    prefs_xml = (
        '<data data-version="3" zotero-version="10.0.8">'
        '<session id="tmsgwt01"/>'
        f'<style id="{style_id}" locale="en-US" hasBibliography="1" bibliographyStyleHasBeenSet="0"/>'
        '<prefs><pref name="fieldType" value="Field"/><pref name="automaticJournalAbbreviations" value="true"/></prefs>'
        '</data>'
    )
    chunks = [prefs_xml[i:i + 255] for i in range(0, len(prefs_xml), 255)]
    props_xml = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n'
        '<Properties xmlns="http://schemas.openxmlformats.org/officeDocument/2006/custom-properties" '
        'xmlns:vt="http://schemas.openxmlformats.org/officeDocument/2006/docPropsVTypes">'
        + ''.join(
            f'<property fmtid="{{D5CDD505-2E9C-101B-9397-08002B2CF9AE}}" pid="{i + 2}" name="ZOTERO_PREF_{i + 1}">'
            f'<vt:lpwstr>{xml_escape(chunk)}</vt:lpwstr></property>'
            for i, chunk in enumerate(chunks)
        )
        + '</Properties>'
    ).encode('utf-8')
    ct_ns = 'http://schemas.openxmlformats.org/package/2006/content-types'
    rel_ns = 'http://schemas.openxmlformats.org/package/2006/relationships'
    ET.register_namespace('', ct_ns)
    tmp_path = docx_path.with_suffix('.tmp.docx')
    with zipfile.ZipFile(docx_path, 'r') as zin, zipfile.ZipFile(tmp_path, 'w', zipfile.ZIP_DEFLATED) as zout:
        for info in zin.infolist():
            if info.filename == 'docProps/custom.xml':
                continue
            raw = zin.read(info.filename)
            if info.filename == '[Content_Types].xml':
                root_el = ET.fromstring(raw)
                if not any(el.get('PartName') == '/docProps/custom.xml' for el in root_el):
                    ET.SubElement(root_el, f'{{{ct_ns}}}Override', PartName='/docProps/custom.xml',
                                  ContentType='application/vnd.openxmlformats-officedocument.custom-properties+xml')
                raw = ET.tostring(root_el, encoding='utf-8', xml_declaration=True)
            elif info.filename == '_rels/.rels':
                ET.register_namespace('', rel_ns)
                root_el = ET.fromstring(raw)
                custom_type = 'http://schemas.openxmlformats.org/officeDocument/2006/relationships/custom-properties'
                if not any(el.get('Type') == custom_type for el in root_el):
                    used = {el.get('Id', '') for el in root_el}
                    idx = 1
                    while f'rId{idx}' in used:
                        idx += 1
                    ET.SubElement(root_el, f'{{{rel_ns}}}Relationship', Id=f'rId{idx}', Type=custom_type, Target='docProps/custom.xml')
                raw = ET.tostring(root_el, encoding='utf-8', xml_declaration=True)
            zout.writestr(info, raw)
        zout.writestr('docProps/custom.xml', props_xml)
    tmp_path.replace(docx_path)


def cite(text, style):
    return re.sub(r'\[@[^\]]+\]', lambda m: format_citation_cluster(re.findall(r'@([a-z]+\d+)', m[0]), style)[1], text)


def body_text(text, style):
    body = text.split('## Introduction\n', 1)[1].split('## Acknowledgements', 1)[0]
    return cite('\n'.join(x for x in body.splitlines() if not x.startswith('#')), style)


def add_inline(paragraph, text, style='apa', cite_state=None, italics=True):
    segments = re.split(r'(\[@[^\]]+\])', text) if cite_state is not None else [text]
    for seg in segments:
        if not seg:
            continue
        if cite_state is not None and seg.startswith('[@') and seg.endswith(']'):
            cite_state[0] += 1
            add_zotero_citation(paragraph, re.findall(r'@([a-z]+\d+)', seg), style, cite_state[0])
            continue
        seg = re.sub(r'\bp = ([.\d]+)', lambda m: 'p\u00a0=\u00a0' + m[1], seg)
        parts = re.split(r'(\*[^*]+\*|\b(?:p|N|SD|t|z|df)\b)', seg) if italics else [seg]
        for part in parts:
            if not part:
                continue
            if italics and len(part) > 2 and part.startswith('*') and part.endswith('*'):
                run = paragraph.add_run(part[1:-1])
                run.italic = True
            else:
                run = paragraph.add_run(part)
                if italics and part in {'p', 'N', 'SD', 't', 'z', 'df'}:
                    run.italic = True


def new_doc(lines=True, double_space=True):
    doc = Document()
    sec = doc.sections[0]
    sec.page_width = Inches(8.2677)
    sec.page_height = Inches(11.6929)
    sec.top_margin = sec.bottom_margin = Inches(.78)
    sec.left_margin = Inches(.90)
    sec.right_margin = Inches(.75)
    sec.header_distance = sec.footer_distance = Inches(.35)
    normal = doc.styles['Normal']
    normal.font.name = 'Times New Roman'
    normal.font.size = Pt(12)
    normal.font.color.rgb = RGBColor(0, 0, 0)
    normal.paragraph_format.line_spacing = 2.0 if double_space else 1.0
    normal.paragraph_format.space_after = Pt(6)
    normal.paragraph_format.widow_control = True
    for name, size in [('Title', 17), ('Heading 1', 13), ('Heading 2', 12)]:
        st = doc.styles[name]
        st.font.name = 'Times New Roman'
        st.font.size = Pt(size)
        st.font.color.rgb = RGBColor(0, 0, 0)
        st.font.bold = True
        st.paragraph_format.keep_with_next = True
        st.paragraph_format.line_spacing = 1.15
        st.paragraph_format.space_before = Pt(10 if name != 'Title' else 0)
        st.paragraph_format.space_after = Pt(6)
    for border in list(doc.styles._element.xpath('.//w:pBdr')):
        border.getparent().remove(border)
    for name in ['Normal', 'Title', 'Heading 1', 'Heading 2']:
        fonts = doc.styles[name].element.get_or_add_rPr().get_or_add_rFonts()
        for attr in list(fonts.attrib):
            if 'Theme' in attr or 'theme' in attr:
                del fonts.attrib[attr]
        for attr in ['ascii', 'hAnsi', 'cs', 'eastAsia']:
            fonts.set(qn('w:' + attr), 'Times New Roman')
    if lines:
        ln = OxmlElement('w:lnNumType')
        ln.set(qn('w:countBy'), '1')
        ln.set(qn('w:restart'), 'continuous')
        ln.set(qn('w:distance'), '220')
        sec._sectPr.append(ln)
    foot = sec.footer.paragraphs[0]
    foot.alignment = WD_ALIGN_PARAGRAPH.RIGHT
    fld = OxmlElement('w:fldSimple')
    fld.set(qn('w:instr'), 'PAGE')
    foot._p.append(fld)
    cp = doc.core_properties
    cp.author = 'Parsa Yousefi; Zain Salamor; Hector Taylor; Abigail Calder; Gregor Hasler'
    cp.last_modified_by = ''
    cp.title = 'Focal prefrontal magnetic stimulation rebalances cortico-subcortical global workspace roles while preserving global integrated information'
    cp.subject = 'Research Article'
    cp.comments = ''
    return doc


def make_table(doc, headers, rows, widths):
    table = doc.add_table(rows=1, cols=len(headers))
    table.autofit = False
    for c, w in zip(table.columns, widths):
        c.width = Inches(w)
    for cell, text in zip(table.rows[0].cells, headers):
        cell.text = text
    rep = OxmlElement('w:tblHeader')
    table.rows[0]._tr.get_or_add_trPr().append(rep)
    for row in rows:
        cells = table.add_row().cells
        for cell, text in zip(cells, row):
            cell.text = str(text)
    for i, row in enumerate(table.rows):
        trpr = row._tr.get_or_add_trPr()
        trpr.append(OxmlElement('w:cantSplit'))
        for j, cell in enumerate(row.cells):
            cell.width = Inches(widths[j])
            cell.vertical_alignment = WD_CELL_VERTICAL_ALIGNMENT.CENTER
            tcpr = cell._tc.get_or_add_tcPr()
            margins = OxmlElement('w:tcMar')
            for side, val in [('top', 85), ('bottom', 85), ('left', 90), ('right', 90)]:
                el = OxmlElement('w:' + side)
                el.set(qn('w:w'), str(val))
                el.set(qn('w:type'), 'dxa')
                margins.append(el)
            tcpr.append(margins)
            borders = OxmlElement('w:tcBorders')
            for side in ['top', 'bottom', 'left', 'right']:
                b = OxmlElement('w:' + side)
                b.set(qn('w:val'), 'single')
                b.set(qn('w:sz'), '4')
                b.set(qn('w:color'), 'D9D9D9')
                borders.append(b)
            tcpr.append(borders)
            if i == 0:
                shade = OxmlElement('w:shd')
                shade.set(qn('w:fill'), 'E9EDF1')
                tcpr.append(shade)
            for p in cell.paragraphs:
                p.paragraph_format.space_after = Pt(0)
                p.paragraph_format.line_spacing = 1
                p.alignment = WD_ALIGN_PARAGRAPH.LEFT if j == 0 else WD_ALIGN_PARAGRAPH.CENTER
                for r in p.runs:
                    r.font.size = Pt(10)
                    r.bold = i == 0
    p_spacer = doc.add_paragraph()
    p_spacer.paragraph_format.space_after = Pt(0)
    p_spacer.paragraph_format.line_spacing = 1
    return table


def notebook_table(doc, name, widths):
    from manuscript_notebook_support import verify_document_inputs
    verify_document_inputs(ROOT)
    tables = json.loads((ROOT / 'output/manuscript_notebook/manuscript_tables.json').read_text(encoding='utf-8'))
    data = tables[name]
    return make_table(doc, data['headers'], data['rows'], widths)


def main_table(doc):
    return notebook_table(doc, 'Table1', [1.42, 1.28, .72, 1.68, 1.35])


def supp_table_one(doc):
    return notebook_table(doc, 'TableS1', [1.18, 1.00, 1.47, .75, 2.05])


def supp_table_two(doc):
    return notebook_table(doc, 'TableS2', [1.75, .92, 1.28, .88, 1.62])


def supp_table_three(doc):
    return notebook_table(doc, 'TableS3', [2.15, 1.18, 1.72, 1.40])


def supp_table_four(doc):
    return notebook_table(doc, 'TableS4', [2.65, 1.9, 1.9])


def add_reference(doc, key, style='vancouver', is_first=False, is_last=False):
    r = REFS[key]
    p = doc.add_paragraph()
    p.paragraph_format.line_spacing = 1
    p.paragraph_format.space_after = Pt(3 if style == 'apa' else 5)
    if style == 'apa':
        p.paragraph_format.left_indent = Inches(.25)
        p.paragraph_format.first_line_indent = Inches(-.25)
    if is_first:
        append_complex_field_start(p, ' ADDIN ZOTERO_BIBL {"uncited":[],"omitted":[],"custom":[]} CSL_BIBLIOGRAPHY ')
    if style == 'apa':
        p.add_run(author_string(r['bibauthors'], 'apa') + f" ({r['year']}). ")
        if key == 'dataset2019':
            p.add_run(r['title'] + ' (Version 2.1.0)').italic = True
            p.add_run(' [Data set]. OpenNeuro. ')
        elif key in {'yousefi2026', 'blackburne2026'}:
            p.add_run(r['title']).italic = True
            p.add_run(' [Preprint]. bioRxiv. ')
        elif key == 'williams2010':
            p.add_run(r['title']).italic = True
            p.add_run(' [Preprint]. arXiv. ')
        else:
            p.add_run(r['title'] + '. ')
            p.add_run(r['journal'] + ', ' + r['volume']).italic = True
            p.add_run(('(' + r['issue'] + ')' if r.get('issue') else '') + ', ' + r['pages'] + '. ')
        p.add_run('https://doi.org/' + r['doi'])
    else:
        p.add_run(f"{NUMBERS[key]}. {author_string(r['bibauthors'], 'vancouver')} {r['title']}. ")
        if key == 'dataset2019':
            p.add_run('OpenNeuro [Data set]. Version 2.1.0. n.d. ')
        elif key == 'yousefi2026':
            p.add_run('bioRxiv [Preprint]. 2026. Version 1. ')
        elif key == 'blackburne2026':
            p.add_run('bioRxiv [Preprint]. 2026. Version 2. ')
        elif key == 'williams2010':
            p.add_run('arXiv [Preprint]. 2010. arXiv:1004.2515. ')
        else:
            journal_short = ABBREVS.get(r['journal'], r['journal'])
            vol_issue = r['volume'] + (f"({r['issue']})" if r.get('issue') else '') if r.get('volume') else ''
            locator = f"{vol_issue}:{r['pages']}" if vol_issue and r.get('pages') else (vol_issue or r.get('pages', ''))
            p.add_run(f"{journal_short}. {r['year']};{locator}. " if locator else f"{journal_short}. {r['year']}. ")
        p.add_run('doi:' + r['doi'])
    if is_last:
        append_complex_field_end(p)
    for run in p.runs:
        run.font.size = Pt(10 if style == 'apa' else 10.5)


def markdown_from_docx(docx_path, target, figures):
    doc = Document(docx_path)
    result = []
    figures_iter = iter(figures)
    for child in doc.element.body:
        if child.tag == qn('w:p'):
            p = Paragraph(child, doc)
            text = p.text.replace('\xa0', ' ').strip()
            if text:
                prefix = {'Title': '# ', 'Heading 1': '## ', 'Heading 2': '### '}.get(p.style.name, '')
                result.append(prefix + text)
            if child.xpath('.//pic:pic'):
                name = next(figures_iter)
                result.append('![' + name.replace('_', ' ') + '](figures/' + name + '.png)')
        elif child.tag == qn('w:tbl'):
            table = Table(child, doc)
            rows = [[c.text.replace('\n', ' ').replace('|', '\\|') for c in row.cells] for row in table.rows]
            result.append('\n'.join(['| ' + ' | '.join(rows[0]) + ' |',
                                     '| ' + ' | '.join(['---'] * len(rows[0])) + ' |'] +
                                    ['| ' + ' | '.join(row) + ' |' for row in rows[1:]]))
    target.write_text('\n\n'.join(result) + '\n', encoding='utf-8')


def build(text, style, name, supp=False):
    doc = new_doc(lines=not supp, double_space=not supp)
    wc = len(body_text(text, style).split()) if not supp else None
    abstract_wc = None
    if wc is not None:
        assert wc < 9000, (style, wc)
        abstract = text.split('## Abstract\n', 1)[1].split('\n\nKeywords:', 1)[0].strip()
        abstract_wc = len(abstract.split())
        assert abstract_wc <= 250, ('Abstract too long', abstract_wc)
    figures = {'FIGURE1': 'Figure_1_workspace_role_trajectories', 'FIGURE2': 'Figure_2_cortico_subcortical_contrasts'}
    cite_state = [0]
    source = cite(text, style) if supp else text
    for raw in source.split('\n\n'):
        block = raw.strip()
        if not block:
            continue
        if block == '{{FRONTMATTER}}':
            def add_front_para(chunks, space_after=4):
                p = doc.add_paragraph()
                p.paragraph_format.line_spacing = 1.15
                p.paragraph_format.space_after = Pt(space_after)
                for text_part, is_sup, is_bold in chunks:
                    run = p.add_run(text_part)
                    run.font.size = Pt(11)
                    if is_sup:
                        run.font.superscript = True
                    if is_bold:
                        run.bold = True
                return p

            add_front_para([('Article Type: ', False, True), ('Research Article', False, False)])
            add_front_para([('Running Title: ', False, True), ('Global workspace rebalancing after frontal TMS', False, False)], space_after=8)
            add_front_para([
                ('Parsa Yousefi', False, False), ('1,2,*', True, False), (', ', False, False),
                ('Zain Salamor', False, False), ('3', True, False), (', ', False, False),
                ('Hector Taylor', False, False), ('4', True, False), (', ', False, False),
                ('Abigail Calder', False, False), ('1,2', True, False), (', and ', False, False),
                ('Gregor Hasler', False, False), ('1,2,5', True, False),
            ], space_after=6)
            affiliations = [
                ('1', 'Molecular Psychiatry Lab, Faculty of Science and Medicine, University of Fribourg, Villars-sur-Glâne, Switzerland'),
                ('2', 'Fribourg Mental Health Network, Villars-sur-Glâne, Switzerland'),
                ('3', 'Department of Brain Sciences, Imperial College London, London, United Kingdom'),
                ('4', 'Department of Adult Psychiatry and Psychotherapy, University Hospital of Psychiatry Zurich, Zurich, Switzerland'),
                ('5', 'Lake Lucerne Institute, Vitznau, Switzerland'),
            ]
            for idx, (sup, aff) in enumerate(affiliations):
                add_front_para([(sup, True, False), (' ' + aff, False, False)], space_after=(8 if idx == len(affiliations) - 1 else 3))
            add_front_para([('*', True, False), (' Corresponding Author: ', False, True),
                            ('Parsa Yousefi, Molecular Psychiatry Lab / Fribourg Mental Health Network (RFSM), Chemin du Cardinal-Journet 3, 1752 Villars-sur-Glâne, Switzerland; Email: parsa.yousefi@unifr.ch', False, False)])
            add_front_para([('ORCID iDs: ', False, True),
                            ('Parsa Yousefi (0000-0003-3884-7592); Zain Salamor (0009-0006-5749-8155); Hector Taylor (0009-0002-8878-6361); Abigail Calder (0000-0001-9528-404X); Gregor Hasler (0000-0002-8311-0138)', False, False)])
            add_front_para([('Word Count: ', False, True),
                            (f'Main text {wc:,} words | Abstract {abstract_wc} words | 2 figures, 1 table, {len(KEYS)} references', False, False)], space_after=6)
            doc.add_page_break()
        elif block == '{{REFERENCES}}':
            order = sorted(KEYS, key=apa_reference_key) if style == 'apa' else KEYS
            for idx, key in enumerate(order):
                add_reference(doc, key, style=style, is_first=(idx == 0), is_last=(idx == len(order) - 1))
        elif block == '{{TABLE1}}':
            main_table(doc)
        elif block == '{{TABLES1}}':
            supp_table_one(doc)
        elif block == '{{TABLES2}}':
            supp_table_two(doc)
        elif block == '{{TABLES3}}':
            supp_table_three(doc)
        elif block == '{{TABLES4}}':
            supp_table_four(doc)
        elif block.startswith('{{'):
            tag = block.strip('{}')
            stem = figures[tag]
            p = doc.add_paragraph()
            p.alignment = WD_ALIGN_PARAGRAPH.CENTER
            p.paragraph_format.line_spacing = 1.0
            shape = p.add_run().add_picture(str(OUT / 'figures' / f'{stem}.png'), width=Inches(6.45))
            shape._inline.docPr.set('descr', {
                'FIGURE1': 'Four-panel paired trajectory plot across 21 healthy adults showing individual frontoparietal network (top, A-B) and subcortical (bottom, C-D) workspace broadcaster region counts before and after 1 Hz repetitive transcranial magnetic stimulation over left prefrontal cortex (left, A and C) and active superior temporal gyrus control (right, B and D). Mean frontoparietal broadcasters decrease by 1.62 regions and mean subcortical broadcasters increase by 5.10 regions after frontal stimulation, whereas mean control trajectories remain near zero (+0.24 and +1.33) with one extreme control outlier (s011) dropping from 28 to 8 frontoparietal broadcasters.',
                'FIGURE2': 'Three-panel forest plot of cortico-subcortical workspace role shifts and subcortical drivers. Panel A shows within-frontal post-minus-pre mean changes and 95% confidence intervals across 21 participants, highlighting decreased frontoparietal broadcasters (-1.62, p = .021), increased subcortical broadcasters (+5.10, p = .046), decreased subcortical gateways (-4.95, p = .046), and flat dorsal attention counts. Panel B compares frontal-minus-control contrasts for the full sample (N = 21) against leave-one-out sensitivity excluding participant s011 (N = 20), where frontoparietal broadcaster reductions (-3.00, p = .010) and gateway gains (+2.65, p = .040) reach family-wise significance. Panel C decomposes the +5.10 subcortical broadcaster increase across five Tian scale-4 structures, led by thalamus (+1.71), striatum (+1.71), and hippocampus (+1.29), with minimal change in amygdala (+0.38) and globus pallidus (0.00).',
            }[tag])
        elif block.startswith('# '):
            doc.add_paragraph(block[2:], style='Title')
        elif block.startswith('## '):
            heading = block[3:]
            if heading in ['Tables', 'Figure captions']:
                continue
            if supp and heading in [
                'Complete eight-network role inventory',
                'Anatomical decomposition of subcortical role switches',
                'Sensitivity analyses and whole-graph information measures',
                'Head-motion diagnostics',
            ]:
                doc.add_page_break()
            doc.add_heading(heading, level=1)
        elif block.startswith('### '):
            doc.add_heading(block[4:], level=2)
        else:
            is_caption = block.startswith(('Figure 1.', 'Figure 2.', 'Table 1.', 'Table S1.', 'Table S2.', 'Table S3.', 'Table S4.'))
            if not supp and is_caption:
                doc.add_page_break()
            p = doc.add_paragraph()
            add_inline(p, block, style=style, cite_state=(None if supp else cite_state))
            if is_caption:
                p.paragraph_format.keep_with_next = True
                p.paragraph_format.line_spacing = 1.15
                for run in p.runs:
                    run.font.size = Pt(10.5)
            elif block.startswith('Note.'):
                p.paragraph_format.line_spacing = 1.15
                for run in p.runs:
                    run.font.size = Pt(10)
            elif block.startswith('Keywords:'):
                p.paragraph_format.line_spacing = 1.15
                for run in p.runs:
                    run.font.size = Pt(10.5)
    out = OUT / name
    doc.save(out)
    if not supp:
        inject_zotero_doc_prefs(out, style)
    with zipfile.ZipFile(out) as z:
        xml = z.read('word/document.xml').decode()
        assert '{{' not in xml and '[@' not in xml
        assert xml.count('<pic:pic>') == (0 if supp else 2)
        assert ('w:lnNumType' in xml) == (not supp)
        if not supp:
            assert xml.count('ADDIN ZOTERO_ITEM CSL_CITATION') == cite_state[0] and cite_state[0] > 0
            assert xml.count('ADDIN ZOTERO_BIBL') == 1
            assert 'docProps/custom.xml' in z.namelist() and b'ZOTERO_PREF_1' in z.read('docProps/custom.xml')
    total_wc = sum(len(p.text.split()) for p in doc.paragraphs) + sum(len(c.text.split()) for t in doc.tables for row in t.rows for c in row.cells)
    if not supp:
        assert total_wc < 9000, (name, wc, total_wc)
    print(name, 'main_words', wc, 'abstract_words', abstract_wc, 'total_words', total_wc, 'citations', cite_state[0], 'tables', len(doc.tables), 'figures', len(doc.inline_shapes))
    return {'file': name, 'main_words': wc, 'abstract_words': abstract_wc, 'total_words': total_wc, 'citations': cite_state[0], 'tables': len(doc.tables), 'figures': len(doc.inline_shapes), 'sha256': hashlib.sha256(out.read_bytes()).hexdigest()}


if __name__ == '__main__':
    reports = [
        build(MAIN, 'vancouver', 'Manuscript_NoC.docx'),
        build(SUPP, 'vancouver', 'Supplement_NoC.docx', supp=True),
    ]
    markdown_from_docx(OUT / 'Manuscript_NoC.docx', OUT / 'manuscript_noc.md',
                       ['Figure_1_workspace_role_trajectories', 'Figure_2_cortico_subcortical_contrasts'])
    markdown_from_docx(OUT / 'Supplement_NoC.docx', OUT / 'supplement_noc.md', [])
    (OUT / 'source/reference_audit_noc.json').write_text(
        json.dumps({'references': {k: REFS[k] for k in KEYS}, 'count': len(KEYS)}, ensure_ascii=False, indent=2) + '\n',
        encoding='utf-8'
    )
    (OUT / 'source/build_receipt_noc.json').write_text(
        json.dumps({
            'journal': 'Neuroscience of Consciousness',
            'article_type': 'Research Article',
            'documents': reports,
            'analysis_source': 'notebooks/Manuscript_Analysis.ipynb',
            'tables_source': 'output/manuscript_notebook/manuscript_tables.json',
            'citation_style': 'Vancouver numbered square brackets [1, 2] with live Zotero CSL fields',
            'pending_author_fields': [],
        }, indent=2) + '\n',
        encoding='utf-8'
    )
