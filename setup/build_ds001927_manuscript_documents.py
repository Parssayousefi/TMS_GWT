"""Build the current TMS brief report using the bundled document runtime."""
from pathlib import Path
import hashlib
import json
import os
import re
import shutil
import zipfile
import pandas as pd
from docx import Document
from docx.shared import Inches, Pt, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_CELL_VERTICAL_ALIGNMENT
from docx.oxml import OxmlElement
from docx.oxml.ns import qn

ROOT = Path(__file__).resolve().parents[1]
OUT = Path(os.environ.get('TMS_MANUSCRIPT_OUT',str(ROOT / 'manuscript/ds001927_brief_report/20261130')))
REFERENCE_LIBRARY = ROOT / 'manuscript/current/citation_library.json'
if not REFERENCE_LIBRARY.exists():
    REFERENCE_LIBRARY = ROOT / 'manuscript/aachen_brief_report/reference_audit.json'
REFS = json.loads(REFERENCE_LIBRARY.read_text(encoding='utf-8'))['references']

def ref(authors, title, journal, year, volume, pages, doi, issue=''):
    return dict(bibauthors=authors, title=title, journal=journal, year=year, volume=volume, pages=pages, doi=doi, issue=issue)

REFS.update({
    'mashour2020': ref(['Mashour, George A.','Roelfsema, Pieter','Changeux, Jean-Pierre','Dehaene, Stanislas'],
        'Conscious processing and the global neuronal workspace hypothesis','Neuron',2020,'105','776–798','10.1016/j.neuron.2020.01.026','5'),
    'castrillon2020': ref(['Castrillon, Gabriel','Sollmann, Nico','Kurcyus, Katarzyna','Razi, Adeel','Krieg, Sandro M.','Riedl, Valentin'],
        'The physiological effects of noninvasive brain stimulation fundamentally differ across the human cortex','Science Advances',2020,'6','eaay2739','10.1126/sciadv.aay2739','5'),
    'dataset2019': ref(['Castrillon, Gabriel','Sollmann, Nico','Kurcyus, Katarzyna','Razi, Adeel','Krieg, Sandro M.','Riedl, Valentin'],
        'The physiological effects of non-invasive brain stimulation fundamentally differ across the human cortex','OpenNeuro','n.d.','','Version 2.1.0','10.18112/openneuro.ds001927.v2.1.0'),
    'preller2018': ref(['Preller, Katrin H.','Burt, Joshua B.','Ji, Jie Lisa','Schleifer, Charles H.','Adkinson, Brendan D.','Stämpfli, Philipp','Seifritz, Erich','Repovs, Grega','Krystal, John H.','Murray, John D.','Vollenweider, Franz X.','Anticevic, Alan'],
        'Changes in global and thalamic brain connectivity in LSD-induced altered states of consciousness are attributable to the 5-HT2A receptor','eLife',2018,'7','e35082','10.7554/eLife.35082'),
    'luppi2022': ref(['Luppi, Andrea I.','Mediano, Pedro A. M.','Rosas, Fernando E.','Holland, Negin','Fryer, Tim D.','O’Brien, John T.','Rowe, James B.','Menon, David K.','Bor, Daniel','Stamatakis, Emmanuel A.'],
        'A synergistic core for human brain evolution and cognition','Nature Neuroscience',2022,'25','771–782','10.1038/s41593-022-01070-0','6'),
})
TITLE_OVERRIDES={
    'yousefi2026':'Psychedelics restructure the global workspace of consciousness',
    'whitfield2012':'CONN: A functional connectivity toolbox for correlated and anticorrelated brain networks',
    'schaefer2018':'Local-global parcellation of the human cerebral cortex from intrinsic functional connectivity MRI',
}
for key,title in TITLE_OVERRIDES.items(): REFS[key]['title']=title
ABBREVS={'Science Advances':'Sci Adv','Nature Neuroscience':'Nat Neurosci','Nature Methods':'Nat Methods',
    'Proceedings of the National Academy of Sciences':'Proc Natl Acad Sci U S A','NeuroImage':'Neuroimage',
    'Medical Image Analysis':'Med Image Anal','Brain Connectivity':'Brain Connect','Cerebral Cortex':'Cereb Cortex'}

MAIN=(OUT/'manuscript_source.md').read_text(encoding='utf-8')
SUPP=(OUT/'supplement_source.md').read_text(encoding='utf-8')
KEYS=list(dict.fromkeys(re.findall(r'@([a-z]+\d+)',MAIN)))
assert set(KEYS)<=set(REFS)
NUMBERS={k:i+1 for i,k in enumerate(KEYS)}

def author_parts(name):
    last,first=name.split(',',1)
    tokens=re.findall(r"[A-Za-zÀ-ÿ]+",first)
    initials=[]
    for token in tokens:
        initials.extend(list(token) if token.isupper() and len(token)<=3 else [token[0]])
    return last.strip(), initials

def author_string(names, style):
    entries=[]
    for name in names:
        last, initials=author_parts(name)
        entries.append(last+', '+' '.join(c+'.' for c in initials) if style=='apa' else last+' '+''.join(initials))
    if style=='apa':
        return ', '.join(entries[:-1])+', & '+entries[-1] if len(entries)>1 else entries[0]
    return ', '.join(entries[:6])+(', et al.' if len(entries)>6 else '.')

def apa_reference_key(key):
    r=REFS[key]
    authors=tuple((last.casefold(), ''.join(initials).casefold())
                  for last,initials in map(author_parts,r['bibauthors']))
    year='' if r['year']=='n.d.' else str(r['year'])
    return authors, year, r['title'].casefold()

def cite(text, style):
    def replacement(m):
        keys=re.findall(r'@([a-z]+\d+)',m[0])
        if style=='frontiers':return '('+', '.join(str(n) for n in sorted(NUMBERS[k] for k in keys))+')'
        chunks=[]
        for k in sorted(keys,key=lambda k:REFS[k]['bibauthors'][0]):
            names=REFS[k]['bibauthors']
            authors=names[0].split(',')[0]+(' et al.' if len(names)>2 else ' & '+names[1].split(',')[0] if len(names)==2 else '')
            chunks.append(authors+', '+str(REFS[k]['year']))
        return '('+'; '.join(chunks)+')'
    return re.sub(r'\[@[^\]]+\]',replacement,text)

def body_text(text,style):
    body=text.split('## Introduction\n',1)[1].split('## Data availability statement',1)[0]
    return cite('\n'.join(x for x in body.splitlines() if not x.startswith('#')),style)

def add_inline(paragraph,text,italics=True):
    # Preserve Greek and mathematical symbols; statistical symbols use APA italics.
    text=re.sub(r'\bp = ([.\d]+)',lambda m:'p\u00a0=\u00a0'+m[1],text)
    parts=re.split(r'(\b(?:p|N|SD|t)\b)',text) if italics else [text]
    for part in parts:
        run=paragraph.add_run(part)
        if italics and part in {'p','N','SD','t'}:run.italic=True

def new_doc(lines=True):
    doc=Document()
    sec=doc.sections[0]
    sec.page_width=Inches(8.2677);sec.page_height=Inches(11.6929)
    sec.top_margin=sec.bottom_margin=Inches(.78)
    sec.left_margin=Inches(.90);sec.right_margin=Inches(.75)
    sec.header_distance=sec.footer_distance=Inches(.35)
    normal=doc.styles['Normal'];normal.font.name='Times New Roman';normal.font.size=Pt(12)
    normal.font.color.rgb=RGBColor(0,0,0)
    normal.paragraph_format.line_spacing=1
    normal.paragraph_format.space_after=Pt(6)
    normal.paragraph_format.widow_control=True
    for name,size in [('Title',17),('Heading 1',13),('Heading 2',12)]:
        st=doc.styles[name];st.font.name='Times New Roman';st.font.size=Pt(size)
        st.font.color.rgb=RGBColor(0,0,0);st.font.bold=True
        st.paragraph_format.keep_with_next=True
        st.paragraph_format.space_before=Pt(10 if name!='Title' else 0)
        st.paragraph_format.space_after=Pt(6)
    # The packaged blank template has a decorative Title border and theme fonts.
    # Remove both so the manuscript retains a plain, black APA-compatible title.
    for border in list(doc.styles._element.xpath('.//w:pBdr')):
        border.getparent().remove(border)
    for name in ['Normal','Title','Heading 1','Heading 2']:
        fonts=doc.styles[name].element.get_or_add_rPr().get_or_add_rFonts()
        for attr in list(fonts.attrib):
            if 'Theme' in attr or 'theme' in attr:del fonts.attrib[attr]
        for attr in ['ascii','hAnsi','cs','eastAsia']:fonts.set(qn('w:'+attr),'Times New Roman')
    if lines:
        ln=OxmlElement('w:lnNumType');ln.set(qn('w:countBy'),'1');ln.set(qn('w:restart'),'continuous');ln.set(qn('w:distance'),'220')
        sec._sectPr.append(ln)
    foot=sec.footer.paragraphs[0];foot.alignment=WD_ALIGN_PARAGRAPH.RIGHT
    fld=OxmlElement('w:fldSimple');fld.set(qn('w:instr'),'PAGE');foot._p.append(fld)
    cp=doc.core_properties;cp.author='';cp.last_modified_by='';cp.title='Fewer frontoparietal workspace broadcasters after frontal magnetic stimulation';cp.subject='Brief Research Report';cp.comments=''
    return doc

def make_table(doc, headers, rows, widths):
    table=doc.add_table(rows=1,cols=len(headers));table.autofit=False
    for c,w in zip(table.columns,widths):c.width=Inches(w)
    for cell,text in zip(table.rows[0].cells,headers):cell.text=text
    rep=OxmlElement('w:tblHeader');table.rows[0]._tr.get_or_add_trPr().append(rep)
    for row in rows:
        cells=table.add_row().cells
        for cell,text in zip(cells,row):cell.text=str(text)
    for i,row in enumerate(table.rows):
        trpr=row._tr.get_or_add_trPr();trpr.append(OxmlElement('w:cantSplit'))
        for j,cell in enumerate(row.cells):
            cell.width=Inches(widths[j]);cell.vertical_alignment=WD_CELL_VERTICAL_ALIGNMENT.CENTER
            tcpr=cell._tc.get_or_add_tcPr()
            margins=OxmlElement('w:tcMar')
            for side,val in [('top',85),('bottom',85),('left',90),('right',90)]:
                el=OxmlElement('w:'+side);el.set(qn('w:w'),str(val));el.set(qn('w:type'),'dxa');margins.append(el)
            tcpr.append(margins)
            borders=OxmlElement('w:tcBorders')
            for side in ['top','bottom','left','right']:
                b=OxmlElement('w:'+side);b.set(qn('w:val'),'single');b.set(qn('w:sz'),'4');b.set(qn('w:color'),'D9D9D9');borders.append(b)
            tcpr.append(borders)
            if i==0:
                shade=OxmlElement('w:shd');shade.set(qn('w:fill'),'E9EDF1');tcpr.append(shade)
            for p in cell.paragraphs:
                p.paragraph_format.space_after=Pt(0);p.paragraph_format.line_spacing=1
                p.alignment=WD_ALIGN_PARAGRAPH.LEFT if j==0 else WD_ALIGN_PARAGRAPH.CENTER
                for r in p.runs:r.font.size=Pt(10);r.bold=i==0
    doc.add_paragraph().paragraph_format.space_after=Pt(0)
    return table

def pval(x):return '< .001' if x<.001 else f'{x:.3f}'.lstrip('0')

def main_table(doc):
    d=pd.read_csv(OUT/'supplementary_data/pid_inventory.csv')
    r=pd.read_csv(OUT/'supplementary_data/original_role_inventory.csv')
    # The original table uses named primary measures; inspect exact schema through assertions.
    primary=d.query("family == 'primary'")
    rows=[]
    for key,label in [('primary50__phi_r','Integration ΦR'),('primary50__storage','Information storage')]:
        v=primary.loc[primary.metric.eq(key)].iloc[0]
        rows.append([label,f'{v.estimate:+.5f}',f'[{v.marginal_ci_low:.5f}, {v.marginal_ci_high:.5f}]',pval(v.p_fwer),'2'])
    for key,label in [('mean_redundancy_pc','Redundancy participation'),('mean_synergy_pc','Synergy participation')]:
        v=r.query("variant == 'primary50_lag1' and family == 'literature_signature' and site == 'fro' and metric == @key").iloc[0]
        rows.append([label,f'{v.estimate:+.5f}',f'[{v.marginal_ci_low:.5f}, {v.marginal_ci_high:.5f}]',pval(v.p_fwer),'4'])
    return make_table(doc,['Outcome','Estimate','95% CI','FWER p','Family size'],rows,[1.55,.85,2.45,.80,.80])

def supp_table_one(doc):
    f=pd.read_csv(OUT/'supplementary_data/focused_roles.csv')
    a=pd.read_csv(OUT/'supplementary_data/age_sex_inventory.csv')
    rows=[]
    for var,label in [('primary50_lag1','Main graph and lag'),('primary80_lag1','80% coverage'),('primary50_lag2','Lag two samples')]:
        rr=[]
        for c in ['fro_post_minus_pre','fro_minus_ctr']:
            v=f.query("variant == @var and family == 'roles_four' and contrast == @c and metric == 'broadcasters_FPN'").iloc[0]
            rr += [f'{v.estimate:+.2f} [{v.ci_low:.2f}, {v.ci_high:.2f}]',pval(v.p_fwer)]
        rows.append([label]+rr)
    rr=[]
    for c in ['fro_post_minus_pre','fro_minus_ctr']:
        v=a.query("source == 'focused_roles' and variant == 'primary50_lag1' and family == 'roles_four' and contrast == @c and metric == 'broadcasters_FPN'").iloc[0]
        rr += [f'{v.estimate:+.2f} [{v.ci_low:.2f}, {v.ci_high:.2f}]',pval(v.p_fwer_adjusted)]
    rows.insert(1,['Age and sex adjusted']+rr)
    return make_table(doc,['Analysis','Frontal change [95% CI]','FWER p','Site contrast [95% CI]','FWER p'],rows,[1.38,1.93,.60,1.93,.61])

def supp_table_two(doc):
    rows=[
        ['FPN broadcasters, frontal–control','−1.86','.919','16 network-role tests'],
        ['FPN gateways, frontal–control','+1.48','.979','16 network-role tests'],
        ['FPN redundancy PC, frontal change','−0.005122','.347','2 participation measures'],
        ['FPN synergy PC, frontal change','+0.000323','.414','2 participation measures'],
        ['FPN redundancy PC, frontal–control','−0.010832','.247','2 participation measures'],
        ['FPN synergy PC, frontal–control','−0.000129','.952','2 participation measures'],
        ['DAN gateways, occipital–control','+0.71','.048 / .055','4 gateway / 8 role tests'],
        ['Outside source synergy, frontal–control','−0.003635','.997','3 information measures'],
    ]
    if (OUT/'supplementary_data/reviewer_response/frontal_broad_16_role_tests.csv').exists():
        broad=pd.read_csv(OUT/'supplementary_data/reviewer_response/frontal_broad_16_role_tests.csv')
        v=broad.query("metric=='broadcasters_FPN'").iloc[0]
        rows.insert(0,['FPN broadcasters, frontal change',f'{v.estimate:+.2f}',pval(v.p_fwer),'16 network-role tests'])
    return make_table(doc,['Outcome and contrast','Estimate','FWER p','Correction family'],rows,[2.65,.9,.85,2.05])

def supp_table_three(doc):
    d=pd.read_csv(OUT/'supplementary_data/reviewer_response/motion_condition_summary.csv').set_index(['site','time'])
    rows=[]
    for site,label in [('fro','Frontal'),('ctr','Control')]:
        for time,tlabel in [('pre','before'),('post','after')]:
            v=d.loc[(site,time)]
            rows.append([f'{label} {tlabel}',f'{v.mean_fd_mm:.3f} ({v.sd_fd_mm:.3f})',
                         f'{v.mean_high_fd_percent:.2f} ({v.sd_high_fd_percent:.2f})'])
    return make_table(doc,['Condition','Mean FD (mm)','High-FD frames (%)'],rows,[2.65,1.9,1.9])

def add_reference(doc,key,style):
    r=REFS[key];p=doc.add_paragraph();p.paragraph_format.line_spacing=1
    p.paragraph_format.space_after=Pt(3 if style=='apa' else 7)
    if style=='apa':
        p.paragraph_format.left_indent=Inches(.25);p.paragraph_format.first_line_indent=Inches(-.25)
        p.add_run(author_string(r['bibauthors'],style)+f" ({r['year']}). ")
        if key=='dataset2019':
            p.add_run(r['title']+' (Version 2.1.0)').italic=True
            p.add_run(' [Data set]. OpenNeuro. ')
        elif key=='yousefi2026':
            p.add_run(r['title']).italic=True;p.add_run(' [Preprint]. bioRxiv. ')
        else:
            p.add_run(r['title']+'. ');p.add_run(r['journal']+', '+r['volume']).italic=True
            p.add_run(('('+r['issue']+')' if r.get('issue') else '')+', '+r['pages']+'. ')
        p.add_run('https://doi.org/'+r['doi'])
    else:
        p.add_run(str(NUMBERS[key])+'. '+author_string(r['bibauthors'],style)+' '+r['title']+'. ')
        if key=='dataset2019':p.add_run('OpenNeuro [dataset]. Version 2.1.0 (n.d.). ')
        elif key=='yousefi2026':p.add_run('bioRxiv [preprint] (2026). Version 1. ')
        else:p.add_run(ABBREVS.get(r['journal'],r['journal'])+f" ({r['year']}) {r['volume']}:{r['pages']}. ")
        p.add_run('doi: '+r['doi'])
    for run in p.runs:run.font.size=Pt(10 if style=='apa' else 10.5)

def build(text,style,name,supp=False):
    doc=new_doc(lines=not supp)
    wc=len(body_text(text,style).split()) if not supp else None
    if wc is not None:assert 3000<=wc<=4000,(style,wc)
    figures={'FIGURE1':'Figure_1_individual_FPN_roles','FIGURE2':'Figure_2_focused_role_contrasts','FIGURES1':'Figure_S1_workspace_composition'}
    source=cite(text,style)
    resolved=[]
    for raw in source.split('\n\n'):
        block=raw.strip()
        if not block:continue
        if block=='{{FRONTMATTER}}':
            abstract=text.split('## Abstract\n',1)[1].split('\n\nKeywords:',1)[0].strip()
            for s in ['Brief Research Report',f'Main text: {wc:,} words | Abstract: {len(abstract.split())} words | 2 figures and 1 table']:
                p=doc.add_paragraph(s);p.paragraph_format.space_after=Pt(4)
                for run in p.runs:run.font.size=Pt(10.5)
        elif block=='{{REFERENCES}}':
            order=sorted(KEYS,key=apa_reference_key) if style=='apa' else KEYS
            for key in order:add_reference(doc,key,style)
        elif block=='{{TABLE1}}':main_table(doc)
        elif block=='{{TABLES1}}':supp_table_one(doc)
        elif block=='{{TABLES2}}':supp_table_two(doc)
        elif block=='{{TABLES3}}':supp_table_three(doc)
        elif block.startswith('{{'):
            tag=block.strip('{}');stem=figures[tag]
            p=doc.add_paragraph();p.alignment=WD_ALIGN_PARAGRAPH.CENTER
            shape=p.add_run().add_picture(str(OUT/'figures'/f'{stem}.png'),width=Inches(6.45))
            shape._inline.docPr.set('descr',{'FIGURE1':'Individual before and after FPN broadcaster and gateway counts for 21 participants at frontal and active control sites.',
                'FIGURE2':'Mean changes and marginal confidence intervals for FPN and DAN roles. Frontal broadcaster change has corrected p .021; its active-site contrast has p .429.',
                'FIGURES1':'Workspace composition in the fixed HCP reference and independently derived TMS baseline, overall Dice .738. The revised figure also shows minimum functional-mask coverage distributions across 84 scans.'}[tag])
        elif block.startswith('# '):doc.add_paragraph(block[2:],style='Title')
        elif block.startswith('## '):
            heading=block[3:]
            if heading in ['Tables','Figure captions']:continue
            if supp and heading in ['Additional analyses','Baseline workspace correspondence',
                                    'Additional analyses and motion diagnostics','Workspace correspondence and coverage']:doc.add_page_break()
            doc.add_heading(heading,level=1)
        elif block.startswith('### '):doc.add_heading(block[4:],level=2)
        else:
            is_caption=block.startswith(('Figure 1.','Figure 2.','Table 1.','Figure S1.','Table S1.','Table S2.','Table S3.'))
            if not supp and is_caption:doc.add_page_break()
            p=doc.add_paragraph();add_inline(p,block)
            if is_caption:
                p.paragraph_format.keep_with_next=True
                for run in p.runs:run.font.size=Pt(10.5)
            if block.startswith('Note.'):
                for run in p.runs:run.font.size=Pt(10)
            if block.startswith('Keywords:'):
                for run in p.runs:run.font.size=Pt(10.5)
        resolved.append(block)
    out=OUT/name;doc.save(out)
    with zipfile.ZipFile(out) as z:
        xml=z.read('word/document.xml').decode()
        assert '{{' not in xml and '[@' not in xml
        assert xml.count('<pic:pic>')==(1 if supp else 2)
        assert ('w:lnNumType' in xml)==(not supp)
    print(name,'words',wc,'tables',len(doc.tables),'figures',len(doc.inline_shapes))
    return {'file':name,'main_words':wc,'tables':len(doc.tables),'figures':len(doc.inline_shapes),'sha256':hashlib.sha256(out.read_bytes()).hexdigest()}

def package_data():
    snapshot=OUT/'supplementary_data/code_snapshot';snapshot.mkdir(exist_ok=True)
    selected=['analyse_ds001927_workspace_roles.py','analyse_ds001927_focused_followup.py','analyse_ds001927_age_sex.py',
              'analyse_ds001927_fpn_participation.py','run_ds001927_pid.py','verify_ds001927_workspace_roles.py',
              'verify_ds001927_focused_followup.py','check_ds001927_role_ties_and_dice.py','prepare_ds001927_manuscript_assets.py',
              'build_ds001927_manuscript_documents.py']
    for name in selected:shutil.copy2(ROOT/'setup'/name,snapshot/name)
    shutil.copy2(ROOT/'pipeline/scripts/analysis/tms_publication.py',snapshot/'tms_publication.py')
    for key,path in {'regional_roles':'output/ds001927_workspace_roles_20261129/regional_roles.csv',
                     'scan_fpn_participation':'output/ds001927_fpn_participation_20261130/scan_fpn_participation.csv',
                     'age_sex_demographics':'output/ds001927_age_sex_20261130/analysis_demographics.csv'}.items():
        shutil.copy2(ROOT/path,OUT/'supplementary_data'/f'{key}.csv')
    shutil.copy2(OUT/'asset_receipt.json',OUT/'supplementary_data/source_hashes.json')
    (OUT/'supplementary_data/README.txt').write_text('All scalar data derive from public ds001927 v2.1.0. The participant is the unit of inference.\n'
        'Original and focused correction families overlap; their p values are not independent corroborations.\n'
        'code_snapshot preserves relevant scripts; pipeline execution requires the full project layout and dependencies.\n'
        'See the main manuscript and Supplementary Material for interpretation and quality limits.\n',encoding='utf-8')
    with zipfile.ZipFile(OUT/'Supplementary_Data_1.zip','w',zipfile.ZIP_DEFLATED) as z:
        for p in sorted((OUT/'supplementary_data').rglob('*')):
            if p.is_file():z.write(p,p.relative_to(OUT/'supplementary_data'))
    with zipfile.ZipFile(OUT/'Submission_Figures.zip','w',zipfile.ZIP_DEFLATED) as z:
        for p in sorted((OUT/'figures').glob('*.tiff')):z.write(p,p.name)

if __name__=='__main__':
    reports=[build(MAIN,'apa','TMS_Workspace_Brief_Report_APA.docx'),
             build(MAIN,'frontiers','TMS_Workspace_Brief_Report_Frontiers.docx'),
             build(SUPP,'frontiers','TMS_Workspace_Supplement.docx',supp=True)]
    package_data()
    (OUT/'reference_audit.json').write_text(json.dumps({'references':{k:REFS[k] for k in KEYS},'count':len(KEYS)},ensure_ascii=False,indent=2),encoding='utf-8')
    (OUT/'build_receipt.json').write_text(json.dumps({'documents':reports,'no_new_inference':not (OUT/'revision_log.json').exists(),
        'revision_scope':'If revised: one additional within-frontal 16-role maxT family; descriptive motion/coverage summaries; no imaging, PID, or role recomputation and no added motion covariate.',
        'pending_author_fields':['byline and affiliations','correspondence','funding','conflicts','contributions','secondary ethics determination'],
        'citation_styles':'APA author-date reading copy; Frontiers numbered submission copy'},indent=2),encoding='utf-8')
