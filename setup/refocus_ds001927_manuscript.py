"""Keep the literature-motivated four-role result prominent; retain broad checks in SI.

This is an editorial change only. Run after revise_ds001927_manuscript.py and
before build_ds001927_manuscript_documents.py with TMS_MANUSCRIPT_OUT set.
"""
from pathlib import Path
import hashlib
import json
import shutil

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'manuscript/ds001927_brief_report/20261130_revised'
BACKUP = OUT / 'qa/before_focused_presentation'
BACKUP.mkdir(parents=True, exist_ok=True)


def original(name):
    saved = BACKUP / name
    if not saved.exists():
        shutil.copy2(OUT / name, saved)
    return saved.read_text(encoding='utf-8')


def replace_once(text, old, new):
    assert text.count(old) == 1, (old, text.count(old))
    return text.replace(old, new, 1)


for name in ['TMS_Workspace_Submission_Package.zip', 'build_receipt.json']:
    if not (BACKUP / name).exists():
        shutil.copy2(OUT / name, BACKUP / name)

main = original('manuscript_source.md')
for old, new in [
    ('The exploratory within-frontal result had p = .053 across all 16 network-role outcomes, diminished under stricter coverage, and remained negative but imprecise at a longer lag.',
     'The exploratory within-frontal result diminished under stricter coverage and remained negative but imprecise at a longer lag.'),
    ('We additionally report the within-frontal broadcaster result across all 16 network-role outcomes.',
     'Broader correction-family sensitivity checks are reported in Supplementary Table S2.'),
    ('corrected p = .021 (Figures 1 and 2). The same within-frontal result had p = .053 across all 16 network-role outcomes.',
     'focused maximum-t p = .021 (Figures 1 and 2).'),
    ('The association survived focused correction and age/sex adjustment, but not the broader 16-role correction.',
     'The association survived the focused FPN/DAN maximum-t correction and age/sex adjustment.'),
]:
    main = replace_once(main, old, new)
assert '.053' not in main
assert 'after inspecting those results' in main
assert 'corrected p = .429' in main
(OUT / 'manuscript_source.md').write_text(main, encoding='utf-8')

supp = original('supplement_source.md')
supp = replace_once(supp,
    'Note. Values are two-sided maximum-t FWER p values. The 16-role family includes both roles across eight networks. Families overlap and are not independent confirmations.',
    'Note. All p values use two-sided maximum-t correction. The eight-network × two-role sensitivity family gives p = .053 for the within-frontal FPN broadcaster decrease (−1.62 regions), versus p = .021 for the focused FPN/DAN family. The result therefore does not meet the 5% FWER threshold across all networks. Overlapping families are not independent confirmations.')
(OUT / 'supplement_source.md').write_text(supp, encoding='utf-8')

response = original('Response_to_Reviewer.txt')
response = replace_once(response,
    'The requested broader within-frontal result has been added to the abstract, Results, and Table S2: the FPN broadcaster estimate remains −1.62 regions, with maxT p = .053 across all 16 network-role outcomes, compared with p = .021 across the four focused outcomes. The focused correction is retained, and both families are reported.',
    'The four-outcome FPN/DAN maximum-t analysis remains the main reported workspace-role result because it addresses the literature-motivated network question. The requested broader within-frontal sensitivity check is reported in Table S2 and its note, with a pointer from the main Methods and sensitivity Results: the FPN broadcaster estimate remains −1.62 regions, with maxT p = .053 across all 16 network-role outcomes, compared with p = .021 across the four focused outcomes. The broader check addresses correction across every network; it is not an additional correction applied to the focused p value. Both families and the exploratory analysis chronology remain explicit.')
(OUT / 'Response_to_Reviewer.txt').write_text(response, encoding='utf-8')

readme = original('SUBMISSION_README.md')
readme += ('\n## Focused presentation\n\n'
    'The main reported workspace-role finding uses the four-outcome FPN/DAN maximum-t family. '
    'The broader 16-role p=.053 check is retained in Supplementary Table S2 and its note, '
    'with a main-text pointer. The exploratory timing and the unsupported active-control '
    'comparison remain in the main paper. This editorial update reruns no statistical analysis '
    'and changes no estimates, p values, participants, or correction definitions.\n')
(OUT / 'SUBMISSION_README.md').write_text(readme, encoding='utf-8')

receipt = {
    'date': '2026-11-30',
    'scope': 'Editorial placement only; no new analyses or changed inferential families.',
    'main_result_family': 'FPN and DAN, gateways and broadcasters; four-role maxT.',
    'supplementary_sensitivity': 'Eight networks, gateways and broadcasters; 16-role maxT, p=.053 in Table S2.',
    'retained_in_main': ['Focused p=.021', 'Outcome-informed timing', 'Active-control contrast p=.429', 'Coverage/lag and motion limitations'],
    'source_sha256': {n: hashlib.sha256((BACKUP / n).read_bytes()).hexdigest()
                      for n in ['manuscript_source.md', 'supplement_source.md', 'Response_to_Reviewer.txt', 'SUBMISSION_README.md']},
}
(OUT / 'focused_presentation_receipt.json').write_text(json.dumps(receipt, indent=2) + '\n', encoding='utf-8')
shutil.copy2(__file__, OUT / 'supplementary_data/code_snapshot/refocus_ds001927_manuscript.py')
print('Focused presentation updated; no numerical analyses run.')
