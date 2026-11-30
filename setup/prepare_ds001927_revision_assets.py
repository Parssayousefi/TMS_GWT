"""Combine existing workspace and frozen coverage summaries in one supplement figure."""
from pathlib import Path
import hashlib
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from PIL import Image

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'manuscript/ds001927_brief_report/20261130_revised'
NETS=['VIS','SMN','DAN','VAN','LIM','FPN','DMN','SUB']

def main():
    composition=ROOT/'output/ds001927_focused_followup_20261130/workspace_network_composition.csv'
    coverage=OUT/'supplementary_data/reviewer_response/parcel_coverage_and_workspace.csv'
    d=pd.read_csv(composition)
    cov=pd.read_csv(coverage)
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.spines.top':False,'axes.spines.right':False,
                         'axes.labelsize':11,'xtick.labelsize':11,'ytick.labelsize':11,'legend.fontsize':10.5})
    fig,axes=plt.subplots(1,2,figsize=(8.4,4.5),gridspec_kw={'width_ratios':[1.15,1]})
    a,b=axes
    x=np.arange(8)
    for offset,condition,label,color in [(-.18,'frozen_hcp_same_coverage','HCP reference','#8b4c96'),
                                        (.18,'baseline_mean','TMS baseline','#1b7189')]:
        block=d.query("coverage=='primary50' and condition==@condition").set_index('network').reindex(NETS)
        assert block.percent_network_in_workspace.notna().all()
        a.bar(x+offset,block.percent_network_in_workspace,.34,label=label,color=color)
    a.set_xticks(x,NETS,rotation=45,ha='right')
    a.set_ylabel('Eligible network regions\nin workspace (%)')
    a.set_ylim(0,110)
    a.legend(loc='upper left',bbox_to_anchor=(-.02,1.24),frameon=False)
    a.text(-.20,1.25,'A',transform=a.transAxes,fontsize=13,fontweight='bold')
    fpn=cov.query("network_short=='FPN' and frozen_hcp_workspace")
    for data,label,color in [(cov,'All atlas regions','#737373'),(fpn,'FPN workspace','#1b7189')]:
        values=np.sort(data.minimum_mask_coverage.to_numpy()*100)
        b.step(values,100*np.arange(1,len(values)+1)/len(values),where='post',color=color,label=label,lw=1.8)
    for value,style in [(50,'--'),(80,':')]:
        b.axvline(value,color='#555555',ls=style,lw=1)
        b.text(value,106,str(value)+'%',ha='center',fontsize=11)
    b.set(xlim=(-1,102),ylim=(0,110),xlabel='Minimum parcel coverage (%)',ylabel='Cumulative regions (%)')
    b.legend(loc='upper left',bbox_to_anchor=(-.02,1.24),frameon=False)
    b.text(-.20,1.25,'B',transform=b.transAxes,fontsize=13,fontweight='bold')
    fig.subplots_adjust(left=.09,right=.985,bottom=.20,top=.75,wspace=.48)
    stem=OUT/'figures/Figure_S1_workspace_composition'
    fig.savefig(stem.with_suffix('.png'),dpi=400,facecolor='white')
    fig.savefig(stem.with_suffix('.pdf'),facecolor='white')
    plt.close(fig)
    with Image.open(stem.with_suffix('.png')) as im:
        im.convert('RGB').save(stem.with_suffix('.tiff'),dpi=(400,400),compression='tiff_lzw')
    receipt={'figure':'Figure S1','no_new_spatial_inference':True,
             'sources':{str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in [composition,coverage]},
             'main_and_strict_counts':[int(cov.retained50.sum()),int(cov.retained80.sum())]}
    (OUT/'revision_asset_receipt.json').write_text(json.dumps(receipt,indent=2))

if __name__=='__main__':main()
