"""Render study figures from standardized CSVs."""
from pathlib import Path
import os
import sys

RESULTS = Path(__file__).resolve().parents[2] / 'results'
O = Path(sys.argv[1]).resolve()
O.mkdir(parents=True, exist_ok=False)
os.environ['MPLCONFIGDIR'] = str(O/'matplotlib')
os.environ['XDG_CACHE_HOME'] = str(O/'cache')
os.environ.setdefault('MPLBACKEND', 'Agg')

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, FancyBboxPatch
from matplotlib.ticker import MaxNLocator
import numpy as np
import pandas as pd

S = RESULTS/'comparative_analysis'
K = RESULTS/'KLF2'
ORA = RESULTS/'functional_enrichment'
PLOTS = RESULTS/'plotting_data'
M, U = O/'main', O/'supplementary'
M.mkdir()
U.mkdir()
groups = {'Control':'#737b87','T2D':'#ad3a62','Carrier':'#247d68','PD':'#345b9e'}
up, down, gray, ink = '#a82e53','#2b62a7','#b3bac4','#1b2738'
blue, plum, bronze = '#415e9c','#ac496c','#a36332'
labels = {'original_t2d':'Original T2D','gba_pd':'GBA-PD','carrier_control':'Carrier vs Control',
          'carrier_pd':'Carrier vs GBA-PD','independent_t2d':'Independent T2D'}
contrast = {key: (value if ' vs ' in value else value+' vs Control') for key,value in labels.items()}
datasets = {'GSE156061':'Original T2D','GSE184956':'GBA study','GSE253502':'Independent T2D'}
keys = list(labels)
disease_keys = ['original_t2d','gba_pd','independent_t2d']
group_labels = {'Control':'Control','T2D':'T2D','Carrier':'Carrier','PD':'GBA-PD'}

mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.labelsize':9,
  'axes.titlesize':11,'axes.titleweight':'bold','axes.labelcolor':ink,'text.color':ink,
  'xtick.color':ink,'ytick.color':ink,'axes.edgecolor':'#738094','axes.spines.top':False,
  'axes.spines.right':False,'figure.facecolor':'white','axes.facecolor':'white',
  'pdf.fonttype':42,'savefig.facecolor':'white','axes.axisbelow':True})

def save(fig, target):
    fig.savefig(target.with_suffix('.png'),dpi=320)
    fig.savefig(target.with_suffix('.pdf'),dpi=320)
    plt.close(fig)

def panel(ax, letter, title):
    ax.set_title(f'{letter}   {title}',loc='left',pad=10)

def clean_grid(ax, which='both'):
    ax.grid(axis=which,color='#e7ebf1',linewidth=.65)

def legend_handle(label,color):
    return Line2D([],[],color='none',marker='o',markerfacecolor=color,
                  markeredgecolor='none',markersize=6,label=label)

def trim_num(x):
    return f'{x:.3g}'

# Figure 1
fig, ax = plt.subplots(figsize=(8.8,5.05))
ax.set(xlim=(0,1),ylim=(0,1))
ax.axis('off')
fig.subplots_adjust(left=.03,right=.97,bottom=.035,top=.96)
def box(center,y,width,height,title,body='',color=blue, title_size=10):
    ax.add_patch(FancyBboxPatch((center-width/2,y),width,height,boxstyle='round,pad=.008,rounding_size=.015',
                               linewidth=.9,edgecolor=color,facecolor='#f5f8fc'))
    ax.text(center,y+height*(.76 if body else .5),title,ha='center',va='center',fontsize=title_size,
            fontweight='bold',color=color)
    if body:
        ax.text(center,y+height*.34,body,ha='center',va='center',fontsize=8.4,linespacing=1.32)
def arrow(x,y0,y1):
    ax.annotate('',xy=(x,y1),xytext=(x,y0),arrowprops=dict(arrowstyle='-|>',color='#69778a',lw=1))
ax.text(.5,.96,'Study design and analytical workflow',ha='center',va='center',fontsize=15,fontweight='bold')
for x,title,body,c in [
    (.17,'Original T2D · GSE156061','CD14⁺ monocytes\n5 T2D · 5 controls',plum),
    (.5,'GBA study · GSE184956','Monocyte-derived macrophages\n5 GBA-PD · 4 carriers · 4 controls',blue),
    (.83,'Independent T2D · GSE253502','CD14⁺ monocytes\n21 T2D · 22 controls',bronze)]:
    box(x,.72,.30,.15,title,body,c,9.2)
for x,title,body,c in [
    (.17,'1 contrast','Original T2D vs Control',plum),
    (.5,'3 contrasts','GBA-PD vs Control\nCarrier vs Control\nCarrier vs GBA-PD',blue),
    (.83,'1 contrast','Independent T2D vs Control',bronze)]:
    arrow(x,.71,.667)
    box(x,.47,.30,.19,title,body,c)
    arrow(x,.46,.414)
box(.5,.275,.96,.132,'Within-study DESeq2 results',
    'Common DEG rule: adjusted p < 0.05 and |log₂ fold change| ≥ 0.585')
for x,title,body in [(.17,'Gene-level comparison','DEG overlap and direction\nGenome-wide fold-change correlation'),
                     (.50,'Functional enrichment','Ranked GSEA\nDEG over-representation analysis'),
                     (.83,'KLF2 characterization','Within-study expression\nContrast estimates and literature lookup')]:
    arrow(x,.265,.213)
    box(x,.04,.30,.165,title,body)
save(fig,M/'Figure_1_study_design')

# Figure 2
pc=pd.read_csv(PLOTS/'pca_source.csv')
fig,axs=plt.subplots(1,3,figsize=(9.4,3.32))
fig.subplots_adjust(left=.085,right=.98,bottom=.25,top=.81,wspace=.39)
for j,(ds,title) in enumerate(datasets.items()):
    ax=axs[j]
    p=pc[pc.dataset.eq(ds)]
    ax.set_title(f'{chr(65+j)}   {title}',loc='left',pad=21)
    ax.text(0,1.025,f'{ds}  ·  n = {len(p)}',transform=ax.transAxes,fontsize=8)
    for group,subset in p.groupby('Condition'):
        ax.scatter(subset.PC1,subset.PC2,s=29,color=groups[group],edgecolor='white',linewidth=.35,zorder=3)
    flags=p[p.any_flag]
    ax.scatter(flags.PC1,flags.PC2,s=70,facecolors='none',edgecolors=ink,linewidth=.85,zorder=4)
    ax.set(xlabel=f'PC1 ({p.PC1_pct.iloc[0]:g}%)',ylabel=f'PC2 ({p.PC2_pct.iloc[0]:g}%)')
    ax.xaxis.set_major_locator(MaxNLocator(5)); ax.yaxis.set_major_locator(MaxNLocator(5))
    clean_grid(ax)
handles=[legend_handle(group_labels[g],c) for g,c in groups.items()]
handles.append(Line2D([],[],marker='o',markerfacecolor='none',markeredgecolor=ink,color='none',
                      label='Retained QC flag',markersize=7))
fig.legend(handles=handles,loc='lower center',ncols=5,frameon=False,bbox_to_anchor=(.5,.025))
save(fig,M/'Figure_2_PCA')

# Figure 3
sp=pd.read_csv(PLOTS/'scatter_source.csv.gz',dtype={'GeneId':str})
pr=pd.read_csv(S/'disease_pairs.csv')
regions=pd.read_csv(S/'venn_regions.csv').set_index('region').n
fig,axs=plt.subplots(2,2,figsize=(8.4,7.55))
fig.subplots_adjust(left=.11,right=.97,top=.94,bottom=.125,wspace=.34,hspace=.44)
ax=axs[0,0]; panel(ax,'A','Three-way DEG overlap')
ax.set(xlim=(-1.65,1.65),ylim=(-1.86,1.41),aspect='equal')
ax.axis('off')
for x,y,c in [(-.53,.24,plum),(.53,.24,blue),(0,-.61,bronze)]:
    ax.add_patch(Circle((x,y),1,facecolor=mpl.colors.to_rgba(c,.16),edgecolor=c,lw=1.35))
for key,x,y in [('original_t2d',-1.02,.59),('gba_pd',1.02,.59),('independent_t2d',0,-1.23),
                ('original_t2d+gba_pd',0,.80),('original_t2d+independent_t2d',-.66,-.52),
                ('gba_pd+independent_t2d',.66,-.52),('original_t2d+gba_pd+independent_t2d',0,-.14)]:
    ax.text(x,y,f'{regions[key]:,}',ha='center',va='center',fontweight='bold')
ax.text(-1.02,1.28,'Original T2D',color=plum,ha='center',fontsize=9,fontweight='bold')
ax.text(1.02,1.28,'GBA-PD',color=blue,ha='center',fontsize=9,fontweight='bold')
ax.text(0,-1.81,'Independent T2D',color=bronze,ha='center',fontsize=9,fontweight='bold')
for j,(ax,row) in enumerate(zip(axs.flat[1:],pr.itertuples())):
    x=sp[sp.x.eq(row.x)&sp.y.eq(row.y)]
    panel(ax,'BCD'[j],f'{labels[row.x]} and {labels[row.y]}')
    ax.axhline(0,color='#a5aeba',lw=.8); ax.axvline(0,color='#a5aeba',lw=.8)
    ax.scatter(x.log2FoldChange_x,x.log2FoldChange_y,s=4,color='#657b9a',alpha=.16,
               edgecolors='none',rasterized=True)
    h=x[x.shared_DEG]
    ax.scatter(h.log2FoldChange_x,h.log2FoldChange_y,s=17,color=up,alpha=.85,
               edgecolors='white',linewidth=.25,zorder=4)
    klf=h[h.GeneId.eq('10365')].iloc[0]
    ax.scatter(klf.log2FoldChange_x,klf.log2FoldChange_y,s=40,facecolor='none',edgecolor=ink,lw=.95,zorder=5)
    ax.text(.03,.95,f'ρ = {row.spearman_rho:+.3f}   ·   n = {row.n_genomewide:,}',transform=ax.transAxes,
            va='top',fontsize=8.6,bbox=dict(facecolor='white',alpha=.92,edgecolor='none',pad=2))
    ax.set(xlabel=f'{labels[row.x]} log₂ fold change',ylabel=f'{labels[row.y]} log₂ fold change')
    clean_grid(ax)
fig.legend(handles=[legend_handle('Shared DEG',up),
                  Line2D([],[],color='none',marker='o',markerfacecolor='none',markeredgecolor=ink,label='KLF2')],
           loc='lower center',bbox_to_anchor=(.55,.018),ncols=2,frameon=False)
save(fig,M/'Figure_3_gene_overlap_and_correlation')

# Figure 4
expr=pd.read_csv(K/'sample_expression.csv')
forest=pd.read_csv(K/'forest_source.csv')
fig=plt.figure(figsize=(8.75,6.25))
gs=fig.add_gridspec(2,3,left=.105,right=.97,top=.93,bottom=.11,hspace=.78,wspace=.43,
                    height_ratios=(1,1.13))
rng=np.random.default_rng(2503502)
for j,(ds,title) in enumerate(datasets.items()):
    ax=fig.add_subplot(gs[0,j])
    panel(ax,'ABC'[j],title)
    e=expr[expr.dataset.eq(ds)]
    group_order=[g for g in ['Control','T2D','Carrier','PD'] if g in set(e.Condition)]
    for pos,g in enumerate(group_order):
        y=e.loc[e.Condition.eq(g),'logCPM'].to_numpy()
        q1,med,q3=np.percentile(y,[25,50,75])
        ax.vlines(pos,q1,q3,color=groups[g],linewidth=3.4,alpha=.53)
        ax.hlines(med,pos-.19,pos+.19,color=ink,linewidth=1.35,zorder=5)
        ax.scatter(pos+rng.uniform(-.14,.14,len(y)),y,s=19,color=groups[g],alpha=.85,
                   edgecolor='white',linewidth=.25,zorder=4)
    ax.set_xticks(range(len(group_order)),
      [f'{group_labels[g]}\n(n={sum(e.Condition.eq(g))})' for g in group_order],fontsize=8)
    ax.set_xlim(-.45,len(group_order)-.55)
    if j==0: ax.set_ylabel('Within-study logCPM')
    clean_grid(ax,'y')
ax=fig.add_subplot(gs[1,:]); panel(ax,'D','KLF2 differential expression')
order=disease_keys+['carrier_control','carrier_pd']
fs=forest.set_index('contrast').loc[order].reset_index()
for y,row in enumerate(fs.itertuples()):
    col=up if row.call=='Up' else down if row.call=='Down' else '#637185'
    ax.errorbar(row.log2FoldChange,y,xerr=[[row.log2FoldChange-row.CI95_low],
      [row.CI95_high-row.log2FoldChange]],fmt='o',color=col,capsize=3,lw=1.3,ms=4.8)
    ax.text(3.10,y,trim_num(row.padj) if row.padj < .99 else f'{row.padj:.5f}',va='center',ha='left',fontsize=9)
ax.axvline(0,color='#8994a3',ls='--',lw=.85)
ax.set_yticks(range(len(fs)),fs.comparison)
ax.tick_params(axis='y',length=0)
ax.set(xlim=(-2.45,3.68),ylim=(4.55,-.70),xlabel='Unshrunk log₂ fold change (95% Wald CI)')
ax.text(3.1,-.57,'Adjusted p',va='center',fontsize=8,fontweight='bold')
ax.set_xticks([-2,-1,0,1,2,3])
ax.spines['left'].set_visible(False)
fig.subplots_adjust(left=.13)
# Use inset cells for forest label width while keeping expression panels aligned above.
p=ax.get_position()
ax.set_position([.26,p.y0,.70,p.height])
save(fig,M/'Figure_4_KLF2')

# Figure 5
g=pd.read_csv(ORA/'gsea_selected.csv')
order=['original_t2d','independent_t2d','gba_pd','carrier_control','carrier_pd']
g['display']=g.term+'  ['+g.collection.replace({'HALLMARK':'H','REACTOME':'R','GOBP':'GO BP'})+']'
row_order=g.sort_values('display_order').display.drop_duplicates()
nes=g.pivot(index='display',columns='contrast',values='NES').reindex(index=row_order,columns=order)
pa=g.pivot(index='display',columns='contrast',values='padj').reindex(index=row_order,columns=order)
fig,ax=plt.subplots(figsize=(8.5,5.0))
fig.subplots_adjust(left=.38,right=.89,top=.81,bottom=.12)
norm=TwoSlopeNorm(vmin=-4,vcenter=0,vmax=4)
im=ax.imshow(nes,cmap='RdBu_r',norm=norm,aspect='auto')
for row in range(len(nes)):
    for col in range(len(order)):
        n,p=nes.iloc[row,col],pa.iloc[row,col]
        ax.text(col,row,f'{n:+.2f}'+('*' if p<.05 else ''),ha='center',va='center',
                color='white' if abs(n)>=2.40 else ink,fontsize=9)
ax.set_yticks(range(len(nes)),nes.index,fontsize=9)
ax.set_xticks(range(5),['Original T2D\nvs Control','Independent\nT2D vs Control','GBA-PD\nvs Control',
                      'Carrier\nvs Control','Carrier\nvs GBA-PD'],fontsize=8.0)
ax.xaxis.tick_top()
ax.tick_params(length=0,pad=5)
for side in ax.spines.values():side.set_visible(False)
ax.set_xticks(np.arange(.5,5),minor=True);ax.set_yticks(np.arange(.5,len(nes)),minor=True)
ax.grid(which='minor',color='white',linewidth=1.1);ax.tick_params(which='minor',length=0)
cax=fig.add_axes([.91,.32,.018,.34])
fig.colorbar(im,cax=cax,label='Normalized enrichment score')
fig.text(.38,.05,'* Adjusted p < 0.05     H  Hallmark     R  Reactome',fontsize=8.5)
save(fig,M/'Figure_5_comparative_GSEA')

# Figure 6
ora=pd.read_csv(ORA/'combined_results.csv.gz')
ora_names={'T2D_vs_Control':'original_t2d','PD_vs_Control':'gba_pd','T2D_GSE253502':'independent_t2d'}
ora['contrast']=ora.comparison.map(ora_names)
sel=(ora[ora.contrast.notna() & ora.direction.isin(['up','down']) & ora.padj.lt(.05)]
     .sort_values(['padj','pval','pathway'])
     .groupby(['contrast','direction','collection'],sort=False).head(1).copy())
sel['minus_log10_padj']=-np.log10(sel.padj)
sel.to_csv(O/'figure_6_selected_terms.csv',index=False)
fig,axs=plt.subplots(3,2,figsize=(9.6,6.9))
fig.subplots_adjust(left=.10,right=.97,bottom=.105,top=.91,hspace=.68,wspace=.28)
xmax=max(7,sel.minus_log10_padj.max()*1.10)
collection_label={'GOBP':'GO BP','REACTOME':'Reactome'}
for j,key in enumerate(disease_keys):
    for k,(direction,color) in enumerate([('up',up),('down',down)]):
        ax=axs[j,k]
        ax.set_title(f'{labels[key]}  ·  {"Upregulated" if k==0 else "Downregulated"}',loc='left',fontsize=10,pad=8)
        ax.set(xlim=(0,xmax),ylim=(-.40,1.07))
        ax.spines['left'].set_visible(False)
        ax.set_yticks([])
        clean_grid(ax,'x')
        ax.xaxis.set_major_locator(MaxNLocator(6,integer=True))
        terms=sel[sel.contrast.eq(key)&sel.direction.eq(direction)]
        if terms.empty:
            ax.text(.04,.51,'No significant terms in either collection',transform=ax.transAxes,color='#566171')
        for iy,collection in enumerate(['REACTOME','GOBP']):
            t=terms[terms.collection.eq(collection)]
            if t.empty:continue
            row=t.iloc[0]
            dot_y=iy*.71-.21
            ax.hlines(dot_y,0,row.minus_log10_padj,color=color,lw=1.4,alpha=.60)
            ax.scatter(row.minus_log10_padj,dot_y,color=color,s=29,edgecolor='white',linewidth=.5,zorder=4)
            term=row.pathway.removeprefix(collection+'_').replace('_',' ').lower()
            term=term.replace('ngf','NGF').replace('hdacs','HDACs').replace('alpha beta','alpha/beta')
            term=term[0].upper()+term[1:]
            ax.text(.02,dot_y+.08,f'{collection_label[collection]} · {term}\n'
                    f'{row.overlap} DEGs in set',va='bottom',fontsize=8,linespacing=1.17)
        if j==2: ax.set_xlabel('−log₁₀ adjusted p-value')
save(fig,M/'Figure_6_comparative_ORA')

# Supplementary volcanoes
# Apply the approved rule directly to the full, archived DESeq2 exports.
parts = []
for key in keys:
    frame = pd.read_csv(RESULTS/'differential_expression'/f'{key}_deseq2.csv.gz',
                        dtype={'GeneId':str}, float_precision='round_trip')
    frame = frame[np.isfinite(frame.log2FoldChange) & np.isfinite(frame.padj)].copy()
    deg = frame.padj.lt(.05) & frame.log2FoldChange.abs().ge(.585)
    frame['call'] = np.select([deg & frame.log2FoldChange.gt(0),deg & frame.log2FoldChange.lt(0)],
                              ['Up','Down'], default='Non-DEG')
    parts.append(frame.assign(contrast=key))
v = pd.concat(parts, ignore_index=True)
positive=v.loc[v.padj.gt(0),'padj']
assert not positive.empty
floor=min(positive.min()/10,1e-16)
if floor==0: floor=np.nextafter(0,1)
v['neg_log10_padj']=-np.log10(v.padj.clip(lower=floor))
limits=(-v.log2FoldChange.abs().max()*1.05,v.log2FoldChange.abs().max()*1.05)
max_y=v.neg_log10_padj.max()*1.08
def volcano(ax,key,letter=None):
    z=v[v.contrast.eq(key)]
    title=contrast[key]
    if letter: panel(ax,letter,title)
    else: ax.set_title(title,loc='left',pad=12)
    for call,color in [('Non-DEG',gray),('Down',down),('Up',up)]:
        values=z[z.call.eq(call)]
        ax.scatter(values.log2FoldChange,values.neg_log10_padj,s=3.7,color=color,
                   alpha=.55 if call=='Non-DEG' else .73,edgecolors='none',rasterized=True)
    for cutoff in [-.585,.585]:ax.axvline(cutoff,color='#697586',ls='--',lw=.7)
    ax.axhline(-np.log10(.05),color='#697586',ls='--',lw=.7)
    ax.set(xlim=limits,ylim=(0,max_y),xlabel='Log₂ fold change',ylabel='−log₁₀ adjusted p')
    ax.xaxis.set_major_locator(MaxNLocator(5));ax.yaxis.set_major_locator(MaxNLocator(5))
    ax.text(.02,.94,f'{sum(z.call.eq("Down")):,} down',transform=ax.transAxes,color=down,va='top',
            bbox=dict(facecolor='white',edgecolor='none',alpha=.91,pad=1.5),fontsize=8)
    ax.text(.98,.94,f'{sum(z.call.eq("Up")):,} up',transform=ax.transAxes,color=up,va='top',ha='right',
            bbox=dict(facecolor='white',edgecolor='none',alpha=.91,pad=1.5),fontsize=8)
    if key=='carrier_control': 
        selected=z[z.call.eq('Down')].iloc[0]
        ax.annotate('PTGS2',xy=(selected.log2FoldChange,selected.neg_log10_padj),xytext=(.05,.19),
                    textcoords='axes fraction',fontsize=8,arrowprops=dict(arrowstyle='-',lw=.7,color=down))
    clean_grid(ax,'y')
for j,key in enumerate(keys,1):
    fig,ax=plt.subplots(figsize=(5,3.65))
    fig.subplots_adjust(left=.15,right=.97,bottom=.19,top=.87)
    volcano(ax,key)
    save(fig,U/f'Figure_S1{chr(96+j)}_volcano_{key}')
fig,axs=plt.subplots(2,3,figsize=(10.0,6.15))
fig.subplots_adjust(left=.075,right=.975,bottom=.10,top=.92,wspace=.42,hspace=.55)
for j,key in enumerate(keys):volcano(axs.flat[j],key,'ABCDE'[j])
ax=axs.flat[-1];ax.axis('off')
ax.legend(handles=[legend_handle('Upregulated',up),legend_handle('Downregulated',down),
                   legend_handle('Does not meet DEG rule',gray)],loc='center',frameon=False)
save(fig,U/'Figure_S1_combined_volcanoes')
print('Generated six main figures and one combined plus five individual volcano plots.')
print('Volcano points with padj zero:',v.padj.eq(0).sum(),'floor:',floor)
