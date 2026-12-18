"""Create the final common-cutoff results from authoritative read-only inputs."""
from itertools import combinations
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control, fisher_exact, spearmanr
from scipy.stats.contingency import odds_ratio

ROOT = Path(__file__).resolve().parents[2]
RESULTS = ROOT / 'results'
OUT = Path(sys.argv[1]).resolve()
OUT.mkdir(parents=True, exist_ok=False)
S = OUT / 'comparative_analysis'
K = OUT / 'KLF2'
F = OUT / 'functional_enrichment'
D = OUT / 'differential_expression'
for directory in (S, K, F, D):
    directory.mkdir()

KEYS = ['original_t2d','gba_pd','carrier_control','carrier_pd','independent_t2d']
LABELS = dict(zip(KEYS, ['Original T2D vs Control','GBA-PD vs Control','Carrier vs Control',
                         'Carrier vs GBA-PD','Independent T2D vs Control']))
SOURCES = {key: RESULTS / 'differential_expression' / f'{key}_deseq2.csv.gz' for key in KEYS}

def read(path, **options):
    return pd.read_csv(path, float_precision='round_trip', **options)

def write(data, path):
    data.to_csv(path, index=False)

def status(frame):
    valid = np.isfinite(frame.padj) & np.isfinite(frame.log2FoldChange)
    deg = valid & frame.padj.lt(.05) & frame.log2FoldChange.abs().ge(.585)
    return np.select([~valid, deg & frame.log2FoldChange.gt(0), deg & frame.log2FoldChange.lt(0)],
                     ['Missing statistics','Up','Down'], default='Non-DEG')

tables, summaries, tested, klf = {}, [], [], []
fields = ['GeneId','GeneSymbol','baseMean','log2FoldChange','lfcSE','stat','pvalue','padj']
for key, path in SOURCES.items():
    data = read(path, usecols=fields, dtype={'GeneId': str})
    assert data.GeneId.is_unique and data.GeneId.notna().all()
    source = str(path.relative_to(ROOT))
    data = data.assign(contrast=key, comparison=LABELS[key], call=status(data), source=source)
    chosen = data[data.call.isin(['Up','Down'])]
    up, down = [chosen.call.eq(direction).sum() for direction in ['Up','Down']]
    write(chosen.sort_values(['padj','GeneId']), D/f'DEG_{key}.csv')
    summaries.append(dict(contrast=key, comparison=LABELS[key],up=up,down=down,total=len(chosen),
                          padj_below=.05, abs_log2FC_at_least=.585,
                          genes_exported=len(data), valid_padj=data.padj.notna().sum(),source=source))
    tables[key] = data.set_index('GeneId')
    tested.append(data[['contrast','comparison','GeneId','GeneSymbol','log2FoldChange','padj','call','source']])
    row = data[data.GeneId.eq('10365')].copy()
    assert len(row)==1
    row['CI95_low'] = row.log2FoldChange-1.96*row.lfcSE
    row['CI95_high'] = row.log2FoldChange+1.96*row.lfcSE
    klf.append(row)

counts = pd.DataFrame(summaries)
assert list(zip(counts.up, counts.down)) == [(2441,3991),(25,23),(0,1),(10,50),(384,226)]
write(counts, D/'deg_summary.csv')
write(pd.concat(tested,ignore_index=True), S/'volcano_source.csv')
write(pd.concat(klf,ignore_index=True), K/'forest_source.csv')

pair_results = []
venn = {}
all_symbols = {}
scatter = []
pairs = [(KEYS[0],KEYS[1]),(KEYS[0],KEYS[-1]),(KEYS[-1],KEYS[1])]
for key in [KEYS[0],KEYS[1],KEYS[-1]]:
    table = tables[key]
    ids = table.index[table.call.isin(['Up','Down'])]
    venn[key] = set(ids)
    all_symbols.update(table.GeneSymbol.to_dict())
for x, y in pairs:
    df = tables[x][['log2FoldChange','padj','call']].join(
        tables[y][['log2FoldChange','padj','call']], how='inner', lsuffix='_x', rsuffix='_y')
    finite = df[np.isfinite(df.log2FoldChange_x) & np.isfinite(df.log2FoldChange_y)].copy()
    finite['shared_DEG'] = finite.call_x.isin(['Up','Down']) & finite.call_y.isin(['Up','Down'])
    scatter.append(finite.reset_index().assign(x=x,y=y))
    universe = df[np.isfinite(df.padj_x) & np.isfinite(df.padj_y)]
    a = universe.call_x.isin(['Up','Down'])
    b = universe.call_y.isin(['Up','Down'])
    both, x_only, y_only, neither = [int(mask.sum()) for mask in [a&b,a&~b,~a&b,~a&~b]]
    cells = [[both,x_only],[y_only,neither]]
    concordant = (universe.loc[a&b, 'call_x'] == universe.loc[a&b,'call_y']).sum()
    pair_results.append(dict(x=x,y=y,x_label=LABELS[x],y_label=LABELS[y],fisher_universe=len(universe),
      both=both,x_only=x_only,y_only=y_only,neither=neither,concordant=concordant,
      discordant=both-concordant, conditional_OR=odds_ratio(cells).statistic,
      fisher_p=fisher_exact(cells,alternative='two-sided').pvalue,n_genomewide=len(finite),
      spearman_rho=spearmanr(finite.log2FoldChange_x,finite.log2FoldChange_y).statistic))
pairs_out = pd.DataFrame(pair_results)
assert pairs_out.both.tolist()==[19,264,5]
assert pairs_out.concordant.tolist()==[10,46,4]
assert pairs_out.iloc[0][['fisher_universe','both','x_only','y_only','neither']].tolist()==[15263,19,4478,27,10739]
assert abs(pairs_out.fisher_p.iloc[0]-.10355739)<1e-8
pairs_out['fisher_BH_3_pairs'] = false_discovery_control(pairs_out.fisher_p)
write(pairs_out,S/'disease_pairs.csv')
write(pd.concat(scatter,ignore_index=True), S/'scatter_source.csv')

regions = []
members = []
for n in range(1,4):
    for keys in combinations(venn,n):
        ids = set.intersection(*(venn[k] for k in keys)).difference(
            set.union(set(),*(venn[k] for k in venn if k not in keys)))
        region = '+'.join(keys)
        regions.append(dict(region=region,n=len(ids)))
        members.extend(dict(region=region,GeneId=gid,GeneSymbol=all_symbols[gid],
                            directions='/'.join(tables[k].at[gid,'call'] for k in keys))
                       for gid in sorted(ids,key=int))
assert [row['n'] for row in regions]==[6150,25,342,18,263,4,1]
assert members[-1]['GeneId']=='10365' and members[-1]['directions']=='Down/Down/Down'
write(pd.DataFrame(regions),S/'venn_regions.csv')
write(pd.DataFrame(members),S/'venn_membership.csv')
original = tables[KEYS[0]].loc[sorted(venn[KEYS[0]]),['log2FoldChange']]
replication = original.join(tables[KEYS[-1]][['log2FoldChange','padj']],lsuffix='_original',rsuffix='_independent')
replication = replication[np.isfinite(replication.log2FoldChange_independent) & np.isfinite(replication.padj)]
same = (replication.log2FoldChange_original * replication.log2FoldChange_independent > 0).sum()
assert (len(replication),same)==(5550,1443)
write(pd.DataFrame([dict(original_DEGs=len(original),independent_valid_padj_and_finite_LFC=len(replication),
                         concordant_sign=same,fraction=same/len(replication))]), S/'independent_replication.csv')

# The eight literature candidates were fixed before the cohort results were looked up.
# The packaged table supplies their verified NCBI Entrez IDs and evidence fields.
literature = read(RESULTS/'KLF2/literature_gene_results.csv', dtype={'GeneId':str})
selection = read(RESULTS/'KLF2/literature_selection.csv').columns.to_list()
evidence = literature[[*selection, 'GeneId']].copy()
assert len(evidence) == 8 and evidence.GeneId.is_unique
for key in KEYS:
    subset=tables[key][['log2FoldChange','padj','call']].add_prefix(key+'_').reset_index()
    evidence=evidence.merge(subset,on='GeneId',how='left',validate='one_to_one')
    col=key+'_call'
    evidence[col]=evidence[col].fillna('Absent from DESeq2 export')
write(evidence,K/'literature_gene_results.csv')

# Use the five archived GSEA statistical exports, merged by contrast.
gs = read(RESULTS/'functional_enrichment/gsea_all.csv')
assert gs.contrast.notna().all() and not gs.duplicated(['contrast','collection','pathway']).any()
sig=gs[gs.padj.lt(.05)]
pathways=[]
for x,y in pairs:
    xg=sig[sig.contrast.eq(x)]
    yg=sig[sig.contrast.eq(y)]
    shared=xg.merge(yg,on=['collection','pathway'],suffixes=('_x','_y'))
    shared=shared.assign(x=x,y=y,same_direction=shared.NES_x.mul(shared.NES_y).gt(0))
    pathways.append(shared[['x','y','collection','pathway','NES_x','padj_x','NES_y','padj_y','same_direction']])
assert pathways[0].same_direction.sum()==20
assert pathways[2].same_direction.sum()==48
assert (pathways[2].same_direction & pathways[2].NES_x.lt(0)).sum()==47
write(pd.concat(pathways),F/'gsea_shared_significant.csv')
terms={
    'HALLMARK_TNFA_SIGNALING_VIA_NFKB':'TNFα signaling via NF-κB',
    'HALLMARK_INFLAMMATORY_RESPONSE':'Inflammatory response',
    'HALLMARK_IL6_JAK_STAT3_SIGNALING':'IL-6/JAK/STAT3 signaling',
    'HALLMARK_INTERFERON_GAMMA_RESPONSE':'Interferon-γ response',
    'HALLMARK_INTERFERON_ALPHA_RESPONSE':'Interferon-α response',
    'REACTOME_TRANSLATION':'Translation',
    'REACTOME_EUKARYOTIC_TRANSLATION_INITIATION':'Eukaryotic translation initiation',
    'HALLMARK_OXIDATIVE_PHOSPHORYLATION':'Oxidative phosphorylation',
    'HALLMARK_MYC_TARGETS_V1':'MYC targets v1',
    'HALLMARK_HYPOXIA':'Hypoxia'}
selected=gs[gs.pathway.isin(terms)].copy()
selected['display_order']=selected.pathway.map({path:j for j,path in enumerate(terms)})
selected['term']=selected.pathway.map(terms)
assert len(selected)==50
write(selected.sort_values('display_order'),F/'gsea_selected.csv')
print(counts[['comparison','up','down','total']].to_string(index=False))
print(pairs_out[['x','y','both','fisher_p','fisher_BH_3_pairs','spearman_rho']].to_string(index=False))
