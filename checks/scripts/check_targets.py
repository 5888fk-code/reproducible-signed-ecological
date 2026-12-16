from pathlib import Path
from hashlib import sha256
from collections import Counter
import numpy as np,pandas as pd
from scipy.stats import spearmanr
import csv,json,sys,os


root=Path(sys.argv[1]).resolve()
ind=root/'Independent_Reproduction'
d=ind/'unpacked'
fig=d/'Source_Data_MainFigures1-6_20261120'
f4=fig/'Figure4/data'
f5=fig/'Figure5'
f6=fig/'Figure6'
s2=d/'Supplementary_Data_2/Paper2_CARE_Validation_20261110/results'
care=s2/'care_tissue_covariance'
s3=d/'Supplementary_Data_3/Paper2_ScoreStructure_Audit_20261110/results'
s5=d/'Supplementary_Data_5'
report_path=Path(sys.argv[2]).resolve()

def load(p,index=None):
    return pd.read_csv(p,sep='\t',index_col=index)
def equal(a,b,name):
    np.testing.assert_allclose(a,b,rtol=1e-9,atol=1e-12,err_msg=name)
def add_one(values,estimate):
    values=np.asarray(values).ravel()
    assert np.isfinite(values).all()
    return (1+np.count_nonzero(values>=estimate-1e-14))/(1+len(values))
def ci(values):
    return np.quantile(np.asarray(values).ravel(),[.025,.975]).tolist()
def h(p):
    return sha256(p.read_bytes()).hexdigest()
checks = {}
A_paths=ind/'archive_additions/A3_coupling_null_full.tsv'
assert h(A_paths)=='3536de6099e2f8de2e63fbd4ff3a1ec2f4fa7f4909f7feca6abb55d95287730b'
A_vals=load(A_paths).null_similarity
assert len(A_vals)==1000
edges=load(f4/'plotted_all15_edge_comparisons.tsv')
both=load(f4/'plotted_frozen_null_summary.tsv').set_index('cohort')
checks['figure4']={}
for name,alternate in [('GSE194329','A3_coupling_similarity_null.tsv'),('GSE318562 OCT','B2_coupling_similarity_null.tsv')]:
    t=edges[edges.cohort.eq(name)]
    assert len(t)==15 and len(t[['mechanism_i','mechanism_j']].drop_duplicates())==15
    estimate=float(spearmanr(t.discovery,t.validation).statistic)
    row=both.loc[name]
    equal(estimate,row.similarity_observed,name)
    equal(load(f4/alternate).iloc[0][list(row.index)],row,name+' summary agreement')
    origin='original archived draws' if name=='GSE194329' else 'replayed from frozen matrices and original seed'
    vals=A_vals if name=='GSE194329' else load(ind/'archive_additions/B2_coupling_null_replayed.tsv').null_similarity
    assert len(vals)==1000
    equal([np.quantile(vals,.95),np.quantile(vals,.99),add_one(vals,estimate)],
          [row.null_q95,row.null_q99,row.empirical_P],name+' null audit')
    checks['figure4'][name]={'rank_similarity':estimate,'q95':row.null_q95,'q99':row.null_q99,'p':row.empirical_P,'null_check':origin}

ffpe = float(load(f4/'FFPE_coupling_similarity.tsv').iloc[0].similarity_observed)
equal(ffpe, 0.807142857142857, 'FFPE archived summary')
checks['figure4']['FFPE'] = {'similarity': ffpe, 'verification': 'archived summary'}

lines=load(f5/'network_model_estimates_all10.tsv')
df=load(f5/'conditional_scatter_all15pairs.tsv')
original=load(s5/'results/original_cohort_network_results.tsv')
matched=load(s5/'results/matched_direction_network_results.tsv')
src_edges=load(s5/'results/original_cohort_15_edges_complete.tsv')
checks['figure5d']={}
for key,name in [('A','GSE194329'),('B','GSE318562 OCT')]:
    model='composition_depth_OLS'
    plot=df[df.cohort.eq(key)].reset_index(drop=True)
    src=src_edges[src_edges.cohort.eq(key)&src_edges.model.eq(model)].reset_index(drop=True)
    assert len(plot)==len(src)==15
    cmp=plot.merge(src,left_on=['program_a','program_b'],right_on=['program_1','program_2'],validate='one_to_one')
    assert len(cmp)==15
    equal(cmp.frozen_W_x,cmp.frozen_W_y,name+' W')
    equal(cmp.conditional_W,cmp.conditional_coupling,name+' adjusted 15 edges')
    point=float(spearmanr(plot.frozen_W,plot.conditional_W).statistic)
    row=lines[lines.cohort.eq(key)&lines.model.eq(model)].iloc[0]
    row2=original[original.cohort.eq(key)&original.model.eq(model)].iloc[0]
    assert row2.patients==5
    equal(point,row.similarity,name+' 5d')
    cols=['similarity','CI95_low','CI95_high']
    equal(row[cols].astype(float),row2[cols].astype(float),name+' conditional summary')
    boot=np.load(s5/f'results/bootstrap_{key}_{model}.npy',allow_pickle=False).ravel()
    ndraws=np.load(s5/f'results/matched_direction_null_{key}_{model}.npy',allow_pickle=False).ravel()
    assert len(boot)==3000 and len(ndraws)==1000
    interval=ci(boot)
    equal(interval,[row.CI95_low,row.CI95_high],name+' CI')
    m=matched[matched.cohort.eq(key)&matched.model.eq(model)].iloc[0]
    perm=add_one(ndraws,point)
    equal([point,perm,np.quantile(ndraws,.95),np.quantile(ndraws,.99)],
          [m.observed_similarity,m.empirical_p,m.null_q95,m.null_q99],name+' matched-direction comparison')
    raw=lines[lines.cohort.eq(key)&lines.model.eq('raw')].iloc[0]
    equal(ci(np.load(s5/f'results/bootstrap_{key}_raw.npy',allow_pickle=False)),[raw.CI95_low,raw.CI95_high],name+' raw CI')
    checks['figure5d'][name]={'patients':5,'edges':15,'before_adjustment':raw.similarity,'with_adjustment':point,
                              'CI95':interval,'p':perm,'matched_q95':m.null_q95,
                              'bootstrap_draws':len(boot),'null_draws':len(ndraws)}
met=json.loads((s5/'manifests/existing_conditional_primary_complete.json').read_text(encoding='utf-8'))
assert (met['patients'],met['sections'],met['spots'])==(10,19,42043)
checks['figure5d']['eligible_input']={k:met[k] for k in ('patients','sections','spots')}


programs = ['VASCULAR','HYPOXIA','IMMUNE','ECM','NEURAL','REACTIVE']
W = load(f6/'consensus_coupling_matrix.tsv',0).loc[programs,programs].to_numpy()
C = load(f6/'plotted_covariance_matrix.tsv',0).loc[programs,programs].to_numpy()
upper = np.triu_indices(len(programs),1)
weights = W[upper]
T = float(weights @ C[upper] / np.abs(weights).sum())
summary = load(f6/'summary.tsv')
row = summary[summary.cohort.eq('no_known_GLASS_overlap') & summary['mode'].eq('original_score')].iloc[0]
assert (row.patients,row.centers) == (42,6)
equal(T,row['T'],'CARE primary T computed from aggregate covariance matrix')
checks['figure6g'] = {'T': T, 'patients': 42, 'centers': 6, 'verification': 'T recomputed from frozen aggregate matrices',
                      'archived_CI95': [row.bootstrap_low,row.bootstrap_high], 'archived_p': row.patient_permutation_p}

audit = load(s3/'same_cross_gene_decomposition.tsv').set_index('cohort').loc['primary42']
equal(audit.T_total, T, 'CARE T in Supplementary Figure 3')
equal(audit.T_same_gene + audit.T_cross_gene,T,'same-gene plus cross-gene decomposition')
assert audit.cross_gene_ci_low > 0
half = load(s3/'crosshalf_summary.tsv')
half = half[half.cohort.eq('primary42') & half['mode'].eq('original_half_scores')].iloc[0]
assert half.partitions_positive == half.sensitivity_partitions == 100
tests = load(s3/'primary_tests.tsv')
p = tests.raw_p.to_numpy()
order = np.argsort(p,kind='stable')
holm = np.empty_like(p)
holm[order] = np.minimum(1,np.maximum.accumulate(p[order]*(len(p)-np.arange(len(p)))))
equal(holm,tests.holm_three_primary_p,'Holm correction on frozen P values')
checks['supplementary_figure3'] = {'T_total':float(audit.T_total),'T_cross_gene':float(audit.T_cross_gene),
    'archived_cross_gene_CI95':[float(audit.cross_gene_ci_low),float(audit.cross_gene_ci_high)],
    'archived_cross_half_T':float(half['T']), 'archived_positive_partitions':int(half.partitions_positive),
    'holm_p':holm.tolist(), 'verification':'decomposition identity and Holm correction from frozen summaries'}
report_path.write_text(json.dumps(checks,indent=2),encoding='utf-8')
