"""Retrospective, fixed-design audit of mechanical score covariance."""
import os
for key in ['OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS']:
    os.environ[key] = '1'
from pathlib import Path
from hashlib import sha256
import json
import sys
import platform
import numpy as np
import pandas as pd
import scipy

ROOT = Path(__file__).resolve().parent
PROJECT = ROOT.parent
OUT = ROOT / 'results'
OUT.mkdir(exist_ok=True)
PROGRAMS = ['VASCULAR', 'HYPOXIA', 'IMMUNE', 'ECM', 'NEURAL', 'REACTIVE']
NNULL, NBOOT, NSPLIT = 10000, 5000, 100


def save(frame, name, folder=OUT):
    pd.DataFrame(frame).to_csv(folder / name, sep='\t', index=False, float_format='%.16g')


def holm(p):
    p = np.asarray(p)
    order = np.argsort(p)
    adjusted = np.empty_like(p)
    adjusted[order] = np.minimum(1, np.maximum.accumulate(p[order] * np.arange(len(p), 0, -1)))
    return adjusted


def centered(x, blocks):
    result = x.copy()
    for idx in blocks:
        result[idx] -= result[idx].mean(axis=0)
    return result


def center_tensor(x, blocks):
    result = x.copy()
    for idx in blocks:
        result[:, idx] -= result[:, idx].mean(axis=1, keepdims=True)
    return result


def resampling(blocks, n, seed):
    rng = np.random.default_rng(seed)
    permutations = np.tile(np.arange(n), (NNULL, 1))
    for idx in blocks:
        permutations[:, idx] = rng.permuted(np.broadcast_to(idx, (NNULL, len(idx))), axis=1)
    rng = np.random.default_rng(2026111005 + n)
    counts = np.zeros((NBOOT, n), dtype=int)
    for idx in blocks:
        samples = rng.choice(idx, (NBOOT, len(idx)), replace=True)
        for j in idx:
            counts[:, j] = np.sum(samples == j, axis=1)
    return permutations, counts


def bootstrap_kernel(kernel, counts, blocks, df):
    result = counts @ np.diag(kernel)
    for idx in blocks:
        m = counts[:, idx]
        result -= np.einsum('bi,ij,bj->b', m, kernel[np.ix_(idx, idx)], m, optimize=True) / len(idx)
    return result / df


def gene_null(x, weights, woff, den, blocks, df, rng, folder):
    null = np.empty(NNULL)
    for start in range(0, NNULL, 128):
        size = min(128, NNULL - start)
        shuffled = np.empty((size, *x.shape))
        for idx in blocks:
            # Each gene receives its own within-center patient permutation.
            source = np.broadcast_to(x[idx].T, (size, x.shape[1], len(idx)))
            shuffled[:, idx] = rng.permuted(source, axis=2).transpose(0, 2, 1)
        scores = shuffled @ weights
        null[start:start+size] = np.einsum('bni,ij,bnj->b', scores, woff, scores, optimize=True) / (2 * df * den)
        if start == 0:
            for i in range(3):
                save(shuffled[i], f'verify_gene_null_draw_{i+1}.tsv', folder)
                assert np.allclose(np.sum(shuffled[i] ** 2, axis=0), np.sum(x ** 2, axis=0), atol=1e-10)
    save({'draw': np.arange(1, NNULL+1), 'T': null}, 'gene_permutation_null.tsv', folder)
    return null


def geometry_null(cov, weights, woff, den, strata, rng, folder, matched):
    sd = np.sqrt(np.diag(cov))
    active = sd > 0
    corr = cov[np.ix_(active, active)] / np.outer(sd[active], sd[active])
    loading = weights[active] * sd[active, None]
    kernel = loading @ woff @ loading.T / (2 * den)
    active_groups = strata[active]
    groups = [np.flatnonzero(active_groups == v) for v in np.unique(active_groups)] if matched else [np.arange(active.sum())]
    null = np.empty(NNULL)
    gram_error = 0.
    verify = []
    for start in range(0, NNULL, 128):
        size = min(128, NNULL-start)
        p = np.tile(np.arange(active.sum()), (size, 1))
        for idx in groups:
            p[:, idx] = rng.permuted(np.broadcast_to(idx, (size, len(idx))), axis=1)
        perm_kernel = kernel[p[:, :, None], p[:, None, :]]
        null[start:start+size] = np.einsum('bij,ij->b', perm_kernel, corr, optimize=True)
        if start == 0:
            verify = p[:32]
            for permutation in verify:
                lp = loading[permutation]
                gram_error = max(gram_error, np.max(np.abs(lp.T @ lp - loading.T @ loading)))
    label = 'matched' if matched else 'unrestricted'
    save({'draw': np.arange(1, NNULL+1), 'T': null}, f'geometry_{label}_null.tsv', folder)
    save(verify + 1, f'verify_geometry_{label}_indices.tsv', folder)
    assert gram_error < 1e-12
    return null, gram_error, int(active.sum())


def half_analysis(x, weights, masks, woff, den, blocks, df, permutations, counts, folder, unit=False):
    mass_a = np.einsum('sg,gk->sk', masks, np.abs(weights))
    mass_b = 1 - mass_a
    wa = masks[:, :, None] * weights[None] / mass_a[:, None, :]
    wb = (~masks)[:, :, None] * weights[None] / mass_b[:, None, :]
    a = np.einsum('ng,sgk->snk', x, wa, optimize=True)
    b = np.einsum('ng,sgk->snk', x, wb, optimize=True)
    if unit:
        a /= np.linalg.norm(a, axis=2, keepdims=True)
        b /= np.linalg.norm(b, axis=2, keepdims=True)
    a, b = center_tensor(a, blocks), center_tensor(b, blocks)
    kernels = (a @ woff) @ b.transpose(0, 2, 1) / (2 * den)
    observed = np.trace(kernels, axis1=1, axis2=2) / df
    nulls = np.empty((NNULL, NSPLIT))
    for start in range(0, NNULL, 512):
        p = permutations[start:start+512]
        nulls[start:start+len(p)] = kernels[:, np.arange(x.shape[0])[None, :], p].sum(axis=2).T / df
    pvals = (1 + (nulls >= observed[None]).sum(axis=0)) / (NNULL+1)
    boot = bootstrap_kernel(kernels[0], counts, blocks, df)
    ci = np.quantile(boot, [.025, .975])
    label = 'unit_half_vectors' if unit else 'original_half_scores'
    save({'partition': np.arange(1, NSPLIT+1), 'T': observed, 'permutation_p': pvals,
          'holm_100_partitions_p': holm(pvals)}, f'crosshalf_{label}_partitions.tsv', folder)
    save({'draw': np.arange(1, NNULL+1), 'T': nulls[:, 0]}, f'crosshalf_{label}_primary_null.tsv', folder)
    save({'draw': np.arange(1, NBOOT+1), 'T': boot}, f'crosshalf_{label}_primary_bootstrap.tsv', folder)
    np.savez_compressed(folder / f'crosshalf_{label}_all_nulls.npz', T=nulls)
    save(a[0], f'verify_crosshalf_{label}_A_centered.tsv', folder)
    save(b[0], f'verify_crosshalf_{label}_B_centered.tsv', folder)
    return {'mode': label, 'T': float(observed[0]), 'ci_low': float(ci[0]), 'ci_high': float(ci[1]),
            'permutation_p': float(pvals[0]), 'sensitivity_partitions': NSPLIT,
            'partitions_positive': int((observed > 0).sum()),
            'partitions_holm_100_significant': int((holm(pvals) <= .05).sum()),
            'partition_T_min': float(observed.min()), 'partition_T_median': float(np.median(observed)),
            'partition_T_max': float(observed.max())}


def main():
    inp = ROOT / 'inputs'
    patients = pd.read_csv(inp / 'patients.tsv', sep='\t')
    wtab = pd.read_csv(inp / 'normalized_weights.tsv', sep='\t')
    genes = wtab.gene.to_numpy()
    weights = wtab[PROGRAMS].to_numpy()
    x_all = pd.read_csv(inp / 'gene_changes.tsv', sep='\t').set_index('patient_id').loc[patients.patient_id, genes].to_numpy()
    original = pd.read_csv(inp / 'archived_scores.tsv', sep='\t').set_index('patient_id').loc[patients.patient_id, PROGRAMS].to_numpy()
    assert np.max(np.abs(x_all @ weights - original)) < 1e-11
    network_path = PROJECT / 'GBM_Paper2_BiologicalDirections_Trajectory_MRI/07_discovery_coupling_geometry/consensus_coupling_matrix.tsv'
    woff = pd.read_csv(network_path, sep='\t', index_col=0).loc[PROGRAMS, PROGRAMS].to_numpy()
    np.fill_diagonal(woff, 0)
    den = np.abs(woff).sum()/2
    features = pd.read_csv(inp / 'gene_features.tsv', sep='\t').set_index('gene').loc[genes]
    primary = patients.primary42.to_numpy(bool)
    p42 = patients.loc[primary].reset_index(drop=True)
    blocks42 = list(p42.groupby('center', sort=True).indices.values())
    r42 = centered(x_all[primary], blocks42)
    variance42 = np.sum(r42**2, axis=0) / (42-len(blocks42))
    # Freeze partitions using weights alone, before computing control outcomes.
    rng = np.random.default_rng(2026111001)
    masks = []
    proposals = 0
    while len(masks) < NSPLIT and proposals < 100000:
        proposals += 1
        mask = np.zeros(len(genes), bool)
        mask[rng.permutation(len(genes))[:len(genes)//2]] = True
        mass = np.abs(weights)[mask].sum(axis=0)
        if np.all((mass >= .35) & (mass <= .65)):
            masks.append(mask)
    assert len(masks) == NSPLIT
    masks = np.array(masks)
    save({'partition': np.repeat(np.arange(1, NSPLIT+1), len(genes)),
          'gene': np.tile(genes, NSPLIT), 'half': np.where(masks.ravel(), 'A', 'B')}, 'gene_partitions.tsv')
    save(np.einsum('sg,gk->sk', masks, np.abs(weights)), 'partition_A_weight_fractions.tsv')
    # Marginal-feature stratification is fixed to the primary cohort.
    strata = np.empty(len(genes), int)
    order = np.lexsort((genes, features.primary_mean_logcpm.to_numpy()))
    for meanbin, group in enumerate(np.array_split(order, 4)):
        var_order = group[np.lexsort((genes[group], variance42[group]))]
        for varbin, idx in enumerate(np.array_split(var_order, 4)):
            strata[idx] = 4*meanbin + varbin
    save({'gene': genes, 'primary_mean_logcpm': features.primary_mean_logcpm,
          'primary42_change_variance': variance42, 'stratum': strata}, 'geometry_matching_strata.tsv')
    np.savez_compressed(OUT / 'fixed_matrices.npz', weights=weights, W_off=woff, masks=masks, strata=strata)
    # Descriptive geometry of the frozen coefficients, independent of CARE outcomes.
    gram = weights.T @ weights
    cos = gram / np.sqrt(np.outer(np.diag(gram), np.diag(gram)))
    save(pd.DataFrame(cos, columns=PROGRAMS).assign(program=PROGRAMS), 'coefficient_cosines.tsv')
    summaries, decompositions, edge_rows, half_rows = [], [], [], []
    for label, keep in [('primary42', primary), ('nested52', np.ones(len(patients), bool))]:
        folder = OUT / label
        folder.mkdir(exist_ok=True)
        meta = patients.loc[keep].reset_index(drop=True)
        x = x_all[keep]
        blocks = list(meta.groupby('center', sort=True).indices.values())
        n, df = len(meta), len(meta)-len(blocks)
        r = centered(x, blocks)
        sigma = r.T @ r / df
        s = r @ weights
        cov = s.T @ s / df
        same = weights.T @ (np.diag(sigma)[:, None] * weights)
        cross = cov-same
        T = np.sum(woff*cov)/(2*den)
        Td = np.sum(woff*same)/(2*den)
        Tx = np.sum(woff*cross)/(2*den)
        assert np.isclose(T, Td+Tx, atol=1e-12)
        save(meta, 'patients.tsv', folder)
        save(pd.DataFrame(cov, columns=PROGRAMS), 'score_covariance.tsv', folder)
        save(pd.DataFrame(same, columns=PROGRAMS), 'same_gene_covariance.tsv', folder)
        save(pd.DataFrame(cross, columns=PROGRAMS), 'cross_gene_covariance.tsv', folder)
        save(sigma, 'gene_covariance.tsv', folder)
        perms, counts = resampling(blocks, n, 2026111004+n)
        save(perms+1, 'patient_permutation_indices.tsv', folder)
        save(counts, 'patient_bootstrap_counts.tsv', folder)
        Kscore = (s @ woff) @ s.T / (2*den)
        h = np.einsum('gi,ij,gj->g', weights, woff, weights, optimize=True)/(2*den)
        Kdiag = (r*h) @ r.T
        boot_total = bootstrap_kernel(Kscore, counts, blocks, df)
        boot_same = bootstrap_kernel(Kdiag, counts, blocks, df)
        boot_cross = boot_total-boot_same
        ci = np.quantile(boot_cross, [.025, .975])
        save({'draw': np.arange(1,NBOOT+1), 'T_total': boot_total, 'T_same_gene': boot_same,
              'T_cross_gene': boot_cross}, 'decomposition_bootstrap.tsv', folder)
        null_gene = gene_null(r, weights, woff, den, blocks, df, np.random.default_rng(2026111002+n), folder)
        gene_p = (1+np.count_nonzero(null_gene >= T))/(NNULL+1)
        mcse = null_gene.std(ddof=1)/np.sqrt(NNULL)
        mc_z = (null_gene.mean()-Td)/mcse
        assert abs(mc_z) < 6, (label, 'gene null expectation check', mc_z)
        decomposition = {'cohort': label, 'N': n, 'centers': len(blocks), 'genes': len(genes), 'T_total': T,
                         'T_same_gene': Td, 'T_cross_gene': Tx, 'same_gene_over_total_algebraic_ratio': Td/T,
                         'cross_gene_ci_low': ci[0], 'cross_gene_ci_high': ci[1], 'gene_null_mean': null_gene.mean(),
                         'gene_null_mean_mcse': mcse, 'gene_null_analytic_z': mc_z, 'gene_permutation_p': gene_p}
        decompositions.append(decomposition)
        for j in range(6):
            for k in range(j+1,6):
                edge_rows.append({'cohort': label, 'program_a': PROGRAMS[j], 'program_b': PROGRAMS[k], 'W': woff[j,k],
                                  'cov_total': cov[j,k], 'cov_same_gene': same[j,k], 'cov_cross_gene': cross[j,k],
                                  'T_total': woff[j,k]*cov[j,k]/den, 'T_same_gene': woff[j,k]*same[j,k]/den,
                                  'T_cross_gene': woff[j,k]*cross[j,k]/den})
        row = {'cohort':label, 'N':n, 'T_total':float(T), 'T_cross_gene':float(Tx),
               'cross_gene_ci_low':float(ci[0]), 'cross_gene_ci_high':float(ci[1]),
               'gene_permutation_p':float(gene_p)}
        for matched in [True, False]:
            geometry, gram_error, active = geometry_null(sigma, weights, woff, den, strata,
                  np.random.default_rng(2026111003+n+(0 if matched else 100)), folder, matched)
            tag = 'matched' if matched else 'unrestricted'
            row.update({f'geometry_{tag}_p':float((1+np.count_nonzero(geometry >= T))/(NNULL+1)),
                        f'geometry_{tag}_null_mean':float(geometry.mean()),
                        f'geometry_{tag}_excess_over_mean':float(T-geometry.mean()),
                        f'geometry_{tag}_q025':float(np.quantile(geometry,.025)),
                        f'geometry_{tag}_q975':float(np.quantile(geometry,.975)),
                        f'geometry_{tag}_gram_max_error':float(gram_error),
                        f'geometry_{tag}_active_genes':active})
        for unit in [False, True]:
            half = half_analysis(x, weights, masks, woff, den, blocks, df, perms, counts, folder, unit)
            half_rows.append({'cohort':label, **half})
            prefix = 'half_unit' if unit else 'half_original'
            row.update({f'{prefix}_{k}':v for k,v in half.items() if k != 'mode'})
        summaries.append(row)
        print(json.dumps(row, indent=2), flush=True)
    save(decompositions,'same_cross_gene_decomposition.tsv')
    save(edge_rows,'edge_decomposition.tsv')
    save(half_rows,'crosshalf_summary.tsv')
    primary_row = summaries[0]
    names = ['gene_permutation_p','geometry_matched_p','half_original_permutation_p']
    raw = [primary_row[name] for name in names]
    adj = holm(raw)
    save({'test':names,'raw_p':raw,'holm_three_primary_p':adj},'primary_tests.tsv')
    passed = bool(np.all(adj<=.05) and primary_row['T_cross_gene']>0 and primary_row['cross_gene_ci_low']>0
                  and primary_row['half_original_T']>0 and primary_row['half_original_ci_low']>0)
    save(summaries,'audit_summary.tsv')
    manifest = []
    source_files = [ROOT/'ANALYSIS_CONTRACT.md', ROOT/'00_export_gene_changes.R', ROOT/'01_score_structure_audit.py',
                    network_path, PROJECT/'GBM_Paper2_BiologicalDirections_Trajectory_MRI/02_freeze/anchored_mechanism_directions.rds',
                    PROJECT/'Paper2_CARE_Validation_20261110/results/raw_bridge_first_recurrence/calibration.tsv',
                    PROJECT.parent/'input_resources/care_bulk/data/CARE_GSE274546/CARE_pseudobulk.rds'] + list(inp.glob('*.tsv'))
    for path in source_files:
        # Raw upstream files are required only for a fresh raw export. Processed
        # replays use the fixed gene-level input and carried source provenance.
        if path.is_file():
            manifest.append({'path':str(path),'sha256':sha256(path.read_bytes()).hexdigest(),'bytes':path.stat().st_size})
    save(manifest,'INPUT_SHA256.tsv')
    decision = {'audit_gate_pass':passed, 'primary_cohort':'42 pairs with no known GLASS overlap',
                'primary_tests':dict(zip(names, map(float, raw))),
                'primary_tests_holm':dict(zip(names,map(float,adj))),
                'cross_gene_bootstrap_lower_positive':bool(primary_row['cross_gene_ci_low']>0),
                'first_crosshalf_bootstrap_lower_positive':bool(primary_row['half_original_ci_low']>0),
                'split_generation_proposals':proposals,
                'interpretation_limit':'Retrospective conditional controls; not causal identification, cell-composition correction, or independent replication',
                'python':sys.version,'numpy':np.__version__,'pandas':pd.__version__,'scipy':scipy.__version__,
                'platform':platform.platform(),'seeds':'Base seeds in contract plus N as documented in executable code; unrestricted geometry adds 100'}
    (OUT/'DECISION.json').write_text(json.dumps(decision,indent=2),encoding='utf-8')
    print(json.dumps(decision,indent=2),flush=True)


if __name__ == '__main__':
    main()
