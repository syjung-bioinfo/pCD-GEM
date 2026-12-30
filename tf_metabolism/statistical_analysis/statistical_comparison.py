import warnings
from functools import partial

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon, ttest_ind, ttest_rel, ranksums, mannwhitneyu, fisher_exact
from statsmodels.stats.multitest import fdrcorrection

def reaction_presence_comparison(condition1_df, condition2_df,
                                 p_value_cutoff=0.05, filter_by='FDR'):
    """Test whether a reaction's PRESENCE differs between two groups.

    Counterpart to two_grouped_data_comparison, which only ever sees samples
    where the reaction exists. A NaN here means the reaction is absent from that
    sample's context-specific GEM — a structural zero. That is a different event
    from a predicted flux of 0.0, and carries its own signal: a reaction dropped
    from most patients in one group but retained in the other is a difference in
    model content, not in flux magnitude, and no flux test can express it.

    Parameters
    ----------
    condition1_df, condition2_df : pd.DataFrame
        Rows = reactions, columns = samples. NaN = reaction absent.
    p_value_cutoff : float
        Significance threshold (default 0.05).
    filter_by : str
        'FDR' — Benjamini-Hochberg adjusted p < cutoff (default)
        'raw_p' — raw Fisher p < cutoff
        'None' — return all rows unfiltered

    Returns
    -------
    pd.DataFrame indexed by reaction, with presence counts, rates, Fisher exact
    odds ratio and p-value.
    """
    N1 = condition1_df.shape[1]
    N2 = condition2_df.shape[1]
    shared = list(set(condition1_df.index) & set(condition2_df.index))

    rows, index = [], []
    for rxn in shared:
        present1 = int(condition1_df.loc[rxn, :].notna().sum())
        present2 = int(condition2_df.loc[rxn, :].notna().sum())
        absent1, absent2 = N1 - present1, N2 - present2

        # Nothing to test when the reaction is in every model (or in none).
        if absent1 == 0 and absent2 == 0:
            continue
        if present1 == 0 and present2 == 0:
            continue

        try:
            oddsr, pvalue = fisher_exact([[present1, absent1],
                                          [present2, absent2]])
        except Exception:
            continue
        if np.isnan(pvalue):
            continue

        rate1, rate2 = present1 / N1, present2 / N2
        rows.append([present1, N1, rate1, present2, N2, rate2, oddsr, pvalue,
                     'Enriched in condition2' if rate2 > rate1 else
                     ('Depleted in condition2' if rate2 < rate1 else 'Unchanged')])
        index.append(rxn)

    cols = ['Condition1 present', 'Condition1 total', 'Condition1 rate',
            'Condition2 present', 'Condition2 total', 'Condition2 rate',
            'Odds ratio', 'P', 'Status']
    df = pd.DataFrame(rows, index=index, columns=cols)
    if df.empty:
        return df

    if filter_by == 'FDR':
        _, fdr = fdrcorrection(df['P'].values)
        df.insert(df.columns.get_loc('P') + 1, 'FDR (adjusted P)', fdr)
        df = df[df['FDR (adjusted P)'] < p_value_cutoff]
    elif filter_by == 'raw_p':
        df = df[df['P'] < p_value_cutoff]

    return df.sort_values('P')

# Suppress scipy precision-loss warnings caused by near-identical data
warnings.filterwarnings('ignore', category=RuntimeWarning,
                        message='Precision loss occurred in moment calculation')

def _rank_biserial_corr(pop1, pop2):
    """Compute rank-biserial correlation from Mann-Whitney U statistic.

    r_rb = 1 - 2U / (n1 * n2)
    Range: [-1, +1]. |r_rb| > 0.5 corresponds to a 'large' effect size.
    Returns (U, rbc). Returns (nan, nan) on error.
    """
    n1, n2 = len(pop1), len(pop2)
    if n1 == 0 or n2 == 0:
        return np.nan, np.nan
    try:
        res = mannwhitneyu(pop1, pop2, alternative='two-sided')
        U   = res.statistic
        rbc = 1.0 - 2.0 * U / (n1 * n2)
        return U, rbc
    except Exception:
        return np.nan, np.nan

# Both groups must retain this many models for a feature to be tested; a group of one or
# two samples tells neither test anything.
MIN_SAMPLES = 3

def two_grouped_data_comparison(condition1_df, condition2_df,
                                related=False,
                                p_value_cutoff=0.05,
                                filter_by='FDR',
                                force_non_parametric=False,
                                rbc_cutoff=None,
                                parametric_min_n=100,
                                min_abs_diff=None):
    """Compare two groups of flux/omics profiles.

    One test is chosen for the whole comparison from the cohort size. Choosing
    per feature would mix rank-sum and t-test rows into one BH-FDR family, and
    would let a reaction's test depend on how many GEMs retained it.

    NaNs are dropped per feature, so for flux data the reported n counts samples
    whose GEM contains that reaction. NaN (absent from the model) and 0.0
    (present, no predicted flux) are different events and are never pooled.

    Parameters
    ----------
    condition1_df, condition2_df : pd.DataFrame
        Rows = features (reactions/genes), columns = samples.
    related : bool
        Paired test if True.
    p_value_cutoff : float
        Significance threshold (default 0.05).
    filter_by : str
        'FDR'   — Benjamini-Hochberg adjusted p < p_value_cutoff  (default)
        'raw_p' — raw p < p_value_cutoff  (paper Section 2.10 for flux DF)
        'Bonferroni' — Bonferroni-corrected p
        'None'  — return all results without filtering
        'adaptive' — use the criterion belonging to the selected test:
          rank-sum → raw p + |rbc| > rbc_cutoff; Welch → BH-FDR. Only that
          test's columns are emitted (no rbc on the Welch path, no FDR on the
          rank-sum path).
    force_non_parametric : bool
        Force Wilcoxon rank-sum test regardless of cohort size.
    rbc_cutoff : float or None
        Require |rank-biserial corr| > rbc_cutoff. Rank-sum path only; the paper
        (Section 2.10) uses 0.5.
    parametric_min_n : int
        Samples per group (BOTH groups, i.e. min(n1, n2)) at or above which the
        parametric path is used. The threshold guards the rank-sum path, not the
        t-test one: rank-sum's type I error grows with n when the groups differ
        in spread (9.5% at n=10 up to 74.7% at n=1000), while Welch holds nominal
        throughout — Fagerland 2012, BMC Med Res Methodol 12:78, Table 4.

        Uses min(n1, n2), not max: the parametric validity is set by the smaller
        group, whose sample mean must be near-normal (CLT); a max-based rule
        would wrongly pass, say, 1000-vs-5 to Welch. Default 100.
    min_abs_diff : float or None
        Skip a feature when |mean2 - mean1| falls below this. Flux comes from an
        LP solver, so groups can differ by less than its precision while a
        near-zero within-group variance still drives p to ~0. None disables the
        check (correct for omics, whose scale is not a solver artefact).
    """
    while filter_by not in ['FDR', 'Bonferroni', 'None', 'raw_p', 'adaptive']:
        print('Input argument filter_by is not correct.')
        filter_by = input("Choose ['FDR'/'raw_p'/'Bonferroni'/'None'/'adaptive']: ")

    pure_condition1_df = condition1_df
    pure_condition2_df = condition2_df

    # Select the test once, from the cohort size
    use_non_parametric = (force_non_parametric
                          or pure_condition1_df.shape[1] < parametric_min_n
                          or pure_condition2_df.shape[1] < parametric_min_n)

    if use_non_parametric:
        method = 'Wilcoxon signed-rank test' if related else 'Wilcoxon rank-sum test'
    elif related:
        method = 'T-test on two paired samples'
    else:
        # Welch, not Student: Levene rejects equal variance for 80% of the flux
        # reactions that reach significance (Delacre et al. 2017).
        method = "Welch's t-test on two independent samples"

    target_function = {
        'Wilcoxon signed-rank test': wilcoxon,
        'Wilcoxon rank-sum test': ranksums,
        'T-test on two paired samples': ttest_rel,
        "Welch's t-test on two independent samples": partial(ttest_ind, equal_var=False),
    }[method]

    use_wilcoxon_ranksum = (method == 'Wilcoxon rank-sum test')

    # Result columns
    base_cols = ['Condition1 n', 'Condition1 mean', 'Condition1 std',
                 'Condition2 n', 'Condition2 mean', 'Condition2 std',
                 'Method', 'P']
    if use_wilcoxon_ranksum:
        base_cols.append('Rank-biserial corr')
    base_cols += ['log2 (condition2/condition1)', 'Status']

    result_df_dict = {c: [] for c in base_cols}
    result_df_index = []

    pure_index_list = list(set(pure_condition1_df.index) & set(pure_condition2_df.index))

    for each_index in pure_index_list:
        pop1 = pure_condition1_df.loc[each_index, :].dropna().values.tolist()
        pop2 = pure_condition2_df.loc[each_index, :].dropna().values.tolist()
        n1, n2 = len(pop1), len(pop2)

        if n1 < MIN_SAMPLES or n2 < MIN_SAMPLES:
            continue

        mean1 = np.mean(pop1)
        mean2 = np.mean(pop2)

        # Below solver precision the groups are indistinguishable, whatever the
        # variance says.
        if min_abs_diff is not None and abs(mean2 - mean1) < min_abs_diff:
            continue

        error = False
        rbc = np.nan
        try:
            if use_wilcoxon_ranksum:
                # mannwhitneyu gives both the p-value and rbc; ranksums has no U.
                res = mannwhitneyu(pop1, pop2, alternative='two-sided')
                pvalue = res.pvalue
                U = res.statistic
                rbc = 1.0 - 2.0 * U / (n1 * n2)
            else:
                _, pvalue = target_function(pop1, pop2)
        except Exception:
            error = True
            pvalue = np.nan

        if np.isnan(pvalue) or error:
            continue

        if mean1 * mean2 < 0.0:
            status = 'Reversed'
        elif mean1 == mean2:
            status = 'Unchanged'
        elif abs(mean2) > abs(mean1):
            status = 'UP'
        else:
            status = 'DOWN'

        if mean1 == 0 or mean2 / mean1 <= 0:
            log2FC = np.nan
        else:
            log2FC = np.log2(mean2 / mean1)

        row = [n1, mean1, np.std(pop1), n2, mean2, np.std(pop2),
               method, pvalue]
        if use_wilcoxon_ranksum:
            row.append(rbc)
        row += [log2FC, status]

        result_df_index.append(each_index)
        for col, val in zip(base_cols, row):
            result_df_dict[col].append(val)

    result_df_columns = list(base_cols)

    effective_filter = filter_by
    if filter_by == 'adaptive':
        effective_filter = 'raw_p' if use_wilcoxon_ranksum else 'FDR'

    # P-value correction columns, depending on filter_by
    p_insert_pos = result_df_columns.index('P') + 1
    bonf_col = ''
    if effective_filter == 'FDR' and result_df_index:
        _, p_value_corrected = fdrcorrection(result_df_dict['P'])
        result_df_columns.insert(p_insert_pos, 'FDR (adjusted P)')
        result_df_dict['FDR (adjusted P)'] = list(p_value_corrected)
        fdr_col = 'FDR (alpha=%s)' % str(p_value_cutoff)
        result_df_columns.insert(p_insert_pos + 1, fdr_col)
        fdr_passed = np.array(p_value_corrected) < p_value_cutoff
        result_df_dict[fdr_col] = [
            str(i).replace('True', 'Passed').replace('False', 'Failed')
            for i in fdr_passed
        ]
    elif effective_filter == 'raw_p':
        rawp_col = 'P (alpha=%s)' % str(p_value_cutoff)
        result_df_columns.insert(p_insert_pos, rawp_col)
        rawp_passed = np.array(result_df_dict['P']) < p_value_cutoff
        result_df_dict[rawp_col] = [
            str(i).replace('True', 'Passed').replace('False', 'Failed')
            for i in rawp_passed
        ]
    elif effective_filter == 'Bonferroni':
        alpha = p_value_cutoff / len(result_df_index) if result_df_index else p_value_cutoff
        bonf_col = 'Bonferroni (alpha=%s)' % str(alpha)
        result_df_columns.insert(p_insert_pos, bonf_col)
        bonf_passed = np.array(result_df_dict['P']) < alpha
        result_df_dict[bonf_col] = [
            str(i).replace('True', 'Passed').replace('False', 'Failed')
            for i in bonf_passed
        ]

    # Primary P-value filter
    raw_p_arr = np.array(result_df_dict['P'], dtype=float)

    if effective_filter == 'FDR' and result_df_index:
        filter_array = np.array(result_df_dict['FDR (adjusted P)']) < p_value_cutoff
    elif effective_filter == 'raw_p':
        filter_array = raw_p_arr < p_value_cutoff
    elif effective_filter == 'Bonferroni':
        filter_array = np.array(result_df_dict[bonf_col]) == 'Passed'
    else:
        filter_array = np.ones(len(result_df_index), dtype=bool)

    # Effect-size filter (|rbc| > 0.5), rank-sum only
    apply_rbc_filter = (rbc_cutoff is not None and use_wilcoxon_ranksum
                        and bool(result_df_index))
    if apply_rbc_filter:
        rbc_arr = np.abs(np.array(result_df_dict['Rank-biserial corr'], dtype=float))
        filter_array = filter_array & (rbc_arr > rbc_cutoff)

    if effective_filter != 'None' or apply_rbc_filter:
        for col in result_df_columns:
            result_df_dict[col] = list(
                np.array(result_df_dict[col])[filter_array]
            )
        result_df_index = list(np.array(result_df_index)[filter_array])

    result_df = pd.DataFrame(
        data=result_df_dict,
        columns=result_df_columns,
        index=result_df_index
    )
    return result_df
