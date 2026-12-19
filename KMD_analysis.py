import pandas as pd
import numpy as np
from pyteomics import mass
import re

def _cluster_single_unit(mz_arr, rep_unit, hs_tol, n_min):
    n_pts = len(mz_arr)
    modulo = mz_arr % rep_unit
    KM = mz_arr * round(rep_unit) / rep_unit
    KMD = KM - np.round(KM)

    if n_pts == 0:
        return KMD, np.array([], dtype=int), np.array([], dtype=float), np.array([], dtype=bool)

    order = np.argsort(modulo, kind='mergesort')
    mod_s = modulo[order]
    hs_s = np.full(n_pts, -1, dtype=int)

    gid = 0
    for n in range(n_pts):
        if hs_s[n] == -1:
            hs_s[n] = gid
            i = n + 1
            while i < n_pts and (mod_s[i] - mod_s[n]) < hs_tol:
                hs_s[i] = gid
                i += 1
            gid += 1

    # Merge trailing modulo values that wrap around 0 / rep_unit into group 0
    k = n_pts - 1
    while k > 0 and hs_s[k] != hs_s[0] and ((mod_s[0] + rep_unit) - mod_s[k]) < hs_tol:
        hs_s[k] = hs_s[0]
        k -= 1

    hs_num = np.empty(n_pts, dtype=int)
    hs_num[order] = hs_s

    unique_homologues = np.zeros(n_pts, dtype=float)
    for g in np.unique(hs_num):
        mask = hs_num == g
        unique_homologues[mask] = float(len(np.unique(np.round(mz_arr[mask]))))

    min_homologues = unique_homologues >= n_min
    return KMD, hs_num, unique_homologues, min_homologues

def KMD_analysis(
        mz_vec, 
        RT_vec, 
        diffs = 'CF2', 
        hs_tol = 0.005, 
        n_min = 3
        ):
    
    '''
    Function to perform Kendrick mass defect (KMD) analysis based on accurate mass and a predefined repeating unit
    Parameters: mz_vec: array of m/z values of a MS1 feature list, RT_vec: corresponding retention time array
    diffs: string, numeric value, or list of repeating units (e.g., 'CF2' or ['CF2', 'C2F4']),
    hs_tol: absolute mass tolerance, n_min: minimum number of homologues to be clustered into a homologous series
    '''

    if isinstance(diffs, (str, int, float, np.integer, np.floating)) and not isinstance(diffs, bool):
        diffs = [diffs]

    # Convert formula(s) or numeric values to masses
    m_diffs = np.zeros(len(diffs))
    for n, diff in enumerate(diffs):
        if isinstance(diff, (int, float, np.integer, np.floating)) and not isinstance(diff, bool):
            m_diffs[n] = float(diff)
        elif re.search('[a-zA-Z]', str(diff)) is None:
            m_diffs[n] = float(diff)
        else:
            m_diffs[n] = mass.calculate_mass(formula = str(diff))

    orig_index = mz_vec.index if isinstance(mz_vec, pd.Series) else pd.RangeIndex(len(mz_vec))
    mz_arr = np.asarray(mz_vec, dtype=float)

    if len(m_diffs) == 0:
        raise ValueError('diffs must contain at least one repeating unit.')

    best_kmd = None
    best_hs = None
    best_uh = None
    best_min = None
    hs_offset = 0

    for rep_unit in m_diffs:
        kmd, hs_num, unique_homologues, min_homologues = _cluster_single_unit(mz_arr, rep_unit, hs_tol, n_min)
        hs_num_offset = hs_num + hs_offset
        if len(hs_num_offset) > 0:
            hs_offset = int(np.max(hs_num_offset)) + 1

        if best_uh is None:
            best_kmd = kmd
            best_hs = hs_num_offset
            best_uh = unique_homologues
            best_min = min_homologues
        else:
            better = unique_homologues > best_uh
            best_kmd = np.where(better, kmd, best_kmd)
            best_hs = np.where(better, hs_num_offset, best_hs)
            best_uh = np.where(better, unique_homologues, best_uh)
            best_min = np.where(better, min_homologues, best_min)

    result_df = pd.DataFrame(
        data = {
            'KMD': best_kmd,
            'hs_number': best_hs,
            'unique_homologues': best_uh,
            'min_homologues': best_min,
        },
        index = orig_index,
    )
    result_df.sort_values('min_homologues', inplace = True)

    return result_df
