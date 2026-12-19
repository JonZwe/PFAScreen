# %%
# Function to annotate peaks that have a known mass difference to annotated diagnostic fragement
# Data processing could also be done by the networkx package in the future
import numpy as np

def _hop_sign(src_idx, dst_idx, spec_mz):
    if spec_mz is not None:
        return '+' if spec_mz[dst_idx] > spec_mz[src_idx] else '-'
    return '+' if dst_idx > src_idx else '-'

def combine_dias_diffs(mz_array,
                       diffs, 
                       m_frags, 
                       idx_prec_diffs, 
                       idx_prec_dia_frags, 
                       idx_dia_frags, 
                       idx_differences, 
                       dist_logical, 
                       spec_formula_dias,
                       spec_mz_list = None
                       ):

    # find spectra that have at least one fragment with diagnostic and difference evidence
    dia_diff_idx = np.zeros((len(m_frags), len(mz_array)))
    for idx in np.where(np.logical_and(idx_prec_diffs, idx_prec_dia_frags))[0]:
        for diff in range(len(m_frags)):
            dia_diff_idx[diff][idx] = np.sum(np.logical_and(idx_dia_frags[idx], idx_differences[diff][idx]))


    spec_idx_dia_diff = []
    new_formula_list = []
    frag_idx_list = []
    for spec in np.where(np.sum(dia_diff_idx, axis = 0))[0]:

        # array with indices of fragments that have both dias and diffs, row 1 specifies the fragment difference # ZEROS CAN BE GET IF SECOND ENTRY IS SAVED IN A VARIABLE!!!
        diff_dia_evid = np.vstack( (np.zeros(len( np.where(np.logical_and(idx_dia_frags[spec], idx_differences[0][spec]))[0])), np.where(np.logical_and(idx_dia_frags[spec], idx_differences[0][spec]))[0]) )
        frag_diff_pairs = np.array((np.where(dist_logical[0][spec])[0], np.where(dist_logical[0][spec])[1]))
        frag_diff_pairs = np.vstack((np.zeros(frag_diff_pairs.shape[1]), frag_diff_pairs))
        for i in range(1, len(m_frags)):
            diff_and_dia_evid_i = np.vstack( (i*np.ones(len(np.where(np.logical_and(idx_dia_frags[spec], idx_differences[i][spec]))[0])), np.where(np.logical_and(idx_dia_frags[spec], idx_differences[i][spec]))[0]) ) 
            diff_dia_evid = np.concatenate( (diff_dia_evid, diff_and_dia_evid_i), axis = 1)

            frag_diff_pairs_i = np.array((np.where(dist_logical[i][spec])[0], np.where(dist_logical[i][spec])[1]))
            frag_diff_pairs_i = np.vstack((i*np.ones(frag_diff_pairs_i.shape[1]), frag_diff_pairs_i))
            frag_diff_pairs = np.concatenate((frag_diff_pairs, frag_diff_pairs_i), axis = 1)

        # fragment difference pairs that also have diagnostic evidence
        frag_diff_pairs_dias = frag_diff_pairs[:, np.isin(frag_diff_pairs[1,:], diff_dia_evid[1,:])]

        spec_mz = None if spec_mz_list is None else np.asarray(spec_mz_list[spec])

        # collect neighbours and ordered signed hop steps from each diagnostic fragment
        frag_idx = frag_diff_pairs_dias[2,:].astype('int')             # idx of first diffs
        partner_idx = frag_diff_pairs_dias[1,:].astype('int')          # respective partner that has diagnostic evidence
        diff_type = frag_diff_pairs_dias[0,:].astype('int')            # type of fragment difference
        hop_steps_list = [
            [(_hop_sign(partner_idx[k], frag_idx[k], spec_mz), diffs[diff_type[k]])]
            for k in range(len(frag_idx))
        ]

        checked_frags = frag_diff_pairs_dias[1:,:].flatten().astype('int')               # array with already checked fragments (for while loop)
        frag_diffs_comparis = frag_diff_pairs[:,np.isin(frag_diff_pairs[1,:], frag_idx)] # find neigbours of frags which are diff*1 away from dias

        while not np.all(np.isin(frag_diffs_comparis[2,:], checked_frags)):

            # find new neighbours of found diffs
            new_mask = np.isin(frag_diffs_comparis[2,:], checked_frags, invert = True)
            neighbour_idx = frag_diffs_comparis[2, new_mask].astype('int')
            neighbour_neighbour_idx = frag_diffs_comparis[1, new_mask].astype('int')
            diff_type_i = frag_diffs_comparis[0, new_mask].astype('int')

            p = np.zeros(len(neighbour_neighbour_idx), dtype=int)
            new_steps = []
            for s in range(len(neighbour_neighbour_idx)):
                prev_pos = np.where(neighbour_neighbour_idx[s] == frag_idx)[0][0]
                p[s] = partner_idx[prev_pos]
                step_sign = _hop_sign(neighbour_neighbour_idx[s], neighbour_idx[s], spec_mz)
                new_steps.append(hop_steps_list[prev_pos] + [(step_sign, diffs[diff_type_i[s]])])
            partner_idx = np.append(partner_idx, p).astype('int')

            # append data
            frag_idx = np.append(frag_idx, neighbour_idx).astype('int')
            hop_steps_list.extend(new_steps)
            
            frag_diffs_comparis = frag_diff_pairs[:, np.isin(frag_diff_pairs[1,:], frag_idx)]
            checked_frags = np.append(checked_frags, neighbour_idx)

        # only if diffs without dias are present calculate new formulas 
        if not np.all(np.isin(np.unique(frag_idx), np.unique(frag_diff_pairs_dias[1,:]))):

            if len(spec_formula_dias[spec]) != np.sum(idx_dia_frags[spec]):
                raise ValueError(
                    f'Spectrum {spec}: diagnostic formula count ({len(spec_formula_dias[spec])}) '
                    f'does not match diagnostic peak count ({np.sum(idx_dia_frags[spec])}).'
                )
        
            formula_idx = np.vstack( ( np.where(idx_dia_frags[spec])[0] , np.arange(0, np.sum(idx_dia_frags[spec])) ) ) # indices of dia peaks with corresponding formula indices
            new_formula = [None]*len(frag_idx)
            for n in range(len(frag_idx)):
                formula_pos = formula_idx[1, formula_idx[0,:] == partner_idx[n]][0]
                dia_formulas = spec_formula_dias[spec]
                base_formula = dia_formulas.iloc[formula_pos] if hasattr(dia_formulas, 'iloc') else dia_formulas[formula_pos]
                hop_label = ''.join(f'{sign}{diff_name}' for sign, diff_name in hop_steps_list[n])
                new_formula[n] = base_formula + hop_label
        
            # Duplicates should be remove in the future to make data visualization easier!
            spec_idx_dia_diff.append(spec) 
            new_formula_list.append(new_formula)
            frag_idx_list.append(frag_idx)

    return spec_idx_dia_diff, frag_idx_list, new_formula_list