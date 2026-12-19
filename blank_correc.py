import numpy as np

def blank_correc(mass_vec, 
                 RT_vec, 
                 intens_vec, 
                 mass_vec_B, 
                 RT_vec_B, 
                 intens_vec_B, 
                 m_tol, RT_tol, 
                 fold_change
                 ):
    '''
    Basic function to perform a blank correction based on accurate mass- and RT-comparision and fold change
    Input data: np.array of mass, RT, intensity for both sample and blank
    m_tol: absolute mass tolerance, RT_tol: retention time tolerance, fold_change: desired fold change
    Output data: boolean indices of overlapping features (not in blank and inverted: in blank)
    '''

    # create a difference and ratio matrices with n x n dimensions for mz, RT, and intens
    # create meshgrids
    xxmz, yymz = np.meshgrid(mass_vec, mass_vec_B)
    xxRT, yyRT = np.meshgrid(RT_vec, RT_vec_B)
    xxintens, yyintens = np.meshgrid(intens_vec, intens_vec_B)
    
    # calculate difference and intensity ratio
    diff_mz = abs(xxmz - yymz)
    diff_RT = abs(xxRT - yyRT)
    xxintens_f = np.asarray(xxintens, dtype=float)
    yyintens_f = np.asarray(yyintens, dtype=float)
    intens_ratio = np.where(xxintens_f > 0, np.inf, 0.0)
    np.divide(xxintens_f, yyintens_f, out=intens_ratio, where=yyintens_f != 0)
    
    mass_bool = diff_mz <= m_tol
    RT_bool = diff_RT <= RT_tol
    
    if isinstance(fold_change, (int, float, np.integer, np.floating)) and not isinstance(fold_change, bool):
        intens_bool = intens_ratio <= fold_change
        total_bool = mass_bool.astype('int') * RT_bool.astype('int') * intens_bool.astype('int')
    else:
        total_bool = mass_bool.astype('int') * RT_bool.astype('int')

    # find indizes of features in blank
    idx_in_blank =  np.sum(total_bool, axis = 0) > 0 # index of features that occur in the blank
    idx_not_in_blank = idx_in_blank == 0             # features that are unique to the sample 
    
    return idx_not_in_blank, idx_in_blank, total_bool