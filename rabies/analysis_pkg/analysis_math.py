import numpy as np

def vcorrcoef(X, y):  # return a correlation between each row of X with y
    Xm = np.reshape(np.mean(X, axis=1), (X.shape[0], 1))
    ym = np.mean(y)
    r_num = np.sum((X-Xm)*(y-ym), axis=1)
    r_den = np.sqrt(np.sum((X-Xm)**2, axis=1)*np.sum((y-ym)**2))
    r = r_num/r_den
    return r


def elementwise_corrcoef(X, Y):
    # X and Y are each of shape num_observations X num_element
    # computes the correlation between each element of X and Y
    Xm = X.mean(axis=0)
    Ym = Y.mean(axis=0)
    r_num = np.sum((X-Xm)*(Y-Ym), axis=0)

    r_den = np.sqrt(np.sum((X-Xm)**2, axis=0)*np.sum((Y-Ym)**2, axis=0))
    r = r_num/r_den
    return r


def elementwise_spearman(X,Y):    
    order = X.argsort(axis=0)
    X_ranks = order.argsort(axis=0)
    order = Y.argsort(axis=0)
    Y_ranks = order.argsort(axis=0)
    return elementwise_corrcoef(X_ranks, Y_ranks)
    

def dice_coefficient(mask1,mask2):
    dice = np.sum(mask1*mask2)*2.0 / (np.sum(mask1) + np.sum(mask2))
    return dice


'''
LINEAR REGRESSION --- CLOSED-FORM SOLUTION
'''


def closed_form(X, Y, intercept=False):  # functions that computes the Least Squares Estimates
    if intercept:
        X = np.concatenate((X, np.ones([X.shape[0], 1])), axis=1)
    return np.linalg.inv(X.transpose().dot(X)).dot(X.transpose()).dot(Y)


def mse(X, Y, w):  # function that computes the Mean Square Error (MSE)
    return np.mean((Y-np.matmul(X, w))**2)


def dual_regression(all_IC_vectors, timeseries, temporal_demean=False, spatial_centering=False, z_maps=False):
    """Dual regression of a set of spatial maps onto a timeseries.

    Parameters
    ----------
    all_IC_vectors : numpy.ndarray of shape (n_ICs, n_voxels)
        The spatial maps (e.g. ICA priors).
    timeseries : numpy.ndarray of shape (n_timepoints, n_voxels)
        The fMRI timeseries.
    temporal_demean : bool, default=False
        Remove the temporal mean of each voxel before both regression stages.
    spatial_centering : bool, default=False
        For stage 1 only, center each frame of the timeseries and each spatial map to a mean
        of 0 across voxels (as ``fsl_glm --demean`` in FSL's dual_regression stage 1). Stage
        2 is still fitted on the original timeseries without spatial centering, to reproduce
        FSL's implementation (i.e. ``fsl_glm --demean`` in stage 2 only centers across
        time).
    z_maps : bool, default=False
        Additionally output the stage 2 coefficients converted to Z statistics (coefficient
        / standard error, as a t value converted to a Z value with the same tail
        probability), as with ``fsl_glm --out_z`` in FSL's dual_regression stage 2.

    Returns
    -------
    DR : dict
        ``'C'`` : numpy.ndarray of shape (n_voxels, n_ICs), the variance-normalized spatial
        maps.
        ``'W'`` : numpy.ndarray of shape (n_timepoints, n_ICs), the variance-normalized
        timecourses.
        ``'S'`` : numpy.ndarray of shape (n_ICs,), the scaling of each spatial map, such
        that the timeseries is modelled as ``W.dot((S*C).T)``.
        ``'Z'`` : numpy.ndarray of shape (n_voxels, n_ICs), only if ``z_maps=True``. The Z
        statistic of each stage 2 coefficient (``S*C``).

    Notes
    -----
    Because both regression stages are fitted without an intercept, centering of the data
    along time and space axes must be controlled before the regressions. Centering before
    the regression can have potentially substantial impact on the downstream results (see
    https://web.archive.org/web/20230608225935/https://mandymejia.com/2018/03/29/the-role-of-centering-in-dual-regression/).

    In all cases, the data should be temporally demeaned/detrended (RABIES
    confound_correction always does this outside this function, unless
    ``--keep_EPI_average`` is selected; otherwise this can be done internally with
    ``temporal_demean=True``). Otherwise, the mean image, i.e. the EPI anatomical contrast,
    which is not BOLD, dominates both stages: it projects onto the stage 1 timecourses, and
    the stage 2 coefficients are then effectively trying to recapitulate it.

    On the other hand, spatial centering is optional, and will remove the spatial mean of
    each frame and each map before stage 1, so that the timecourses depend only on the
    spatial patterns of the maps, at the cost of discarding the global signal from the stage
    1 fit. Whether this should be applied depends on how the input ICA components were
    derived, your statistical approach, and whether you want to apply some internal
    correction of global fluctuations or keep those fluctuations.

    - RABIES's default: no spatial centering is applied, so as to model the effect of global
      signal fluctuations, which can be of interest to mapping network-level VS global
      effects. Global signal corrections should be generally controlled at an earlier stage
      of the pipeline if desired. We also prefer this default option to minimize internal
      modifications of the data. Finally, this is also a more faithful implementation to the
      MELODIC ICA model (see below).

    - ICA obtained through FSL's MELODIC (with default options, i.e. without
      ``--remove_meantc``): does not center the data across voxels before estimating the
      spatial maps. Spatial centering is used only to compute the covariance for PCA
      dimensionality estimation and whitening, and the maps are computed from the data that
      are not spatially centered. The MELODIC model of the data is thus a linear combination
      of the maps, without a separate global (spatially uniform) term, and the maps can have
      a non-zero spatial mean. Stage 1 without spatial centering is consistent with that
      model, and keeps the global signal variations that project onto the maps. This
      consistency is however approximate when the maps are MELODIC's ``melodic_IC`` outputs,
      which are rescaled voxelwise into Z-like values.

    - FSL's dual_regression: spatial centering is always applied in stage 1 only
      (``fsl_glm --demean``). To produce outputs that closely match (although not perfectly)
      FSL's dual_regression results, use ``temporal_demean=True`` and
      ``spatial_centering=True``, and also include ``z_maps=True`` to obtain the Z maps.
    """
    if temporal_demean:
        timeseries = timeseries - timeseries.mean(axis=0)
    Y = timeseries.T
    del timeseries

    if spatial_centering:
        X = (all_IC_vectors - all_IC_vectors.mean(axis=1, keepdims=True)).T
        Y1 = Y - Y.mean(axis=0, keepdims=True)
    else:
        X = all_IC_vectors.T
        Y1 = Y
    # for one given volume, it's values can be expressed through a linear combination of the components
    W = closed_form(X, Y1, intercept=False).T
    del X, Y1
    W /= np.sqrt((W ** 2).mean(axis=0)) # the temporal domain is variance-normalized so that the weights are contained in the spatial maps

    # for a given voxel timeseries, it's signal can be explained a linear combination of the component timecourses
    C = closed_form(W, Y.T, intercept=False).T

    if z_maps:
        Z = coefficients_to_z(W, Y.T, C)

    S = np.sqrt((C ** 2).mean(axis=0)) # the component variance/scaling is taken from the spatial maps
    C /= S # the spatial maps are variance normalized; the variance is stored in S

    # we thus output a model of the timeseries of the form X = W.dot((S*C).T)
    DR = {'C':C, 'W':W, 'S':S}
    if z_maps:
        DR['Z'] = Z
    return DR


def coefficients_to_z(X, Y, B):
    """Convert least-squares coefficients into Z statistics.

    X: observations by regressors design matrix, Y: observations by elements data,
    B: elements by regressors least-squares coefficients of Y on X (without intercept).
    Returns the Z statistic of each coefficient, of shape elements by regressors.

    Written from the standard ordinary least squares formulas: residual variance
    sigma^2 = RSS / dof with dof = n - p (n observations, p regressors), standard error
    SE_j = sqrt(sigma^2 * [(X^T X)^-1]_jj), t = B / SE, and Z is the standard normal value
    with the same tail probability as t under a t distribution with dof degrees of freedom.
    This is the same computation as FSL's fsl_glm, which produces the Z maps of FSL's
    dual_regression (``basicGLM::olsfit`` in melhlprfns.cc, and the dof set in fsl_glm.cc,
    FSL MELODIC repository https://git.fmrib.ox.ac.uk/fsl/melodic, tag 2601.3), except
    that fsl_glm with ``--demean`` uses dof = n - p - 1 to account for the removed mean.

    The dof used here is only approximate: it does not account for the degrees of freedom
    already consumed before this regression, such as temporal demeaning/detrending, nuisance
    regression, frequency filtering or ICA-based cleaning during confound correction. The
    true dof is therefore lower than n - p, and the Z statistics are somewhat inflated.

    The conversion from t to Z follows nilearn (``z_score`` in nilearn/_utils/glm.py, used
    by ``nilearn.glm.contrasts.Contrast.z_score``; read in nilearn 0.7.1): the p values are
    clipped to [1e-300, 1 - 1e-16] before conversion to avoid infinite values, which caps
    the Z statistics at about +/-37, and negative statistics are converted from the
    cumulative distribution function for numerical precision.
    """
    from scipy import stats
    n, p = X.shape
    dof = n - p
    residuals = Y - X.dot(B.T)
    sigma2 = (residuals ** 2).sum(axis=0) / dof # residual variance of each element
    del residuals
    se = np.sqrt(np.outer(sigma2, np.diag(np.linalg.inv(X.T.dot(X))))) # standard error of each coefficient
    t = B / se

    # convert t values to Z values with the same tail probability, as in nilearn: p values
    # are clipped to avoid infinite Z values (|Z| is capped at about 37), and the Z value is
    # taken from the cumulative distribution function for negative statistics
    p = np.clip(stats.t.sf(t, dof), 1e-300, 1 - 1e-16)
    one_minus_p = np.clip(stats.t.cdf(t, dof), 1e-300, 1 - 1e-16)
    z = stats.norm.isf(p)
    use_cdf = z < 0
    z[use_cdf] = stats.norm.ppf(one_minus_p[use_cdf])
    return z


'''
Convergence through alternating minimization using OLS
'''

from sklearn.utils import check_random_state

def dual_OLS_fit(X, q=1, c_init=None, C_prior=None, W_prior=None, tol=1e-6, max_iter=200, verbose=1):
    # X: time by voxel matrix
    # q: number of new components to fit
    # c_init: can specify an voxel by component number matrix for initiating weights
    # C_prior: a voxel by component matrix of priors that are included in the fitting, but fixed as constant components
    
    # q defines the number of new sources to fit
    if c_init is None:
        random_state = check_random_state(None)
        c_init = random_state.normal(
            size=(X.shape[1], q))
        
    if C_prior is None:
        C_prior = np.zeros([X.shape[1], 0])
    C_prior /= np.sqrt((C_prior ** 2).sum(axis=0))
    
    C = c_init
    C /= np.sqrt((C ** 2).sum(axis=0))
    
    if W_prior is None:
        W_prior = np.zeros([X.shape[0], 0])
    W_prior /= np.sqrt((W_prior ** 2).sum(axis=0))
    num_prior_W = W_prior.shape[1]
    
    Cw = closed_form(W_prior, X).T # compute an initial C representation of W_prior
    
    for i in range(max_iter):
        C_prev = C
        C_ = np.concatenate((C, C_prior, Cw), axis=1) # add in the prior to contribute to the fitting
        
        ##### first OLS convergence step
        W = closed_form(C_, X.T).T
        
        if num_prior_W>0:
            W[:,-num_prior_W:] = W_prior # add back W_prior
               
        ##### second OLS convergence step
        C_ = closed_form(W, X).T
        C_ /= np.sqrt((C_ ** 2).sum(axis=0))
        
        if num_prior_W>0:
            Cw = C_[:,-num_prior_W:] # update Cw
            
        C = C_[:,:q] # take out the fitted components

        ##### evaluate convergence
        if q<1: # break if no new component is being fitted
            break
        lim = np.abs(np.abs((C * C_prev).sum(axis=0)) - 1).mean()
        if verbose > 2:
            print('lim:'+str(lim))
        if lim < tol:
            if verbose > 1:
                print(str(i)+' iterations to converge.')
            break
        if i == max_iter-1:
            if verbose > 0:
                print(
                    'Convergence failed. Consider increasing max_iter or decreasing tol.')
    return C, C_,W


def spatiotemporal_prior_fit(X, C_prior, num_W, num_C):
    num_priors = C_prior.shape[1]
    # first fit data-driven temporal components
    W_extra,W_, C = dual_OLS_fit(X.T, q=num_W, c_init=None, C_prior=None, W_prior = C_prior, tol=1e-6, max_iter=200, verbose=1)
    # second fit data-driven spatial components
    C_extra,C_, W = dual_OLS_fit(X, q=num_C, c_init=None, C_prior=C_prior, W_prior = W_extra, tol=1e-6, max_iter=200, verbose=1)
    Cw = C_[:,num_priors+num_C:] # take out the Cw before fitting the priors, so that it's estimation was not biased by any particular prior

    C_fitted_prior = np.zeros([X.shape[1], num_priors])
    for i in range(num_priors):
        prior = C_prior[:,i] # the prior that will be fitted
        C_extra_prior = np.concatenate((C_extra, C_prior[:,:i], C_prior[:,i+1:]), axis=1) # combine previously-fitted extra components with priors not getting fitted
        C_fit,C_, W_fit = dual_OLS_fit(X, q=1, c_init=None, C_prior=C_extra_prior, W_prior = W_extra, tol=1e-6, max_iter=200, verbose=1)

        C_fitted_prior[:,i] = C_fit[:,0]

        corr = np.corrcoef(C_fitted_prior[:,i].T, prior.T)[0,1]
        if corr<0: # if the correlation is negative, invert the weights on the fitted component
            C_fitted_prior[:,i]*=-1

    # estimate a final set for C and W, offering a final linear fit to X = WtC
    C = np.concatenate((C_fitted_prior, C_extra, Cw), axis=1)
    W = closed_form(C, X.T).T
    if num_W>0:
        W[:,-num_W:] = W_extra # add back W_prior
    W /= np.sqrt((W ** 2).mean(axis=0)) # the temporal domain is variance-normalized so that the weights are contained in the spatial maps
    C = closed_form(W, X).T

    S = np.sqrt((C ** 2).mean(axis=0)) # the component variance/scaling is taken from the spatial maps
    C /= S # the spatial maps are variance normalized; the variance is stored in S

    # Fitted priors are at the first indices
    C_fitted_prior = C[:,:num_priors]
    W_fitted_prior = W[:,:num_priors]
    S_fitted_prior = S[:num_priors]
        
    # temporal components are at the last indices
    C_temporal = C[:,num_priors+num_C:]
    W_temporal = W[:,num_priors+num_C:]
    S_temporal = S[num_priors+num_C:]

    # spatial components are in the middle
    C_spatial = C[:,num_priors:num_priors+num_C]
    W_spatial = W[:,num_priors:num_priors+num_C]
    S_spatial = S[num_priors:num_priors+num_C]

    corr_list=[]
    for i in range(num_priors):
        corr = np.corrcoef(C_fitted_prior[:,i].T, C_prior[:,i].T)[0,1]
        corr_list.append(corr)

    # we thus output a model of the timeseries of the form X = W.dot((S*C).T)
    return {'C_fitted_prior':C_fitted_prior, 'C_spatial':C_spatial, 'C_temporal':C_temporal, 
            'W_fitted_prior':W_fitted_prior, 'W_spatial':W_spatial, 'W_temporal':W_temporal, 
            'S_fitted_prior':S_fitted_prior, 'S_spatial':S_spatial, 'S_temporal':S_temporal, 
            'corr_list':corr_list}

'''

def closed_form_3d(X,Y):
    return np.matmul(np.matmul(np.linalg.inv(np.matmul(X.transpose(0,2,1),X)),X.transpose(0,2,1)),Y)

def lme_stats_3d(X,Y):
    #add an intercept
    X=np.concatenate((X,np.ones((X.shape[0],X.shape[1],1))),axis=2)
    [num_comparisons,num_observations,num_predictors] = X.shape
    [num_comparisons,num_observations,num_features] = Y.shape

    w=closed_form_3d(X,Y)

    residuals = Y-np.matmul(X, w)
    MSE = (((residuals)**2).sum(axis=1)/(num_observations-num_predictors))


    var_b = np.expand_dims(MSE, axis=1)*np.expand_dims(np.linalg.inv(np.matmul(X.transpose(0,2,1),X)).diagonal(axis1=1,axis2=2), axis=2)
    sd_b = np.sqrt(var_b) # standard error on the Betas
    ts_b = w/sd_b # calculate t-values for the Betas
    p_values =[2*(1-stats.t.cdf(np.abs(ts_b[:,i,:]),(num_observations-num_predictors))) for i in range(ts_b.shape[1])] # calculate a p-value map for each predictor

    return ts_b,p_values,w,residuals

'''
