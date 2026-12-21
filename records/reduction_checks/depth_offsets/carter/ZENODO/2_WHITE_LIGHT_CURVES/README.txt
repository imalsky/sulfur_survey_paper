This folder contains fits done to the full set of JWST, TESS and NGTS lightcurves together with the radial-velocities in Faedi+2011. A quadratic law was used. To reproduce the posterior sampling install juliet (the development version) and simply run the fit.py script. 

The priors-and-posteriors folder contains, as the name suggests, the priors and posteriors of (and the data used for) the fit in the “juliet” format. This folder contains the following files:

The priors.dat file contains the priors on all the parameters. All the parameters are detailed in the juliet documentation, but the ones that might of interest are the Period of the orbit (P_p1), time-of-transit center (t0_p1), impact parameter (b_p1), stellar density (rho, in kg/m3) and the Rp/Rstar for each instrument (p_p1_instrument). 

The first column has the parameter name, the second the prior distribution, and the third the prior ranges of the prior.

Conversions of names are as follows:

NIRISS-filt8-det6 == NIRISS SOSS/Order 2
NIRISS-filt8-det5 == NIRISS SOSS/Order 1
NIRCam-filt4-det1 == NIRCam F210M
NIRCam-filt5-det2 == NIRCam F322W2
NIRSpec-filt6-det3 == NIRSpec G395H/NRS1
NIRSpec-filt6-det4 == NIRSpec G395H/NRS2
NIRSpec-filt7-det3 == NIRSpec PRISM

The posteriors.dat file contains the posterior statistics for each parameter (median and upper and lower credibility bands).

The lc.dat and rvs.dat files contain the lightcurves and the radial-velocities, respectively. For lightcurves on which linear models are used, the columns following the instrument names indicate the regressors.

The GP_lc_regressors.dat contains the Gaussian Process regressors (time in this case) for each instruments on which a GP was used (TESS, NIRISS and NIRCam).

The _dynesty_DNS_posteriors.pkl is a pickle file containing the actual posterior distribution of the fit. You can open it by doing:

import pickle

posteriors = pickle.load( open(‘_dynesty_DNS_posteriors.pkl‘, ‘rb‘) )

This loads a dictionary. The posterior distributions are in posteriors[‘posterior_samples‘].

Finally, if you want to make some plots (and check what each instrument name means) you can check the plots.ipynb notebook (development version of juliet required).