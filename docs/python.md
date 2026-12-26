# Python interface {#python}

The likelihood of MG-MAMPOSSt can be called from Python with the module `pymamposst.py`. The script `run_joint.py` uses it to run a MCMC on two or more data-sets of the same cluster.

## Installation

The library `libpymamposst` is compiled by cmake together with the main code. From the main folder:

```{.sh}
mkdir -p build && cd build
cmake -DCMAKE_INSTALL_PREFIX:PATH=$PWD/../sw ..
cmake --build . && cmake --install .
cd ..
pip install numpy scipy matplotlib emcee tqdm getdist
```

The likelihood needs only numpy; the other packages are for the MCMC and the plots. Run Python from the main folder: the library is searched in `build` and `sw/lib`, or in the path given by the environment variable `MAMPOSST_LIB`.

## Likelihood of one data-set

```{.py}
from pymamposst import Mamposst

gal = Mamposst("data/data_DESI.dat", mass="NFW", beta="C", nr="pNFW",
               z=0.023, rmin=0.05, rmax=2.3)
print(gal.params)                                # parameters needed by the likelihood
gal.nll(r200=1.9, rs=0.5, rc=0.7, beta=1.2)      # -ln(L)
gal.total_mass([0.1, 1.0], r200=1.9, rs=0.5)     # M(r) in solar masses
```

The value of -ln(L) is the one given by the main code, without priors and lensing. Models, names and units are those of the parameter file:

- the data file has two lines of header, then R in kpc, velocity and error in km/s; the parameters are in Mpc;
- `beta` and `beta2` are \f$ (1-\beta)^{-1/2} \f$; for the models ML, OM and WJ `beta` is a radius;
- `gamma` is A3 of the models with a gNFW profile;
- `rho0gas`, `rhostar`, `rho0gas2` are in \f$ 10^{13} M_\odot/\mathrm{Mpc}^3 \f$ and `xlumbcg` in \f$ 10^{11} \f$ solar luminosities.

Main options of `Mamposst` (all of them are in `help(Mamposst)`):

| Option | Meaning |
|:-------|:--------|
| `mass`, `beta`, `nr` | models of mass, anisotropy and number density: `M(r)`, `Beta(r)`, `N(R)` of the parameter file |
| `z`, `H0`, `Om`, `Ol` | redshift and cosmology |
| `rmin`, `rmax` | radial range of the fit in Mpc |
| `vmean` | mean velocity subtracted from the data. Default: robust mean of the data-set, as in the main code |
| `fit_nr` | `True` if `rc` is a free parameter (`nrc=1`), `False` if it comes from an external fit (`nrc=0`) |
| `free_rbeta` | use the parameter `rbeta` as scale radius of the models gT, gOM and BP (`FreeBeta=1`) |
| `weights` | use the fourth column of the data as weight |
| `bcg`, `bcg_data` | add the mass of the BCG (parameters `rjaffe`, `xmstar`) and the fit of its velocity dispersion |
| `baryons`, `kbeta` | add gas and galaxies, with the gas profile 0, 1 or 2 (double beta-model) |
| `fr` | f(R) gravity in the model mNFW_GC |

## Joint analysis: the script run_joint.py

Independent data-sets of the same cluster (for example, red and blue galaxies) have the same mass profile, but different number density and anisotropy. The joint likelihood is \f$ -\ln L=-(\ln L_1+\ln L_2+\dots) \f$. Change the section `SETTINGS` of the script:

| Variable | Meaning |
|:---------|:--------|
| `DATA` | name and file of each data-set |
| `OPTIONS`, `OPTIONS_OF` | options of `Mamposst` for all the data-sets, and for each of them |
| `SHARED` | parameters with the same value in all the data-sets |
| `SEPARATE` | parameters with a value for each data-set: `rc` becomes `rc_d1`, `rc_d2` |
| `FIXED` | parameters which are not varied, for example `{"gamma": 1.0}`. Remove them from `SHARED` and `PRIORS` |
| `PRIORS` | `(low, high)` flat, `(low, high, "log")` flat in the logarithm, `(mean, sigma, "gauss")` Gaussian |
| `START` | starting values |
| `NSTEPS`, `BURN`, `NCORES` | steps of each walker, steps removed at the beginning, number of processes |
| `ROOT` | name of the output files |

then run

```{.sh}
python3 run_joint.py
```

The script prints the maximum of the posterior, the median and the 68% interval of each parameter. It writes the chain in the format of getdist (`Output/joint.txt`, `Output/joint.paramnames`) and the triangle plot (`Output/joint.png`).

**Convergence**: the script prints `steps/tau`, where tau is the autocorrelation time of the chain. It should be larger than 50, otherwise increase `NSTEPS`. If `gamma` is not constrained by the data, it is degenerate with `rs` and the convergence is slow: in this case it can be fixed.

## Joint likelihood in your own code

```{.py}
from pymamposst import Mamposst, JointLikelihood, mean_velocity

v0  = mean_velocity("red.dat", "blue.dat")     # common rest-frame
opt = dict(mass="gNFW", beta="C", nr="pNFW", z=0.2, vmean=v0)
joint = JointLikelihood(
    {"red": Mamposst("red.dat", **opt), "blue": Mamposst("blue.dat", **opt)},
    shared=["r200", "rs", "gamma"],
    separate=["rc", "beta"],
    priors={"r200": (0.5, 5, "log"), "rs": (0.05, 5, "log"), "gamma": (0.05, 1.95),
            "rc": (0.05, 5, "log"), "beta": (0.5, 7, "log")})

joint.names             # order of the parameters in theta
theta = [1.9, 0.5, 1.0, 0.4, 1.2, 0.8, 1.2]
joint.nll(theta)        # -(lnL_1 + lnL_2)
joint.logprob(theta)    # ln(prior) + ln(L), for any MCMC code

if __name__ == "__main__":                              # needed if ncores > 1
    sampler = joint.sample(theta, nsteps=5000, ncores=4)    # emcee
    joint.save_chain(sampler, "Output/joint", discard=1000)
```

With the settings of `run_joint.py`, the same object is given by `from run_joint import build; joint, theta = build()`.

## Notes

- Each data-set can have its own models of anisotropy and number density, and its own radial range.
- The data-sets must not have galaxies in common, which would be counted twice. For the same reason the velocity dispersion of the BCG must be given to one data-set only (its mass to all).
- By default each data-set is centred on its own mean velocity. For populations of the same cluster it is better to give the common value with `vmean`, as `run_joint.py` does.
- To add other terms, such as a lensing likelihood, sum them to `joint.logprob(theta)`.
- The calls can be made in parallel with processes, not with threads.

A complete example with mock data is in `examples/joint_likelihood.py`.
