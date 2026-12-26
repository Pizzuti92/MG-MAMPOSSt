# Introduction {#mainpage}

This document describes the functions and subroutines of MG-MAMPOSSt, collected in the
file `MAM.f` and made available in the library `libMAM.a`. For the usage of the code, the input
parameters and the output files see the `README.md` file.

| Group | Content |
|:------|:--------|
| @ref MAM | likelihood, Jeans equation, mass, number density and anisotropy profiles |
| @ref MCMC | priors, random walk, output of the chain, objective functions of the optimizers |
| @ref MOD | effective mass and screening radius in chameleon and DHOST gravity |
| @ref WL | lensing likelihood |
| @ref BCG | kinematics of the Brightest Cluster Galaxy, mass of gas and galaxies |
| @ref UTIL | robust statistics, sorting, input/output |

## Using the library

Most of the routines take the parameters of the model from the COMMON block `paramsoptS.i`, which
must be included in the calling program together with the implicit typing used in the code. This is
a complete program, which prints the total mass of a NFW cluster inside 1 Mpc:

\code{.f90}
      program test
      implicit real*8 (a-h,o-z)
      implicit integer*4 (i-n)
      include 'paramsoptS.i'

      kmp=1                 ! NFW
      r200=1.41
      rs=0.3
      v200=10.*70.*r200     ! h0=70, z=0
      xmstar=0.d0           ! no BCG
      rjaf=0.03             ! it must be > 0 also without BCG
      write(*,*) fmass(1.0d0)
      end
\endcode

It has to be linked to all the libraries in the build folder:

\code{.sh}
gfortran -o test.e test.f -L build/ -lMAM -L build/GamI/ -lGamI \
  -L build/Newuoa/ -lNewuoa -L build/JJin/ -lJJin \
  -L build/Utili/ -lUtili -L build/Powell/ -lPowell
\endcode

All the variables needed by a routine must be set before calling it. The examples given for the single
routines can be copied in the same program, in place of the lines after `include`.

## Python

The likelihood can be called from Python with the module `pymamposst.py`, and the script `run_joint.py` runs the joint
analysis of more data-sets: see @ref python. The module uses the routines pylike(), pymass() and pyrobust() of `pymam.f`,
which set all the variables of the COMMON blocks at each call.

## Main variables

Lengths are in Mpc, velocities in km/s and masses in solar masses.

| Variable | Meaning |
|:---------|:--------|
| `r200`, `rs` | virial and scale radius of the mass profile |
| `rc` | scale radius of the number density profile |
| `v200` | circular velocity at `r200`, equal to \f$ 10\,H(z)\,r_{200} \f$ |
| `cbe`, `cbe0` | anisotropy parameters \f$ (1-\beta)^{-1/2} \f$ at large radii and in the center; `cbe` is a radius for ML, OM and WJ |
| `rbeta` | scale radius of the anisotropy profile, if `ifreeBeta=1` |
| `tmass`, `screen`, `dA3` | parameters A1, A2, A3 of the mass model |
| `eim` | exponent of the Einasto and b-NFW profiles |
| `rjaf`, `xmstar`, `xlumbcg` | scale radius, mass-to-light ratio and luminosity of the BCG |
| `rhog1`, `rsga1` | density and scale radius of the gas |
| `rhog2`, `rsga2` | the same for the second component of the gas, if `kalpha=2` |
| `rhost1`, `rst1` | density and scale radius of the galaxies |
| `h0`, `Omegam`, `Olam`, `za` | cosmological parameters and redshift of the cluster |

## Mass models

The model is given by `kmp`. In the table \f$ x=r/r_s \f$ and \f$ m(x)=\ln(1+x)-x/(1+x) \f$; profiles in GR are
normalized to \f$ M_{200} \f$ at \f$ r_{200} \f$.

| kmp | M(r) | Profile | Parameters |
|:----|:-----|:--------|:-----------|
| 1 | NFW | \f$ M\propto m(x) \f$ | |
| 2 | Her | \f$ M\propto x^2/(1+x)^2 \f$ | |
| 3 | PIEMD | \f$ M\propto r_\text{cut}\arctan(r/r_\text{cut})-r_s\arctan x \f$ | `rcut` |
| 4 | Bur | \f$ M\propto \ln(1+x^2)+2\ln(1+x)-2\arctan x \f$ | |
| 5 | SoftIS | \f$ M\propto x-\arctan x \f$ | |
| 6 | Eis | \f$ M\propto \gamma(3m,\,2m\,x^{1/m}) \f$ | \f$ m \f$ = `eim` |
| 8 | mNFW_BH | \f$ M\propto m(x)+\frac{Y_1}{4}x^2\frac{1-x}{(1+x)^3} \f$ | \f$ Y_1 \f$ = A1, \f$ Y_2 \f$ = A2 (lensing) |
| 9 | mNFW_GC | \f$ \rho\propto x^{-1}(1+x)^{-b} \f$ + chameleon field | A1, A2, \f$ b \f$ = `eim` |
| 10 | gNFW | \f$ \rho\propto x^{-\gamma}(1+x)^{\gamma-3} \f$ | \f$ \gamma \f$ = A3 |
| 11 | mBur_GC | Burkert + chameleon field | A1, A2 |
| 12 | mEin_GC | Einasto + chameleon field | A1, A2, \f$ m \f$ = `eim` |
| 13 | RG | baryons in Refracted Gravity, see rgmass() | \f$ \epsilon_0 \f$ = A1, \f$ \log_{10}\rho_c \f$ = A2, \f$ Q \f$ = A3 |
| 14 | BS | \f$ M/M_{200}=\tanh(x^{A_1})+10^{-3}A_3\,x^{A_2} \f$, constant for \f$ x>2 \f$ | A1, A2, A3 |
| 15 | mgNFW_GC | gNFW + chameleon field | A1, A2, \f$ \gamma \f$ = A3 |
| 16 | mIso_GC | \f$ \rho\propto(1+x^2)^{-3/2} \f$ + chameleon field | A1, A2 |
| 17 | mTotal_GC | gNFW, BCG, gas and galaxies + chameleon field | A1, A2, \f$ \gamma \f$ = A3 |
| 18 | gNFW_CDE | gNFW \f$ \times\,[1+3\cdot10^{A_2-3.5}(1+A_1)] \f$ | A1, A2, \f$ \gamma \f$ = A3 |
| 20 | Galileon_VS | NFW \f$ \times\,\left[1+\alpha/\left(1+(r_V/r)^{p}\right)\right] \f$ | \f$ \log_{10}\alpha \f$ = A1, \f$ \log_{10}r_V \f$ = A2, \f$ \log_{10}p \f$ = A3 |

In the chameleon models A1 is the background field \f$ \phi_\infty \f$ in units of \f$ 10^{-5}c^2 \f$ and A2 the coupling
constant \f$ Q \f$. fmass() always adds the mass of the BCG,
\f$ \propto \f$ `xmstar*xlumbcg` (set `xmstar=0` to exclude it), and that of gas and galaxies if `kbary=1`.

## Anisotropy models

The model is given by `kani`. The value \f$ \beta_\infty \f$ is set by `cbe` and \f$ \beta_0 \f$ by `cbe0`, through betaan(). The scale
radius \f$ r_\beta \f$ is `cbe` for ML, OM and WJ. For the other models it is \f$ r_{-2} \f$, given by rminus2(); in gOM, gT and BP it is
`rbeta` if `ifreeBeta=1`.

| kani | Beta(r) | Profile |
|:-----|:--------|:--------|
| 0 | C | \f$ \beta=\beta_\infty \f$ |
| 1 | ML | \f$ \beta=\dfrac{1}{2}\,\dfrac{r}{r+r_\beta} \f$ |
| 2 | OM | \f$ \beta=\dfrac{r^2}{r^2+r_\beta^2} \f$ |
| 3 | WJ | \f$ \beta=\dfrac{r^{3/2}}{r^{3/2}+r_\beta^{3/2}} \f$ |
| 4 | T | \f$ \beta=\beta_\infty\dfrac{r}{r+r_\beta} \f$ |
| 5 | O | \f$ \beta=\beta_\infty\dfrac{r-r_\beta}{r+r_\beta} \f$ |
| 21 | gOM | \f$ \beta=\beta_0+(\beta_\infty-\beta_0)\dfrac{r^2}{r^2+r_\beta^2} \f$ |
| 41 | gT | \f$ \beta=\beta_0+(\beta_\infty-\beta_0)\dfrac{r}{r+r_\beta} \f$ |
| 8 | BP | \f$ \beta=\beta_0+(\beta_\infty-\beta_0)\left[\dfrac{r}{r+r_\beta}+\dfrac{r^2}{r_\beta^2}\,e^{-r^2/r_\beta^2}\right] \f$ |

## Number density models

| knfit | N(R) | Profile |
|:------|:-----|:--------|
| 1 | pNFW | projected NFW, sigmar1() |
| 2 | pHer | projected Hernquist, sigmar2() |
| 3 | beta | \f$ N(R)\propto[1+(R/r_c)^2]^{\alpha} \f$ with \f$ \alpha \f$ = `al`, sigmar3() |

## Gas models

The model is given by `kalpha` (`kbeta` in the parameter file). See gasdens() and gasmass().

| kalpha | Profile |
|:-------|:--------|
| 0 | beta-model with \f$ \beta=2/3 \f$ |
| 1 | beta-model with \f$ \beta=1 \f$ |
| 2 | double beta-model of Xue & Wu (2000) |
