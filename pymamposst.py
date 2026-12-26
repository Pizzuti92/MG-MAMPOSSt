"""
Python interface to the likelihood of MG-MAMPOSSt.

    from pymamposst import Mamposst, JointLikelihood

    red  = Mamposst("red.dat",  mass="gNFW", beta="gT", nr="pNFW", z=0.44)
    blue = Mamposst("blue.dat", mass="gNFW", beta="gT", nr="pNFW", z=0.44)

    red.loglike(r200=1.9, rs=0.5, rc=0.4, beta=1.2, beta2=1.0, gamma=1.0)

    joint = JointLikelihood({"red": red, "blue": blue},
                            shared=["r200", "rs", "gamma"],
                            separate=["rc", "beta", "beta2"],
                            priors={"r200": (0.5, 5, "log"), ...})
    chain = joint.sample(start, nsteps=5000)

The names, the units and the meaning of the parameters are the same as in the
parameter file of MG-MAMPOSSt (input_pars/pars_test.txt). In particular "beta"
is (1-beta)^(-1/2), or a radius in Mpc for the models ML, OM and WJ.

The shared library is built by cmake together with the main code. It is
searched in build/ and sw/lib/, or in the path given by the environment
variable MAMPOSST_LIB.
"""
import ctypes
import os
import threading
import warnings

import numpy as np

__all__ = ["Mamposst", "JointLikelihood", "read_data", "mean_velocity"]

CLIGHT = 2.99792458e5   # km/s
NMAX = 25000            # maximum number of galaxies in MAM.f

MASS = {"NFW": 1, "Her": 2, "PIEMD": 3, "Bur": 4, "SoftIS": 5, "Eis": 6,
        "mNFW_BH": 8, "mNFW_GC": 9, "gNFW": 10, "mBur_GC": 11, "mEin_GC": 12,
        "RG": 13, "BS": 14, "mgNFW_GC": 15, "mIso_GC": 16, "mTotal_GC": 17,
        "gNFW_CDE": 18, "Galileon_VS": 20}
BETA = {"C": 0, "ML": 1, "OM": 2, "gOM": 21, "WJ": 3, "T": 4, "gT": 41,
        "O": 5, "BP": 8}
NR = {"pNFW": 1, "pHer": 2, "beta": 3}

# parameters of each mass model, besides r200 and rs. The third one can be
# called "gamma" or "A3" in the models where it is the slope of the gNFW
MASS_PAR = {"mNFW_BH": ("A1", "A2"), "mNFW_GC": ("A1", "A2"),
            "gNFW": ("gamma",), "mBur_GC": ("A1", "A2"),
            "mEin_GC": ("A1", "A2"), "RG": ("A1", "A2", "A3"),
            "BS": ("A1", "A2", "A3"), "mgNFW_GC": ("A1", "A2", "gamma"),
            "mIso_GC": ("A1", "A2"), "mTotal_GC": ("A1", "A2", "gamma"),
            "gNFW_CDE": ("A1", "A2", "gamma"),
            "Galileon_VS": ("A1", "A2", "A3")}
CHAMELEON = ("mNFW_GC", "mBur_GC", "mEin_GC", "mgNFW_GC", "mIso_GC",
             "mTotal_GC")
NO_BCG = ("mNFW_BH", "mNFW_GC", "mBur_GC", "mEin_GC", "mgNFW_GC", "mIso_GC")

# order of the parameters in the Fortran interface (pysetup in pymam.f)
_PAR = ("r200", "rs", "rc", "beta", "beta2", "rbeta", "A1", "A2", "A3",
        "rjaffe", "xmstar")
_PDEF = (1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 0.0, 0.0, 1.0, 0.05, 0.0)
# baryons: position in rop and unit
_BAR = {"rho0gas": (9, 1e13), "rsgas": (10, 1.0), "rhostar": (11, 1e13),
        "rstar": (12, 1.0), "rho0gas2": (13, 1e13), "rsgas2": (14, 1.0),
        "betagas1": (15, 1.0), "betagas2": (16, 1.0)}

_lock = threading.Lock()
_lib = None


def _library():
    """load the shared library, once for each process"""
    global _lib
    if _lib is not None:
        return _lib
    here = os.path.dirname(os.path.abspath(__file__))
    path = [os.environ["MAMPOSST_LIB"]] if "MAMPOSST_LIB" in os.environ else [
        os.path.join(here, d, "libpymamposst" + ext)
        for d in ("build", "sw/lib", "sw/lib64", ".")
        for ext in (".so", ".dylib")]
    found = [p for p in path if os.path.isfile(p)]
    if not found:
        raise OSError("libpymamposst not found: compile the code with cmake "
                      "(cd build; cmake ..; cmake --build .), or set the "
                      "variable MAMPOSST_LIB. Searched in:\n  "
                      + "\n  ".join(path))
    lib = ctypes.CDLL(found[0])
    ci = ctypes.POINTER(ctypes.c_int)
    cd = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
    cia = np.ctypeslib.ndpointer(dtype=np.int32, flags="C_CONTIGUOUS")
    pd = ctypes.POINTER(ctypes.c_double)
    lib.mam_like.argtypes = [cia, cd, cd, ci, cd, cd, cd, cd, ci, cd, cd, cd,
                             pd, pd]
    lib.mam_mass.argtypes = [cia, cd, cd, ci, cd, cd]
    lib.mam_robust.argtypes = [ci, cd, pd, pd]
    for f in (lib.mam_like, lib.mam_mass, lib.mam_robust):
        f.restype = None
    _lib = lib
    return lib


def read_data(data, weights=False):
    """
    Read a data-set in the format of MG-MAMPOSSt: two lines of header, then
    R [kpc], v [km/s], error on v [km/s] and, optionally, a weight.

    data: name of the file, or an array of shape (n, 3) or (n, 4) with the
          same columns and units.
    weights: use the fourth column as weight.

    Return R [Mpc], v, error, weight.
    """
    if isinstance(data, (str, os.PathLike)):
        t = np.loadtxt(data, skiprows=2, ndmin=2, comments=None)
    else:
        t = np.array(data, dtype=float, ndmin=2)
    if t.shape[1] < (4 if weights else 3):
        raise ValueError("the data-set must have the columns R, v, error"
                         + (", weight" if weights else ""))
    w = t[:, 3] if weights else np.ones(len(t))
    return t[:, 0]/1e3, t[:, 1], t[:, 2], w


def mean_velocity(*datasets):
    """
    Robust (biweight) mean velocity of one or more data-sets together. Use it
    for the option vmean of Mamposst when the data-sets are different
    populations of the same cluster, which have the same rest-frame.
    """
    v = np.concatenate([read_data(d)[1] for d in datasets])
    return _robust(v)[0]


def _robust(v):
    v = np.ascontiguousarray(v, dtype=np.float64)
    if len(v) > NMAX:
        raise ValueError(f"more than {NMAX} galaxies")
    c, s = ctypes.c_double(), ctypes.c_double()
    with _lock:
        _library().mam_robust(ctypes.byref(ctypes.c_int(len(v))), v,
                              ctypes.byref(c), ctypes.byref(s))
    return c.value, s.value


class Mamposst:
    """
    Likelihood of MG-MAMPOSSt for one data-set.

    data      file or array, see read_data()
    mass      mass model, as M(r) in the parameter file
    beta      anisotropy model, as Beta(r)
    nr        number density model, as N(R): "pNFW", "pHer" or "beta"
    z, H0, Om, Ol   redshift and cosmology
    rmin, rmax      radial range of the fit [Mpc]
    vmean     mean velocity [km/s] subtracted from the data. By default it is
              the robust mean of this data-set, as in the main code
    fit_nr    True: likelihood of the distribution in (R, v), to be used if rc
              is a free parameter (nrc=1). False: likelihood of v at given R,
              to be used if rc is known from an external fit (nrc=0)
    free_rbeta  the scale radius of the models gT, gOM, BP is the parameter
              "rbeta" (FreeBeta=1) instead of r_-2 of the mass profile
    weights   use the fourth column of the data as weight
    fast      interpolate the likelihood on a grid (FASTMODE=1)
    bcg       add the mass of the BCG: parameters "rjaffe" and "xmstar"
    bcg_data  velocity dispersion profile of the BCG: file or array with
              R [Mpc], sigma [km/s], error. It implies bcg=True
    beta_bcg, ra_bcg   anisotropy of the BCG: "C" (isotropic) or "OM"
    baryons   add the mass of gas and galaxies. Their parameters are given
              here (rho0gas, rsgas, rhostar, rstar and, for kbeta=2, rho0gas2,
              rsgas2, betagas1, betagas2), but each of them can also be given,
              and so varied, as a parameter of the likelihood
    kbeta     gas profile: 0, 1 (beta-model with beta=2/3, 1), 2 (double)
    fr        f(R) gravity in the chameleon model mNFW_GC: Q=1/sqrt(6)
    al, eim, rcut, xlumbcg   as in the parameter file

    The attribute "params" lists the parameters needed by the likelihood.
    """

    def __init__(self, data, mass="NFW", beta="C", nr="pNFW", z=0.0,
                 H0=70.0, Om=0.3, Ol=0.7, rmin=0.05, rmax=np.inf,
                 vmean=None, fit_nr=True, free_rbeta=False, weights=False,
                 fast=False, bcg=False, bcg_data=None, beta_bcg="C",
                 ra_bcg=20.0, baryons=False, kbeta=0, fr=False, al=-1.0,
                 eim=None, rcut=1.0, xlumbcg=1.0, rho0gas=0.0, rsgas=0.38,
                 rhostar=0.0, rstar=0.368, rho0gas2=0.0, rsgas2=0.05,
                 betagas1=1.0, betagas2=1.0):
        for v, d, n in ((mass, MASS, "mass"), (beta, BETA, "beta"),
                        (nr, NR, "nr")):
            if v not in d:
                raise ValueError(f"unknown {n} model '{v}': use one of "
                                 + ", ".join(d))
        if eim is None:
            eim = 2.0 if mass == "mNFW_GC" else 5.0
        if mass in ("Eis", "mEin_GC") and eim <= 0:
            raise ValueError("the Einasto models require eim > 0")
        if mass == "mNFW_GC" and eim < 2:
            raise ValueError("mNFW_GC requires eim >= 2")
        if nr == "beta" and al >= 0:
            raise ValueError("nr='beta' requires al < 0")
        if fr and mass != "mNFW_GC":
            raise ValueError("fr=True requires mass='mNFW_GC'")
        if beta_bcg not in ("C", "OM"):
            raise ValueError("beta_bcg must be 'C' or 'OM'")
        if kbeta not in (0, 1, 2):
            raise ValueError("kbeta must be 0, 1 or 2")
        if free_rbeta and beta not in ("gT", "gOM", "BP"):
            raise ValueError("free_rbeta requires beta = gT, gOM or BP")

        bcg = bool(bcg) or bcg_data is not None or mass in ("RG", "mTotal_GC")
        baryons = bool(baryons) or mass in ("RG", "mTotal_GC")
        if (bcg or baryons) and mass in NO_BCG:
            raise ValueError(f"BCG and baryons are not available for {mass}")
        if mass == "mTotal_GC" and kbeta == 0:
            raise ValueError("mTotal_GC requires kbeta = 1 or 2")
        self.mass, self.beta, self.nr = mass, beta, nr
        self.bcg, self.baryons, self.kbeta = bcg, baryons, kbeta

        # --- data
        R, v, e, w = read_data(data, weights)
        self.vmean = _robust(v)[0] if vmean is None else float(vmean)
        ok = (R >= rmin) & (R <= rmax) & (R > 0)
        self.n = int(ok.sum())
        if self.n < 2:
            raise ValueError("less than 2 galaxies between rmin and rmax")
        if self.n > NMAX:
            raise ValueError(f"more than {NMAX} galaxies")
        vrest = (v - self.vmean)/(1.0 + self.vmean/CLIGHT)
        self.R, self.v, self.e, self.w = (
            np.ascontiguousarray(x[ok], dtype=np.float64)
            for x in (R, vrest, e, w))
        if not all(np.all(np.isfinite(x)) for x in (self.R, self.v, self.e,
                                                    self.w)):
            raise ValueError("the data-set contains invalid numbers")
        if bcg_data is None:
            t = np.zeros((0, 3))
        elif isinstance(bcg_data, (str, os.PathLike)):
            t = np.loadtxt(bcg_data, ndmin=2)
        else:
            t = np.array(bcg_data, dtype=float, ndmin=2)
        self.bcg_data = t
        self._b = [np.ascontiguousarray(t[:, k], dtype=np.float64)
                   for k in range(3)]

        # --- options of the Fortran code
        self._iop = np.zeros(20, dtype=np.int32)
        self._iop[:11] = [MASS[mass], BETA[beta], NR[nr], int(bool(fit_nr)),
                          int(bool(fast)), int(bcg), int(baryons), kbeta,
                          int(bool(free_rbeta)), int(beta_bcg == "OM"),
                          -1 if fr else 1]
        self._rop = np.zeros(30)
        self._rop[:9] = [H0, Om, Ol, z, al, rcut, eim, xlumbcg*1e11, ra_bcg]
        self._setbar(self._rop, dict(
            rho0gas=rho0gas, rsgas=rsgas, rhostar=rhostar, rstar=rstar,
            rho0gas2=rho0gas2, rsgas2=rsgas2, betagas1=betagas1,
            betagas2=betagas2))
        if not self._valid(None, self._rop):
            raise ValueError("wrong parameters of gas or galaxies")

        # --- parameters
        self.params = ["r200", "rs", "rc", "beta"]
        if beta in ("gT", "gOM", "BP"):
            self.params.append("beta2")
        if free_rbeta:
            self.params.append("rbeta")
        self._gname = ("gamma" if "gamma" in MASS_PAR.get(mass, ())
                       else "A3")
        self.params += [p for p in MASS_PAR.get(mass, ())
                        if not (fr and p == "A2")]
        if bcg:
            self.params += ["rjaffe", "xmstar"]
        self.optional = list(_BAR) if baryons else []
        self._fr = fr

    @staticmethod
    def _setbar(rop, bar):
        for k, x in bar.items():
            i, unit = _BAR[k]
            rop[i] = x*unit

    def _valid(self, par, rop):
        """physical values of the parameters"""
        if par is not None:
            if not np.all(np.isfinite(par)):
                return False
            r200, rs, rc, b, b2, rb, A1, A2, A3, rj, xm = par
            if min(r200, rs, rc, b, b2, rb, rj) <= 0 or xm < 0:
                return False
            if self._gname == "gamma" and not 0 <= A3 < 2:
                return False
            if self.mass in CHAMELEON and (A1 <= 0 or A2 < 0):
                return False
            if self.mass == "RG" and (A1 <= 0 or A3 < 0):
                return False
            if self.mass == "BS" and A1 <= 0:
                return False
        if self.baryons:
            b = rop[9:17]
            if not np.all(np.isfinite(b)) or min(b[0], b[2], b[4]) < 0 or \
               min(b[1], b[3]) <= 0:
                return False
            if self.kbeta == 2:
                lim = 2.0/3.0 if self.mass == "mTotal_GC" else 0.0
                if b[5] <= 0 or min(b[6], b[7]) <= lim or b[0]+b[4] <= 0:
                    return False
        return True

    def _arrays(self, p, need):
        p = dict(p)
        if self._gname == "gamma" and "A3" in p:    # synonyms
            p["gamma"] = p.pop("A3")
        miss = [k for k in need if k not in p]
        extra = [k for k in p if k not in self.params
                 and k not in self.optional]
        if miss or extra:
            raise TypeError(("missing parameters: " + ", ".join(miss)
                             if miss else "")
                            + ("; " if miss and extra else "")
                            + ("unknown parameters: " + ", ".join(extra)
                               if extra else "")
                            + ". Needed: " + ", ".join(need))
        if self._fr:
            p["A2"] = 1.0/np.sqrt(6.0)
        if self._gname == "gamma" and "gamma" in p:
            p["A3"] = p["gamma"]
        par = np.array([float(p.get(k, d)) for k, d in zip(_PAR, _PDEF)])
        rop = self._rop
        bar = {k: p[k] for k in _BAR if k in p}
        if bar:
            rop = rop.copy()
            self._setbar(rop, bar)
        return par, rop

    def loglike(self, **p):
        """
        ln(L) of the data-set for the given parameters: -inf if they are not
        physical or the likelihood is zero. It includes the kinematics of the
        BCG if bcg_data is given.
        """
        k, b = self.loglike_terms(**p)
        return k + b

    def loglike_terms(self, **p):
        """ln(L) of the galaxies and of the BCG, separately"""
        par, rop = self._arrays(p, self.params)
        if not self._valid(par, rop):
            return -np.inf, 0.0
        fk, fb = ctypes.c_double(), ctypes.c_double()
        with _lock:
            _library().mam_like(
                self._iop, rop, par, ctypes.byref(ctypes.c_int(self.n)),
                self.R, self.v, self.e, self.w,
                ctypes.byref(ctypes.c_int(len(self._b[0]))), *self._b,
                ctypes.byref(fk), ctypes.byref(fb))
        fk, fb = fk.value, fb.value
        if not (np.isfinite(fk) and np.isfinite(fb)) or max(fk, fb) > 1e29:
            return -np.inf, 0.0
        return -fk, -fb

    def nll(self, **p):
        """-ln(L), the quantity in the output file of MG-MAMPOSSt"""
        return -self.loglike(**p)

    def total_mass(self, r, **p):
        """
        Mass profile M(r) [solar masses] at the radii r [Mpc]: the effective
        mass in modified gravity, with BCG and baryons if they are included.
        rc, beta, beta2, rbeta are not needed.
        """
        tracer = ("rc", "beta", "beta2", "rbeta")
        par, rop = self._arrays(p, [k for k in self.params
                                    if k not in tracer])
        if not self._valid(par, rop):
            raise ValueError("parameters outside the physical range")
        r = np.asarray(r, dtype=float)
        x = np.ascontiguousarray(np.atleast_1d(r), dtype=np.float64)
        if np.any(x <= 0):
            raise ValueError("the radii must be positive")
        m = np.zeros_like(x)
        with _lock:
            _library().mam_mass(self._iop, rop, par,
                                ctypes.byref(ctypes.c_int(len(x))), x, m)
        return m.reshape(r.shape)

    def __repr__(self):
        return (f"Mamposst(mass={self.mass}, beta={self.beta}, nr={self.nr}, "
                f"{self.n} galaxies, params={self.params})")


class JointLikelihood:
    """
    Joint likelihood of independent data-sets: ln(L) = sum of ln(L_i).

    likes     dictionary {name: Mamposst(...)}
    shared    parameters with the same value in all the data-sets, such as
              those of the mass profile of the cluster
    separate  parameters with a different value in each data-set, such as "rc"
              and "beta": they are called rc_name, beta_name
    fixed     dictionary of the parameters which are not varied, as "rjaffe"
              (all the data-sets) or "beta2_name" (one data-set)
    priors    dictionary {parameter: prior}, where the prior is
                (low, high)            flat between low and high
                (low, high, "log")     flat in the logarithm
                (mean, sigma, "gauss") Gaussian
              The keys of separate parameters can be "rc" (all the data-sets)
              or "rc_name" (it has the precedence)

    The attribute "names" gives the order of the free parameters in the vector
    theta. A parameter which is in some of the data-sets only (e.g. beta2)
    is ignored in the others.
    """

    def __init__(self, likes, shared, separate=(), fixed=None, priors=None):
        self.likes = dict(likes)
        shared, separate = list(shared), list(separate)
        fixed, priors = dict(fixed or {}), dict(priors or {})
        used = set()
        self.names = []
        self._map = {k: {} for k in self.likes}    # parameter -> index
        self._fix = {k: {} for k in self.likes}    # parameter -> value

        both = set(shared) & set(separate)
        if both:
            raise ValueError("both shared and separate: " + ", ".join(both))
        for p in shared:
            use = [k for k, l in self.likes.items() if self._accept(l, p)]
            if not use:
                raise ValueError(f"no data-set has the parameter '{p}'")
            for k in use:
                self._map[k][p] = len(self.names)
            self.names.append(p)
        for k, l in self.likes.items():
            for p in separate:
                if self._accept(l, p) and f"{p}_{k}" not in fixed:
                    self._map[k][p] = len(self.names)
                    self.names.append(f"{p}_{k}")
        for p in separate:
            if not any(self._accept(l, p) for l in self.likes.values()):
                raise ValueError(f"no data-set has the parameter '{p}'")
        for k, l in self.likes.items():
            for p in l.params + l.optional:
                for key in (f"{p}_{k}", p):
                    if key in fixed and p not in self._map[k]:
                        self._fix[k][p] = fixed[key]
                        used.add(key)
                        break
            miss = [p for p in l.params
                    if p not in self._map[k] and p not in self._fix[k]]
            if miss:
                raise ValueError(f"data-set '{k}': the parameters "
                                 + ", ".join(miss) + " must be in shared, "
                                 "separate or fixed")
        if set(fixed) - used:
            raise ValueError("fixed parameters not used: "
                             + ", ".join(set(fixed) - used))

        # --- priors
        self.priors = []
        used = set()
        for n in self.names:
            base = n
            for k in self.likes:
                if n.endswith("_" + k) and n[:-len(k)-1] in separate:
                    base = n[:-len(k)-1]
            key = n if n in priors else base if base in priors else None
            if key is None:
                self.priors.append(None)
                continue
            used.update((n, base))
            t = tuple(priors[key])
            kind = t[2] if len(t) == 3 else "flat"
            if len(t) not in (2, 3) or kind not in ("flat", "log", "gauss"):
                raise ValueError(f"prior of '{key}': use (low, high), "
                                 "(low, high, 'log') or (mean, sigma, "
                                 "'gauss')")
            a, b = float(t[0]), float(t[1])
            if (kind == "gauss" and b <= 0) or (kind != "gauss" and a >= b) \
               or (kind == "log" and a <= 0):
                raise ValueError(f"prior of '{key}': wrong values")
            self.priors.append((a, b, kind))
        if set(priors) - used:
            raise ValueError("priors of parameters which are not free: "
                             + ", ".join(set(priors) - used))

        # --- consistency of the data-sets
        L = list(self.likes.values())
        same = lambda f: all(np.array_equal(f(x), f(L[0])) for x in L)
        if not same(lambda x: x._iop[0]) or not same(lambda x: x._rop[:4]):
            warnings.warn("the data-sets have different mass models, redshift"
                          " or cosmology: the shared parameters may not have"
                          " the same meaning")
        nb = [k for k, l in self.likes.items() if len(l.bcg_data)]
        for i, k in enumerate(nb):
            for q in nb[:i]:
                if np.array_equal(self.likes[k].bcg_data,
                                  self.likes[q].bcg_data):
                    warnings.warn(f"the same BCG data are in '{q}' and '{k}':"
                                  " they are counted twice")

    @staticmethod
    def _accept(like, p):
        return p in like.params or p in like.optional

    def split(self, theta):
        """parameters of each data-set: {name: {parameter: value}}"""
        return {k: {**self._fix[k],
                    **{p: float(theta[i]) for p, i in self._map[k].items()}}
                for k in self.likes}

    def loglike(self, theta):
        """sum of the ln(L) of the data-sets"""
        self._check(theta)
        tot = 0.0
        for k, p in self.split(theta).items():
            tot += self.likes[k].loglike(**p)
            if tot == -np.inf:
                break
        return tot

    def nll(self, theta):
        """-(lnL_1 + lnL_2 + ...)"""
        return -self.loglike(theta)

    def logprior(self, theta):
        """ln(prior), not normalized. Parameters without prior: flat"""
        self._check(theta)
        s = 0.0
        for x, p in zip(theta, self.priors):
            if p is None:
                continue
            a, b, kind = p
            if kind == "gauss":
                s -= 0.5*((x - a)/b)**2
            elif not a <= x <= b:
                return -np.inf
            elif kind == "log":
                s -= np.log(x)
        return s

    def logprob(self, theta):
        """ln(posterior) = ln(prior) + ln(L), not normalized"""
        s = self.logprior(theta)
        return s if s == -np.inf else s + self.loglike(theta)

    def _check(self, theta):
        if len(theta) != len(self.names):
            raise ValueError(f"theta must have {len(self.names)} values: "
                             + ", ".join(self.names))

    def sample(self, start, nsteps, nwalkers=None, ncores=1, spread=0.03,
               seed=None, progress=True):
        """
        MCMC with emcee (pip install emcee).

        start     vector or dictionary with the starting values
        nsteps    steps of each walker
        nwalkers  default: 4 times the number of free parameters
        ncores    number of processes
        spread    relative dispersion of the walkers around the start

        Return the emcee sampler: sampler.get_chain(discard=..., flat=True).
        """
        import emcee
        nd = len(self.names)
        nw = nwalkers or max(4*nd, 2*nd + 2)
        if isinstance(start, dict):
            if set(start) != set(self.names):
                raise ValueError("start must contain: "
                                 + ", ".join(self.names))
            start = [start[n] for n in self.names]
        start = np.array(start, dtype=float)
        if not np.isfinite(self.logprob(start)):
            raise ValueError("the starting point has zero probability")
        rng = np.random.default_rng(seed)
        p0 = []
        scale = spread*np.where(start != 0, np.abs(start), 1.0)
        for _ in range(1000*nw):
            x = start + scale*rng.normal(size=nd)
            if np.isfinite(self.logprior(x)) and \
               np.isfinite(self.loglike(x)):
                p0.append(x)
                if len(p0) == nw:
                    break
        else:
            raise ValueError("cannot place the walkers: reduce spread")
        p0 = np.array(p0)
        state = np.random.RandomState(
            int(rng.integers(2**31))).get_state()

        if ncores > 1:
            import multiprocessing as mp
            with mp.Pool(ncores, _init_worker, (self,)) as pool:
                s = emcee.EnsembleSampler(nw, nd, _worker, pool=pool)
                s.random_state = state
                s.run_mcmc(p0, nsteps, progress=progress)
            s.pool = None
        else:
            s = emcee.EnsembleSampler(nw, nd, self.logprob)
            s.random_state = state
            s.run_mcmc(p0, nsteps, progress=progress)
        return s

    def save_chain(self, sampler, root, discard=0, thin=1, labels=None):
        """
        Save the chain in the format of getdist: root.txt, with the columns
        weight, -ln(posterior), parameters, and root.paramnames.
        """
        x = sampler.get_chain(discard=discard, thin=thin, flat=True)
        lp = sampler.get_log_prob(discard=discard, thin=thin, flat=True)
        np.savetxt(root + ".txt", np.c_[np.ones(len(x)), -lp, x],
                   fmt="%.8g")
        with open(root + ".paramnames", "w") as f:
            for n in self.names:
                lab = n.replace("_", r"_{\rm ", 1) + ("}" if "_" in n else "")
                f.write(n + " " + (labels or {}).get(n, lab) + "\n")


_joint = None


def _init_worker(joint):
    global _joint
    _joint = joint


def _worker(theta):
    return _joint.logprob(theta)
