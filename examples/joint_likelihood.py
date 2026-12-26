"""
Joint analysis of two galaxy populations of the same cluster with the Python
interface of MG-MAMPOSSt. Run it from the main folder:

    python3 examples/joint_likelihood.py

The two mock data-sets are generated here: they have the same mass profile
(r200, rs) but different number density (rc) and anisotropy (beta). To use
real data, replace the arrays with the names of the files.
"""
import os
import sys

import numpy as np
from scipy.integrate import cumulative_trapezoid

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from pymamposst import JointLikelihood, Mamposst, mean_velocity

TRUE = {"r200": 1.96, "rs": 0.40, "rc_red": 0.35, "beta_red": 1.0,
        "rc_blue": 0.90, "beta_blue": 1.5}
Z = 0.2


def mock(n, rc, A, rng, vmean=0.0, err=50.0):
    """n galaxies in equilibrium in a NFW halo: R [kpc], v, error [km/s]"""
    H = 70*np.sqrt(0.3*(1 + Z)**3 + 0.7)
    b = 1 - 1/A**2
    r = np.geomspace(1e-3, 50, 6000)
    m = lambda x: np.log(1 + x) - x/(1 + x)
    GM = 100*H**2*TRUE["r200"]**3*m(r/TRUE["rs"])/m(TRUE["r200"]/TRUE["rs"])
    nu = 1/(r/rc*(1 + r/rc)**2)
    # radial velocity dispersion from the Jeans equation, constant beta
    f = nu*GM*r**(2*b - 1)
    I = cumulative_trapezoid(f[::-1], -np.log(r[::-1]), initial=0)[::-1]
    sr = np.sqrt(I/(nu*r**(2*b)))
    R, v = [], []
    while len(R) < n:
        x = np.interp(rng.random(4*n), m(r/rc)/m(r[-1]/rc), r)
        mu = rng.uniform(-1, 1, len(x))
        s = np.interp(x, r, sr)*np.sqrt(mu**2 + (1 - mu**2)*(1 - b))
        Rp = x*np.sqrt(1 - mu**2)
        ok = (Rp > 0.05) & (Rp < 2.2)
        R += list(Rp[ok])
        v += list(rng.normal(0, s[ok]))
    R, v = np.array(R[:n]), np.array(v[:n]) + rng.normal(0, err, n)
    return np.c_[R*1e3, vmean + v, np.full(n, err)]


def main(nsteps=3000, ncores=2, seed=1):
    rng = np.random.default_rng(seed)
    red = mock(400, TRUE["rc_red"], TRUE["beta_red"], rng)
    blue = mock(300, TRUE["rc_blue"], TRUE["beta_blue"], rng)

    # the two populations have the same rest-frame
    v0 = mean_velocity(red, blue)
    opt = dict(mass="NFW", beta="C", nr="pNFW", z=Z, rmin=0.05, rmax=2.2,
               vmean=v0)
    joint = JointLikelihood(
        {"red": Mamposst(red, **opt), "blue": Mamposst(blue, **opt)},
        shared=["r200", "rs"],
        separate=["rc", "beta"],
        priors={"r200": (0.5, 5, "log"), "rs": (0.02, 5, "log"),
                "rc": (0.02, 5, "log"), "beta": (0.5, 7, "log")})
    print("Free parameters:", joint.names)
    theta = [TRUE[n] for n in joint.names]
    print("-ln(L) at the true values:", joint.nll(theta))

    chain = joint.sample(theta, nsteps, ncores=ncores, seed=seed,
                         progress=False)
    burn = nsteps//5
    x = chain.get_chain(discard=burn, flat=True)
    print(f"\n{'parameter':12s}{'true':>8s}{'median':>10s}   68% interval")
    for i, n in enumerate(joint.names):
        a, b, c = np.percentile(x[:, i], [16, 50, 84])
        print(f"{n:12s}{TRUE[n]:8.3f}{b:10.3f}   [{a:.3f}, {c:.3f}]")
    os.makedirs("Output", exist_ok=True)
    joint.save_chain(chain, "Output/joint_chain", discard=burn, thin=5)
    print("\nChain in the format of getdist: Output/joint_chain.txt, .paramnames")
    return joint, chain


if __name__ == "__main__":
    main()
