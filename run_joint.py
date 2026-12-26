"""
MCMC on the joint likelihood of two (or more) galaxy data-sets of the same
cluster: -ln(L) = -(lnL_1 + lnL_2). Change the section SETTINGS, then

    python3 run_joint.py

Output: chain in the format of getdist (ROOT.txt, ROOT.paramnames), table of
the results on the screen, triangle plot (ROOT.png).
"""
import os

import numpy as np

from pymamposst import JointLikelihood, Mamposst, mean_velocity

# ------------------------------ SETTINGS ------------------------------------
# name: file with R [kpc], v [km/s], error [km/s], after two lines of header
DATA = {"d1": "data/data1.dat", "d2": "data/data2.dat"}

# options of all the data-sets: see help(Mamposst)
OPTIONS = dict(mass="gNFW", nr="pNFW", z=0.023, rmin=0.05, rmax=2.3)
# options of each data-set, such as the anisotropy model
OPTIONS_OF = {"d1": dict(beta="C"), "d2": dict(beta="C")}

SHARED = ["r200", "rs", "gamma"]         # same value for all the data-sets
SEPARATE = ["rc", "beta"]                # rc_d1, beta_d1, rc_d2, beta_d2
FIXED = {}                               # for example {"gamma": 1.0}

# (low, high), (low, high, "log") or (mean, sigma, "gauss")
PRIORS = {"r200": (0.5, 5, "log"), "rs": (0.05, 5, "log"),
          "gamma": (0.05, 1.95), "rc": (0.05, 5, "log"),
          "beta": (0.5, 7, "log")}
START = {"r200": 1.9, "rs": 0.5, "gamma": 1.0, "rc": 0.5, "beta": 1.2}

NSTEPS = 10000                           # steps of each walker
BURN = 1000                              # steps removed at the beginning
NCORES = 4
ROOT = "Output/joint"
# ----------------------------------------------------------------------------


def build():
    """the joint likelihood and the starting point"""
    v0 = mean_velocity(*DATA.values())   # the same rest-frame for all
    likes = {k: Mamposst(f, **{**OPTIONS, "vmean": v0, **OPTIONS_OF.get(k, {})})
             for k, f in DATA.items()}
    joint = JointLikelihood(likes, SHARED, SEPARATE, FIXED, PRIORS)
    start = []
    for n in joint.names:                # "rc_d1", or "rc" for all
        start.append(START[n] if n in START else START[n.rsplit("_", 1)[0]])
    return joint, start


def main():
    joint, start = build()
    for k, like in joint.likes.items():
        print(k, like)
    print("Free parameters:", joint.names)
    print("-ln(L) at the starting point:", joint.nll(start))

    os.makedirs(os.path.dirname(ROOT) or ".", exist_ok=True)
    sampler = joint.sample(start, NSTEPS, ncores=NCORES)
    joint.save_chain(sampler, ROOT, discard=BURN, thin=5)

    # the chain should be at least ~50 times longer than tau
    tau = sampler.get_autocorr_time(discard=BURN, tol=0)
    print(f"\nsteps/tau = {(NSTEPS - BURN)/np.max(tau):.0f} (should be > 50),"
          f" acceptance = {np.mean(sampler.acceptance_fraction):.2f}")
    x = sampler.get_chain(discard=BURN, flat=True)
    lp = sampler.get_log_prob(discard=BURN, flat=True)
    best = x[np.argmax(lp)]
    print(f"\n{'parameter':12s}{'max post.':>10s}{'median':>10s}   68% interval")
    for i, n in enumerate(joint.names):
        a, b, c = np.percentile(x[:, i], [16, 50, 84])
        print(f"{n:12s}{best[i]:10.3f}{b:10.3f}   [{a:.3f}, {c:.3f}]")

    import matplotlib
    matplotlib.use("Agg")
    from getdist import loadMCSamples, plots
    g = plots.get_subplot_plotter()
    # the burn-in has already been removed
    g.triangle_plot(loadMCSamples(os.path.abspath(ROOT),
                                  settings={"ignore_rows": 0}), filled=True)
    g.export(ROOT + ".png")
    print("\nWritten:", ROOT + ".txt,", ROOT + ".paramnames,", ROOT + ".png")


# needed: with NCORES > 1 the processes import this file
if __name__ == "__main__":
    main()
