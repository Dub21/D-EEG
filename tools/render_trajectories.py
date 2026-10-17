#!/usr/bin/env python3
"""Trajectoires normatives par mesure, dessinees a partir des parametres publies.

Lit les JSON du modele (mu, sigma, nu, tau sur une grille d'age, par sexe) et
norm_params.csv, trace la mediane et les bandes de centiles 5-95 et 25-75, en
valeurs brutes. Aucun point individuel : seules les courbes du modele sont
tracees, donc rien de sensible ne sort.

Variables d'environnement :
  SRC    dossier des JSON            (defaut static/data/normative)
  NORM   csv marker,mean,std         (defaut SRC/norm_params.csv)
  OUT    dossier des PNG             (defaut static/images/trajectories)
  ONLY   regex de selection          (defaut '_mean$')
"""
import os, re, csv, json, glob
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import norm

SRC  = os.path.expanduser(os.environ.get("SRC", "static/data/normative"))
NORM = os.path.expanduser(os.environ.get("NORM", os.path.join(SRC, "norm_params.csv")))
OUT  = os.path.expanduser(os.environ.get("OUT", "static/images/trajectories"))
ONLY = re.compile(os.environ.get("ONLY", "_mean$"))

GOLD = "#e0a82e"


def shash_q(p, mu, sg, nu, tau):
    return mu + sg * tau * np.sinh((np.arcsinh(norm.ppf(p)) + nu) / tau)


def main():
    nrm = {r["marker"]: (float(r["mean"]), float(r["std"])) for r in csv.DictReader(open(NORM))}
    os.makedirs(OUT, exist_ok=True)
    done = 0
    for f in sorted(glob.glob(os.path.join(SRC, "*.json"))):
        m = os.path.basename(f)[:-5]
        if m.endswith("_qc") or m == "manifest" or not ONLY.search(m) or m not in nrm:
            continue
        j = json.load(open(f))
        if "age" not in j or "m" not in j:
            continue
        mean, std = nrm[m]
        age = np.array(j["age"])
        fig, ax = plt.subplots(figsize=(4.8, 3.6), dpi=200)
        for sex, ls in (("m", "-"), ("f", "--")):
            mu = np.array(j[sex]["mu"]); sg = np.array(j[sex]["sigma"])
            q = {p: shash_q(p, mu, sg, j["nu"], j["tau"]) * std + mean for p in (.05, .25, .5, .75, .95)}
            if sex == "m":
                ax.fill_between(age, q[.05], q[.95], color=GOLD, alpha=.18, lw=0)
                ax.fill_between(age, q[.25], q[.75], color=GOLD, alpha=.28, lw=0)
            ax.plot(age, q[.5], color=GOLD, ls=ls, lw=1.8, label="Male" if sex == "m" else "Female")
        ax.set_xlabel("Age (years)")
        ax.set_ylabel(m)
        ax.legend(frameon=False, loc="upper right")
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        fig.tight_layout()
        fig.savefig(os.path.join(OUT, m + ".png"))
        plt.close(fig)
        done += 1
    print(done, "figures ->", OUT)


if __name__ == "__main__":
    main()
