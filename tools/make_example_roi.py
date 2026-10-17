#!/usr/bin/env python3
"""Fichier d'exemple avec des regions, pour essayer l'onglet des cartes cerebrales.

Sujets synthetiques tires des modeles publies (aucune donnee reelle) : pour
chaque region, z ~ N(0,1) pour les temoins, plus un decalage spatial connu pour
le groupe "ASD", puis conversion en valeur brute avec les parametres du modele.

  python3 tools/make_example_roi.py        ->  static/examples/example_roi.csv
"""
import os, json, csv
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
REG  = os.path.join(ROOT, "static/data/normative/regional")
OUT  = os.path.join(ROOT, "static/examples/example_roi.csv")
FAMS = ["periodic_delta", "periodic_theta", "periodic_alpha", "periodic_beta",
        "periodic_gamma", "exponent", "offset"]
N_PER_GROUP = 40
RHO = 0.3                      # part commune a toutes les regions d'un meme sujet

LOBES = {
    "frontal": "caudalmiddlefrontal frontalpole lateralorbitofrontal medialorbitofrontal "
               "parsopercularis parsorbitalis parstriangularis precentral rostralmiddlefrontal "
               "superiorfrontal paracentral",
    "parietal": "inferiorparietal postcentral precuneus superiorparietal supramarginal",
    "temporal": "bankssts entorhinal fusiform inferiortemporal middletemporal parahippocampal "
                "superiortemporal temporalpole transversetemporal insula",
    "occipital": "cuneus lateraloccipital lingual pericalcarine",
    "cingulate": "caudalanteriorcingulate isthmuscingulate posteriorcingulate rostralanteriorcingulate",
}
LOBE = {r: l for l, rs in LOBES.items() for r in rs.split()}

# decalage moyen (en z) du groupe ASD, par famille et par lobe ; "*" = les autres
SHIFT = {
    "periodic_delta": {"frontal": .5, "*": .1},
    "periodic_theta": {"frontal": .45, "cingulate": .45, "*": 0.},
    "periodic_alpha": {"occipital": -.7, "parietal": -.7, "*": -.2},
    "periodic_beta":  {"frontal": .6, "*": .1},
    "periodic_gamma": {"frontal": .5, "temporal": .5, "*": .15},
    "exponent":       {"frontal": .45, "*": .3},
    "offset":         {"*": 0.},
}


def marker_of(fam, key):
    typ, _, band = fam.partition("_")
    return f"{key}_{band}_{typ}" if band else f"{key}_{fam}"


def shash_inv(z, mu, sg, nu, tau):
    return mu + sg * tau * np.sinh((np.arcsinh(z) + nu) / tau)


def main():
    rng = np.random.default_rng(7)
    n = 2 * N_PER_GROUP
    age = np.round(np.concatenate([rng.uniform(5, 18, N_PER_GROUP), rng.uniform(5, 18, N_PER_GROUP)]), 1)
    female = rng.random(n) < 0.4
    asd = np.arange(n) >= N_PER_GROUP
    u = rng.standard_normal(n)             # facteur commun du sujet
    u[~asd] -= u[~asd].mean(); u[asd] -= u[asd].mean()   # pas de decalage de groupe parasite
    cols = {}
    for fam in FAMS:
        B = json.load(open(os.path.join(REG, fam + ".json")))["markers"]
        for key, rec in sorted(B.items()):
            if key.endswith("_qc") or "mean" not in rec:
                continue
            lobe = LOBE.get(key.rsplit("_", 1)[0], "*")
            sh = SHIFT[fam].get(lobe, SHIFT[fam]["*"])
            z = np.sqrt(1 - RHO) * rng.standard_normal(n) + np.sqrt(RHO) * u + sh * asd
            g = np.exp(np.linspace(np.log(rec["a0"]), np.log(rec["a1"]), len(rec["m"][0])))
            mu = np.where(female, np.interp(age, g, rec["f"][0]), np.interp(age, g, rec["m"][0]))
            sg = np.where(female, np.interp(age, g, rec["f"][1]), np.interp(age, g, rec["m"][1]))
            y = shash_inv(z, mu, sg, rec["nu"], rec["tau"]) * rec["std"] + rec["mean"]
            cols[marker_of(fam, key)] = np.round(y, 5)
    names = list(cols)
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["age", "sex"] + names + ["ASD", "control"])
        for i in range(n):
            w.writerow([age[i], "F" if female[i] else "M"] + [cols[k][i] for k in names]
                       + ["true" if asd[i] else "false", "false" if asd[i] else "true"])
    print(n, "sujets,", len(names), "colonnes ->", OUT, round(os.path.getsize(OUT) / 1024), "Ko")


if __name__ == "__main__":
    main()
