"""Match FAERS drug pairs to the DrugBank interaction list.

DrugBank is licensed. Keep DRUGBANK_DDI_REFERENCE.csv on the local machine and never save its
descriptions or a full list of matched pairs.

A pair can only be judged when both drugs are found in DrugBank. A drug that is filed under another
name (aspirin is ACETYLSALICYLIC ACID) used to count as "not a known interaction".
"""
import re

import numpy as np
import pandas as pd

SALT = re.compile(r"\s+(HYDROCHLORIDE|DIHYDROCHLORIDE|HYDROBROMIDE|SODIUM|DISODIUM|POTASSIUM|CALCIUM|PHOSPHATE|SULFATE|"
                  r"BESYLATE|MALEATE|FUMARATE|MESYLATE|ACETATE|CITRATE|TARTRATE|SUCCINATE)$")

# Name used in the FAERS ingredient field: name used in DrugBank
SAME_DRUG = {
    'ASPIRIN': 'ACETYLSALICYLIC ACID', 'ALBUTEROL': 'SALBUTAMOL', 'LEVALBUTEROL': 'LEVOSALBUTAMOL', 'ALCOHOL': 'ETHANOL',
    'VITAMIN D NOS': 'VITAMIN D', 'PENICILLIN V': 'PHENOXYMETHYLPENICILLIN', 'PENICILLIN G': 'BENZYLPENICILLIN', 'MEPERIDINE': 'PETHIDINE',
    'DIVALPROEX': 'VALPROIC ACID', 'VALPROATE': 'VALPROIC ACID', 'MYCOPHENOLATE': 'MYCOPHENOLIC ACID', 'INSULIN NOS': 'INSULIN HUMAN',
    'ACYCLOVIR': 'ACICLOVIR', 'VALACYCLOVIR': 'VALACICLOVIR', 'DEXTROSE': 'DEXTROSE, UNSPECIFIED FORM', 'ERYTHROPOIETIN': 'ERYTHROPOIETIN',
    'TORSEMIDE': 'TORASEMIDE', 'URSODIOL': 'URSODEOXYCHOLIC ACID', 'MESALAMINE': 'MESALAZINE', 'THIOGUANINE': 'TIOGUANINE',
    'CARBOCYSTEINE': 'CARBOCISTEINE', 'METHAMPHETAMINE': 'METAMFETAMINE', 'VILANTEROL TRIFENATATE': 'VILANTEROL',
    'ONABOTULINUMTOXINA': 'BOTULINUM TOXIN TYPE A', 'BECLOMETHASONE': 'BECLOMETHASONE DIPROPIONATE',
    'GLYCOPYRROLATE': 'GLYCOPYRRONIUM', 'PHYTONADIONE': 'PHYLLOQUINONE', 'ALPHA1-PROTEINASE INHIBITOR HUMAN': 'ALPHA-1-PROTEINASE INHIBITOR',
    'BUTYLSCOPOLAMINE': 'BUTYLSCOPOLAMINE', 'LEUCOVORIN': 'LEUCOVORIN', 'RISEDRONIC ACID': 'RISEDRONIC ACID',
}


def _strip(name):
    previous = None
    while previous != name:
        previous, name = name, SALT.sub('', name).strip()
    return name


def _parts(name, known):
    """Ingredients of a FAERS name, each as the DrugBank name or None when DrugBank does not have it."""
    out = []
    for part in name.split(' / '):
        part = part.strip()
        options = (part, SAME_DRUG.get(part), _strip(part), SAME_DRUG.get(_strip(part)))
        out.append(next((o for o in options if o in known), None))
    return out


def label_pairs(pairs, reference="../data/raw/DRUGBANK_DDI_REFERENCE.csv"):
    """Return BOTH_FOUND and IN_DRUGBANK for each 'A + B' pair, plus the names that were not found.

    A combination product is found when every ingredient is found. A pair is in DrugBank when any
    ingredient of one drug has a listed interaction with any ingredient of the other. Pairs that share
    an ingredient are not judged.
    """
    ref = pd.read_csv(reference, usecols=['DRUG_A', 'DRUG_B']).dropna()
    a, b = ref['DRUG_A'].str.upper().str.strip(), ref['DRUG_B'].str.upper().str.strip()
    codes, names = pd.factorize(pd.concat([a, b], ignore_index=True))
    known = {}
    for i, n in enumerate(names):
        known.setdefault(n, set()).add(i)
        known.setdefault(_strip(n), set()).add(i)
    size, x, y = len(names), codes[:len(ref)].astype(np.int64), codes[len(ref):].astype(np.int64)
    listed = set((np.minimum(x, y) * size + np.maximum(x, y)).tolist())

    sides = pd.Series(np.asarray(pairs)).str.split(' + ', regex=False, n=1, expand=True)
    parts = {d: _parts(d, known) for d in pd.concat([sides[0], sides[1]]).unique()}
    both, inside = [], []
    for d1, d2 in zip(sides[0], sides[1]):
        p, q = parts[d1], parts[d2]
        ok = None not in p and None not in q and not set(p) & set(q)
        both.append(ok)
        inside.append(ok and any(min(i, j) * size + max(i, j) in listed for s in p for t in q for i in known[s] for j in known[t]))
    missing = pd.concat([sides[0], sides[1]]).value_counts()
    missing = missing[[None in parts[d] for d in missing.index]]
    return pd.DataFrame({'BOTH_FOUND': both, 'IN_DRUGBANK': inside}), missing
