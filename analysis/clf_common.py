# shared code for 04_classify.py and 05_transfer.py

import warnings
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.ensemble import RandomForestClassifier
from sklearn.dummy import DummyClassifier
from sklearn.model_selection import RepeatedStratifiedKFold
from sklearn.metrics import f1_score, balanced_accuracy_score
from lib import *

warnings.filterwarnings("ignore")

T = load_table()
nets = load_networks()
NREP, NFOLD = 5, 5


def rf(seed=0, n=300):
    return RandomForestClassifier(
        n_estimators=n, min_samples_leaf=2, class_weight="balanced", n_jobs=-1, random_state=seed
    )


def score(y, p):
    return f1_score(y, p, average="macro"), balanced_accuracy_score(y, p)


def dataset(k, min_n=15):
    # reactions with a single EC class; drop classes with fewer than min_n reactions
    d = T[(T.organism == k) & T.ec.notna()].reset_index(drop=True)
    vc = d.ec.value_counts()
    return d[d.ec.isin(vc[vc >= min_n].index)].reset_index(drop=True)


def neighbour_vote(k, d, tr, te):
    # reference model: most common class among the neighbours in the training fold
    # (majority class of the fold if there are none)
    ids, A = nets[k]
    pos = {r: i for i, r in enumerate(ids)}
    U = (A + A.T) > 0
    lab = dict(zip(d.reaction.iloc[tr], d.ec.iloc[tr]))
    maj = d.ec.iloc[tr].mode()[0]
    out = []
    for r in d.reaction.iloc[te]:
        nb = [lab[ids[j]] for j in np.nonzero(U[pos[r]])[0] if ids[j] in lab]
        out.append(pd.Series(nb).mode()[0] if nb else maj)
    return np.array(out)
