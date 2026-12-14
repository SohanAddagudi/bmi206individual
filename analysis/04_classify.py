# Panel C: predict the EC class (first digit) of a reaction from its centralities,
# within each organism. Random forest, 5x5 repeated stratified CV, compared to
# baselines, single measures and a neighbour vote.
# Writes results/classification_within.csv, _folds.csv, _comparisons.csv

from clf_common import *

FEATS = {**{m: [m] for m in MAIN}, "all 4": MAIN, "all 8": ALL_MEASURES}
rows, fold_rows = [], []
for k in KEYS:
    d = dataset(k)
    y = d.ec.to_numpy()
    cv = RepeatedStratifiedKFold(n_splits=NFOLD, n_repeats=NREP, random_state=SEED)
    sc = {n: [] for n in list(FEATS) + ["majority", "stratified random", "neighbour vote"]}
    for f, (tr, te) in enumerate(cv.split(d, y)):
        for n, cols in FEATS.items():
            X = d[cols].to_numpy(float)
            sc[n].append(score(y[te], rf(f).fit(X[tr], y[tr]).predict(X[te])))
        for n, strat in [("majority", "most_frequent"), ("stratified random", "stratified")]:
            p = (
                DummyClassifier(strategy=strat, random_state=f)
                .fit(d[MAIN].iloc[tr], y[tr])
                .predict(d[MAIN].iloc[te])
            )
            sc[n].append(score(y[te], p))
        sc["neighbour vote"].append(score(y[te], neighbour_vote(k, d, tr, te)))
    for n, v in sc.items():
        v = np.array(v)
        rep = v.reshape(NREP, NFOLD, 2).mean(1)  # mean per repeat
        rows.append(
            dict(
                organism=k,
                model=n,
                n=len(d),
                n_classes=len(set(y)),
                macro_f1=v[:, 0].mean(),
                macro_f1_sd=rep[:, 0].std(ddof=1),
                bal_acc=v[:, 1].mean(),
                bal_acc_sd=rep[:, 1].std(ddof=1),
            )
        )
        fold_rows += [
            dict(organism=k, model=n, fold=i, macro_f1=a, bal_acc=b) for i, (a, b) in enumerate(v)
        ]
    print(k, "done", flush=True)
R = pd.DataFrame(rows)
R.to_csv(RES / "classification_within.csv", index=False)
F = pd.DataFrame(fold_rows)
F.to_csv(RES / "classification_folds.csv", index=False)
print(R.round(3).to_string())

# compare models on the 25 folds with the corrected resampled t-test
# (Nadeau & Bengio 2003), since CV folds are not independent
cmp_rows = []
for k in KEYS:
    f = F[F.organism == k].pivot(index="fold", columns="model", values="macro_f1")
    best = f[MAIN].mean().idxmax()
    for a, b in [
        ("all 4", best),
        ("all 4", "stratified random"),
        ("all 8", "all 4"),
        ("all 8", "neighbour vote"),
    ]:
        dlt = (f[a] - f[b]).to_numpy()
        n = len(dlt)
        t = dlt.mean() / np.sqrt((1 / n + 1 / (NFOLD - 1)) * dlt.var(ddof=1))
        cmp_rows.append(
            dict(
                organism=k,
                a=a,
                b=b,
                delta_macro_f1=dlt.mean(),
                t=t,
                p=2 * stats.t.sf(abs(t), n - 1),
            )
        )
Cm = pd.DataFrame(cmp_rows)
Cm.to_csv(RES / "classification_comparisons.csv", index=False)
print(Cm.round(4).to_string())
