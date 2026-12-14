# Train the four-measure classifier on one organism and test on another.
# Features are percentile ranks so networks of different size are comparable.
# Scored on all test reactions and on the ones not in the training organism.
# Writes results/classification_transfer.csv

from clf_common import *

cols = ["pct_" + c for c in MAIN]
rows = []
for a in KEYS:
    da = dataset(a)
    for b in KEYS:
        if a == b:
            continue
        db = dataset(b)
        cls = sorted(set(da.ec) & set(db.ec))
        A_, B_ = da[da.ec.isin(cls)], db[db.ec.isin(cls)]
        yb = B_.ec.to_numpy()
        novel = ~B_.reaction.isin(set(A_.reaction)).to_numpy()
        v, vn, vs, ch, chn = [], [], [], [], []
        for s in range(5):  # average over 5 seeds
            p = rf(s).fit(A_[cols], A_.ec).predict(B_[cols])
            q = (
                DummyClassifier(strategy="stratified", random_state=s)
                .fit(A_[cols], A_.ec)
                .predict(B_[cols])
            )
            v.append(score(yb, p)[0])
            vn.append(score(yb[novel], p[novel])[0])
            vs.append(score(yb[~novel], p[~novel])[0])
            ch.append(score(yb, q)[0])
            chn.append(score(yb[novel], q[novel])[0])
        rows.append(
            dict(
                train=a,
                test=b,
                n_test=len(B_),
                n_classes=len(cls),
                n_novel=int(novel.sum()),
                macro_f1=np.mean(v),
                macro_f1_novel=np.mean(vn),
                macro_f1_shared=np.mean(vs),
                chance=np.mean(ch),
                chance_novel=np.mean(chn),
            )
        )
X = pd.DataFrame(rows)
X.to_csv(RES / "classification_transfer.csv", index=False)
for c, t in [("macro_f1", "all reactions"), ("macro_f1_novel", "novel reactions only")]:
    print(f"macro-F1, {t} (rows = train, cols = test)")
    print(
        X.pivot(index="train", columns="test", values=c).reindex(index=KEYS, columns=KEYS).round(3)
    )
print(
    X[["macro_f1", "macro_f1_shared", "macro_f1_novel", "chance", "chance_novel"]]
    .mean()
    .round(3)
    .to_string()
)
