"""PROGENy with the top 100 (Schubert 2018) instead of the top 500 genes per pathway: same model, same profiles.  python progeny_top.py <root>"""
import sys, os, numpy as np, pandas as pd
from scipy import stats
R = sys.argv[1]; f = os.path.join(R, "explore6", "resources", "progeny_human_top500.csv"); P5 = pd.read_csv(f); print(P5.groupby("source").size().to_dict())
def ulm(stat, net):
    stat = stat[np.isfinite(stat)]; net = net[net.target.isin(stat.index)]; y = stat.to_numpy(); n = len(y); idx = {g: i for i, g in enumerate(stat.index)}; out = {}; yc = y - y.mean(); syy = (yc**2).sum()
    for s, g in net.groupby("source"):
        x = np.zeros(n); x[[idx[t] for t in g.target]] = g.weight; xc = x - x.mean(); sxx = (xc**2).sum(); b = (xc*yc).sum()/sxx; se = np.sqrt((syy - b*b*sxx)/(n-2)/sxx); out[s] = b/se
    t = pd.Series(out); return pd.DataFrame(dict(t=t, fdr=stats.false_discovery_control(2*stats.t.sf(abs(t), n-2))))
res = []
for top in (500, 100):
    N = P5.sort_values("p_value").groupby("source").head(top)
    for k, s in dict(mouse="Mus_musculus", rat="Rattus_norvegicus", human="Homo_sapiens", macaque="Macaca_fascicularis").items():
        d = pd.read_csv(os.path.join(R, "meta_out", "pooled", s + "__brain__all.tsv.gz"), sep="\t", index_col=0); res.append(ulm(d.log2fc/d.se, N).assign(top=top, profile=k))
T = pd.concat(res).rename_axis("pathway").reset_index(); T["cell"] = T.t.round(1).astype(str) + np.where(T.fdr < .05, "*", ""); print(T.pivot(index="pathway", columns=["top", "profile"], values="cell").to_string())
W = T.pivot(index=["profile", "pathway"], columns="top", values=["t", "fdr"]); same = np.sign(W.t[500]) == np.sign(W.t[100]); both = (W.fdr[500] < .05) & (W.fdr[100] < .05)
print("same sign", int(same.sum()), "of", len(W), "| sig at 500:", int((W.fdr[500] < .05).sum()), "sig at 100:", int((W.fdr[100] < .05).sum()), "both:", int(both.sum())); print(W[~same | ((W.fdr[500] < .05) != (W.fdr[100] < .05))].round(3).to_string())
T.drop(columns="cell").to_csv(os.path.join(R, "explore6", "B_PROGENY_TOP100_CHECK.csv"), index=False)
