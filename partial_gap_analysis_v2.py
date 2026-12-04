"""
Supplementary analyses for "The Mechanical Signature of Energetic Frustration in Proteins"

  (1) Partial correlation: does the association between the mismatch covariance C_mis,ij and the
      frustration index F_ij survive when burial (contact number) and fluctuation magnitude are
      controlled for?
  (2) Modularity vs eigengap: is the modularity Q used for the q = 2 / q = 0 rule a proxy for the
      spectral separation of the shared modes required by the theory (ratio lambda_{q+1}/lambda_{q+2})?

Usage
    python partial_gap_analysis.py --root D:/protein_sets --out results
    python partial_gap_analysis.py --root D:/protein_sets --out results --sets Enzyme_Survey Monomer_Survey
    python partial_gap_analysis.py --plot-only --out results          # redraw the figure from the CSV

See README_partial_gap.md for the method, the output columns and how to read the figure.
"""
import argparse
import os
import sys
import time

import numpy as np
import pandas as pd
from scipy import stats

# ----------------------------------------------------------------------------- settings
CUTOFF = 12.0      # extended cutoff r_eff (A), as in the paper
K = 50             # resolved modes
Q_STAR = 0.51      # modularity threshold of the paper
Q_SHARED = 2       # shared modes removed when Q >= Q*
BURIAL_CUTOFF = 7.3  # conventional GNM cutoff, used for the contact-number burial measure

NESTED_SETS = ["COX1_DRUG_PDB_Frust", "COX2_DRUG_PDB_Frust", "EGFR_DRUG"]          # <set>/<protein>/temp.pdb
FLAT_SETS = ["Monomer_Survey", "Allostery_Survey", "Enzyme_Survey",                 # <set>/<name>.pdb + .dat
             "BenchMarkII_Monomer_Survey", "BenchMarkII_Complex_Survey"]


# ----------------------------------------------------------------------------- structure input
def read_calpha(pdbfile):
    """C-alpha coordinates, selected as in the notebooks (ProDy 'calpha') when ProDy is available."""
    try:
        from prody import parsePDB, confProDy
        confProDy(verbosity="none")
        return parsePDB(pdbfile).select("calpha").getCoords()
    except ImportError:
        ca = []
        for line in open(pdbfile):
            if line.startswith("ATOM") and line[12:16].strip() == "CA" and line[16] in " A":
                ca.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
        return np.array(ca)


def read_frustration(datfile, n_res, filter_invalid):
    """Contacts (i, j) and F_ij = (E_N - <E_D>) / sigma_D, exactly as in the notebooks.
    filter_invalid=True drops out-of-range contacts (drug-target sets); for the flat survey sets the
    notebooks skip the whole protein instead, which is reproduced by raising an error."""
    I, J, F = [], [], []
    for line in open(datfile):
        if len(line) < 3:
            continue
        x = line.split()
        i, j = int(x[0]), int(x[1])
        z = (float(x[-3]) - float(x[-2])) / float(x[-1])
        if i >= n_res or j >= n_res:
            if filter_invalid:
                continue
            raise IndexError("contact index outside the C-alpha selection")
        I.append(i); J.append(j); F.append(z)
    I, J, F = np.array(I), np.array(J), np.array(F)
    if not np.all(np.isfinite(F)):
        raise ValueError("non-finite frustration values (nan in decoy statistics)")
    return I, J, F


# ----------------------------------------------------------------------------- network quantities
def kirchhoff(ca, cutoff):
    D = np.linalg.norm(ca[:, None] - ca[None], axis=-1)
    A = ((D <= cutoff) & (D > 0)).astype(float)
    return np.diag(A.sum(1)) - A, A, D


def modularity(A, seed=0):
    """Louvain modularity of the contact graph of Gamma_0 (edges where Kirchhoff < -0.9), as in
    modularity_cal of the notebooks. Uses python-louvain when installed (as the notebooks do), with
    a fixed random_state so that the result is reproducible; otherwise networkx."""
    import networkx as nx
    G = nx.from_numpy_array(A)
    try:
        import community
        part = community.best_partition(G, random_state=seed)
        return community.modularity(part, G)
    except ImportError:
        comms = nx.community.louvain_communities(G, seed=seed)
        return nx.community.modularity(G, comms)


def band_cov(w, v, q, k=K):
    """sum_{alpha = q+2}^{k+1} u u^T / lambda over nonzero modes (w, v exclude the zero mode)."""
    return (v[:, q:k] / w[q:k]) @ v[:, q:k].T


def partial_r(x, y, controls):
    """Pearson correlation of x and y after linear regression on the control variables."""
    X = np.column_stack([np.ones(len(x))] + list(controls))
    rx = x - X @ np.linalg.lstsq(X, x, rcond=None)[0]
    ry = y - X @ np.linalg.lstsq(X, y, rcond=None)[0]
    return stats.pearsonr(rx, ry)[0]


# ----------------------------------------------------------------------------- one protein
def analyse(pdbfile, datfile, filter_invalid):
    ca = read_calpha(pdbfile)
    N = len(ca)
    I, J, F = read_frustration(datfile, N, filter_invalid)
    G0, A, D = kirchhoff(ca, CUTOFF)
    lam, vec = np.linalg.eigh(G0)
    w, v = lam[1:], vec[:, 1:]                     # drop the zero mode: w[0] = lambda_2, ...
    Q = modularity(A)
    q = Q_SHARED if Q >= Q_STAR else 0

    C_full, C_q2 = band_cov(w, v, 0), band_cov(w, v, Q_SHARED)
    C_ad = C_q2 if q else C_full                   # modularity-adaptive mismatch covariance (Fig. 3f)
    c_full, c_q2, c_ad = C_full[I, J], C_q2[I, J], C_ad[I, J]

    # burial: contact number at the conventional cutoff and weighted contact number (1/r^2)
    cn = ((D <= BURIAL_CUTOFF) & (D > 0)).sum(1).astype(float)
    with np.errstate(divide="ignore"):
        wcn = np.where(D > 0, 1.0 / D ** 2, 0.0).sum(1)
    bur_cn, bur_wcn = cn[I] + cn[J], wcn[I] + wcn[J]
    fluct = np.diag(C_ad)[I] + np.diag(C_ad)[J]      # fluctuation magnitude in the same band

    row = dict(N=N, n_contacts=len(F), Q=Q, q_used=q,
               lam2=w[0], lam3=w[1], lam4=w[2],
               gap_q1=w[0] / w[1],                    # lambda_2 / lambda_3  (q = 1)
               gap_q2=w[1] / w[2],                    # lambda_3 / lambda_4  (q = 2, the rule used)
               shared_frac=(1 / w[:Q_SHARED]).sum() / (1 / w[:K]).sum(),
               r_full=stats.pearsonr(c_full, F)[0],
               r_q2=stats.pearsonr(c_q2, F)[0],
               r_adapt=stats.pearsonr(c_ad, F)[0],
               r_burial_cn=stats.pearsonr(bur_cn, F)[0],
               r_burial_wcn=stats.pearsonr(bur_wcn, F)[0],
               r_fluct=stats.pearsonr(fluct, F)[0],
               pr_cn=partial_r(c_ad, F, [bur_cn]),
               pr_wcn=partial_r(c_ad, F, [bur_wcn]),
               pr_burial=partial_r(c_ad, F, [bur_cn, bur_wcn]),
               pr_fluct=partial_r(c_ad, F, [fluct]),
               pr_all=partial_r(c_ad, F, [bur_cn, bur_wcn, fluct]),
               # masking beyond burial: same controls for the full covariance and for q = 2
               pr_full_burial=partial_r(c_full, F, [bur_cn, bur_wcn]),
               pr_q2_burial=partial_r(c_q2, F, [bur_cn, bur_wcn]),
               pr_full_all=partial_r(c_full, F, [bur_cn, bur_wcn, np.diag(C_full)[I] + np.diag(C_full)[J]]),
               pr_q2_all=partial_r(c_q2, F, [bur_cn, bur_wcn, np.diag(C_q2)[I] + np.diag(C_q2)[J]]))

    # residue level (Fig. 4): sums over native contacts of F_ij and Z(C_ij)
    cz = (c_ad - c_ad.mean()) / c_ad.std()
    Fr, Mr, deg = np.zeros(N), np.zeros(N), np.zeros(N)
    for a, b, f, c in zip(I, J, F, cz):
        Fr[a] += f; Fr[b] += f; Mr[a] += c; Mr[b] += c; deg[a] += 1; deg[b] += 1
    ok = deg > 0
    row.update(rres=stats.pearsonr(Mr[ok], Fr[ok])[0],
               rres_wcn=stats.pearsonr(wcn[ok], Fr[ok])[0],
               prres_wcn_deg=partial_r(Mr[ok], Fr[ok], [wcn[ok], deg[ok]]))
    return row


def iterate_proteins(root, sets):
    for s in sets:
        folder = os.path.join(root, s)
        if not os.path.isdir(folder):
            print(f"  [skip] {folder} not found")
            continue
        if s in NESTED_SETS:
            for name in sorted(os.listdir(folder)):
                pdb = os.path.join(folder, name, "temp.pdb")
                dat = os.path.join(folder, name, "tertiary_frustration.dat")
                if os.path.isfile(pdb) and os.path.isfile(dat):
                    yield s, name, pdb, dat, True
        else:
            names = sorted({f[:-4] for f in os.listdir(folder) if f.endswith((".pdb", ".dat"))})
            for name in names:
                pdb, dat = os.path.join(folder, name + ".pdb"), os.path.join(folder, name + ".dat")
                if os.path.isfile(pdb) and os.path.isfile(dat):
                    yield s, name, pdb, dat, False


# ----------------------------------------------------------------------------- summary and figure
def partial_rank(x, y, z):
    """Spearman partial correlation of x and y given z (rank regression)."""
    rx, ry, rz = (stats.rankdata(v) for v in (x, y, z))
    X = np.column_stack([np.ones(len(rz)), rz])
    ex = rx - X @ np.linalg.lstsq(X, rx, rcond=None)[0]
    ey = ry - X @ np.linalg.lstsq(X, ry, rcond=None)[0]
    return stats.pearsonr(ex, ey)[0]


def summarise(df, out):
    hi = df["Q"] >= Q_STAR
    dr = df["r_q2"] - df["r_full"]
    lines = [
        f"proteins analysed: {len(df)}",
        "",
        "(1) partial correlation, contact level (modularity-adaptive C_mis vs F_ij)",
        f"  mean r_p(C_mis, F)                         = {df.r_adapt.mean():.3f}   (median {df.r_adapt.median():.3f})",
        f"  mean r_p(burial: contact number, F)        = {df.r_burial_cn.mean():.3f}",
        f"  mean r_p(burial: WCN, F)                   = {df.r_burial_wcn.mean():.3f}",
        f"  mean r_p(fluctuation C_ii + C_jj, F)       = {df.r_fluct.mean():.3f}",
        f"  mean partial r | contact number            = {df.pr_cn.mean():.3f}",
        f"  mean partial r | WCN                       = {df.pr_wcn.mean():.3f}",
        f"  mean partial r | both burial measures      = {df.pr_burial.mean():.3f}   (fraction > 0: {(df.pr_burial > 0).mean():.3f})",
        f"  mean partial r | fluctuation               = {df.pr_fluct.mean():.3f}",
        f"  mean partial r | burial + fluctuation      = {df.pr_all.mean():.3f}   (fraction > 0: {(df.pr_all > 0).mean():.3f})",
        f"  retained fraction  <partial|burial> / <r>  = {df.pr_burial.mean() / df.r_adapt.mean():.2f}",
        "",
        "    residue level (sums as in Fig. 4)",
        f"  mean r_p(M_res, F_res)                     = {df.rres.mean():.3f}",
        f"  mean r_p(WCN, F_res)                       = {df.rres_wcn.mean():.3f}",
        f"  mean partial r | WCN + contact count       = {df.prres_wcn_deg.mean():.3f}",
        "",
        "(2) modularity vs eigengap (Gamma_0, 12 A)",
        f"  Spearman rho(Q, lambda3/lambda4)           = {stats.spearmanr(df.Q, df.gap_q2)[0]:.3f}",
        f"  Spearman rho(Q, lambda2/lambda3)           = {stats.spearmanr(df.Q, df.gap_q1)[0]:.3f}",
        f"  Spearman rho(Q, shared fraction of C)      = {stats.spearmanr(df.Q, df.shared_frac)[0]:.3f}",
        f"  median lambda3/lambda4:  Q >= Q* {df.gap_q2[hi].median():.3f}   Q < Q* {df.gap_q2[~hi].median():.3f}",
        f"  Spearman rho(delta r_p, lambda3/lambda4)   = {stats.spearmanr(dr, df.gap_q2)[0]:.3f}"
        f"   (compare rho(delta r_p, Q) = {stats.spearmanr(dr, df.Q)[0]:.3f})",
        f"  Spearman rho(delta r_p, shared fraction)   = {stats.spearmanr(dr, df.shared_frac)[0]:.3f}",
        f"  size: rho(N, Q) = {stats.spearmanr(df.N, df.Q)[0]:.3f};  given N: rho(Q, shared fraction) = {partial_rank(df.Q, df.shared_frac, df.N):.3f},"
        f" rho(delta r_p, Q) = {partial_rank(dr, df.Q, df.N):.3f}, rho(delta r_p, shared fraction) = {partial_rank(dr, df.shared_frac, df.N):.3f}",
    ]
    if "pr_full_burial" in df:
        dp = df.pr_q2_burial - df.pr_full_burial
        lines += ["",
            "(3) masking beyond burial: change of the partial correlation | burial when two shared modes are removed",
            f"  Q >= Q*: mean partial r  full {df.pr_full_burial[hi].mean():.3f} -> q=2 {df.pr_q2_burial[hi].mean():.3f}"
            f"   (fraction improved {(dp[hi] > 0).mean():.3f})",
            f"  Q <  Q*: mean partial r  full {df.pr_full_burial[~hi].mean():.3f} -> q=2 {df.pr_q2_burial[~hi].mean():.3f}"
            f"   (fraction improved {(dp[~hi] > 0).mean():.3f})",
            f"  Spearman rho(change, Q) = {stats.spearmanr(dp, df.Q)[0]:.3f};  rho(change, shared fraction) = {stats.spearmanr(dp, df.shared_frac)[0]:.3f}",
            f"  with fluctuation also controlled, Q >= Q*: full {df.pr_full_all[hi].mean():.3f} -> q=2 {df.pr_q2_all[hi].mean():.3f}"]
    txt = "\n".join(lines)
    open(os.path.join(out, "summary.txt"), "w").write(txt + "\n")
    print(txt)


def figure(df, out):
    import matplotlib as mpl
    import matplotlib.pyplot as plt
    mpl.rcParams.update({
        "font.family": "sans-serif", "font.sans-serif": ["Liberation Sans", "Arial", "Helvetica", "DejaVu Sans"],
        "mathtext.fontset": "custom", "mathtext.rm": "Liberation Sans", "mathtext.it": "Liberation Sans:italic",
        "font.size": 8, "axes.labelsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 6.5,
        "axes.linewidth": 0.5, "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True, "ytick.right": True,
        "xtick.major.size": 2.2, "ytick.major.size": 2.2, "legend.frameon": False, "pdf.fonttype": 42})
    C_MIS, C_FULL, C_DARK = "#2F6DB0", "#8C8C8C", "#3A3A3A"   # palette of the paper
    hi = (df["Q"] >= Q_STAR).to_numpy()
    dr = (df["r_q2"] - df["r_full"]).to_numpy()
    from matplotlib.ticker import FixedLocator, NullLocator, FormatStrFormatter
    fig = plt.figure(figsize=(7.0, 1.75))
    lefts, w, b, h = [0.085, 0.33, 0.57, 0.81], 0.165, 0.25, 0.64
    ax = [fig.add_axes([l, b, w, h]) for l in lefts]

    # (a) Q vs spectral weight of the two shared modes in the resolved covariance
    ax[0].scatter(df.Q[~hi], df.shared_frac[~hi], s=2, color=C_FULL, alpha=0.5, lw=0, rasterized=True)
    ax[0].scatter(df.Q[hi], df.shared_frac[hi], s=2, color=C_MIS, alpha=0.5, lw=0, rasterized=True)
    ax[0].axvline(Q_STAR, color="0.2", ls="--", lw=0.5)
    ax[0].set_xlabel(r"Modularity $Q$"); ax[0].set_ylabel("Shared-mode weight")
    ax[0].text(0.04, 0.94, rf"$\rho$ = {stats.spearmanr(df.Q, df.shared_frac)[0]:.2f}", transform=ax[0].transAxes, fontsize=6.5, va="top")

    # (b) gain from removing two modes vs spectral weight of the shared modes
    ax[1].scatter(df.shared_frac[~hi], dr[~hi], s=2, color=C_FULL, alpha=0.5, lw=0, rasterized=True)
    ax[1].scatter(df.shared_frac[hi], dr[hi], s=2, color=C_MIS, alpha=0.5, lw=0, rasterized=True)
    ax[1].axhline(0, color="0.2", ls=":", lw=0.5)
    ax[1].set_xlabel("Shared-mode weight"); ax[1].set_ylabel(r"$\Delta r_p$ ($q$ = 2)")
    ax[1].set_ylim(-1.05, 0.75)   # as in Fig. 3(b); a few outliers below -1.05 fall outside
    ax[1].text(0.04, 0.94, rf"$\rho$ = {stats.spearmanr(df.shared_frac, dr)[0]:.2f}", transform=ax[1].transAxes, fontsize=6.5, va="top")

    # (c) correlation and partial correlation controlling for burial
    bins = np.arange(-0.3, 0.91, 0.1); cen = (bins[:-1] + bins[1:]) / 2; bw = 0.038
    for k, (col, lab, colr) in enumerate([("r_adapt", r"$r_p$", C_MIS), ("pr_burial", r"partial | burial", C_DARK)]):
        cnt, _ = np.histogram(np.clip(df[col], bins[0] + 1e-9, bins[-1] - 1e-9), bins=bins)
        ax[2].bar(cen + (k - 0.5) * bw, cnt, width=bw, color=colr, lw=0, label=f"{lab} ({df[col].mean():.2f})")
    ax[2].set_xlabel(r"Correlation of $C^{\mathrm{mis}}_{ij}$ with $F_{ij}$"); ax[2].set_ylabel("Proteins")
    ax[2].legend(loc="upper left")
    ax[2].set_ylim(0, ax[2].get_ylim()[1] * 1.35)

    # (d) masking beyond burial: change of the partial correlation when two shared modes are removed
    if "pr_full_burial" in df:
        dp = (df.pr_q2_burial - df.pr_full_burial).to_numpy()
        ax[3].scatter(df.Q[~hi], dp[~hi], s=2, color=C_FULL, alpha=0.5, lw=0, rasterized=True)
        ax[3].scatter(df.Q[hi], dp[hi], s=2, color=C_MIS, alpha=0.5, lw=0, rasterized=True)
        ax[3].axhline(0, color="0.2", ls=":", lw=0.5); ax[3].axvline(Q_STAR, color="0.2", ls="--", lw=0.5)
        ax[3].set_xlabel(r"Modularity $Q$"); ax[3].set_ylabel(r"$\Delta$ partial $r_p$ | burial")
        ax[3].text(0.04, 0.94, rf"$\rho$ = {stats.spearmanr(df.Q, dp)[0]:.2f}", transform=ax[3].transAxes, fontsize=6.5, va="top")
    else:
        ax[3].scatter(df.r_adapt, df.pr_all, s=2, color=C_DARK, alpha=0.5, lw=0, rasterized=True)
        lim = [-0.3, 0.9]
        ax[3].plot(lim, lim, color="0.6", lw=0.5); ax[3].axhline(0, color="0.6", ls=":", lw=0.5)
        ax[3].set_xlim(lim); ax[3].set_ylim(lim)
        ax[3].set_xlabel(r"$r_p(C^{\mathrm{mis}}_{ij}, F_{ij})$"); ax[3].set_ylabel("partial $r_p$ | burial, fluct.")

    for a_, s_ in zip(ax, "abcd"):
        a_.text(-0.33, 1.02, f"({s_})", transform=a_.transAxes, fontsize=9, fontweight="bold", va="bottom")
    fig.savefig(os.path.join(out, "FigS5_partial_gap.pdf")); fig.savefig(os.path.join(out, "FigS5_partial_gap.png"), dpi=400)


# ----------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", default="D:/protein_sets", help="folder holding the protein sets")
    ap.add_argument("--out", default="partial_gap_results_v2")
    ap.add_argument("--sets", nargs="*", default=NESTED_SETS + FLAT_SETS)
    ap.add_argument("--plot-only", action="store_true", help="redraw summary and figure from the CSV")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    csv = os.path.join(args.out, "per_protein_partial_gap.csv")

    if not args.plot_only:
        rows, skipped, t0 = [], [], time.time()
        for k, (s, name, pdb, dat, filt) in enumerate(iterate_proteins(args.root, args.sets)):
            try:
                rows.append(dict(set=s, name=name, **analyse(pdb, dat, filt)))
            except Exception as e:   # same proteins as the notebooks are dropped (nan .dat, bad indices)
                skipped.append((s, name, str(e)))
            if (k + 1) % 100 == 0:
                print(f"  {k + 1} proteins, {time.time() - t0:.0f} s")
        pd.DataFrame(rows).to_csv(csv, index=False)
        pd.DataFrame(skipped, columns=["set", "name", "reason"]).to_csv(os.path.join(args.out, "skipped.csv"), index=False)
        print(f"analysed {len(rows)}, skipped {len(skipped)}  ->  {csv}")

    df = pd.read_csv(csv).replace([np.inf, -np.inf], np.nan).dropna()
    summarise(df, args.out)
    if len(df) >= 3:
        figure(df, args.out)


if __name__ == "__main__":
    sys.exit(main())
