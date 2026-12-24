"""Evaluate energy and <S^2> of psi_theta = psi_0 exp(theta.F) by paired reweighting of |psi_0|^2 bank samples."""
import sys, json, numpy as np
sys.path.insert(0, '/workspace/hubbard/verifier')
from qrec_verify.continuum import Ewald, cell_from_instance
import core

def load(path, name):
    z = np.load(path); d = int(z['done'])
    inst = core.instance(name); n = inst['n_sites']; rs = float(inst['params']['rs'])
    ew = Ewald.build(cell_from_instance(inst).A); pe = ew.energy_fn(n)
    R = {k: z[k][:d] for k in ['l0', 'E0', 'G0', 'F', 'GF', 'LF', 's0', 'ssw', 'lsw', 'Fsw', 'chains', 'x']}
    R['V'] = np.array([float(pe(x.reshape(-1))) for x in R['x']])
    R['n'] = n; R['m'] = n // 2; R['rs'] = rs; R['fnames'] = [str(s) for s in z['fnames']]; R['nsw_all'] = int(z['nsw_all'])
    R['rat0'] = R['ssw'] * R['s0'][:, None] * np.exp(R['lsw'] - R['l0'][:, None])
    return R

def chain_stats(v, chains, w=None):
    uc = np.unique(chains)
    if w is None:
        cm = np.array([v[chains == k].mean() for k in uc]); return float(v.mean()), float(cm.std(ddof=1) / np.sqrt(len(uc)))
    num = np.array([(w * v)[chains == k].sum() for k in uc]); den = np.array([w[chains == k].sum() for k in uc])
    est = num.sum() / den.sum(); K = len(uc)
    # jackknife over chains
    jk = np.array([(num.sum() - num[i]) / (den.sum() - den[i]) for i in range(K)])
    return float(est), float(np.sqrt((K - 1) / K * np.sum((jk - jk.mean()) ** 2)))

def evaluate(R, theta, clip=None):
    th = np.asarray(theta, float); n = R['n']; m = R['m']
    dF = R['F'] @ th
    lw = np.clip(2 * (dF - dF.max()), -700, 0); w = np.exp(lw)
    G = R['G0'] + np.einsum('ckj,k->cj', R['GF'], th)
    lap = -2 * (R['E0'] - R['V']) - np.sum(R['G0'] ** 2, 1) + R['LF'] @ th
    E = -0.5 * (lap + np.sum(G ** 2, 1)) + R['V']
    Ee, Es = chain_stats(E, R['chains'], w)
    E0e, E0s = chain_stats(R['E0'], R['chains'])
    # paired difference via joint jackknife over chains
    uc = np.unique(R['chains']); K = len(uc)
    num = np.array([(w * E)[R['chains'] == k].sum() for k in uc]); den = np.array([w[R['chains'] == k].sum() for k in uc])
    b0n = np.array([R['E0'][R['chains'] == k].sum() for k in uc]); b0d = np.array([(R['chains'] == k).sum() for k in uc])
    jk = np.array([(num.sum() - num[i]) / (den.sum() - den[i]) - (b0n.sum() - b0n[i]) / (b0d.sum() - b0d[i]) for i in range(K)])
    dE = Ee - E0e; dEs = float(np.sqrt((K - 1) / K * np.sum((jk - jk.mean()) ** 2)))
    ess = w.sum() ** 2 / np.sum(w ** 2) / len(w)
    # S^2
    rat = R['rat0'] * np.exp(np.clip(np.einsum('csk,k->cs', R['Fsw'], th) - dF[:, None], -700, 80))
    scale = R['nsw_all'] / rat.shape[1]
    s2 = m - scale * rat.sum(1)
    S2e, S2s = chain_stats(s2, R['chains'], w)
    s20 = m - scale * R['rat0'].sum(1)
    S20e, S20s = chain_stats(s20, R['chains'])
    out = dict(theta=list(map(float, th)), E_uhae=Ee / n * 1e6, E_err=Es / n * 1e6, E0_uhae=E0e / n * 1e6, E0_err=E0s / n * 1e6,
               dE_uhae=dE / n * 1e6, dE_err=dEs / n * 1e6, ess=float(ess), S2=S2e, S2_err=S2s, S20=S20e, S20_err=S20s,
               S2_median=float(np.median(s2)), nconf=int(len(E)))
    if clip is not None:
        s2c = m - scale * np.clip(rat, -clip, clip).sum(1); s20c = m - scale * np.clip(R['rat0'], -clip, clip).sum(1)
        out['S2_clip'] = chain_stats(s2c, R['chains'], w); out['S20_clip'] = chain_stats(s20c, R['chains'])
    return out
