"""How much does the log-distance vs detector-frame chirp-mass slope depend on the assumed population?
Mock catalogue: source-frame chirp mass and redshift drawn from an assumed population, SNR ~ Mc_det^(5/6) / D_L times a random orientation factor,
detected if SNR >= 8. The detector-physics prediction for a sharp threshold in a Euclidean universe is a slope of 5/6 = 0.833."""
import numpy as np
rng = np.random.default_rng(1)
c, H0, Om = 299792.458, 67.7, 0.31                         # km/s, km/s/Mpc
zg = np.linspace(0, 3, 6001); Ez = np.sqrt(Om * (1 + zg)**3 + 1 - Om)
Dc = np.r_[0, np.cumsum((c / H0) * 0.5 * (1 / Ez[1:] + 1 / Ez[:-1]) * np.diff(zg))]    # comoving distance, Mpc
dVdz = 4 * np.pi * (c / H0) / Ez * Dc**2
def draw_z(n, k, zmax):
    w = dVdz / (1 + zg) * (1 + zg)**k; m = zg <= zmax; w = np.where(m, w, 0); cdf = np.cumsum(w); cdf /= cdf[-1]
    return np.interp(rng.random(n), cdf, zg)
def draw_mc(n, kind):
    if kind == "log-uniform 5-50": return 10**rng.uniform(np.log10(5), np.log10(50), n)
    if kind == "power law -2.3, 5-50":
        a = -1.3; u = rng.random(n); lo, hi = 5**a, 50**a; return (lo + u * (hi - lo))**(1 / a)
    if kind == "log-uniform 10-40": return 10**rng.uniform(1, np.log10(40), n)
def orientation(n):
    ct = rng.uniform(-1, 1, n); phi = rng.uniform(0, 2 * np.pi, n); psi = rng.uniform(0, 2 * np.pi, n); ci = rng.uniform(-1, 1, n)
    fp = 0.5 * (1 + ct**2) * np.cos(2 * phi) * np.cos(2 * psi) - ct * np.sin(2 * phi) * np.sin(2 * psi)
    fx = 0.5 * (1 + ct**2) * np.cos(2 * phi) * np.sin(2 * psi) + ct * np.sin(2 * phi) * np.cos(2 * psi)
    return np.sqrt(fp**2 * (0.5 * (1 + ci**2))**2 + fx**2 * ci**2)          # 1 for an optimally oriented face-on source
def slope(x, y): return np.polyfit(np.log10(x), np.log10(y), 1)[0]
def run(label, kind, k, zmax, rho1gpc, orient=True, N=3_000_000):
    z = draw_z(N, k, zmax); mc = draw_mc(N, kind); mcd = mc * (1 + z); DL = (1 + np.interp(z, zg, zg)) * np.interp(z, zg, Dc) / 1000.0   # Gpc
    th = orientation(N) if orient else np.ones(N); snr = rho1gpc * (mcd / 30.0)**(5 / 6) / DL * th
    d = snr >= 8; x, y = mcd[d], DL[d]; s_all = slope(x, y)
    sl90 = [slope(x[i], y[i]) for i in (rng.choice(len(x), 90, replace=False) for _ in range(1500))]
    print("%-62s detected %6d | slope %.3f | 90-event samples: mean %.3f, sd %.3f, 95%% range %.2f-%.2f" % (label, d.sum(), s_all, np.mean(sl90), np.std(sl90), *np.percentile(sl90, [2.5, 97.5])))
print("Detector-physics prediction: 5/6 = 0.833. Your measurement: 0.85 (95% interval 0.73-0.97).\n")
run("Euclidean check (z<=0.05, no orientation scatter)", "log-uniform 5-50", 0, 0.05, 0.8, orient=False)
run("Cosmology, constant rate, log-uniform 5-50, no orientation", "log-uniform 5-50", 0, 3.0, 24, orient=False)
run("Cosmology, constant rate, log-uniform 5-50, with orientation", "log-uniform 5-50", 0, 3.0, 24)
run("Cosmology, constant rate, power law -2.3, with orientation", "power law -2.3, 5-50", 0, 3.0, 24)
run("Cosmology, constant rate, narrow log-uniform 10-40, with orient.", "log-uniform 10-40", 0, 3.0, 24)
run("Cosmology, rate ~ (1+z)^2, log-uniform 5-50, with orientation", "log-uniform 5-50", 2, 3.0, 24)
run("Cosmology, rate ~ (1+z)^4, power law -2.3, with orientation", "power law -2.3, 5-50", 4, 3.0, 24)
