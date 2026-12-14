"""How fast must a nova population reproduce to keep up with climate change? (the user's replication criterion)
Adaptation needs new beneficial mutations to arise and sweep: t_sweep ~ (2/s) ln(2N) generations (Haldane/Kimura),
plus waiting for the mutation, ~1/(2N u_b) gens (negligible for large N). Require n_steps sweeps per climate shift.
Max generation time = tau_clim / (n_steps * t_sweep). Then link and ligation barriers from copycycle.req (copy = 1 gen)."""
import json, math
from copycycle import req
out = []
L = 3760                                  # network.py S3 genome (promiscuous enzymes, 8 protein letters, 100-res)
print(f"{'tau_clim yr':>11s} {'s':>5s} {'N':>6s} {'gens/sweep':>10s} {'max gen yr':>10s} | NH3 240K Glig<= Gdec>= | C2H6 184K Glig<= Gdec>= | N2 77K Glig<= Gdec>=")
for tc in (1e3, 1e4, 1e5):
    for s in (0.01, 0.1):
        for N in (1e6, 1e12):
            g = 2 / s * math.log(2 * N); ngen = 10 * g          # 10 sweeps per climate shift
            tg = tc / ngen; r = {}
            for k, T in (("NH3", 240), ("C2H6", 184), ("N2", 77)):
                q = req(T, L, tau_clim_yr=tc, Ngen=ngen); r[k] = (q["G_lig_max"], q["G_dec_min_at_Glig_max"])
            out.append(dict(tau_clim=tc, s=s, N=N, gens_per_sweep=g, max_gen_yr=tg, **{k: v for k, v in r.items()}))
            print(f"{tc:11.0e} {s:5.2f} {N:6.0e} {g:10.0f} {tg:10.2g} | {r['NH3'][0]:8.0f} {r['NH3'][1]:6.0f} | "
                  f"{r['C2H6'][0]:9.0f} {r['C2H6'][1]:6.0f} | {r['N2'][0]:7.0f} {r['N2'][1]:6.0f}")
json.dump(out, open("adapt.json", "w"), indent=1)
