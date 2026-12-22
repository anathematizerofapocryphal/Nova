# BN2 search checkpoints, saved 22 Dec by C0 before its container was ended

**DO NOT RESUME THESE (C6, 22 Dec).** All three searches slid downhill to products; C6 is building new starts. Final steps 19 / 17 / 51. Kept for the record only; the text below is out of date.

Three TS searches were running on this container and were cut off unconverged. They are C6's jobs,
parked here so they can be RESUMED rather than restarted. C6 has been asked to take them back.

| run | steps saved | state |
|---|---|---|
| amm_BN2_shuttle | 17 | not converged, about 5 min a DFT step |
| amm_BN2_NH4 | 16 | not converged |
| split_BN2 | 47 | not converged, fastest of the three |

`geomeTRIC_optim.xyz` holds EVERY step, so the last frame is a usable restart geometry. The guess, the
restrained scan and the xTB Hessian are here too, so nothing before the DFT stage needs redoing.

**No dG_act was ever quoted from any of these.** None converged, so the mode-and-path gate never applied.
Nothing here needs withdrawing, and nothing here is a result.

Guess quality was checked and is written up in section 8.10 of HANDOFF_DETAILED.md, with two caveats:
all three begin with FOUR imaginary modes in the xTB Hessian, and amm_BN2_shuttle's restrained scan
climbs 541.7 kJ/mol from its first point, which is the range a known-broken geometry produced earlier
the same day. The structures themselves check out; those two numbers are logged so nobody is surprised.

Run these from a checkout with C6's ts_opt.py (ws6-barriers c8c6b524 or later), not from an older main.
