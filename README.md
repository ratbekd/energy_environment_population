# Code for "When Output Lags" (Energy Economics version)

Run, from this folder, in this order:

    python3 run_all.py          # core model: results.json, tab_energy.tex, fig_scenarios.png, fig_damage.png (about 1.5 minutes)
    python3 make_tables.py      # tab_scenarios.tex, tab_delay.tex, tab_sens.tex
    python3 run_ext.py          # Section 8 and Appendix G: tab_ext.tex, results_ext.json
    NREP=100 python3 estimation.py   # Appendix E: results_est.json (about 1 minute)
    python3 make_tables_ext.py  # tab_lit_impl.tex, tab_mc.tex
    python3 run_policy.py       # Section 6.4 and Appendix G: tab_policy.tex, tab_research.tex, results_policy.json
    python3 run_stock_robustness.py  # Appendix D: tab_stock_robustness.tex, results_stock_robustness.json

Checks:

    python3 check_fertility_uniqueness.py   # the fertility fixed point is unique at all simulated states (Lemma 1)
    python3 check_jacobian.py               # finite-difference Jacobian reproduces the eigenvalues of Proposition 3

The scripts write the tables and figures into this folder; copy tab_*.tex and fig_*.png
to the paper folder. Requires numpy, pandas, scipy, matplotlib.

Files:
- model.py: core model and closed forms (one period of the equilibrium map, safe tax and levy,
  carrying capacity, growth rate).
- ext.py: scarcity rents and directed clean innovation (Section 8, Appendix G).
- policy.py: levy with a share of revenue spent on abatement and the rest rebated lump sum;
  the minimum current levy rule; clean research induced by the price firms pay,
  vs = vbar (1 + tE)^eta, which lowers emissions per unit of fossil energy (Sections 5.3 and 6.4).
- estimation.py: mapping of published estimates and the Monte Carlo (Appendices E and F).
  The literature scenarios report applications of the survival bounds under the weak
  tax as weak_survival_bound_hits in results_est.json.
- run_stock_robustness.py: compares positive logistic stock updates with ongoing
  proportional harvest and with harvest at the start of the generation. The script
  varies the minimum viable census stock and verifies a sufficient rescue tax at the
  last feasible adoption date.

Changes from the revision-5 code:
- model.py: energy share gamma = 0.06 (was 0.12). phi_M, nu and E_h are re-solved by
  calibrate_gamma() so that energy use per unit of net output (2.727), n* (so L* = 10)
  and g = 1.35 are unchanged. Adds an ad valorem levy tE on energy purchases, whose
  revenue funds abatement, and tE_safe(). "Mineral" is now "energy" throughout.
- run_all.py: rescue taxes and minimal taxes use robust_min(), the smallest rate above
  which every rate on a 1e-4 grid meets the criterion. Plain bisection depended on its
  bracket, because viability is not monotone in the tax at low rates. Adds gamma and
  energy-price rows (phi relative to the benchmark: 0.80, 1.00, 1.33, with gamma, nu and
  E_h unchanged) to the sensitivity table; the pi1 rows no longer re-solve nu and E_h at
  the benchmark value. Adds an energy-levy block that writes tab_energy.tex. Figure: the
  panel title is now "Resource stock R_t", and the legend reads "Tax from t=14/15".
- ext.py: the backstop price is 3 x the extraction cost (p_B_rel), not a fixed 0.15.
- run_ext.py: tab_ext.tex gains a min L_t column; "Clean R&D" rows are now "Clean research".
- model.py (Round 10): energy services are a CES mix of fossil and clean energy
  (thF0 = 0.99 for Bangladesh, Energy Institute data, Round 15; 0.97 in Round 11, 0.85 in Round 10; sigE = 2.0; energy_block()). Units keep fossil intensity and B unchanged, so
  output-tax results are identical to the one-fuel model (thF0 = 1). The levy applies to
  fossil energy; tE_safe() = tau_safe (1 - gamma) / (gamma thF0). pF_mult scales the world
  fossil price (sensitivity rows). ext.py applies scarcity rents to the fossil price only.
- New: policy.py, run_policy.py, check_fertility_uniqueness.py, check_jacobian.py.

Data:
- data/bangladesh_energy_shares_owid.csv: Bangladesh rows (2010 onwards) of the Our World in Data
  energy dataset (https://github.com/owid/energy-data, file owid-energy-data.csv, downloaded
  2026-12-03), based on the Energy Institute Statistical Review of World Energy and Ember.
  fossil_share_energy = 98.9 in 2024 sets thF0 = 0.99 in model.py (Section 6.4). Shares are in
  per cent of primary energy (or of electricity for *_elec). The model itself reads no data file.
- data/regional_sources.md: source notes for the Bangladesh anchor (energy, air pollution, hilsa fishery) used in Section 6.4.
