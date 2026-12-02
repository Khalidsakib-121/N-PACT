"""Practical-significance arithmetic for N-PACT: economics, emissions, trial cost, scale-up.

Post hoc, illustrative. Uses only (i) ledgered paper numbers (claims_values.tex, syn_values.tex, am1_values.tex,
quoted with their keys below) and (ii) external parameters with sources (PARAMS). No new simulation, no yield read.
Writes Updates/practical/outputs/ECON_ENV.json and markdown tables tables_*.md.
"""
import json
from pathlib import Path

import gzip, sys  # noqa: E401  [release]
sys.path.insert(0, str(Path(__file__).resolve().parents[1])); import _paths as PP  # noqa: E402  [release] repository-relative paths
OUTD = PP.out_dir("practical")   # [release] output folder
PLAN = json.loads((OUTD / "PLANNING_LOOKUP.json").read_text(encoding="utf-8")) if (OUTD / "PLANNING_LOOKUP.json").exists() else json.loads(gzip.open(PP.FROZEN / "practical" / "outputs" / "PLANNING_LOOKUP.json.gz", "rt", encoding="utf-8").read())   # [release] fresh lookup, else the frozen one

# ---------------- paper numbers (ledger keys) ----------------
PAPER = {
    "npact_e20_N": (5.255, "R4H1-cert-e20-N (controlled study, eps=0.20, all calibration cells)"),
    "npact_pg_e20_N": (6.339, "R4H1-pg-e20-N (per-group rule)"),
    "ipw_e20_N": (7.950, "R4H1-ipw-e20-N (no R_cert guarantee)"),
    "iid_e20_N": (8.594, "R4H1-iid-e20-N (no R_cert guarantee)"),
    "ltt_e20_N": (7.387, "R4H1-ltt-e20-N (no R_cert guarantee)"),
    "unc_e20_N": (48.56, "R4H1-unc-e20-N (uncertified; exceeded eps in 32/40 configurations)"),
    "D1_useful_all": (13.58, "Y3b-D1-e20-b1-sva (smallest useful D1 bin, 31-39 cal cells, mean over ALL worlds)"),
    "D2_useful_all": (14.73, "Y3b-D2-e20-b1-sva (smallest useful D2 bin, mean over ALL worlds)"),
    "D1_useful_nonempty": (22.82, "Y3b-D1-e20-b1-svn (same bin, NON-EMPTY worlds only; P(non-empty)=0.595)"),
    "D2_useful_nonempty": (22.37, "Y3b-D2-e20-b1-svn (same bin, NON-EMPTY worlds only; P(non-empty)=0.658)"),
    "D6_gain_uplus": (4.031, "R4H5-e20-dN (D6 minus complete randomization, u+ cells)"),
    "D6_gain_all": (4.437, "R4H5-e20-allN (counting the D6 lower-rate cells)"),
    "syn_surplus": (22.55, "SYN-sur-e20-N (synthetic surplus fields, eps=0.20)"),
    "syn_surplus_ref": (34.69, "SYN-sur-orc (known-truth reference, not attainable in practice)"),
    "syn_het": (15.85, "SYN-het-e20-N"),
    "syn_het_ref": (26.54, "SYN-het-orc"),
    "real_trial": (0.0, "henrys 2018: nothing certified (R4RD-18-e20-verd)"),
}
REALIZED_R = {  # descriptive, simulation; NOT the bound
    "npact_geoA_e20": (0.035, "X3P-e20-gA-crc-E6a-pt"),
    "ipw_geoA_e20": (0.062, "X3P-e20-gA-ipw-E6a-pt"),
    "iid_geoA_e20": (0.066, "X3P-e20-gA-p13-E6a-pt"),
    "ltt_geoA_e20": (0.058, "X3P-e20-gA-ltt-E6a-pt"),
    "harm_geoA_e20": (0.351, "X3P-e20-gA-p14-E6a-pt"),
    "npact_D1_useful": (0.082, "Y3b-D1-e20-b1-rpt"),
    "npact_D2_useful": (0.094, "Y3b-D2-e20-b1-rpt"),
    "npact_syn_mean_Rcert": (0.155, "SYN-all-e20-Rmean"),
}
EXACT_INSTANCE_RCERT = {"IPW-CRC": 0.9375, "i.i.d. CRC": None, "LTT-GREG as run": 0.875, "LTT-GREG finite-sample": 0.340}
# X3CE-ipw 0.94, X3CE-lttA 0.88, X3CE-lttS 0.34 (X3CE-p13 not re-read here; see Table I of the paper)
DELTA_SHARE = 0.05       # V3P-delta: 5% of median training-cell yield
CELL_HA = 0.15           # DATA-hL x DATA-hW = 50 m x 30 m
FIELD_HA = 466 * CELL_HA  # DATA-hval valid cells on henrys 2016 -> 69.9 ha
STD_RATE_MT = 97.3       # REAL-hstd kg N/ha
MIN_RATE_MT = 20.4       # REAL-hrmin

# ---------------- external parameters (value, low, high, unit, source) ----------------
P = {
    "pN_US": (1.57, 1.34, 1.68, "USD/kg N", "DTN retail survey 9-13 Nov 2026: urea $657/st = $0.71/lb N; low = anhydrous $997/st, high = UAN28 $427/st; https://www.dtnpf.com/agriculture/web/ag/crops/article/2026/11/18/5-8-major-fertilizer-prices-edge"),
    "pN_AU": (1.74, 1.74, 3.15, "AUD/kg N", "Grain Central (Aug 2026, urea ~A$800/t ex port depot; Mar-Apr 2026 peak A$1,400-1,450/t): https://www.graincentral.com/?p=251671 ; 2025 A$855-875/t (Argus, snippet) https://www.argusmedia.com/news-and-insights/latest-market-news/2701214-urea-prices-surge-in-australia-prompt-supply-limited"),
    "pW_US": (227.8, 170.1, 227.8, "USD/t", "USDA WASDE 10 Nov 2026, 2026/27 all-wheat season-average farm price $6.20/bu: https://esmis.nal.usda.gov/sites/default/release-files/796142/wasde1126.txt ; low = Montana winter wheat 2025 $4.63/bu (NASS state overview, snippet) https://www.nass.usda.gov/Quick_Stats/Ag_Overview/stateOverview.php?state=Montana"),
    "pW_AU": (433.5, 377.0, 433.5, "AUD/t", "ABARES weekly Australian agricultural prices, APW port price 18 Nov 2026 (snippet; port price overstates farm gate): https://www.agriculture.gov.au/abares/data/weekly-commodity-price-update/australian-agricultural-prices"),
    "Y_MT": (3.16, 2.89, 3.36, "t/ha", "USDA NASS Small Grains 2026 Summary, Montana winter wheat 47.0 (2025), 43.0 (2026), 50.0 (2024) bu/ac: https://esmis.nal.usda.gov/sites/default/release-files/796086/smgr0926.txt"),
    "Y_AU": (2.90, 2.70, 2.90, "t/ha", "ABARES via Grain Central: 2025-26 35.99 Mt / 12.41 Mha; 2026-27 forecast 29.88 Mt / 11.05 Mha: https://www.graincentral.com/news/abares-forecasts-hefty-drops-for-wheat-barley-canola/ ; https://www.graincentral.com/?p=252271"),
    "FX_AUDUSD": (0.6661, None, None, "USD per AUD", "RBA, 27 Nov 2026: https://www.rba.gov.au/statistics/frequency/exchange-rates.html"),
    "area_AU_wheat": (12.41e6, 11.05e6, 12.41e6, "ha", "ABARES (as Y_AU)"),
    "area_US_winter_harv": (8.45e6, None, None, "ha", "NASS Small Grains 2026: winter wheat harvested 20.89 M ac (as Y_MT)"),
    "area_US_all_harv": (12.91e6, None, None, "ha", "NASS Small Grains 2026: all wheat harvested 31.9 M ac"),
    "Nrate_US_ww": (75.0, None, None, "kg N/ha", "NASS Chemical Use Highlights, Wheat 2024: 67 lb N/ac on ~82% of winter wheat acres (snippet; verify in Quick Stats): https://data.nass.usda.gov/Surveys/Guide_to_NASS_Surveys/Chemical_Use/2024_Sorghum_Wheat/ChemHighlights-Wheat-2024.pdf"),
    "Nrate_AU": (45.0, 45.0, 60.0, "kg N/ha", "GRDC Groundcover (snippet; dryland cereals ~45, WA 48->60 kg N/ha): https://groundcover.grdc.com.au/agronomy/soil-and-nutrition/agronomy-still-top-priority-for-nitrogen-fertiliser-decisions"),
    "OFE_fixed_USD": (750.0, 500.0, 1000.0, "USD/trial", "DIFM participation honorarium $500 (2020) and 'compensation for any profit loss' https://www.agrinews-pubs.com/2020/03/17/helping-farmers-conduct-their-own-on-farm-trials/asoec60/ ; '$1,000 just for participating' (snippet) https://extension.illinois.edu/podcasts/talking-crop/how-conduct-your-own-farm-precision-research-difm ; DIFM brochure http://publish.illinois.edu/data-intensive-farm-managment/files/2022/01/DIFM-2021-Recruitment-Brochure.pdf . Used as a LOWER-BOUND proxy for farmer time + data handling."),
    "OFE_strip_MO": (30.0, 25.0, 35.0, "USD/ha", "Univ. Missouri Extension 'Cost of N strips' (search snippet only, PDF 403): ~2 bu/ac lost near optimum, $300-420 per 30-ac corn trial: https://extension.missouri.edu/media/wysiwyg/Extensiondata/Pro/StripTrialProgram/Docs/cost-of-n-strips.pdf"),
    # emissions (IPCC 2019 Refinement Vol 4 Ch 11 Tables 11.1 and 11.3; urea CO2 from 2006 GL Eq 11.13)
    "EF1_dry": (0.005, 0.000, 0.011, "kg N2O-N/kg N", "IPCC 2019 Refinement V4 Ch11 Table 11.1: https://www.ipcc-nggip.iges.or.jp/public/2019rf/pdf/4_Volume4/19R_V4_Ch11_Soils_N2O_CO2.pdf"),
    "EF1_wet_syn": (0.016, 0.013, 0.019, "kg N2O-N/kg N", "IPCC 2019 Table 11.1 (synthetic N, wet climate)"),
    "EF1_agg": (0.010, 0.002, 0.018, "kg N2O-N/kg N", "IPCC 2019 Table 11.1 (aggregated)"),
    "EF4_dry": (0.005, 0.000, 0.011, "kg N2O-N/kg NH3-N+NOx-N", "IPCC 2019 Table 11.3"),
    "EF4_wet": (0.014, 0.011, 0.017, "", "IPCC 2019 Table 11.3"),
    "EF4_agg": (0.010, 0.002, 0.018, "", "IPCC 2019 Table 11.3"),
    "EF5": (0.011, 0.000, 0.020, "kg N2O-N/kg N leached", "IPCC 2019 Table 11.3"),
    "FracGASF_urea": (0.15, 0.03, 0.43, "", "IPCC 2019 Table 11.3 (urea)"),
    "FracGASF_agg": (0.11, 0.02, 0.33, "", "IPCC 2019 Table 11.3 (aggregated synthetic)"),
    "FracLEACH_wet": (0.24, 0.01, 0.73, "", "IPCC 2019 Table 11.3 (wet; zero in dry climates without irrigation)"),
    "urea_CO2_perN": (0.20 * 44 / 12 / 0.46, None, None, "kg CO2/kg N", "IPCC 2006 GL V4 Ch11 Eq 11.13, 0.20 t C/t urea (no 2019 refinement): https://www.ipcc-nggip.iges.or.jp/public/2006gl/pdf/4_Volume4/V4_11_Ch11_N2O&CO2.pdf"),
    "GWP_N2O": (265.0, 265.0, 273.0, "", "AR5 265 (used by Verra since 2021, NGER/NGA 2026): https://verra.org/programs/verified-carbon-standard/vcs-program-details/vcs-frequently-asked-questions/ ; https://www.dcceew.gov.au/sites/default/files/documents/national-greenhouse-accounts-factors-2026.pdf ; AR6 273 sensitivity"),
    "AU_NGA_nonirr": (1.95, None, None, "kg CO2e/kg N (direct+indirect N2O)", "NGA Factors 2026 Table 28, non-irrigated crops 7.37 kg N2O/t N (as GWP_N2O source)"),
    "upstream_NA": (2.19, 1.63, 2.80, "kg CO2e/kg N, excl. CO2 captured in urea", "Fertilizers Europe / Hoxha & Christensen 2019, Table 11 (urea, North America 2.19; Oceania 1.63): https://www.fertilizerseurope.com/wp-content/uploads/2020/01/The-carbon-footprint-of-fertilizer-production_Regional-reference-values.pdf"),
    "upstream_OC": (1.63, None, None, "kg CO2e/kg N, excl. captured CO2", "same, Oceania"),
    "ACCU_AUD": (36.60, 36.60, 82.68, "AUD/tCO2e", "CER Quarterly Carbon Market Report Dec Q 2025 (generic spot) https://cer.gov.au/markets/reports-and-data/quarterly-carbon-market-reports/quarterly-carbon-market-report-december-quarter-2025/australian-environmental-markets ; high = 2025-26 cost-containment price (snippet)"),
    "VCM_ag_USD": (20.0, 6.0, 35.0, "USD/tCO2e", "Ecosystem Marketplace SOVCM 2025: 2024 average just over $6/t; agriculture credits $10-35/t (FAIRR Nov 2024, snippet, unverified) https://www.fairr.org/news-events/insights/addressing-emissions-in-agriculture-can-carbon-credits-play-a-role"),
    "SCC_USD": (190.0, 120.0, 340.0, "USD/tCO2 (2020$)", "US EPA 2023 SC-GHG report Table ES.1 (withdrawn by EO 14154, Jan 2025; historical benchmark): https://www.epa.gov/system/files/documents/2023-12/epa_scghg_2023_report_final.pdf"),
}
v = lambda k: P[k][0]
FX = v("FX_AUDUSD")


def md_table(head, rows):
    s = "| " + " | ".join(head) + " |\n|" + "|".join(["---"] * len(head)) + "|\n"
    for r in rows:
        s += "| " + " | ".join(str(x) for x in r) + " |\n"
    return s


out = {"paper": PAPER, "realized_R": REALIZED_R, "params": P}
tables = {}

# ---------- T1: value of certified savings ----------
levels = [("N-PACT, controlled study (eps=0.20)", "npact_e20_N"),
          ("N-PACT per-group rule", "npact_pg_e20_N"),
          ("Smallest useful D1 trial, all worlds", "D1_useful_all"),
          ("Smallest useful D2 trial, all worlds", "D2_useful_all"),
          ("Smallest useful D1 trial, non-empty worlds", "D1_useful_nonempty"),
          ("D6 design gain over D2 (u+ cells)", "D6_gain_uplus"),
          ("Synthetic surplus fields", "syn_surplus"),
          ("Synthetic surplus, known-truth reference (unattainable)", "syn_surplus_ref"),
          ("Real confirmatory trial", "real_trial"),
          ("Comparator i.i.d. CRC (no R_cert guarantee)", "iid_e20_N")]
rows = []
T1 = []
for lab, k in levels:
    kg = PAPER[k][0]
    us, us_lo, us_hi = kg * v("pN_US"), kg * P["pN_US"][1], kg * P["pN_US"][2]
    au, au_hi = kg * v("pN_AU"), kg * P["pN_AU"][2]
    T1.append({"level": lab, "kgN_ha": kg, "USD_ha": us, "USD_ha_lo": us_lo, "USD_ha_hi": us_hi, "AUD_ha": au, "AUD_ha_hi": au_hi,
               "USD_field": us * FIELD_HA, "USD_1000ha": us * 1000, "AUD_1000ha": au * 1000,
               "pct_of_std_MT": 100 * kg / STD_RATE_MT})
    rows.append([lab, f"{kg:.1f}", f"{100*kg/STD_RATE_MT:.1f}%", f"{us:.2f} ({us_lo:.2f}-{us_hi:.2f})", f"{us*FIELD_HA:,.0f}",
                 f"{us*1000:,.0f}", f"{au:.2f} ({au_hi:.2f})", f"{au*1000:,.0f}"])
tables["T1_savings_value"] = md_table(["Savings level", "kg N/ha", "% of 97.3 kg std", "US$/ha (range)", f"US$/field ({FIELD_HA:.0f} ha)",
                                        "US$/1,000 ha", "A$/ha (2026 peak)", "A$/1,000 ha"], rows)
out["T1"] = T1

# ---------- T2: risk-weighted downside bound and break-even eps ----------
rev_US = v("Y_MT") * v("pW_US")        # USD/ha gross wheat revenue (Montana yield, US price)
rev_US_lo = P["Y_MT"][1] * P["pW_US"][1]
rev_AU = v("Y_AU") * v("pW_AU")
out["revenue"] = {"US_central": rev_US, "US_low": rev_US_lo, "AU_central": rev_AU}
rows = []
T2 = []
for eps in (0.05, 0.10, 0.20):
    for s in (0.05, 0.10, 0.20):
        dUS, dAU = eps * s * rev_US, eps * s * rev_AU
        T2.append({"eps": eps, "shortfall_size": s, "bound_USD_ha": dUS, "bound_AUD_ha": dAU})
        rows.append([f"{eps:.2f}", f"{100*s:.0f}%", f"{dUS:.2f}", f"{dAU:.2f}"])
tables["T2_downside_bound"] = md_table(["eps", "shortfall size s (share of yield)", "US$/ha bound eps*s*Y*P (MT)", "A$/ha bound (AU)"], rows)
out["T2"] = T2

rows = []
T3 = []
for lab, k in levels[:5] + [levels[6], levels[9]]:
    kg = PAPER[k][0]
    for s in (0.05, 0.10):
        be_US = kg * v("pN_US") / (s * rev_US)
        be_US_stress = kg * P["pN_US"][1] / (s * P["Y_MT"][2] * P["pW_US"][2])
        be_AU = kg * v("pN_AU") / (s * rev_AU)
        net20 = kg * v("pN_US") - 0.20 * s * rev_US
        T3.append({"level": lab, "s": s, "breakeven_eps_US": be_US, "breakeven_eps_US_stress": be_US_stress,
                   "breakeven_eps_AU": be_AU, "net_at_eps020_USD_ha": net20})
        rows.append([lab, f"{100*s:.0f}%", f"{min(be_US,1):.2f}", f"{min(be_US_stress,1):.2f}", f"{min(be_AU,1):.2f}", f"{net20:+.2f}"])
tables["T3_breakeven_eps"] = md_table(["Savings level", "s", "break-even eps (US central)", "(US: low N price, high yield)",
                                        "break-even eps (AU central)", "US$/ha saving minus bound at eps=0.20"], rows)
out["T3"] = T3

# ---------- T4: insurance view ----------
prem = {m: (PAPER[k][0] - PAPER["npact_e20_N"][0]) for m, k in (("IPW-CRC", "ipw_e20_N"), ("i.i.d. CRC", "iid_e20_N"), ("LTT-GREG", "ltt_e20_N"))}
rows = []
T4 = []
for m, dkg in prem.items():
    premium = dkg * v("pN_US")
    for Ralt_lab, Ralt in (("exact instance IPW-CRC 0.94", 0.9375), ("exact instance LTT finite-sample 0.34", 0.340)):
        for s in (0.05, 0.10):
            covered = max(Ralt - 0.20, 0) * s * rev_US     # downside above the eps-level cap
            qstar = premium / covered if covered > 0 else None
            T4.append({"method": m, "extra_kgN": dkg, "premium_USD_ha": premium, "bad_world": Ralt_lab, "s": s,
                       "covered_USD_ha": covered, "breakeven_bad_world_prob": qstar})
            rows.append([m, f"{dkg:.1f}", f"{premium:.2f}", Ralt_lab, f"{100*s:.0f}%", f"{covered:.2f}",
                         f"{qstar:.2f}" if qstar <= 1 else ">1 (never pays)"])
tables["T4_insurance"] = md_table(["Alternative", "extra kg N/ha vs N-PACT", "premium US$/ha (forgone N)", "bad world (R_cert)",
                                    "s", "excess downside above eps cap, US$/ha", "break-even probability of a bad world"], rows)
typ = {m: (REALIZED_R[k][0] - REALIZED_R["npact_geoA_e20"][0]) * 0.05 * rev_US
       for m, k in (("IPW-CRC", "ipw_geoA_e20"), ("i.i.d. CRC", "iid_geoA_e20"), ("LTT-GREG", "ltt_geoA_e20"))}
out["T4"] = T4
out["T4_typical_world_extra_downside_USD_ha_s5"] = typ

# ---------- T5: trial cost and value of feasibility-before-planting ----------
def trial_cost(Ncells, R, L, Nstd=STD_RATE_MT, fixed=v("OFE_fixed_USD"), pN=v("pN_US"), rev=rev_US):
    A = Ncells * CELL_HA
    fr = [MIN_RATE_MT / STD_RATE_MT + i * (1 - MIN_RATE_MT / STD_RATE_MT) / (R - 1) for i in range(R)]
    meanfr = sum(fr) / R
    dN = (1 - meanfr) * Nstd                # kg N/ha less than standard, averaged over trial area
    agr = A * (L * rev - dN * pN)           # yield loss (L averaged over trial area) minus fertilizer saved
    return {"area_ha": A, "mean_N_reduction": dN, "agronomic_net_USD": agr, "fixed_USD": fixed, "total_USD": agr + fixed}


rows = []
T5 = []
for Ncells in (112, 200, 300, 500, 1000):
    R = 5   # equally spaced rates from 20.4 to 97.3 kg N/ha: the mean cut does not depend on R
    for L in (0.0, 0.05, 0.10, 0.15):
        c = trial_cost(Ncells, R, L)
        T5.append({"cells": Ncells, "rates": R, "L": L, **c})
        rows.append([Ncells, f"{c['area_ha']:.1f}", f"{100*L:.0f}%", f"{c['mean_N_reduction']:.0f}", f"{c['agronomic_net_USD']:+,.0f}",
                     f"{c['total_USD']:+,.0f}"])
tables["T5_trial_cost"] = md_table(["Cells", "ha", "mean yield loss over trial area L", "mean N cut kg/ha",
                                    "agronomic net cost US$ (yield loss - N saved; negative = gain)", "total incl. US$750 fixed"], rows)
out["T5"] = T5

# value of the rule-out / feasibility check using the planning lookup (exact P_feas, design-only)
look = {(r["eps"], r["rates"], r["strata"], r["rho"], r["cells"]): r for r in PLAN["lookup"]}
rows = []
T6 = []
for (eps, R, S, rho, N) in [("0.20", 5, 1, "1/4", 100), ("0.20", 5, 3, "1/2", 100), ("0.20", 5, 4, "1/2", 200),
                            ("0.20", 5, 4, "1/4", 300), ("0.10", 5, 2, "1/2", 200), ("0.10", 5, 4, "1/2", 400),
                            ("0.10", 6, 4, "1/4", 1000), ("0.20", 3, 1, "1/2", 100)]:
    rec = look[(eps, R, S, rho, N)]
    pf = rec["P_feas"]
    c10 = trial_cost(N, R, 0.10)
    risk = max(c10["agronomic_net_USD"], 0.0)       # yield-risk scenario L = 10%, net of N saved, floored at 0
    lo = (1 - pf) * v("OFE_fixed_USD")
    hi = (1 - pf) * (P["OFE_fixed_USD"][2] + risk)
    T6.append({"eps": eps, "rates": R, "strata": S, "rho": rho, "cells": N, "ha": N * CELL_HA, "P_feas": pf,
               "P_full_r0.05": rec["P_full_r0.05"], "sunk_low_USD": lo, "sunk_high_USD": hi})
    rows.append([eps, R, S, rho, N, f"{N*CELL_HA:.0f}", f"{pf:.3f}", f"{rec['P_full_r0.05']:.3f}", f"{lo:,.0f}", f"{hi:,.0f}"])
tables["T6_value_of_ruleout"] = md_table(["eps", "rates", "strata", "rho", "cells", "ha", "P_feas (exact, design-only)", "P_full, r=0.05 (planning model)",
                                          "expected sunk cost, fixed $750 only", "expected sunk cost, $1,000 fixed + L=10% yield risk"], rows)
out["T6"] = T6

# break-even adoption area: trial cost / (P x saving per ha per season) -- uses next-season transport (NOT guaranteed)
rows = []
T7 = []
for cost in (750.0, 1500.0, 3000.0):
    for lab, kg, pcert in (("5.3 kg (controlled study mean)", 5.255, 1.0), ("13.6 kg (D1 useful, all-world mean)", 13.58, 1.0),
                           ("22.6 kg (synthetic surplus, optimistic)", 22.55, 1.0)):
        val = kg * pcert * v("pN_US")
        T7.append({"trial_cost": cost, "level": lab, "USD_ha": val, "breakeven_ha_seasons": cost / val})
        rows.append([f"{cost:,.0f}", lab, f"{val:.2f}", f"{cost/val:,.0f}"])
tables["T7_breakeven_area"] = md_table(["Trial cost US$", "Expected saving", "US$/ha/season", "ha-seasons of adoption to repay (transport NOT guaranteed)"], rows)
out["T7"] = T7

# ---------- T8: emissions per kg N ----------
def n2o_co2e(ef1, fg, ef4, fl, ef5, gwp):
    return (ef1 + fg * ef4 + fl * ef5) * 44 / 28 * gwp


uCO2 = v("urea_CO2_perN")
sets = {
    "IPCC dry (Montana dryland)": (n2o_co2e(0.005, 0.15, 0.005, 0.0, 0.011, 265), v("upstream_NA")),
    "IPCC aggregated default": (n2o_co2e(0.010, 0.11, 0.010, 0.24, 0.011, 265), v("upstream_NA")),
    "IPCC wet, synthetic N": (n2o_co2e(0.016, 0.15, 0.014, 0.24, 0.011, 265), v("upstream_NA")),
    "Australia NGA 2026 non-irrigated": (v("AU_NGA_nonirr"), v("upstream_OC")),
    "IPCC wet, lower ends (conservative crediting)": (n2o_co2e(0.013, 0.03, 0.011, 0.01, 0.000, 265), v("upstream_NA")),
    "IPCC dry, lower ends (conservative crediting)": (n2o_co2e(0.000, 0.03, 0.000, 0.0, 0.000, 265), v("upstream_NA")),
}
rows = []
T8 = {}
for lab, (n2o, up) in sets.items():
    onfarm = n2o + uCO2
    tot = onfarm + up
    T8[lab] = {"N2O_CO2e": n2o, "ureaCO2": uCO2, "onfarm": onfarm, "upstream": up, "total": tot,
               "N2O_CO2e_AR6": n2o * 273 / 265 if "NGA" not in lab else None}
    rows.append([lab, f"{n2o:.2f}", f"{uCO2:.2f}", f"{onfarm:.2f}", f"{up:.2f}", f"{tot:.2f}"])
tables["T8_ef_per_kgN"] = md_table(["Factor set", "N2O (direct+indirect) kg CO2e/kg N", "urea CO2", "on-farm total", "upstream (excl. captured CO2)",
                                    "cradle-to-field total"], rows)
out["T8"] = T8

rows = []
T9 = []
for lab, k in [levels[0], levels[2], levels[3], levels[5], levels[6]]:
    kg = PAPER[k][0]
    for fs in ("IPCC dry (Montana dryland)", "Australia NGA 2026 non-irrigated", "IPCC wet, synthetic N", "IPCC dry, lower ends (conservative crediting)"):
        f = T8[fs]
        t_onf, t_tot = kg * f["onfarm"] / 1000, kg * f["total"] / 1000
        n2o_only = kg * f["N2O_CO2e"] / 1000
        accu = n2o_only * 1000 * v("ACCU_AUD") / 1000
        T9.append({"level": lab, "kgN": kg, "factors": fs, "t_N2O_ha": n2o_only, "t_onfarm_ha": t_onf, "t_total_ha": t_tot,
                   "t_total_1000ha": t_tot * 1000, "N2O_credit_AUD_ha_at_ACCU": n2o_only * v("ACCU_AUD"),
                   "N2O_credit_USD_ha_at_VCM20": n2o_only * v("VCM_ag_USD"), "SCC_USD_ha_total": t_tot * v("SCC_USD"),
                   "leach_kgN_ha": kg * (0.24 if "wet" in fs else 0.0)})
        rows.append([lab, f"{kg:.1f}", fs, f"{n2o_only:.3f}", f"{t_onf:.3f}", f"{t_tot:.3f}", f"{t_tot*1000:,.0f}",
                     f"{n2o_only*v('ACCU_AUD'):.2f}", f"{n2o_only*v('VCM_ag_USD'):.2f}", f"{kg*(0.24 if 'wet' in fs else 0):.1f}"])
tables["T9_tco2e"] = md_table(["Savings level", "kg N/ha", "factors", "t CO2e/ha N2O only", "t/ha on-farm (N2O+urea CO2)", "t/ha incl. upstream",
                               "t CO2e per 1,000 ha (incl. upstream)", "A$/ha N2O at ACCU A$36.6", "US$/ha N2O at US$20", "kg N/ha leaching avoided"], rows)
out["T9"] = T9

# ---------- T10: scale-up (ILLUSTRATIVE) ----------
rows = []
T10 = []
for region, area, pN, cur, fs in (("Australia wheat", v("area_AU_wheat"), v("pN_AU"), "A$", "Australia NGA 2026 non-irrigated"),
                                  ("US winter wheat (harvested)", v("area_US_winter_harv"), v("pN_US"), "US$", "IPCC dry (Montana dryland)"),
                                  ("US winter wheat (harvested)", v("area_US_winter_harv"), v("pN_US"), "US$", "IPCC aggregated default")):
    for X in (0.01, 0.05, 0.10, 0.25):
        for kg in (5.255, 13.58, 22.55):
            A = area * X
            ktN = A * kg / 1e6
            money = A * kg * pN / 1e6
            kt_onf = A * kg * T8[fs]["onfarm"] / 1e9 * 1000 / 1000
            kt_tot = A * kg * T8[fs]["total"] / 1e6 / 1000
            T10.append({"region": region, "factors": fs, "X": X, "kgN": kg, "ha": A, "ktN": ktN, "money_M": money, "currency": cur,
                        "ktCO2e_onfarm": A * kg * T8[fs]["onfarm"] / 1e6, "ktCO2e_total": A * kg * T8[fs]["total"] / 1e6})
            rows.append([region, fs, f"{100*X:.0f}%", f"{kg:.1f}", f"{A/1e6:.2f}", f"{ktN:.2f}", f"{cur}{money:.1f} M",
                         f"{A*kg*T8[fs]['onfarm']/1e6:,.1f}", f"{A*kg*T8[fs]['total']/1e6:,.1f}"])
tables["T10_scaleup"] = md_table(["Region", "factors", "X% of area", "kg N/ha", "M ha", "kt N", "fertilizer value", "kt CO2e on-farm", "kt CO2e incl. upstream"], rows)
out["T10"] = T10
out["context"] = {"AU_wheat_N_kt_at_45kg": v("area_AU_wheat") * 45 / 1e6, "US_ww_N_kt": 12.63e6 * 0.82 * v("Nrate_US_ww") / 1e6}

# ---------- T11: known-truth synthetic net value (SYN ledger) ----------
# cut share (SYN-*-e20-cut), share of cuts losing > delta vs own std-rate yield (SYN-*-e20-lossgt), N saved (SYN-*-e20-N)
SYN = {"Surplus": (0.5904, 0.2430, 22.55), "Heterogeneous": (0.4667, 0.4343, 15.85), "N-limited (negative control)": (0.1047, 0.9713, 1.848)}
rows = []
T11 = []
for lab, (cut, lg, kg) in SYN.items():
    nval = kg * v("pN_US")
    loss_lb = cut * lg * DELTA_SHARE * rev_US       # every >delta cut loses exactly delta: a LOWER bound on that loss
    be_size = nval / (cut * lg * rev_US)            # mean loss (share of yield) of >delta cuts at which net = 0
    T11.append({"scenario": lab, "cut_share": cut, "lossgt_share": lg, "kgN": kg, "N_value_USD_ha": nval,
                "loss_lower_bound_USD_ha": loss_lb, "net_upper_bound_USD_ha": nval - loss_lb, "breakeven_mean_loss_of_bad_cuts": be_size})
    rows.append([lab, f"{100*cut:.0f}%", f"{100*lg:.0f}%", f"{kg:.1f}", f"{nval:.2f}", f">= {loss_lb:.2f}", f"<= {nval-loss_lb:+.2f}", f"{100*be_size:.0f}%"])
tables["T11_synthetic_net"] = md_table(["Synthetic scenario (eps=0.20)", "cells cut", "cuts losing > delta", "kg N/ha", "N value US$/ha",
                                        "yield loss US$/ha (>delta cuts at exactly delta)", "net US$/ha", "mean loss of >delta cuts that wipes out the N value"], rows)
out["T11"] = T11

(OUTD / "ECON_ENV.json").write_text(json.dumps(out, indent=1, default=str), encoding="utf-8")
for k, t in tables.items():
    (OUTD / f"tables_{k}.md").write_text(t, encoding="utf-8")
print(json.dumps({"rev": out["revenue"], "typ": typ, "context": out["context"],
                  "T8": {k: round(x["total"], 2) for k, x in T8.items()}}, indent=1))
for k, t in tables.items():
    print("##", k)
    print(t)
# [N-PACT code release] path edits only, each marked [release]; no algorithm, seed, threshold or formula changed.
