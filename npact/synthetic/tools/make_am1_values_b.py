r"""VERSION make_am1_values_b (Literature, drafts2; a failed on the scenario label ALL before writing anything). Build paper/drafts2/am1_values.tex (\claimval lines, prefix SYA-) and
paper/drafts2/SYA_IDS.md from the logged Amendment-1 outputs:
  final/amend1/TABLE_SIZE5.csv (A1.1), final/amend1/TABLE_CMP.csv (A1.2), final/amend1/TABLE_SKILL.csv (A1.3),
  final/amend1/run/COMPARE_official_vs_cleanroom.json, final/amend1/cmp_final/COMPARE_CMP.json,
  final/amend1/cmp_small/COMPARE_CMP.json (clean-room row counts).
Every printed value is computed here; nothing is typed except labels. Each input's sha256 is asserted against a row of
logs/SYNTH_LOG.md. Ids are asserted disjoint from paper/syn_values.tex and from claims_values.tex (integrate2 main tree);
N-PACT values that also exist as SYN- ids are asserted to print the same.
Usage: python -I make_am1_values_b.py      (refuses to overwrite its outputs)"""
import csv, gzip, hashlib, json, math, pathlib, re, sys

sys.stdout.reconfigure(encoding="utf-8")
ROOT = pathlib.Path(__file__).resolve().parents[3] / "data" / "synthetic"   # [release] frozen inputs (was the benchmark root)
A = ROOT / "final" / "amend1"
OUTD = pathlib.Path(sys.argv[1]); OUTD.mkdir(parents=True, exist_ok=True)   # [release] output folder = argument 1
OUT_TEX, OUT_MD = OUTD / "am1_values.tex", OUTD / "SYA_IDS.md"
LOG = gzip.open(ROOT / "logs" / "SYNTH_LOG.md.gz", "rt", encoding="utf-8").read()   # [release] the log is shipped gzip-compressed
assert not OUT_TEX.exists() and not OUT_MD.exists(), "refusing to overwrite"

INPUTS = {"size": A / "TABLE_SIZE5.csv", "cmp": A / "TABLE_CMP.csv", "skill": A / "TABLE_SKILL.csv",
          "cr_a11": A / "run" / "COMPARE_official_vs_cleanroom.json", "cr_cmpf": A / "cmp_final" / "COMPARE_CMP.json",
          "cr_cmps": A / "cmp_small" / "COMPARE_CMP.json"}
SHA = {}
for k, p in INPUTS.items():
    h = hashlib.sha256(p.read_bytes()).hexdigest()
    rel = p.relative_to(ROOT).as_posix()
    assert f"| {rel} | {h} |" in LOG, f"input not logged with this sha: {rel} {h}"
    SHA[k] = h


def rd(p):
    with open(p, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


SIZE, CMP, SK = rd(INPUTS["size"]), rd(INPUTS["cmp"]), rd(INPUTS["skill"])
CR = {k: json.loads(INPUTS[k].read_text(encoding="utf-8")) for k in ("cr_a11", "cr_cmpf", "cr_cmps")}
rows = []   # (id, printed, source, raw, meaning)


def add(i, printed, src, raw, meaning):
    assert i.startswith("SYA-") and re.fullmatch(r"SYA-[A-Za-z0-9-]+", i), i
    assert all(i != r[0] for r in rows), "duplicate " + i
    rows.append((i, printed, src, raw, meaning))


def f1(v): return f"{v:.1f}"
def f3(v):
    s = f"{v:.3f}"
    return "$-$" + s[1:] if s.startswith("-") else s
def pct(v): return f"{100 * v:.0f}"
def th(n): return f"{int(n):,}".replace(",", "{,}")
def et(e): return "e10" if abs(float(e) - 0.10) < 1e-9 else "e20"
def num(x): return float(x)
def it(x): return int(float(x))


SRC_SZ, SRC_CMP, SRC_SK = "final/amend1/TABLE_SIZE5.csv", "final/amend1/TABLE_CMP.csv", "final/amend1/TABLE_SKILL.csv"
RS = {"surplus": "sur", "heterogeneous": "het", "limited": "lim"}
LV = {"high": "hi", "low": "lo"}

# ---------------- A1.1 field size (TABLE_SIZE5): 6 fields per scenario x level x size x eps
sizes = sorted({it(r["n"]) for r in SIZE})
assert sizes == [100, 150, 300, 600, 1200], sizes
assert len(SIZE) == 60 and all(it(r["fields"]) == 6 for r in SIZE)
add("SYA-n100", str(sizes[0]), SRC_SZ, sizes[0], "smallest field size of Amendment 1 (cells)")
add("SYA-n150", str(sizes[1]), SRC_SZ, sizes[1], "second field size of Amendment 1 (cells)")
nfs = {s: sum(it(r["fields"]) for r in SIZE if it(r["n"]) == s and et(r["eps"]) == "e10") for s in sizes}
assert len(set(nfs.values())) == 1
add("SYA-nfsize", str(nfs[100]), SRC_SZ, nfs[100], "fields per field size (3 scenarios x 2 levels x 6)")
nsmall = nfs[100] + nfs[150]
add("SYA-nsmall", str(nsmall), SRC_SZ, nsmall, "new small fields of A1.1 (100 and 150 cells)")
tot = {"empty": 0, "do": 0, "obs": 0, "noel": 0}
for s in sizes:
    for e in ("e10", "e20"):
        R = [r for r in SIZE if it(r["n"]) == s and et(r["eps"]) == e]
        assert len(R) == 6
        ne = sum(it(r["nonempty"]) for r in R); em = sum(it(r["empty"]) for r in R)
        do = sum(it(r["empty_design_only"]) for r in R); ob = sum(it(r["empty_observed_failures"]) for r in R)
        no = sum(it(r["empty_no_eligible"]) for r in R)
        assert ne + em == nfs[s] and do + ob + no == em
        lim = sum(it(r["empty"]) for r in R if r["response_scenario"] == "limited")
        add(f"SYA-size-n{s}-{e}-maps", str(ne), SRC_SZ, ne, f"{s} cells, {e}: fields with a non-empty N-PACT map (of 36)")
        add(f"SYA-size-n{s}-{e}-empty", str(em), SRC_SZ, em, f"{s} cells, {e}: empty maps")
        add(f"SYA-size-n{s}-{e}-do", str(do), SRC_SZ, do, f"{s} cells, {e}: empty maps with a design-only cause")
        add(f"SYA-size-n{s}-{e}-emplim", str(lim), SRC_SZ, lim, f"{s} cells, {e}: empty maps in limited fields")
        tot["empty"] += em; tot["do"] += do; tot["obs"] += ob; tot["noel"] += no
for k, m in (("empty", "empty maps"), ("do", "empty maps with a design-only cause (feasibility term alone > eps)"),
             ("obs", "empty maps caused by observed failures"), ("noel", "empty maps with no eligible cell")):
    add(f"SYA-size-all-{k}", str(tot[k]), SRC_SZ, tot[k], f"all five sizes and both eps: {m}")
nest = sum(it(r["fields"]) for r in SIZE)
add("SYA-size-nest", str(nest), SRC_SZ, nest, "field x eps N-PACT risk estimates over the five sizes")
nviol = sum(it(r["viol_3se"]) for r in SIZE)
add("SYA-size-nviol", str(nviol), SRC_SZ, nviol, "N-PACT estimates above eps by more than 3 s.e. (five sizes)")
for e in ("e10", "e20"):
    v = max(num(r["Rcert_max"]) for r in SIZE if et(r["eps"]) == e)
    add(f"SYA-size-{e}-Rmax", f3(v), SRC_SZ, v, f"largest N-PACT R_cert estimate over the five sizes, {e}")
    v = max(num(r["Rcert_max"]) for r in SIZE if et(r["eps"]) == e and it(r["n"]) in (100, 150))
    add(f"SYA-small-{e}-Rmax", f3(v), SRC_SZ, v, f"largest N-PACT R_cert estimate on the small fields, {e}")
for r in SIZE:
    if r["response_scenario"] == "surplus" and r["information_level"] == "high":
        s, e = it(r["n"]), et(r["eps"])
        add(f"SYA-sur-hi-n{s}-{e}-N", f1(num(r["N_saved_mean"])), SRC_SZ, num(r["N_saved_mean"]), f"surplus, high, {s} cells, {e}: mean N saved")
        if e == "e10":
            add(f"SYA-sur-hi-n{s}-orc", f1(num(r["oracle_saved_mean"])), SRC_SZ, num(r["oracle_saved_mean"]), f"surplus, high, {s} cells: known-truth reference saving")
orcs = [num(r["oracle_saved_mean"]) for r in SIZE if r["response_scenario"] == "surplus" and r["information_level"] == "high" and et(r["eps"]) == "e10"]
add("SYA-sur-hi-orcmin", f1(min(orcs)), SRC_SZ, min(orcs), "surplus, high: smallest reference over the five sizes")
add("SYA-sur-hi-orcmax", f1(max(orcs)), SRC_SZ, max(orcs), "surplus, high: largest reference over the five sizes")

# ---------------- A1.2 comparators (TABLE_CMP)
MK = {"NPACT": "npact", "IPWCRC": "ipw", "IIDCRC": "iid", "LTTGREG": "ltt"}
assert {r["method"] for r in CMP} == set(MK)


def sel(scope, m, sc, e, lev=None):
    out = [r for r in CMP if r["scope"] == scope and r["method"] == m and r["response_scenario"] == sc and et(r["eps"]) == e
           and (lev is None or r["information_level"] == lev)]
    return out


for m, mk in MK.items():
    for e in ("e10", "e20"):
        for sc, sk in list(RS.items()) + [("ALL", "all")]:
            R = sel("final", m, sc, e)
            if sc == "ALL":
                assert len(R) == 1 and R[0]["information_level"] == "ALL" and it(R[0]["fields"]) == 108
            else:
                assert len(R) == 2 and {r["information_level"] for r in R} == {"high", "low"} and all(it(r["fields"]) == 18 for r in R)
            nf = sum(it(r["fields"]) for r in R)
            maps = sum(it(r["nonempty"]) for r in R)
            N = sum(num(r["N_saved_mean"]) * it(r["fields"]) for r in R) / nf
            viol = sum(it(r["viol_3se"]) for r in R)
            rmax = max(num(r["Rcert_max"]) for r in R)
            w = f"final fields, {sc}, {m}, {e}"
            add(f"SYA-cmp-{mk}-{sk}-{e}-maps", str(maps), SRC_CMP, maps, f"{w}: non-empty maps (of {nf})")
            add(f"SYA-cmp-{mk}-{sk}-{e}-N", f1(N), SRC_CMP, N, f"{w}: mean N saved, kg N/ha (field-weighted)")
            add(f"SYA-cmp-{mk}-{sk}-{e}-viol", str(viol), SRC_CMP, viol, f"{w}: R_cert estimates above eps by > 3 s.e.")
            add(f"SYA-cmp-{mk}-{sk}-{e}-Rmax", f3(rmax), SRC_CMP, rmax, f"{w}: largest R_cert estimate")
            if sc == "ALL":
                ls = num(R[0]["loss_gt_delta_share"])
                add(f"SYA-cmp-{mk}-all-{e}-lossgt", pct(ls), SRC_CMP, ls, f"{w}: % of cut calibration cells whose true loss exceeds delta")
                if m != "NPACT":
                    more = it(R[0]["npact_less"])
                    add(f"SYA-cmp-{mk}-all-{e}-more", str(more), SRC_CMP, more, f"{w}: fields where the method saves more than N-PACT")
        if m == "IPWCRC":
            v = sum(it(r["viol_3se"]) for sc in ("surplus", "heterogeneous") for r in sel("final", m, sc, e))
            add(f"SYA-cmp-ipw-nonlim-{e}-viol", str(v), SRC_CMP, v, f"final fields, surplus + heterogeneous, IPW-CRC, {e}: estimates above eps by > 3 s.e.")
# alternatives' share of cut cells losing more than delta: range over the three alternatives
for e in ("e10", "e20"):
    v = [num(sel("final", m, "ALL", e)[0]["loss_gt_delta_share"]) for m in ("IPWCRC", "IIDCRC", "LTTGREG")]
    add(f"SYA-cmp-alt-{e}-lossgtmin", pct(min(v)), SRC_CMP, min(v), f"final, {e}: smallest % of cut cells losing > delta among the alternatives")
    add(f"SYA-cmp-alt-{e}-lossgtmax", pct(max(v)), SRC_CMP, max(v), f"final, {e}: largest % among the alternatives")
# small fields
for e in ("e10", "e20"):
    cf = {it(sel("small", m, "ALL", e)[0]["cand_check_failed"]) for m in ("IPWCRC", "IIDCRC", "LTTGREG")}
    assert len(cf) == 1, cf
    cf = cf.pop()
    add(f"SYA-cmps-{e}-candfail", str(cf), SRC_CMP, cf, f"small fields, {e}: fields where the alternatives' design-only candidate check fails")
    for m, mk in MK.items():
        R = sel("small", m, "ALL", e); assert len(R) == 1 and it(R[0]["fields"]) == 72
        add(f"SYA-cmps-{mk}-{e}-maps", str(it(R[0]["nonempty"])), SRC_CMP, it(R[0]["nonempty"]), f"small fields, {m}, {e}: non-empty maps (of 72)")
        add(f"SYA-cmps-{mk}-{e}-viol", str(it(R[0]["viol_3se"])), SRC_CMP, it(R[0]["viol_3se"]), f"small fields, {m}, {e}: estimates above eps by > 3 s.e.")
    v = max(num(sel("small", m, "ALL", e)[0]["Rcert_max"]) for m in ("IPWCRC", "IIDCRC", "LTTGREG"))
    add(f"SYA-cmps-alt-{e}-Rmax", f3(v), SRC_CMP, v, f"small fields, {e}: largest alternative R_cert estimate")
# clean-room row counts
c = CR["cr_a11"]; assert c["verdict"] == "MATCH" and c["rows_official"] == c["rows_cleanroom"] == c["rows_matched"]
assert all(v.get("rows_differing", 0) == 0 for v in c["columns"].values())
add("SYA-cr-a11-rows", str(c["rows_matched"]), "final/amend1/run/COMPARE_official_vs_cleanroom.json", c["rows_matched"], "A1.1 rows matched by the separately written scorer")
cf_, cs_ = CR["cr_cmpf"], CR["cr_cmps"]
for c in (cf_, cs_):
    assert c["verdict"] == "MATCH" and c["rows_official"] == c["rows_cleanroom"] == c["rows_matched"]
    assert all(v.get("rows_differing", 0) == 0 for v in c["columns"].values())
    assert c["by_method_mc_compared"]["IIDCRC"] == 0 and c["by_method_mc_compared"]["LTTGREG"] == 0
n = cf_["rows_matched"] + cs_["rows_matched"]
add("SYA-cr-cmp-rows", th(n), "final/amend1/cmp_{final,small}/COMPARE_CMP.json", n, "comparator field x eps x method rows matched (realized quantities)")
n = cf_["by_method_mc_compared"]["IPWCRC"] + cs_["by_method_mc_compared"]["IPWCRC"]
assert n == cf_["columns"]["R_cert_mc"]["rows_compared"] + cs_["columns"]["R_cert_mc"]["rows_compared"]
add("SYA-cr-ipw-rows", str(n), "final/amend1/cmp_{final,small}/COMPARE_CMP.json", n, "IPW-CRC rows whose re-draw R_cert estimate was recomputed and matched")

# ---------------- A1.3 predictive skill (TABLE_SKILL)
real = [r for r in SK if r["kind"] == "real_field_year"]
out = [r for r in SK if r["kind"] == "real_field_year_outside_A1_3_rule"]
assert len(real) == 5 and len(out) == 3
add("SYA-sk-nreal", str(len(real)), SRC_SK, len(real), "real field-years in the A1.3 set")
add("SYA-sk-nout", str(len(out)), SRC_SK, len(out), "real field-years outside the A1.3 rule (context)")
for r in real + out:
    k = r["name"].replace("_", "-")
    add(f"SYA-sk-{k}-name", r["name"].replace("_", " "), SRC_SK, r["name"], "real field-year name")
    add(f"SYA-sk-{k}-n", str(it(r["n_cells"])), SRC_SK, it(r["n_cells"]), f"{r['name']}: cells with an observed yield")
    add(f"SYA-sk-{k}-r2", f3(num(r["r2"])), SRC_SK, num(r["r2"]), f"{r['name']}: 5-fold CV R^2")
rr = [num(r["r2"]) for r in real]
add("SYA-sk-real-min", f3(min(rr)), SRC_SK, min(rr), "A1.3 set: lowest real R^2")
add("SYA-sk-real-max", f3(max(rr)), SRC_SK, max(rr), "A1.3 set: highest real R^2")
assert min(rr) == num([r for r in real if r["name"] == "henrys_2018"][0]["r2"])
summ = {(r["information_level"], r["size"]): r for r in SK if r["kind"] == "synthetic_summary"}
for lv, lk in LV.items():
    for s in [str(x) for x in sizes] + ["all"]:
        r = summ[(lv, s)]
        tag = f"n{s}" if s != "all" else "all"
        for q in ("mean", "min", "max"):
            v = num(r[f"r2_{q}"])
            add(f"SYA-sk-{lk}-{tag}-{q}", f3(v), SRC_SK, v, f"synthetic {lv}, size {s}: {q} R^2")
    add(f"SYA-sk-{lk}-nf", str(it(summ[(lv, "all")]["fields"])), SRC_SK, it(summ[(lv, "all")]["fields"]), f"synthetic {lv}: fields (all sizes)")
    means = [num(summ[(lv, str(s))]["r2_mean"]) for s in sizes]
    add(f"SYA-sk-{lk}-meanmin", f3(min(means)), SRC_SK, min(means), f"synthetic {lv}: smallest per-size mean R^2")
    add(f"SYA-sk-{lk}-meanmax", f3(max(means)), SRC_SK, max(means), f"synthetic {lv}: largest per-size mean R^2")
lomeans = [num(summ[("low", str(s))]["r2_mean"]) for s in sizes]
assert max(rr) < min(lomeans), "a real field-year is not below every low-level size mean"
lomin = num(summ[("low", "all")]["r2_min"])
nb = sum(1 for v in rr if v < lomin)
add("SYA-sk-nbelowlomin", str(nb), SRC_SK, nb, "A1.3 real field-years below the lowest low-level synthetic field")
# synthetic per-field cross-check of the summaries
fld = [r for r in SK if r["kind"] == "synthetic_field"]
assert len(fld) == 180
for lv in LV:
    v = [num(r["r2"]) for r in fld if r["information_level"] == lv]
    assert len(v) == 90 and abs(sum(v) / 90 - num(summ[(lv, "all")]["r2_mean"])) < 1e-6 and abs(min(v) - num(summ[(lv, "all")]["r2_min"])) < 1e-9

# ---------------- consistency with SYN- (same N-PACT run) and disjointness
SYN = dict(re.findall(r"\\claimval\{(SYN-[^{}]+)\}\{([^{}]*(?:\{[^{}]*\}[^{}]*)*)\}", pathlib.Path(sys.argv[2]).read_text(encoding="utf-8")))   # [release] syn_values.tex = argument 2
P = {r[0]: r[1] for r in rows}
pairs = [("SYA-cmp-npact-all-e10-maps", "SYN-all-e10-maps"), ("SYA-cmp-npact-all-e20-maps", "SYN-all-e20-maps"),
         ("SYA-cmp-npact-all-e10-N", "SYN-all-e10-N"), ("SYA-cmp-npact-all-e20-N", "SYN-all-e20-N"),
         ("SYA-cmp-npact-all-e10-Rmax", "SYN-all-e10-Rmax"), ("SYA-cmp-npact-all-e20-Rmax", "SYN-all-e20-Rmax")]
for sk in ("sur", "het", "lim"):
    for e in ("e10", "e20"):
        pairs += [(f"SYA-cmp-npact-{sk}-{e}-maps", f"SYN-{sk}-{e}-maps"), (f"SYA-cmp-npact-{sk}-{e}-N", f"SYN-{sk}-{e}-N")]
for a, b in pairs:
    assert P[a] == SYN[b], (a, P[a], b, SYN[b])
claims = gzip.open(ROOT.parents[0] / "posthoc" / "claims_values.tex.gz", "rt", encoding="utf-8").read()   # [release] main-text ledger (R7 copy)
cids = set(re.findall(r"\\claimval\{([^{}]+)\}", claims))
assert not (set(P) & set(SYN)) and not (set(P) & cids) and not any(c.startswith("SYA-") for c in cids | set(SYN))

# ---------------- write
lines = ["% am1_values.tex: values of Amendment 1 of the synthetic benchmark (post hoc); generated by make_am1_values_b.py; do not edit by hand",
         "% inputs (sha256): " + "; ".join(f"{INPUTS[k].relative_to(ROOT).as_posix()} {SHA[k][:16]}" for k in INPUTS)]
for i, p, s, raw, _ in rows:
    lines.append(f"\\claimval{{{i}}}{{{p}}}% SYA | {s} | {raw!r}" if isinstance(raw, float) else f"\\claimval{{{i}}}{{{p}}}% SYA | {s} | {raw}")
tex = "\n".join(lines) + "\n"
assert not any(ord(ch) < 32 and ch != "\n" for ch in tex)
OUT_TEX.write_text(tex, encoding="utf-8")
md = ["# SYA- ids (Amendment 1, post hoc; use as \\C{id}); printed value; meaning", "",
      f"Built by `_checks/make_am1_values_b.py` from the logged inputs (sha256 prefix): " + "; ".join(f"`{INPUTS[k].name}` {SHA[k][:16]}" for k in INPUTS), "",
      "| id | printed | meaning |", "|---|---|---|"]
md += [f"| {i} | {p} | {m} |" for i, p, _, _, m in rows]
OUT_MD.write_text("\n".join(md) + "\n", encoding="utf-8")
print("ids:", len(rows), "->", OUT_TEX.name, OUT_MD.name)
for i, p, *_ in rows:
    if any(t in i for t in ("-all-", "cr-", "sk-real", "sk-hi-all", "sk-lo-all", "candfail", "nsmall", "n100", "n150", "nbelow")):
        print(f"  {i} = {p}")
# [N-PACT code release] edited only where marked [release]: absolute paths replaced by repository-relative ones.
