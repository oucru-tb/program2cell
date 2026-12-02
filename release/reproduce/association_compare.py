"""Association section: pre-specified decision rule (docs/association_section_plan.md section 4) on held-out splits
50-59 (single_group.py outputs). Written before any split 50-59 result was inspected (2026-11-30).

Differences are PALM unmixing (palm_unmix) minus the standard workflow (instaprism: per-type activity, correlation
with z, p < 0.1). 90% intervals from a two-stage cluster bootstrap: splits, then (type, program) pairs within a split,
paired between the arms. Declared deviation from the plan: the plan says "splits, then patients"; the stored
outputs hold one PALM-unmixing fit per split, so patients cannot be resampled without refitting; pairs are resampled
instead.
  H1 fewer false associations: false-call-rate difference, upper CI < 0
  H2 ranking not lost: AUROC difference, lower CI > -0.05
  Absolute: PALM false-call rate and permutation false-call rate (target <= 0.1); PALM change-interval coverage
  (target 0.85). Secondary comparator: lab workflow (lab_gsva: InstaPrism -> GSVA -> Spearman -> BH 0.1).
Datasets: mcf_grad_ida, mcf_grad_tram (assembled), COMBAT COVID severity raw bulk (primary COMBAT arm; reported with
the McFarland datasets), and COMBAT real_self, sc as further rows. Pooled: the three primary rows.
Usage: python association_compare.py [SPLITS]   (default 50-59)
"""
import glob, json, os, sys
import numpy as np, pandas as pd

ROOT = os.environ.get("PROGRAM2CELL_DATA", os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # data, benchmarks/, results/
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "benchmarks", "dev", "single_group")
POS, NULL = 0.1, 0.03
ROWS = [("mcf_grad_ida", "assembled"), ("mcf_grad_tram", "assembled"), ("combat_covid", "real"),
        ("combat_covid", "real_self"), ("combat_covid", "sc")]
PRIMARY = ROWS[:3]
N_BOOT, SEED = int(os.environ.get("N_BOOT", 4000)), 0


def _auroc(score, pos):
    from program2cell.compare import known_answer as ka
    return float(ka._auroc(score, pos)) if pos.any() and (~pos).any() else np.nan


def load(ds, bulk, split):
    f = lambda m: os.path.join(OUT, "%s__s%d__%s__%s.npz" % (ds, split, bulk, m))
    if not all(os.path.exists(f(m)) for m in ("palm_unmix", "instaprism")):
        return None
    u, i = np.load(f("palm_unmix")), np.load(f("instaprism"))
    dtrue = u["true_change"].ravel()
    out = dict(dtrue=dtrue, u_calls=u["calls"].ravel().astype(bool), u_score=np.abs(u["change"]).ravel(),
               u_cov=((dtrue >= u["lo"].ravel()) & (dtrue <= u["hi"].ravel())),
               i_calls=i["calls"].ravel().astype(bool), i_score=np.abs(i["slope"]).ravel())
    if os.path.exists(f("lab_gsva")):
        l = np.load(f("lab_gsva"))
        out.update(l_calls=l["calls"].ravel().astype(bool), l_score=np.nan_to_num(np.abs(l["rho"])).ravel())
    js = lambda m: json.load(open(f(m)[:-4] + ".json"))
    out.update(u_perm=js("palm_unmix")["perm_fpr"], i_perm=js("instaprism")["perm_fpr"],
               l_perm=js("lab_gsva")["perm_fpr"] if os.path.exists(f("lab_gsva")) else np.nan)
    return out


def metrics(sp, arm):
    """Pooled over the given split dicts: false-call rate on nulls, power on positives, AUROC."""
    d = np.concatenate([s["dtrue"] for s in sp]); c = np.concatenate([s[arm + "_calls"] for s in sp])
    sc = np.concatenate([s[arm + "_score"] for s in sp])
    pos, nul = np.abs(d) >= POS, np.abs(d) < NULL
    keep = pos | nul
    return dict(fpr=c[nul].mean() if nul.any() else np.nan, power=c[pos].mean() if pos.any() else np.nan,
                auroc=_auroc(sc[keep], pos[keep]))


def resample(splits, rng):
    pick = rng.integers(0, len(splits), len(splits))
    out = []
    for k in pick:
        s = splits[k]
        idx = rng.integers(0, len(s["dtrue"]), len(s["dtrue"]))
        out.append({key: (v[idx] if isinstance(v, np.ndarray) and v.shape == s["dtrue"].shape else v) for key, v in s.items()})
    return out


def compare(groups, rng, other="i"):
    """groups: list of split lists (one per dataset row); differences u - other, pooled over rows."""
    def diff(gs):
        mu = [metrics(g, "u") for g in gs]; mo = [metrics(g, other) for g in gs]
        return np.array([np.nanmean([a[k] - b[k] for a, b in zip(mu, mo)]) for k in ("fpr", "power", "auroc")])
    obs = diff(groups)
    bt = np.array([diff([resample(g, rng) for g in groups]) for _ in range(N_BOOT)])
    return obs, np.nanpercentile(bt, 5, 0), np.nanpercentile(bt, 95, 0)


def main(splits):
    rng = np.random.default_rng(SEED)
    data, missing = {}, []
    for ds, bulk in ROWS:
        sp = []
        for s in splits:
            x = load(ds, bulk, s)
            (sp.append(x) if x is not None else missing.append("%s/%s s%d" % (ds, bulk, s)))
        if sp:
            data[(ds, bulk)] = sp
    print("Association section, held-out splits %d-%d (decision rule: association_section_plan.md section 4)" % (
        min(splits), max(splits)))
    if missing:
        print("MISSING (%d): %s" % (len(missing), ", ".join(missing)))
    print("\nper row: arm metrics (pooled over splits)")
    rows = []
    for key, sp in data.items():
        for arm, name in (("u", "PALM unmixing"), ("i", "standard (InstaPrism + correlation)"), ("l", "lab (GSVA + Spearman, BH)")):
            if not all(arm + "_calls" in x for x in sp):
                continue
            m = metrics(sp, arm)
            perm = np.nanmean([s[arm + "_perm"] for s in sp])
            cov = np.mean(np.concatenate([s["u_cov"] for s in sp])) if arm == "u" else np.nan
            rows.append(dict(dataset=key[0], bulk=key[1], arm=name, n_splits=len(sp), fpr=m["fpr"], perm_fpr=perm,
                             power=m["power"], auroc=m["auroc"], cov_change=cov))
    t = pd.DataFrame(rows)
    pd.set_option("display.width", 220)
    print(t.round(3).to_string(index=False))
    print("\ndecision (PALM unmixing minus standard workflow; 90% two-stage bootstrap: splits, then pairs)")
    res = []
    for key in [k for k in ROWS if k in data]:
        obs, lo, hi = compare([data[key]], rng)
        h1, h2 = hi[0] < 0, lo[2] > -0.05
        res.append((key, obs, lo, hi, h1, h2))
        print("  %-13s %-10s fpr %+.3f [%+.3f, %+.3f] H1 %s | auroc %+.3f [%+.3f, %+.3f] H2 %s | power %+.3f [%+.3f, %+.3f]%s" % (
            key[0], key[1], obs[0], lo[0], hi[0], "pass" if h1 else "FAIL", obs[2], lo[2], hi[2],
            "pass" if h2 else "FAIL", obs[1], lo[1], hi[1], "" if key in PRIMARY else "  (further row)"))
    prim = [data[k] for k in PRIMARY if k in data]
    if prim:
        obs, lo, hi = compare(prim, rng)
        print("  POOLED (%d primary rows) fpr %+.3f [%+.3f, %+.3f] H1 %s | auroc %+.3f [%+.3f, %+.3f] H2 %s | power %+.3f [%+.3f, %+.3f]" % (
            len(prim), obs[0], lo[0], hi[0], "pass" if hi[0] < 0 else "FAIL", obs[2], lo[2], hi[2],
            "pass" if lo[2] > -0.05 else "FAIL", obs[1], lo[1], hi[1]))
        prim_l = [[x for x in g if "l_calls" in x] for g in prim]
        obs, lo, hi = compare([g for g in prim_l if g], rng, other="l")
        print("  secondary: PALM unmixing minus lab workflow, pooled: fpr %+.3f [%+.3f, %+.3f] | auroc %+.3f [%+.3f, %+.3f] | power %+.3f [%+.3f, %+.3f]" % (
            obs[0], lo[0], hi[0], obs[2], lo[2], hi[2], obs[1], lo[1], hi[1]))
    n2 = [json.load(open(f)) for f in sorted(glob.glob(os.path.join(OUT, "mcf_grad_*__s5?__assembled__n2.json.txt")))]
    if n2:
        print("\nN2 (descriptive): null pairs' activity vs other types' true fractions, share p < 0.1 / median |r|")
        for ds in ("mcf_grad_ida", "mcf_grad_tram"):
            x = [o["n2"] for o in n2 if o["dataset"] == ds and o["split"] in splits]
            for m in ("palm", "instaprism"):
                if x:
                    print("  %-13s %-10s share_p10 %.3f  median|r| %.3f  (%d splits)" % (
                        ds, m, np.nanmean([o[m]["share_p10"] for o in x]), np.nanmean([o[m]["abs_r_median"] for o in x]), len(x)))
    return t


if __name__ == "__main__":
    import dev_bench as db
    main(db._splits(sys.argv[1]) if len(sys.argv) > 1 else list(range(50, 60)))
