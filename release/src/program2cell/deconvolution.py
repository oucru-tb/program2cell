"""Program deconvolution on any fractions: the frozen PALM pipeline, freeze v5 (docs/method.md).

    fractions (PALM, PALM-lite or any external method)
      -> posterior reallocation (core.realloc.reallocate)
      -> calibration on reference donors (core.calibrate)
      -> calibrated activity with conformal intervals, treatment effects with intervals and calls

How fraction error enters the intervals depends on what the fraction source provides:
  fraction draws (PALM posterior)        calibration with the true fractions; the spread over draws is added
  a fraction function (PALM-lite, NNLS)  calibration with the engine's own fractions on the calibration bulks
  neither (an external point estimate)   calibration with PALM-lite fractions as a proxy for the error
"""
from dataclasses import dataclass, field
import numpy as np

from .core.realloc import reallocate, em_fractions
from .core.calibrate import Calibrator


@dataclass
class DeconvolutionResult:
    fractions: np.ndarray                 # (N, C) read fractions on the modelled genes
    activity: np.ndarray                  # (N, C, P) calibrated program activity
    activity_interval: tuple              # (lo, hi), each (N, C, P)
    raw_activity: np.ndarray              # (N, C, P) reallocated activity before calibration
    effects: np.ndarray = None            # (C, P) treated minus control
    effects_interval: tuple = None
    calls: np.ndarray = None              # (C, P) bool: interval excludes 0
    robustness: np.ndarray = None         # (C, P) robustness value to unmeasured confounding (causal.py)
    decomposition: dict = None            # intrinsic / composition split of bulk program effects (causal.py)
    cell_types: list = None
    programs: list = None
    info: dict = field(default_factory=dict)

    def table(self, what="effects"):
        """Long table of effects (with interval and call) or of activity (sample, cell type, program)."""
        import pandas as pd
        if what == "effects":
            if self.effects is None:
                raise ValueError("no treatment was given")
            lo, hi = self.effects_interval
            C, P = self.effects.shape
            tab = pd.DataFrame(dict(cell_type=np.repeat(self.cell_types, P), program=np.tile(self.programs, C),
                                    effect=self.effects.ravel(), lo=lo.ravel(), hi=hi.ravel(),
                                    called=self.calls.ravel()))
            if self.robustness is not None:
                tab["robustness"] = self.robustness.ravel()
            if self.decomposition is not None:
                tab["intrinsic"] = self.decomposition["I"].ravel()
                tab["composition"] = self.decomposition["K"].ravel()
            return tab
        lo, hi = self.activity_interval
        N, C, P = self.activity.shape
        return pd.DataFrame(dict(sample=np.repeat(np.arange(N), C * P), cell_type=np.tile(np.repeat(self.cell_types, P), N),
                                 program=np.tile(self.programs, N * C), activity=self.activity.ravel(),
                                 lo=lo.ravel(), hi=hi.ravel()))


ESTIMATORS = ("v5", "diff", "ols", "ipw", "aipw")


def program_deconvolution(inputs, calibration, fractions=None, fraction_draws=None, engine=None, frac_fn=None,
                          treatment=None, effect_interval="lk", own=True, level=0.9, n_draws=50, seed=0,
                          covariates=None, groups=None, estimator="v5", decompose=False, n_sim=10,
                          calls="interval", fdr=0.10, **fit_kw):
    """Per-sample per-cell-type program activity and treatment effects from bulk counts and fractions.

    inputs: prepared inputs (program2cell.prepare_inputs): Y, B, Gmat, cell_types, programs, T.
    calibration: a CalibrationSet on the same genes, cell types and programs
        (core.calibrate.calibration_from_table or build_calibration_set; reference donors only, none of
        them in the bulk).
    Fractions, one of:
        fractions (N, C)        read fractions on the modelled genes from any method (cell fractions must be
                                converted first; see compare.methods.to_modelled_read_fractions)
        fraction_draws (S,N,C)  posterior draws (e.g. a PALM fit)
        engine="palm"           fit PALM (run_palm_fast, joint NB) on `inputs`; extra keywords go to it
        engine="lite"           PALM-lite (multinomial EM)
    frac_fn(Y, B) -> pi: the method itself, if it can be rerun; then its error is calibrated directly.
    treatment: (N,) 0/1; default inputs.T. effect_interval: one of Calibrator.INTERVALS.
    covariates (N, k) and groups (N,) (donor or pair ids of paired / repeated samples) are adjusted for.

    estimator:
      "v5" (default; the frozen method, docs/method.md): per program, each cell type's
          effect comes from unmixing (core.unmix: how the bulk effect varies with the fractions across samples,
          with intervals that carry the shrinkage bias and the treatment's response outside the programs) or
          from calibrated reallocation, whichever has the narrower simulation-calibrated interval in a design
          check of n_sim cohorts simulated with this study's design; a type whose unmixed effect falls outside
          its calibrated interval keeps the calibrated result. The calibrated interval is widened to the
          simulated absolute leakage error of cohorts whose planted effects are no larger than this study's
          (size-matched), plus this study's contrast noise.
      "diff" (randomised; fast, seconds), "ols" (covariates and / or groups), "ipw", "aipw" (program2cell.causal):
          calibrated reallocation alone, no unmixing. Effects can leak between cell types under a strong
          shared response.
    decompose=True also splits each bulk program effect into intrinsic and composition parts per cell type.
    calls: "interval" (default) calls a pair whose interval excludes 0; "bh" (strict mode) calls by
    Benjamini-Hochberg over the study's pairs at `fdr`, with p = 2 Phi(-|effect| / s) and s = interval
    half-width / normal level quantile; q-values in out.info["qvalues"].
    """
    if calls not in ("interval", "bh"):
        raise ValueError("calls must be 'interval' or 'bh'")
    if estimator not in ESTIMATORS:
        raise ValueError("estimator must be one of %s" % (ESTIMATORS,))
    if calls == "bh":
        out = program_deconvolution(inputs, calibration, fractions, fraction_draws, engine, frac_fn, treatment,
                                    effect_interval, own, level, n_draws, seed, covariates, groups, estimator,
                                    decompose, n_sim, **fit_kw)
        if out.effects is not None:
            from scipy.stats import norm
            from .associate import _bh
            e, (lo, hi) = np.asarray(out.effects, float), out.effects_interval
            s = np.clip((np.asarray(hi) - np.asarray(lo)) / (2 * norm.ppf(0.5 + level / 2)), 1e-12, None)
            qv = _bh(2 * norm.sf(np.abs(e) / s).ravel()).reshape(e.shape)
            out.calls = qv <= fdr
            out.info.update(calls="bh", fdr=fdr, qvalues=qv.tolist())
        return out
    Y, B, G = inputs.Y, inputs.B, inputs.Gmat
    info = {}
    if engine == "palm":
        from .bayes.twostage import run_palm_fast
        kw = dict(likelihood="nb", activity="common", use_m=False)
        kw.update(fit_kw)
        res = run_palm_fast(inputs, **kw)
        z = np.asarray(res.draws["pi"])
        fraction_draws = z[np.linspace(0, len(z) - 1, min(n_draws, len(z))).astype(int)]
        info["engine"] = "palm (run_palm_fast, %s)" % kw
    elif engine == "lite":
        fractions, frac_fn = em_fractions(Y, B), em_fractions
        info["engine"] = "lite (multinomial EM)"
    elif engine is not None:
        raise ValueError("engine must be 'palm', 'lite' or None")
    if fraction_draws is not None:
        fraction_draws = np.asarray(fraction_draws, float)
        fractions = np.median(fraction_draws, 0) if fractions is None else fractions
    if fractions is None:
        raise ValueError("give fractions, fraction_draws or an engine")
    fractions = np.asarray(fractions, float)

    if fraction_draws is not None:
        mode, cal_fn = "true fractions + posterior draws", None
    elif frac_fn is not None:
        mode, cal_fn = "engine's own fractions", frac_fn
    else:
        mode, cal_fn = "PALM-lite proxy for fraction error", em_fractions
    info.update(calibration=mode, n_calibration=len(calibration), effect_interval=effect_interval)

    raw = reallocate(Y, fractions, B, G)
    raw_draws = reallocate(Y, fraction_draws, B, G) if fraction_draws is not None else None
    cal = Calibrator.from_set(calibration, frac_fn=cal_fn, own=own, level=level, seed=seed)
    act, act_iv = cal.activity(raw, raw_draws)
    out = DeconvolutionResult(fractions=fractions, activity=act, activity_interval=act_iv, raw_activity=raw,
                              cell_types=list(inputs.cell_types), programs=list(inputs.programs), info=info)
    T = inputs.T if treatment is None else treatment
    if T is not None and len(np.unique(np.asarray(T))) == 2:
        from . import causal
        # calibrated reallocation (and the v5 calibrated route): 'diff', or 'ols' with covariates / groups
        lin = estimator
        if estimator == "v5":
            lin = "ols" if (covariates is not None or groups is not None) else "diff"
        elif estimator == "diff" and (covariates is not None or groups is not None):
            lin = "ols"
        w = causal.estimator_weights(T, covariates, groups, lin)
        eff, iv, parts = cal.effects(raw, dh_draws=raw_draws, interval=effect_interval, weights=w)
        if estimator == "v5":
            eff, iv = _v5_effects(out, inputs, calibration, fractions, fraction_draws, raw, raw_draws, T,
                                  covariates, groups, level, seed, n_sim, eff, iv)
        out.effects, out.effects_interval = eff, iv
        out.calls = (iv[0] > 0) | (iv[1] < 0)
        out.robustness = causal.robustness_value(eff, iv[0], iv[1], causal.degrees_of_freedom(T, covariates, groups),
                                                 level=level)
        out.info["effect_variance_parts"] = {k: float(np.mean(v)) for k, v in parts.items()}
        out.info["estimator"] = estimator if estimator == "v5" else lin
        if decompose:
            out.decomposition = causal.decompose(fractions, act, B, G, T, covariates, groups, lin,
                                                 level=level, fraction_draws=fraction_draws, seed=seed)
    return out


def _v5_effects(out, inputs, calibration, fractions, fraction_draws, raw, raw_draws, T, X, groups, level, seed,
                n_sim, eff_cal, iv_cal):
    """Freeze v5 per (cell type, program): the unmixed or the calibrated effect, whichever route has the
    narrower simulation-calibrated interval (per program), with the per-type guard.
    Unmixed route: core.unmix.unmix_effects with the prediction-error variance and the off-program response
    (misfit) in the standard error; interval effect +- t_{units-1} se.
    Calibrated route: the calibrated interval half-width h, widened to the simulated absolute leakage error of
    rescaled reallocation per type and program plus this study's contrast noise in quadrature (design check);
    the reported interval uses the error quantile of the simulated cohorts whose planted effects are no larger
    than this study's (size-matched)."""
    from scipy.stats import t as tdist
    from .core import unmix as um
    B, G = inputs.B, inputs.Gmat
    T = np.asarray(T)
    A = um.leakage_operator(fractions, B, G, diagonal=False)
    dd = Ad = zd = None
    if fraction_draws is not None:
        zd = np.asarray(fraction_draws)[np.linspace(0, len(fraction_draws) - 1, min(10, len(fraction_draws))).astype(int)]
        dd = np.asarray(raw_draws)[np.linspace(0, len(raw_draws) - 1, len(zd)).astype(int)]
        Ad = np.stack([um.leakage_operator(z, B, G, diagonal=False) for z in zd])
    r = um.unmix_effects(raw, A, T, X, groups, level=level, dhat_draws=dd, A_draws=Ad, pi=fractions, B=B, G=G,
                         pi_draws=zd, seed=seed, pev=True, misfit_tau="auto", Y=inputs.Y)
    chk = um.design_check(calibration, fractions, T, X, groups, n_sim=n_sim, level=level, seed=seed,
                          effect_hint=eff_cal, offprog_sd=r["tau"])
    q = tdist.ppf(0.5 + level / 2, max(r["n_units"] - 1, 1))
    C, P = r["effects"].shape
    eff_u, se_u = r["effects"], r["se"]
    hw_u = q * se_u
    lo_u, hi_u = eff_u - hw_u, eff_u + hw_u
    # conditioning of the unmixing design per program: the leakage maps stacked over samples
    cond = [float(np.linalg.cond(A[:, :, p, :, p].reshape(-1, C))) for p in range(P)]
    # calibrated route: widen to the simulated absolute leakage error per type, plus this study's noise
    h = (iv_cal[1] - iv_cal[0]) / 2
    se_r = np.abs(chk["slope"])[None] * um.contrast_se(raw, T, np.random.default_rng(seed), groups=groups)
    h_sim = np.sqrt(chk["q_abs_realloc_cp"] ** 2 + (q * se_r) ** 2)
    h_report = np.maximum(h, np.sqrt(chk["q_abs_sized_cp"] ** 2 + (q * se_r) ** 2))
    h = np.maximum(h, h_sim)
    # route per program: the narrower interval (routing uses the freeze v2 width h); per-type guard: a type
    # whose unmixed effect falls outside its calibrated interval keeps the calibrated result (unmixing failed
    # for it, e.g. Kang NK NF-kB unmixed -1.34 [-1.96, -0.73], truth +0.15, calibrated [-0.49, 0.72])
    use = np.broadcast_to((hw_u.mean(0) < h.mean(0))[None], (C, P))
    ok = np.abs(eff_u - eff_cal) <= h
    guard = use & ~ok
    use = use & ok
    eff = np.where(use, eff_u, eff_cal)
    iv = (np.where(use, lo_u, eff_cal - h_report), np.where(use, hi_u, eff_cal + h_report))
    out.info["unmix"] = dict(programs=[p for p, u in zip(inputs.programs, use.any(0)) if u], pairs=use.tolist(),
                             rmse_unmix=chk["rmse_unmix"].tolist(), rmse_realloc=chk["rmse_realloc"].tolist(),
                             z_q=chk["z_q"], shrinkage=r["lam"][:, 1].tolist(), tau=r["tau"],
                             misfit_sd=None if r["misfit_sd"] is None else r["misfit_sd"].tolist(),
                             guard=guard.tolist(), condition=cond)
    return eff, iv
