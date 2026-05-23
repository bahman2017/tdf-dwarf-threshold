# Paper core results (concise)

**Purpose:** Single-page reference of the strongest **reproducible** numbers and mandatory caveats.  
**Sources:** `outputs/tables/*.csv`, pipeline reports (2026-05-22).  
**Tone:** Phenomenological, exploratory, non-independent where noted.

---

## 1. Samples

| Sample | N (compactness) | Notes |
|--------|----------------:|-------|
| McConnachie 2021 PUBLIC | ~83 | Primary discovery |
| LVDB dwarf-only | ~84 | 1724 LVDB rows → 84 after cluster/UCD/size cuts |
| Orbit subset | ~54 (McConnachie), fewer LVDB | MW satellite orbit table merge |

---

## 2. Primary result — dynamical compactness

**Model:** `velocity_dispersion_kms ~ log M_* + log R + log Q_τ,dyn`

| Catalog | ΔAIC (τ vs baseline) | Status |
|---------|---------------------:|--------|
| McConnachie | **−24.9** | strong |
| LVDB dwarf-only | **−41.6** | strong, **replication pass** |

**LOOCV R² (McConnachie):** baseline ≈ 0.20 → τ-augmented ≈ 0.24.

**Caveat (critical):** Q_τ,dyn is built from σ and R; target includes σ. This is **non-independent** internal coherence, not external validation.

---

## 3. Null tests & degeneracy

| Test | Result | Interpretation |
|------|--------|----------------|
| Shuffle τ labels | p_empirical ≈ **0** | Real τ alignment unlikely by chance |
| Random/permuted proxies | p < 0.05 vs real | Fake proxies weaker |
| Dimensional control **σ/R** | ΔAIC matches τ (~−24.9) | τ **not unique** vs compactness proxy |

---

## 4. Replication summary (selected)

| Criterion | McConnachie ΔAIC | LVDB dwarf-only | Outcome |
|-----------|-----------------:|----------------:|---------|
| Primary Q_τ,dyn compactness | −24.9 | −41.6 | **pass** |
| Q_τ,baryon compactness | +2.0 | +2.0 | fail |
| Q_τ,dyn mass–metallicity | −4.8 | +1.5 | fail (dwarf-only) |

Unfiltered LVDB compactness ΔAIC ≈ −78.7 (inflated vs dwarf-only −41.6) → **population purity matters**.

---

## 5. Per-galaxy τ reconstruction (descriptive)

| Metric | McConnachie (typical) |
|--------|----------------------|
| Median τ mass fraction | **~0.97** |
| τ-dominated (f_τ ≥ 0.90) | **~59 / 83** |
| Median M_τ/M_* | **~36** (heavy-tailed) |

**Caveat:** M_τ,eff = max(M_dyn,1/2 − M_*, 0) with shared σ, R → descriptive, not independent mass measurement.

---

## 6. Anomaly prediction (exploratory, in-sample)

Best τ logistic gains (ΔAIC vs structural baseline):

| Label | LVDB ΔAIC | McConnachie ΔAIC | τ AUC (approx.) |
|-------|----------:|-----------------:|----------------:|
| High σ | **−48.8** | **−44.3** | ~0.99 |
| High mass discrepancy | **−17.4** | **−19.3** | ~0.998 |
| Diffuse | −3.1 | −3.6 | ~0.995 |

Low-metallicity and ultra-faint: τ **does not** improve ΔAIC consistently.

Top-10 enrichment (τ-ranked vs random): up to **4×** for mass-discrepancy anomalies (LVDB).

**Caveat:** n ~ 80, correlated features, no external hold-out catalog.

---

## 7. Diversity analysis (secondary; circular)

| Metric | LVDB | McConnachie |
|--------|------|-------------|
| τ model R² on σ residual at fixed M* | **0.84** | **0.85** |
| ΔAIC vs intercept | **≈ −140** | **≈ −179** |
| Matched-pair Spearman \|Δτ\| vs \|Δσ\| | p ≈ **1.3×10⁻⁴** | p ≈ **7.7×10⁻³** |

**Caveat:** σ residuals and τ both σ-linked → **do not cite as independent proof** of τ diversity explanation.

---

## 8. Non-kinematic validation (chemistry)

| Test | LVDB | McConnachie |
|------|------|-------------|
| τ vs [Fe/H] residual ΔAIC | **+5.0** (worse) | −1.2 (marginal) |
| τ model R² on [Fe/H] residual | 0.01 | 0.14 |
| Matched-pair \|Δτ\| vs \|Δ[Fe/H]\| (Spearman p) | **3.7×10⁻⁵** | 0.35 (n.s.) |
| SFH (`star_formation_age_gyr`) | **skipped** | **skipped** |

**Conclusion for paper:** τ phenomenology is **primarily dynamical** in current data; chemical validation **not established**.

---

## 9. What to cite as the core claim

Replicated, exploratory improvement in **dynamical-compactness** regressions when adding log Q_τ,dyn, surviving shuffle nulls, in two dwarf catalogs — with explicit σ/R degeneracy and without metallicity confirmation.

---

## 10. Mandatory caveats (always pair with results)

1. τ proxies are **constructed** from classical observables (σ, R, M*, [Fe/H]).  
2. σ/R control matches primary τ gain on compactness.  
3. Mass-discrepancy and diversity τ fits are **partially tautological**.  
4. No lensing, CMB, or cluster tests.  
5. No spatial τ-map — effective one-point parameters only.  
6. SFH age column not available in processed pipeline tables.

---

*Numbers rounded from latest pipeline CSVs; re-run `scripts/run_pipeline.py` to refresh.*
