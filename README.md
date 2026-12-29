# Immortal Time Bias in Survival Analysis

> The drug does nothing. The Kaplan-Meier curves separate dramatically and the hazard ratio is 0.26. Everyone in the treated group had to survive long enough to be treated.

## Demo Output

![Demo](figures/demo.png)

Produced from simulated cohorts by `demo.py`: survival curves for a treatment with no effect, estimated hazard ratios from three analyses across treatment timings, and the same comparison for a treatment that genuinely works.

## Why This Exists

In observational data, treatment usually starts some time after enrolment. Splitting the cohort into "ever treated" and "never treated" and following both from enrolment assigns the treated group a stretch of time in which they could not possibly have died — had they died, they would never have been treated, and would have been counted as a control. That time is immortal, and it is credited to the drug. It has produced famous, wrong results about statins, inhaled corticosteroids and transplant survival. Here the truth is known by construction.

## How It Works

| Function | What it does |
|----------|--------------|
| `simulate_cohort` | Death hazard steps at the moment treatment begins; exponentials are memoryless, so the switch is exact |
| `naive_hazard_ratio` | Ever-treated vs never-treated, counted from time 0 — the mistake |
| `landmark_hazard_ratio` | Classify by treatment status at a fixed landmark, drop earlier deaths, follow from there |
| `time_dependent_hazard_ratio` | Treatment as time-varying exposure; for exponential hazards the MLE is the ratio of deaths per person-time in each state |
| `kaplan_meier` | Product-limit survival estimator |

## Results

4,000 subjects, 200 simulations per setting, five years of follow-up.

A treatment with **no effect at all** (true HR = 1.00):

| Mean time to treatment | naive | landmark at 1 y | time-dependent |
|------------------------|-------|-----------------|----------------|
| 10 years  | 0.440 | 1.006 | 1.004 |
| 4 years   | 0.361 | 0.999 | 1.003 |
| 2 years   | 0.261 | 0.994 | 0.998 |
| 1 year    | 0.160 | 1.007 | 1.001 |
| 0.5 years | 0.095 | 1.002 | 1.007 |

The naive analysis reports a 90% reduction in hazard for a drug that does nothing. And it gets *worse* the sooner treatment starts — a quick-acting-looking drug produces a bigger artefact, because more of the cohort ends up in the treated group with immortal time behind them.

A treatment that genuinely cuts the hazard by 30% (true HR = 0.70):

| Mean time to treatment | naive | landmark at 1 y | time-dependent |
|------------------------|-------|-----------------|----------------|
| 10 years  | 0.326 | 0.738 | 0.702 |
| 4 years   | 0.266 | 0.782 | 0.701 |
| 2 years   | 0.191 | 0.827 | 0.701 |
| 1 year    | 0.116 | 0.883 | 0.704 |
| 0.5 years | 0.069 | 0.938 | 0.702 |

The time-dependent analysis recovers 0.70 to three decimals in every scenario. The landmark analysis removes the immortal time but introduces a bias of its own, towards the null — anyone treated *after* the landmark is counted as a control for the rest of follow-up, and the faster treatment starts, the more contaminated that control group is. At a mean time to treatment of six months, the landmark analysis reports 0.94 for a real effect of 0.70.

## When NOT to Use This

- **Randomised trials with treatment from baseline.** No immortal time exists; intention-to-treat is fine.
- **Landmark analysis with a badly chosen landmark.** The table above is the warning. Pick it from the treatment-timing distribution, report how many subjects were excluded, and show sensitivity to the choice.
- **Time-dependent Cox as a cure-all.** It fixes immortal time, not confounding by indication. Sicker patients get treated sooner, and no survival analysis repairs that on its own.
- **This exponential model, for real data.** Hazards are not constant and treatment effects are not instantaneous. Use `lifelines` or `survival` with proper time-varying covariates.

## The Uncomfortable Truth

Immortal time bias always points the same way: it makes treatment look beneficial. It is not noise that averages out across studies, and it cannot be detected by looking at the Kaplan-Meier plot, because the plot looks exactly like a drug that works — a clean, early, sustained separation. The only way to see it is to ask when the exposure started, and that question is usually answered in one line of a methods section, if at all.

## Further Reading

- Anderson J. R., Cain K. C. & Gelber R. D. "Analysis of survival by tumor response." Journal of Clinical Oncology (1983).
- Suissa S. "Effectiveness of inhaled corticosteroids in chronic obstructive pulmonary disease: immortal time bias in observational studies." American Journal of Respiratory and Critical Care Medicine (2003).
- Suissa S. "Immortal time bias in pharmacoepidemiology." American Journal of Epidemiology (2008).
- Lévesque L. E., Hanley J. A., Kezouh A. & Suissa S. "Problem of immortal time bias in cohort studies: example using statins for preventing progression of diabetes." BMJ (2010).
- Hernán M. A., Sauer B. C., Hernández-Díaz S., Platt R. & Shrier I. "Specifying a target trial prevents immortal time bias and other self-inflicted injuries in observational analyses." Journal of Clinical Epidemiology (2016).
