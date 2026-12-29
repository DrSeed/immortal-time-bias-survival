"""Simulate a cohort where treatment starts during follow-up and compare three
analyses. Writes figures/demo.png and results/summary.csv."""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from immortal_time import (simulate_cohort, naive_hazard_ratio,
                           landmark_hazard_ratio,
                           time_dependent_hazard_ratio, kaplan_meier)

SEED = 61
N = 4000
N_SIM = 200
TREATMENT_RATES = [0.1, 0.25, 0.5, 1.0, 2.0]
TRUE_HRS = [1.0, 0.7]


def main():
    os.makedirs("figures", exist_ok=True)
    os.makedirs("results", exist_ok=True)
    rng = np.random.default_rng(SEED)

    rows = []
    for true_hr in TRUE_HRS:
        for rate in TREATMENT_RATES:
            naive, landmark, timedep = [], [], []
            for _ in range(N_SIM):
                cohort = simulate_cohort(rng, N, hazard_ratio=true_hr,
                                         treatment_rate=rate)
                naive.append(naive_hazard_ratio(cohort))
                landmark.append(landmark_hazard_ratio(cohort))
                timedep.append(time_dependent_hazard_ratio(cohort))
            rows.append(dict(true_hr=true_hr, treatment_rate=rate,
                             mean_time_to_treatment=1 / rate,
                             naive_hr=float(np.nanmean(naive)),
                             landmark_hr=float(np.nanmean(landmark)),
                             time_dependent_hr=float(np.nanmean(timedep))))
    df = pd.DataFrame(rows)
    df.to_csv("results/summary.csv", index=False)

    cohort = simulate_cohort(rng, N, hazard_ratio=1.0, treatment_rate=0.5)
    treated = cohort["ever_treated"] == 1

    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.6))

    ax = axes[0]
    for mask, label, colour in ((treated, "ever treated", "#4C72B0"),
                                (~treated, "never treated", "#C44E52")):
        t, s = kaplan_meier(cohort["time"][mask], cohort["event"][mask])
        ax.step(t, s, where="post", color=colour,
                label=f"{label} (n={int(mask.sum())})")
    ax.set_xlabel("Years from enrolment")
    ax.set_ylabel("Survival")
    ax.set_title("True hazard ratio: 1.00 (the drug does nothing)")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)

    ax = axes[1]
    sub = df[df.true_hr == 1.0]
    ax.plot(sub.mean_time_to_treatment, sub.naive_hr, "o-", color="#C44E52",
            label="ever-treated vs never-treated")
    ax.plot(sub.mean_time_to_treatment, sub.landmark_hr, "s-", color="#DD8452",
            label="landmark at 1 year")
    ax.plot(sub.mean_time_to_treatment, sub.time_dependent_hr, "^-",
            color="#4C72B0", label="time-dependent exposure")
    ax.axhline(1.0, color="k", ls="--", lw=1, label="truth")
    ax.set_xlabel("Mean time from enrolment to treatment (years)")
    ax.set_ylabel("Estimated hazard ratio")
    ax.set_title("A treatment with no effect")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)

    ax = axes[2]
    sub = df[df.true_hr == 0.7]
    x = np.arange(len(sub))
    width = 0.26
    ax.bar(x - width, sub.naive_hr, width, label="naive", color="#C44E52")
    ax.bar(x, sub.landmark_hr, width, label="landmark", color="#DD8452")
    ax.bar(x + width, sub.time_dependent_hr, width, label="time-dependent",
           color="#4C72B0")
    ax.axhline(0.7, color="k", ls="--", lw=1, label="truth (0.70)")
    ax.set_xticks(x, [f"{v:.1f} y" for v in sub.mean_time_to_treatment], fontsize=8)
    ax.set_xlabel("Mean time to treatment")
    ax.set_ylabel("Estimated hazard ratio")
    ax.set_title("A treatment that really works (HR 0.70)")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3, axis="y")

    fig.suptitle("Immortal time bias: being alive to be treated is not a treatment effect",
                 fontsize=13)
    fig.tight_layout()
    fig.savefig("figures/demo.png", dpi=130)

    print(df.to_string(index=False, float_format=lambda v: f"{v:.3f}"))


if __name__ == "__main__":
    main()
