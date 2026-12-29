"""Immortal time bias: the survival benefit you get for surviving.

If treatment starts some time after enrolment, then everyone in the "treated"
group was alive long enough to be treated. Comparing them with the untreated
from enrolment credits that guaranteed survival to the drug. The effect can be
large enough to make a useless treatment look life-saving.
"""
import numpy as np


def simulate_cohort(rng, n=4000, baseline_rate=0.25, hazard_ratio=1.0,
                    treatment_rate=0.5, max_followup=5.0):
    """Everyone is followed from time 0.

    Each subject has a time at which they would start treatment (exponential,
    rate `treatment_rate`) — but only actually starts it if still alive and in
    follow-up then. The death hazard is `baseline_rate`, multiplied by
    `hazard_ratio` from the moment treatment starts.

    Returns arrays: time (death or censoring), event, treat_time (inf if never
    treated), ever_treated.
    """
    t_rx = rng.exponential(1 / treatment_rate, size=n)

    # Survival under a hazard that steps at t_rx. Draw the pre-treatment part
    # first; if death would come after t_rx, redraw the remainder under the
    # treated hazard (exponentials are memoryless, so this is exact).
    t_death = rng.exponential(1 / baseline_rate, size=n)
    switched = t_death > t_rx
    t_death[switched] = t_rx[switched] + rng.exponential(
        1 / (baseline_rate * hazard_ratio), size=int(switched.sum()))

    time = np.minimum(t_death, max_followup)
    event = (t_death <= max_followup).astype(int)
    treat_time = np.where(t_rx < time, t_rx, np.inf)
    return dict(time=time, event=event, treat_time=treat_time,
                ever_treated=np.isfinite(treat_time).astype(int))


def naive_hazard_ratio(cohort):
    """'Ever treated' vs 'never treated', counted from time 0.

    This is the mistake: person-time before treatment started is credited to
    the treated group, and during that time those people could not die without
    leaving the group.
    """
    treated = cohort["ever_treated"] == 1
    return _rate_ratio(cohort["time"][treated].sum(), cohort["event"][treated].sum(),
                       cohort["time"][~treated].sum(), cohort["event"][~treated].sum())


def landmark_hazard_ratio(cohort, landmark=1.0):
    """Classify by treatment status at a fixed landmark, drop anyone who died
    or was censored before it, and follow from there."""
    alive = cohort["time"] > landmark
    treated = (cohort["treat_time"] <= landmark) & alive
    control = (cohort["treat_time"] > landmark) & alive
    time = cohort["time"] - landmark
    return _rate_ratio(time[treated].sum(), cohort["event"][treated].sum(),
                       time[control].sum(), cohort["event"][control].sum())


def time_dependent_hazard_ratio(cohort):
    """Treatment as a time-varying exposure: each person contributes untreated
    person-time before `treat_time` and treated person-time after it.

    For exponential hazards the maximum-likelihood hazard ratio is just the
    ratio of (deaths / person-time) in the two states.
    """
    time, event, t_rx = cohort["time"], cohort["event"], cohort["treat_time"]
    treated_time = np.maximum(time - np.minimum(t_rx, time), 0.0).sum()
    untreated_time = np.minimum(t_rx, time).sum()
    died_treated = int(((event == 1) & (t_rx < time)).sum())
    died_untreated = int(((event == 1) & ~(t_rx < time)).sum())
    return _rate_ratio(treated_time, died_treated, untreated_time, died_untreated)


def _rate_ratio(time_a, events_a, time_b, events_b):
    if time_a <= 0 or time_b <= 0 or events_b == 0:
        return np.nan
    return float((events_a / time_a) / (events_b / time_b))


def kaplan_meier(time, event):
    """Product-limit estimator. Returns (times, survival)."""
    order = np.argsort(time, kind="mergesort")
    t, e = np.asarray(time)[order], np.asarray(event)[order]
    times, surv, at_risk, s = [0.0], [1.0], len(t), 1.0
    i = 0
    while i < len(t):
        j = i
        while j < len(t) and t[j] == t[i]:
            j += 1
        deaths = int(e[i:j].sum())
        if deaths:
            s *= 1 - deaths / at_risk
            times.append(float(t[i]))
            surv.append(s)
        at_risk -= (j - i)
        i = j
    return np.array(times), np.array(surv)
