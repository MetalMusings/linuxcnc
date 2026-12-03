/********************************************************************
* Description: sc_prof.h
*   One dimensional jerk-limited profiles for the scurve planner.
*
*   A profile is a list of phases of constant jerk. Every profile the
*   planner builds starts from a known speed and acceleration and ends
*   with zero acceleration, so that a profile can always be followed by
*   the next one: the speed changes between them (ramps) are the time
*   optimal ones under the acceleration limit A and the jerk limit J.
*
* License: GPL Version 2
* System: Linux
********************************************************************/
#ifndef SC_PROF_H
#define SC_PROF_H

#define SC_PROF_MAXPH 8

typedef struct {
    double T;   /* duration */
    double j;   /* jerk */
} sc_phase;

typedef struct {
    int n;
    sc_phase ph[SC_PROF_MAXPH];
    double v0, a0;      /* state at the start */
    double T;           /* total duration */
    double D;           /* distance covered */
    double v1;          /* speed at the end */
    double a1;          /* acceleration it goes on with past its end, 0 but
                         * for tracking an accelerating target */
    int halt;           /* ends at rest short of D and stays there */
} sc_prof;

/* state of a profile at time t from its start, t clamped to [0, T] */
void scProfEval(sc_prof const *p, double t, double *s, double *v, double *a, double *j);

/* The time optimal speed change from (v0, a0) to (vt, 0) under A and J:
 * its distance, and its phases appended to p if p is not null. |a0| must
 * not exceed A. */
double scRamp(double v0, double a0, double vt, double A, double J, sc_prof *p);

/* the highest speed va from which a ramp down to vb, starting and ending
 * at zero acceleration, fits in D; the same as the highest speed reachable
 * from vb over D */
double scReachUp(double vb, double D, double A, double J);

/* the lowest speed with zero acceleration that (v0, a0) can be brought to
 * within D, not below zero */
double scReachDown(double v0, double a0, double D, double A, double J);

/* the highest speed with zero acceleration that (v0, a0) can reach
 * within D, -1 if it cannot even ramp its acceleration out */
double scReachHigh(double v0, double a0, double D, double A, double J);

/*
 * Plan a run of length D from (v0, a0) to (v1, 0), as fast as it can go
 * without exceeding vtop (or v0's own overshoot when it starts above):
 * a ramp to a peak speed, a cruise there and a ramp to v1. Returns 0, or
 * -1 when (v1, 0) cannot be reached within D.
 */
int scPlanRun(double v0, double a0, double v1, double D, double vtop, double A, double J,
        sc_prof *p);

/* bring (v0, a0) to rest as fast as the limits allow and stay there */
void scPlanHalt(double v0, double a0, double A, double J, sc_prof *p);

/*
 * Plan to join a target that is e ahead (behind when e < 0) and moves at
 * the speed vt with the constant acceleration at: seen from the target, a
 * ramp from (v0, a0) to a peak speed, held there when the peak is at vmin
 * or vmax, and a ramp to the target's speed, after which the motion runs
 * on with the target (scProfEval goes on with a1 = at past the end). The
 * peak is the one whose ramps make up e, so the motion ends on the target.
 * Speeds of either sign; a target faster than vmax or slower than vmin is
 * followed at that bound. The acceleration stays within A, the target's
 * own included.
 */
void scPlanTrack(double v0, double a0, double e, double vt, double at, double vmin,
        double vmax, double A, double J, sc_prof *p);

#endif
