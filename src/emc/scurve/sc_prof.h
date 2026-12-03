/********************************************************************
* Description: sc_prof.h
*   One dimensional jerk limited profiles for the scurve planner.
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
    double v1;          /* speed at the end, with zero acceleration */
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

#endif
