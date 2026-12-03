/********************************************************************
* Description: sc_prof.c
*   One dimensional jerk-limited profiles for the scurve planner.
*
* License: GPL Version 2
* System: Linux
********************************************************************/
#ifdef RTAPI
#include <rtapi_math.h>
#else
#include <math.h>
#endif
#include "sc_prof.h"
#include "sc_cbrt.h"

#define SC_BISECT 60

static void step(double T, double j, double *s, double *v, double *a)
{
    *s += T * (*v + T * (0.5 * *a + T * j / 6.0));
    *v += T * (*a + 0.5 * T * j);
    *a += T * j;
}

static void addPhase(sc_prof *p, double T, double j)
{
    if (!p || !(T > 0.0)) {
        return;
    }
    if (p->n < SC_PROF_MAXPH) {
        p->ph[p->n].T = T;
        p->ph[p->n].j = j;
        p->n++;
        p->T += T;
    }
}

static void profInit(sc_prof *p, double v0, double a0)
{
    p->n = 0;
    p->v0 = v0;
    p->a0 = a0;
    p->T = 0.0;
    p->D = 0.0;
    p->v1 = v0;
    p->a1 = 0.0;
    p->halt = 0;
}

void scProfEval(sc_prof const *p, double t, double *s, double *v, double *a, double *j)
{
    double ss = 0.0, vv = p->v0, aa = p->a0, jj = 0.0;
    int k;
    if (t < 0.0) {
        t = 0.0;
    }
    for (k = 0; k < p->n && t > 0.0; k++) {
        double T = p->ph[k].T < t ? p->ph[k].T : t;
        jj = p->ph[k].j;
        step(T, jj, &ss, &vv, &aa);
        t -= T;
    }
    if (t > 0.0) {
        /* past the end: on at the end speed, or with the acceleration of
         * the target it tracks */
        jj = 0.0;
        aa = p->a1;
        ss += t * (vv + 0.5 * aa * t);
        vv += aa * t;
    }
    *s = ss;
    *v = vv;
    *a = aa;
    if (j) {
        *j = jj;
    }
}

double scRamp(double v0, double a0, double vt, double A, double J, sc_prof *p)
{
    double s = 0.0, v = v0, a, T[3], jk[3];
    int k, n = 0;
    /* a0 may be over A, coming in from a run with more acceleration
     * allowed: the profile starts from the acceleration there really is
     * (the ramp then holds it no higher than that, ap >= b0 below) */
    a = a0;
    double vz = v0 + 0.5 * a0 * fabs(a0) / J;
    double dv = vt - vz;
    if (fabs(dv) <= 1e-12 * (1.0 + fabs(vt))) {
        /* only the acceleration to ramp out */
        T[0] = fabs(a0) / J;
        jk[0] = a0 > 0.0 ? -J : J;
        n = 1;
    } else {
        /* mirror a slow down into a speed up */
        double sg = dv > 0.0 ? 1.0 : -1.0;
        double b0 = sg * a0;
        double ap2 = J * sg * (vt - v0) + 0.5 * b0 * b0;
        double ap = sqrt(ap2 > 0.0 ? ap2 : 0.0);
        if (ap > A) {
            ap = A;
        }
        if (ap < b0) {
            ap = b0;
        }
        double t1 = (ap - b0) / J;
        double t3 = ap / J;
        double t2 = 0.0;
        if (ap > 0.0) {
            t2 = (sg * (vt - v0) - (ap * ap - 0.5 * b0 * b0) / J) / ap;
        }
        T[0] = t1;
        jk[0] = sg * J;
        T[1] = t2 > 0.0 ? t2 : 0.0;
        jk[1] = 0.0;
        T[2] = t3;
        jk[2] = -sg * J;
        n = 3;
    }
    for (k = 0; k < n; k++) {
        if (T[k] > 0.0) {
            step(T[k], jk[k], &s, &v, &a);
            addPhase(p, T[k], jk[k]);
        }
    }
    return s;
}

double scReachUp(double vb, double D, double A, double J)
{
    if (!(D > 0.0)) {
        return vb;
    }
    if (vb < 0.0) {
        vb = 0.0;
    }
    /* A ramp by dv without holding A lasts 2 y with y = sqrt(dv / J) and
     * covers (2 vb + J y^2) y: y solves y^3 + (2 vb / J) y - D / J = 0,
     * whose one real root is Cardano's, written without the cancellation */
    double q = D / J, p3 = 2.0 * vb / (3.0 * J);
    double disc = sqrt(0.25 * q * q + p3 * p3 * p3);
    double ca = scCbrt(disc + 0.5 * q);
    double cb = p3 / ca;
    double y = q / (ca * ca + p3 + cb * cb);
    double dv = J * y * y;
    if (dv * J > A * A) {
        /* it holds A: D = (vb + dv / 2) (dv / A + A / J), a quadratic */
        double a2 = 0.5 / A, b2 = vb / A + 0.5 * A / J, c2 = D - vb * A / J;
        dv = 2.0 * c2 / (b2 + sqrt(b2 * b2 + 4.0 * a2 * c2));
    }
    return vb + dv;
}

double scReachDown(double v0, double a0, double D, double A, double J)
{
    double vz = v0 + 0.5 * a0 * fabs(a0) / J;
    if (vz < 0.0) {
        vz = 0.0;
    }
    /* the same rounding allowance as scPlanRun: a profile that brakes at
     * the last moment stops within D only to rounding */
    double tol = 1e-9 * (1.0 + D);
    if (scRamp(v0, a0, 0.0, A, J, 0) <= D + tol) {
        return 0.0;
    }
    if (scRamp(v0, a0, vz, A, J, 0) > D + tol) {
        return -1.0;
    }
    double lo = 0.0, hi = vz;
    int k;
    for (k = 0; k < SC_BISECT && hi - lo > 1e-12 * (1.0 + hi); k++) {
        double mid = 0.5 * (lo + hi);
        if (scRamp(v0, a0, mid, A, J, 0) <= D) {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    return hi;
}

double scReachHigh(double v0, double a0, double D, double A, double J)
{
    if (a0 == 0.0) {
        return scReachUp(v0, D, A, J);
    }
    double vz = v0 + 0.5 * a0 * fabs(a0) / J;
    if (vz < 0.0) {
        vz = 0.0;
    }
    if (scRamp(v0, a0, vz, A, J, 0) > D + 1e-9 * (1.0 + D)) {
        return -1.0;
    }
    double lo = vz, hi = vz + 1.0;
    int k;
    for (k = 0; k < 200 && scRamp(v0, a0, hi, A, J, 0) <= D; k++) {
        lo = hi;
        hi = vz + 2.0 * (hi - vz);
    }
    for (k = 0; k < SC_BISECT && hi - lo > 1e-12 * (1.0 + hi); k++) {
        double mid = 0.5 * (lo + hi);
        if (scRamp(v0, a0, mid, A, J, 0) <= D) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    return lo;
}

static double twoRamps(double v0, double a0, double vp, double v1, double A, double J)
{
    return scRamp(v0, a0, vp, A, J, 0) + scRamp(vp, 0.0, v1, A, J, 0);
}

int scPlanRun(double v0, double a0, double v1, double D, double vtop, double A, double J,
        sc_prof *p)
{
    double tol = 1e-9 * (1.0 + D);
    double ddir = scRamp(v0, a0, v1, A, J, 0);
    int k;
    if (ddir > D + tol) {
        return -1;
    }
    double top = vtop > v1 ? vtop : v1;
    double vp;
    if (twoRamps(v0, a0, top, v1, A, J) <= D) {
        vp = top;
    } else {
        double lo = v1, hi = top;
        for (k = 0; k < SC_BISECT && hi - lo > 1e-12 * (1.0 + hi); k++) {
            double mid = 0.5 * (lo + hi);
            if (twoRamps(v0, a0, mid, v1, A, J) <= D) {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        vp = lo;
    }
    profInit(p, v0, a0);
    double d1 = scRamp(v0, a0, vp, A, J, p);
    double rest = D - d1 - scRamp(vp, 0.0, v1, A, J, 0);
    if (rest > tol) {
        if (vp <= 1e-12) {
            return -1;
        }
        addPhase(p, rest / vp, 0.0);
    }
    scRamp(vp, 0.0, v1, A, J, p);
    p->D = D;
    p->v1 = v1;
    return 0;
}

void scPlanHalt(double v0, double a0, double A, double J, sc_prof *p)
{
    profInit(p, v0, a0);
    p->D = scRamp(v0, a0, 0.0, A, J, p);
    p->v1 = 0.0;
    p->halt = 1;
}

/* how much a ramp to vp and on to vt gets ahead of a target moving at vt */
static double trackArea(double v0, double a0, double vp, double vt, double A, double J)
{
    sc_prof q;
    profInit(&q, v0, a0);
    double d = scRamp(v0, a0, vp, A, J, &q);
    d += scRamp(vp, 0.0, vt, A, J, &q);
    return d - vt * q.T;
}

static void planTrack1(double v0, double a0, double e, double vt, double at, double vmin,
        double vmax, double A, double J, sc_prof *p)
{
    double vp, hold = 0.0;
    int k;
    /* seen from the target: speeds and accelerations less the target's,
     * which leaves the jerk as it is; the acceleration the target takes
     * is not there to change speed with */
    /* follow the target's acceleration only as far as leaves a fifth of A
     * to catch up with: beyond that the motion falls behind and catches up
     * as the target slows */
    if (at > 0.8 * A) {
        at = 0.8 * A;
    } else if (at < -0.8 * A) {
        at = -0.8 * A;
    }
    double w0 = v0 - vt, b0 = a0 - at;
    double wmin = vmin - vt, wmax = vmax - vt;
    double Ar = A - fabs(at);
    profInit(p, v0, a0);
    p->a1 = at;
    if (wmax <= 0.0 || wmin >= 0.0) {
        /* faster or slower than the bounds: on at the bound */
        double vb = wmax <= 0.0 ? vmax : vmin;
        p->a1 = 0.0;
        p->D = scRamp(v0, a0, vb, A, J, p);
        p->v1 = vb;
        return;
    }
    double ahi = trackArea(w0, b0, wmax, 0.0, Ar, J);
    double alo = trackArea(w0, b0, wmin, 0.0, Ar, J);
    if (e >= ahi) {
        vp = wmax;
        hold = (e - ahi) / wmax;
    } else if (e <= alo) {
        vp = wmin;
        hold = (alo - e) / -wmin;
    } else {
        /* the area grows with the peak speed */
        double lo = wmin, hi = wmax;
        for (k = 0; k < SC_BISECT && hi - lo > 1e-12 * (1.0 + fabs(hi) + fabs(lo)); k++) {
            double mid = 0.5 * (lo + hi);
            if (trackArea(w0, b0, mid, 0.0, Ar, J) <= e) {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        vp = 0.5 * (lo + hi);
    }
    /* the phases seen from the target, which are the motion's own */
    scRamp(w0, b0, vp, Ar, J, p);
    if (hold > 0.0) {
        addPhase(p, hold, 0.0);
    }
    scRamp(vp, 0.0, 0.0, Ar, J, p);
    double s, v, a;
    p->a1 = 0.0;
    scProfEval(p, p->T, &s, &v, &a, 0);
    p->a1 = at;
    p->D = s;
    p->v1 = v;
}

/* the lowest and highest speed of p over [0, T] */
static void profSpeedRange(sc_prof const *p, double *lo, double *hi)
{
    double s = 0.0, v = p->v0, a = p->a0;
    int k;
    *lo = *hi = v;
    for (k = 0; k < p->n; k++) {
        double T = p->ph[k].T, j = p->ph[k].j;
        if (j != 0.0) {
            double tz = -a / j;
            if (tz > 0.0 && tz < T) {
                double vz = v + a * tz + 0.5 * j * tz * tz;
                if (vz < *lo) {
                    *lo = vz;
                }
                if (vz > *hi) {
                    *hi = vz;
                }
            }
        }
        step(T, j, &s, &v, &a);
        if (v < *lo) {
            *lo = v;
        }
        if (v > *hi) {
            *hi = v;
        }
    }
}

void scPlanTrack(double v0, double a0, double e, double vt, double at, double vmin,
        double vmax, double A, double J, sc_prof *p)
{
    planTrack1(v0, a0, e, vt, at, vmin, vmax, A, J, p);
    if (at == 0.0 || p->a1 == 0.0) {
        return;
    }
    /* the bounds are the target's at the start: an accelerating target
     * takes the motion past them by at times the time it plans for, and
     * on past its end, where it goes on with the target. Then the target
     * is joined as if it held its speed, and planned for again when that
     * is done; the motion falls behind while the target accelerates. */
    double lo, hi, eps = 1e-9 * (1.0 + fabs(vmin) + fabs(vmax));
    profSpeedRange(p, &lo, &hi);
    double ramp = 0.5 * at * at / J;
    if (hi > vmax + eps || lo < vmin - eps
            || (at > 0.0 && p->v1 + ramp > vmax) || (at < 0.0 && p->v1 - ramp < vmin)) {
        planTrack1(v0, a0, e, vt, 0.0, vmin, vmax, A, J, p);
    }
}
