/********************************************************************
* Description: sc_cbrt.h
*   A cube root for the scurve planner: the kernel math of RTAI has no
*   cbrt.
*
* License: GPL Version 2
* System: Linux
********************************************************************/
#ifndef SC_CBRT_H
#define SC_CBRT_H

static inline double scCbrt(double x)
{
    if (x == 0.0 || !isfinite(x)) {
        return x;
    }
    double a = fabs(x), r = pow(a, 1.0 / 3.0);
    /* a Newton step takes pow's rounding to that of cbrt */
    r -= (r * r * r - a) / (3.0 * r * r);
    return x < 0.0 ? -r : r;
}

#endif
