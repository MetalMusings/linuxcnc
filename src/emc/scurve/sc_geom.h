/********************************************************************
* Description: sc_geom.h
*   Geometry and limit projection for the scurve planner.
*
*   A move is a line, or an arc or helix in XYZ with the other axes
*   moving linearly, parameterised by its feed length u as RS274NGC
*   measures it. Where two moves blend, a quintic in the path parameter
*   joins them with matching position, tangent and curvature, so that
*   the acceleration of every axis stays continuous along the path.
*
*   The limits of a piece of path come from per axis bounds of the first
*   three derivatives of the pose by the path parameter s: with
*   x' = s' P', x'' = s'' P' + s'^2 P'' and
*   x''' = s''' P' + 3 s' s'' P'' + s'^3 P''', a speed cap V and
*   tangential limits A and J keep every axis within its own limits.
*
* License: GPL Version 2
* System: Linux
********************************************************************/
#ifndef SC_GEOM_H
#define SC_GEOM_H

#include <posemath.h>
#include <emcpos.h>

#define SC_NAX 9

typedef struct {
    double v[SC_NAX];
} sc_vec;

enum { SC_LINE = 1, SC_ARC = 2, SC_QUINTIC = 3 };

typedef struct {
    int type;
    double L;               /* length of the parameter */
    sc_vec p0, p1;          /* poses at the ends */
    sc_vec g;               /* rate per unit u of the linearly moving axes */
    /* arc, XYZ part */
    PmCartesian center, rTan, rPerp, rHelix;
    double radius, spiral, angle;
    /* quintic, power basis in t = u / L */
    double c[6][SC_NAX];
} sc_geom;

/* per axis limits, 0 for none; curve_scale (0..1, 0 for 1) scales the
 * speed the curvature of the path allows, as G64 R does */
typedef struct {
    double vel[SC_NAX];
    double acc[SC_NAX];
    double jerk[SC_NAX];
    double curve_scale;
} sc_axlim;

/* bounds of |dP/du|, |d2P/du2| and |d3P/du3| per axis over a piece */
typedef struct {
    sc_vec G, G1, G2;
    int curved;
} sc_bounds;

void scVecFromPose(sc_vec *v, EmcPose const *p);
void scPoseFromVec(EmcPose *p, sc_vec const *v);

int scGeomLine(sc_geom *g, EmcPose const *start, EmcPose const *end);
int scGeomArc(sc_geom *g, EmcPose const *start, EmcPose const *end,
        PmCartesian const *center, PmCartesian const *normal, int turn);
/* quintic over u in [0, L] from (p0, d0, dd0) to (p1, d1, dd1), the
 * derivatives taken by u */
void scGeomQuintic(sc_geom *g, double L, sc_vec const *p0, sc_vec const *d0,
        sc_vec const *dd0, sc_vec const *p1, sc_vec const *d1, sc_vec const *dd1);

/* pose and its first two derivatives by u, any of them may be null */
void scGeomEval(sc_geom const *g, double u, sc_vec *p, sc_vec *d1, sc_vec *d2);
/* and the third */
void scGeomEval3(sc_geom const *g, double u, sc_vec *p, sc_vec *d1, sc_vec *d2, sc_vec *d3);

/* bounds over u in [u0, u1] */
void scGeomBounds(sc_geom const *g, double u0, double u1, sc_bounds *b);

/* largest distance in XYZ (or UVW, ABC for moves without XYZ) between
 * the quintic q and the path it replaces: the end of a from ua on and the
 * start of b up to ub */
double scBlendDeviation(sc_geom const *q, sc_geom const *a, double ua,
        sc_geom const *b, double ub);

/* the speed cap of a piece with bounds b: axis velocities, and the share
 * of the axis acceleration and jerk the curvature may take */
/* the largest feed length of the first derivative over [u0, u1], which
 * is how much faster than the parameter speed the feed runs; 1 for lines
 * and arcs, whose parameter is their feed length */
double scGeomStretch(sc_geom const *g, double u0, double u1);
double scSpeedCap(sc_axlim const *ax, sc_bounds const *b);
/* the same over n channels (axes or joints) with limits vel, acc and
 * jerk (0 for none) and bounds G, G1, G2 of their derivatives by u */
double scSpeedCapN(int n, double const *vel, double const *acc, double const *jerk,
        double const *G, double const *G1, double const *G2, double curve_scale);
void scTangentLimitsN(int n, double const *acc, double const *jerk,
        double const *G, double const *G1, double const *G2, int curved,
        double V, double *A, double *J);
/* the tangential acceleration and jerk limits of a piece at speeds up
 * to V, V no higher than its cap */
void scTangentLimits(sc_axlim const *ax, sc_bounds const *b, double V, double *A, double *J);

#endif
